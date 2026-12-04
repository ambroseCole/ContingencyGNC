function MP = s2_map_results(cfg, opts)
%S2_MAP_RESULTS Step 2: readiness over a 2-D ground map around one orbit arc.
%   For each arc (one dusk, one dawn, nearest opts.day), targets are placed on a
%   grid of along-track x cross-track offsets from the arc's ground track,
%   centred on the point of closest approach to the baseline target. Positive
%   cross-track = toward the night side (away from the Sun). For each target:
%     - its pass on that arc: minimum elevation 30 deg (service baseline) if the
%       pass reaches 30 deg, otherwise 20 deg (reduced service, flagged)
%     - best roll and slew direction per health state (healthy, each single
%       wheel lost), and there: ready radius, pre-bias distance |centre of D|,
%       depth of zero momentum, recovery time from zero momentum
%   Targets with no valid pass (out of reach, or not dark enough) are marked.
%
%   opts.pass_file, opts.t_search   the year's cached pass list (baseline target)
%   opts.day                        day after epoch to pick the arcs near
%   opts.along_km, opts.cross_km    grid offsets, km
%   opts.el_service, opts.el_reduced    deg (30 and 20)
%   opts.psi_coarse, opts.psi_fine_span, opts.psi_fine_step, opts.dt_ol
%   opts.T_max, opts.dt_rec, opts.n_dir
%   opts.save_file                  saved after every along-track row
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
tic;
N = size(cfg.W, 2);
states = {true(N, 1)};  labels = {'All healthy'};
for i = 1:N, h = true(N, 1);  h(i) = false;  states{end+1} = h;  labels{end+1} = sprintf('Wheel %d lost', i); end %#ok<AGROW>
ns = numel(states);

% --- Arcs: the dusk and the dawn pass over the baseline target nearest opts.day
L = load(opts.pass_file);  Pall = L.Pall;
day = ([Pall.t_start] - opts.t_search(1)) / 86400;
dusk = false(1, numel(Pall));
for j = 1:numel(Pall), dusk(j) = is_dusk(Pall(j), cfg); end
[~, jd] = min(abs(day - opts.day) + 1e9 * ~dusk);
[~, jm] = min(abs(day - opts.day) + 1e9 * dusk);
arcs = Pall([jd, jm]);  arc_names = {'dusk', 'dawn'};

MP.labels = labels;  MP.along_km = opts.along_km;  MP.cross_km = opts.cross_km;
MP.arc_names = arc_names;  MP.T_orb = 2*pi / cfg.n;  MP.opts = opts;
na = numel(opts.along_km);  nx = numel(opts.cross_km);
for a = 1:2
    p0 = arcs(a);
    [lat, lon] = target_grid(p0, cfg, opts.along_km, opts.cross_km);
    A.p0 = p0;  A.lat = lat;  A.lon = lon;
    [A.served, A.reduced] = deal(false(na, nx));
    A.el_max = nan(na, nx);
    [A.radius, A.cdist, A.zdepth, A.Tzero] = deal(nan(ns, na, nx));
    for r = 1:na
        rowres = cell(1, nx);
        parfor x = 1:nx                                % serial without the Parallel Toolbox
            rowres{x} = one_target(lat(r, x), lon(r, x), p0, cfg, states, opts);
        end
        for x = 1:nx
            R = rowres{x};
            A.served(r, x) = R.served;  A.reduced(r, x) = R.reduced;  A.el_max(r, x) = R.el_max;
            A.radius(:, r, x) = R.radius;  A.cdist(:, r, x) = R.cdist;
            A.zdepth(:, r, x) = R.zdepth;  A.Tzero(:, r, x) = R.Tzero;
        end
        MP.arc(a) = A;
        fprintf('s2_map_results: %s arc, along-track row %d/%d done (%.0f s)\n', arc_names{a}, r, na, toc);
        if isfield(opts, 'save_file') && ~isempty(opts.save_file), save(opts.save_file, 'MP'); end
    end
end
end

%% ---- one target ----
function R = one_target(lat, lon, p0, cfg, states, opts)
ns = numel(states);
R.served = false;  R.reduced = false;  R.el_max = NaN;
[R.radius, R.cdist, R.zdepth, R.Tzero] = deal(nan(ns, 1));
cfg.target.lat = lat;  cfg.target.lon = lon;
win = p0.t_start + [-1800, 1800];                     % the same arc only
cfg.pass.el_min = deg2rad(opts.el_reduced);
P = find_passes(win(1), win(2), cfg);
if isempty(P), return; end
[~, k] = max([P.el_max]);  p = P(k);
R.el_max = p.el_max;
R.reduced = true;
if p.el_max >= deg2rad(opts.el_service)              % service baseline window
    cfg.pass.el_min = deg2rad(opts.el_service);
    P30 = find_passes(win(1), win(2), cfg);
    % A pass that only just reaches 30 deg can sit above it for less than one
    % coarse scan step, so the 30 deg scan may find nothing: keep the 20 deg
    % window then, flagged as reduced service.
    if ~isempty(P30)
        [~, k] = max([P30.el_max]);  p = P30(k);  R.reduced = false;
    end
end
R.served = true;
Rs = recovery_support(p, cfg, opts);
cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
getS = @(psi, d) samples(psi, d, p, cfg, opts.dt_ol, cache);
grid = [];
for d = [1 -1], for psi = opts.psi_coarse, grid(end+1, :) = [psi, d]; end, end %#ok<AGROW>
Rg = nan(ns, size(grid, 1));
for g = 1:size(grid, 1)
    S = getS(grid(g, 1), grid(g, 2));
    for s = 1:ns, Rg(s, g) = radius_of(S, cfg, states{s}); end
end
for s = 1:ns
    [~, g] = max(Rg(s, :));
    cand = grid(g, 1) + (-opts.psi_fine_span : opts.psi_fine_step : opts.psi_fine_span);
    r = arrayfun(@(x) radius_of(getS(x, grid(g, 2)), cfg, states{s}), cand);
    [~, b] = max(r);
    S = getS(mod(cand(b), 360), grid(g, 2));
    C = domain_constraints(S, cfg, states{s}, 'minnorm');
    M = domain_metrics(C, S, cfg);
    o = recovery_time(zeros(3, 1), C, Rs, cfg, states{s});
    R.radius(s) = M.radius;  R.cdist(s) = norm(M.center);
    R.zdepth(s) = M.pt.zero.depth;  R.Tzero(s) = o.Tstar;
end
end

function S = samples(psi, dir, p, cfg, dt, cache)
key = sprintf('%.3f_%d', mod(psi, 360), dir);
if isKey(cache, key), S = cache(key); return; end
ps = deg2rad(psi);
cfg.ref.roll_fun = @(t) ps;
cfg.acq.dir = dir;
S = env_momentum(acquire_samples(p, cfg, dt), cfg);
cache(key) = S;
end

function r = radius_of(S, cfg, healthy)
M = domain_metrics(domain_constraints(S, cfg, healthy, 'minnorm'), S, cfg);
r = M.radius;
end

%% ---- geometry ----
function d = is_dusk(p, cfg)
%IS_DUSK True if the Sun is setting at the target during the pass (evening arc).
t = p.t_el_max;
[~, ~, s1] = pass_flags(t - 60, cfg);
[~, ~, s2] = pass_flags(t + 60, cfg);
d = s2 < s1;
end

function [lat, lon] = target_grid(p, cfg, along_km, cross_km)
%TARGET_GRID Targets offset from the arc's ground track, in Earth-fixed axes at
%   the time of maximum elevation over the baseline target. Along-track moves
%   along the ground-track great circle; cross-track moves perpendicular to it,
%   positive toward the night side.
t  = p.t_el_max;  dt = 10;
e0 = ecef_dir(t, cfg);  e1 = ecef_dir(t + dt, cfg);   % sub-satellite points (unit)
nrm = cross(e0, e1);  nrm = nrm / norm(nrm);          % normal of the ground-track great circle
[s, ~] = sun_vector(t, cfg);
th = cfg.mag.gmst0 + cfg.omega_earth * t;
sE = [cos(th) sin(th) 0; -sin(th) cos(th) 0; 0 0 1] * s;    % Sun direction, Earth-fixed
if nrm' * sE > 0, nrm = -nrm; end                    % +cross-track = away from the Sun (night side)
% closest approach of the track to the baseline target
tg = [cos(cfg.target.lat) * cos(cfg.target.lon); cos(cfg.target.lat) * sin(cfg.target.lon); sin(cfg.target.lat)];
c0 = tg - (tg' * nrm) * nrm;  c0 = c0 / norm(c0);    % foot of the perpendicular on the track
Re = cfg.Re / 1e3;
lat = zeros(numel(along_km), numel(cross_km));  lon = lat;
for r = 1:numel(along_km)
    a  = along_km(r) / Re;
    ca = rot(nrm, a) * c0;                           % move along the track
    tang = cross(nrm, ca);                           % along-track direction at ca
    for x = 1:numel(cross_km)
        v = rot(tang, -cross_km(x) / Re) * ca;       % rotating about tang by -angle moves toward +nrm
        lat(r, x) = asin(v(3));  lon(r, x) = atan2(v(2), v(1));
    end
end
end

function e = ecef_dir(t, cfg)
[r, ~] = orbit_circular(t, cfg);
th = cfg.mag.gmst0 + cfg.omega_earth * t;
e  = [cos(th) sin(th) 0; -sin(th) cos(th) 0; 0 0 1] * r;
e  = e / norm(e);
end

function R = rot(u, a)                                % rotation by angle a about unit axis u
K = [0 -u(3) u(2); u(3) 0 -u(1); -u(2) u(1) 0];
R = eye(3) + sin(a) * K + (1 - cos(a)) * K * K;
end