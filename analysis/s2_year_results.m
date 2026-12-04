function Y = s2_year_results(cfg, opts)
%S2_YEAR_RESULTS Step 4: readiness over a year of passes, with roll and slew
%   direction chosen (any roll and any slew direction is a chosen one).
%   For each selected pass and each health state (healthy, each single wheel lost):
%     best   : the (roll, slew direction) with the largest ready radius, the
%              radius there, and the recovery time T* from zero momentum there
%     robust : the (roll, direction) that maximizes the WORST ready radius over
%              the single-failure states (for a fault after the roll is chosen),
%              its worst-case radius, and each state's radius and T* there
%     roll0  : ready radius at roll 0, short slew (naive convention, reference only)
%     diag   : how much of the pass's body momentum WOULD be spin about the normal
%              under the plane-of-incidence convention (the baseline now uses the
%              no-spin convention; this records what that choice removes). For a
%              square membrane a constant roll offset does not change w_z, so this
%              is roll-independent.
%   Search: coarse roll grid (opts.psi_coarse) x both slew directions, then a
%   fine local search (opts.psi_fine_step within +/- opts.psi_fine_span) around
%   the best coarse point of each objective. Evaluations are cached.
%   The recovery reach (magnetorquers, LVLH hold) does not depend on roll or
%   slew direction, so it is computed once per pass.
%
%   opts.t_search      [t0 t1] s, window for passes (one year by default)
%   opts.pass_mode     'weekly' (first pass after each 7-day mark) or 'all'
%   opts.pass_file     optional .mat cache for the pass list
%   opts.dt_ol, opts.T_max, opts.dt_rec, opts.n_dir    as before
%   opts.psi_coarse, opts.psi_fine_span, opts.psi_fine_step   deg
%   opts.save_file     results file, saved after every pass
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
tic;
N = size(cfg.W, 2);
Y.states = {true(N, 1)};  Y.labels = {'All healthy'};
for i = 1:N
    h = true(N, 1);  h(i) = false;
    Y.states{end+1} = h;  Y.labels{end+1} = sprintf('Wheel %d lost', i);
end
ns = numel(Y.states);
fail = 2:ns;                                        % single-failure states

% --- Passes (cached: a year of scanning takes minutes)
if isfield(opts, 'pass_file') && exist(opts.pass_file, 'file')
    L = load(opts.pass_file);  Pall = L.Pall;
else
    Pall = find_passes(opts.t_search(1), opts.t_search(2), cfg);
    if isfield(opts, 'pass_file'), save(opts.pass_file, 'Pall'); end
end
switch opts.pass_mode
    case 'all'
        P = Pall;
    case 'weekly'
        ts = [Pall.t_start];  idx = [];
        for t0 = opts.t_search(1) : 7*86400 : opts.t_search(2)
            j = find(ts >= t0, 1);
            if ~isempty(j) && (isempty(idx) || j ~= idx(end)), idx(end+1) = j; end
        end
        P = Pall(idx);
    otherwise
        error('Unknown pass_mode: %s', opts.pass_mode);
end
np = numel(P);
Y.P = P;  Y.T_s = cfg.acq.T_s;  Y.T_orb = 2*pi / cfg.n;  Y.opts = opts;
fprintf('s2_year_results: %d passes selected of %d\n', np, numel(Pall));

% --- Outputs
Y.el          = [P.el_max];
Y.day         = ([P.t_start] - opts.t_search(1)) / 86400;
Y.best.psi    = nan(ns, np);  Y.best.dir = nan(ns, np);
Y.best.radius = nan(ns, np);  Y.best.Tzero = nan(ns, np);  Y.best.angle = nan(ns, np);
Y.robust.psi  = nan(1, np);   Y.robust.dir = nan(1, np);   Y.robust.worst = nan(1, np);
Y.robust.radius = nan(ns, np);  Y.robust.Tzero = nan(ns, np);
Y.roll0.radius  = nan(ns, np);
Y.diag.peak_Iw  = nan(1, np);    % peak |I w_ref| over the pass, N m s
Y.diag.peak_Iwz = nan(1, np);    % peak |Izz w_z| over the pass, N m s
Y.diag.z_share  = nan(1, np);    % peak_Iwz / peak_Iw
Y.diag.inc_min  = nan(1, np);    % incidence angle range over the pass, deg
Y.diag.inc_max  = nan(1, np);

for j = 1:np
    p  = P(j);
    Rs = recovery_support(p, cfg, opts);

    % Spin-about-the-normal diagnostic (pass only, roll 0, plane-of-incidence convention)
    c0 = cfg;  c0.ref.type = 'track';  c0.ref.roll_conv = 'incidence';
    if isfield(c0.ref, 'roll_fun'), c0.ref = rmfield(c0.ref, 'roll_fun'); end
    Sd = pass_samples(p, c0, opts.dt_ol);
    Iw = cfg.I * Sd.w;
    Y.diag.peak_Iw(j)  = max(sqrt(sum(Iw.^2, 1)));
    Y.diag.peak_Iwz(j) = max(abs(Iw(3, :)));
    Y.diag.z_share(j)  = Y.diag.peak_Iwz(j) / Y.diag.peak_Iw(j);
    inc = zeros(1, numel(Sd.t));
    for k = 1:numel(Sd.t)
        [n, d] = track_direction(Sd.t(k), c0);
        inc(k) = rad2deg(acos(max(-1, min(1, n' * d))));
    end
    Y.diag.inc_min(j) = min(inc);  Y.diag.inc_max(j) = max(inc);
    cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
    ev = @(psi, dir) eval_point(psi, dir, p, cfg, Y.states, opts.dt_ol, cache);

    % Coarse grid, both directions
    G = [];                                          % rows: [psi dir radius(1..ns)]
    for d = [1 -1]
        for psi = opts.psi_coarse
            E = ev(psi, d);  G(end+1, :) = [psi, d, E.radius];
        end
    end
    E0 = ev(0, 1);  Y.roll0.radius(:, j) = E0.radius(:);

    % Best per state: refine around the coarse best
    for s = 1:ns
        [~, i] = max(G(:, 2 + s));
        [psi_b, d_b, r_b] = refine(G(i, 1), G(i, 2), @(E) E.radius(s), ev, opts);
        E = ev(psi_b, d_b);
        Y.best.psi(s, j) = psi_b;  Y.best.dir(s, j) = d_b;  Y.best.radius(s, j) = r_b;
        Y.best.angle(s, j) = E.angle;
        Y.best.Tzero(s, j) = tzero(psi_b, d_b, s, p, cfg, Y.states, opts.dt_ol, Rs);
    end

    % Failure-robust: maximize the worst single-failure radius
    [~, i] = max(min(G(:, 2 + fail), [], 2));
    [psi_r, d_r, w_r] = refine(G(i, 1), G(i, 2), @(E) min(E.radius(fail)), ev, opts);
    E = ev(psi_r, d_r);
    Y.robust.psi(j) = psi_r;  Y.robust.dir(j) = d_r;  Y.robust.worst(j) = w_r;
    Y.robust.radius(:, j) = E.radius(:);
    for s = 1:ns
        Y.robust.Tzero(s, j) = tzero(psi_r, d_r, s, p, cfg, Y.states, opts.dt_ol, Rs);
    end

    fprintf('s2_year_results: pass %d/%d (day %.0f, el %.0f deg): best radius %s, robust worst %.2f (%.0f s)\n', ...
            j, np, Y.day(j), rad2deg(Y.el(j)), sprintf('%.2f ', Y.best.radius(:, j)), w_r, toc);
    if isfield(opts, 'save_file') && ~isempty(opts.save_file), save(opts.save_file, 'Y'); end
end
end

%% ---- helpers ----
function E = eval_point(psi, dir, p, cfg, states, dt, cache)
%EVAL_POINT Extended domains for all health states at one (roll, slew direction).
key = sprintf('%.3f_%d', mod(psi, 360), dir);
if isKey(cache, key), E = cache(key); return; end
ps = deg2rad(psi);
cfg.ref.roll_fun = @(t) ps;
cfg.acq.dir = dir;
S = env_momentum(acquire_samples(p, cfg, dt), cfg);
E.radius = zeros(1, numel(states));
for s = 1:numel(states)
    C = domain_constraints(S, cfg, states{s}, 'minnorm');
    M = domain_metrics(C, S, cfg);
    E.radius(s) = M.radius;
end
E.angle = rad2deg(norm(S.acq.phi0));               % slew rotation, deg (above 180: the long way)
cache(key) = E;
end

function [psi_b, d_b, val] = refine(psi0, d, f, ev, opts)
%REFINE Local search in roll (same slew direction) around a coarse optimum.
cand = psi0 + (-opts.psi_fine_span : opts.psi_fine_step : opts.psi_fine_span);
vals = arrayfun(@(x) f(ev(x, d)), cand);
[val, i] = max(vals);
psi_b = mod(cand(i), 360);  d_b = d;
end

function T = tzero(psi, dir, s, p, cfg, states, dt, Rs)
%TZERO Recovery time from zero momentum at one (roll, direction) and state.
ps = deg2rad(psi);
cfg.ref.roll_fun = @(t) ps;
cfg.acq.dir = dir;
S = env_momentum(acquire_samples(p, cfg, dt), cfg);
C = domain_constraints(S, cfg, states{s}, 'minnorm');
o = recovery_time(zeros(3, 1), C, Rs, cfg, states{s});
T = o.Tstar;
end