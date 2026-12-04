function [R, R6] = s2_ready_results(cfg, opts)
%S2_READY_RESULTS Readiness and recovery on the extended domain (step 1).
%   For one pass, with the acquisition slew included (hold -> slew -> pass):
%     - extended domain D and metrics per health state (min-norm), with the
%       zero, empty-wheel (stored, not plotted) and centre points
%     - a slice of D through zero, the empty-wheel point and the healthy centre
%     - recovery time T* (magnetorquers, LVLH hold) from the reference points
%       and over a grid in the slice
%   Output R and R6 have the fields S2_RECOVERY_PLOTS uses.
%
%   opts.t_search, opts.el_target   pass selection, as in S2_RESULTS
%   opts.dt_ol                      s, open-loop sample step
%   opts.grid_n_fill, opts.grid_n   slice resolution for D's boundary / for T*
%   opts.T_max, opts.dt_rec, opts.n_dir   recovery reach, as in RECOVERY_SUPPORT
%   opts.save_file                  optional .mat file name
%   cfg.acq.T_s                     slew duration (default 1800 s)
assert(isfield(cfg, 'ref') && any(strcmp(cfg.ref.type, {'track', 'acquire'})), ...
       's2_ready_results needs the tracking reference settings in cfg.ref');
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
tic;
N = size(cfg.W, 2);

% --- Health states
R.states = {true(N, 1)};  R.labels = {'All healthy'};
for i = 1:N
    h = true(N, 1);  h(i) = false;
    R.states{end+1} = h;  R.labels{end+1} = sprintf('Wheel %d lost', i);
end
ns = numel(R.states);

% --- Pass and extended samples (hold -> slew -> pass)
P = find_passes(opts.t_search(1), opts.t_search(2), cfg);
[~, ip] = min(abs([P.el_max] - opts.el_target));
p = P(ip);
R.P = P;  R.ip = ip;  R.T_s = cfg.acq.T_s;  R.show_empty = false;
S = env_momentum(acquire_samples(p, cfg, opts.dt_ol), cfg);
R.S = S;
cfg.ref.type = 'acquire';  cfg.acq.t0 = p.t_start;           % for anything that re-reads the reference

% --- Extended domains and metrics
for s = 1:ns
    R.C_mn{s} = domain_constraints(S, cfg, R.states{s}, 'minnorm');
    R.M_mn{s} = domain_metrics(R.C_mn{s}, S, cfg);
end
fprintf('s2_ready_results: domains done (%.0f s)\n', toc);

% --- Slice through zero, the empty-wheel point and the healthy centre
E  = R.M_mn{1}.pt.empty.H0;
Cc = R.M_mn{1}.center;
e1 = E / norm(E);
v  = Cc - (Cc' * e1) * e1;
if norm(v) < 1e-6 * norm(E)
    v = cross(e1, [0; 0; 1]);
    if norm(v) < 1e-6, v = cross(e1, [1; 0; 0]); end
end
e2 = v / norm(v);  e3 = cross(e1, e2);
centres = zeros(3, ns);
for s = 1:ns, centres(:, s) = R.M_mn{s}.center; end
uv   = [e1 e2]' * [zeros(3, 1), E, centres];
rmax = max(cellfun(@(M) abs(M.radius), R.M_mn));
lo   = min(uv, [], 2) - 1.5 * rmax - 2;
hi   = max(uv, [], 2) + 1.5 * rmax + 2;
u  = linspace(lo(1), hi(1), opts.grid_n_fill);
w  = linspace(lo(2), hi(2), opts.grid_n_fill);
[U, V] = meshgrid(u, w);
Hg = e1 * U(:)' + e2 * V(:)';
for s = 1:ns
    R.f2.F{s} = reshape(domain_fill(R.C_mn{s}, Hg), size(U));
end
R.f2.u = u;  R.f2.v = w;  R.f2.e1 = e1;  R.f2.e2 = e2;  R.f2.e3 = e3;
R.f2.zero_uv    = [0; 0];
R.f2.empty_uv   = [e1 e2]' * E;
R.f2.centre_uv  = [e1 e2]' * centres;
R.f2.centre_off = e3' * centres;

% --- Recovery: reach in the LVLH hold, ending at the slew start
Rs = recovery_support(p, cfg, opts);
R6.T_orb = 2*pi / cfg.n;
R6.Rs    = Rs;
R6.u = linspace(u(1), u(end), opts.grid_n);
R6.v = linspace(w(1), w(end), opts.grid_n);
[U6, V6] = meshgrid(R6.u, R6.v);
H6 = e1 * U6(:)' + e2 * V6(:)';
G  = size(H6, 2);
names = {'zero', 'empty', 'center'};
for s = 1:ns
    C = R.C_mn{s};  healthy = R.states{s};
    for i = 1:numel(names)
        o = recovery_time(R.M_mn{s}.pt.(names{i}).H0, C, Rs, cfg, healthy);
        R6.ref.(names{i})(s)      = o.Tstar;
        R6.ref_hold.(names{i})(s) = double(o.holdable0);   % 1, 0, or NaN (never reached)
    end
    R6.park_depth(s) = R.M_mn{s}.radius;            % extended D's radius: storage is built in
    Tg = nan(1, G);
    parfor j = 1:G
        o = recovery_time(H6(:, j), C, Rs, cfg, healthy);
        if isequal(o.holdable0, false), Tg(j) = NaN; else, Tg(j) = o.Tstar; end
    end
    R6.Tgrid{s} = reshape(Tg, size(U6));
    fprintf('s2_ready_results: %s done (%.0f s)\n', R.labels{s}, toc);
end
R6.opts = opts;
if isfield(opts, 'save_file') && ~isempty(opts.save_file)
    save(opts.save_file, 'R', 'R6');
end
end