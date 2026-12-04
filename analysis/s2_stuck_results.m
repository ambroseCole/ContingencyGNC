function ST = s2_stuck_results(cfg, opts)
%S2_STUCK_RESULTS Step 1: a failed wheel that keeps spinning (stuck momentum h_f0).
%   For a subset of passes spanning elevation, each failed wheel i and each stuck
%   momentum h_f0 in opts.h_vals (constant over the slew and the pass), with the
%   roll offset and slew direction re-chosen for each case (the operator knows
%   which wheel failed and its speed):
%     radius   ready radius (Chebyshev radius of the extended domain D)
%     centre   D's Chebyshev centre (the pre-bias target) and its distance from zero
%     zdepth   depth of zero momentum in D (negative: recovery needed)
%     Tzero    recovery time from zero momentum (magnetorquers, LVLH hold), s
%   The all-healthy case is included for reference. The reference samples do not
%   depend on which wheel failed or on h_f0, so each (roll, direction) is sampled
%   once and reused for every case; only the domains are recomputed.
%
%   opts.t_search, opts.pass_file          the year's pass list (cached), as in S2_YEAR_RESULTS
%   opts.el_targets                        deg, pass subset: closest pass to each
%   opts.h_vals                            stuck momenta, N m s (e.g. linspace(-h_max, h_max, 9))
%   opts.psi_coarse, opts.psi_fine_span, opts.psi_fine_step, opts.dt_ol
%   opts.T_max, opts.dt_rec, opts.n_dir    recovery reach
%   opts.save_file                         saved after every pass
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
tic;
N  = size(cfg.W, 2);
hv = opts.h_vals(:)';  nh = numel(hv);

% --- Cases: index 1 = all healthy; then (wheel i, h_f0 = hv(m))
cases = struct('healthy', true(N, 1), 'h_f0', zeros(0, 1), 'wheel', 0, 'h', 0);
for i = 1:N
    for m = 1:nh
        h = true(N, 1);  h(i) = false;
        cases(end+1) = struct('healthy', h, 'h_f0', hv(m), 'wheel', i, 'h', hv(m)); %#ok<AGROW>
    end
end
nc = numel(cases);

% --- Pass subset from the (cached) year list
if isfield(opts, 'pass_file') && exist(opts.pass_file, 'file')
    L = load(opts.pass_file);  Pall = L.Pall;
else
    Pall = find_passes(opts.t_search(1), opts.t_search(2), cfg);
    if isfield(opts, 'pass_file'), save(opts.pass_file, 'Pall'); end
end
el_all = rad2deg([Pall.el_max]);
idx = [];
for e = opts.el_targets
    [~, j] = min(abs(el_all - e));
    if ~ismember(j, idx), idx(end+1) = j; end %#ok<AGROW>
end
P  = Pall(idx);  np = numel(P);
ST.P = P;  ST.el = [P.el_max];  ST.h_vals = hv;  ST.N = N;  ST.T_orb = 2*pi / cfg.n;
ST.hmax = cfg.wheel_momentum_max;  ST.opts = opts;
ST.healthy.radius = nan(1, np);  ST.healthy.Tzero = nan(1, np);
[ST.radius, ST.cdist, ST.zdepth, ST.Tzero, ST.psi, ST.dir] = deal(nan(N, nh, np));
ST.centre = nan(3, N, nh, np);
fprintf('s2_stuck_results: %d passes (el %s deg), %d cases each\n', np, sprintf('%.0f ', rad2deg(ST.el)), nc);

for j = 1:np
    p  = P(j);
    Rs = recovery_support(p, cfg, opts);
    Scache = containers.Map('KeyType', 'char', 'ValueType', 'any');
    getS = @(psi, d) samples(psi, d, p, cfg, opts.dt_ol, Scache);

    % Coarse grid: every case at every (roll, direction)
    grid = [];
    for d = [1 -1]
        for psi = opts.psi_coarse, grid(end+1, :) = [psi, d]; end %#ok<AGROW>
    end
    Rg = nan(nc, size(grid, 1));
    for g = 1:size(grid, 1)
        S = getS(grid(g, 1), grid(g, 2));
        for c = 1:nc, Rg(c, g) = case_radius(S, cfg, cases(c)); end
    end

    % Refine each case around its coarse best, then record the metrics there
    for c = 1:nc
        [~, g] = max(Rg(c, :));
        cand = grid(g, 1) + (-opts.psi_fine_span : opts.psi_fine_step : opts.psi_fine_span);
        r = arrayfun(@(x) case_radius(getS(x, grid(g, 2)), cfg, cases(c)), cand);
        [~, b] = max(r);
        psi_b = mod(cand(b), 360);  d_b = grid(g, 2);
        S = getS(psi_b, d_b);
        Cd = domain_constraints(S, cfg, cases(c).healthy, 'minnorm', cases(c).h_f0);
        M  = domain_metrics(Cd, S, cfg, cases(c).h_f0);
        o  = recovery_time(zeros(3, 1), Cd, Rs, cfg, cases(c).healthy, cases(c).h_f0);
        if c == 1
            ST.healthy.radius(j) = M.radius;  ST.healthy.Tzero(j) = o.Tstar;
        else
            i = cases(c).wheel;  m = find(hv == cases(c).h, 1);
            ST.radius(i, m, j) = M.radius;
            ST.centre(:, i, m, j) = M.center;
            ST.cdist(i, m, j)  = norm(M.center);
            ST.zdepth(i, m, j) = M.pt.zero.depth;
            ST.Tzero(i, m, j)  = o.Tstar;
            ST.psi(i, m, j) = psi_b;  ST.dir(i, m, j) = d_b;
        end
    end
    fprintf('s2_stuck_results: pass %d/%d (el %.0f deg) done, %.0f s\n', j, np, rad2deg(ST.el(j)), toc);
    if isfield(opts, 'save_file') && ~isempty(opts.save_file), save(opts.save_file, 'ST'); end
end
end

%% ---- helpers ----
function S = samples(psi, dir, p, cfg, dt, cache)
key = sprintf('%.3f_%d', mod(psi, 360), dir);
if isKey(cache, key), S = cache(key); return; end
ps = deg2rad(psi);
cfg.ref.roll_fun = @(t) ps;
cfg.acq.dir = dir;
S = env_momentum(acquire_samples(p, cfg, dt), cfg);
cache(key) = S;
end

function r = case_radius(S, cfg, cs)
C = domain_constraints(S, cfg, cs.healthy, 'minnorm', cs.h_f0);
M = domain_metrics(C, S, cfg, cs.h_f0);
r = M.radius;
end