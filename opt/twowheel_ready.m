function R = twowheel_ready(S, cfg, healthy, opts)
%TWOWHEEL_READY Least-loaded ready state for two surviving wheels on one pass.
%   Finds H0 (and psi0, adjacent pairs) minimizing the peak surviving-wheel load
%       p(H0, psi0) = max_k max_i |h_i(t_k)| / h_max      (TWOWHEEL_ROLL)
%   over the slew and pass. p < 1 means ready. Solver: FMINIMAX with
%   AbsoluteMaxObjectiveCount (Optimization Toolbox), which solves
%   min s s.t. |F_i| <= s by SQP with finite-difference gradients, run from
%   every seed in a plain loop. All distinct local minima are kept.
%
%   Unknowns: adjacent pair x = [H0; psi0] (4); opposite pair x = H0 (3), with
%   each branch solved separately (the branch is discrete).
%   Seeds:
%     H0:   0, the single-failure centre (extended domain, no-spin reference)
%           for each of the two lost wheels on its own, and opts.H0_seeds
%     psi0: adjacent: opts.n_psi values over the circle (default 8);
%           opposite: branch +1 and -1
%   Gap samples (opposite pair, no roll solution) are given load opts.gap_load
%   (default 10) so the solver is pushed away from them; flagged in the output.
%
%   S must come from ACQUIRE_SAMPLES (it needs S.R_BI, S.w, S.t) and, for the
%   single-failure seeds, ENV_MOMENTUM (S.dH_I).
%   opts: n_psi, H0_seeds (3xN), H0_bound (N m s, box on each H0 component,
%   default 5 h_max), tol_same (minima closer than this in H0 [N m s] and psi0
%   [rad] are the same, default 0.05), roll_opts (passed to TWOWHEEL_ROLL),
%   parallel (use parfor over seeds, default false), display ('off'),
%   cv_tol (default 1e-6): if FMINIMAX stops with its epigraph constraints
%   violated by more than this (|F_i| <= gamma not met, so its reported max can
%   sit below the true peak), it is restarted once from where it stopped.
%
%   Output R:
%     R.best     the lowest minimum (struct below); R.minima all distinct ones,
%                sorted by peak; R.runs every seed's result (for diagnostics)
%     minimum:   H0, psi0 (adjacent; wrapped to [-pi, pi)), branch (opposite),
%                peak (re-verified by a fresh TWOWHEEL_ROLL call), peak_solver,
%                exitflag, n_eval, constrviolation (final), constrviolation0 (before
%                any restart), n_restart, message, seed (index), bind_wheel (1 or 2, of the pair),
%                bind_t (time of the peak, s after S.t(1)), in_pass (peak during
%                the pass, not the slew), psi_range (deg), psi_dot_max (rad/s),
%                n_gap, ready (peak <= 1), count (seeds that converged here)
%     R.pair (WHEEL_PAIR), R.hmax, R.k_pass
if nargin < 4, opts = struct(); end
d = struct('n_psi', 8, 'H0_seeds', zeros(3, 0), 'H0_bound', 5 * cfg.wheel_momentum_max, ...
           'tol_same', 0.05, 'gap_load', 10, 'roll_opts', struct(), 'parallel', false, ...
           'display', 'off', 'cv_tol', 1e-6);
fn = fieldnames(d);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = d.(fn{i}); end, end
hmax = cfg.wheel_momentum_max;
P = wheel_pair(cfg, healthy);
adj = strcmp(P.class, 'adjacent');

% --- Seeds
H0s = [zeros(3, 1), opts.H0_seeds];
lost = find(~logical(healthy(:)))';
for w = lost                                        % single-failure centre for each lost wheel
    h3 = true(4, 1);  h3(w) = false;
    try
        C = domain_constraints(S, cfg, h3, 'nullspace');
        M = domain_metrics(C, S, cfg);
        H0s(:, end + 1) = M.center;                 %#ok<AGROW>
    catch err
        warning('twowheel_ready: no single-failure seed for wheel %d (%s)', w, err.message);
    end
end
if adj
    psis = (0:opts.n_psi - 1) / opts.n_psi * 2*pi - pi;
    [iH, iP] = ndgrid(1:size(H0s, 2), 1:numel(psis));
    X0 = [H0s(:, iH(:)); reshape(psis(iP(:)), 1, [])];
    br = zeros(1, size(X0, 2));
else
    [iH, iB] = ndgrid(1:size(H0s, 2), 1:2);
    X0 = H0s(:, iH(:));
    bv = [1, -1];  br = bv(iB(:));
end
nx = size(X0, 1);  ns = size(X0, 2);

% --- Solver set-up
lb = -opts.H0_bound * ones(3, 1);  ub = -lb;
if adj, lb(4) = -2*pi;  ub(4) = 2*pi; end
nF = 2 * numel(S.t);
so = optimoptions('fminimax', 'AbsoluteMaxObjectiveCount', nF, ...
    'TypicalX', ones(nx, 1), 'FiniteDifferenceType', 'central', ...
    'MaxFunctionEvaluations', 400 * nx, 'MaxIterations', 200, ...
    'StepTolerance', 1e-7, 'Display', opts.display);

% --- Run every seed (local functions, so parfor can use them)
ctx = struct('S', S, 'cfg', cfg, 'healthy', healthy, 'opts', opts, 'lb', lb, 'ub', ub, ...
             'so', so, 'adj', adj, 'hmax', hmax);
runs = cell(1, ns);
if opts.parallel
    parfor j = 1:ns, runs{j} = one_run(X0(:, j), br(j), j, ctx); end
else
    for j = 1:ns,    runs{j} = one_run(X0(:, j), br(j), j, ctx); end
end
runs = [runs{:}];

% --- Distinct minima (same H0 and psi0 within tol_same; branch must match)
[~, o] = sort([runs.peak]);  runs_s = runs(o);
minima = runs_s([]);
for r = runs_s
    same = false;
    for q = 1:numel(minima)
        dpsi = 0;  if adj, dpsi = abs(angle(exp(1i * (r.psi0 - minima(q).psi0)))); end
        if r.branch == minima(q).branch && norm(r.H0 - minima(q).H0) < opts.tol_same && dpsi < opts.tol_same
            same = true;  minima(q).count = minima(q).count + 1;  break
        end
    end
    if ~same, r.count = 1;  minima(end + 1) = r; end %#ok<AGROW>
end
R.best = minima(1);  R.minima = minima;  R.runs = runs;
R.pair = P;  R.hmax = hmax;
if isfield(S, 'k_pass'), R.k_pass = S.k_pass; else, R.k_pass = 1; end

end

% ---- local functions: objective and one seed
function T = roll_at(x, b, c)
if c.adj, p0 = x(4); else, p0 = b; end
T = twowheel_roll(c.S, c.cfg, c.healthy, x(1:3), p0, c.opts.roll_opts);
end

function F = objective(x, b, c)
T = roll_at(x, b, c);
h = T.h / c.hmax;
h(:, T.gap) = c.opts.gap_load;
F = h(:);
end

function r = one_run(x0, b, j, c)
[x, ~, mx, flag, out] = fminimax(@(x) objective(x, b, c), x0, [], [], [], [], c.lb, c.ub, [], c.so);
cv0 = getfield_or(out, 'constrviolation', 0);
n_restart = 0;
if cv0 > c.opts.cv_tol                              % stopped short of feasible in its own
    n0 = out.funcCount;                             % epigraph: restart once from where it stopped
    [x, ~, mx, flag, out] = fminimax(@(x) objective(x, b, c), x, [], [], [], [], c.lb, c.ub, [], c.so);
    out.funcCount = out.funcCount + n0;  n_restart = 1;
end
T = roll_at(x, b, c);                               % fresh verification run
h = abs(T.h) / c.hmax;  h(:, T.gap) = NaN;
[pk, idx] = max(h(:));  [wi, ki] = ind2sub(size(h), idx);
r.H0 = x(1:3);
if c.adj, r.psi0 = angle(exp(1i * x(4)));  r.branch = 0;
else,     r.psi0 = NaN;                    r.branch = b; end
r.peak = pk;  r.peak_solver = max(mx);  r.exitflag = flag;  r.n_eval = out.funcCount;
r.constrviolation = getfield_or(out, 'constrviolation', NaN);  r.constrviolation0 = cv0;
r.n_restart = n_restart;  r.message = getfield_or(out, 'message', '');
r.seed = j;  r.bind_wheel = wi;  r.bind_t = T.t(ki) - T.t(1);
r.in_pass = isfield(c.S, 'k_pass') && ki >= c.S.k_pass;
r.psi_range = rad2deg(max(T.psi) - min(T.psi));
r.psi_dot_max = max(abs(T.psi_dot));
r.n_gap = nnz(T.gap);  r.ready = pk <= 1 && r.n_gap == 0;  r.count = 0;
end

function v = getfield_or(s, f, d)
if isfield(s, f), v = s.(f); else, v = d; end
end