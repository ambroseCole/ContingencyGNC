function W = twowheel_window(p, cfg, healthy, dir, opts)
%TWOWHEEL_WINDOW Longest part of a pass that two surviving wheels can serve.
%   Partial service: the reflector serves only a contiguous window [t_a, t_b]
%   inside the pass. The acquisition slew (cfg.acq.T_s) ends at t_a, the normal
%   is tracked over [t_a, t_b], and nothing is asked of the attitude after t_b.
%   H0 is defined at the slew start, t_a - T_s. A window counts as servable if
%   TWOWHEEL_READY finds a ready state for it (best peak <= 1, no gaps).
%   This is the same problem as a full pass with p.t_start, p.t_end replaced by
%   t_a, t_b, so every tool upstream is reused unchanged.
%
%   Search: window edges on a grid over the pass (opts.dt_win), minimum length
%   opts.min_len. Two-pointer sweep: for each start, the end is pushed as late as
%   it stays servable; then the start moves on. This needs only ~2N readiness
%   solves for N grid points, and finds the longest window if shrinking a
%   servable window keeps it servable. That assumption is checked: every tested
%   window is kept, and W.violations lists any unservable window that sits
%   inside a servable one (should be empty).
%
%   Inputs
%     p        pass (from FIND_PASSES; uses t_start, t_end)
%     healthy  4x1 logical mask, two true
%     dir      slew direction (+1 / -1)
%     opts.dt_win   window edge grid, s (default 10)
%     opts.min_len  shortest window, s (default 20)
%     opts.dt_ol    pass sample step for ACQUIRE_SAMPLES, s (default 2)
%     opts.dt_slew  slew sample step, s (default dt_ol; keep equal)
%     opts.psi_ref  reference roll, deg (shapes only the slew's normal path; default 0)
%     opts.ready    options for TWOWHEEL_READY
%
%   Output W
%     t_a, t_b    the longest servable window, s from the pass start (NaN if none)
%     len, frac   its length (s) and fraction of the pass
%     best        TWOWHEEL_READY's best minimum for that window
%     pass_len    pass duration, s
%     tested      table-like struct array: a, b (s from pass start), peak, ready
%     violations  [a_out b_out a_in b_in] rows: an unservable window inside a
%                 servable one (monotonicity check; expect none)
%     n_solve     readiness solves used
if nargin < 5, opts = struct(); end
d = struct('dt_win', 10, 'min_len', 20, 'dt_ol', 2, 'dt_slew', [], 'psi_ref', 0, 'ready', struct());
fn = fieldnames(d);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = d.(fn{i}); end, end
if isempty(opts.dt_slew), opts.dt_slew = opts.dt_ol; end
tg = p.t_start:opts.dt_win:p.t_end;
if tg(end) < p.t_end, tg(end + 1) = p.t_end; end
n = numel(tg);  m = max(1, ceil(opts.min_len / opts.dt_win));
c = cfg;  ps = deg2rad(opts.psi_ref);  c.ref.roll_fun = @(t) ps;  c.acq.dir = dir;
memo = containers.Map('KeyType', 'char', 'ValueType', 'any');
W.pass_len = p.t_end - p.t_start;
W.tested = struct('a', {}, 'b', {}, 'peak', {}, 'ready', {});
W.n_solve = 0;
best_len = -inf;  W.t_a = NaN;  W.t_b = NaN;  W.best = [];

i = 1;  j = 1 + m;
while j <= n && i <= n - m
    [ok, R] = servable(i, j);
    if ok
        if tg(j) - tg(i) > best_len
            best_len = tg(j) - tg(i);  W.t_a = tg(i) - p.t_start;  W.t_b = tg(j) - p.t_start;
            W.best = R.best;
        end
        j = j + 1;                                   % try a later end
    else
        i = i + 1;                                   % drop the start
        j = max(j, i + m);
    end
end
W.len = max(best_len, 0);  if isnan(W.t_a), W.len = 0; end
W.frac = W.len / W.pass_len;

% monotonicity check: an unservable tested window inside a servable one
T = W.tested;  W.violations = zeros(0, 4);
for u = find(~[T.ready])
    for v = find([T.ready])
        if T(u).a >= T(v).a && T(u).b <= T(v).b
            W.violations(end + 1, :) = [T(u).a, T(u).b, T(v).a, T(v).b];
        end
    end
end

    function [ok, R] = servable(ii, jj)
        key = sprintf('%d_%d', ii, jj);
        if isKey(memo, key), R = memo(key); else
            pw = p;  pw.t_start = tg(ii);  pw.t_end = tg(jj);
            S = env_momentum(acquire_samples(pw, c, opts.dt_ol, opts.dt_slew), c);
            R = twowheel_ready(S, cfg, healthy, opts.ready);
            memo(key) = R;  W.n_solve = W.n_solve + 1;
            W.tested(end + 1) = struct('a', tg(ii) - p.t_start, 'b', tg(jj) - p.t_start, ...
                                       'peak', R.best.peak, 'ready', R.best.ready);
        end
        ok = R.best.ready;
    end
end