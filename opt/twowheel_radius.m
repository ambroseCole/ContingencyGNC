function Q = twowheel_radius(S, cfg, healthy, m, opts)
%TWOWHEEL_RADIUS How far H0 can move from a two-wheel ready state and stay ready.
%   From the centre m (a minimum from TWOWHEEL_READY), bisect along a set of
%   directions in H0 for the largest step s with a ready state at H0 + s d.
%   At every trial point the roll is re-solved: adjacent pair, FMINIMAX over
%   psi0 alone, seeded from the last ready psi0 on that ray and from the
%   opposite side of the circle; opposite pair, both branches. Radius = the
%   smallest step over the directions. This is an estimate: it assumes the
%   ready set is star-shaped around the centre, so every ray is also checked
%   at 1/4, 1/2 and 3/4 of its step; a failure there is flagged (non_star).
%
%   opts.n_dir     'cube' (26: faces, edges, corners; default) or a 3xN matrix
%   opts.s_start   first step, N m s (default 0.25 h_max)
%   opts.s_max     largest step tried (default 3 h_max)
%   opts.tol       bisection tolerance, N m s (default 0.01 h_max)
%   opts.roll_opts passed to TWOWHEEL_ROLL
%
%   Output Q: radius (N m s; NaN if the centre itself is not ready), s (1xN
%   step per direction; s_max if no boundary found), dirs (3xN), bind_dir (the
%   direction giving the radius), non_star (1xN logical), n_eval (roll runs),
%   capped (1xN: no boundary found before s_max)
if nargin < 5, opts = struct(); end
hm = cfg.wheel_momentum_max;
d = struct('n_dir', 'cube', 's_start', 0.25 * hm, 's_max', 3 * hm, 'tol', 0.01 * hm, ...
           'roll_opts', struct());
fn = fieldnames(d);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = d.(fn{i}); end, end
P = wheel_pair(cfg, healthy);  adj = strcmp(P.class, 'adjacent');
if ischar(opts.n_dir)
    [a, b, c] = ndgrid(-1:1);  D = [a(:), b(:), c(:)]';  D(:, all(D == 0)) = [];
    D = D ./ vecnorm(D);
else
    D = opts.n_dir ./ vecnorm(opts.n_dir);
end
nd = size(D, 2);
Q.dirs = D;  Q.s = nan(1, nd);  Q.non_star = false(1, nd);  Q.capped = false(1, nd);
Q.n_eval = 0;
so = optimoptions('fminimax', 'AbsoluteMaxObjectiveCount', 2 * numel(S.t), ...
    'TypicalX', 1, 'FiniteDifferenceType', 'central', 'MaxIterations', 100, 'Display', 'off');
if ~m.ready, Q.radius = NaN;  Q.bind_dir = NaN;  return; end

for j = 1:nd
    guess = m.psi0;
    [ok_s, guess] = ready_at(m.H0 + opts.s_start * D(:, j), guess);
    lo = 0;  hi = opts.s_start;
    if ok_s                                      % grow until not ready
        lo = hi;
        while true
            hi = min(2 * lo, opts.s_max);
            [ok_s, g2] = ready_at(m.H0 + hi * D(:, j), guess);
            if ~ok_s, break; end
            lo = hi;  guess = g2;
            if hi >= opts.s_max, Q.capped(j) = true; break; end
        end
    end
    if ~Q.capped(j)
        while hi - lo > opts.tol                 % bisection
            mid = 0.5 * (lo + hi);
            [ok_s, g2] = ready_at(m.H0 + mid * D(:, j), guess);
            if ok_s, lo = mid;  guess = g2; else, hi = mid; end
        end
    end
    Q.s(j) = lo;
    for f = [0.25 0.5 0.75]                      % star-shape check
        if lo > 0 && ~ready_at(m.H0 + f * lo * D(:, j), m.psi0), Q.non_star(j) = true; end
    end
end
[Q.radius, jb] = min(Q.s);  Q.bind_dir = D(:, jb);

    function [ok, psi_best] = ready_at(H0, psi_guess)
        if adj
            seeds = [psi_guess, psi_guess + pi];  pk = inf;  psi_best = psi_guess;
            for s0 = seeds
                [x, fv] = fminimax(@(x) F(H0, x), s0, [], [], [], [], -2*pi, 2*pi, [], so);
                if max(abs(fv)) < pk, pk = max(abs(fv));  psi_best = angle(exp(1i * x)); end
            end
            T = twowheel_roll(S, cfg, healthy, H0, psi_best, opts.roll_opts);  Q.n_eval = Q.n_eval + 1;
            ok = ~any(T.gap) && T.peak <= 1;
        else
            ok = false;  psi_best = psi_guess;
            for br = [1 -1]
                T = twowheel_roll(S, cfg, healthy, H0, br, opts.roll_opts);  Q.n_eval = Q.n_eval + 1;
                if ~any(T.gap) && T.peak <= 1, ok = true; return; end
            end
        end
    end
    function v = F(H0, x)
        T = twowheel_roll(S, cfg, healthy, H0, x, opts.roll_opts);  Q.n_eval = Q.n_eval + 1;
        h = T.h / hm;  h(:, T.gap) = 10;  v = h(:);
    end
end