function G = twowheel_grid_check(S, cfg, healthy, best, opts)
%TWOWHEEL_GRID_CHECK Brute-force check that TWOWHEEL_READY found the global minimum.
%   Evaluates the peak load on a regular grid over H0 (and psi0 for an
%   adjacent pair; both branches for an opposite pair), then polishes the
%   lowest well-separated grid points with FMINIMAX. If nothing beats best.peak
%   by more than opts.tol_beat, the seeded search is confirmed for this case.
%
%   best   the minimum to check (TW.cell{k,j}.best), used for the report and to
%          centre the grid (opts.center = 'best', default) or not ('zero')
%   opts.half   grid half-width per H0 component, N m s (default 2 h_max)
%   opts.step   H0 grid step, N m s (default 0.25 h_max)
%   opts.n_psi  psi0 grid points over the circle (adjacent; default 12)
%   opts.n_polish  grid points to polish (default 10; at least opts.sep apart)
%   opts.sep    minimum separation between polished points, N m s (default 0.5 h_max)
%   opts.tol_beat  (default 0.005)
%   opts.parallel  parfor over grid points (default true)
%   opts.roll_opts passed to TWOWHEEL_ROLL
%
%   Output G: H0 grid axes (g1, g2, g3), psi grid, peak (grid array:
%   n1 x n2 x n3 x n_psi, or x 2 branches), grid_min (value and point),
%   polished (struct array: start, H0, psi0/branch, peak, exitflag,
%   constrviolation), beat (logical: a polished point beat best.peak),
%   best_peak (the value being checked), n_eval, time_s.
if nargin < 5, opts = struct(); end
hm = cfg.wheel_momentum_max;
d = struct('center', 'best', 'half', 2 * hm, 'step', 0.25 * hm, 'n_psi', 12, 'n_polish', 10, ...
           'sep', 0.5 * hm, 'tol_beat', 0.005, 'parallel', true, 'roll_opts', struct());
fn = fieldnames(d);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = d.(fn{i}); end, end
P = wheel_pair(cfg, healthy);  adj = strcmp(P.class, 'adjacent');
c0 = zeros(3, 1);  if strcmp(opts.center, 'best'), c0 = best.H0; end
ax = -opts.half:opts.step:opts.half;
g1 = c0(1) + ax;  g2 = c0(2) + ax;  g3 = c0(3) + ax;
if adj, psis = (0:opts.n_psi - 1) / opts.n_psi * 2*pi - pi; else, psis = [1, -1]; end
[I1, I2, I3, I4] = ndgrid(1:numel(g1), 1:numel(g2), 1:numel(g3), 1:numel(psis));
N = numel(I1);  pk = nan(N, 1);
tic;
ro = opts.roll_opts;  G1 = g1;  G2 = g2;  G3 = g3;  PS = psis;
if opts.parallel
    parfor n = 1:N
        T = twowheel_roll(S, cfg, healthy, [G1(I1(n)); G2(I2(n)); G3(I3(n))], PS(I4(n)), ro);
        pk(n) = T.peak + 10 * any(T.gap);
    end
else
    for n = 1:N
        T = twowheel_roll(S, cfg, healthy, [G1(I1(n)); G2(I2(n)); G3(I3(n))], PS(I4(n)), ro);
        pk(n) = T.peak + 10 * any(T.gap);
    end
end
G.g1 = g1;  G.g2 = g2;  G.g3 = g3;  G.psi = psis;
G.peak = reshape(pk, size(I1));
[v, n] = min(pk);
G.grid_min = struct('peak', v, 'H0', [g1(I1(n)); g2(I2(n)); g3(I3(n))], 'psi', psis(I4(n)));

% polish the lowest well-separated grid points
[~, o] = sort(pk);  starts = zeros(4, 0);
for n = o'
    h0 = [g1(I1(n)); g2(I2(n)); g3(I3(n))];
    if isempty(starts) || all(vecnorm(starts(1:3, :) - h0) >= opts.sep | starts(4, :) ~= psis(I4(n)))
        starts(:, end + 1) = [h0; psis(I4(n))]; %#ok<AGROW>
    end
    if size(starts, 2) >= opts.n_polish, break; end
end
nx = 3 + adj;  hb = 5 * hm;
lb = -hb * ones(nx, 1);  ub = -lb;  if adj, lb(4) = -2*pi;  ub(4) = 2*pi; end
so = optimoptions('fminimax', 'AbsoluteMaxObjectiveCount', 2 * numel(S.t), 'TypicalX', ones(nx, 1), ...
    'FiniteDifferenceType', 'central', 'MaxFunctionEvaluations', 400 * nx, 'Display', 'off');
G.polished = struct('start', {}, 'H0', {}, 'psi0', {}, 'branch', {}, 'peak', {}, 'exitflag', {}, 'constrviolation', {});
for i = 1:size(starts, 2)
    if adj, x0 = starts(:, i); b = 0; else, x0 = starts(1:3, i); b = starts(4, i); end
    f = @(x) obj(x, b, adj, S, cfg, healthy, ro, hm);
    [x, ~, ~, flag, out] = fminimax(f, x0, [], [], [], [], lb, ub, [], so);
    if adj, p0 = x(4); else, p0 = b; end
    T = twowheel_roll(S, cfg, healthy, x(1:3), p0, ro);
    cv = NaN;  if isfield(out, 'constrviolation'), cv = out.constrviolation; end
    G.polished(end + 1) = struct('start', starts(:, i), 'H0', x(1:3), 'psi0', adj * angle(exp(1i * p0)), ...
        'branch', ~adj * b, 'peak', T.peak + 10 * any(T.gap), 'exitflag', flag, 'constrviolation', cv);
end
G.best_peak = best.peak;
G.beat = any([G.polished.peak] < best.peak - opts.tol_beat);
G.n_eval = N;  G.time_s = toc;
fprintf('grid check, pair %d-%d (%s): %d grid points, grid min %.3f, best polished %.3f, seeded best %.3f -> %s (%.0f s)\n', ...
    P.idx, P.class, N, v, min([G.polished.peak]), best.peak, ...
    ifelse(G.beat, 'BEATEN: the seeded search missed a lower minimum', 'confirmed'), G.time_s);
end

function F = obj(x, b, adj, S, cfg, healthy, ro, hm)
%OBJ Peak-load objective for FMINIMAX (local function, so parfor is allowed above).
if adj, p0 = x(4); else, p0 = b; end
T = twowheel_roll(S, cfg, healthy, x(1:3), p0, ro);
h = T.h / hm;  h(:, T.gap) = 10;  F = h(:);
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end