function SZ = s2_size_results(cfg, opts)
%S2_SIZE_RESULTS Step 3: sizing toward the readiness boundary.
%   Wheel capacity h_max and body inertia I are scaled (h_max * h_scale,
%   I * I_scale) over a set of combinations: a 1-D line in the ratio
%   kappa = I_scale / h_scale (h_max scaled down at fixed I) plus a coarse 2-D
%   grid that scales I up as well, to check that results collapse onto kappa.
%   Scaling argument (no environment): scaling I, H0 and h_max together leaves
%   every constraint unchanged, so radius / h_max depends only on kappa. The
%   environment and the magnetorquer recovery break this; the grid shows how much.
%   For each pass in the subset, each combination, and each failure case, the
%   roll and slew direction are chosen per case. Cases:
%     healthy
%     stopped : each single wheel lost with zero stuck momentum  -> worst over wheels
%     stuck   : each single wheel lost, stuck at +/- h_max (scaled) -> worst over wheels and sign
%   Recorded per (pass, combination): ready radius, pre-bias distance |centre of D|
%   and recovery time from zero momentum, for healthy and for the worst stopped
%   and worst stuck cases (recovery computed for the worst case only).
%
%   opts.combos     n x 2 [h_scale, I_scale]
%   opts.pass_file, opts.el_targets, opts.dt_ol    pass subset, as in S2_STUCK_RESULTS
%   opts.psi_coarse, opts.psi_fine_span, opts.psi_fine_step
%   opts.T_max, opts.dt_rec, opts.n_dir
%   opts.save_file  saved after every pass
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
tic;
N  = size(cfg.W, 2);
cb = opts.combos;  nb = size(cb, 1);

L = load(opts.pass_file);  Pall = L.Pall;
el_all = rad2deg([Pall.el_max]);  idx = [];
for e = opts.el_targets
    [~, j] = min(abs(el_all - e));
    if ~ismember(j, idx), idx(end+1) = j; end %#ok<AGROW>
end
P = Pall(idx);  np = numel(P);
SZ.P = P;  SZ.el = [P.el_max];  SZ.combos = cb;  SZ.kappa = cb(:, 2) ./ cb(:, 1);
SZ.hmax0 = cfg.wheel_momentum_max;  SZ.T_orb = 2*pi / cfg.n;  SZ.opts = opts;
names = {'healthy', 'stopped', 'stuck'};
for n = 1:3
    SZ.(names{n}).radius = nan(nb, np);  SZ.(names{n}).cdist = nan(nb, np);
    SZ.(names{n}).Tzero  = nan(nb, np);  SZ.(names{n}).which = cell(nb, np);
end
fprintf('s2_size_results: %d passes x %d combinations\n', np, nb);

for j = 1:np
    p = P(j);
    Rcache = containers.Map('KeyType', 'char', 'ValueType', 'any');   % reference samples (independent of I, h_max)
    for b = 1:nb
        c = cfg;
        c.I = cfg.I * cb(b, 2);
        c.wheel_momentum_max = cfg.wheel_momentum_max * cb(b, 1);
        hm = c.wheel_momentum_max;
        Ecache = containers.Map('KeyType', 'char', 'ValueType', 'any');  % with environment (depends on I)
        getS = @(psi, d) samples(psi, d, p, c, opts.dt_ol, Rcache, Ecache);
        % Cases: {healthy mask, h_f0, group}
        cases = {true(N, 1), zeros(0, 1), 1};
        for i = 1:N
            h = true(N, 1);  h(i) = false;
            cases(end+1, :) = {h, 0, 2};   %#ok<AGROW>
            cases(end+1, :) = {h, +hm, 3}; %#ok<AGROW>
            cases(end+1, :) = {h, -hm, 3}; %#ok<AGROW>
        end
        nc = size(cases, 1);
        grid = [];
        for d = [1 -1], for psi = opts.psi_coarse, grid(end+1, :) = [psi, d]; end, end %#ok<AGROW>
        Rg = nan(nc, size(grid, 1));
        for g = 1:size(grid, 1)
            S = getS(grid(g, 1), grid(g, 2));
            for k = 1:nc, Rg(k, g) = radius_of(S, c, cases{k, 1}, cases{k, 2}); end
        end
        best = nan(nc, 3);                              % [radius psi dir]
        for k = 1:nc
            [~, g] = max(Rg(k, :));
            cand = grid(g, 1) + (-opts.psi_fine_span : opts.psi_fine_step : opts.psi_fine_span);
            r = arrayfun(@(x) radius_of(getS(x, grid(g, 2)), c, cases{k, 1}, cases{k, 2}), cand);
            [rb, ib] = max(r);
            best(k, :) = [rb, mod(cand(ib), 360), grid(g, 2)];
        end
        Rs = recovery_support(p, c, opts);
        for n = 1:3
            ks = find([cases{:, 3}] == n);
            [~, w] = min(best(ks, 1));  k = ks(w);      % worst case in the group (healthy: the only one)
            S  = getS(best(k, 2), best(k, 3));
            Cd = domain_constraints(S, c, cases{k, 1}, 'minnorm', cases{k, 2});
            M  = domain_metrics(Cd, S, c, cases{k, 2});
            o  = recovery_time(zeros(3, 1), Cd, Rs, c, cases{k, 1}, cases{k, 2});
            SZ.(names{n}).radius(b, j) = M.radius;
            SZ.(names{n}).cdist(b, j)  = norm(M.center);
            SZ.(names{n}).Tzero(b, j)  = o.Tstar;
            SZ.(names{n}).which{b, j}  = struct('wheel', find(~cases{k, 1}), 'h_f0', cases{k, 2}, ...
                                               'psi', best(k, 2), 'dir', best(k, 3));
        end
    end
    fprintf('s2_size_results: pass %d/%d (el %.0f deg) done, %.0f s\n', j, np, rad2deg(SZ.el(j)), toc);
    if isfield(opts, 'save_file') && ~isempty(opts.save_file), save(opts.save_file, 'SZ'); end
end
end

function S = samples(psi, dir, p, c, dt, Rcache, Ecache)
key = sprintf('%.3f_%d', mod(psi, 360), dir);
if isKey(Ecache, key), S = Ecache(key); return; end
if isKey(Rcache, key)
    S = Rcache(key);
else
    ps = deg2rad(psi);
    c.ref.roll_fun = @(t) ps;
    c.acq.dir = dir;
    S = acquire_samples(p, c, dt);
    Rcache(key) = S;
end
ps = deg2rad(psi);
c.ref.roll_fun = @(t) ps;
c.acq.dir = dir;
S = env_momentum(S, c);                                 % gravity gradient depends on I
Ecache(key) = S;
end

function r = radius_of(S, c, healthy, h_f0)
M = domain_metrics(domain_constraints(S, c, healthy, 'minnorm', h_f0), S, c, h_f0);
r = M.radius;
end