function TW = s2_twowheel_results(cfg, opts)
%S2_TWOWHEEL_RESULTS Step 4: readiness with two wheels lost (stopped), roll free.
%   For each pass in the subset and each of the six surviving pairs:
%     - the normal's path over slew + pass, from the acquisition reference at
%       reference roll opts.psi_ref and each slew direction in opts.dirs (the
%       reference roll only shapes the normal's slew path; the two-wheel roll is
%       re-solved by TWOWHEEL_ROLL)
%     - TWOWHEEL_READY: every distinct least-loaded minimum, best kept
%     - the slew direction with the lower best peak is kept; both are stored
%     - TWOWHEEL_RADIUS around the best minimum (if ready)
%     - the best minimum's roll and wheel trajectories (for plots)
%     - for context, the single-failure radius and centre for each of the two
%       lost wheels on its own (extended domain, same samples)
%   Saved after every pass.
%
%   opts.pass_file, opts.el_targets (deg), opts.dt_ol   pass subset, as in step 3
%   opts.dt_slew (s, default dt_ol): slew sample step. Keep it equal to dt_ol:
%     an opposite pair's roll rate is a finite difference of the solved roll,
%     and a change in spacing at the pass start puts a spurious step (up to
%     ~0.2 N m s) in the wheel momenta there (Dec 5 check).
%   opts.psi_ref (deg, default 0), opts.dirs (default [1 -1])
%   opts.ready  options for TWOWHEEL_READY;  opts.radius  for TWOWHEEL_RADIUS
%   opts.do_radius (default true), opts.save_file
%   opts.resume (default true): if save_file exists, load it and only do what is
%     missing. Finished (pass, pair) cells are skipped; a ready cell without a
%     radius gets only its radius computed when do_radius is true. So you can
%     run with do_radius = false, look, then rerun with do_radius = true. The
%     file is saved after every pair, so an interrupted run loses at most one.
%     Changing pass_file, el_targets, dirs, psi_ref or dt_ol between runs is
%     refused (the stored cells would not match); delete the file to start over.
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
d = struct('psi_ref', 0, 'dirs', [1 -1], 'ready', struct(), 'radius', struct(), ...
           'do_radius', true, 'save_file', '', 'resume', true);
if ~isfield(opts, 'dt_slew'), opts.dt_slew = opts.dt_ol; end   % uniform sampling (see note below)
fn = fieldnames(d);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = d.(fn{i}); end, end
tic;
L = load(opts.pass_file);  Pall = L.Pall;
el_all = rad2deg([Pall.el_max]);  idx = [];
for e = opts.el_targets
    [~, j] = min(abs(el_all - e));
    if ~ismember(j, idx), idx(end+1) = j; end %#ok<AGROW>
end
P = Pall(idx);  np = numel(P);
pairs = nchoosek(1:4, 2);  npr = size(pairs, 1);
TW.P = P;  TW.el = [P.el_max];  TW.pairs = pairs;  TW.opts = opts;
TW.hmax = cfg.wheel_momentum_max;  TW.T_orb = 2*pi / cfg.n;
TW.class = cell(1, npr);
for k = 1:npr
    h = false(4, 1);  h(pairs(k, :)) = true;  Pk = wheel_pair(cfg, h);  TW.class{k} = Pk.class;
end
TW.cell = cell(npr, np);
if opts.resume && ~isempty(opts.save_file) && exist(opts.save_file, 'file')
    L2 = load(opts.save_file);  old = L2.TW;
    keys = {'pass_file', 'el_targets', 'dirs', 'psi_ref', 'dt_ol', 'dt_slew'};
    if ~isfield(old.opts, 'dt_slew'), old.opts.dt_slew = 10; end   % runs before dt_slew existed used 10 s
    for i = 1:numel(keys)
        assert(isequal(old.opts.(keys{i}), opts.(keys{i})), ...
            's2_twowheel_results: %s differs from %s; delete the file to start over', keys{i}, opts.save_file);
    end
    TW.cell = old.cell;
    fprintf('s2_twowheel_results: resuming from %s (%d of %d cells done)\n', opts.save_file, ...
            nnz(~cellfun(@isempty, TW.cell)), numel(TW.cell));
end
fprintf('s2_twowheel_results: %d passes x %d pairs\n', np, npr);

for j = 1:np
    p = P(j);
    todo = cellfun(@isempty, TW.cell(:, j));
    if opts.do_radius
        needR = cellfun(@(E) ~isempty(E) && E.ready && isempty(E.Q), TW.cell(:, j));
    else
        needR = false(npr, 1);
    end
    if ~any(todo | needR), continue; end
    Sd = cell(1, numel(opts.dirs));
    for q = 1:numel(opts.dirs)
        c = cfg;  ps = deg2rad(opts.psi_ref);
        c.ref.roll_fun = @(t) ps;  c.acq.dir = opts.dirs(q);
        Sd{q} = env_momentum(acquire_samples(p, c, opts.dt_ol, opts.dt_slew), c);
    end
    for k = 1:npr
        h = false(4, 1);  h(pairs(k, :)) = true;
        if needR(k)                                          % radius only, on a finished cell
            E = TW.cell{k, j};  S = Sd{opts.dirs == E.dir};
            E.Q = twowheel_radius(S, cfg, h, E.best, opts.radius);  E.radius = E.Q.radius;
            TW.cell{k, j} = E;
            fprintf('  pass %d pair %d-%d: radius %.2f N m s (added), %.0f s\n', j, pairs(k, :), E.radius, toc);
            if ~isempty(opts.save_file), save(opts.save_file, 'TW'); end
            continue
        end
        if ~todo(k), continue; end
        E = struct();  E.pair = pairs(k, :);  E.class = TW.class{k};
        E.by_dir = cell(1, numel(opts.dirs));  pk = inf(1, numel(opts.dirs));
        for q = 1:numel(opts.dirs)
            R = twowheel_ready(Sd{q}, cfg, h, opts.ready);
            E.by_dir{q} = R;  pk(q) = R.best.peak;
        end
        [~, qb] = min(pk);  S = Sd{qb};  R = E.by_dir{qb};
        E.dir = opts.dirs(qb);  E.best = R.best;  E.minima = R.minima;
        E.peak = R.best.peak;  E.ready = R.best.ready;
        E.margin = (1 - R.best.peak) * TW.hmax;              % N m s; negative = not ready
        E.prebias = norm(R.best.H0);
        % trajectories at the best minimum
        if strcmp(E.class, 'adjacent'), p0 = R.best.psi0; else, p0 = R.best.branch; end
        ro = struct();  if isfield(opts.ready, 'roll_opts'), ro = opts.ready.roll_opts; end
        T = twowheel_roll(S, cfg, h, R.best.H0, p0, ro);
        E.traj = struct('t', T.t - T.t(1), 'psi', T.psi, 'psi_dot', T.psi_dot, 'h', T.h, ...
                        'k_pass', S.k_pass, 'gap', T.gap);
        % radius
        E.radius = NaN;  E.Q = [];
        if opts.do_radius && E.ready
            E.Q = twowheel_radius(S, cfg, h, R.best, opts.radius);  E.radius = E.Q.radius;
        end
        % single-failure context: each lost wheel on its own
        lost = find(~h)';  E.single = struct('wheel', {}, 'radius', {}, 'center', {});
        for w = lost
            h3 = true(4, 1);  h3(w) = false;
            M = domain_metrics(domain_constraints(S, cfg, h3, 'nullspace'), S, cfg);
            E.single(end+1) = struct('wheel', w, 'radius', M.radius, 'center', M.center);
        end
        TW.cell{k, j} = E;
        fprintf('  pass %d (el %.0f) pair %d-%d %-8s: peak %.3f (%s), %d minima, radius %.2f N m s, %.0f s\n', ...
            j, rad2deg(p.el_max), pairs(k, :), E.class, E.peak, ternary(E.ready, 'ready', 'not ready'), ...
            numel(E.minima), E.radius, toc);
        if ~isempty(opts.save_file), save(opts.save_file, 'TW'); end
    end
end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end