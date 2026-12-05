function SW = s2_twowheel_sweep_results(cfg, opts)
%S2_TWOWHEEL_SWEEP_RESULTS Step 4b: two-wheel readiness across pass elevation,
%   and partial service where the full pass cannot be served.
%   For each pass in the subset (one per elevation target) and each pair in
%   opts.pairs (default one opposite, 1-3, and one adjacent, 1-2: within a class
%   the pairs agreed to 0.03 h_max on the 42 and 58 deg passes):
%     - full pass: TWOWHEEL_READY (best peak, every distinct minimum)
%     - if not ready and opts.do_window: TWOWHEEL_WINDOW, the longest servable
%       contiguous window of the pass
%   Slew direction per class from opts.dir_by_class (default: opposite +1,
%   adjacent -1, the directions every pair chose on the 42 and 58 deg passes;
%   set a class to [1 -1] to try both and keep the better).
%   Saved after every cell; resumes from opts.save_file like S2_TWOWHEEL_RESULTS
%   (a cell without a window gets only the window search when do_window is on).
%
%   opts.pass_file, opts.el_targets (deg), opts.dt_ol, opts.psi_ref (deg, 0)
%   opts.dt_slew (s, default dt_ol: keep equal, see S2_TWOWHEEL_RESULTS)
%   opts.pairs (Nx2), opts.dir_by_class (struct: adjacent, opposite)
%   opts.ready  (TWOWHEEL_READY), opts.window (TWOWHEEL_WINDOW: dt_win, min_len)
%   opts.do_window (default true), opts.save_file, opts.resume (default true)
%
%   SW.cell{k, j}: pair, class, el (deg), pass_len (s), dir, peak, ready, best,
%   minima, window (TWOWHEEL_WINDOW output, or [] if ready / not run),
%   served_len (s: whole pass if ready, else the window), served_frac
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
d = struct('psi_ref', 0, 'pairs', [1 3; 1 2], ...
           'dir_by_class', struct('adjacent', -1, 'opposite', 1), 'ready', struct(), ...
           'window', struct(), 'do_window', true, 'save_file', '', 'resume', true);
if ~isfield(opts, 'dt_slew'), opts.dt_slew = opts.dt_ol; end   % uniform sampling (see S2_TWOWHEEL_RESULTS)
fn = fieldnames(d);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = d.(fn{i}); end, end
tic;
L = load(opts.pass_file);  Pall = L.Pall;
el_all = rad2deg([Pall.el_max]);  idx = [];
for e = opts.el_targets
    [~, j] = min(abs(el_all - e));
    if ~ismember(j, idx), idx(end+1) = j; end %#ok<AGROW>
end
[~, o] = sort(el_all(idx));  idx = idx(o);
P = Pall(idx);  np = numel(P);  npr = size(opts.pairs, 1);
SW.P = P;  SW.el = [P.el_max];  SW.pairs = opts.pairs;  SW.opts = opts;
SW.hmax = cfg.wheel_momentum_max;
SW.class = cell(1, npr);
for k = 1:npr
    h = false(4, 1);  h(opts.pairs(k, :)) = true;  Pk = wheel_pair(cfg, h);  SW.class{k} = Pk.class;
end
SW.cell = cell(npr, np);
if opts.resume && ~isempty(opts.save_file) && exist(opts.save_file, 'file')
    L2 = load(opts.save_file);  old = L2.SW;
    keys = {'pass_file', 'el_targets', 'pairs', 'psi_ref', 'dt_ol', 'dt_slew', 'dir_by_class'};
    if ~isfield(old.opts, 'dt_slew'), old.opts.dt_slew = 10; end   % runs before dt_slew existed used 10 s
    for i = 1:numel(keys)
        assert(isequal(old.opts.(keys{i}), opts.(keys{i})), ...
            's2_twowheel_sweep_results: %s differs from %s; delete the file to start over', keys{i}, opts.save_file);
    end
    SW.cell = old.cell;
    fprintf('s2_twowheel_sweep_results: resuming (%d of %d cells done)\n', ...
            nnz(~cellfun(@isempty, SW.cell)), numel(SW.cell));
end
fprintf('s2_twowheel_sweep_results: %d passes (el %.0f-%.0f deg) x %d pairs\n', np, ...
        min(rad2deg(SW.el)), max(rad2deg(SW.el)), npr);
wo = opts.window;  wo.dt_ol = opts.dt_ol;  wo.dt_slew = opts.dt_slew;  wo.psi_ref = opts.psi_ref;  wo.ready = opts.ready;

for j = 1:np
    p = P(j);
    for k = 1:npr
        h = false(4, 1);  h(opts.pairs(k, :)) = true;
        E = SW.cell{k, j};
        need_win = ~isempty(E) && opts.do_window && ~E.ready && isempty(E.window);
        if ~isempty(E) && ~need_win, continue; end
        if isempty(E)                                         % full pass
            E = struct('pair', opts.pairs(k, :), 'class', SW.class{k}, 'el', rad2deg(p.el_max), ...
                       'pass_len', p.t_end - p.t_start, 'window', []);
            dirs = opts.dir_by_class.(E.class);  pk = inf(1, numel(dirs));  Rd = cell(1, numel(dirs));
            for q = 1:numel(dirs)
                c = cfg;  ps = deg2rad(opts.psi_ref);  c.ref.roll_fun = @(t) ps;  c.acq.dir = dirs(q);
                S = env_momentum(acquire_samples(p, c, opts.dt_ol, opts.dt_slew), c);
                Rd{q} = twowheel_ready(S, cfg, h, opts.ready);  pk(q) = Rd{q}.best.peak;
            end
            [~, qb] = min(pk);  R = Rd{qb};
            E.dir = dirs(qb);  E.peak = R.best.peak;  E.ready = R.best.ready;
            E.best = R.best;  E.minima = R.minima;
        end
        if opts.do_window && ~E.ready                         % partial service
            E.window = twowheel_window(p, cfg, h, E.dir, wo);
        end
        if E.ready, E.served_len = E.pass_len;
        elseif ~isempty(E.window), E.served_len = E.window.len;
        else, E.served_len = NaN; end
        E.served_frac = E.served_len / E.pass_len;
        SW.cell{k, j} = E;
        wtxt = '';
        if ~isempty(E.window)
            wtxt = sprintf(', window %.0f-%.0f s of %.0f (%.0f%%), %d solves', E.window.t_a, E.window.t_b, ...
                           E.pass_len, 100 * E.window.frac, E.window.n_solve);
            if ~isempty(E.window.violations), wtxt = [wtxt ' [MONOTONICITY VIOLATION]']; end %#ok<AGROW>
        end
        fprintf('  el %4.1f pair %d-%d %-8s: peak %.3f (%s)%s, %.0f s\n', E.el, E.pair, E.class, E.peak, ...
                ternary(E.ready, 'ready', 'not ready'), wtxt, toc);
        if ~isempty(opts.save_file), save(opts.save_file, 'SW'); end
    end
end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end