%RUN_S2_TWOWHEEL_CHECK Credibility checks on step 4 (after RUN_S2_TWOWHEEL).
%   Brute-grid check of the seeded search on three cases:
%     58 deg, pair 2-3 (adjacent; also the verify-mismatch case)
%     42 deg, pair 1-3 (opposite)
%     58 deg, pair 1-3 (opposite)
%   Same cfg and samples as RUN_S2_TWOWHEEL. Results saved to s2_twowheel_check.mat.
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;
load s2_twowheel.mat                                % TW
cases = [58 2 3; 42 1 3; 58 1 3];                   % el (deg), surviving pair
go.half = 2 * cfg.wheel_momentum_max;               % +-8 N m s around the seeded best
go.step = 0.25 * cfg.wheel_momentum_max;            % 1 N m s
go.n_psi = 12;                                      % 30 deg (adjacent)
GC = cell(1, size(cases, 1));
for i = 1:size(cases, 1)
    [~, j] = min(abs(rad2deg(TW.el) - cases(i, 1)));
    k = find(all(TW.pairs == cases(i, 2:3), 2));
    E = TW.cell{k, j};
    c = cfg;  ps = deg2rad(TW.opts.psi_ref);
    c.ref.roll_fun = @(t) ps;  c.acq.dir = E.dir;
    dts = 10;  if isfield(TW.opts, 'dt_slew'), dts = TW.opts.dt_slew; end   % as the run sampled it
    S = env_momentum(acquire_samples(TW.P(j), c, TW.opts.dt_ol, dts), c);
    h = false(4, 1);  h(cases(i, 2:3)) = true;
    GC{i} = twowheel_grid_check(S, cfg, h, E.best, go);
    save s2_twowheel_check.mat GC cases
end