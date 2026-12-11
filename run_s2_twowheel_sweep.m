%%
%RUN_S2_TWOWHEEL_SWEEP Driver for step 4b: two-wheel readiness vs pass elevation,
%   and partial service (longest servable window) where the full pass fails.
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;                    % baseline: no-spin convention, LVLH hold, 30 min slew

o.pass_file  = 's2_year_passes.mat';
o.el_targets = 30:3:90;                 % deg: one pass per target (nearest; duplicates dropped)
o.dt_ol      = 2;                       % s, pass sample step (slew: 10 s)
o.psi_ref    = 0;                       % deg, as in step 4
o.pairs      = [1 3; 1 2];              % one opposite, one adjacent (classes agreed to 0.03 h_max)
o.dir_by_class = struct('adjacent', -1, 'opposite', 1);   % as chosen on 42/58 deg; [1 -1] to retest

o.ready.n_psi    = 8;                   % as in step 4
o.ready.parallel = true;
o.window.dt_win  = 10;                  % s, window edge grid
o.window.min_len = 20;                  % s, shortest window worth serving
o.do_window      = true;
o.save_file      = 's2_twowheel_sweep.mat';   % saved after every cell; reruns resume

SW = s2_twowheel_sweep_results(cfg, o);
s2_twowheel_sweep_figs(SW, 'figs_wu');
% Later, without recomputing:  load s2_twowheel_sweep.mat;  s2_twowheel_sweep_figs(SW, 'figs_wu');