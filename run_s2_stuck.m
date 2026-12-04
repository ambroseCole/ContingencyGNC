%RUN_S2_STUCK Example driver for step 1: a failed wheel that keeps spinning (F9, F9b).
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;                    % baseline: no-spin convention, LVLH hold, 30 min slew

o.t_search      = [0, 365*86400];
o.pass_file     = 's2_year_passes.mat'; % reuses the year's cached pass list
o.el_targets    = [30 40 50 60 70 85];  % deg: pass subset (also reused for step 3)
o.h_vals        = linspace(-cfg.wheel_momentum_max, cfg.wheel_momentum_max, 9);   % 1 N m s steps for 4 N m s
o.dt_ol         = 2;
o.T_max         = 3 * 2*pi/cfg.n;
o.dt_rec        = 30;
o.n_dir         = 200;
o.psi_coarse    = 0:30:330;
o.psi_fine_span = 15;
o.psi_fine_step = 5;
o.save_file     = 's2_stuck.mat';       % saved after every pass

ST = s2_stuck_results(cfg, o);
s2_stuck_plots(ST, 'figs_s2');
% Later, without recomputing:  load s2_stuck.mat;  s2_stuck_plots(ST);