%RUN_S2_READY Example driver: readiness and recovery on the extended domain (F6).
cfg = mirror_rw250   ();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;                    % s, acquisition slew (default decided Nov 29)

o.t_search    = [0, 7*86400];
o.el_target   = deg2rad(42);
o.dt_ol       = 2;                      % s, pass sampling (the slew is sampled every 10 s)
o.grid_n_fill = 151;                    % slice resolution for D's boundary
o.grid_n      = 31;                     % slice resolution for T* (5 x 31^2 recovery_time calls)
o.T_max       = 3 * 2*pi/cfg.n;         % s, up to three orbits of recovery
o.dt_rec      = 30;                     % s
o.n_dir       = 200;
o.save_file   = 's2_ready.mat';

[R, R6] = s2_ready_results(cfg, o);
%load s2_ready.mat;
s2_recovery_plots(R, R6, 'figs_s2');
% Later, without recomputing:  load s2_ready.mat;  s2_recovery_plots(R, R6);