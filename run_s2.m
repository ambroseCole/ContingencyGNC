%RUN_S2 Example driver for the first S2 figures. Edit the config line and options.
cfg = mirror_rw250();          % your mirror config, with cfg.ref.type = 'track'
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;

opts.t_search  = [0, 7*86400];        % s: one week of passes (F4 uses all of them)
opts.el_target = deg2rad(42);         % F1-F3 and F5 use the pass closest to this
opts.dt_ol     = 1;                   % s, open-loop sample step
opts.grid_n    = 151;                 % F2 slice resolution (points per side)
opts.psi_deg   = 0:5:360;             % F5 roll offsets, deg
opts.save_file = 's2_results.mat';

R = s2_results(cfg, opts);            % compute and save (a few minutes)
s2_plots(R, 'figs_s2');               % plot; second argument also saves PNGs
% Later, without recomputing:  load s2_results.mat;  s2_plots(R);