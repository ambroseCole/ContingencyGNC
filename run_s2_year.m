%RUN_S2_YEAR Example driver for step 4: readiness over a year (F8).
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;                    % fixed baselines: LVLH hold, 30 min slew, 30 deg el_min, 40 N target

o.t_search      = [0, 365*86400];       % one year after the epoch
o.pass_mode     = 'weekly';             % 'weekly' (~52 passes, ~1-2 h) or 'all' (~365 passes, several hours)
o.pass_file     = 's2_year_passes.mat'; % cache of the year's pass list
o.dt_ol         = 2;
o.T_max         = 3 * 2*pi/cfg.n;
o.dt_rec        = 30;
o.n_dir         = 200;
o.psi_coarse    = 0:30:330;             % deg, coarse roll grid (both slew directions)
o.psi_fine_span = 15;                   % deg, local refinement around each objective's best
o.psi_fine_step = 5;
o.save_file     = 's2_year_viale.mat';        % saved after every pass

Y = s2_year_results(cfg, o);
s2_year_plots(Y, 'figs_s2');
% Later, without recomputing:  load s2_year.mat;  s2_year_plots(Y);