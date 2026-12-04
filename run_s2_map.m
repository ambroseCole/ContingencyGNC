%RUN_S2_MAP Example driver for step 2: readiness ground map (F10).
clear; close;
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;                    % baseline: no-spin convention, LVLH hold, 30 min slew

o.pass_file     = 's2_year_passes.mat'; % the year's cached pass list (baseline 40 N target)
o.t_search      = [0, 365*86400];
o.day           = 355;                  % pick the dusk and dawn arcs nearest this day (mid-winter)
o.along_km      = -1000:200:1000;       % 11 rows
o.cross_km      = -1200:100:1200;       % 25 columns (+ = night side)
o.el_service    = 30;                   % deg: service baseline
o.el_reduced    = 20;                   % deg: reduced-service band down to here
o.psi_coarse    = 0:30:330;
o.psi_fine_span = 10;
o.psi_fine_step = 10;
o.dt_ol         = 2;
o.T_max         = 3 * 2*pi/cfg.n;
o.dt_rec        = 30;
o.n_dir         = 200;
o.save_file     = 's2_map.mat';         % saved after every along-track row

MP = s2_map_results(cfg, o);
s2_map_plots(MP, 'figs_s2');
% Later, without recomputing:  load s2_map.mat;  s2_map_plots(MP);