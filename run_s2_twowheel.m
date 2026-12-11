%RUN_S2_TWOWHEEL Driver for step 4: readiness with two wheels lost, roll free.
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;                    % baseline: no-spin convention, LVLH hold, 30 min slew

o.pass_file  = 's2_year_passes.mat';
o.el_targets = [42 58];                 % decision 4a: the two reference passes
o.dt_ol      = 2;                       % s, pass sample step (slew: 10 s)
o.psi_ref    = 0;                       % deg: reference roll, shapes only the normal's slew path
o.dirs       = [1 -1];                  % slew short way and long way; the better is kept

o.ready.n_psi    = 8;                   % psi0 seeds over the circle (adjacent pairs)
o.ready.parallel = true;                % parfor over seeds
o.ready.roll_opts = struct();           % coupled environment (env_torque_B)
o.radius.n_dir   = 'cube';              % 26 directions
o.do_radius      = true;
o.save_file      = 's2_twowheel.mat';   % saved after every pass

%TW = s2_twowheel_results(cfg, o);
load s2_twowheel.mat;
s2_twowheel_figs(TW, 'figs_wu');
% Later, without recomputing:  load s2_twowheel.mat;  s2_twowheel_figs(TW, 'figs_wu');