%RUN_S2_ROLL Example driver for step 3(a): constant roll on the extended domain (F7).
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;

o.t_search  = [0, 7*86400];
o.el_target = deg2rad(42);
o.dt_ol     = 2;
o.T_max     = 3 * 2*pi/cfg.n;
o.dt_rec    = 30;
o.n_dir     = 200;
o.psi_deg   = 0:10:360;                 % roll offsets, deg
o.save_file = 's2_roll_nospin.mat';

RR = s2_roll_results(cfg, o);
s2_roll_plots(RR, 'figs_s2');
fprintf('%-13s  best psi (radius)  best radius   radius at 0   best psi (T* from zero)\n', '');
for s = 1:numel(RR.states)
    fprintf('%-13s  %8.0f deg      %6.2f       %6.2f        %8.0f deg\n', RR.labels{s}, ...
            RR.best_psi_radius(s), RR.best_radius(s), RR.radius(s, 1), RR.best_psi_Tzero(s));
end