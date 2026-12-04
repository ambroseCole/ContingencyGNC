%RUN_S2_SIZE Example driver for step 3: sizing toward the readiness boundary (F11).
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;                    % baseline: no-spin convention, LVLH hold, 30 min slew

% Combinations [h_scale, I_scale]: the 1-D ratio line (h_max scaled down at I = baseline)
% plus a coarse 2-D grid that also scales I up (collapse check). kappa = I_scale / h_scale.
line_h = [1 0.75 0.5 0.35 0.25 0.18];
grid_h = [1 0.5 0.25];  grid_I = [2 4];
o.combos = [line_h(:), ones(numel(line_h), 1)];
for I = grid_I, o.combos = [o.combos; grid_h(:), I * ones(numel(grid_h), 1)]; end   % 12 combinations

o.pass_file     = 's2_year_passes.mat';
o.el_targets    = [30 40 50 60 70 85];  % the step 1 subset
o.dt_ol         = 2;
o.psi_coarse    = 0:30:330;
o.psi_fine_span = 10;
o.psi_fine_step = 10;
o.T_max         = 3 * 2*pi/cfg.n;
o.dt_rec        = 30;
o.n_dir         = 200;
o.save_file     = 's2_size.mat';        % saved after every pass

%SZ = s2_size_results(cfg, o);
load s2_size.mat;  s2_size_plots(SZ);
s2_size_plots(SZ, 'figs_s2');
% Later, without recomputing:  load s2_size.mat;  s2_size_plots(SZ);