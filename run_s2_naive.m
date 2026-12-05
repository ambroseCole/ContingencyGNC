%RUN_S2_NAIVE The naive layer under the published convention (decision Dec 2).
%   The write-up compares the naive strategy (the published roll convention,
%   roll 0, short slew) with the principled one (no-spin, chosen roll and slew
%   direction). The published convention is Viale et al. 2023's (ASR 72(4),
%   Eqs. 28a-c): x = orbit normal projected onto the mirror plane
%   (roll_conv = 'orbitnormal' in TRACK_FRAME). Same pipelines and settings as
%   RUN_S2_ROLL (F7) and RUN_S2_YEAR (F8); only the convention and file names
%   differ. Under this convention a constant roll offset does not remove the
%   spin about the normal, so 'best' and 'robust' here show how far choosing a
%   roll can go without changing the convention.
cfg = mirror_rw250();
cfg.ref.type = 'track';  cfg.ref.rule = 'bisector';  cfg.ref.h_fd = 0.5;  cfg.ref.guard = 1e-3;
cfg.acq.T_s  = 1800;
cfg.ref.roll_conv = 'orbitnormal';      % Viale et al. 2023

% --- F7 under Viale's convention (one pass, roll sweep), as RUN_S2_ROLL
o.t_search  = [0, 7*86400];
o.el_target = deg2rad(42);
o.dt_ol     = 2;
o.T_max     = 3 * 2*pi/cfg.n;
o.dt_rec    = 30;
o.n_dir     = 200;
o.psi_deg   = 0:10:360;
o.save_file = 's2_roll_viale.mat';
RRv = s2_roll_results(cfg, o);
s2_roll_plots(RRv, 'figs_s2_viale');

% --- F8 under Viale's convention (the year), as RUN_S2_YEAR
clear o
o.t_search      = [0, 365*86400];
o.pass_mode     = 'weekly';
o.pass_file     = 's2_year_passes.mat';
o.dt_ol         = 2;
o.T_max         = 3 * 2*pi/cfg.n;
o.dt_rec        = 30;
o.n_dir         = 200;
o.psi_coarse    = 0:30:330;
o.psi_fine_span = 15;
o.psi_fine_step = 5;
o.save_file     = 's2_year_viale.mat';  % saved after every pass
Yv = s2_year_results(cfg, o);
s2_year_plots(Yv, 'figs_s2_viale');
% Compare: load s2_year.mat (no-spin) and s2_year_viale.mat; Y.roll0 vs Yv.roll0 is the naive gap.
