function RR = s2_roll_results(cfg, opts)
%S2_ROLL_RESULTS Step 3(a): constant roll about the normal on the extended domain.
%   For each roll offset psi (applied to the tracking reference, so it shapes
%   both the acquisition slew's target and the pass), and each health state:
%     - ready radius: Chebyshev radius of the extended domain (hold -> slew -> pass)
%     - depth of zero momentum
%     - recovery time T* from zero momentum (magnetorquers, LVLH hold)
%   The recovery reach does not depend on roll (the hold is not rolled), so it
%   is computed once. Also stored per psi: the hold-to-tracking rotation angle
%   at the pass start and the slew's peak body momentum.
%
%   opts.t_search, opts.el_target, opts.dt_ol    pass selection and sampling
%   opts.T_max, opts.dt_rec, opts.n_dir          recovery reach
%   opts.psi_deg                                 roll offsets, deg
%   opts.save_file                               optional .mat file name
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
tic;
N = size(cfg.W, 2);
RR.states = {true(N, 1)};  RR.labels = {'All healthy'};
for i = 1:N
    h = true(N, 1);  h(i) = false;
    RR.states{end+1} = h;  RR.labels{end+1} = sprintf('Wheel %d lost', i);
end
ns = numel(RR.states);

P = find_passes(opts.t_search(1), opts.t_search(2), cfg);
[~, ip] = min(abs([P.el_max] - opts.el_target));
p = P(ip);
RR.pass = p;  RR.T_s = cfg.acq.T_s;  RR.T_orb = 2*pi / cfg.n;

Rs = recovery_support(p, cfg, opts);               % independent of roll
psi = opts.psi_deg(:)';
np  = numel(psi);
RR.psi_deg    = psi;
RR.radius     = nan(ns, np);
RR.zero_depth = nan(ns, np);
RR.Tzero      = nan(ns, np);                        % s; Inf = not reached within T_max
RR.angle_deg  = nan(1, np);                         % hold-to-tracking rotation at the pass start
RR.slew_peak  = nan(1, np);                         % peak |I w| during the slew, N m s

for j = 1:np
    ps = deg2rad(psi(j));
    cfg_j = cfg;
    cfg_j.ref.roll_fun = @(t) ps;
    S = env_momentum(acquire_samples(p, cfg_j, opts.dt_ol), cfg_j);
    k = S.k_pass;
    RR.slew_peak(j) = max(sqrt(sum((cfg.I * S.w(:, 1:k-1)).^2, 1)));
    Rh = quat2dcm(lvlh_ref(p.t_start, cfg_j));
    Rt = S.R_BI(:, :, k)';                         % tracking attitude at the pass start, from the
                                                   % samples (works for every roll convention; calling
                                                   % TRACK_FRAME here needs the no-spin table in cfg)
    RR.angle_deg(j) = rad2deg(acos(max(-1, min(1, (trace(Rh' * Rt) - 1) / 2))));
    for s = 1:ns
        C = domain_constraints(S, cfg_j, RR.states{s}, 'minnorm');
        M = domain_metrics(C, S, cfg_j);
        RR.radius(s, j)     = M.radius;
        RR.zero_depth(s, j) = M.pt.zero.depth;
        o = recovery_time(zeros(3, 1), C, Rs, cfg_j, RR.states{s});
        RR.Tzero(s, j) = o.Tstar;
    end
    fprintf('s2_roll_results: psi = %5.1f deg done (%.0f s)\n', psi(j), toc);
end

% Best roll per state, for each objective
[RR.best_radius, i1] = max(RR.radius, [], 2);
RR.best_psi_radius = psi(i1)';
Tz = RR.Tzero;  Tz(~isfinite(Tz)) = Inf;
[RR.best_Tzero, i2] = min(Tz, [], 2);
RR.best_psi_Tzero = psi(i2)';
RR.opts = opts;
if isfield(opts, 'save_file') && ~isempty(opts.save_file)
    save(opts.save_file, 'RR');
end
end