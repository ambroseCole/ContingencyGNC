function info = test_acquire_spotcheck(cfg, test_spec)
%TEST_ACQUIRE_SPOTCHECK Open-loop readiness model vs. closed loop, hold -> slew -> pass.
%   Starts the closed loop in the LVLH hold at the slew start with a chosen system
%   momentum H0 (default zero: the spacecraft at rest after dumping), runs the
%   acquisition slew and the pass with the no-spin convention, and compares:
%     - healthy wheel momenta: closed loop vs. the open-loop prediction
%       W_h^+ (R_BI (H0 + dH_env) - I w_ref - W_f h_f0), with H0 measured from
%       the log at the slew start (so only the model is tested)
%     - peak fill, and the feasible / infeasible verdict (with saturation timing)
%     - environmental momentum gap and null-space content, as in TEST_S2_SPOTCHECK
%     - pointing: normal error during the pass against cfg.ref.delta_max
%   test_spec fields: t_search, el_target, healthy, H0 (3x1, inertial), h_f0,
%   psi_deg (constant roll offset), dir (slew direction), dt_ol, tol_h, tol_t.
%   RUN_SINGLE's fine-mode tracking branch must accept cfg.ref.type = 'acquire'.
healthy = test_spec.healthy(:);
N    = size(cfg.W, 2);
hmax = cfg.wheel_momentum_max;
if ~isfield(test_spec, 'H0'),   test_spec.H0 = zeros(3, 1); end
if ~isfield(test_spec, 'h_f0'), test_spec.h_f0 = zeros(nnz(~healthy), 1); end

% --- Pass and reference (roll offset and slew direction as chosen)
P = find_passes(test_spec.t_search(1), test_spec.t_search(2), cfg);
[~, i] = min(abs([P.el_max] - test_spec.el_target));
p = P(i);
ps = deg2rad(test_spec.psi_deg);
cfg.ref.roll_fun = @(t) ps;
cfg.acq.dir = test_spec.dir;
cfg_ol = cfg;                                        % open-loop copy (prepared inside acquire_samples)
cfg = prepare_acquire(p, cfg);

% --- Closed loop from the hold at the slew start, failed wheels no-torque throughout
cfg.tspan   = (p.t_start - cfg.acq.T_s) : cfg.dt : p.t_end;
cfg.mode0   = 'fine';
cfg.dump.on = Inf;
cfg.faults  = struct('t', {}, 't_end', {}, 'idx', {}, 'type', {});
for j = find(~healthy)'
    cfg.faults(end+1) = struct('t', cfg.tspan(1), 't_end', Inf, 'idx', j, 'type', 'no_torque');
end
[q0, w0] = ref_attitude(cfg.tspan(1), cfg);          % on the hold, with its rate
W_h = cfg.W(:, healthy);  W_f = cfg.W(:, ~healthy);  Wp = pinv(W_h);
h0  = zeros(N, 1);
h0(~healthy) = test_spec.h_f0;
h0(healthy)  = Wp * (quat2dcm(q0)' * test_spec.H0 - cfg.I * w0 - W_f * test_spec.h_f0);
cfg.h_w0 = h0;
[~, L] = run_single(cfg, [], q0, w0);

% --- Open-loop samples and the closed-loop state at the same times
S = env_momentum(acquire_samples(p, cfg_ol, test_spec.dt_ol), cfg_ol);
K = numel(S.t);
h_cl = interp1(L.t', L.h_w',   S.t')';
q_cl = interp1(L.t', L.q',     S.t')';
w_cl = interp1(L.t', L.omega', S.t')';
H_cl = zeros(3, K);
for k = 1:K
    R_IB = quat2dcm(q_cl(:, k) / norm(q_cl(:, k)));
    H_cl(:, k) = R_IB * (cfg.I * w_cl(:, k) + cfg.W * h_cl(:, k));
end
H0m  = H_cl(:, 1);                                   % measured system momentum at the slew start
h_f0 = h_cl(~healthy, 1);
h_pred = zeros(nnz(healthy), K);
for k = 1:K
    h_pred(:, k) = Wp * (S.R_BI(:, :, k) * (H0m + S.dH_I(:, k)) - cfg.I * S.w(:, k) - W_f * h_f0);
end

% --- Model agreement and verdicts
dh     = h_pred - h_cl(healthy, :);
k_cl   = find(any(abs(h_cl(healthy, :)) >= 0.999*hmax, 1), 1);
k_pred = find(any(abs(h_pred) > hmax, 1), 1);
feas_cl = isempty(k_cl);  feas_pred = isempty(k_pred);
if feas_cl, k_end = K; else, k_end = k_cl; end
Nz = null(W_h);
if isempty(Nz), null_max = 0; else, null_max = max(abs(Nz' * h_cl(healthy, :)), [], 'all'); end

% --- Pointing during the pass (normal error), from the log
in_pass = L.t >= p.t_start & L.t <= p.t_end;
idx = find(in_pass);  err = zeros(size(idx));
for k = 1:numel(idx)
    zB = quat2dcm(L.q(:, idx(k)));      zB = zB(:, 3);
    zR = quat2dcm(L.q_ref(:, idx(k)));  zR = zR(:, 3);
    err(k) = acos(max(-1, min(1, zB' * zR)));
end

info.track_pass   = p;
info.err_h_pre    = max(abs(dh(:, 1:k_end)), [], 'all');
info.fill_pred    = max(abs(h_pred(:))) / hmax;
info.fill_cl      = max(max(abs(h_cl(healthy, :)))) / hmax;
info.feasible_pred = feas_pred;  info.feasible_cl = feas_cl;
if ~feas_pred && ~feas_cl, info.dt_sat = S.t(k_pred) - S.t(k_cl); else, info.dt_sat = NaN; end
info.err_env      = max(sqrt(sum((H_cl - H0m - S.dH_I).^2, 1)));
info.null_max     = null_max;
info.err_point    = max(err);
info.h_pred = h_pred;  info.h_cl = h_cl;  info.t = S.t;  info.k_pass = S.k_pass;
same = feas_pred == feas_cl;
if feas_pred && feas_cl
    info.pass = same && info.err_h_pre < test_spec.tol_h && abs(info.fill_pred - info.fill_cl) < 0.02 ...
                && info.err_point < cfg.ref.delta_max;
else
    info.pass = same && info.err_h_pre < test_spec.tol_h && abs(info.dt_sat) <= test_spec.tol_t;
end
info.summary = sprintf(['%d healthy, el_max %.1f deg, roll %.0f, dir %+d: feasible pred/closed %d/%d, ' ...
    'fill pred %.1f%% vs closed %.1f%%, |dh| %.3f, env gap %.3f, null-space %.3f N m s, pass pointing %.3f deg'], ...
    nnz(healthy), rad2deg(p.el_max), test_spec.psi_deg, test_spec.dir, feas_pred, feas_cl, ...
    100*info.fill_pred, 100*info.fill_cl, info.err_h_pre, info.err_env, info.null_max, rad2deg(info.err_point));
end