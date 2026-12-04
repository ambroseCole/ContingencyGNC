function info = test_s2_spotcheck(cfg, test_spec)
%TEST_S2_SPOTCHECK Open-loop feasibility model vs. closed loop on one pass.
%   Runs the closed loop (S1 gate setup), measures the system momentum H0 at
%   the pass start from the log, and predicts the wheel momenta through the
%   pass from perfect tracking + environmental momentum + min-norm allocation.
%   Differences then reflect the model only, not the initial condition.
%   test_spec.healthy selects the health state (task 6 reuses this test).
cfg.ref.type = 'track';
assert(isfield(cfg, 'ref') && strcmp(cfg.ref.type, 'track'), ...
       'test_s2_spotcheck needs cfg.ref.type = ''track''');
healthy = test_spec.healthy(:);
hmax    = cfg.wheel_momentum_max;

% --- Pass (same selection as the S1 gate)
P = find_passes(test_spec.t_search(1), test_spec.t_search(2), cfg);
[~, i] = min(abs([P.el_max] - test_spec.el_target));
p = P(i);

% --- Closed loop: S1 gate setup, with any failed wheels set to no-torque throughout
cfg.tspan   = (p.t_start - test_spec.lead) : cfg.dt : p.t_end;
cfg.mode0   = 'fine';
cfg.h_w0    = test_spec.h_w0;
cfg.dump.on = Inf;                                   % dumping off: isolates the model
cfg.faults  = struct('t', {}, 't_end', {}, 'idx', {}, 'type', {});
for j = find(~healthy)'
    cfg.faults(end+1) = struct('t', cfg.tspan(1), 't_end', Inf, 'idx', j, 'type', 'no_torque');
end
cfg = prepare_ref(cfg.tspan(1), cfg.tspan(end), p.t_start, cfg);
[q0, w0]   = ref_attitude(cfg.tspan(1), cfg);
[~, L]     = run_single(cfg, [], q0, w0);


% --- Open-loop samples, and the closed-loop state at the same times
S = pass_samples(p, cfg, test_spec.dt_ol);
S = env_momentum(S, cfg);
K = numel(S.t);
h_cl = interp1(L.t', L.h_w',   S.t')';
q_cl = interp1(L.t', L.q',     S.t')';
w_cl = interp1(L.t', L.omega', S.t')';

% --- Closed-loop system momentum in inertial axes; H0 at the pass start
H_cl = zeros(3, K);
for k = 1:K
    R_IB = quat2dcm(q_cl(:, k) / norm(q_cl(:, k)));
    H_cl(:, k) = R_IB * (cfg.I * w_cl(:, k) + cfg.W * h_cl(:, k));
end
H0   = H_cl(:, 1);
h_f0 = h_cl(~healthy, 1);

% --- Open-loop prediction of the healthy wheels' momenta
W_h = cfg.W(:, healthy);  W_f = cfg.W(:, ~healthy);  Wp = pinv(W_h);
h_pred = zeros(nnz(healthy), K);
for k = 1:K
    x = S.R_BI(:, :, k) * (H0 + S.dH_I(:, k)) - cfg.I * S.w(:, k) - W_f * h_f0;
    h_pred(:, k) = Wp * x;
end

% --- Comparisons
dh        = h_pred - h_cl(healthy, :);
fill_pred = max(abs(h_pred(:))) / hmax;
fill_cl   = max(max(abs(h_cl(healthy, :)))) / hmax;
Nz        = null(W_h);                                % empty with 3 healthy wheels
if isempty(Nz), null_max = 0; else, null_max = max(abs(Nz' * h_cl(healthy, :)), [], 'all'); end
C         = domain_constraints(S, cfg, healthy, 'minnorm', h_f0);
fill_C    = 1 + max((C.A * H0 - C.b) ./ C.c);

info.track_pass = p;
info.err_h      = max(abs(dh(:)));                    % N m s
info.fill_pred  = fill_pred;
info.fill_cl    = fill_cl;
info.err_env    = max(vecnorm(H_cl - H0 - S.dH_I));   % N m s
info.null_max   = null_max;                           % N m s
info.err_C      = abs(fill_C - fill_pred);
info.h_pred = h_pred;  info.h_cl = h_cl;  info.t = S.t;   % for plotting if needed
% --- Saturation: first sample where a wheel is at its limit (closed loop) or
%     beyond it (prediction). After closed-loop saturation, tracking is lost
%     and the perfect-tracking prediction no longer applies, so the two are
%     compared only up to that point.
k_cl   = find(any(abs(h_cl(healthy, :)) >= 0.999*hmax, 1), 1);
k_pred = find(any(abs(h_pred) > hmax, 1), 1);
feasible_cl   = isempty(k_cl);
feasible_pred = isempty(k_pred);
if feasible_cl, k_end = K; else, k_end = k_cl; end
info.err_h_pre = max(abs(dh(:, 1:k_end)), [], 'all');   % agreement before saturation
info.feasible_pred = feasible_pred;
info.feasible_cl   = feasible_cl;
if ~feasible_pred && ~feasible_cl
    info.dt_sat = S.t(k_pred) - S.t(k_cl);              % + means predicted later
else
    info.dt_sat = NaN;
end

same_verdict = feasible_pred == feasible_cl;
if feasible_pred && feasible_cl
    info.pass = same_verdict && info.err_h_pre < test_spec.tol_h ...
                && abs(fill_pred - fill_cl) < 0.02;
else
    info.pass = same_verdict && info.err_h_pre < test_spec.tol_h ...
                && abs(info.dt_sat) <= test_spec.tol_t;
end
info.summary = sprintf(['%d healthy, el_max %.1f deg: feasible pred/closed %d/%d, ' ...
    'fill pred %.1f%% vs closed %.1f%%, |dh| before sat %.3f, sat time diff %.1f s, ' ...
    'env gap %.3f, null-space %.3f N m s'], ...
    nnz(healthy), rad2deg(p.el_max), feasible_pred, feasible_cl, 100*fill_pred, ...
    100*fill_cl, info.err_h_pre, info.dt_sat, info.err_env, info.null_max);
end