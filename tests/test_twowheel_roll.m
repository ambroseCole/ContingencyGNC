function info = test_twowheel_roll(cfg, test_spec)
%TEST_TWOWHEEL_ROLL Independent checks of TWOWHEEL_ROLL on one pass, all six pairs.
%   TWOWHEEL_ROLL's own resid is zero by construction (it uses the same psi_dot),
%   so two independent checks:
%   1. Constraint: rebuild the body rate from finite differences of T.R_BI
%      alone and re-evaluate m . (R_BI H_I - I w - W_f h_f0). Tests the frame
%      construction, the rate split w_B = Rz' w_N + psi_dot z and the roll
%      integration together.
%   2. Environment: re-integrate H_I by the trapezoid rule of R_IB tau_env along
%      T's own attitude (ENV_TORQUE_B) and compare with T.H_I. Tests that the
%      coupled integration used the rolled attitude.
%   Each pair is run at psi0 = 0 and psi0 = -1 rad (opposite pairs: both branches).
%   test_spec fields: t_search ([t0 t1], s), el_target (rad), H0 (3x1, ECI),
%     dt (pass sample step, s), tol_c (constraint, N m s), tol_env (N m s), seed.
P = find_passes(test_spec.t_search(1), test_spec.t_search(2), cfg);
[~, i] = min(abs([P.el_max] - test_spec.el_target));
p = P(i);
S = acquire_samples(p, cfg, test_spec.dt);
H0 = test_spec.H0(:);
tau = @env_torque_B;
pr = nchoosek(1:4, 2);
err_c = 0;  err_env = 0;  peaks = [];  lines = {};
for j = 1:6
    h = false(4, 1);  h(pr(j, :)) = true;
    for psi0 = [0, -1]
        T = twowheel_roll(S, cfg, h, H0, psi0, struct('tau_env', tau));
        k = find(~T.gap);
        % 1. constraint with a finite-difference body rate
        rc = 0;
        for ii = 2:numel(k) - 1
            a = k(ii - 1);  b = k(ii + 1);  c = k(ii);
            dR = T.R_BI(:, :, b) * T.R_BI(:, :, a)';
            th = acos(max(-1, min(1, (trace(dR) - 1) / 2)));
            if th < 1e-12, v = zeros(3, 1);
            else, Wm = (dR - dR') / (2 * sin(th));  v = th * [Wm(3, 2); Wm(1, 3); Wm(2, 1)]; end
            w_fd = -T.R_BI(:, :, c) * T.R_BI(:, :, b)' * v / (S.t(b) - S.t(a));
            xt = T.R_BI(:, :, c) * T.H_I(:, c) - cfg.I * w_fd;
            rc = max(rc, abs(T.P.m' * xt));
        end
        % 2. environment: trapezoid of R_IB tau along T's attitude
        Hq = H0;  re = 0;
        g = @(kk) T.R_BI(:, :, kk)' * tau(S.t(kk), dcm2quat(T.R_BI(:, :, kk)'), cfg);
        gk = g(1);
        for kk = 2:numel(S.t)
            gn = g(kk);  Hq = Hq + 0.5 * (S.t(kk) - S.t(kk - 1)) * (gk + gn);  gk = gn;
            re = max(re, norm(Hq - T.H_I(:, kk)));
        end
        err_c = max(err_c, rc);  err_env = max(err_env, re);  peaks(end+1) = T.peak; %#ok<AGROW>
        lines{end+1} = sprintf('  wheels %d-%d %-8s psi0 %+d: peak %.2f h_max, roll range %.0f deg, max |psi_dot| %.1e rad/s, |m.x| %.1e, |dH| %.1e%s', ...
            pr(j, :), T.P.class, psi0, T.peak, rad2deg(max(T.psi) - min(T.psi)), max(abs(T.psi_dot)), ...
            rc, re, repmat(' [gap]', 1, any(T.gap))); %#ok<AGROW>
    end
end
fprintf('%s\n', lines{:});
info.pass = err_c < test_spec.tol_c && err_env < test_spec.tol_env;
info.summary = sprintf(['el_max %.1f deg, %d samples, 6 pairs x 2: max |m.x| (fd) %.1e N m s, ' ...
    'max env mismatch %.1e N m s, wheel peak %.2f-%.2f h_max at this H0'], ...
    rad2deg(p.el_max), numel(S.t), err_c, err_env, min(peaks), max(peaks));
info.metrics = struct('err_c', err_c, 'err_env', err_env, 'peak_min', min(peaks), 'peak_max', max(peaks));
end