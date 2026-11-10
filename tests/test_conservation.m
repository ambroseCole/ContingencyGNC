function info = test_conservation(cfg, test_spec)
%TEST_CONSERVATION Inertial angular momentum (and body kinetic energy when
%   u = 0) must stay constant when there is no external torque.
%   Random initial attitude, rate and wheel momentum; random internal wheel
%   torques if test_spec.u_scale > 0. Gravity gradient is switched off by
%   setting mu = 0 (the test overrides cfg on purpose).
%
%   test_spec fields: dt, t_final, w0_scale, h0_scale, u_scale, tol
cfg.mu = 0;                                   % no external torque

dt = test_spec.dt;
n_steps = round(test_spec.t_final / dt);

q0 = randn(4,1);  q0 = q0 / norm(q0);
state = [q0; test_spec.w0_scale*randn(3,1); test_spec.h0_scale*randn(3,1)];

H_I = @(s) quat2dcm(s(1:4)) * (cfg.I*s(5:7) + s(8:10));
T_B = @(s) 0.5 * s(5:7)' * cfg.I * s(5:7);
H0 = H_I(state);  T0 = T_B(state);

for k = 1:n_steps
    u = test_spec.u_scale * randn(3,1);       % new random torque each step
    state = rk4_step((k-1)*dt, state, u, zeros(3, 1), cfg, dt);
end

info.metrics.H_drift_rel = norm(H_I(state) - H0) / norm(H0);
if test_spec.u_scale == 0
    % With u = 0: d/dt(w'Iw/2) = -w'(w x H) = 0, so body KE is conserved.
    info.metrics.T_drift_rel = abs(T_B(state) - T0) / T0;
else
    info.metrics.T_drift_rel = NaN;          % not conserved with internal torques
end
info.pass = info.metrics.H_drift_rel < test_spec.tol && ...
            (isnan(info.metrics.T_drift_rel) || info.metrics.T_drift_rel < test_spec.tol);
info.summary = sprintf('H drift %.1e, KE drift %.1e (tol %.0e)', ...
                       info.metrics.H_drift_rel, info.metrics.T_drift_rel, test_spec.tol);
end
