function info = test_gravity_gradient(cfg, test_spec)
%TEST_GRAVITY_GRADIENT Free (uncontrolled) yaw libration (about y_L, the orbit
%   normal; Wie's pitch) in nadir hold must
%   match linear theory:  w_p = n * sqrt(3 (Ixx - Izz) / Iyy).
%   Checks orbit + LVLH reference + gravity gradient + kinematics together.
%   The test overrides cfg.I with test_spec.I, because nadir hold is only
%   stable for a Lagrange-stable inertia (Iyy > Ixx > Izz).
%
%   test_spec fields: I, theta0 (rad), n_periods, dt, tol
cfg.I = test_spec.I;
Ixx = cfg.I(1,1);  Iyy = cfg.I(2,2);  Izz = cfg.I(3,3);
T_theory = 2*pi / (cfg.n * sqrt(3*(Ixx - Izz)/Iyy));

% Start at nadir with a small yaw offset (about y_L), rotating with the LVLH frame.
[q_L, w_L] = lvlh_ref(0, cfg);
r0 = [cos(test_spec.theta0/2); 0; sin(test_spec.theta0/2); 0];
state = [quat_product(q_L, r0); quat2dcm(r0)' * w_L; zeros(3,1)];

dt = test_spec.dt;
n_steps = round(test_spec.n_periods * T_theory / dt);
t = (0:n_steps-1) * dt;
yaw = zeros(1, n_steps);
for k = 1:n_steps
    [q_L, ~] = lvlh_ref(t(k), cfg);
    r = error_quat(q_L, state(1:4));
    yaw(k) = 2*r(3);                          % small-angle yaw about y_L
    state = rk4_step(t(k), state, zeros(3,1), zeros(3,1), cfg, dt);
end

down = find(yaw(1:end-1) > 0 & yaw(2:end) <= 0);       % downward zero crossings
if numel(down) < 2
    T_sim = NaN;
else
    T_sim = mean(diff(t(down)));
end

info.metrics.T_sim = T_sim;
info.metrics.T_theory = T_theory;
info.metrics.rel_err = abs(T_sim - T_theory) / T_theory;
info.pass = info.metrics.rel_err < test_spec.tol;       % NaN -> false
info.summary = sprintf('period %.1f s (sim) vs %.1f s (theory), err %.2e (tol %.0e)', ...
                       T_sim, T_theory, info.metrics.rel_err, test_spec.tol);
end
