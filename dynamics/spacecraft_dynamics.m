function state_dot = spacecraft_dynamics(t, state, u, cfg)
%SPACECRAFT_DYNAMICS Truth model derivative, state = [q; omega; h_rw].
%   CHANGES:
%   - h_rw is part of the state (it was a separate variable updated outside
%     the integrator). The wheels absorb the reaction to the body torque u:
%       h_rw_dot = -u
%   - Gravity gradient is a truth-model torque, evaluated at every RK4 stage
%     (it depends on attitude and orbit position, hence the new t argument).
q     = state(1:4);
omega = state(5:7);
h_rw  = state(8:10);
tau   = u + gravity_gradient(t, q, cfg);
qdot      = quat_kinematics(q, omega);
omega_dot = omega_dynamics(cfg.I, tau, omega, h_rw);
state_dot = [qdot; omega_dot; -u];
end
