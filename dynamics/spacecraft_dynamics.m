function state_dot = spacecraft_dynamics(t, state, u_w, m_mtq, cfg)
%SPACECRAFT_DYNAMICS Truth model derivative, state = [q; omega; h_rw].
%   CHANGES:
%   - h_rw is part of the state (it was a separate variable updated outside
%     the integrator). The wheels absorb the reaction to the body torque u:
%       h_rw_dot = -u
%   - Gravity gradient is a truth-model torque, evaluated at every RK4 stage
%     (it depends on attitude and orbit position, hence the new t argument).
N = size(cfg.W, 2);
q   = state(1:4);  w = state(5:7);  h_w = state(8 : 7+N);
[r_I, ~] = orbit_circular(t, cfg);
[s_I, r_AU] = sun_vector(t, cfg);
nu = shadow_cyl(r_I, s_I, cfg.Re);
B_B     = quat2dcm(q)' * mag_field_dipole(t, r_I, cfg);
[r_I, v_I] = orbit_circular(t, cfg);
tau_ext = gravity_gradient(t, q, cfg) + cross(m_mtq, B_B) ...
        + srp_torque(q, s_I, r_AU, nu, cfg) + drag_torque(q, r_I, v_I, cfg);
H    = cfg.I*w + cfg.W*h_w;
wdot = cfg.I \ (tau_ext - cfg.W*u_w - cross(w, H));
state_dot = [quat_kinematics(q, w); wdot; u_w];
end
