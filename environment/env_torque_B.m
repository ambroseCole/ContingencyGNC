function tau_B = env_torque_B(t, q, cfg)
%ENV_TORQUE_B Total environmental torque in body axes at time t, attitude q.
%   Gravity gradient + SRP (with cylindrical shadow) + drag, called exactly as in
%   ENV_MOMENTUM, so every user of the environment sees the same model.
%   q = q_{I<-B}, scalar first.  Magnetorquers are a control input, not included.
[r_I, v_I]  = orbit_circular(t, cfg);
[s_I, r_AU] = sun_vector(t, cfg);
nu          = shadow_cyl(r_I, s_I, cfg.Re);
tau_B = gravity_gradient(t, q, cfg) + srp_torque(q, s_I, r_AU, nu, cfg) ...
      + drag_torque(q, r_I, v_I, cfg);
end