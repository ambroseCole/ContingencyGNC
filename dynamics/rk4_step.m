function state_new = rk4_step(t, state, u_w, m_mtq, cfg, dt)
%RK4_STEP One RK4 step with u held constant, then renormalize q.
%   CHANGE: passes t and cfg through, because the derivative now needs the
%   orbit position (gravity gradient). Otherwise unchanged.
k1 = spacecraft_dynamics(t,        state,          u_w, m_mtq, cfg);
k2 = spacecraft_dynamics(t + dt/2, state+dt/2*k1, u_w, m_mtq, cfg);
k3 = spacecraft_dynamics(t + dt/2, state+dt/2*k2, u_w, m_mtq, cfg);
k4 = spacecraft_dynamics(t + dt,   state+dt*k3,   u_w, m_mtq, cfg);
state_new = state + dt/6*(k1 + 2*k2 + 2*k3 + k4);
state_new(1:4) = state_new(1:4) / norm(state_new(1:4));
end
