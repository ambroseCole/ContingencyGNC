function tau = gravity_gradient(t, q, cfg)
%GRAVITY_GRADIENT Gravity-gradient torque in body axes (truth model):
%   tau = 3 mu / |r|^3 * ( r_hat_B x I r_hat_B ),  r_hat_B = R_IB' * r_hat_I
[r_I, ~] = orbit_circular(t, cfg);
rn = norm(r_I);
rb = quat2dcm(q)' * (r_I / rn);
tau = 3 * cfg.mu / rn^3 * cross(rb, cfg.I * rb);
end
