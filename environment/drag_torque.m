function [tau, F] = drag_torque(q, r_I, v_I, cfg)
%DRAG_TORQUE Flat-facet aerodynamic force and torque, body frame.
%   Simple free-molecular panel model: each facet facing the flow feels
%       F_k = -0.5 * rho * |v_rel|^2 * Cd * A_k * cos(theta_k) * v_hat
%   along the flow, with cos(theta_k) = n_k . v_hat > 0. Uses the same facet
%   structs as srp_torque (fields n, A, r relative to the CoM).
%   v_rel accounts for the co-rotating atmosphere: v_rel = v_I - w_E x r_I.
%   Limits (state them): no shear/lift from partial accommodation, no
%   self-shadowing, a single Cd for all facets.
tau = zeros(3,1);  F = zeros(3,1);
rho = atm_density(r_I, cfg);
v_rel_I = v_I - cross([0; 0; cfg.omega_earth], r_I);
v_B   = quat2dcm(q)' * v_rel_I;
vmag  = norm(v_B);
v_hat = v_B / vmag;
qdyn  = 0.5 * rho * vmag^2;
for k = 1:numel(cfg.facets)
    f = cfg.facets(k);
    c = f.n' * v_hat;
    if c <= 0, continue; end                 % facet faces away from the flow
    Fk  = -qdyn * cfg.drag.Cd * f.A * c * v_hat;
    F   = F + Fk;
    tau = tau + cross(f.r, Fk);
end
end