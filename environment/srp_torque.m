function [tau, F] = srp_torque(q, s_I, r_AU, nu, cfg)
%SRP_TORQUE Flat-facet SRP force and torque, body frame. Lit facets only.
tau = zeros(3,1);  F = zeros(3,1);
if nu == 0, return; end
P   = cfg.srp.P0 / r_AU^2;                 % 4.56e-6 N/m^2 at 1 AU
s_B = quat2dcm(q)' * s_I;
for k = 1:numel(cfg.facets)
    f = cfg.facets(k);
    c = f.n' * s_B;                        % cosine of incidence angle
    if c <= 0, continue; end               % facet faces away from the Sun
    Fk  = -P * f.A * c * ((1 - f.rho_s)*s_B + 2*(f.rho_s*c + f.rho_d/3)*f.n);
    F   = F + Fk;
    tau = tau + cross(f.r, Fk);
end
end