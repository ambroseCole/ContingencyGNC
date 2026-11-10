function B_I = mag_field_dipole(t, r_I, cfg)
%MAG_FIELD_DIPOLE Tilted dipole field in ECI [T].
lam   = cfg.mag.pole_lon + cfg.mag.gmst0 + cfg.omega_earth * t;   % pole longitude in ECI
th    = cfg.mag.pole_colat;
m_hat = -[sin(th)*cos(lam); sin(th)*sin(lam); cos(th)];           % dipole moment points south
rn = norm(r_I);  rh = r_I / rn;
B_I = cfg.mag.B0 * (cfg.Re/rn)^3 * (3*(m_hat'*rh)*rh - m_hat);
end