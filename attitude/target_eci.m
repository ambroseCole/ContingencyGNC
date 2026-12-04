function [rT_I, vT_I] = target_eci(t, cfg)
theta = cfg.mag.gmst0 + cfg.omega_earth*t + cfg.target.lon;   % same Earth rotation as the B field
phi   = cfg.target.lat;
rT_I  = cfg.Re * [cos(phi)*cos(theta); cos(phi)*sin(theta); sin(phi)];
vT_I  = cross([0; 0; cfg.omega_earth], rT_I);
end