function [s_I, r_AU] = sun_vector(t, cfg)
%SUN_VECTOR Unit vector to the Sun in ECI, and Sun distance in AU.
n_d = cfg.epoch_jd + t/86400 - 2451545.0;            % days since J2000
L   = deg2rad(mod(280.460 + 0.9856474*n_d, 360));   % mean longitude
g   = deg2rad(mod(357.528 + 0.9856003*n_d, 360));   % mean anomaly
lam = L + deg2rad(1.915)*sin(g) + deg2rad(0.020)*sin(2*g);   % ecliptic longitude
eps = deg2rad(23.439 - 0.0000004*n_d);              % obliquity
s_I  = [cos(lam); cos(eps)*sin(lam); sin(eps)*sin(lam)];
r_AU = 1.00014 - 0.01671*cos(g) - 0.00014*cos(2*g);
end