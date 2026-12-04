function [r_I, v_I] = orbit_circular(t, cfg)
%ORBIT_CIRCULAR Circular Keplerian orbit in ECI. Needed for gravity gradient
%   and the LVLH (nadir) reference. Argument of latitude u = u0 + n*t.
u = cfg.u0 + cfg.n * t;
r_pf = cfg.r_orbit * [cos(u); sin(u); 0];
v_pf = cfg.r_orbit * cfg.n * [-sin(u); cos(u); 0];
raan = cfg.raan + cfg.raan_dot * t;     % J2 secular nodal drift
cO = cos(raan); sO = sin(raan);         % replaces cos(cfg.raan), sin(cfg.raan)
ci = cos(cfg.inc); si = sin(cfg.inc);
R = [cO -sO 0; sO cO 0; 0 0 1] * [1 0 0; 0 ci -si; 0 si ci];
r_I = R * r_pf;
v_I = R * v_pf;
end
