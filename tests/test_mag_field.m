function info = test_mag_field(cfg, test_spec)
%TEST_MAG_FIELD Tilted-dipole field against the physical dipole facts:
%   - over the north geomagnetic pole the field points straight DOWN, |B| = 2*Bref
%   - on the geomagnetic equator the field points NORTH, |B| = Bref
%   - at a fixed inertial point the field repeats after one sidereal day
%   with Bref = B0*(Re/r)^3. The first two catch the sign of the dipole moment.
%
%   test_spec fields: alt (m), t (s), tol
r = cfg.Re + test_spec.alt;
t = test_spec.t;
Bref = cfg.mag.B0 * (cfg.Re/r)^3;

% Geomagnetic north pole direction in ECI at time t
lam = cfg.mag.pole_lon + cfg.mag.gmst0 + cfg.omega_earth * t;
th  = cfg.mag.pole_colat;
p = [sin(th)*cos(lam); sin(th)*sin(lam); cos(th)];

% Over the pole: B = -2*Bref * p  (into the Earth)
B_pole = mag_field_dipole(t, r*p, cfg);
err_pole = norm(B_pole - (-2*Bref*p)) / (2*Bref);

% On the geomagnetic equator: any unit vector perpendicular to p; B = +Bref * p
e = cross(p, [0; 0; 1]);
if norm(e) < 1e-9, e = [1; 0; 0]; end
e = e / norm(e);
B_eq = mag_field_dipole(t, r*e, cfg);
err_eq = norm(B_eq - Bref*p) / Bref;

% One sidereal day later, the field at the same inertial point is unchanged
t_day = t + 2*pi / cfg.omega_earth;
err_day = norm(mag_field_dipole(t_day, r*e, cfg) - B_eq) / Bref;

info.metrics.err_pole = err_pole;
info.metrics.err_eq   = err_eq;
info.metrics.err_day  = err_day;
info.pass = max([err_pole, err_eq, err_day]) < test_spec.tol;
info.summary = sprintf('pole %.1e, equator %.1e, sidereal day %.1e (tol %.0e)', ...
                       err_pole, err_eq, err_day, test_spec.tol);
end