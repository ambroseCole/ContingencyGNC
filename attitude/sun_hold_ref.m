function [q_R, w_R] = sun_hold_ref(t, cfg)
%SUN_HOLD_REF Inertial "Sun hold" reference for the mirror.
%   Body +z (the membrane's reflective normal) points at the Sun, tilted by
%   cfg.ref.sun_angle away from it, with roll about the normal set by
%   cfg.ref.roll. Returns q_R = q_{I<-R} and the reference rate in R axes.
%
%   The Sun moves ~1 deg/day, so over a few orbits the reference is
%   effectively inertial: w_R = 0 is used (error < 1e-7 rad/s).
%
%   cfg.ref.sun_angle  rad, 0 = face-on, pi/4 = 45 deg off (both SRP terms act)
%   cfg.ref.roll       rad, rotation about the normal (the optically free axis)
[s, ~] = sun_vector(t, cfg);

% Tilt the normal away from the Sun about an axis perpendicular to it
k = [0; 0; 1];                                   % ECI z: any vector not parallel to s
if abs(s' * k) > 0.99, k = [1; 0; 0]; end
p = cross(s, k);  p = p / norm(p);               % unit vector perpendicular to s
a = cfg.ref.sun_angle;
z = cos(a)*s + sin(a)*cross(p, s);               % s rotated by a about p

% Roll: build x, y around z, then rotate them by the roll angle
x0 = cross(k, z);  x0 = x0 / norm(x0);
y0 = cross(z, x0);
r  = cfg.ref.roll;
x  =  cos(r)*x0 + sin(r)*y0;
y  = -sin(r)*x0 + cos(r)*y0;

q_R = dcm2quat([x y z]);                         % columns = reference axes in ECI
w_R = zeros(3, 1);
end