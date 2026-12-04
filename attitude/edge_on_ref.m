function [q_R, w_R, wdot_R] = edge_on_ref(t, cfg)
%EDGE_ON_REF Recovery hold: membrane edge-on to the Sun and to the orbit normal.
%   Body +z (the normal) is perpendicular to both the Sun direction s and the
%   orbit normal h, so both lie in the membrane plane:
%     - edge-on to the Sun: minimal SRP on the membrane
%     - h in the plane: zero secular gravity gradient for a square membrane
%       (orbit-averaged torque -(3/2) n^2 (h x I h) vanishes when I h = Ixx h)
%   Body +x points at the Sun. The Sun and the orbit plane both move ~1 deg/day,
%   so the hold is treated as inertial: w_R = 0, wdot_R = 0.
[s, ~]  = sun_vector(t, cfg);
[r, v]  = orbit_circular(t, cfg);
h = cross(r, v);  h = h / norm(h);
z = cross(s, h);
if norm(z) < 1e-3                        % Sun along the orbit normal (beta = 90 deg)
    k = [0; 0; 1];  if abs(s' * k) > 0.9, k = [1; 0; 0]; end
    z = cross(s, k);
end
z = z / norm(z);
x = s;
y = cross(z, x);
q_R    = dcm2quat([x y z]);
w_R    = zeros(3, 1);
wdot_R = zeros(3, 1);
end