function [q_L, w_L] = lvlh_ref(t, cfg)
%LVLH_REF Nadir target quaternion and the LVLH frame's angular rate.
%   LVLH axes chosen to match the standard linearized gravity-gradient model
%   (Wie): x along velocity, y = negative orbit normal, z = nadir.
%   Rotation names follow the boresight convention (CONVENTIONS.md): pitch
%   about x, yaw about y, roll about z (nadir, the boresight in nadir hold).
%   Wie calls these roll, pitch and yaw.
%       z_L = -r_hat,  y_L = -h_hat (h = r x v),  x_L = y_L x z_L
%   q_L = q_{I<-L}. The frame rotates about +h at the orbit rate, i.e. about
%   -y_L, so its rate in LVLH axes is w_L = [0; -n; 0].
[r, v] = orbit_circular(t, cfg);
z = -r / norm(r);
h = cross(r, v);  y = -h / norm(h);
x = cross(y, z);
q_L = dcm2quat([x y z]);
w_L = [0; -cfg.n; 0];
end
