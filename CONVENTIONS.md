Quaternions: scalar-first Hamiltonian, q = q_{I←B}  
  
Frames: ECI (Earth-Centered Inertial), Body, LVLH (defined in lvlh_ref)  

State: [q; ω; h_rw]

Units:  
Inertia - kg * m^2  
Velocity - m / s  
Specific angular momentum: m^2 / s
Angular velocity - rad / s
Rotation names (boresight convention, used in code comments, figures and the write-up):
body +z is the mirror normal (the boresight). Roll ψ = rotation about z; pitch = about x;
yaw = about y. Right-handed relabelling of the aircraft set, (x, y, z) -> (z, x, y).
LVLH-relative angles use the same names (z_L nadir): pitch about x_L (along velocity),
yaw about y_L (negative orbit normal), roll about z_L. Wie's roll/pitch/yaw are our
pitch/yaw/roll. quat2euler returns 3-2-1 angles [phi; theta; psi] = [pitch; yaw; roll].

Wheels (mirror_rw250): four-wheel pyramid, unit spin axes 54.74 deg from +z, azimuths
225/315/45/135 deg for wheels 1-4. Adjacent pairs: 1-2, 2-3, 3-4, 4-1; opposite: 1-3, 2-4.
