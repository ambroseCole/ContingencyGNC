function K_lqr = design_lqr(cfg)
%DESIGN_LQR LQR gain for nadir (LVLH) hold, linearized gravity-gradient model.
%   States: [theta_x; theta_y; theta_z; rates], small angles of the body
%   relative to LVLH: pitch about x, yaw about y, roll about z (nadir), in the
%   boresight convention (CONVENTIONS.md; Wie's roll/pitch/yaw). u = BODY torque.
%
%   CHANGE: the x and z rows now use the signs of the standard model (Wie):
%     Ixx*thdd1 - n(Ixx-Iyy+Izz)*thd3 + 4n^2(Iyy-Izz)*th1 = u1
%     Iyy*thdd2 + 3n^2(Ixx-Izz)*th2                      = u2
%     Izz*thdd3 + n(Ixx-Iyy+Izz)*thd1 + n^2(Iyy-Ixx)*th3  = u3
%   Verified by numerically linearizing the truth model (orbit + LVLH +
%   gravity gradient + kinematics) about nadir hold: agreement to ~1e-9.
%   The old x and z rows had every sign flipped; the y row was right.
%
%   Note: with this inertia (Izz largest, on the nadir axis) the open-loop
%   gravity-gradient equilibrium is UNSTABLE about x and y. The LQR
%   stabilizes it; the gravity-gradient torques involved are small (<~1e-7 N m).
cfg.Ixx = cfg.I(1,1);  cfg.Iyy = cfg.I(2,2);  cfg.Izz = cfg.I(3,3);
n = cfg.n;  Ixx = cfg.Ixx;  Iyy = cfg.Iyy;  Izz = cfg.Izz;

A = zeros(6,6);
A(1,4) = 1; A(2,5) = 1; A(3,6) = 1;
A(4,1) = -4*n^2*(Iyy - Izz)/Ixx;      % was +
A(4,6) =  n*(Ixx - Iyy + Izz)/Ixx;    % was n*(Iyy - Izz - Ixx)/Ixx (= -this)
A(5,2) = -3*n^2*(Ixx - Izz)/Iyy;      % unchanged
A(6,3) = -n^2*(Iyy - Ixx)/Izz;        % was +
A(6,4) = -n*(Ixx - Iyy + Izz)/Izz;    % was +

B = zeros(6,3);
B(4,1) = 1/Ixx;
B(5,2) = 1/Iyy;
B(6,3) = 1/Izz;

K_lqr = lqr(A, B, cfg.Q_lqr, cfg.R_lqr);
end
