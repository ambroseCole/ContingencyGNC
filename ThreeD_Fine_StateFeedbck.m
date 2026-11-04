clear; clc; close all;

% Earth + orbit details

mu = 3.986e14;
alt = 500e3;
Re = 6.371e6;
r = Re + alt;
n = sqrt(mu/r^3);

% Define the cubesat we're working with

Ixx = 0.010;  % kg·m²
Iyy = 0.040;
Izz = 0.045; 
I = diag([Ixx, Iyy, Izz]);

wheel_torque_max = 1e-3;   % N·m
wheel_momentum_max = 3e-3; % N·m·s
wheel_inertia = 1e-5;      % kg·m²

sigma_gyro = 0.001;
gyro_max = 5e-4;
sigma_att = 0.017;

% Misc

dt = 0.1;
tspan = 0:dt:30;

% Kinematics

A = zeros(6,6);

A(1,4) = 1;
A(2,5) = 1;
A(3,6) = 1;

A(4,1) = 4*n^2*(Iyy - Izz)/Ixx;
A(4,6) = n*(Iyy - Izz - Ixx)/Ixx;

A(5,2) = -3*n^2*(Ixx - Izz)/Iyy;

A(6,3) = n^2*(Iyy - Ixx)/Izz;
A(6,4) = n*(Ixx - Iyy + Izz)/Izz;

% Control matrix

B = zeros(6,3);
B(4,1) = -1/Ixx;
B(5,2) = -1/Iyy;
B(6,3) = -1/Izz;

C = eye(6);
D = zeros(6,3);

sys = ss(A,B,C,D);

% LQR control law

Q_lqr = diag([5,5,5,1,1,1]);
R_lqr = 15000*eye(3);
K_lqr = lqr(A,B,Q_lqr,R_lqr);

Acl = A - B*K_lqr;
sys_cl = ss(Acl,B,C,D);
step(sys_cl,tspan);
poles = eig(A-B*K_lqr);

x0 = [0.05; 0.05; 0.05; 0; 0; 0];
[y, t] = initial(sys_cl, x0, 100);

u_hist = -K_lqr * y';
figure;
plot(t, u_hist*1000);   % convert to mNm
ylabel('Wheel torque (mNm)'); xlabel('time (s)');
legend('\tau_x', '\tau_y', '\tau_z');