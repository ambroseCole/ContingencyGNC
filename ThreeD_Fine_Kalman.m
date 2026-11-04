clear; clc; close all;

% Earth + orbit details

mu = 3.986e14;
alt = 500e3;
Re = 6.371e6;
r = Re + alt;
n = sqrt(mu/r^3);
T_orbit = 2*pi*sqrt(r^3/mu);


% Define the cubesat we're working with

Ixx = 0.010;  % kg·m²
Iyy = 0.040;
Izz = 0.045; 
I = diag([Ixx, Iyy, Izz]);

wheel_torque_max = 1e-3;   % N·m
wheel_momentum_max = 3e-3; % N·m·s
wheel_inertia = 1e-5;      % kg·m²

gyro_max = 5e-4;
sigma_gyro = 0.001;
sigma_bias = 5e-4;
sigma_mag  = 0.017;
sigma_sun  = 0.005;
sigma_horizon = 0.009;
sigma_u    = 1e-6;

% Misc

dt = 0.1;
tspan = 0:dt:6000;

%%  Kinematics

% state = [phi, theta, psi, p, q, r]
A = zeros(6,6); 

A(1,4) = 1;
A(2,5) = 1;
A(3,6) = 1;

% Gravity gradient disturbance
A(4,1) = 4*n^2*(Iyy - Izz)/Ixx;
A(5,2) = -3*n^2*(Ixx - Izz)/Iyy;
A(6,3) = n^2*(Iyy - Ixx)/Izz;

A(4,6) = n*(Iyy - Izz - Ixx)/Ixx;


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
% step(sys_cl,tspan);
poles = eig(A-B*K_lqr);

% Kalman filter design

% Rows: phi_mag, psi_mag, theta_sun, p_gyro, q_gyro, r_gyro
% Columns: phi, psi, theta, p, q, r, bp, bq, br
C_K = zeros(7,9);
C_K(1,1) = 1; % phi from magnet
C_K(2,3) = 1; % psi from magnet
C_K(3,2) = 1; % theta sun
C_K(4,2) = 1; % theta horizon
C_K(5,4) = 1;
C_K(5,7) = 1;
C_K(6,5) = 1;
C_K(6,8) = 1;
C_K(7,6) = 1;
C_K(7,9) = 1;


Q_kf = diag([zeros(1,3), sigma_u^2*ones(1,3), sigma_bias^2*ones(1,3)]);
% avoiding Riccati problems
Q_kf(1,1) = 1e-10; Q_kf(2,2) = 1e-10; Q_kf(3,3) = 1e-10;
R_kf = diag([sigma_mag^2, sigma_mag^2, sigma_sun^2, sigma_horizon^2, sigma_gyro^2, sigma_gyro^2, sigma_gyro^2]);

% Augment and initialize

A_9 = [A, zeros(6,3); zeros(3,9)];
B_9 = [B; zeros(3,3)];
A_d = eye(6) + A*dt;
B_d = B*dt;
C_9 = C_K;
sys_aug = c2d(ss(A_9, [B_9 eye(9)], eye(9), 0), dt);
A_d9 = sys_aug.A(:,1:9);
B_d9 = sys_aug.B(:,1:3);

% x_true = [0.05; 0.05; 0.05; 0; 0; 0];
x_true = [0.05; 0.03; 0.04; 0; 0; 0];
bias_true = [5e-4;5e-4;5e-4];

x_hist = zeros(6,length(tspan));
xhat_hist = zeros(9,length(tspan));
u_hist = zeros(3,length(tspan));
P_theta_hist = zeros(1, length(tspan));
eclipse_hist = zeros(1, length(tspan));


% Initialize estimator

y_init = [x_true(1) + sigma_mag*randn;
          x_true(3) + sigma_mag*randn;
          x_true(2) + sigma_sun*randn;
          x_true(2) + sigma_horizon*randn;
          x_true(4) + bias_true(1) + sigma_gyro*randn;
          x_true(5) + bias_true(2) + sigma_gyro*randn;
          x_true(6) + bias_true(3) + sigma_gyro*randn];

x_hat = zeros(9,1);
x_hat(1) = y_init(1);
x_hat(2) = y_init(3);
x_hat(3) = y_init(2);
x_hat(4) = y_init(4);
x_hat(5) = y_init(5);
x_hat(6) = y_init(6);

P = diag([sigma_mag^2, sigma_sun^2, sigma_mag^2, ...
          sigma_gyro^2, sigma_gyro^2, sigma_gyro^2, ...
          0.1, 0.1, 0.1]);

% Propagate

for k = 1:length(tspan)
    
    u = -K_lqr*x_hat(1:6);
    u = max(min(u, wheel_torque_max), -wheel_torque_max);

    x_true = A_d*x_true + B_d*u;

    y = [x_true(1) + sigma_mag*randn; % phi
         x_true(3) + sigma_mag*randn; % psi
         x_true(2) + sigma_sun*randn; % theta - sun
         x_true(2) + sigma_horizon*randn; % theta - horizon
         x_true(4) + bias_true(1) + sigma_gyro*randn; % p
         x_true(5) + bias_true(2) + sigma_gyro*randn; % q
         x_true(6) + bias_true(3) + sigma_gyro*randn]; % r

    x_pred = A_d9*x_hat + B_d9*u; %8.96a
    P_pred = A_d9*P*A_d9' + Q_kf; %8.96b

    % Account for eclipse dropout
    sun_visible = sin(2*pi*tspan(k)/T_orbit) > -0.2;
    if sun_visible
        rows = [1,2,3,4,5,6,7];
    else
        rows = [1,2,4,5,6,7];
    end

    C_act = C_9(rows, :);
    R_act = R_kf(rows, rows);
    y_act = y(rows);

    K_k = P_pred*C_act' / (C_act*P_pred*C_act' + R_act); % 8.96c
    x_hat = x_pred + K_k*(y_act - C_act*x_pred); % 8.96e
    IKC = eye(9) - K_k*C_act;
    P = IKC*P_pred*IKC' + K_k*R_act*K_k'; %8.96d

    x_hist(:,k) = x_true;
    xhat_hist(:,k) = x_hat;
    u_hist(:,k) = u;
    P_theta_hist(k) = P(2,2);
    eclipse_hist(k) = ~sun_visible;
end

% Plotting

% angles
figure;
labels = {'\phi', '\theta', '\psi'};
for i = 1:3
    subplot(3,1,i);
    plot(tspan, rad2deg(x_hist(i,:)), ...
         tspan, rad2deg(xhat_hist(i,:)), '--');
    ylabel([labels{i} ' (deg)']);
    legend('True','Estimate');
end
xlabel('Time (s)');
sgtitle('Attitude');

% rates
figure;
labels_r = {'p (rad/s)', 'q (rad/s)', 'r (rad/s)'};
for i = 1:3
    subplot(3,1,i);
    plot(tspan, x_hist(i+3,:), ...
         tspan, xhat_hist(i+3,:), '--');
    ylabel(labels_r{i});
    legend('True','Estimate');
end
xlabel('Time (s)');
sgtitle('Body rates');

% bias
figure;
for i = 1:3
    subplot(3,1,i);
    plot(tspan, bias_true(i)*ones(1,length(tspan)), ...
         tspan, xhat_hist(i+6,:), '--');
    ylabel(sprintf('b_%d (rad/s)', i));
    legend('True','Estimate');
end
xlabel('Time (s)');
sgtitle('Gyro bias estimation');

% control torques
figure;
for i = 1:3
    subplot(3,1,i);
    plot(tspan, u_hist(i,:)*1000);
    ylabel(sprintf('\\tau_%d (mNm)', i));
end
xlabel('Time (s)');
sgtitle('Reaction wheel torques');

% P
figure;
plot(tspan, P_theta_hist(1,:)*1000);
ylabel(sprintf('\theta'));
xlabel('Time (s)');
sgtitle('P theta');