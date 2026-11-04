clc; clear; close all;

% Earth + orbit details

mu = 3.986e14;
alt = 500e3;
Re = 6.371e6;
r_orbit = Re + alt;
n = sqrt(mu/r_orbit^3);
T_orbit = 2*pi*sqrt(r_orbit^3/mu);

% Define the cubesat we're working with

Ixx = 0.010;  % kg·m²
Iyy = 0.040;
Izz = 0.045; 
I = diag([Ixx, Iyy, Izz]);

wheel_torque_max = 1e-3; 
wheel_momentum_max = 3e-3;
wheel_inertia = 1e-5;

gyro_max = 5e-4;
sigma_gyro = 0.001;
sigma_bias = 5e-4;
sigma_mag  = 0.017;
sigma_sun  = 0.005;
sigma_horizon = 0.009;
sigma_u    = 1e-6;

% Misc

dt = 0.1;
tspan = 0:dt:200;

%% --- LQR Setup ---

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

bias_true = [5e-4;5e-4;5e-4];

% Initialize estimator

y_init = zeros(1,7);

x_hat = zeros(9,1);

P = diag([sigma_mag^2, sigma_sun^2, sigma_mag^2, ...
          sigma_gyro^2, sigma_gyro^2, sigma_gyro^2, ...
          0.1, 0.1, 0.1]);

first_euler = true;
u_prev = zeros(3,1);

%% --- Quat Setup ---

% Initial: tumbling
q0    = [1; 2; 1; 1];  
omega0 = [0.05; -0.04; 0.03];
h_rw = zeros(3,1);
mode = '';

% Slew setup
phi = deg2rad(0);
theta = deg2rad(0);
q_1 = [cos(phi/2); sin(phi/2); 0; 0];
q_2 = [cos(theta/2); 0; sin(theta/2); 0 ];
p_target = quat_product(q_1, q_2);

state = [q0; omega0];

% Hand-tuned gains
Kp = 0.005 * eye(3); 
Kd = 0.1   * eye(3);

% Eigenaxis stuff
[eigenaxis, total_angle] = get_eigenaxis(q0, p_target);
I_eff = eigenaxis' * I * eigenaxis;

% Initialize history arrays
n_steps = length(tspan);
q_hist     = zeros(4, n_steps);
omega_hist = zeros(3, n_steps);
u_hist     = zeros(3, n_steps);
h_hist     = zeros(3, n_steps);
euler_hist = zeros(3, n_steps);
omega_ref_hist = zeros(3, n_steps);
target_angle_hist = zeros(3, n_steps);
xhat_hist = zeros(3, n_steps);

for k = 1:length(tspan)
    q     = state(1:4);
    omega = state(5:7);
    
    r = error_quat(p_target, q);
    
    angle_error = 2*acos(abs(r(1)));
    rate_error  = norm(omega);
    
    omega_ref = slew_profile(tspan(k), eigenaxis, total_angle, ...
                             I_eff, wheel_torque_max, wheel_momentum_max);
    
    if rate_error > 0.001 & ~strcmp(mode, 'slew') & ~strcmp(mode, 'fine')
        mode = 'despin_coarse';
    elseif angle_error > 0.08 & ~strcmp(mode, 'fine')
        mode = 'slew';
    else
        mode = 'fine';
    end
    
    if strcmp(mode, 'despin_coarse')
        u = despin_control(omega, h_rw, I, wheel_torque_max, wheel_momentum_max, Kd);
    elseif strcmp(mode, 'slew')
        u = -Kd*(omega - omega_ref) - Kp*r(2:4);
        u = max(min(u, wheel_torque_max), -wheel_torque_max);
    else
        if first_euler
            x_hat(1:3) = quat2euler(q);
            x_hat(4:6) = omega;
            x_hat(7:9) = zeros(3,1);
            P = diag([angle_error^2, angle_error^2, angle_error^2, ...
                  sigma_gyro^2, sigma_gyro^2, sigma_gyro^2, ...
                  0.1, 0.1, 0.1]);
            first_euler = false;

            u = -K_lqr * x_hat(1:6);
            u = max(min(u, wheel_torque_max), -wheel_torque_max);
        else
            x_pred = A_d9 * x_hat + B_d9 * u_prev;
            P_pred = A_d9 * P * A_d9' + Q_kf;
    
            euler_true = quat2euler(q);  % truth for generating noisy measurements
            y = [euler_true(1) + sigma_mag*randn;
                 euler_true(3) + sigma_mag*randn;
                 euler_true(2) + sigma_sun*randn;
                 euler_true(2) + sigma_horizon*randn;
                 omega(1) + bias_true(1) + sigma_gyro*randn;
                 omega(2) + bias_true(2) + sigma_gyro*randn;
                 omega(3) + bias_true(3) + sigma_gyro*randn];
            
            sun_visible = sin(2*pi*tspan(k)/T_orbit) > -0.2;
            if sun_visible
                rows = 1:7;
            else
                rows = [1,2,4,5,6,7];
            end
            
            C_act = C_9(rows, :);
            R_act = R_kf(rows, rows);
            y_act = y(rows);
            
            K_k = P_pred * C_act' / (C_act * P_pred * C_act' + R_act);
            x_hat = x_pred + K_k * (y_act - C_act * x_pred);
            IKC = eye(9) - K_k * C_act;
            P = IKC * P_pred * IKC' + K_k * R_act * K_k';

            xhat_hist(:,k) = x_hat(1:3);
            
            u = -K_lqr * x_hat(1:6);
            u = max(min(u, wheel_torque_max), -wheel_torque_max);
        end
    end

    u_prev = u;

    h_rw = h_rw + (-u) * dt;
    
    if strcmp(mode, 'fine')
        state = rk4_step(state, -u, I, dt);
    else
        state = rk4_step(state, u, I, dt);
    end
    
    omega_ref_hist(:,k) = omega_ref;
    q_hist(:,k) = state(1:4);
    omega_hist(:,k) = state(5:7);
    u_hist(:, k) = u;
    h_hist(:, k) = h_rw;
    euler_hist(:, k) = quat2euler(state(1:4));
    target_angle_hist(:, k) = quat2euler(p_target);
    mode_hist(k) = string(mode);

    r_k = error_quat(p_target, q_hist(:,k));
end

%% --- Plotting ---

% Angles

figure;
labels_r = {'\phi (rad)', '\theta (rad)', '\psi (rad)'};
for i = 1:3
    subplot(3,1,i);
    plot(tspan, euler_hist(i,:), ...
         tspan, xhat_hist(i,:), '--');
    ylabel(labels_r{i});
    legend('True','Estimate');
end
xlabel('Time (s)');
sgtitle('Body angles');

% Rates
figure;
labels_r = {'p (rad/s)', 'q (rad/s)', 'r (rad/s)'};
for i = 1:3
    subplot(3,1,i);
    plot(tspan, omega_hist(i,:), ...
         tspan, omega_hist(i,:), '--');
    ylabel(labels_r{i});
    legend('True','Estimate');
end
xlabel('Time (s)');
sgtitle('Body rates');

% Control torques
figure;
for i = 1:3
    subplot(3,1,i);
    plot(tspan, u_hist(i,:)*1000);
    ylabel(sprintf('\\tau_%d (mNm)', i));
end
xlabel('Time (s)');
sgtitle('Reaction wheel torques');

% Wheel momentum
figure;
for i = 1:3
    subplot(3,1,i);
    plot(tspan, h_hist(i,:)*1000);
    yline(wheel_momentum_max*1000, 'r--');
    yline(-wheel_momentum_max*1000, 'r--');
    ylabel(sprintf('h_%d (mNm·s)', i));
end
sgtitle('Wheel momentum');

%% --- Functions ---

function qdot = quat_kinematics(q, omega)
    Omega = [0, -omega(1), -omega(2), -omega(3); ...
             omega(1), 0, omega(3), -omega(2); ...
             omega(2), -omega(3), 0, omega(1); ...
             omega(3), omega(2), -omega(1), 0]; % Yang eq 3.65
    qdot = 0.5 * Omega * q;
end

function omegadot = omega_dynamics(I, tau, omega)
    omegadot = I \ (tau - cross(omega, I*omega)); % eq 4.5
end

function r = error_quat(p, q)
    p0=p(1); p1=p(2); p2=p(3); p3=p(4); % eq 12.1
    r = [ p0,  p1,  p2,  p3;
         -p1,  p0,  p3, -p2;
         -p2, -p3,  p0,  p1;
         -p3,  p2, -p1,  p0] * q;
end

function pq = quat_product(p, q)
    p0=p(1); p1=p(2); p2=p(3); p3=p(4);
    pq = [ p0, -p1, -p2, -p3;
           p1,  p0, -p3,  p2;
           p2,  p3,  p0, -p1;
           p3, -p2,  p1,  p0] * q;
end

function state_dot = spacecraft_dynamics(state, tau, I)
    q     = state(1:4);
    omega = state(5:7);
    qdot      = quat_kinematics(q, omega);
    omega_dot = omega_dynamics(I, tau, omega);
    state_dot = [qdot; omega_dot];
end

% RK4 stuff
function state_new = rk4_step(state, tau, I, dt)
    k1 = spacecraft_dynamics(state, tau, I);
    k2 = spacecraft_dynamics(state+dt/2*k1, tau, I);
    k3 = spacecraft_dynamics(state+dt/2*k2, tau, I);
    k4 = spacecraft_dynamics(state+dt*k3, tau, I);
    state_new = state + dt/6*(k1 + 2*k2 + 2*k3 + k4);
    state_new(1:4) = state_new(1:4) / norm(state_new(1:4));
end

function u = despin_control(omega, h_rw, I, tau_max, h_max, Kd)
    u = -Kd * omega;
    
    for i = 1:3
        h_headroom = h_max - abs(h_rw(i));
        if h_headroom < 0.0005
            u(i) = 0;
        end
    end
    
    u = max(min(u, tau_max), -tau_max);
end

function omega_ref = slew_profile(t, eigenaxis, total_angle, I_axis, tau_max, h_max)
    omega_max = h_max / I_axis;
    
    alpha_max = tau_max / I_axis;
    
    t_accel = omega_max / alpha_max;
    
    angle_accel = 0.5 * omega_max * t_accel;
    
    if 2 * angle_accel >= total_angle
        % Short slew — triangular
        omega_peak = sqrt(total_angle * alpha_max);
        t_accel    = omega_peak / alpha_max;
        t_coast    = 0;
    else
        % Long slew — trapezoidal
        omega_peak = omega_max;
        angle_coast = total_angle - 2*angle_accel;
        t_coast     = angle_coast / omega_peak;
    end
    
    t_total = 2*t_accel + t_coast;
    
    if t < 0
        omega_mag = 0;
    elseif t < t_accel
        omega_mag = alpha_max * t; 
    elseif t < t_accel + t_coast
        omega_mag = omega_peak; 
    elseif t < t_total
        omega_mag = omega_peak - alpha_max*(t - t_accel - t_coast);
    else
        omega_mag = 0; 
    end
    
    omega_ref = omega_mag * eigenaxis;
end

function [eigenaxis, total_angle] = get_eigenaxis(q_start, p_target)
    r = error_quat(p_target, q_start);
    
    total_angle = 2 * acos(abs(r(1)));
    
    if total_angle < 1e-6
        eigenaxis = [0; 0; 1];
    else
        eigenaxis = r(2:4) / sin(total_angle/2);
        eigenaxis = eigenaxis / norm(eigenaxis);
    end
end

function euler = quat2euler(q)
    % Quaternion to Euler angles (3-2-1 / ZYX)
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);

    phi = atan2(2*(q0*q1 + q2*q3), 1 - 2*(q1^2 + q2^2));

    sin_theta = 2*(q0*q2 - q3*q1);
    sin_theta = max(-1, min(1, sin_theta));
    theta = asin(sin_theta);

    psi = atan2(2*(q0*q3 + q1*q2), 1 - 2*(q2^2 + q3^2));

    euler = [phi; theta; psi];
end

function q = euler2quat(euler)
    % Euler angles (3-2-1 / ZYX) to quaternion
    phi = euler(1); theta = euler(2); psi = euler(3);

    cp = cos(phi/2);   sp = sin(phi/2);
    ct = cos(theta/2); st = sin(theta/2);
    cy = cos(psi/2);   sy = sin(psi/2);

    q = [ cp*ct*cy + sp*st*sy;
          sp*ct*cy - cp*st*sy;
          cp*st*cy + sp*ct*sy;
          cp*ct*sy - sp*st*cy ];

    if q(1) < 0
        q = -q;
    end
end
