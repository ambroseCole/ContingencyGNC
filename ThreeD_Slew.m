clc; clear; close all;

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
tspan = 0:dt:200;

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

phi = deg2rad(45);
theta = deg2rad(30);
q_1 = [cos(phi/2); sin(phi/2); 0; 0];
q_2 = [cos(theta/2); 0; sin(theta/2); 0 ];
p_target = quat_product(q_1, q_2);

% Initial: tumbling
q0    = [1; 0; 0; 0];  
omega0 = [0.0; -0.00; 0.00];
h_rw = zeros(3,1);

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
angle_hist = zeros(1, n_steps);
omega_ref_hist = zeros(3, n_steps);

for k = 1:length(tspan)
    q     = state(1:4);
    omega = state(5:7);
    
    r = error_quat(p_target, q);
    
    angle_error = 2*acos(abs(r(1)));
    rate_error  = norm(omega);
    
    omega_ref = slew_profile(tspan(k), eigenaxis, total_angle, ...
                             I_eff, wheel_torque_max, wheel_momentum_max);

    u = -Kd*(omega - omega_ref) - Kp*r(2:4);
    u = max(min(u, wheel_torque_max), -wheel_torque_max);

    h_rw = h_rw + (-u) * dt;
    
    state = rk4_step(state, u, I, dt);

    r_k = error_quat(p_target, q_hist(:,k));

    omega_ref_hist(:,k) = omega_ref;
    angle_hist(k) = rad2deg(2*acos(abs(r_k(1))));
    q_hist(:,k) = state(1:4);
    omega_hist(:,k) = state(5:7);
    u_hist(:, k) = u;
    h_hist(:, k) = h_rw;
end


% rates
figure;
labels_r = {'p (rad/s)', 'q (rad/s)', 'r (rad/s)'};
for i = 1:3
    subplot(3,1,i);
    plot(tspan, omega_hist(i,:));
    ylabel(labels_r{i});
    legend('True','Estimate');
end
xlabel('Time (s)');
sgtitle('Body rates');

% control torques
figure;
for i = 1:3
    subplot(3,1,i);
    plot(tspan, u_hist(i,:)*1000);
    ylabel(sprintf('\\tau_%d (mNm)', i));
end
xlabel('Time (s)');
sgtitle('Reaction wheel torques');

figure;
labels_r = {'p', 'q', 'r'};
for i = 1:3
    subplot(3,1,i);
    plot(tspan, omega_hist(i,:), 'b', tspan, omega_ref_hist(i,:), 'r--');
    ylabel([labels_r{i} ' (rad/s)']);
    legend('Actual','Reference');
end
sgtitle('Omega tracking');

figure;
for i = 1:3
    subplot(3,1,i);
    plot(tspan, h_hist(i,:)*1000);
    yline(wheel_momentum_max*1000, 'r--');
    yline(-wheel_momentum_max*1000, 'r--');
    ylabel(sprintf('h_%d (mNm·s)', i));
end
sgtitle('Wheel momentum');