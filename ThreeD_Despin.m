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

p_target = [1; 0; 0; 0];

% Initial: tumbling
q0    = [1; 0; 0; 0];  
omega0 = [0.03; -0.02; 0.05];
h_rw = zeros(3,1);

state = [q0; omega0];

% Hand-tuned gains
Kp = 0.005 * eye(3); 
Kd = 0.1   * eye(3);

for k = 1:length(tspan)
    q     = state(1:4);
    omega = state(5:7);
    
    r = error_quat(p_target, q);
    
    angle_error = 2*acos(abs(r(1)));
    rate_error  = norm(omega);
    
    if rate_error > 0.001
        % 1. Hand off to LQG fine pointing
        % 2. convert quaternion to Euler angles for LQR
        % 3. feed into existing controller
        mode = 'despin';
    elseif angle_error > 0.08
        mode = 'slew';
    else
        mode = 'fine';
    end
    
    if strcmp(mode, 'despin')
        u = despin_control(omega, h_rw, I, wheel_torque_max, wheel_momentum_max, Kd);
    elseif strcmp(mode, 'slew')
        u = -Kp * r(2:4) - Kd * omega;
        u = max(min(u, wheel_torque_max), -wheel_torque_max);
    else
        % use fine nadir pointing model
        u = zeros(3,1);
    end

    h_rw = h_rw + (-u) * dt;
    
    state = rk4_step(state, u, I, dt);
    
    q_hist(:,k)     = state(1:4);
    omega_hist(:,k) = state(5:7);
    u_hist(:,k)     = u;
    mode_hist(k)    = strcmp(mode, 'despin');
end

% rates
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

% control torques
figure;
for i = 1:3
    subplot(3,1,i);
    plot(tspan, u_hist(i,:)*1000);
    ylabel(sprintf('\\tau_%d (mNm)', i));
end
xlabel('Time (s)');
sgtitle('Reaction wheel torques');
