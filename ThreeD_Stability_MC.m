clc; clear; close all;

%% ===== Monte Carlo Configuration =====

N_runs = 200;
convergence_threshold = 0.05;  % rad — if final angle error > this, mark as non-converged
steady_state_window = 200;     % last N seconds used to compute steady-state error
tspan_mc = 0:0.1:2000;
dt = 0.1;

% Preallocate results
omega0_norms = zeros(N_runs, 1);
ss_errors    = zeros(N_runs, 1);
converged    = false(N_runs, 1);
settle_times = zeros(N_runs, 1);

%% ===== Fixed Parameters =====

mu = 3.986e14;
alt = 500e3;
Re = 6.371e6;
r_orbit = Re + alt;
n = sqrt(mu/r_orbit^3);
T_orbit = 2*pi*sqrt(r_orbit^3/mu);

Ixx = 0.010;
Iyy = 0.040;
Izz = 0.045;
I = diag([Ixx, Iyy, Izz]);

wheel_torque_max = 1e-3;
wheel_momentum_max = 3e-3;

sigma_gyro = 0.001;
sigma_bias = 5e-4;
sigma_mag  = 0.017;
sigma_sun  = 0.005;
sigma_horizon = 0.009;
sigma_u    = 1e-6;

bias_true = [5e-4; 5e-4; 5e-4];

% LQR
A = zeros(6,6);
A(1,4) = 1; A(2,5) = 1; A(3,6) = 1;
A(4,1) = 4*n^2*(Iyy - Izz)/Ixx;
A(5,2) = -3*n^2*(Ixx - Izz)/Iyy;
A(6,3) = n^2*(Iyy - Ixx)/Izz;
A(4,6) = n*(Iyy - Izz - Ixx)/Ixx;
A(6,4) = n*(Ixx - Iyy + Izz)/Izz;

B = zeros(6,3);
B(4,1) = -1/Ixx;
B(5,2) = -1/Iyy;
B(6,3) = -1/Izz;

Q_lqr = diag([5,5,5,1,1,1]);
R_lqr = 15000*eye(3);
K_lqr = lqr(A,B,Q_lqr,R_lqr);

% Kalman
C_K = zeros(7,9);
C_K(1,1) = 1; C_K(2,3) = 1; C_K(3,2) = 1; C_K(4,2) = 1;
C_K(5,4) = 1; C_K(5,7) = 1;
C_K(6,5) = 1; C_K(6,8) = 1;
C_K(7,6) = 1; C_K(7,9) = 1;

Q_kf = diag([zeros(1,3), sigma_u^2*ones(1,3), sigma_bias^2*ones(1,3)]);
Q_kf(1,1) = 1e-10; Q_kf(2,2) = 1e-10; Q_kf(3,3) = 1e-10;
R_kf = diag([sigma_mag^2, sigma_mag^2, sigma_sun^2, sigma_horizon^2, ...
             sigma_gyro^2, sigma_gyro^2, sigma_gyro^2]);

A_9 = [A, zeros(6,3); zeros(3,9)];
B_9 = [B; zeros(3,3)];
A_d = eye(6) + A*dt;
B_d = B*dt;
C_9 = C_K;
sys_aug = c2d(ss(A_9, [B_9 eye(9)], eye(9), 0), dt);
A_d9 = sys_aug.A(:,1:9);
B_d9 = sys_aug.B(:,1:3);

% Target quaternion (nadir)
p_target = [1; 0; 0; 0];

Kp = 0.005 * eye(3);
Kd = 0.1   * eye(3);

n_steps = length(tspan_mc);
ss_start_idx = n_steps - round(steady_state_window / dt);

%% ===== Monte Carlo Loop =====

fprintf('Running %d Monte Carlo trials...\n', N_runs);

for mc = 1:N_runs
    
    % --- Randomize initial conditions ---
    % Tumble rate: uniform in [0.005, 0.10] rad/s per axis, random direction
    omega_mag = 0.005 + 0.095*rand();  % norm of omega0
    omega_dir = randn(3,1);
    omega_dir = omega_dir / norm(omega_dir);
    omega0 = omega_mag * omega_dir;
    
    % Random initial quaternion
    q0 = randn(4,1);
    q0 = q0 / norm(q0);
    if q0(1) < 0, q0 = -q0; end
    
    omega0_norms(mc) = norm(omega0);
    
    % --- Initialize sim state ---
    state = [q0; omega0];
    h_rw = zeros(3,1);
    mode = '';
    first_euler = true;
    u_prev = zeros(3,1);
    
    x_hat = zeros(9,1);
    P = diag([sigma_mag^2, sigma_sun^2, sigma_mag^2, ...
              sigma_gyro^2, sigma_gyro^2, sigma_gyro^2, ...
              0.1, 0.1, 0.1]);
    
    [eigenaxis, total_angle] = get_eigenaxis(q0, p_target);
    I_eff = eigenaxis' * I * eigenaxis;
    
    euler_hist_mc = zeros(3, n_steps);
    
    % --- Simulation loop ---
    for k = 1:n_steps
        q     = state(1:4);
        omega = state(5:7);
        
        r = error_quat(p_target, q);
        angle_error = 2*acos(abs(r(1)));
        rate_error  = norm(omega);
        
        omega_ref = slew_profile(tspan_mc(k), eigenaxis, total_angle, ...
                                 I_eff, wheel_torque_max, wheel_momentum_max);
        
        if rate_error > 0.001 && ~strcmp(mode, 'slew') && ~strcmp(mode, 'fine')
            mode = 'despin_coarse';
        elseif angle_error > 0.08 && ~strcmp(mode, 'fine')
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
                
                euler_true = quat2euler(q);
                y = [euler_true(1) + sigma_mag*randn;
                     euler_true(3) + sigma_mag*randn;
                     euler_true(2) + sigma_sun*randn;
                     euler_true(2) + sigma_horizon*randn;
                     omega(1) + bias_true(1) + sigma_gyro*randn;
                     omega(2) + bias_true(2) + sigma_gyro*randn;
                     omega(3) + bias_true(3) + sigma_gyro*randn];
                
                sun_visible = sin(2*pi*tspan_mc(k)/T_orbit) > -0.2;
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
        
        euler_hist_mc(:,k) = quat2euler(state(1:4));
    end
    
    % --- Compute steady-state error ---
    ss_euler = euler_hist_mc(:, ss_start_idx:end);
    ss_error_per_step = sqrt(sum(ss_euler.^2, 1));  % norm of euler angles
    ss_errors(mc) = rad2deg(mean(ss_error_per_step));
    
    % --- Convergence check ---
    converged(mc) = ss_errors(mc) < rad2deg(convergence_threshold);
    
    % --- Settling time (first time total angle error stays below 1 deg) ---
    angle_error_hist = rad2deg(sqrt(sum(euler_hist_mc.^2, 1)));
    settle_idx = find(angle_error_hist < 1.0, 1, 'first');
    if ~isempty(settle_idx) && converged(mc)
        settle_times(mc) = tspan_mc(settle_idx);
    else
        settle_times(mc) = NaN;
    end
    
    if mod(mc, 25) == 0
        fprintf('  Completed %d / %d runs\n', mc, N_runs);
    end
end

fprintf('\nDone. %d / %d converged.\n', sum(converged), N_runs);

%% ===== Plotting =====

% --- Plot 1: norm(omega0) vs steady-state error ---
figure('Position', [100 100 800 500]);
hold on;

scatter(omega0_norms(converged), ss_errors(converged), 40, ...
        [0.2 0.6 0.9], 'filled', 'MarkerEdgeColor', 'k', ...
        'MarkerFaceAlpha', 0.7);

if any(~converged)
    scatter(omega0_norms(~converged), ss_errors(~converged), 60, ...
            [0.9 0.2 0.2], 'x', 'LineWidth', 2);
end

yline(rad2deg(convergence_threshold), 'r--', 'Convergence threshold', ...
      'LineWidth', 1.2, 'LabelHorizontalAlignment', 'left');

xlabel('Initial tumble rate ||\\omega_0|| (rad/s)', 'FontSize', 12);
ylabel('Steady-state pointing error (deg)', 'FontSize', 12);
title('Monte Carlo: Initial Rate vs. Steady-State Error', 'FontSize', 14);
legend('Converged', 'Did not converge', 'Location', 'northwest');
set(gca, 'FontSize', 11);
grid on;
hold off;

% --- Plot 2: Settling time vs initial rate ---
figure('Position', [100 650 800 400]);
scatter(omega0_norms(converged), settle_times(converged), 40, ...
        [0.2 0.6 0.9], 'filled', 'MarkerEdgeColor', 'k', ...
        'MarkerFaceAlpha', 0.7);
xlabel('Initial tumble rate ||\\omega_0|| (rad/s)', 'FontSize', 12);
ylabel('Settling time to < 1 deg (s)', 'FontSize', 12);
title('Monte Carlo: Initial Rate vs. Settling Time', 'FontSize', 14);
set(gca, 'FontSize', 11);
grid on;

% --- Plot 3: Histogram of steady-state errors (converged only) ---
figure('Position', [950 100 600 400]);
histogram(ss_errors(converged), 30, 'FaceColor', [0.2 0.6 0.9], ...
          'EdgeColor', 'k', 'FaceAlpha', 0.8);
xlabel('Steady-state pointing error (deg)', 'FontSize', 12);
ylabel('Count', 'FontSize', 12);
title('Distribution of Pointing Accuracy (Converged Runs)', 'FontSize', 14);
xline(mean(ss_errors(converged)), 'r-', sprintf('Mean = %.3f deg', ...
      mean(ss_errors(converged))), 'LineWidth', 1.5, 'FontSize', 11);
set(gca, 'FontSize', 11);
grid on;

% --- Print summary statistics ---
fprintf('\n===== Monte Carlo Summary =====\n');
fprintf('Total runs:        %d\n', N_runs);
fprintf('Converged:         %d (%.1f%%)\n', sum(converged), 100*sum(converged)/N_runs);
fprintf('Not converged:     %d (%.1f%%)\n', sum(~converged), 100*sum(~converged)/N_runs);
fprintf('Mean SS error:     %.4f deg (converged)\n', mean(ss_errors(converged)));
fprintf('3-sigma SS error:  %.4f deg (converged)\n', 3*std(ss_errors(converged)));
fprintf('Mean settle time:  %.1f s (converged)\n', mean(settle_times(converged)));
fprintf('Max settle time:   %.1f s (converged)\n', max(settle_times(converged)));
fprintf('omega0 range:      [%.4f, %.4f] rad/s\n', min(omega0_norms), max(omega0_norms));
fprintf('================================\n');


%% ===== Functions =====

function qdot = quat_kinematics(q, omega)
    Omega = [0, -omega(1), -omega(2), -omega(3); ...
             omega(1), 0, omega(3), -omega(2); ...
             omega(2), -omega(3), 0, omega(1); ...
             omega(3), omega(2), -omega(1), 0];
    qdot = 0.5 * Omega * q;
end

function omegadot = omega_dynamics(I, tau, omega)
    omegadot = I \ (tau - cross(omega, I*omega));
end

function r = error_quat(p, q)
    p0=p(1); p1=p(2); p2=p(3); p3=p(4);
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
        omega_peak = sqrt(total_angle * alpha_max);
        t_accel    = omega_peak / alpha_max;
        t_coast    = 0;
    else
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
    q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
    phi = atan2(2*(q0*q1 + q2*q3), 1 - 2*(q1^2 + q2^2));
    sin_theta = 2*(q0*q2 - q3*q1);
    sin_theta = max(-1, min(1, sin_theta));
    theta = asin(sin_theta);
    psi = atan2(2*(q0*q3 + q1*q2), 1 - 2*(q2^2 + q3^2));
    euler = [phi; theta; psi];
end