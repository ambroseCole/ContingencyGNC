 I = 10;
dt = 0.1;

bias = 0.05;
sigma_att = 0.05;
sigma_gyro = 0.01
sigma_u = 8e-3; % hand-tuned
sigma_b = 7e-3; % hand-tuned

% Open Loop

A = [0 1; 0 0]; % State: [theta; thetadot; b]
B = [0; 1/I];
C = [0 1];
D = 0;

sys = ss(A,B,C,D);
sys_d = c2d(sys, dt);
pol = pole(sys);
Q = diag([100,1]);
K_2 = lqr(A,B,Q,1);
K = [K_2, 0];

% Sensors + Kalman

A_3 = [0 1 0; 0 0 0; 0 0 0]; % State: [theta; thetadot; b]
B_3 = [0; 1/I; 0];
C_3 = [1 0 0; 0 1 1];
D_3 = 0;

sys_kf = ss(A_3,[B_3 eye(3)], C_3, D_3); % Augment B with eye(3) for noise (input w) | error space
sys_kf_d = c2d(sys_kf, dt);
Q_kf = diag([1e-10, sigma_u^2, sigma_b^2]);
R_kf = diag([sigma_att^2, sigma_gyro^2]);
[kalmf, L, P] = kalman(sys_kf_d,Q_kf, R_kf);

% Create compensator

Ac = A_3 - B_3*K - L*C_3;
Bc = L;
Cc = -K;
Dc = 0;

compensator = ss(Ac, Bc, Cc, Dc, dt);

% Close loop by iterating bc this is getting annoying]

A_d = eye(2) + A*dt;
B_d = B*dt;

tspan = 0:dt:30;

x_true = [0.5; 0];
x_hat = zeros(3,1);

x_hist    = zeros(2,length(tspan));
xhat_hist = zeros(3,length(tspan));

for k = 1:length(tspan)
    u = -K * x_hat;
    x_true = A_d*x_true + B_d * u;

    y = [x_true(1) + sigma_att*randn; x_true(2) + bias + sigma_gyro*randn];

    x_hat = sys_kf_d.A(:,1:3)*x_hat + sys_kf_d.B(:,1)*u + L*(y - C_3*x_hat);
    
    x_hist(:,k) = x_true;
    xhat_hist(:,k) = x_hat;
end

figure;
subplot(3,1,1); plot(tspan, x_hist(1,:), tspan, xhat_hist(1,:),'--');
ylabel('theta (rad)'); legend('True','Estimate');

subplot(3,1,2); plot(tspan, x_hist(2,:), tspan, xhat_hist(2,:),'--');
ylabel('thetadot (rad/s)'); legend('True','Estimate');

subplot(3,1,3); plot(tspan, bias*ones(1,length(tspan)), tspan, xhat_hist(3,:),'--');
ylabel('bias (rad/s)'); legend('True','Estimated');

% Without estimator for comparison

x_true = [0.5; 0];
x_hist_noest = zeros(2,length(tspan));

for k = 1:length(tspan)
    x_true = A_d*x_true + B_d * u;

    y_raw = [x_true(1) + sigma_att*randn; x_true(2) + bias + sigma_gyro*randn];
    
    u = -K_2*y_raw;

    x_true = A_d*x_true + B_d*u;
    x_hist_noest(:,k) = x_true;
end

figure;
subplot(3,1,1); plot(tspan, x_hist_noest(1,:));
ylabel('theta (rad)'); legend('Response');

subplot(3,1,2); plot(tspan, x_hist_noest(2,:));
ylabel('thetadot (rad/s)'); legend('Respone');

% Comparison

figure;
plot(tspan, x_hist(1,:), 'b', tspan, x_hist_noest(1,:), 'r--');
ylabel('theta (rad)');
legend('LQG with estimator', 'Raw feedback, no estimator');
yline(0, 'k:');
title('Effect of gyro bias on pointing accuracy');

% Note: to be used for small angle regulation and  nadir pointing