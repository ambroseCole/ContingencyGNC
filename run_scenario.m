%% run_scenario.m -- one simulation of a named scenario, everything vs. time
% Pick a scenario at the top. Old scenarios stay as cases so they can be rerun.
%
% Needs run_single to return a second output, simlog, with (one column per step):
%   simlog.t        1 x n   time [s]
%   simlog.ang_err  1 x n   principal angle to the LVLH target [rad]
%   simlog.omega    3 x n   body rate [rad/s]
%   simlog.h_w      N x n   wheel momentum [N m s]
%   simlog.tau_cmd  3 x n   commanded body torque [N m]
%   simlog.tau_del  3 x n   wheel torque on the body, -W*u_applied [N m]
%   simlog.u_w      N x n   applied wheel torques [N m]
%   simlog.sat      N x n   logical, wheel hit a limit this step
%   simlog.healthy  N x n   logical, health mask
%   simlog.mode     1 x n   0 = detumble, 1 = despin, 2 = slew, 3 = fine
%   simlog.B_B      3 x n   magnetic field, body axes [T]
%   simlog.m_app    3 x n   applied magnetorquer dipole [A m^2]
%   simlog.dumping  1 x n   logical, momentum dumping active
%   optional: simlog.wheel_speed (N x n, rad/s), simlog.replan (1 x n logical)
% and to read cfg.faults and cfg.h_w0 (initial wheel momentum, default zeros).
clc; clear; close all;
addpath('config', 'dynamics', 'attitude', 'environment', 'control', 'sim', 'analysis');

scenario_name = 'mirror_sun_hold';     % <-- pick the scenario

no_faults = struct('t', {}, 't_end', {}, 'idx', {}, 'type', {});
cfg = mirror_rw250();
rng(1);

switch scenario_name
    case 'fault_pair'          % Week 2: seizure, then a blackout leaving 2 wheels
        cfg.tspan  = 0:cfg.dt:3000;
        cfg.faults = struct( ...
            't',     {800,      1500       }, ...
            't_end', {Inf,      1900       }, ...
            'idx',   {1,        3          }, ...
            'type',  {'seized', 'no_torque'});
        q0 = randn(4,1);  q0 = q0/norm(q0);  if q0(1) < 0, q0 = -q0; end
        omega0 = [0.02; -0.01; 0.015];

    case 'poor_deployment'     % Week 3: tumble with more momentum than the wheels can hold
        cfg.tspan  = 0:cfg.dt:12000;   % ~2 orbits: detumble, then dumping episodes
        cfg.faults = no_faults;
        q0 = randn(4,1);  q0 = q0/norm(q0);  if q0(1) < 0, q0 = -q0; end
        omega0 = [0.15; -0.10; 0.20];  % |I*omega0| is well above the wheel capacity
    case 'poor_deployment_mirror'
        cfg = mirror_rw250();          % or params_3u_rw222()
        cfg.tspan = 0:cfg.dt:12*2*pi/cfg.n;    % ~6 orbits
        H_cap  = cfg.wheel_momentum_max;      % one wheel's capacity [N m s]
        H0_mag = 3 * H_cap;                   % "poor": 3x what one wheel can hold
        d = randn(3,1);  d = d / norm(d);
        q0 = randn(4,1);  q0 = q0/norm(q0);  if q0(1) < 0, q0 = -q0; end
        cfg.faults = struct( ...
            't',     {800,      1500       }, ...
            't_end', {Inf,      1900       }, ...
            'idx',   {1,        3          }, ...
            'type',  {'seized', 'no_torque'});
        omega0 = cfg.I \ (H0_mag * d);        % rate that carries that momentum
    case 'mirror_sun_hold'     % Week 4: secular SRP with the membrane facing the Sun
        cfg = mirror_rw250();
        cfg.tspan = 0:cfg.dt:3*2*pi/cfg.n;         % 3 orbits
        cfg.faults = no_faults;
        cfg.ref.type      = 'sun_hold';
        cfg.ref.sun_angle = deg2rad(45);            % both SRP terms act; 0 = face-on
        cfg.ref.roll      = 0;
        [q0, ~] = ref_attitude(0, cfg);             % start on the reference, at rest
        omega0  = zeros(3,1);
    otherwise
        error('Unknown scenario: %s', scenario_name);
end

% "Recovered" = error back below this and staying there. Set it well above
% the steady-state error and well below the transient.
recover_thresh = deg2rad(0.1);         % rad

%% ===== Run =====
K_lqr = design_lqr(cfg);
[euler_hist, simlog] = run_single(cfg, K_lqr, q0, omega0);
t = simlog.t;  N = size(simlog.h_w, 1);
h_max = cfg.wheel_momentum_max;

% Total angular momentum magnitude (same in body and inertial axes)
H_norm = vecnorm(cfg.I * simlog.omega + cfg.W * simlog.h_w, 2, 1);
frac   = max(abs(simlog.h_w), [], 1) / h_max;      % fullest wheel, fraction of h_max

% Mode events
i_det_end = find(simlog.mode(1:end-1) == 0 & simlog.mode(2:end) ~= 0, 1, 'first');
i_fine    = find(simlog.mode == 3, 1, 'first');
extra_t   = [];
if ~isempty(i_det_end), extra_t = t(i_det_end + 1); end

%% ===== Scenario metrics =====
fprintf('\n===== Scenario: %s =====\n', scenario_name);
fprintf('|I*w0 + W*h_w0|            %.2e N m s  (single-wheel h_max %.1e)\n', H_norm(1), h_max);
if ~any(simlog.mode == 0)
    fprintf('Detumble                   not used\n');
elseif isempty(i_det_end)
    fprintf('Detumble                   entered but NEVER exited\n');
else
    fprintf('Detumble exit              t = %.0f s, |H| = %.2e N m s\n', t(i_det_end+1), H_norm(i_det_end+1));
end
if ~isempty(i_fine)
    fprintf('First fine pointing        t = %.0f s\n', t(i_fine));
else
    fprintf('First fine pointing        NOT reached\n');
end
starts = find(diff([false, logical(simlog.dumping)]) == 1);
fprintf('Dumping episodes           %d (%.0f s total)\n', numel(starts), sum(simlog.dumping)*cfg.dt);
fprintf('Peak wheel fill            %.0f %% of h_max\n', 100*max(frac));
fprintf('Steps with a wheel limited %.2f %%\n', 100*mean(any(simlog.sat, 1)));
if ~isempty(i_fine)
    fine_after = t >= t(i_fine);
    fprintf('Max error after first fine %.4f deg\n', rad2deg(max(simlog.ang_err(fine_after))));
end
fprintf('Final error                %.4f deg\n', rad2deg(simlog.ang_err(end)));

%% ===== Fault response metrics (only if the scenario has faults) =====
fault_t = [cfg.faults.t];
for k = 1:numel(cfg.faults)
    f = cfg.faults(k);
    later  = fault_t(fault_t > f.t);
    t_stop = min([later, Inf]);
    after  = t >= f.t & t < t_stop;
    pre    = t >= f.t - 200 & t < f.t;
    [rec_note, ~] = recovery(t, simlog.ang_err, after, recover_thresh, f.t);
    fprintf('Fault %d: wheel %d %s at t = %.0f s\n', k, f.idx, f.type, f.t);
    fprintf('  pre-fault mean error   %.4f deg\n', rad2deg(mean(simlog.ang_err(pre))));
    fprintf('  peak error in window   %.3f deg\n', rad2deg(max(simlog.ang_err(after))));
    fprintf('  recovery from fault    %s\n', rec_note);
    if isfinite(f.t_end)
        back = t >= f.t_end & t < t_stop;
        [rec_note_end, ~] = recovery(t, simlog.ang_err, back, recover_thresh, f.t_end);
        fprintf('  recovery from t_end    %s\n', rec_note_end);
    end
    margin = min(h_max - max(abs(simlog.h_w(:, after)), [], 1));
    fprintf('  min momentum margin    %.2e N m s\n', margin);
    fprintf('  steps saturated        %.1f %%\n', 100*mean(any(simlog.sat(:, after), 1)));
end

%% ===== Plots =====
% Lines: red dashed = fault, green dashed = blackout end, blue dash-dot = detumble exit
faults = cfg.faults;
names  = arrayfun(@(i) sprintf('wheel %d', i), 1:N, 'UniformOutput', false);

figure('Name', 'Attitude', 'Position', [50 50 1000 750]);
subplot(3,1,1);
semilogy(t, rad2deg(max(simlog.ang_err, 1e-6)), 'LineWidth', 1.2); grid on;
ylabel('Pointing error (deg)'); title(['Attitude response: ' strrep(scenario_name, '_', ' ')]);
xlim(t([1 end])); mark_events(faults, extra_t);
subplot(3,1,2);
plot(t, rad2deg(euler_hist), 'LineWidth', 1); grid on;
ylabel('Angles rel. LVLH (deg)'); legend('pitch (x)', 'yaw (y)', 'roll (z)');
xlim(t([1 end])); mark_events(faults, extra_t);
subplot(3,1,3);
plot(t, simlog.omega, 'LineWidth', 1); grid on;
ylabel('\omega (rad/s)'); xlabel('Time (s)'); legend('\omega_x', '\omega_y', '\omega_z');
xlim(t([1 end])); mark_events(faults, extra_t);

figure('Name', 'Momentum', 'Position', [100 50 1000 750]);
subplot(3,1,1);
plot(t, simlog.h_w, 'LineWidth', 1); grid on; hold on;
plot(t([1 end]),  h_max*[1 1], 'k:', 'HandleVisibility', 'off');
plot(t([1 end]), -h_max*[1 1], 'k:', 'HandleVisibility', 'off');
hold off;
ylabel('h_w (N m s)'); title('Wheel momentum (dotted = h_{max})'); legend(names);
xlim(t([1 end])); mark_events(faults, extra_t);
subplot(3,1,2);
plot(t, H_norm, 'LineWidth', 1.2); grid on;
ylabel('|H_{total}| (N m s)'); title('Total angular momentum (only external torques change it)');
xlim(t([1 end])); mark_events(faults, extra_t);
subplot(3,1,3);
plot(t, frac, 'LineWidth', 1.2); grid on; hold on;
plot(t([1 end]), cfg.dump.on*[1 1],  'r:', 'HandleVisibility', 'off');
plot(t([1 end]), cfg.dump.off*[1 1], 'g:', 'HandleVisibility', 'off');
stairs(t, double(simlog.dumping), 'k', 'LineWidth', 1);
hold off;
ylim([0 1.1]); ylabel('Fullest wheel / h_{max}'); xlabel('Time (s)');
title('Dumping (black = on; red/green dotted = on/off thresholds)');
xlim(t([1 end])); mark_events(faults, extra_t);

figure('Name', 'Magnetics', 'Position', [150 50 1000 600]);
subplot(2,1,1);
plot(t, simlog.B_B * 1e6, 'LineWidth', 1); grid on;
ylabel('B, body axes (\muT)'); legend('B_x', 'B_y', 'B_z');
title('Magnetic field seen by the spacecraft');
xlim(t([1 end])); mark_events(faults, extra_t);
subplot(2,1,2);
plot(t, simlog.m_app, 'LineWidth', 1); grid on; hold on;
plot(t([1 end]),  max(cfg.mtq.m_max)*[1 1], 'k:', 'HandleVisibility', 'off');
plot(t([1 end]), -max(cfg.mtq.m_max)*[1 1], 'k:', 'HandleVisibility', 'off');
hold off;
ylabel('m applied (A m^2)'); xlabel('Time (s)'); legend('m_x', 'm_y', 'm_z');
title('Magnetorquer dipole (B-dot during detumble, cross-product law while dumping)');
xlim(t([1 end])); mark_events(faults, extra_t);

figure('Name', 'Control', 'Position', [200 50 1000 750]);
subplot(3,1,1);
plot(t, simlog.tau_cmd, 'LineWidth', 1); grid on;
ylabel('\tau_{cmd} (N m)'); title('Commanded body torque'); legend('x', 'y', 'z');
xlim(t([1 end])); mark_events(faults, extra_t);
subplot(3,1,2);
tau_mtq = cross(simlog.m_app, simlog.B_B, 1);      % magnetorquer torque (start-of-step B)
plot(t, vecnorm(simlog.tau_cmd - (simlog.tau_del + tau_mtq), 2, 1), 'LineWidth', 1); grid on;
ylabel('|\tau_{cmd} - \tau_{del}| (N m)');
title('Torque shortfall: commanded minus delivered (wheels + magnetorquers)');
xlim(t([1 end])); mark_events(faults, extra_t);
subplot(3,1,3);
stairs(t, simlog.mode, 'LineWidth', 1.2); grid on; hold on;
if isfield(simlog, 'replan')
    plot(t(simlog.replan), simlog.mode(simlog.replan), 'ko', 'MarkerFaceColor', 'k');
end
hold off;
ylim([-0.5 3.5]); yticks(0:3); yticklabels({'detumble', 'despin', 'slew', 'fine'});
ylabel('Mode'); xlabel('Time (s)');
xlim(t([1 end])); mark_events(faults, extra_t);

n = numel(t);
src   = {simlog.tau_gg, simlog.tau_srp, simlog.tau_mag};
names_env = {'gravity gradient', 'SRP', 'magnetorquers'};
dH = zeros(numel(src), n);
for j = 1:numel(src)
    tau_I = zeros(3, n);
    for k = 1:n
        tau_I(:, k) = quat2dcm(simlog.q(:, k)) * src{j}(:, k);
    end
    dH(j, :) = vecnorm(cumtrapz(t, tau_I, 2), 2, 1);
end

figure('Name', 'Environment', 'Position', [250 50 1000 800]);
subplot(3,1,1);
semilogy(t, max(vecnorm(simlog.tau_gg,  2, 1), 1e-12), 'LineWidth', 1); hold on;
semilogy(t, max(vecnorm(simlog.tau_srp, 2, 1), 1e-12), 'LineWidth', 1);
semilogy(t, max(vecnorm(simlog.tau_mag, 2, 1), 1e-12), 'LineWidth', 1);
plot(t([1 end]), cfg.wheel_torque_max*[1 1], 'k:', 'HandleVisibility', 'off');
hold off; grid on;
ylabel('|\tau| (N m)'); legend(names_env, 'Location', 'best');
title('Environmental torque magnitudes (dotted = one wheel''s torque limit)');
xlim(t([1 end])); mark_events(faults, extra_t);

subplot(3,1,2);
plot(t, dH, 'LineWidth', 1.2); grid on; hold on;
plot(t([1 end]), h_max*[1 1], 'k:', 'HandleVisibility', 'off');
hold off;
ylabel('|\int \tau dt| (N m s)'); legend(names_env, 'Location', 'best');
title('Momentum each torque has added, inertial frame (dotted = one wheel''s capacity)');
xlim(t([1 end])); mark_events(faults, extra_t);

subplot(3,1,3);
plot(t, simlog.cos_sun, 'LineWidth', 1.2); grid on; hold on;
stairs(t, simlog.nu, 'k', 'LineWidth', 1);
hold off; ylim([-1.1 1.1]);
ylabel('cos(Sun, membrane normal)'); xlabel('Time (s)');
legend('cos \theta (front +, back -)', 'sunlit (1) / eclipse (0)', 'Location', 'best');
title('Sun geometry: explains when SRP is large');
xlim(t([1 end])); mark_events(faults, extra_t);