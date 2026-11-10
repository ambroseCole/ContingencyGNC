%% 3U ADCS Monte Carlo -- split, bug-fixed, v2
% v2 CHANGES: nadir (LVLH) target, gravity gradient + wheel momentum in the
% truth model, corrected linearized GG model in the LQR, Kalman filter removed
% (LQR on the true state), slew budget uses the momentum left in the wheels.
% Same initial-condition sampling, metrics and plots.
clc; clear; close all;
addpath('config', 'dynamics', 'attitude', 'environment', 'control', 'sim', 'analysis');

cfg = params_pyramid();
K_lqr = design_lqr(cfg);

N_runs = cfg.N_runs;  dt = cfg.dt;  tspan = cfg.tspan;
n_steps = length(tspan);
ss_start_idx = n_steps - round(cfg.steady_state_window / dt);

omega0_norms = zeros(N_runs, 1);
ss_errors    = zeros(N_runs, 1);
converged    = false(N_runs, 1);
settle_times = zeros(N_runs, 1);

fprintf('Running %d Monte Carlo trials...\n', N_runs);
for mc = 1:N_runs
    % --- Randomize initial conditions (unchanged) ---
    omega_mag = 0.005 + 0.095*rand();
    omega_dir = randn(3,1);
    omega_dir = omega_dir / norm(omega_dir);
    omega0 = omega_mag * omega_dir;

    q0 = randn(4,1);
    q0 = q0 / norm(q0);
    if q0(1) < 0, q0 = -q0; end

    omega0_norms(mc) = norm(omega0);

    euler_hist_mc = run_single(cfg, K_lqr, q0, omega0);   % angles relative to LVLH

    % --- Metrics (unchanged) ---
    ss_euler = euler_hist_mc(:, ss_start_idx:end);
    ss_error_per_step = sqrt(sum(ss_euler.^2, 1));
    ss_errors(mc) = rad2deg(mean(ss_error_per_step));
    converged(mc) = ss_errors(mc) < rad2deg(cfg.convergence_threshold);

    angle_error_hist = rad2deg(sqrt(sum(euler_hist_mc.^2, 1)));
    settle_idx = find(angle_error_hist < 1.0, 1, 'first');
    if ~isempty(settle_idx) && converged(mc)
        settle_times(mc) = tspan(settle_idx);
    else
        settle_times(mc) = NaN;
        fprintf('%d\n%d\n%d\n\n', omega0(1), omega0(2), omega0(3))
    end

    if mod(mc, 25) == 0
        fprintf('  Completed %d / %d runs\n', mc, N_runs);
    end
end
fprintf('\nDone. %d / %d converged.\n', sum(converged), N_runs);

res = struct('omega0_norms', omega0_norms, 'ss_errors', ss_errors, ...
             'converged', converged, 'settle_times', settle_times);
plot_mc_results(res, cfg);
