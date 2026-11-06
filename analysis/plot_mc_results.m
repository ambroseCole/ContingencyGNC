function plot_mc_results(res, cfg)
%PLOT_MC_RESULTS The three plots and summary from the original script. Unchanged.
omega0_norms = res.omega0_norms;  ss_errors = res.ss_errors;
converged = res.converged;  settle_times = res.settle_times;
N_runs = cfg.N_runs;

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
yline(rad2deg(cfg.convergence_threshold), 'r--', 'Convergence threshold', ...
      'LineWidth', 1.2, 'LabelHorizontalAlignment', 'left');
xlabel('Initial tumble rate ||\omega_0|| (rad/s)', 'FontSize', 12);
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
xlabel('Initial tumble rate ||\omega_0|| (rad/s)', 'FontSize', 12);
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

% --- Summary statistics ---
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
end
