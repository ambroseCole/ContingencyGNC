function s2_roll_plots(RR, out_dir)
%S2_ROLL_PLOTS F7: constant roll on the extended domain (step 3a).
%   Left: ready radius vs roll per health state (below zero = no ready state).
%   Middle: recovery time from zero momentum vs roll ("never" drawn on the top edge).
%   Right: what roll does to the acquisition itself: the hold-to-tracking
%   rotation and the slew's peak body momentum (separate axes, no dual y-axis).
if nargin < 2, out_dir = ''; end
ns  = numel(RR.states);
col = hex2rgb({'#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4'});
sty = {'-', '--', ':', '-.', '-'};
mrk = {'o', 's', 'd', '^', 'v'};
ink = [0.20 0.20 0.19];  muted = [0.55 0.55 0.52];
psi = RR.psi_deg;
el_p = rad2deg(RR.pass.el_max);

f = figure('Name', 'F7 roll on the extended domain', 'Color', 'w', 'Position', [60 60 1500 520]);

subplot(1, 4, 1:2);  hold on;
for s = 1:ns
    plot(psi, RR.radius(s, :), 'Color', col(s, :), 'LineWidth', 2, 'LineStyle', sty{s}, ...
         'Marker', mrk{s}, 'MarkerSize', 5, 'MarkerFaceColor', col(s, :));
end
plot(psi([1 end]), [0 0], 'Color', ink, 'LineWidth', 1);
xlim(psi([1 end]));  set(gca, 'XTick', 0:45:360);
xlabel('Constant roll offset \psi (deg)');  ylabel('Ready radius (N m s)');
title('Ready radius (below 0: no ready state)');
legend(RR.labels, 'Location', 'best');  style_axes(ink, muted);

subplot(1, 4, 3);  hold on;
Tz = RR.Tzero / RR.T_orb;
top = RR.opts.T_max / RR.T_orb;
for s = 1:ns
    y = Tz(s, :);  never = ~isfinite(y);  y(never) = NaN;
    plot(psi, y, 'Color', col(s, :), 'LineWidth', 2, 'LineStyle', sty{s}, ...
         'Marker', mrk{s}, 'MarkerSize', 4, 'MarkerFaceColor', col(s, :));
    plot(psi(never), top * ones(1, nnz(never)), mrk{s}, 'Color', col(s, :), 'MarkerSize', 6);
end
plot(psi([1 end]), [top top], ':', 'Color', ink);
text(psi(1), top, ' not reached', 'Color', ink, 'FontSize', 8, 'VerticalAlignment', 'bottom');
xlim(psi([1 end]));  ylim([0, top * 1.08]);  set(gca, 'XTick', 0:90:360);
xlabel('\psi (deg)');  ylabel('Orbits of magnetorquer work');
title('Recovery time from zero momentum');  style_axes(ink, muted);

subplot(2, 4, 4);
plot(psi, RR.angle_deg, 'Color', ink, 'LineWidth', 2);
xlim(psi([1 end]));  set(gca, 'XTick', 0:90:360);
ylabel('deg');  title('Hold-to-tracking rotation');  style_axes(ink, muted);
subplot(2, 4, 8);
plot(psi, RR.slew_peak, 'Color', ink, 'LineWidth', 2);
xlim(psi([1 end]));  set(gca, 'XTick', 0:90:360);
xlabel('\psi (deg)');  ylabel('N m s');  title('Slew peak |I\omega|');  style_axes(ink, muted);

annotation(f, 'textbox', [0.01 0.955 0.98 0.045], 'String', sprintf(['F7  Constant roll about the normal, ' ...
    '%.1f deg pass, LVLH hold, %.0f min acquisition slew (roll shapes the slew target and the pass)'], ...
    el_p, RR.T_s / 60), 'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
if ~isempty(out_dir)
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    print(f, fullfile(out_dir, 'F7_roll_extended.png'), '-dpng', '-r150');
end
end

function style_axes(ink, muted)
set(gca, 'Color', 'w', 'XColor', muted, 'YColor', muted, 'Box', 'off', 'FontSize', 9, 'LineWidth', 0.75);
grid on;  set(gca, 'GridColor', muted, 'GridAlpha', 0.15);
t = get(gca, 'Title');  set(t, 'Color', ink, 'FontWeight', 'normal');
end

function c = hex2rgb(hex)
c = zeros(numel(hex), 3);
for i = 1:numel(hex)
    h = hex{i}(2:end);
    c(i, :) = [hex2dec(h(1:2)), hex2dec(h(3:4)), hex2dec(h(5:6))] / 255;
end
end