function s2_year_plots(Y, out_dir)
%S2_YEAR_PLOTS F8: readiness over a year (step 4), roll and slew direction chosen.
%   (a) best ready radius vs pass max elevation, per health state
%   (b) the same vs day of year (season)
%   (c) recovery time from zero momentum at the best choice, vs elevation
%   (d) fraction of passes: ready at all, ready within one orbit of recovery,
%       and (failure states) ready under the single failure-robust roll
if nargin < 2, out_dir = ''; end
ns  = numel(Y.states);
col = hex2rgb({'#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4'});
mrk = {'o', 's', 'd', '^', 'v'};
ink = [0.20 0.20 0.19];  muted = [0.55 0.55 0.52];
el  = rad2deg(Y.el);  day = Y.day;
f = figure('Name', 'F8 readiness over a year', 'Color', 'w', 'Position', [50 50 1450 820]);

subplot(2, 2, 1);  hold on;
for s = 1:ns
    plot(el, Y.best.radius(s, :), mrk{s}, 'Color', col(s, :), 'MarkerFaceColor', col(s, :), 'MarkerSize', 6);
end
plot([min(el) max(el)], [0 0], 'Color', ink);
xlabel('Pass max elevation (deg)');  ylabel('Ready radius at best roll (N m s)');
title('(a) Readiness margin vs pass geometry (below 0: no ready state)');
legend(Y.labels, 'Location', 'best');  style_axes(ink, muted);

subplot(2, 2, 2);  hold on;
for s = 1:ns
    plot(day, Y.best.radius(s, :), mrk{s}, 'Color', col(s, :), 'MarkerFaceColor', col(s, :), 'MarkerSize', 6);
end
plot([min(day) max(day)], [0 0], 'Color', ink);
xlabel('Day after epoch');  ylabel('Ready radius at best roll (N m s)');
title('(b) Readiness margin over the year');  style_axes(ink, muted);

subplot(2, 2, 3);  hold on;
top = Y.opts.T_max / Y.T_orb;
for s = 1:ns
    T = Y.best.Tzero(s, :) / Y.T_orb;  never = ~isfinite(T);
    plot(el(~never), T(~never), mrk{s}, 'Color', col(s, :), 'MarkerFaceColor', col(s, :), 'MarkerSize', 6);
    plot(el(never), top * ones(1, nnz(never)), mrk{s}, 'Color', col(s, :), 'MarkerSize', 7);
end
plot([min(el) max(el)], [top top], ':', 'Color', ink);
text(min(el), top, ' not reached', 'Color', ink, 'FontSize', 8, 'VerticalAlignment', 'bottom');
ylim([0, top * 1.1]);
xlabel('Pass max elevation (deg)');  ylabel('Orbits of magnetorquer work');
title('(c) Recovery time from zero momentum, at the best roll');  style_axes(ink, muted);

subplot(2, 2, 4);  hold on;
ready    = mean(Y.best.radius >= 0, 2);
ready1   = mean(Y.best.Tzero <= Y.T_orb, 2);
robust_r = mean(Y.robust.radius >= 0, 2);
B = 100 * [ready, ready1, robust_r];
x = 1:ns;  w = 0.26;
shade = {[0.16 0.42 0.84], [0.43 0.65 0.93], [0.62 0.62 0.60]};
for c = 1:3
    bar(x + (c - 2) * w, B(:, c), w, 'FaceColor', shade{c}, 'EdgeColor', 'none');
end
set(gca, 'XTick', x, 'XTickLabel', Y.labels);
ylim([0 105]);  ylabel('% of passes');
title(sprintf('(d) Share of %d passes', numel(Y.el)));
legend({'ready (best roll)', 'ready within 1 orbit of recovery', 'ready at the failure-robust roll'}, ...
       'Location', 'southoutside', 'Orientation', 'horizontal');
style_axes(ink, muted);

annotation(f, 'textbox', [0.01 0.955 0.98 0.045], 'String', sprintf(['F8  Readiness over the year: ' ...
    'LVLH hold, %.0f min acquisition slew, roll and slew direction chosen per pass, magnetorquers for recovery'], ...
    Y.T_s / 60), 'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
if ~isempty(out_dir)
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    print(f, fullfile(out_dir, 'F8_readiness_year.png'), '-dpng', '-r150');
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