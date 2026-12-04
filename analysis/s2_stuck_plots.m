function s2_stuck_plots(ST, out_dir)
%S2_STUCK_PLOTS F9: a failed wheel that keeps spinning (step 1).
%   Figure F9  (summary across passes):
%     (a) ready radius vs stuck momentum: median across passes per failed wheel,
%         with the worst pass dotted; healthy median for reference
%     (b) pre-bias needed: distance of D's centre from zero momentum (median)
%     (c) recovery time from zero momentum: worst pass per failed wheel
%   Figure F9b (per pass): ready radius vs stuck momentum, one panel per pass.
if nargin < 2, out_dir = ''; end
N   = ST.N;  hv = ST.h_vals;  np = numel(ST.el);
col = hex2rgb({'#eb6834', '#1baf7a', '#eda100', '#e87ba4'});   % wheels 1-4 (same colours as before)
sty = {'--', ':', '-.', '-'};
mrk = {'s', 'd', '^', 'v'};
ink = [0.20 0.20 0.19];  muted = [0.55 0.55 0.52];  blue = hex2rgb({'#2a78d6'});
labs = arrayfun(@(i) sprintf('Wheel %d lost', i), 1:N, 'UniformOutput', false);

f = figure('Name', 'F9 stuck wheel momentum', 'Color', 'w', 'Position', [60 60 1500 480]);
subplot(1, 3, 1);  hold on;
hl = [];
for i = 1:N
    r = squeeze(ST.radius(i, :, :));               % nh x np
    hl(end+1) = plot(hv, median(r, 2), 'Color', col(i, :), 'LineWidth', 2, 'LineStyle', sty{i}, ...
                     'Marker', mrk{i}, 'MarkerFaceColor', col(i, :), 'MarkerSize', 5); %#ok<AGROW>
    plot(hv, min(r, [], 2), ':', 'Color', col(i, :), 'LineWidth', 1);
end
hl(end+1) = plot(hv([1 end]), median(ST.healthy.radius) * [1 1], '-', 'Color', blue, 'LineWidth', 1.5);
plot(hv([1 end]), [0 0], 'Color', ink);
xlabel('Stuck wheel momentum h_{f0} (N m s)');  ylabel('Ready radius (N m s)');
title('(a) Ready margin (median; dotted = worst pass)');
legend(hl, [labs, {'All healthy (median)'}], 'Location', 'best');  style_axes(ink, muted);

subplot(1, 3, 2);  hold on;
for i = 1:N
    plot(hv, median(squeeze(ST.cdist(i, :, :)), 2), 'Color', col(i, :), 'LineWidth', 2, 'LineStyle', sty{i}, ...
         'Marker', mrk{i}, 'MarkerFaceColor', col(i, :), 'MarkerSize', 5);
end
xlabel('Stuck wheel momentum h_{f0} (N m s)');  ylabel('|centre of D| (N m s)');
title('(b) Pre-bias needed: distance of D''s centre from zero');  style_axes(ink, muted);

subplot(1, 3, 3);  hold on;
top = ST.opts.T_max / ST.T_orb;
for i = 1:N
    T = squeeze(ST.Tzero(i, :, :)) / ST.T_orb;      % nh x np
    T(isnan(T)) = Inf;
    w = max(T, [], 2);  never = ~isfinite(w);  w(never) = NaN;
    plot(hv, w, 'Color', col(i, :), 'LineWidth', 2, 'LineStyle', sty{i}, ...
         'Marker', mrk{i}, 'MarkerFaceColor', col(i, :), 'MarkerSize', 5);
    plot(hv(never), top * ones(1, nnz(never)), mrk{i}, 'Color', col(i, :), 'MarkerSize', 7);
end
plot(hv([1 end]), [top top], ':', 'Color', ink);
text(hv(1), top, ' not reached', 'Color', ink, 'FontSize', 8, 'VerticalAlignment', 'bottom');
ylim([0, top * 1.1]);
xlabel('Stuck wheel momentum h_{f0} (N m s)');  ylabel('Orbits of magnetorquer work');
title('(c) Recovery time from zero momentum (worst pass)');  style_axes(ink, muted);
annotation(f, 'textbox', [0.01 0.95 0.98 0.05], 'String', sprintf(['F9  A failed wheel that keeps ' ...
    'spinning: %d passes (max elevation %s deg), no-spin convention, roll and slew direction chosen per case'], ...
    np, sprintf('%.0f ', rad2deg(ST.el))), 'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
save_fig(f, out_dir, 'F9_stuck_wheel');

f = figure('Name', 'F9b stuck wheel momentum per pass', 'Color', 'w', 'Position', [80 80 1500 650]);
nc = min(np, 3);  nr = ceil(np / nc);
for j = 1:np
    subplot(nr, nc, j);  hold on;
    for i = 1:N
        plot(hv, ST.radius(i, :, j), 'Color', col(i, :), 'LineWidth', 2, 'LineStyle', sty{i}, ...
             'Marker', mrk{i}, 'MarkerFaceColor', col(i, :), 'MarkerSize', 4);
    end
    plot(hv([1 end]), ST.healthy.radius(j) * [1 1], '-', 'Color', blue, 'LineWidth', 1.5);
    plot(hv([1 end]), [0 0], 'Color', ink);
    title(sprintf('Max elevation %.0f deg', rad2deg(ST.el(j))));
    xlabel('h_{f0} (N m s)');  ylabel('Ready radius (N m s)');  style_axes(ink, muted);
    if j == 1, legend([labs, {'All healthy'}], 'Location', 'best'); end
end
save_fig(f, out_dir, 'F9b_stuck_wheel_per_pass');
end

function style_axes(ink, muted)
set(gca, 'Color', 'w', 'XColor', muted, 'YColor', muted, 'Box', 'off', 'FontSize', 9, 'LineWidth', 0.75);
grid on;  set(gca, 'GridColor', muted, 'GridAlpha', 0.15);
t = get(gca, 'Title');  set(t, 'Color', ink, 'FontWeight', 'normal');
end

function save_fig(f, out_dir, name)
if ~isempty(out_dir)
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    print(f, fullfile(out_dir, [name '.png']), '-dpng', '-r150');
end
end

function c = hex2rgb(hex)
c = zeros(numel(hex), 3);
for i = 1:numel(hex)
    h = hex{i}(2:end);
    c(i, :) = [hex2dec(h(1:2)), hex2dec(h(3:4)), hex2dec(h(5:6))] / 255;
end
end