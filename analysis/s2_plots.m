function s2_plots(R, out_dir)
%S2_PLOTS Figures F1-F5 from s2_results. Optional out_dir: also save PNGs.
%   Colour encodes health state everywhere except F1, where it encodes the
%   wheel (each F1 panel is one health state). Line style and marker repeat
%   the health-state identity so nothing relies on colour alone.
if nargin < 2, out_dir = ''; end
ns  = numel(R.states);
N   = numel(R.states{1});
col = hex2rgb({'#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4'});   % categorical, fixed order
sty = {'-', '--', ':', '-.', '-'};
mrk = {'o', 's', 'd', '^', 'v'};
ink = [0.20 0.20 0.19];  muted = [0.55 0.55 0.52];  outside = [0.92 0.92 0.90];
seq = seq_ramp({'#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b'}, 10);
hmax = R.hmax;
el_p = rad2deg(R.P(R.ip).el_max);

%% F1 - pass anatomy
f = figure('Name', 'F1 pass anatomy', 'Color', 'w', 'Position', [50 50 1100 900]);
subplot(ns + 2, 1, 1);
plot(R.f1.t, rad2deg(R.f1.el), 'Color', ink, 'LineWidth', 2);
ylabel('Elevation (deg)');  style_axes(ink, muted);
title(sprintf('F1  Pass anatomy (max elevation %.1f deg), starting with empty wheels', el_p));
subplot(ns + 2, 1, 2);  hold on;
for a = 1:3
    plot(R.f1.t, R.f1.Iw(a, :), 'Color', col(a, :), 'LineWidth', 2, 'LineStyle', sty{a});
end
plot(R.f1.t, sqrt(sum(R.f1.Iw.^2, 1)), 'Color', ink, 'LineWidth', 2);
ylabel({'I\omega_{ref}', '(N m s)'});  style_axes(ink, muted);
legend({'body x', 'body y', 'body z (normal)', '|I\omega_{ref}|'}, 'Location', 'eastoutside');
for s = 1:ns
    subplot(ns + 2, 1, s + 2);  hold on;
    h = R.f1.h{s};
    for i = 1:N
        if R.states{s}(i)
            plot(R.f1.t, h(i, :), 'Color', col(i, :), 'LineWidth', 2, 'LineStyle', sty{i});
        else
            plot(R.f1.t, h(i, :), 'Color', muted, 'LineWidth', 1, 'LineStyle', '--');
        end
    end
    plot(R.f1.t([1 end]), [hmax hmax], 'Color', ink, 'LineWidth', 1);
    plot(R.f1.t([1 end]), -[hmax hmax], 'Color', ink, 'LineWidth', 1);
    ylim(1.3 * hmax * [-1 1]);
    ylabel({R.labels{s}, 'h_i (N m s)'});  style_axes(ink, muted);
    if s == 1
        legend([arrayfun(@(i) sprintf('wheel %d', i), 1:N, 'UniformOutput', false), {'\pm h_{max}'}], ...
               'Location', 'eastoutside');
    end
end
xlabel('Time into pass (s)');
save_fig(f, out_dir, 'F1_pass_anatomy');

%% F2 - domain slices
f = figure('Name', 'F2 domain slices', 'Color', 'w', 'Position', [80 80 1300 800]);
nc = 3;  nr = ceil((ns + 1) / nc);
for s = 1:ns
    subplot(nr, nc, s);
    slice_panel(R.f2, R.f2.F{s}, s, R, seq, ink, outside);
    title(sprintf('%s  (radius %.2f N m s)', R.labels{s}, R.M_mn{s}.radius));
end
subplot(nr, nc, ns + 1);  hold on;                        % overlay of all boundaries
hl = [];  ll = {};
for s = 1:ns
    if ~any(R.f2.F{s}(:) <= 1), continue; end            % D misses this slice
    [~, hc] = contour(R.f2.u, R.f2.v, R.f2.F{s}, [1 1]);
    set(hc, 'LineColor', col(s, :), 'LineWidth', 2, 'LineStyle', sty{s});
    hl(end+1) = hc;  ll{numel(hl)} = R.labels{s};
end
[~, hc] = contour(R.f2.u, R.f2.v, R.f2.Fns, [1 1]);
set(hc, 'LineColor', ink, 'LineWidth', 1, 'LineStyle', ':');
hl(end+1) = hc;  ll{numel(hl)} = 'All healthy, null-space';
plot_points(R.f2, ink);
axis equal tight;  style_axes(ink, muted);
xlabel('H_0 \cdot e_1 (N m s)');  ylabel('H_0 \cdot e_2 (N m s)');
title('D boundaries (fill = 1), all states');
legend(hl, ll, 'Location', 'eastoutside');
annotation(f, 'textbox', [0.01 0.95 0.98 0.05], 'String', ...
    ['F2  Slice of D through zero (circle), empty-wheel start (square) and the healthy centre. ' ...
     'Shading = peak wheel fill (min-norm); grey = outside D. Diamonds = each state''s centre, projected.'], ...
    'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
save_fig(f, out_dir, 'F2_domain_slices');

%% F3 - health-state summary
f = figure('Name', 'F3 health-state summary', 'Color', 'w', 'Position', [110 110 1200 420]);
labs = [R.labels, {'All healthy, null-space'}];
Ms   = [R.M_mn, {R.M_ns}];
vals = {cellfun(@(M) M.radius, Ms), cellfun(@(M) M.pt.empty.depth, Ms), cellfun(@(M) M.pt.zero.depth, Ms)};
ttl  = {'Chebyshev radius', 'Depth of empty-wheel start', 'Depth of zero momentum'};
cols = [col; ink];
for c = 1:3
    subplot(1, 3, c);  hold on;
    for s = 1:numel(Ms)
        barh(s, vals{c}(s), 0.6, 'FaceColor', cols(s, :), 'EdgeColor', 'none');
    end
    yl = [0.4 numel(Ms) + 0.6];
    plot([0 0], yl, 'Color', ink, 'LineWidth', 1);
    set(gca, 'YTick', 1:numel(Ms), 'YTickLabel', labs, 'YDir', 'reverse');
    if c > 1, set(gca, 'YTickLabel', {}); end
    ylim(yl);  xlabel('N m s');  title(ttl{c});  style_axes(ink, muted);
end
annotation(f, 'textbox', [0.01 0.92 0.98 0.08], 'String', ...
    sprintf('F3  Margins on the %.1f deg pass. Negative depth = outside D (lower bound on the distance to D).', el_p), ...
    'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
save_fig(f, out_dir, 'F3_health_summary');

%% F4 - across passes
f = figure('Name', 'F4 across passes', 'Color', 'w', 'Position', [140 140 1200 450]);
el = rad2deg(R.f4.el);
subplot(1, 2, 1);  hold on;
for s = 1:ns
    plot(el, R.f4.radius(s, :), mrk{s}, 'Color', col(s, :), 'MarkerFaceColor', col(s, :), 'MarkerSize', 8);
end
plot(el, R.f4.radius_ns, 'x', 'Color', ink, 'MarkerSize', 9, 'LineWidth', 1.5);
plot([min(el) max(el)], [0 0], 'Color', ink);
xlabel('Pass max elevation (deg)');  ylabel('Chebyshev radius (N m s)');
title('Margin of the best pre-bias');  style_axes(ink, muted);
legend([R.labels, {'All healthy, null-space'}], 'Location', 'eastoutside');
subplot(1, 2, 2);  hold on;
for s = 1:ns
    plot(el, 100 * R.f4.fill_empty(s, :), mrk{s}, 'Color', col(s, :), 'MarkerFaceColor', col(s, :), 'MarkerSize', 8);
end
plot([min(el) max(el)], [100 100], 'Color', ink);
xlabel('Pass max elevation (deg)');  ylabel('Peak wheel fill (%)');
title('Starting with empty wheels (feasible below 100%)');  style_axes(ink, muted);
annotation(f, 'textbox', [0.01 0.92 0.98 0.08], 'String', ...
    sprintf('F4  Every pass in the window (%d passes)', numel(el)), ...
    'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
save_fig(f, out_dir, 'F4_across_passes');

%% F5 - constant roll offset
f = figure('Name', 'F5 roll preview', 'Color', 'w', 'Position', [170 170 1200 450]);
psi = R.f5.psi_deg;
subplot(1, 2, 1);  hold on;
for s = 1:ns
    plot(psi, R.f5.radius(s, :), 'Color', col(s, :), 'LineWidth', 2, 'LineStyle', sty{s}, ...
         'Marker', mrk{s}, 'MarkerSize', 4, 'MarkerFaceColor', col(s, :));
end
plot(psi, R.f5.radius_ns, 'Color', ink, 'LineWidth', 1, 'LineStyle', ':');
plot(psi([1 end]), [0 0], 'Color', ink);
xlim(psi([1 end]));  set(gca, 'XTick', 0:45:360);
xlabel('Constant roll offset \psi (deg)');  ylabel('Chebyshev radius (N m s)');
title('Margin of the best pre-bias');  style_axes(ink, muted);
legend([R.labels, {'All healthy, null-space'}], 'Location', 'eastoutside');
subplot(1, 2, 2);  hold on;
for s = 1:ns
    plot(psi, 100 * R.f5.fill_empty(s, :), 'Color', col(s, :), 'LineWidth', 2, 'LineStyle', sty{s}, ...
         'Marker', mrk{s}, 'MarkerSize', 4, 'MarkerFaceColor', col(s, :));
end
plot(psi([1 end]), [100 100], 'Color', ink);
xlim(psi([1 end]));  set(gca, 'XTick', 0:45:360);
xlabel('Constant roll offset \psi (deg)');  ylabel('Peak wheel fill (%)');
title('Starting with empty wheels');  style_axes(ink, muted);
annotation(f, 'textbox', [0.01 0.92 0.98 0.08], 'String', ...
    sprintf('F5  Constant roll about the normal on the %.1f deg pass', el_p), ...
    'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
save_fig(f, out_dir, 'F5_roll_preview');
end

%% ---- helpers ----
function slice_panel(f2, F, s, R, seq, ink, outside)
% Banded fill: 10 sequential steps for 0-1, grey outside D (fill > 1)
idx = min(floor(F * size(seq, 1)) + 1, size(seq, 1));
idx(F > 1) = size(seq, 1) + 1;
image(f2.u, f2.v, idx, 'CDataMapping', 'direct');
set(gca, 'YDir', 'normal');  hold on;
colormap(gca, [seq; outside]);
if any(F(:) <= 1) && any(F(:) > 1)
    contour(f2.u, f2.v, F, [1 1], 'LineColor', ink, 'LineWidth', 2);
end
plot_points(f2, ink);
plot(f2.centre_uv(1, s), f2.centre_uv(2, s), 'd', 'Color', ink, 'MarkerFaceColor', 'w', 'MarkerSize', 9);
axis equal tight;
xlabel('H_0 \cdot e_1 (N m s)');  ylabel('H_0 \cdot e_2 (N m s)');
style_axes(ink, [0.55 0.55 0.52]);
cb = colorbar;  ylabel(cb, 'Peak wheel fill (grey: outside D)');
ns = size(seq, 1);
tk = (0:2:ns) + 1;  tl = arrayfun(@(x) sprintf('%.1f', x), (0:2:ns) / ns, 'UniformOutput', false);
try
    set(cb, 'Ticks', tk, 'TickLabels', tl);          % MATLAB R2016b+
catch
    set(cb, 'YTick', tk, 'YTickLabel', tl);          % older MATLAB / Octave
end
end

function plot_points(f2, ink)
plot(f2.zero_uv(1), f2.zero_uv(2), 'o', 'Color', ink, 'MarkerFaceColor', 'w', 'MarkerSize', 9, 'LineWidth', 1.5);
plot(f2.empty_uv(1), f2.empty_uv(2), 's', 'Color', ink, 'MarkerFaceColor', 'w', 'MarkerSize', 9, 'LineWidth', 1.5);
end

function style_axes(ink, muted)
set(gca, 'XColor', muted, 'YColor', muted, 'Box', 'off', 'FontSize', 9, 'LineWidth', 0.75);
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

function m = seq_ramp(hex, n)
c = hex2rgb(hex);
x = linspace(0, 1, size(c, 1));
m = interp1(x, c, linspace(0, 1, n));
end