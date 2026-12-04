function s2_recovery_plots(R, R6, out_dir)
%S2_RECOVERY_PLOTS F6: recovery time T* over F2's slice, per health state,
%   plus a summary of T* from zero momentum and the parking check.
%   Shading = T* in orbits (light = quick, dark = slow); white = already in D;
%   light grey = not reachable within T_max; dark grey = start cannot be held.
if nargin < 3, out_dir = ''; end
ns    = numel(R.states);
ink   = [0.20 0.20 0.19];  muted = [0.55 0.55 0.52];
never = [0.84 0.84 0.82];  nohold = [0.62 0.62 0.60];
Tm    = R6.opts.T_max / R6.T_orb;                     % longest horizon, orbits
edges = [0.25 0.5 1 1.5 2 3];
edges = [edges(edges < Tm - 1e-9), Tm];              % time bins end at T_max (longer = never)
seq   = seq_ramp({'#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b'}, numel(edges));
cmap  = [1 1 1; seq; never; nohold];                  % 1 inside D, 2..8 time bins, 9 never, 10 not holdable
nb    = size(seq, 1);
labs  = [{'in D'}, arrayfun(@(i) bin_label(edges, i), 1:nb, 'UniformOutput', false), ...
         {sprintf('not reached in %.1f orb', Tm)}, {'not holdable'}];
el_p  = rad2deg(R.P(R.ip).el_max);

f = figure('Name', 'F6 recovery time', 'Color', 'w', 'Position', [60 60 1600 860]);
nc = 3;  nr = ceil((ns + 1) / nc);
for s = 1:ns
    subplot(nr, nc, s);
    T  = R6.Tgrid{s} / R6.T_orb;                      % orbits
    ix = zeros(size(T));
    ix(T == 0) = 1;
    for i = 1:nb
        lo = [0, edges(1:end-1)];  hi = edges;
        ix(T > lo(i) & T <= hi(i) & isfinite(T)) = 1 + i;
    end
    ix(isinf(T)) = nb + 2;
    ix(isnan(T)) = nb + 3;
    image(R6.u, R6.v, ix, 'CDataMapping', 'direct');
    set(gca, 'YDir', 'normal');  hold on;
    colormap(gca, cmap);
    F = R.f2.F{s};
    if any(F(:) <= 1) && any(F(:) > 1)
        contour(R.f2.u, R.f2.v, F, [1 1], 'LineColor', ink, 'LineWidth', 1.5);
    end
    plot(R.f2.zero_uv(1), R.f2.zero_uv(2), 'o', 'Color', ink, 'MarkerFaceColor', 'w', 'MarkerSize', 9, 'LineWidth', 1.5);
    if ~isfield(R, 'show_empty') || R.show_empty
        plot(R.f2.empty_uv(1), R.f2.empty_uv(2), 's', 'Color', ink, 'MarkerFaceColor', 'w', 'MarkerSize', 9, 'LineWidth', 1.5);
    end
    plot(R.f2.centre_uv(1, s), R.f2.centre_uv(2, s), 'd', 'Color', ink, 'MarkerFaceColor', 'w', 'MarkerSize', 9);
    axis equal tight;  style_axes(ink, muted);
    xlabel('H_0 \cdot e_1 (N m s)');  ylabel('H_0 \cdot e_2 (N m s)');
    title(sprintf('%s  (from zero: %s)', R.labels{s}, t_label(R6.ref.zero(s), R6.T_orb)));
    cb = colorbar;
    tk = (1:size(cmap, 1)) + 0.5;
    try
        set(cb, 'Ticks', tk, 'TickLabels', labs);
    catch
        set(cb, 'YTick', tk, 'YTickLabel', labs);
    end
end

% Summary: T* from zero momentum, and the parking check
subplot(nr, nc, ns + 1);  hold on;
col = hex2rgb({'#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4'});
Tz  = R6.ref.zero / R6.T_orb;
xm  = max([Tz(isfinite(Tz)), 1]) * 1.3;
for s = 1:ns
    if isfinite(Tz(s))
        barh(s, Tz(s), 0.6, 'FaceColor', col(s, :), 'EdgeColor', 'none');
        text(Tz(s), s, sprintf('  %.2f', Tz(s)), 'Color', ink, 'FontSize', 9);
    else
        text(0, s, sprintf('  never (ready radius %.2f N m s)', R6.park_depth(s)), 'Color', ink, 'FontSize', 9);
    end
end
set(gca, 'YTick', 1:ns, 'YTickLabel', R.labels, 'YDir', 'reverse');
xlim([0 xm]);  ylim([0.4 ns + 0.6]);
xlabel('Orbits of magnetorquer work');  title('Recovery time from zero momentum');
style_axes(ink, muted);

if isfield(R, 'T_s')
    hold_txt = sprintf('LVLH hold (normal toward Earth''s centre), %.0f min acquisition slew', R.T_s / 60);
else
    hold_txt = 'edge-on hold';
end
annotation(f, 'textbox', [0.01 0.95 0.98 0.05], 'String', sprintf(['F6  Recovery time before the %.1f deg pass, ' ...
    '%s, magnetorquers only. Circle = zero, diamond = centre; black line = D''s boundary.'], el_p, hold_txt), ...
    'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
if ~isempty(out_dir)
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    print(f, fullfile(out_dir, 'F6_recovery_time.png'), '-dpng', '-r150');
end
end


%% ---- helpers ----
function s = bin_label(edges, i)
lo = [0, edges(1:end-1)];  hi = edges;
s = sprintf('%.2g-%.2g orb', lo(i), hi(i));
end

function s = t_label(T, T_orb)
if isnan(T), s = 'not holdable';
elseif isinf(T), s = 'never';
else, s = sprintf('%.2f orbits', T / T_orb);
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

function m = seq_ramp(hex, n)
c = hex2rgb(hex);
x = linspace(0, 1, size(c, 1));
m = interp1(x, c, linspace(0, 1, n));
end