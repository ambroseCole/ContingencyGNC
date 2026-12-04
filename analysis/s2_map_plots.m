function s2_map_plots(MP, out_dir)
%S2_MAP_PLOTS F10: readiness ground map around the dusk and dawn arcs (step 2).
%   Rows: dusk arc, dawn arc. Columns:
%     (1) healthy ready radius
%     (2) worst single-failure ready radius (minimum over the four wheels)
%     (3) worst single-failure recovery time from zero momentum, orbits
%   Horizontal axis: cross-track distance (positive = toward the night side);
%   vertical: along-track distance from the closest approach to the baseline target.
%   Grey: no service (out of reach or not dark enough). The black line marks
%   30 deg maximum elevation: outside it, service is reduced (20-30 deg).
if nargin < 2, out_dir = ''; end
ink = [0.20 0.20 0.19];  muted = [0.55 0.55 0.52];  grey = [0.84 0.84 0.82];
seq = ramp({'#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b'}, 64);
x = MP.cross_km;  y = MP.along_km;
f = figure('Name', 'F10 readiness ground map', 'Color', 'w', 'Position', [40 40 1500 800]);
titles = {'Healthy ready radius (N m s)', 'Worst single failure: ready radius (N m s)', ...
          'Worst single failure: recovery from zero (orbits)'};
for a = 1:numel(MP.arc)
    A = MP.arc(a);
    fields = {squeeze(A.radius(1, :, :)), squeeze(min(A.radius(2:end, :, :), [], 1)), ...
              squeeze(max(A.Tzero(2:end, :, :), [], 1)) / MP.T_orb};
    fields{3}(isnan(fields{3}) & A.served) = Inf;
    v1 = fields{1}(A.served);  v2 = fields{2}(A.served);
    lims = {[min(v1), max(v1) + eps], [min(0, min(v2)), max(v2) + eps], ...
            [0, max([fields{3}(isfinite(fields{3})); 1])]};
    for c = 1:3
        subplot(2, 3, (a - 1) * 3 + c);  hold on;
        V = fields{c};  V(~A.served) = NaN;
        rgb = colour_field(V, lims{c}, seq, grey, c == 3);
        image(x, y, rgb);  set(gca, 'YDir', 'normal');
        if any(A.el_max(:) >= deg2rad(30)) && any(A.el_max(:) < deg2rad(30))
            contour(x, y, rad2deg(A.el_max), [30 30], 'LineColor', ink, 'LineWidth', 1.5);
        end
        axis tight;  style_axes(ink, muted);
        xlabel('Cross-track (km, + = night side)');  ylabel('Along-track (km)');
        title(sprintf('%s arc: %s', MP.arc_names{a}, titles{c}));
        colormap(gca, seq);  caxis(lims{c});  cb = colorbar;  set(cb, 'Color', muted);
    end
end
annotation(f, 'textbox', [0.01 0.955 0.98 0.045], 'String', ['F10  Readiness ground map: no-spin convention, ' ...
    'roll and slew direction chosen per target and state. Grey = no service; black line = 30 deg maximum ' ...
    'elevation (outside: reduced service, 20-30 deg). Magenta cells (right column) = not reached in T_max.'], ...
    'EdgeColor', 'none', 'Color', ink, 'FontSize', 10);
if ~isempty(out_dir)
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    print(f, fullfile(out_dir, 'F10_ground_map.png'), '-dpng', '-r150');
end
end

function rgb = colour_field(V, lim, seq, grey, mark_inf)
%COLOUR_FIELD Map values to the sequential ramp; NaN -> grey; Inf -> magenta (never).
n = size(seq, 1);
u = (V - lim(1)) / max(lim(2) - lim(1), eps);
k = min(n, max(1, round(u * (n - 1)) + 1));
rgb = zeros([size(V), 3]);
for ch = 1:3
    m = seq(:, ch);  layer = nan(size(V));
    ok = isfinite(V);  layer(ok) = m(k(ok));
    layer(isnan(V)) = grey(ch);
    if mark_inf, layer(isinf(V)) = [0.91 0.48 0.64] * [ch == 1; ch == 2; ch == 3]; end
    rgb(:, :, ch) = layer;
end
end

function style_axes(ink, muted)
set(gca, 'Color', 'w', 'XColor', muted, 'YColor', muted, 'Box', 'off', 'FontSize', 9, 'LineWidth', 0.75);
t = get(gca, 'Title');  set(t, 'Color', ink, 'FontWeight', 'normal');
end

function m = ramp(hex, n)
c = zeros(numel(hex), 3);
for i = 1:numel(hex), h = hex{i}(2:end);  c(i, :) = [hex2dec(h(1:2)), hex2dec(h(3:4)), hex2dec(h(5:6))] / 255; end
m = interp1(linspace(0, 1, size(c, 1)), c, linspace(0, 1, n));
end