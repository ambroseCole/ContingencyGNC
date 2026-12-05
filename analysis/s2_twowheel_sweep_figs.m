function s2_twowheel_sweep_figs(SW, out_dir)
%S2_TWOWHEEL_SWEEP_FIGS Step 4b figures, write-up style (WU_STYLE), one message each.
%   sw_1_peak     best peak wheel load vs pass elevation, opposite and adjacent
%                 pair; the elevation where each crosses 1 is marked
%   sw_2_served   share of each pass that can be served (whole pass if ready,
%                 else the longest window) vs elevation
%   sw_3_windows  the opposite pair's served window inside each pass, passes
%                 stacked by elevation (time from pass start)
%   Also prints the tested windows' monotonicity check per cell.
if nargin < 2, out_dir = ''; end
st = wu_style();
[npr, np] = size(SW.cell);
el = rad2deg(SW.el);
lab = arrayfun(@(k) sprintf('%s (%d-%d)', SW.class{k}, SW.pairs(k, 1), SW.pairs(k, 2)), 1:npr, ...
               'UniformOutput', false);
col = @(k) ifelse(strcmp(SW.class{k}, 'opposite'), st.ink, st.blue);
val = @(f) cellfun(@(E) getf(E, f), SW.cell);

% --- 1: peak vs elevation
pk = val('peak');
f = new_fig(st);  hold on;
plot([min(el) - 2, max(el) + 2], [1 1], '-', 'Color', st.muted, 'LineWidth', st.lw_ref);
yend = zeros(1, npr);
for k = 1:npr
    plot(el, pk(k, :), '-o', 'Color', col(k), 'LineWidth', st.lw, 'MarkerFaceColor', col(k), 'MarkerSize', st.ms);
    eb = crossing(el, pk(k, :) - 1);
    if ~isnan(eb)
        plot(eb, 1, 'o', 'Color', col(k), 'MarkerFaceColor', 'w', 'LineWidth', 2, 'MarkerSize', st.ms + 3);
        text(eb, 1, sprintf('%.0f\\circ  ', eb), 'Color', col(k), 'FontSize', st.fs_lab, ...
             'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    end
    yend(k) = pk(k, end);
end
end_labels(el(end), yend, lab, arrayfun(col, 1:npr, 'UniformOutput', false), st);
finish(st, 'Pass maximum elevation (deg)', 'Peak wheel load / h_{max}');
xlim([min(el) - 2, max(el) + 0.3 * (max(el) - min(el))]);
save_fig(f, out_dir, 'sw_1_peak');

% --- 2: served share vs elevation
sf = 100 * val('served_frac');
f = new_fig(st);  hold on;
for k = 1:npr
    plot(el, sf(k, :), '-o', 'Color', col(k), 'LineWidth', st.lw, 'MarkerFaceColor', col(k), 'MarkerSize', st.ms);
    yend(k) = sf(k, end);
end
end_labels(el(end), yend, lab, arrayfun(col, 1:npr, 'UniformOutput', false), st);
ylim([0 105]);
finish(st, 'Pass maximum elevation (deg)', 'Share of pass served (%)');
xlim([min(el) - 2, max(el) + 0.3 * (max(el) - min(el))]);
save_fig(f, out_dir, 'sw_2_served');

% --- 3: opposite pair's windows, passes stacked by elevation
ko = find(strcmp(SW.class, 'opposite'), 1);
if ~isempty(ko)
    f = new_fig(st);  hold on;
    for j = 1:np
        E = SW.cell{ko, j};
        plot([0, E.pass_len], [el(j) el(j)], '-', 'Color', st.light, 'LineWidth', st.lw + 3);
        if E.ready
            plot([0, E.pass_len], [el(j) el(j)], '-', 'Color', st.ink, 'LineWidth', st.lw + 3);
        elseif ~isempty(E.window) && E.window.len > 0
            plot([E.window.t_a, E.window.t_b], [el(j) el(j)], '-', 'Color', st.ink, 'LineWidth', st.lw + 3);
        end
    end
    finish(st, 'Time from pass start (s)', 'Pass maximum elevation (deg)');
    text(0.98, 0.04, 'grey: pass   black: served', 'Units', 'normalized', 'Color', st.muted, ...
         'FontSize', st.fs_lab - 2, 'HorizontalAlignment', 'right');
    save_fig(f, out_dir, 'sw_3_windows');
end

% --- diagnostics
fprintf('\n%-6s %-18s %6s %-6s %7s %9s %6s %s\n', 'el', 'pair', 'peak', 'ready', 'pass_s', 'window_s', 'solves', 'flags');
for j = 1:np
    for k = 1:npr
        E = SW.cell{k, j};  w = '-';  ns = 0;  fl = '';
        if ~isempty(E.window)
            w = sprintf('%.0f-%.0f', E.window.t_a, E.window.t_b);  ns = E.window.n_solve;
            if ~isempty(E.window.violations), fl = sprintf('monotonicity x%d', size(E.window.violations, 1)); end
        end
        fprintf('%-6.1f %-18s %6.3f %-6s %7.0f %9s %6d %s\n', el(j), lab{k}, E.peak, ...
                ifelse(E.ready, 'yes', 'no'), E.pass_len, w, ns, fl);
    end
end
end

%% ---- helpers
function v = getf(E, f)
if isempty(E) || ~isfield(E, f) || isempty(E.(f)), v = NaN; else, v = E.(f); end
end

function xb = crossing(x, y)
%CROSSING First x where y changes sign (linear interpolation); NaN if none.
xb = NaN;
for i = 1:numel(y) - 1
    if isfinite(y(i)) && isfinite(y(i + 1)) && sign(y(i)) ~= sign(y(i + 1))
        xb = x(i) + (x(i + 1) - x(i)) * y(i) / (y(i) - y(i + 1));  return
    end
end
end

function end_labels(x, y, names, cols, st)
yl = ylim;  gap = 0.06 * diff(yl);
[ys, o] = sort(y(:));
for i = 2:numel(ys), ys(i) = max(ys(i), ys(i - 1) + gap); end
for i = 1:numel(o)
    text(x, ys(i), ['  ' names{o(i)}], 'Color', cols{o(i)}, 'FontSize', st.fs_lab, 'VerticalAlignment', 'middle');
end
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end

function f = new_fig(st)
f = figure('Color', 'w', 'Position', st.size);
try, theme(f, 'light'); catch, end %#ok<CTCH>
end

function finish(st, xl, yl)
ax = gca;
set(ax, 'Color', 'w', 'Box', 'off', 'FontSize', st.fs, 'LineWidth', 1, 'TickDir', 'out', ...
        'XColor', st.muted, 'YColor', st.muted, 'XGrid', 'off', 'YGrid', 'off');
xlabel(xl, 'Color', st.ink);  ylabel(yl, 'Color', st.ink);
end

function save_fig(f, out_dir, name)
if isempty(out_dir), return; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
if exist('exportgraphics', 'file')
    exportgraphics(f, fullfile(out_dir, [name '.png']), 'Resolution', 300);
    exportgraphics(f, fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
else
    print(f, fullfile(out_dir, [name '.png']), '-dpng', '-r200');
end
end