function s2_size_figs(SZ, out_dir, st)
%S2_SIZE_FIGS Write-up figures for step 3 (sizing), one message per figure.
%   kappa = inertia / wheel capacity, relative to the baseline mirror (kappa = 1).
%   Fig 1  readiness margin vs kappa (worst pass): healthy, a wheel that stopped,
%          a wheel stuck at full speed; boundaries marked where each crosses zero
%   Fig 2  one number is enough: margin vs kappa reached two ways (smaller wheels
%          vs larger inertia) for the stuck case; the points coincide
%   Fig 3  recovery time from rest vs kappa (worst pass), along the ratio line
%   Fig 4  recovery does not follow kappa alone: the same kappa by larger inertia
%          takes longer, because the magnetorquers do not scale
%   Fig 5  pre-bias needed vs kappa (worst pass)
%   Saved as PNG (and PDF where exportgraphics exists) if out_dir is given.
%   st: style struct (default wu_style(); wu_style_refined() for the refined look).
if nargin < 2, out_dir = ''; end
if nargin < 3 || isempty(st), st = wu_style(); end
key = isfield(st, 'legend') && st.legend;          % ordinary legends instead of in-plot names
k    = SZ.kappa;  hm = SZ.hmax0 * SZ.combos(:, 1);
L    = SZ.combos(:, 2) == 1;                           % ratio line: inertia at baseline
[kl, o] = sort(k(L));
worst_r = @(c) min(SZ.(c).radius, [], 2) ./ hm;        % worst pass, normalized
worst_T = @(c) worst_time(SZ.(c).Tzero, SZ.T_orb);
worst_c = @(c) max(SZ.(c).cdist, [], 2) ./ hm;
cases = {'healthy', 'stopped', 'stuck'};
names = {'Healthy', 'One wheel lost', 'One wheel stuck'};   % wording: write-up conventions sheet
cols  = {st.ink, st.blue, st.blue};  styl = {'-', '-', '--'};

% --- Fig 1: margin vs kappa, with boundaries
f = new_fig(st);  hold on;
yline_at(0, st);
for n = 1:3
    y = worst_r(cases{n});  yl = y(L);  yl = yl(o);
    plot(kl, yl, styl{n}, 'Color', cols{n}, 'LineWidth', st.lw);
    kb = crossing(kl, yl);
    if ~isnan(kb)
        plot(kb, 0, 'o', 'Color', cols{n}, 'MarkerFaceColor', 'w', 'LineWidth', 2, 'MarkerSize', st.ms + 2);
        text(kb, 0, sprintf('  %.1f', kb), 'Color', cols{n}, 'FontSize', st.fs_lab, ...
             'VerticalAlignment', 'bottom', 'Rotation', 0);
    end
    yend(n) = yl(end);                                                       %#ok<AGROW>
end
if key, wu_key(st, [names(:), cols(:), styl(:), repmat({'none', 'none'}, 3, 1)]);
else,   end_labels(kl(end), yend, names, cols, st); end
finish(f, st, '\kappa', 'Ready radius / h_{max}', ...
       'Readiness margin shrinks with \kappa; a wheel stuck at speed fails first', [kl(1), kl(end) + ifelse(key, 0, 0.25) * (kl(end) - kl(1))]);
save_fig(f, out_dir, 'size_1_margin');

% --- Fig 2: collapse
f = new_fig(st);  hold on;
y = worst_r('stuck');
yl = y(L);  plot(kl, yl(o), '-', 'Color', st.blue, 'LineWidth', st.lw);
plot(k(L), y(L), 'o', 'Color', st.blue, 'MarkerFaceColor', st.blue, 'MarkerSize', st.ms);
plot(k(~L), y(~L), 'o', 'Color', st.ink, 'MarkerFaceColor', 'w', 'LineWidth', 2, 'MarkerSize', st.ms + 4);
if key
    wu_key(st, {'Smaller wheels', st.blue, '-', 'o', st.blue; 'Larger inertia', st.ink, 'none', 'o', 'w'});
else
    text(kl(1), yl(o(1)), '  Smaller wheels', 'Color', st.blue, 'FontSize', st.fs_lab, ...
         'VerticalAlignment', 'bottom');
    [~, i2] = max(k(~L));  kk = k(~L);  yy = y(~L);
    text(kk(i2), yy(i2), 'Larger inertia  ', 'Color', st.ink, 'FontSize', st.fs_lab, ...
         'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
end
set(gca, 'XScale', 'log');
finish(f, st, '\kappa', 'Ready radius / h_{max}', ...
       'One number is enough: the same \kappa gives the same margin either way', [min(k) / 1.3, max(k) * 1.3]);
plot(xlim, [0 0], '-', 'Color', st.light, 'LineWidth', st.lw_ref);
save_fig(f, out_dir, 'size_2_collapse');

% --- Fig 3: recovery time along the ratio line
f = new_fig(st);  hold on;
top = SZ.opts.T_max / SZ.T_orb;
for n = 1:3
    T = worst_T(cases{n});  Tl = T(L);  Tl = Tl(o);
    ok = isfinite(Tl);
    mk = 'o';  mf = cols{n};  if n == 3, mf = 'w'; end
    plot(kl(ok), Tl(ok), [styl{n} mk], 'Color', cols{n}, 'LineWidth', st.lw, ...
         'MarkerFaceColor', mf, 'MarkerSize', st.ms);
    Tmax3(n) = max([Tl(ok); 0]);                                              %#ok<AGROW>
    if any(ok), j = find(ok, 1, 'last');  yend3(n) = Tl(j);  xend3(n) = kl(j);
    else,       yend3(n) = NaN;  xend3(n) = NaN; end                         %#ok<AGROW>
end
if key
    wu_key(st, [names(:), cols(:), styl(:), {'o'; 'o'; 'o'}, {st.ink; st.blue; 'w'}]);
else
    for n = 1:3
        if ~isnan(yend3(n))
            text(xend3(n), yend3(n), ['   ' names{n}], 'Color', cols{n}, 'FontSize', st.fs_lab, ...
                 'VerticalAlignment', ifelse(n == 1, 'top', 'bottom'));
        end
    end
end
finish(f, st, '\kappa', 'Recovery (orbits)', ...
       sprintf('Recovery from rest stays under %.1f orbits while a ready state exists', ceil(10 * max(Tmax3)) / 10), ...
       [kl(1), kl(end)]);
ylim([0, max(1.6, min(top, 1.15 * max(Tmax3)))]);
save_fig(f, out_dir, 'size_3_recovery');

% --- Fig 4: recovery is not a function of kappa alone (worst stopped case)
T = worst_T('stopped');
pairs = [];
for b = find(~L)'
    a = find(L & abs(k - k(b)) < 1e-9, 1);
    if ~isempty(a) && isfinite(T(a)) && isfinite(T(b)), pairs(end+1, :) = [k(b), T(a), T(b)]; end %#ok<AGROW>
end
if ~isempty(pairs)
    f = new_fig(st);  hold on;
    w = 0.35;  x = 1:size(pairs, 1);
    bar(x - w/2, pairs(:, 2), w, 'FaceColor', st.blue, 'EdgeColor', 'none');
    bar(x + w/2, pairs(:, 3), w, 'FaceColor', st.ink, 'EdgeColor', 'none');
    set(gca, 'XTick', x, 'XTickLabel', arrayfun(@(v) sprintf('\\kappa = %g', v), pairs(:, 1), 'UniformOutput', false));
    if key
        wu_key(st, {'Smaller wheels', st.blue, 'none', 's', st.blue; 'Larger inertia', st.ink, 'none', 's', st.ink}, 'northwest');
    else
        text(x(1) - w/2, pairs(1, 2), 'Smaller wheels', 'Color', st.blue, 'FontSize', st.fs_lab, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        text(x(1) + w/2, pairs(1, 3), 'Larger inertia', 'Color', st.ink, 'FontSize', st.fs_lab, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
    finish(f, st, '', 'Recovery (orbits)', ...
           'Same \kappa, longer recovery for a larger reflector: magnetorquers do not scale', []);
    save_fig(f, out_dir, 'size_4_recovery_not_kappa');
end

% --- Fig 5: pre-bias needed
f = new_fig(st);  hold on;
for n = 1:3
    y = worst_c(cases{n});  yl = y(L);  yl = yl(o);
    plot(kl, yl, styl{n}, 'Color', cols{n}, 'LineWidth', st.lw);
    yend5(n) = yl(end);                                                       %#ok<AGROW>
end
if key, wu_key(st, [names(:), cols(:), styl(:), repmat({'none', 'none'}, 3, 1)], 'northwest');
else,   end_labels(kl(end), yend5, names, cols, st); end
finish(f, st, '\kappa', 'Pre-bias / h_{max}', ...
       'The momentum to set up before a pass grows with \kappa', [kl(1), kl(end) + ifelse(key, 0, 0.25) * (kl(end) - kl(1))]);
save_fig(f, out_dir, 'size_5_prebias');
end

%% ---- helpers ----
function T = worst_time(Tz, T_orb)
T = Tz / T_orb;  T(isnan(T)) = Inf;  T = max(T, [], 2);
end

function end_labels(x, y, names, cols, st)
%END_LABELS Direct labels at the right end of each line, nudged apart so they never overlap.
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

function kb = crossing(x, y)
%CROSSING First kappa where y goes from >= 0 to < 0 (linear interpolation).
kb = NaN;
for i = 1:numel(y) - 1
    if y(i) >= 0 && y(i + 1) < 0
        kb = x(i) + (x(i + 1) - x(i)) * y(i) / (y(i) - y(i + 1));  return
    end
end
end

function f = new_fig(st)
f = figure('Color', 'w', 'Position', st.size);
try, theme(f, 'light'); catch, end                     %#ok<CTCH> % MATLAB R2025a+ dark theme off
setappdata(f, 'wu_style', st);                         % read back by save_fig
end

function yline_at(v, st)
plot([1e-3 1e3], [v v], '-', 'Color', st.light, 'LineWidth', st.lw_ref, 'HandleVisibility', 'off');
end

function finish(f, st, xl, yl, ttl, xlims) %#ok<INUSL>
ax = gca;
set(ax, 'Color', 'w', 'Box', 'off', 'FontSize', st.fs, 'LineWidth', 1, 'TickDir', 'out', ...
        'XColor', st.muted, 'YColor', st.muted, 'XGrid', 'off', 'YGrid', 'off');
if ~isempty(xl), xlabel(xl, 'Color', st.ink); end
ylabel(yl, 'Color', st.ink);
% no title: the message goes in the caption
if ~isempty(xlims), xlim(xlims); end
end

function save_fig(f, out_dir, name)
st = getappdata(f, 'wu_style');
if isfield(st, 'refined') && st.refined, wu_refine(f, st); end
if isempty(out_dir), return; end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
if exist('exportgraphics', 'file')
    exportgraphics(f, fullfile(out_dir, [name '.png']), 'Resolution', 300);
    exportgraphics(f, fullfile(out_dir, [name '.pdf']), 'ContentType', 'vector');
else
    print(f, fullfile(out_dir, [name '.png']), '-dpng', '-r200');
end
end