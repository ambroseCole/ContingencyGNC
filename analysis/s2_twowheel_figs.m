function s2_twowheel_figs(TW, out_dir)
%S2_TWOWHEEL_FIGS Step 4 figures, write-up style (WU_STYLE), one message each.
%   tw_1_peak     best peak wheel load per pair, both passes; ready below 1
%   tw_2_minima   every distinct local minimum per pair (how many ways to be ready)
%   tw_3_roll     roll over slew + pass at the best minimum, one adjacent and one
%                 opposite pair (the lowest-peak pair of each class, first pass)
%   tw_4_wheels   the two surviving wheels' momenta for the same adjacent case
%   tw_5_radius   radius around the best minimum per pair, both passes
%   tw_6_opp_wheels_<el>  the two surviving wheels for the best opposite pair on
%                 each pass, with every instant within 1% of the peak marked:
%                 one marker = one binding moment; several = the optimum is
%                 pinned at several times (changing one alone will not help)
%   Also prints a diagnostics table (solver vs re-verified peak, seeds per minimum,
%   binding wheel and time, flags). Saved as PNG and PDF if out_dir is given.
if nargin < 2, out_dir = ''; end
st = wu_style();
[npr, np] = size(TW.cell);
lab = arrayfun(@(k) sprintf('%d-%d', TW.pairs(k, 1), TW.pairs(k, 2)), 1:npr, 'UniformOutput', false);
pcol = {st.ink, st.blue};                           % pass 1, pass 2
plab = arrayfun(@(j) sprintf('%.0f\\circ', rad2deg(TW.el(j))), 1:np, 'UniformOutput', false);
get = @(f) cellfun(@(E) E.(f), TW.cell);

% --- 1: best peak per pair
pk = get('peak');
f = new_fig(st);  hold on;
w = 0.36;  x = 1:npr;
for j = 1:np
    bar(x + (j - 1.5) * w, pk(:, j), w, 'FaceColor', pcol{j}, 'EdgeColor', 'none');
end
plot([0.4, npr + 0.6], [1 1], '-', 'Color', st.muted, 'LineWidth', st.lw_ref);
text(npr + 0.6, 1, ' ready below', 'Color', st.muted, 'FontSize', st.fs_lab, 'VerticalAlignment', 'bottom', ...
     'HorizontalAlignment', 'right');
pass_labels(st, x, pk, w, np, pcol, plab);
finish(st, lab, 'Surviving pair', 'Peak wheel load / h_{max}');
save_fig(f, out_dir, 'tw_1_peak');

% --- 2: all distinct minima per pair (first pass)
f = new_fig(st);  hold on;
for j = 1:np
    for k = 1:npr
        E = TW.cell{k, j};  v = [E.minima.peak];
        xx = k + (j - 1.5) * w + 0.06 * ((1:numel(v)) - (numel(v) + 1) / 2) / max(1, numel(v)) * 4;
        plot(xx, v, 'o', 'Color', pcol{j}, 'MarkerSize', st.ms, 'LineWidth', 2);
        plot(xx(1), v(1), 'o', 'Color', pcol{j}, 'MarkerFaceColor', pcol{j}, 'MarkerSize', st.ms);
    end
end
plot([0.4, npr + 0.6], [1 1], '-', 'Color', st.muted, 'LineWidth', st.lw_ref);
pass_labels(st, x, pk, w, np, pcol, plab);
finish(st, lab, 'Surviving pair', 'Peak load at each local minimum');
save_fig(f, out_dir, 'tw_2_minima');

% --- 3 and 4: trajectories at the best minimum
cls = TW.class;
ka = pick(find(strcmp(cls, 'adjacent')), pk(:, 1));
ko = pick(find(strcmp(cls, 'opposite')), pk(:, 1));
f = new_fig(st);  hold on;
Ea = TW.cell{ka, 1};  Eo = TW.cell{ko, 1};
ta = Ea.traj.t / 60;  to = Eo.traj.t / 60;
pa = rad2deg(unwrap(Ea.traj.psi));  po = rad2deg(unwrap(Eo.traj.psi));
pa = pa - pa(1);  po = po - po(1);
plot(ta, pa, '-', 'Color', st.blue, 'LineWidth', st.lw);
plot(to, po, '-', 'Color', st.ink, 'LineWidth', st.lw);
xline_at(ta(Ea.traj.k_pass), st);
text(ta(end), pa(end), ['  ' lab{ka}], 'Color', st.blue, 'FontSize', st.fs_lab);
text(to(end), po(end), ['  ' lab{ko}], 'Color', st.ink, 'FontSize', st.fs_lab);
text(ta(Ea.traj.k_pass), max(ylim), ' pass start', 'Color', st.muted, 'FontSize', st.fs_lab, 'VerticalAlignment', 'top');
finish(st, [], 'Time from slew start (min)', 'Roll from start (deg)');
xlim([0, max(ta(end), to(end)) * 1.12]);
save_fig(f, out_dir, 'tw_3_roll');

f = new_fig(st);  hold on;
hh = Ea.traj.h / TW.hmax;
plot([0, ta(end) * 1.12], [1 1], '-', 'Color', st.light, 'LineWidth', st.lw_ref);
plot([0, ta(end) * 1.12], -[1 1], '-', 'Color', st.light, 'LineWidth', st.lw_ref);
plot(ta, hh(1, :), '-',  'Color', st.blue, 'LineWidth', st.lw);
plot(ta, hh(2, :), '--', 'Color', st.blue, 'LineWidth', st.lw);
ylim([-1.15 1.15]);  xline_at(ta(Ea.traj.k_pass), st);
text(ta(end), hh(1, end), sprintf('  wheel %d', TW.pairs(ka, 1)), 'Color', st.blue, 'FontSize', st.fs_lab);
text(ta(end), hh(2, end), sprintf('  wheel %d', TW.pairs(ka, 2)), 'Color', st.blue, 'FontSize', st.fs_lab);
finish(st, [], 'Time from slew start (min)', 'Wheel momentum / h_{max}');
xlim([0, ta(end) * 1.12]);  ylim([-1.15 1.15]);
save_fig(f, out_dir, 'tw_4_wheels');

% --- 5: radius per pair
rd = get('radius') / TW.hmax;
if any(isfinite(rd(:)))
    f = new_fig(st);  hold on;
    for j = 1:np
        v = rd(:, j);  v(~isfinite(v)) = 0;
        bar(x + (j - 1.5) * w, v, w, 'FaceColor', pcol{j}, 'EdgeColor', 'none');
    end
    nr = find(~isfinite(rd));
    for i = nr'
        [k, j] = ind2sub(size(rd), i);
        text(k + (j - 1.5) * w, 0, 'x', 'Color', pcol{j}, 'FontSize', st.fs_lab, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
    pass_labels(st, x, rd, w, np, pcol, plab);
    finish(st, lab, 'Surviving pair  (x: not ready)', 'Ready radius / h_{max}');
    save_fig(f, out_dir, 'tw_5_radius');
end

% --- 6: opposite pair wheels, binding instants marked, one figure per pass
for j = 1:np
    k6 = pick(find(strcmp(cls, 'opposite')), pk(:, j));
    E6 = TW.cell{k6, j};  t6 = E6.traj.t / 60;  h6 = E6.traj.h / TW.hmax;
    f = new_fig(st);  hold on;
    plot([0, t6(end) * 1.22], [1 1], '-', 'Color', st.light, 'LineWidth', st.lw_ref);
    plot([0, t6(end) * 1.22], -[1 1], '-', 'Color', st.light, 'LineWidth', st.lw_ref);
    plot(t6, h6(1, :), '-',  'Color', st.ink, 'LineWidth', st.lw);
    plot(t6, h6(2, :), '--', 'Color', st.ink, 'LineWidth', st.lw);
    [ka6, wa6] = active_peaks(h6);
    for i = 1:numel(ka6)
        plot(t6(ka6(i)), h6(wa6(i), ka6(i)), 'o', 'Color', st.blue, 'MarkerFaceColor', st.blue, 'MarkerSize', st.ms + 2);
    end
    yl6 = max(1.15, 1.12 * max(abs(h6(:))));  ylim([-yl6 yl6]);      % room above the peak dots
    xl6 = t6(end) * 1.22;  xlab = t6(end) + 0.05 * t6(end);           % labels clear of end dots
    ye = h6(:, end)';  if abs(ye(1) - ye(2)) < 0.12 * yl6, ye = ye + [-1 1] * 0.06 * yl6 * sign(ye(2) - ye(1) + eps); end
    text(xlab, ye(1), sprintf('wheel %d', TW.pairs(k6, 1)), 'Color', st.ink, 'FontSize', st.fs_lab);
    text(xlab, ye(2), sprintf('wheel %d', TW.pairs(k6, 2)), 'Color', st.ink, 'FontSize', st.fs_lab);
    xline_at(t6(E6.traj.k_pass), st);
    finish(st, [], 'Time from slew start (min)', 'Wheel momentum / h_{max}');
    xlim([0, xl6]);
    save_fig(f, out_dir, sprintf('tw_6_opp_wheels_%.0f', rad2deg(TW.el(j))));
end

% --- diagnostics table
fprintf('\n%-6s %-5s %-8s %6s %6s %8s %5s %4s %7s %6s %6s %7s %5s %s\n', 'pass', 'pair', 'class', 'peak', 'solver', ...
        'cviol', 'nmin', 'seed', 'bind', 't_bind', 'roll', 'radius', 'dir', 'flags');
for j = 1:np
    for k = 1:npr
        E = TW.cell{k, j};  b = E.best;  fl = '';
        if b.exitflag <= 0, fl = [fl 'exitflag ']; end %#ok<AGROW>
        cv = NaN;  if isfield(b, 'constrviolation'), cv = b.constrviolation; end
        if cv > 1e-6, fl = [fl 'cviol ']; end %#ok<AGROW>
        if isfield(b, 'n_restart') && b.n_restart > 0, fl = [fl 'restarted ']; end %#ok<AGROW>
        ka = active_peaks(E.traj.h / TW.hmax);  fl = [fl sprintf('nact=%d ', numel(ka))]; %#ok<AGROW>
        if abs(b.peak - b.peak_solver) > 1e-3, fl = [fl 'verify-mismatch ']; end %#ok<AGROW>
        if b.n_gap > 0, fl = [fl 'gap ']; end %#ok<AGROW>
        if ~isempty(E.Q) && any(E.Q.non_star), fl = [fl 'non-star ']; end %#ok<AGROW>
        if ~isempty(E.Q) && any(E.Q.capped), fl = [fl 'capped ']; end %#ok<AGROW>
        fprintf('%-6.0f %-5s %-8s %6.3f %6.3f %8.1e %5d %4d %4s w%d %6.0fs %5.0fd %7.2f %5d %s\n', rad2deg(TW.el(j)), ...
            lab{k}, E.class, b.peak, b.peak_solver, cv, numel(E.minima), b.count, ifelse(b.in_pass, 'pass', 'slew'), ...
            TW.pairs(k, b.bind_wheel), b.bind_t, b.psi_range, E.radius, E.dir, fl);
    end
end
end

%% ---- helpers
function [ks, ws] = active_peaks(h)
%ACTIVE_PEAKS Separate instants where |h| is within 1% of its peak (local maxima
%   of |h| per wheel, at least 60 samples apart), i.e. the binding moments.
a = abs(h);  pk = max(a(:));  ks = [];  ws = [];
for w = 1:size(a, 1)
    v = a(w, :);
    for k = 1:numel(v)
        lo = max(1, k - 1);  hi = min(numel(v), k + 1);
        if v(k) >= 0.99 * pk && v(k) >= max(v(lo:hi))
            if isempty(ks) || all(abs(ks(ws == w) - k) > 60), ks(end+1) = k;  ws(end+1) = w; end %#ok<AGROW>
        end
    end
end
end

function k = pick(ks, v)
[~, i] = min(v(ks));  k = ks(i);
end

function pass_labels(st, x, v, w, np, pcol, plab) %#ok<INUSL>
%PASS_LABELS Pass names stacked in the top-left corner, in their colours.
for j = 1:np
    text(0.02, 1 - 0.07 * (j - 1), [plab{j} ' pass'], 'Units', 'normalized', 'Color', pcol{j}, ...
         'FontSize', st.fs_lab, 'VerticalAlignment', 'top');
end
end

function xline_at(x, st)
%XLINE_AT Vertical reference line spanning the current y-limits (call after the data).
yl = ylim;  h = plot([x x], yl, '-', 'Color', st.light, 'LineWidth', st.lw_ref);  ylim(yl);
try, uistack(h, 'bottom'); catch, end %#ok<CTCH>
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end

function f = new_fig(st)
f = figure('Color', 'w', 'Position', st.size);
try, theme(f, 'light'); catch, end %#ok<CTCH>
end

function finish(st, xt, xl, yl)
ax = gca;
set(ax, 'Color', 'w', 'Box', 'off', 'FontSize', st.fs, 'LineWidth', 1, 'TickDir', 'out', ...
        'XColor', st.muted, 'YColor', st.muted, 'XGrid', 'off', 'YGrid', 'off');
if ~isempty(xt), set(ax, 'XTick', 1:numel(xt), 'XTickLabel', xt);  xlim([0.4, numel(xt) + 0.6]); end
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