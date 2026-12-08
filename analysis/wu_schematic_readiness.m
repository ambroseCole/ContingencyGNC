function wu_schematic_readiness(out_dir)
%WU_SCHEMATIC_READINESS Concept figure for "readiness" (write-up section 2).
%   A schematic, not data: a two-dimensional cut through the space of starting
%   momenta. The ready set is a polygon (the real one is a polyhedron: every
%   wheel limit at every instant of the pass is one straight edge).
%     black outline   ready set, all wheels healthy (contains rest)
%     blue region     ready set, one wheel lost (smaller; here it misses rest)
%     blue diamond    its centre: the pre-bias to aim for
%     dashed circle   the ready radius: how far the set-up may miss and still work
%     grey arrow      pre-bias, set up by the magnetorquers before the slew
%   The centre and radius are computed for the polygon drawn (largest inscribed
%   circle), so the geometry is exact for the picture.
if nargin < 1, out_dir = ''; end
st = wu_style();

% polygons: vertices of convex sets (counter-clockwise), arbitrary units
Ph = [-2.6 -1.3; -0.9 -2.5;  2.4 -2.2;  3.9  0.1;  2.8  2.3; -0.5  2.7; -2.4  1.2];   % healthy
Pl = [ 1.15 -1.25; 2.55 -1.55; 3.35 0.05; 2.65 1.65; 1.35 1.45; 0.85 0.15];           % one wheel lost
[cl, rl] = cheb2(Pl);

f = figure('Color', 'w', 'Position', [100 100 760 560]);
try, theme(f, 'light'); catch, end %#ok<CTCH>
hold on;
patch(Pl([1:end 1], 1), Pl([1:end 1], 2), st.blue, 'FaceAlpha', 0.15, 'EdgeColor', st.blue, 'LineWidth', st.lw);
plot(Ph([1:end 1], 1), Ph([1:end 1], 2), '-', 'Color', st.ink, 'LineWidth', st.lw);
a = linspace(0, 2*pi, 200);
plot(cl(1) + rl * cos(a), cl(2) + rl * sin(a), '-', 'Color', st.blue, 'LineWidth', st.lw_ref);
ang = -0.75;  re = cl + rl * [cos(ang), sin(ang)];
plot([cl(1), re(1)], [cl(2), re(2)], '-', 'Color', st.blue, 'LineWidth', st.lw_ref);
text(cl(1) - 0.1, cl(2) - 0.4 * rl, 'ready radius', 'Color', st.blue, 'FontSize', st.fs_lab - 1, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
% pre-bias arrow: rest -> centre (shaft stops short of the centre marker)
u = cl / norm(cl);  tip = cl - 0.22 * u;  base = 0.18 * u;
plot([base(1), tip(1)], [base(2), tip(2)], '-', 'Color', st.muted, 'LineWidth', st.lw_ref * 1.6);
nrm = [-u(2), u(1)];  hl = 0.22;  hw = 0.09;
patch([tip(1), tip(1) - hl * u(1) + hw * nrm(1), tip(1) - hl * u(1) - hw * nrm(1)], ...
      [tip(2), tip(2) - hl * u(2) + hw * nrm(2), tip(2) - hl * u(2) - hw * nrm(2)], st.muted, 'EdgeColor', 'none');
mid = 0.22 * cl;
text(mid(1), mid(2) - 0.12, 'pre-bias', 'Color', st.muted, 'FontSize', st.fs_lab, ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
plot(0, 0, 'o', 'Color', st.ink, 'MarkerFaceColor', 'w', 'MarkerSize', st.ms + 4, 'LineWidth', 2.5);
text(-0.2, 0, 'rest', 'Color', st.ink, 'FontSize', st.fs_lab, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
plot(cl(1), cl(2), 'd', 'Color', st.blue, 'MarkerFaceColor', st.blue, 'MarkerSize', st.ms + 3);
text(cl(1) + 0.2, cl(2) + 0.15, 'centre', 'Color', st.blue, 'FontSize', st.fs_lab, 'VerticalAlignment', 'bottom');
% set labels outside their outlines, horizontal
lab2 = @(x, y, l1, l2, c, ha) [text(x, y, l1, 'Color', c, 'FontSize', st.fs_lab, 'HorizontalAlignment', ha), ...
                                 text(x, y - 0.32, l2, 'Color', c, 'FontSize', st.fs_lab, 'HorizontalAlignment', ha)];
lab2(-1.9, 1.3, 'Ready set,', 'all wheels healthy', st.ink, 'left');
lab2(0.95, -1.35, 'Ready set,', 'one wheel lost', st.blue, 'right');
axis equal;  axis off;
xlim([-3.0 4.2]);  ylim([-2.9 3.3]);
text(-3.0, -2.9, 'Starting momentum (a two-dimensional cut)', 'Color', st.muted, 'FontSize', st.fs_lab - 2, ...
     'VerticalAlignment', 'bottom');
if ~isempty(out_dir)
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    if exist('exportgraphics', 'file')
        exportgraphics(f, fullfile(out_dir, 'rd_0_schematic.png'), 'Resolution', 300);
        exportgraphics(f, fullfile(out_dir, 'rd_0_schematic.pdf'), 'ContentType', 'vector');
    else
        print(f, fullfile(out_dir, 'rd_0_schematic.png'), '-dpng', '-r200');
    end
end
end

function [c, r] = cheb2(P)
%CHEB2 Largest inscribed circle of a convex polygon (Chebyshev centre), by
%   maximizing the smallest distance to the edges.
n = size(P, 1);  E = zeros(n, 3);                     % edge lines: a'x <= b, |a| = 1
for i = 1:n
    p = P(i, :);  q = P(mod(i, n) + 1, :);
    a = [q(2) - p(2), -(q(1) - p(1))];  a = a / norm(a);      % outward normal (counter-clockwise)
    E(i, :) = [a, a * p'];
end
dmin = @(x) min(E(:, 3) - E(:, 1:2) * x(:));
x = fminsearch(@(x) -dmin(x), mean(P, 1)', optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxFunEvals', 1e4));
c = x(:)';  r = dmin(x);
end
