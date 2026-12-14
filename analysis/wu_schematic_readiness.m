function wu_schematic_readiness(out_dir)
%WU_SCHEMATIC_READINESS Concept figure for "readiness" (write-up section 2).
%   A schematic, not data: a two-dimensional cut through the space of starting
%   momenta. Built the way the real ready set is: each set is an intersection
%   of half-planes (one per wheel limit), and the centre and radius come from
%   the Chebyshev LP. The lost-wheel set is the healthy limits plus tighter
%   ones, so it sits inside the healthy set and here misses rest.
%     grey region     ready set, all wheels healthy (contains rest)
%     blue region     ready set, one wheel lost
%     blue dot        its centre: the pre-bias to aim for
%     dashed circle   the ready radius: how far the set-up may miss
%     arrow           pre-bias, from rest to the centre
%   wu_schematic_readiness('figs_wu')        % writes rd_0_schematic (.png, .pdf)
if nargin < 1, out_dir = ''; end
st = wu_style();
lw_set = 1.4;  lw_ref = 1.0;  fs = st.fs_lab - 2;
if exist('OCTAVE_VERSION', 'builtin'), lw_set = 2.5 * lw_set;  lw_ref = 2.5 * lw_ref; end
fill_h = [0.95 0.95 0.94];  fill_l = [0.86 0.91 0.98];

% half-planes a_i' x <= b_i (angles of the outward normals, offsets), arbitrary units
ang = [0 38 77 118 160 200 242 282 322];
[Ah, bh] = halfplanes(ang, [3.2 3.0 2.7 2.9 3.1 2.8 2.9 2.6 3.0]);
[An, bn] = halfplanes([195 140 225 95 270], [-0.6 0.55 0.35 2.1 2.2]);    % tighter limits, wheel lost
% (no two binding edges parallel, so the Chebyshev centre is unique and every LP solver returns the same one)
Al = [Ah; An];  bl = [bh; bn];
Vh = vertices(Ah, bh);  Vl = vertices(Al, bl);
[cl, rl] = cheb(Al, bl);
assert(any(Al * [0; 0] > bl), 'schematic: rest should lie outside the lost-wheel set');

f = figure('Color', 'w', 'Position', [100 100 760 560]);
try, theme(f, 'light'); catch, end %#ok<CTCH>
hold on;
patch(Vh(:, 1), Vh(:, 2), fill_h, 'EdgeColor', st.ink, 'LineWidth', lw_set);
patch(Vl(:, 1), Vl(:, 2), fill_l, 'EdgeColor', st.blue, 'LineWidth', lw_set);
a = linspace(0, 2 * pi, 240);
plot(cl(1) + rl * cos(a), cl(2) + rl * sin(a), '--', 'Color', st.blue, 'LineWidth', lw_ref);
e = cl + rl * [cos(-0.6); sin(-0.6)];
plot([cl(1) e(1)], [cl(2) e(2)], '-', 'Color', st.blue, 'LineWidth', lw_ref);
arrow2([0; 0], cl, st.ink, lw_ref * 1.4, 0.26);
plot(0, 0, 'o', 'MarkerSize', 7, 'MarkerFaceColor', st.ink, 'MarkerEdgeColor', st.ink);
plot(cl(1), cl(2), 'o', 'MarkerSize', 7, 'MarkerFaceColor', st.blue, 'MarkerEdgeColor', st.blue);

txt = @(x, y, s, c, ha, va) text(x, y, s, 'Color', c, 'FontSize', fs, 'HorizontalAlignment', ha, ...
                                 'VerticalAlignment', va);
txt(-0.2, 0, 'rest', st.ink, 'right', 'middle');
txt(0.55, -0.12, 'pre-bias', st.ink, 'right', 'top');
txt(e(1) + 0.4, e(2) - 0.05, 'ready radius', st.blue, 'left', 'middle');
txt(-2.3, 1.12, 'ready set,', st.ink, 'left', 'middle');
txt(-2.3, 0.70, 'healthy', st.ink, 'left', 'middle');
txt(2.95, -1.55, 'ready set,', st.blue, 'left', 'middle');
txt(2.95, -1.97, 'one wheel lost', st.blue, 'left', 'middle');
axis equal;  axis off;
xlim([-3.9 5.6]);  ylim([-3.3 3.3]);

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

function [A, b] = halfplanes(ang_deg, off)
A = [cosd(ang_deg(:)), sind(ang_deg(:))];  b = off(:);
end

function V = vertices(A, b)
%VERTICES Corners of {x : A x <= b}: pairwise line intersections that satisfy all limits.
V = zeros(0, 2);  n = numel(b);
for i = 1:n - 1
    for j = i + 1:n
        M = A([i j], :);
        if abs(det(M)) < 1e-9, continue; end
        x = M \ b([i j]);
        if all(A * x <= b + 1e-9), V(end + 1, :) = x'; end %#ok<AGROW>
    end
end
c = mean(V, 1);
[~, o] = sort(atan2(V(:, 2) - c(2), V(:, 1) - c(1)));  V = V(o, :);
end

function [c, r] = cheb(A, b)
%CHEB Chebyshev centre and radius: max r s.t. a_i' c + r |a_i| <= b_i (an LP).
f = [0; 0; -1];  Aub = [A, sqrt(sum(A .^ 2, 2))];
if exist('linprog', 'file')
    x = linprog(f, Aub, b, [], [], [-Inf; -Inf; 0], [], optimoptions('linprog', 'Display', 'none'));
else                                                   % Octave: glpk
    x = glpk(f, Aub, b, [-Inf; -Inf; 0], [], repmat('U', numel(b), 1), 'CCC', 1);
end
c = x(1:2);  r = x(3);
end

function arrow2(p, q, col, lw, hl)
%ARROW2 Arrow from p to q, stopping short of both markers.
d = q - p;  L = norm(d);  u = d / L;  nrm = [-u(2); u(1)];
p = p + 0.16 * u;  tip = q - 0.17 * u;  base = tip - hl * u;  hw = 0.42 * hl;
plot([p(1) base(1)], [p(2) base(2)], '-', 'Color', col, 'LineWidth', lw);
patch([tip(1), base(1) + hw * nrm(1), base(1) - hw * nrm(1)], ...
      [tip(2), base(2) + hw * nrm(2), base(2) - hw * nrm(2)], col, 'EdgeColor', 'none');
end
