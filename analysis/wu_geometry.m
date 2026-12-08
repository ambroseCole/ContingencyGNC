function wu_geometry(cfg, out_dir)
%WU_GEOMETRY Reference-spacecraft figure: body axes, rotation names, and the
%   four-wheel pyramid. Geometry from cfg (mirror_rw250); one figure, two views:
%     left   the reflector to scale (membrane, booms on the body x and y axes,
%            bus), with the body axes and the rotation about each
%     right  the bus enlarged, with the four wheel spin axes: the columns of
%            cfg.W, normalized, i.e. the directions the model actually uses
%   Spin axes are exact; where the wheels sit in the bus is illustrative (the
%   model uses only their directions).
%
%   Drawn in 2-D from an explicit projection, so MATLAB and Octave give the
%   same picture (no 3-D renderer involved).
%
%   Rotation names: the boresight convention (CONVENTIONS.md): roll about z
%   (the normal), pitch about x, yaw about y.
%   wu_geometry(mirror_rw250(), 'figs_wu')            % writes geo_1_spacecraft
if nargin < 2, out_dir = ''; end
st = wu_style();
rot = {'pitch', 'yaw', 'roll \psi'};                  % about x, y, z
lw_ax = 3;  lw_rot = 3;                                % drawn widths
if exist('OCTAVE_VERSION', 'builtin'), lw_ax = 2.5 * lw_ax;  lw_rot = 2.5 * lw_rot; end
E = eye(3);

f = figure('Color', 'w', 'Position', [100 100 1200 560]);
try, theme(f, 'light'); catch, end %#ok<CTCH>

%% left: the reflector, to scale (m); viewed from a raised corner
V = view_basis(-35, 24);
ax1 = axes('Position', [0.01 0.03 0.56 0.94]);  hold(ax1, 'on');
g = cfg.geom;  lb = g.L / sqrt(2);                     % booms on +-x and +-y, centre to corner
C = [lb 0 0; 0 lb 0; -lb 0 0; 0 -lb 0];
c2 = pr(C, V);
patch(ax1, c2(:, 1), c2(:, 2), st.light, 'FaceAlpha', 0.6, 'EdgeColor', st.muted, 'LineWidth', st.lw_ref);
for k = 1:4
    line2(ax1, pr([0 0 0; C(k, :)], V), st.muted, st.lw_ref);
end
box2(ax1, [0 0 -g.bus_d], g.bus_dim, V, st.ink, 1);
Lk = [16 16 10];  tip = {'x', 'y', 'z (normal)'};  rr = 2.4;
for k = 1:3
    arrow2(ax1, pr([0 0 0; Lk(k) * E(k, :)], V), st.ink, lw_ax, 0.9);
    p = pr((Lk(k) + 1.5) * E(k, :), V);
    text(ax1, p(1), p(2), tip{k}, 'Color', st.ink, 'FontSize', st.fs_lab, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    c = 0.72 * Lk(k) * E(k, :);
    arc2(ax1, c, E(k, :), rr, V, st.blue, lw_rot, 0.9);
    if k == 2      % left of the y arc, right of the others
        p = pr(c, V) - [rr + 0.9, 0];  ha = 'right';
    else
        p = pr(c, V) + [rr + 0.9, 0];  ha = 'left';
    end
    va = 'middle';
    text(ax1, p(1), p(2), rot{k}, 'Color', st.blue, 'FontSize', st.fs_lab, ...
         'HorizontalAlignment', ha, 'VerticalAlignment', va);
end
axis(ax1, 'equal');  axis(ax1, 'off');
xlim(ax1, xlim(ax1) + [-5 1]);
p = pr([0 -lb 0], V);
text(ax1, 0, p(2) - 2.2, sprintf('%g m reflector, to scale', g.L), 'Color', st.muted, ...
     'FontSize', st.fs_lab - 2, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

%% right: the bus seen from the reflector side (+z, looking down -z), enlarged;
%  arrows are the in-plane parts of the spin axes, which all tilt toward +z
V = view_basis(0, 90);
ax2 = axes('Position', [0.62 0.10 0.36 0.80]);  hold(ax2, 'on');
a = g.bus_dim;
box2(ax2, [0 0 0], a, V, st.muted, 1);
W = bsxfun(@rdivide, cfg.W, sqrt(sum(cfg.W .^ 2, 1)));   % spin directions as modelled
rw = 0.05;  Lw = 0.26;
for i = 1:4
    w = W(:, i)';  dxy = w(1:2) / norm(w(1:2));
    p = [0.12 * dxy, a(3) / 2];
    disc2(ax2, p, w, rw, V, st.ink);
    arrow2(ax2, pr([p; p + Lw * w], V), st.ink, lw_ax, 0.035);
    q = pr(p + (Lw + 0.045) * w, V);
    text(ax2, q(1), q(2), sprintf('%d', i), 'Color', st.ink, 'FontSize', st.fs_lab + 1, ...
         'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
o = [-0.40 -0.33];  Lt = 0.10;                          % triad: x right, y up, z out of the page
arrow2(ax2, [o; o + [Lt 0]], st.muted, lw_ax * 0.6, 0.025);
arrow2(ax2, [o; o + [0 Lt]], st.muted, lw_ax * 0.6, 0.025);
text(ax2, o(1) + Lt + 0.03, o(2), 'x', 'Color', st.muted, 'FontSize', st.fs_lab - 2, 'VerticalAlignment', 'middle');
text(ax2, o(1), o(2) + Lt + 0.03, 'y', 'Color', st.muted, 'FontSize', st.fs_lab - 2, 'HorizontalAlignment', 'center');
t = linspace(0, 2 * pi, 40);
plot(ax2, o(1) + 0.018 * cos(t), o(2) + 0.018 * sin(t), '-', 'Color', st.muted, 'LineWidth', 1.5);
plot(ax2, o(1), o(2), '.', 'Color', st.muted, 'MarkerSize', 10);
text(ax2, o(1) - 0.035, o(2) - 0.035, 'z', 'Color', st.muted, 'FontSize', st.fs_lab - 2, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
axis(ax2, 'equal');  axis(ax2, 'off');
text(ax2, 0, -a(2) / 2 - 0.10, 'bus from the reflector side, enlarged', 'Color', st.muted, ...
     'FontSize', st.fs_lab - 2, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
text(ax2, 0, -a(2) / 2 - 0.16, [sprintf('spin axes tilt %.0f', asind(W(3, 1))), '^{\circ} toward +z'], ...
     'Color', st.muted, 'FontSize', st.fs_lab - 2, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

if ~isempty(out_dir)
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end
    fn = fullfile(out_dir, 'geo_1_spacecraft');
    if exist('exportgraphics', 'file')
        exportgraphics(f, [fn '.png'], 'Resolution', 300);
        exportgraphics(f, [fn '.pdf'], 'ContentType', 'vector');
    else
        print(f, [fn '.png'], '-dpng', '-r200');
    end
end
end

%% --- projection and 2-D drawing helpers ---
function V = view_basis(az, el)
%VIEW_BASIS Rows: screen right, screen up, toward the viewer (MATLAB view(az, el)).
V = [ cosd(az),             sind(az),             0;
     -sind(el) * sind(az),  sind(el) * cosd(az),  cosd(el);
      cosd(el) * sind(az), -cosd(el) * cosd(az),  sind(el)];
end

function q = pr(P, V)
q = P * V(1:2, :)';
end

function line2(ax, q, col, lw)
plot(ax, q(:, 1), q(:, 2), '-', 'Color', col, 'LineWidth', lw);
end

function arrow2(ax, q, col, lw, hl)
%ARROW2 Screen-space arrow from q(1,:) to q(2,:); head length hl (data units).
d = q(2, :) - q(1, :);  L = norm(d);  u = d / L;  nrm = [-u(2), u(1)];
hl = min(hl, 0.45 * L);  base = q(2, :) - hl * u;  hw = 0.45 * hl;
line2(ax, [q(1, :); base], col, lw);
patch(ax, [q(2, 1), base(1) + hw * nrm(1), base(1) - hw * nrm(1)], ...
          [q(2, 2), base(2) + hw * nrm(2), base(2) - hw * nrm(2)], col, 'EdgeColor', 'none');
end

function arc2(ax, c, e, r, V, col, lw, hl)
%ARC2 Three-quarter circle about axis e (right-hand sense), projected, with a head.
[u, v] = perp2(e);
t = linspace(0, 1.45 * pi, 90)';
q = pr(bsxfun(@plus, c, r * (cos(t) * u + sin(t) * v)), V);
d = q(end, :) - q(end - 3, :);  d = d / norm(d);
line2(ax, q(1:end - 2, :), col, lw);
arrow2(ax, [q(end - 2, :) - 0.2 * hl * d; q(end, :) + 0.6 * hl * d], col, lw, hl);
end

function [u, v] = perp2(e)
e = e / norm(e);
if abs(e(3)) < 0.9, u = cross(e, [0 0 1]); else, u = cross(e, [1 0 0]); end
u = u / norm(u);  v = cross(e, u);
end

function box2(ax, c, a, V, col, lw)
%BOX2 Wire box of size a centred at c, white-filled faces, then edges.
s = bsxfun(@plus, bsxfun(@times, [-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; ...
                                  -1 -1 1; 1 -1 1; 1 1 1; -1 1 1], a(:)' / 2), c(:)');
q = pr(s, V);
F = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
for k = 1:6, patch(ax, q(F(k, :), 1), q(F(k, :), 2), [1 1 1], 'EdgeColor', 'none'); end
ed = [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5; 1 5; 2 6; 3 7; 4 8];
for k = 1:size(ed, 1), line2(ax, q(ed(k, :), :), col, lw); end
end

function disc2(ax, p, w, r, V, col)
%DISC2 Wheel: a disc in the plane normal to its spin axis, projected.
[u, v] = perp2(w);  t = linspace(0, 2 * pi, 60)';
q = pr(bsxfun(@plus, p, r * (cos(t) * u + sin(t) * v)), V);
patch(ax, q(:, 1), q(:, 2), [0.80 0.80 0.78], 'EdgeColor', col, 'LineWidth', 1.5);
end
