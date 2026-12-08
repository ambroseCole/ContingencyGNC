function A = wu_pass_animation(cfg, Y, j, lost, out_file, opts)
%WU_PASS_ANIMATION One pass with live wheel-momentum bars, three ways side by side:
%   1. all wheels healthy, starting from rest (H0 = 0)
%   2. one wheel lost, starting from rest
%   3. one wheel lost, starting from the ready set's centre (set up beforehand)
%   Same pass, same roll and slew direction (the year run's failure-robust choice),
%   min-norm allocation, perfect tracking. Bars show each wheel's momentum / h_max;
%   grey lines are the limits; the part of a bar beyond a limit is drawn in orange
%   (the one place the write-up uses orange: demand the wheel cannot hold).
%   A thin tick on each bar marks the largest value reached so far.
%
%   cfg   mirror_rw250 + run settings;  Y  s2_year.mat;  j  pass index in Y
%   lost  the wheel that fails (1-4)
%   out_file  base name: writes <out_file>.mp4 and <out_file>.gif (MATLAB), or,
%             with opts.frames (indices), PNG stills only (any MATLAB/Octave)
%   opts.fps (30), opts.slew_step (s of slew per frame, 10), opts.pass_step
%   (s of pass per frame, 2), opts.hold_end (s, 2), opts.size ([1280 720])
%   Returns A (the data) so the numbers can be quoted: A.peak (1x3, h_max).
if nargin < 6, opts = struct(); end
d = struct('fps', 30, 'slew_step', 10, 'pass_step', 2, 'hold_end', 2, 'size', [1280 720], 'frames', []);
fn = fieldnames(d);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = d.(fn{i}); end, end
st = wu_style();
st.lw = 3;  st.lw_ref = 1.5;                                 % video: fixed, not the Octave-scaled values

% ---------- data ----------
p = Y.P(j);  c = cfg;  ps = deg2rad(Y.robust.psi(j));
c.ref.roll_fun = @(t) ps;  c.acq.dir = Y.robust.dir(j);
S = env_momentum(acquire_samples(p, c, 2, 2), c);
hm = c.wheel_momentum_max;
cases = {true(4, 1), true(4, 1), true(4, 1)};  cases{2}(lost) = false;  cases{3}(lost) = false;
C3 = domain_constraints(S, c, cases{3}, 'minnorm');  M3 = domain_metrics(C3, S, c);
H0s = {zeros(3, 1), zeros(3, 1), M3.center};
K = numel(S.t);  H = nan(4, K, 3);
for q = 1:3
    Pq = pinv(c.W(:, cases{q}));
    for k = 1:K
        x = S.R_BI(:, :, k) * (H0s{q} + S.dH_I(:, k)) - c.I * S.w(:, k);
        H(cases{q}, k, q) = Pq * x / hm;
    end
end
A.t = (S.t - p.t_start) / 60;  A.h = H;  A.el = rad2deg(p.el_max);  A.lost = lost;
A.peak = squeeze(max(max(abs(H), [], 1), [], 2))';
A.titles = {'Healthy, from rest', sprintf('Wheel %d lost, from rest', lost), ...
            sprintf('Wheel %d lost, set up beforehand', lost)};

% ---------- frame schedule: the slew compressed, the pass at its own pace ----------
tt = S.t - p.t_start;  ks = [];
tq = tt(1);
while tq <= tt(end)
    [~, k] = min(abs(tt - tq));  ks(end + 1) = k; %#ok<AGROW>
    if tq < 0, tq = tq + opts.slew_step; else, tq = tq + opts.pass_step; end
end
ks = [ks, repmat(K, 1, round(opts.hold_end * opts.fps))];

% ---------- render ----------
f = figure('Color', 'w', 'Position', [50 50 opts.size]);
try, theme(f, 'light'); catch, end %#ok<CTCH>
cols = {st.ink, st.blue, st.blue};
yl = 1.45;
ax_t = axes('Position', [0.06 0.80 0.88 0.12]);              % timeline
ax = cell(1, 3);
for q = 1:3, ax{q} = axes('Position', [0.06 + (q - 1) * 0.31, 0.10, 0.26, 0.58]); end
if ~isempty(opts.frames), sel = opts.frames; else, sel = 1:numel(ks); end
mov = isempty(opts.frames) && exist('VideoWriter', 'class');
if mov
    vw = VideoWriter(out_file, 'MPEG-4');  vw.FrameRate = opts.fps;  vw.Quality = 95;  open(vw);
end
gif_started = false;
for n = sel
    k = ks(n);
    draw_timeline(ax_t, A.t, k, A.el, st);
    for q = 1:3
        draw_bars(ax{q}, squeeze(H(:, 1:k, q)), cases{q}, cols{q}, A.titles{q}, yl, st, q == 1);
    end
    drawnow;
    if ~isempty(opts.frames)
        print(f, sprintf('%s_frame%04d.png', out_file, n), '-dpng', '-r100');
    elseif mov
        fr = getframe(f);  writeVideo(vw, fr);
        [im, map] = rgb2ind(fr.cdata, 64, 'nodither');
        if ~gif_started
            imwrite(im, map, [out_file '.gif'], 'gif', 'LoopCount', Inf, 'DelayTime', 1 / opts.fps);
            gif_started = true;
        else
            imwrite(im, map, [out_file '.gif'], 'gif', 'WriteMode', 'append', 'DelayTime', 1 / opts.fps);
        end
    end
end
if mov, close(vw); end
fprintf('wu_pass_animation: %.0f deg pass, wheel %d lost; peak |h|/h_max: healthy from rest %.2f, lost from rest %.2f, lost set up %.2f\n', ...
    A.el, lost, A.peak);
end

function draw_timeline(ax, t, k, el, st)
%DRAW_TIMELINE Slew and pass on a warped axis (each half the width, as the
%   animation paces them), with the elapsed part dark and a clock above.
cla(ax);  hold(ax, 'on');
t0 = t(1);  t1 = t(end);
X = @(tt) (tt < 0) .* (0.5 * (tt - t0) / (0 - t0)) + (tt >= 0) .* (0.5 + 0.5 * tt / t1);
plot(ax, [0 0.5], [0 0], '-', 'Color', st.light, 'LineWidth', 8);
plot(ax, [0.5 1], [0 0], '-', 'Color', st.muted, 'LineWidth', 8);
plot(ax, [0 X(t(k))], [0 0], '-', 'Color', st.ink, 'LineWidth', 3);
plot(ax, X(t(k)), 0, 'o', 'Color', st.ink, 'MarkerFaceColor', st.ink, 'MarkerSize', 9);
text(ax, 0, -1.6, sprintf('Slew, %.0f min', -t0), 'Color', st.muted, 'FontSize', 13);
text(ax, 0.5, -1.6, sprintf('Pass, %.0f%s maximum elevation, %.0f min', el, char(176), t1), 'Color', st.muted, 'FontSize', 13);
text(ax, 0.5, 1.9, sprintf('%+.1f min from pass start', t(k)), 'Color', st.ink, 'FontSize', 15, ...
     'HorizontalAlignment', 'center');
set(ax, 'XLim', [0 1], 'YLim', [-2.5 2.5], 'Visible', 'off');
end

function draw_bars(ax, h, healthy, c, ttl, yl, st, first)
cla(ax);  hold(ax, 'on');
now_ = h(:, end);  pk = max(abs(h), [], 2);
w = 0.32;
plot(ax, [0.4 4.6], [1 1], '-', 'Color', st.muted, 'LineWidth', st.lw_ref);
plot(ax, [0.4 4.6], -[1 1], '-', 'Color', st.muted, 'LineWidth', st.lw_ref);
plot(ax, [0.4 4.6], [0 0], '-', 'Color', st.light, 'LineWidth', 1);
for i = 1:4
    if ~healthy(i)
        text(ax, i, 0, 'lost', 'Color', st.muted, 'FontSize', 13, 'HorizontalAlignment', 'center');
        continue
    end
    v = now_(i);  inside = max(-1, min(1, v));
    patch(ax, i + w * [-1 1 1 -1], [0 0 inside inside], c, 'EdgeColor', 'none');
    if abs(v) > 1
        patch(ax, i + w * [-1 1 1 -1], [inside inside v v], st.orange, 'EdgeColor', 'none');
    end
    s = sign(h(i, find(abs(h(i, :)) == pk(i), 1)));
    plot(ax, i + w * [-1.25 1.25], s * pk(i) * [1 1], '-', 'Color', st.ink, 'LineWidth', 1.5);
end
if any(pk(healthy) > 1)
    text(ax, 2.5, -yl * 0.93, 'more than a wheel can hold', 'Color', st.orange, 'FontSize', 13, ...
         'HorizontalAlignment', 'center');
end
text(ax, 2.5, yl * 1.02, ttl, 'Color', st.ink, 'FontSize', 15, 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'bottom');
set(ax, 'XLim', [0.4 4.6], 'YLim', [-yl yl], 'XTick', 1:4, ...
    'XTickLabel', {'wheel 1', 'wheel 2', 'wheel 3', 'wheel 4'}, 'YTick', [-1 0 1], ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 13, 'XColor', st.muted, 'YColor', st.muted, 'LineWidth', 1);
if first
    ylabel(ax, 'Wheel momentum / h_{max}', 'Color', st.ink, 'FontSize', 14);
else
    set(ax, 'YTickLabel', {});
end
end
