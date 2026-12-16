function s2_wu_figs(D, out_dir, which, st)
%S2_WU_FIGS Write-up figures: one message per figure, WU_STYLE, wording from
%   the write-up conventions sheet. Each figure is drawn only if its data is in D.
%
%   D fields (load the .mat files and pass what you have):
%     cfg   mirror config (rd_1 needs cfg.I)              mirror_rw250 + run settings
%     R     readiness results, current pipeline            s2_ready.mat        (R)
%     R6    recovery grid and reference T*                 s2_ready.mat        (R6)
%     RRn   F7 roll sweep, no-spin convention              s2_roll.mat rerun   (RR)
%     RRv   F7 roll sweep, orbit-normal convention         s2_roll_viale.mat   (RR)
%     RRi   F7 roll sweep, plane-of-incidence convention   old s2_roll.mat     (RR)  [optional]
%     Y     year, no-spin, roll and direction chosen       s2_year.mat         (Y)
%     Yv    year, orbit-normal convention                  s2_year_viale.mat   (Y)
%     ST    stuck wheel                                    s2_stuck.mat        (ST)
%     MP    ground map                                     s2_map.mat          (MP)
%     TW    two wheels, 42 and 58 deg                      s2_twowheel.mat     (TW)
%     SW    two wheels, elevation sweep + windows          s2_twowheel_sweep.mat (SW)
%   out_dir  folder for PNG (300 dpi) + PDF; which: cell of figure names to draw
%   (default all). st: style struct (default wu_style(); wu_style_refined() for the
%   refined look). Prints, for each figure, the numbers a caption would quote.
%
%   Conventions used throughout (see the sheet):
%     momentum / h_max; ready radius = min-norm radius (every pipeline feeding
%     these figures uses it); time from the pass start, the slew at negative
%     times; passes named by maximum elevation to the nearest degree.
%     Black = healthy or the published reference; blue = failures or the main
%     subject; solid blue = lost (stopped) wheel, dashed blue = stuck wheel;
%     grey = limits, pass span, context. Two wheels: black = adjacent pair lost,
%     blue = opposite pair lost.
if nargin < 2, out_dir = ''; end
if nargin < 3 || isempty(which), which = {}; end
if nargin < 4 || isempty(st), st = wu_style(); end
W = words();
key = isfield(st, 'legend') && st.legend;          % ordinary legends instead of in-plot names
want = @(n) isempty(which) || any(strcmp(which, n));
has  = @(varargin) all(cellfun(@(f) isfield(D, f) && ~isempty(D.(f)), varargin));
skip = @(n, need) fprintf('%-22s skipped (needs %s)\n', n, need);

%% ===== Readiness =====
if want('rd_1_demand')
    if has('R', 'cfg')
        S = D.R.S;  hm = D.cfg.wheel_momentum_max;
        t = (S.t - S.pass.t_start) / 60;
        Iw = sqrt(sum((D.cfg.I * S.w).^2, 1)) / hm;
        f = new_fig(st);  hold on;
        band(st, 0, (S.pass.t_end - S.pass.t_start) / 60);
        hline(st, 1, 'one wheel');
        plot(t, Iw, '-', 'Color', st.ink, 'LineWidth', st.lw);
        finish(st, W.t_min, 'Body momentum / h_{max}');
        xlim([t(1), t(end)]);  ylim([0, 1.15 * max(Iw)]);
        save_fig(f, out_dir, 'rd_1_demand');
        fprintf('rd_1_demand: %.0f deg pass; peak body momentum %.2f h_max (%.2f N m s), slew peak %.2f h_max\n', ...
            rad2deg(S.pass.el_max), max(Iw), max(Iw) * hm, max(Iw(t < 0)));
    else, skip('rd_1_demand', 'R, cfg'); end
end

if want('rd_2_ready_set')
    if has('R')
        R = D.R;  hm = R_hmax(D);  F = R.f2;
        r = cellfun(@(M) M.radius, R.M_mn);  [~, sw] = min(r(2:end));  sw = sw + 1;
        u = F.u / hm;  v = F.v / hm;
        f = new_fig(st, [100 100 620 560]);  hold on;
        ok_w = draw_set(u, v, F.F{sw}, st.blue, st, true);
        ok_h = draw_set(u, v, F.F{1},  st.ink,  st, false);
        plot(F.zero_uv(1) / hm, F.zero_uv(2) / hm, 'o', 'Color', st.ink, 'MarkerFaceColor', 'w', ...
             'MarkerSize', st.ms + 2, 'LineWidth', 2);
        text(F.zero_uv(1) / hm, F.zero_uv(2) / hm, '  rest', 'Color', st.ink, 'FontSize', st.fs_lab, ...
             'VerticalAlignment', 'top');
        plot(F.centre_uv(1, sw) / hm, F.centre_uv(2, sw) / hm, 'd', 'Color', st.blue, ...
             'MarkerFaceColor', st.blue, 'MarkerSize', st.ms + 2);
        text(F.centre_uv(1, sw) / hm, F.centre_uv(2, sw) / hm, '  center', 'Color', st.blue, ...
             'FontSize', st.fs_lab, 'VerticalAlignment', 'bottom');
        nm = {W.healthy, sprintf(W.lost_i, sw - 1)};  cl = {st.ink, st.blue};  dr = [ok_h, ok_w];
        if key
            E = [nm(:), cl(:), repmat({'-', 'none', 'none'}, 2, 1)];  wu_key(st, E(dr, :), 'northeast');
        else
            corner_labels(st, nm(dr), cl(dr), 'right');
        end
        if ~ok_w, fprintf('rd_2_ready_set: NOTE %s: its ready set does not cross this slice\n', nm{2}); end
        axis equal;  finish(st, 'H_0 \cdot e_1 / h_{max}', 'H_0 \cdot e_2 / h_{max}');
        save_fig(f, out_dir, 'rd_2_ready_set');
        fprintf('rd_2_ready_set: %.0f deg pass; radius healthy %.2f, %s %.2f h_max; rest inside for: %s\n', ...
            rad2deg(R.P(R.ip).el_max), r(1) / hm, lower(sprintf(W.lost_i, sw - 1)), r(sw) / hm, ...
            strjoin(R.labels(cellfun(@(M) M.pt.zero.inside, R.M_mn)), ', '));
    else, skip('rd_2_ready_set', 'R'); end
end

if want('rd_3_recovery')
    if has('R', 'R6')
        R6 = D.R6;  ns = numel(D.R.states);
        Tz = R6.ref.zero / R6.T_orb;
        f = new_fig(st, [100 100 760 400]);  hold on;
        labs = [{W.healthy}, arrayfun(@(i) sprintf(W.lost_i, i), 1:ns - 1, 'UniformOutput', false)];
        for s = 1:ns
            c = st.blue;  if s == 1, c = st.ink; end
            if isfinite(Tz(s))
                patch([0 Tz(s) Tz(s) 0], s + 0.3 * [-1 -1 1 1], c, 'EdgeColor', 'none');
                text(Tz(s), s, sprintf('  %.2f', Tz(s)), 'Color', st.ink, 'FontSize', st.fs_lab);
            else
                text(0, s, '  not reached', 'Color', st.muted, 'FontSize', st.fs_lab);
            end
        end
        set(gca, 'YTick', 1:ns, 'YTickLabel', labs, 'YDir', 'reverse');
        ylim([0.4, ns + 0.6]);  xlim([0, max([Tz(isfinite(Tz)), 0.5]) * 1.3]);
        finish(st, W.rec, '');
        save_fig(f, out_dir, 'rd_3_recovery');
        fprintf('rd_3_recovery: recovery from rest, orbits: %s\n', sprintf('%.2f ', Tz));
    else, skip('rd_3_recovery', 'R, R6'); end
end

if want('rd_2_ready_set_shaded')
    % rd_2 with the inside of each ready set shaded by peak wheel load (F2's look):
    % healthy beside the worst lost wheel, same slice and scale; gray = outside the set.
    if has('R')
        R = D.R;  hm = R_hmax(D);  F = R.f2;
        r = cellfun(@(M) M.radius, R.M_mn);  [~, sw] = min(r(2:end));  sw = sw + 1;
        u = F.u / hm;  v = F.v / hm;  nb = 10;  cmap = [diag_ramp(nb); st.light];   % 10 bands of 0.1, gray outside
        f = new_fig(st, [100 100 1100 520]);
        ttl = {W.healthy, sprintf(W.lost_i, sw - 1)};  ss = [1 sw];
        pos = {[0.07 0.15 0.36 0.72], [0.48 0.15 0.36 0.72]};     % equal panels, room for one colorbar
        axs = cell(1, 2);
        for p = 1:2
            ax = axes('Position', pos{p});  axs{p} = ax;  hold on;
            Fp = F.F{ss(p)};
            ix = min(floor(Fp * nb) + 1, nb);  ix(Fp > 1) = nb + 1;   % band index; outside = gray
            image(u, v, ix, 'CDataMapping', 'direct');  set(ax, 'YDir', 'normal');  colormap(ax, cmap);
            if any(F.F{ss(p)}(:) <= 1) && any(F.F{ss(p)}(:) > 1)
                contour(u, v, F.F{ss(p)}, [1 1], 'LineColor', st.ink, 'LineWidth', st.lw_ref * 1.5);
            end
            plot(F.zero_uv(1) / hm, F.zero_uv(2) / hm, 'o', 'Color', st.ink, 'MarkerFaceColor', 'w', ...
                 'MarkerSize', st.ms + 2, 'LineWidth', 2);
            plot(F.centre_uv(1, ss(p)) / hm, F.centre_uv(2, ss(p)) / hm, 'd', 'Color', st.ink, ...
                 'MarkerFaceColor', 'w', 'MarkerSize', st.ms + 2, 'LineWidth', 1.5);
            axis equal;  xlim([u(1) u(end)]);  ylim([v(1) v(end)]);
            finish(st, 'H_0 \cdot e_1 / h_{max}', ifelse(p == 1, 'H_0 \cdot e_2 / h_{max}', ''));
            title(ttl{p}, 'FontWeight', 'normal', 'FontSize', st.fs, 'Color', st.ink);
            set(ax, 'Layer', 'top');
        end
        cb = colorbar(ax);  ylabel(cb, 'Peak wheel load / h_{max} (gray: not ready)', 'Color', st.ink);
        set(cb, 'Color', st.muted, 'FontSize', st.fs - 2, 'Box', 'off');
        set_cb_ticks(cb, (0:2:nb) + 1, arrayfun(@(x) sprintf('%.1f', x), (0:2:nb) / nb, 'UniformOutput', false));
        set(cb, 'Position', [0.87 0.22 0.018 0.58]);
        for p = 1:2, set(axs{p}, 'Position', pos{p}); end   % colorbar must not shrink the second panel
        if isfield(st, 'legend') && st.legend
            wu_key(st, {'Rest', st.ink, 'none', 'o', 'w'; 'Center', st.ink, 'none', 'd', 'w'}, 'southeast');
        end
        save_fig(f, out_dir, 'rd_2_ready_set_shaded');
        fprintf('rd_2_ready_set_shaded: radius healthy %.2f, %s %.2f h_max; shading = peak wheel load inside the set\n', ...
            r(1) / hm, lower(ttl{2}), r(sw) / hm);
    else, skip('rd_2_ready_set_shaded', 'R'); end
end

if want('rd_3_recovery_map')
    % rd_3 as a map (F6's look): magnetorquer time to bring each starting momentum
    % into the ready set, for the lost wheel with the longest recovery from rest.
    if has('R', 'R6')
        R = D.R;  R6 = D.R6;  hm = R_hmax(D);  F = R.f2;
        Tz = R6.ref.zero / R6.T_orb;  Tz(~isfinite(Tz)) = -Inf;
        [~, sw] = max(Tz(2:end));  sw = sw + 1;
        Tm = R6.opts.T_max / R6.T_orb;
        edges = [0.25 0.5 1 1.5 2 3];  edges = [edges(edges < Tm - 1e-9), Tm];  nb = numel(edges);
        cmap = [1 1 1; diag_ramp(nb); 0.86 0.86 0.84; 0.66 0.66 0.64];   % in D, bins, never, not holdable
        T = R6.Tgrid{sw} / R6.T_orb;  ix = zeros(size(T));  ix(T == 0) = 1;
        lo = [0, edges(1:end - 1)];
        for i = 1:nb, ix(T > lo(i) & T <= edges(i) & isfinite(T)) = 1 + i; end
        ix(isinf(T)) = nb + 2;  ix(isnan(T)) = nb + 3;
        f = new_fig(st, [100 100 820 600]);  hold on;
        image(R6.u / hm, R6.v / hm, ix, 'CDataMapping', 'direct');  set(gca, 'YDir', 'normal');
        colormap(gca, cmap);
        if any(F.F{sw}(:) <= 1) && any(F.F{sw}(:) > 1)
            contour(F.u / hm, F.v / hm, F.F{sw}, [1 1], 'LineColor', st.ink, 'LineWidth', st.lw_ref * 1.5);
        end
        plot(F.zero_uv(1) / hm, F.zero_uv(2) / hm, 'o', 'Color', st.ink, 'MarkerFaceColor', 'w', ...
             'MarkerSize', st.ms + 2, 'LineWidth', 2);
        plot(F.centre_uv(1, sw) / hm, F.centre_uv(2, sw) / hm, 'd', 'Color', st.ink, ...
             'MarkerFaceColor', 'w', 'MarkerSize', st.ms + 2, 'LineWidth', 1.5);
        axis equal;  xlim(R6.u([1 end]) / hm);  ylim(R6.v([1 end]) / hm);
        finish(st, 'H_0 \cdot e_1 / h_{max}', 'H_0 \cdot e_2 / h_{max}');
        set(gca, 'Layer', 'top');
        labs = [{'ready'}, arrayfun(@(i) sprintf('%g-%g', lo(i), edges(i)), 1:nb, 'UniformOutput', false), ...
                {sprintf('> %g', Tm)}, {'not holdable'}];
        cb = colorbar;  set(cb, 'Color', st.muted, 'FontSize', st.fs - 2, 'Box', 'off');
        set_cb_ticks(cb, (1:size(cmap, 1)) + 0.5, labs);     % category labels at the middle of each block
        try, set(cb, 'TickLength', 0); catch, end    %#ok<CTCH> % no tick marks on the category bar (MATLAB)
        ylabel(cb, 'Recovery from here (orbits)', 'Color', st.ink);
        if isfield(st, 'legend') && st.legend
            wu_key(st, {'Rest', st.ink, 'none', 'o', 'w'; 'Center', st.ink, 'none', 'd', 'w'}, 'southwest');
        end
        save_fig(f, out_dir, 'rd_3_recovery_map');
        fprintf('rd_3_recovery_map: %s, recovery from rest %.2f orbits; bins %s orbits\n', ...
            R.labels{sw}, Tz(sw), sprintf('%g ', edges));
    else, skip('rd_3_recovery_map', 'R, R6'); end
end

%% ===== Roll convention =====
if want('cv_1_conventions')
    if has('RRv', 'RRn')
        hm = R_hmax(D);  RRs = {};  lab = {};  col = {};
        if has('RRi'), RRs{end+1} = D.RRi;  lab{end+1} = W.inc;  col{end+1} = st.muted; end
        RRs = [RRs, {D.RRv, D.RRn}];  lab = [lab, {W.pub, W.nospin}];  col = [col, {st.ink, st.blue}];
        n = numel(RRs);  y = zeros(1, n);
        for i = 1:n
            k0 = find(RRs{i}.psi_deg == 0, 1);
            y(i) = min(RRs{i}.radius(2:end, k0)) / hm;
        end
        f = new_fig(st);  hold on;
        for i = 1:n
            patch(i + 0.3 * [-1 1 1 -1], [0 0 y(i) y(i)], col{i}, 'EdgeColor', 'none');
            text(i, y(i), sprintf('%.2f', y(i)), 'Color', st.ink, 'FontSize', st.fs_lab, ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', ifelse(y(i) >= 0, 'bottom', 'top'));
        end
        hline(st, 0, '');
        set(gca, 'XTick', 1:n, 'XTickLabel', lab);  xlim([0.4, n + 0.6]);
        finish(st, '', ['Ready radius / h_{max}, ' lower(W.worst)]);
        save_fig(f, out_dir, 'cv_1_conventions');
        fprintf('cv_1_conventions: %.0f deg pass, roll 0, short slew; worst single-failure radius: %s\n', ...
            rad2deg(D.RRn.pass.el_max), strjoin(cellfun(@(a, b) sprintf('%s %.2f', a, b), lab, num2cell(y), ...
            'UniformOutput', false), '; '));
    else, skip('cv_1_conventions', 'RRv, RRn'); end
end

if want('cv_2_year')
    if has('Y', 'Yv')
        hm = R_hmax(D);
        ev = rad2deg(D.Yv.el);  e = rad2deg(D.Y.el);
        yv = min(D.Yv.roll0.radius(2:end, :), [], 1) / hm;      % published baseline
        yn = D.Y.robust.worst / hm;                              % chosen set-up, roll fixed before the fault
        f = new_fig(st);  hold on;
        hline(st, 0, '');
        plot(ev, yv, 'o', 'Color', st.ink, 'MarkerFaceColor', st.ink, 'MarkerSize', st.ms);
        plot(e,  yn, 'o', 'Color', st.blue, 'MarkerFaceColor', st.blue, 'MarkerSize', st.ms);
        if key
            wu_key(st, {[W.pub ', roll 0'], st.ink, 'none', 'o', st.ink; [W.nospin ', chosen roll'], st.blue, 'none', 'o', st.blue});
        else
            corner_labels(st, {[W.pub ', roll 0'], [W.nospin ', chosen roll']}, {st.ink, st.blue});
        end
        finish(st, W.el, ['Ready radius / h_{max}, ' lower(W.worst)]);
        xlim([min([e, ev]) - 2, max([e, ev]) + 2]);
        save_fig(f, out_dir, 'cv_2_year');
        fprintf('cv_2_year: %d passes; worst single-failure radius, published baseline %.2f to %.2f (ready %d/%d); chosen %.2f to %.2f (ready %d/%d)\n', ...
            numel(e), min(yv), max(yv), nnz(yv >= 0), numel(yv), min(yn), max(yn), nnz(yn >= 0), numel(yn));
    else, skip('cv_2_year', 'Y, Yv'); end
end

if want('cv_3_roll')
    if has('RRv', 'RRn')
        hm = R_hmax(D);
        f = new_fig(st);  hold on;
        hline(st, 0, '');
        yv = min(D.RRv.radius(2:end, :), [], 1) / hm;
        yn = min(D.RRn.radius(2:end, :), [], 1) / hm;
        plot(D.RRv.psi_deg, yv, '-', 'Color', st.ink,  'LineWidth', st.lw);
        plot(D.RRn.psi_deg, yn, '-', 'Color', st.blue, 'LineWidth', st.lw);
        if key
            wu_key(st, {W.pub, st.ink, '-', 'none', 'none'; W.nospin, st.blue, '-', 'none', 'none'});
        else
            end_labels(D.RRn.psi_deg(end), [yv(end), yn(end)], {W.pub, W.nospin}, {st.ink, st.blue}, st);
        end
        set(gca, 'XTick', 0:90:360);
        finish(st, W.psi, ['Ready radius / h_{max}, ' lower(W.worst)]);
        xlim([0, 360 * ifelse(key, 1, 1.45)]);
        save_fig(f, out_dir, 'cv_3_roll');
        fprintf('cv_3_roll: %.0f deg pass; best roll: published %.2f at %g deg, no-spin %.2f at %g deg\n', ...
            rad2deg(D.RRn.pass.el_max), max(yv), D.RRv.psi_deg(find(yv == max(yv), 1)), ...
            max(yn), D.RRn.psi_deg(find(yn == max(yn), 1)));
    else, skip('cv_3_roll', 'RRv, RRn'); end
end

%% ===== Single failures =====
if want('sf_1_share')
    if has('Y')
        Y = D.Y;  ns = numel(Y.states);
        sh = 100 * mean(Y.robust.radius >= 0, 2);  sh(1) = 100 * mean(Y.best.radius(1, :) >= 0);
        labs = [{W.healthy}, arrayfun(@(i) sprintf(W.lost_i, i), 1:ns - 1, 'UniformOutput', false)];
        f = new_fig(st);  hold on;
        for s = 1:ns
            c = st.blue;  if s == 1, c = st.ink; end
            patch(s + 0.3 * [-1 1 1 -1], [0 0 sh(s) sh(s)], c, 'EdgeColor', 'none');
            text(s, sh(s) + 2, sprintf('%.0f%%', sh(s)), 'Color', st.ink, 'FontSize', st.fs_lab, ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
        set(gca, 'XTick', 1:ns, 'XTickLabel', labs);  xlim([0.4, ns + 0.6]);  ylim([0 112]);
        finish(st, '', 'Share of passes ready (%)');
        save_fig(f, out_dir, 'sf_1_share');
        fprintf('sf_1_share: %d passes over the year; ready (failures at the failure-robust roll): %s\n', ...
            numel(Y.el), sprintf('%.0f%% ', sh));
    else, skip('sf_1_share', 'Y'); end
end

if want('sf_2_stuck_margin') || want('sf_3_stuck_prebias')
    if has('ST')
        ST = D.ST;  hm = ST.hmax;  x = ST.h_vals / hm;
        rw = squeeze(min(min(ST.radius, [], 1), [], 3)) / hm;      % worst wheel, worst pass
        rh = min(ST.healthy.radius) / hm;
        cw = squeeze(max(max(ST.cdist, [], 1), [], 3)) / hm;
        if want('sf_2_stuck_margin')
            f = new_fig(st);  hold on;
            hline(st, 0, '');
            plot([x(1) x(end)], [rh rh], '-', 'Color', st.ink, 'LineWidth', st.lw);
            plot(x, rw, '--', 'Color', st.blue, 'LineWidth', st.lw);
            k0 = find(ST.h_vals == 0, 1);
            if ~isempty(k0)
                plot(x(k0), rw(k0), 'o', 'Color', st.blue, 'MarkerFaceColor', st.blue, 'MarkerSize', st.ms + 2);
                if ~key
                    text(x(k0), rw(k0) + 0.05 * diff(ylim), W.lost, 'Color', st.blue, 'FontSize', st.fs_lab, ...
                         'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
                end
            end
            if key
                wu_key(st, {W.healthy, st.ink, '-', 'none', 'none'; W.stuck, st.blue, '--', 'none', 'none'; ...
                            W.lost, st.blue, 'none', 'o', st.blue}, 'east');
            else
                end_labels(x(end), [rh, rw(end)], {W.healthy, W.stuck}, {st.ink, st.blue}, st);
            end
            finish(st, W.stuck_x, 'Ready radius / h_{max}, worst pass');
            xlim([x(1), x(end) + ifelse(key, 0, 0.55) * (x(end) - x(1))]);  set(gca, 'XTick', -1:0.5:1);
            save_fig(f, out_dir, 'sf_2_stuck_margin');
            fprintf('sf_2_stuck_margin: %d passes; worst radius %.2f h_max (stuck at %+.0f%%), lost (stopped) %.2f, healthy %.2f\n', ...
                numel(ST.el), min(rw), 100 * x(find(rw == min(rw), 1)), rw(k0), rh);
        end
        if want('sf_3_stuck_prebias')
            f = new_fig(st);  hold on;
            plot(x, cw, '--', 'Color', st.blue, 'LineWidth', st.lw);
            k0 = find(ST.h_vals == 0, 1);
            if ~isempty(k0)
                plot(x(k0), cw(k0), 'o', 'Color', st.blue, 'MarkerFaceColor', st.blue, 'MarkerSize', st.ms + 2);
                if ~key
                    text(x(k0), cw(k0) + 0.04 * max(cw), W.lost, 'Color', st.blue, 'FontSize', st.fs_lab, ...
                         'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
                end
            end
            if key
                wu_key(st, {W.stuck, st.blue, '--', 'none', 'none'; W.lost, st.blue, 'none', 'o', st.blue});
            end
            finish(st, W.stuck_x, 'Pre-bias / h_{max}, worst pass');
            ylim([0, 1.15 * max(cw)]);  set(gca, 'XTick', -1:0.5:1);
            save_fig(f, out_dir, 'sf_3_stuck_prebias');
            fprintf('sf_3_stuck_prebias: largest pre-bias %.2f h_max (%.1f N m s)\n', max(cw), max(cw) * hm);
        end
    else, skip('sf_2/3_stuck', 'ST'); end
end

if want('sf_4_map')
    if has('MP')
        MP = D.MP;  hm = R_hmax(D);
        for a = 1:numel(MP.arc)
            A = MP.arc(a);
            V = squeeze(min(A.radius(2:end, :, :), [], 1)) / hm;  V(~A.served) = NaN;
            f = new_fig(st, [100 100 760 520]);  hold on;
            cmap = blue_ramp(64);
            lim = [min(0, min(V(:))), max(V(:))];
            rgb = colour_field(V, lim, cmap, st.light);
            image(MP.cross_km, MP.along_km, rgb);  set(gca, 'YDir', 'normal');
            if any(A.el_max(:) >= deg2rad(30)) && any(A.el_max(:) < deg2rad(30))
                contour(MP.cross_km, MP.along_km, rad2deg(A.el_max), [30 30], 'LineColor', st.ink, 'LineWidth', st.lw_ref);
            end
            axis tight;  colormap(gca, cmap);  caxis(lim);
            cb = colorbar;  set(cb, 'Color', st.muted, 'FontSize', st.fs);
            ylabel(cb, ['Ready radius / h_{max}, ' lower(W.worst)], 'Color', st.ink);
            finish(st, 'Cross-track distance (km), + toward the night side', 'Along-track distance (km)');
            save_fig(f, out_dir, sprintf('sf_4_map_%s', lower(MP.arc_names{a})));
            v = V(isfinite(V));
            fprintf('sf_4_map_%s: served cells %d of %d; worst single-failure radius %.2f to %.2f h_max\n', ...
                lower(MP.arc_names{a}), numel(v), numel(V), min(v), max(v));
        end
    else, skip('sf_4_map', 'MP'); end
end

%% ===== Two wheels =====
if want('tw_1_opposite_wheels')
    if has('TW')
        TW = D.TW;  [~, j] = max(TW.el);
        k = find(strcmp(TW.class, 'opposite'), 1);  E = TW.cell{k, j};
        tp = E.traj.t(E.traj.k_pass);  t = (E.traj.t - tp) / 60;  h = E.traj.h / TW.hmax;
        f = new_fig(st);  hold on;
        band(st, 0, t(end));
        hline(st, 1, '');  hline(st, -1, '');
        plot(t, h(1, :), '-', 'Color', st.ink,   'LineWidth', st.lw);
        plot(t, h(2, :), '-', 'Color', st.muted, 'LineWidth', st.lw);
        [ka, wa] = active_peaks(h);
        for i = 1:numel(ka)
            plot(t(ka(i)), h(wa(i), ka(i)), 'o', 'Color', st.blue, 'MarkerFaceColor', st.blue, 'MarkerSize', st.ms + 2);
        end
        yl = max(1.2, 1.12 * max(abs(h(:))));  ylim([-yl yl]);
        cw_ = {st.ink, st.muted};
        [~, kl] = min(abs(t - 0.6 * t(1)));                  % label where the lines are flat (slew middle)
        if key
            wu_key(st, {sprintf('Wheel %d', TW.pairs(k, 1)), st.ink, '-', 'none', 'none'; ...
                        sprintf('Wheel %d', TW.pairs(k, 2)), st.muted, '-', 'none', 'none'; ...
                        'Peak load', st.blue, 'none', 'o', st.blue}, 'northwest');
        else
            for w = 1:2
                text(t(kl), h(w, kl) + 0.07 * yl, sprintf('wheel %d', TW.pairs(k, w)), 'Color', cw_{w}, ...
                     'FontSize', st.fs_lab, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');
            end
        end
        finish(st, W.t_min, 'Wheel momentum / h_{max}');
        xlim([t(1), t(end) + 1]);
        save_fig(f, out_dir, 'tw_1_opposite_wheels');
        fprintf('tw_1_opposite_wheels: %.0f deg pass, wheels %d and %d left; peak %.2f h_max at %d moments, %s\n', ...
            rad2deg(TW.el(j)), TW.pairs(k, :), E.peak, numel(ka), ...
            strjoin(arrayfun(@(i) sprintf('%+.1f min', t(i)), ka, 'UniformOutput', false), ', '));
    else, skip('tw_1_opposite_wheels', 'TW'); end
end

if want('tw_2_peak_vs_elevation')
    if has('SW')
        SW = D.SW;  el = rad2deg(SW.el);
        pk = cellfun(@(E) E.peak, SW.cell);
        ka = find(strcmp(SW.class, 'adjacent'), 1);  ko = find(strcmp(SW.class, 'opposite'), 1);
        f = new_fig(st);  hold on;
        patch([min(el) - 2, max(el) + 30, max(el) + 30, min(el) - 2], [0.98 0.98 1.02 1.02], st.light, ...
              'EdgeColor', 'none');
        hline(st, 1, '');
        plot(el, pk(ka, :), '-o', 'Color', st.ink,  'LineWidth', st.lw, 'MarkerFaceColor', st.ink,  'MarkerSize', st.ms);
        plot(el, pk(ko, :), '-o', 'Color', st.blue, 'LineWidth', st.lw, 'MarkerFaceColor', st.blue, 'MarkerSize', st.ms);
        if key
            wu_key(st, {W.opp, st.blue, '-', 'o', st.blue; W.adj, st.ink, '-', 'o', st.ink}, 'southeast');
        else
            end_labels(el(end), [pk(ka, end), pk(ko, end)], {W.adj, W.opp}, {st.ink, st.blue}, st);
        end
        text(min(el), 1.02, ' marginal', 'Color', st.muted, 'FontSize', st.fs_lab - 2, 'VerticalAlignment', 'bottom');
        finish(st, W.el, 'Peak wheel load / h_{max}');
        xlim([min(el) - 2, max(el) + ifelse(key, 0.03, 0.45) * (max(el) - min(el))]);  ylim([0, 1.15 * max(pk(:))]);
        set(gca, 'XTick', 30:10:90);
        save_fig(f, out_dir, 'tw_2_peak_vs_elevation');
        ro = el(pk(ko, :) <= 0.98);
        fprintf('tw_2_peak_vs_elevation: %d passes %.0f-%.0f deg; adjacent peak %.2f-%.2f; opposite %.2f-%.2f, clearly ready (<= 0.98) at: %s deg; marginal at: %s deg\n', ...
            numel(el), min(el), max(el), min(pk(ka, :)), max(pk(ka, :)), min(pk(ko, :)), max(pk(ko, :)), ...
            sprintf('%.0f ', ro), sprintf('%.0f ', el(abs(pk(ko, :) - 1) <= 0.02)));
    else, skip('tw_2_peak_vs_elevation', 'SW'); end
end

if want('tw_3_windows')
    if has('SW')
        SW = D.SW;  el = rad2deg(SW.el);  ko = find(strcmp(SW.class, 'opposite'), 1);
        f = new_fig(st, [100 100 760 560]);  hold on;
        lw = st.lw * 1.8;  fr = nan(1, numel(el));
        for j = 1:numel(el)
            E = SW.cell{ko, j};
            plot([0, E.pass_len], [el(j) el(j)], '-', 'Color', st.light, 'LineWidth', lw);
            if E.ready
                plot([0, E.pass_len], [el(j) el(j)], '-', 'Color', st.blue, 'LineWidth', lw);  fr(j) = 1;
            elseif ~isempty(E.window) && E.window.len > 0
                plot([E.window.t_a, E.window.t_b], [el(j) el(j)], '-', 'Color', st.blue, 'LineWidth', lw);
                fr(j) = E.window.frac;
            else
                fr(j) = 0;
            end
        end
        if key
            wu_key(st, {'Pass above 30\circ', st.light, '-', 'none', 'none'; 'Served', st.blue, '-', 'none', 'none'}, 'southeast');
        else
            text(0.98, 0.04, 'gray: pass above 30\circ   blue: served', 'Units', 'normalized', 'Color', st.muted, ...
                 'FontSize', st.fs_lab - 2, 'HorizontalAlignment', 'right');
        end
        finish(st, 'Time from pass start (s)', W.el);
        ylim([min(el) - 3, max(el) + 3]);
        save_fig(f, out_dir, 'tw_3_windows');
        fprintf('tw_3_windows: %s, %d passes; served share %.0f-%.0f%% (median %.0f%%); no window: %s deg\n', ...
            lower(W.opp), numel(el), 100 * min(fr), 100 * max(fr), 100 * median(fr), sprintf('%.0f ', el(fr == 0)));
    else, skip('tw_3_windows', 'SW'); end
end
end

%% ================= wording =================
function W = words()
%WORDS The fixed wording of the write-up figures (conventions sheet).
W.healthy = 'Healthy';
W.lost    = 'One wheel lost';
W.lost_i  = 'Wheel %d lost';
W.stuck   = 'One wheel stuck';
W.worst   = 'Worst single wheel lost';
W.adj     = 'Two adjacent wheels lost';
W.opp     = 'Two opposite wheels lost';
W.pub     = 'Orbit-normal (Viale et al. 2023)';
W.nospin  = 'No-spin';
W.inc     = 'Plane of incidence';
W.t_min   = 'Time from pass start (min)';
W.el      = 'Pass maximum elevation (deg)';
W.psi     = 'Roll about the normal, \psi (deg)';
W.rec     = 'Recovery from rest (orbits)';
W.stuck_x = 'Stuck-wheel momentum / h_{max}';
end

%% ================= helpers =================
function hm = R_hmax(D)
hm = 4;
if isfield(D, 'cfg') && isfield(D.cfg, 'wheel_momentum_max'), hm = D.cfg.wheel_momentum_max;
elseif isfield(D, 'R') && isfield(D.R, 'hmax'), hm = D.R.hmax; end
end

function f = new_fig(st, pos)
if nargin < 2, pos = st.size; end
f = figure('Color', 'w', 'Position', pos);
try, theme(f, 'light'); catch, end %#ok<CTCH>
setappdata(f, 'wu_style', st);                         % read back by save_fig
end

function finish(st, xl, yl)
ax = gca;
set(ax, 'Color', 'w', 'Box', 'off', 'FontSize', st.fs, 'LineWidth', 1, 'TickDir', 'out', ...
        'XColor', st.muted, 'YColor', st.muted, 'XGrid', 'off', 'YGrid', 'off');
if ~isempty(xl), xlabel(xl, 'Color', st.ink); end
if ~isempty(yl), ylabel(yl, 'Color', st.ink); end
end

function hline(st, y, lab)
%HLINE Grey reference line across the axes (drawn wide; the limits are set later).
plot([-1e4 1e4], [y y], '-', 'Color', st.muted, 'LineWidth', st.lw_ref);
if ~isempty(lab)
    text(0.01, y, [' ' lab], 'Units', 'data', 'Color', st.muted, 'FontSize', st.fs_lab - 2, ...
         'VerticalAlignment', 'bottom');
end
end

function band(st, a, b)
%BAND Light span marking the pass (from its start a to its end b).
patch([a b b a], [-1e3 -1e3 1e3 1e3], st.light, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
end

function corner_labels(st, names, cols, side)
%CORNER_LABELS Series names stacked in a top corner, in their colours.
if nargin < 4, side = 'left'; end
x = 0.02;  ha = 'left';  if strcmp(side, 'right'), x = 0.98;  ha = 'right'; end
for i = 1:numel(names)
    text(x, 0.98 - 0.08 * (i - 1), names{i}, 'Units', 'normalized', 'Color', cols{i}, ...
         'FontSize', st.fs_lab, 'VerticalAlignment', 'top', 'HorizontalAlignment', ha);
end
end

function end_labels(x, y, names, cols, st)
%END_LABELS Direct labels at the right end of each line, nudged apart.
yl = ylim;  gap = 0.07 * diff(yl);
[ys, o] = sort(y(:));
for i = 2:numel(ys), ys(i) = max(ys(i), ys(i - 1) + gap); end
for i = 1:numel(o)
    text(x, ys(i), ['  ' names{o(i)}], 'Color', cols{o(i)}, 'FontSize', st.fs_lab, 'VerticalAlignment', 'middle');
end
end

function drawn = draw_set(u, v, F, c, st, filled)
%DRAW_SET Outline of a ready set (fill = 1 contour); optionally a light fill inside.
drawn = any(F(:) <= 1) && any(F(:) > 1);
if ~drawn, return; end
if filled
    M = double(F <= 1);  M(M == 0) = NaN;
    h = imagesc(u, v, M);  set(h, 'AlphaData', 0.18 * ~isnan(M));
    colormap(gca, c);  set(gca, 'YDir', 'normal');
end
contour(u, v, F, [1 1], 'LineColor', c, 'LineWidth', st.lw);
end

function c = diag_ramp(n)
%DIAG_RAMP n blues from light to dark (the sequential ramp of the F2/F6 diagnostics).
k = ['cde2fb'; '9ec5f4'; '6da7ec'; '3987e5'; '256abf'; '184f95'; '0d366b'];
K = hex2dec([k(:, 1:2); k(:, 3:4); k(:, 5:6)]);  K = reshape(K, [], 3) / 255;
c = interp1(linspace(0, 1, size(K, 1)), K, linspace(0, 1, n));
end

function set_cb_ticks(cb, tk, tl)
%SET_CB_TICKS Colorbar ticks and labels (as in the F2/F6 diagnostics).
try
    set(cb, 'Ticks', tk, 'TickLabels', tl);          % MATLAB R2016b+
catch
    set(cb, 'YTick', tk, 'YTickLabel', tl);          % older MATLAB / Octave
end
end

function [ks, ws] = active_peaks(h)
%ACTIVE_PEAKS Separate instants where |h| is within 1% of its peak.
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

function c = blue_ramp(n)
%BLUE_RAMP Sequential single-hue ramp, light to the write-up blue.
lo = [0.90 0.94 0.99];  hi = [0.08 0.30 0.62];
s = linspace(0, 1, n)';  c = lo + s .* (hi - lo);
end

function rgb = colour_field(V, lim, cmap, grey)
n = size(cmap, 1);
u = (V - lim(1)) / max(lim(2) - lim(1), eps);
k = min(n, max(1, round(u * (n - 1)) + 1));
rgb = zeros([size(V), 3]);
for ch = 1:3
    m = cmap(:, ch);  layer = grey(ch) * ones(size(V));
    ok = isfinite(V);  layer(ok) = m(k(ok));
    rgb(:, :, ch) = layer;
end
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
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