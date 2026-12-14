function wu_refine(f, st)
%WU_REFINE Finishing touches of WU_STYLE_REFINED, applied to a finished figure
%   just before it is saved (so objects drawn after FINISH are included):
%     - faint horizontal gridlines behind the data, on plain x-y axes only
%       (not on maps, images, contours or equal-aspect plots such as ready sets)
%     - grey reference lines (st.muted at st.lw_ref) dashed
%     - filled markers without a line get a thin white ring
%     - thinner axis lines
%   Nothing is moved, recoloured or relabelled.
axs = findobj(f, 'Type', 'axes');
for ax = axs(:)'
    set(ax, 'LineWidth', st.ax_lw);
    plain = isempty(findobj(ax, 'Type', 'image')) && isempty(findobj(ax, 'Type', 'contour')) ...
            && isempty(findobj(ax, 'Type', 'surface')) && strcmp(get(ax, 'DataAspectRatioMode'), 'auto') ...
            && ~strcmp(get(ax, 'Visible'), 'off');
    if plain
        set(ax, 'YGrid', 'on', 'XGrid', 'off', 'GridColor', st.grid, 'GridAlpha', 1, ...
                'GridLineStyle', '-', 'Layer', 'bottom');
    end
    for h = findobj(ax, 'Type', 'line')'
        c = get(h, 'Color');  lw = get(h, 'LineWidth');  ls = get(h, 'LineStyle');
        if strcmp(ls, '-') && isnumeric(c) && norm(c - st.muted) < 1e-6 && abs(lw - st.lw_ref) < 1e-6
            set(h, 'LineStyle', '--');                               % reference line
        end
        mfc = get(h, 'MarkerFaceColor');
        if ~strcmp(get(h, 'Marker'), 'none') && strcmp(ls, 'none') && isnumeric(mfc) && any(mfc < 0.99)
            set(h, 'MarkerEdgeColor', 'w', 'LineWidth', 1.2);        % ringed filled marker
        end
    end
end
end
