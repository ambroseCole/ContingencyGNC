function lg = wu_key(st, entries, loc)
%WU_KEY Ordinary legend for the write-up figures (used when st.legend is true).
%   entries: one row per series, {name, colour, line style, marker, marker face}
%   e.g. {'Healthy', st.ink, '-', 'none', 'none'; 'One wheel stuck', st.blue, '--', 'none', 'none'}
%   Draws an invisible sample line per entry (NaN data, so nothing appears in
%   the plot) and builds the legend from those, so the key always matches the
%   style given here. No box; text in ink.
if nargin < 3 || isempty(loc), loc = 'best'; end
n = size(entries, 1);  h = zeros(n, 1);
for i = 1:n
    [nm, c, ls, mk, mf] = entries{i, :};  %#ok<ASGLU>
    lw = st.lw;  if strcmp(ls, 'none'), lw = 1; end
    h(i) = plot(NaN, NaN, 'LineStyle', ls, 'Color', c, 'LineWidth', lw, 'Marker', mk, ...
                'MarkerFaceColor', mf, 'MarkerSize', st.ms);
end
lg = legend(h, entries(:, 1), 'Location', loc, 'FontSize', st.fs_lab - 1);
set(lg, 'Box', 'off');
try, set(lg, 'TextColor', st.ink, 'AutoUpdate', 'off'); catch, end %#ok<CTCH>
end
