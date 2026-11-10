function mark_events(faults, extra_t)
%MARK_EVENTS Dashed vertical lines on the current axes at scenario events.
%   red dashed   = fault start
%   green dashed = end of a blackout window
%   blue dash-dot = extra event times (e.g. detumble exit), optional 2nd input
%   Call after plotting so the y-limits are final.
if nargin < 2, extra_t = []; end
yl = ylim;
hold on;
for k = 1:numel(faults)
    f = faults(k);
    plot([f.t f.t], yl, 'r--', 'LineWidth', 1, 'HandleVisibility', 'off');
    if isfinite(f.t_end)
        plot([f.t_end f.t_end], yl, 'g--', 'LineWidth', 1, 'HandleVisibility', 'off');
    end
end
for k = 1:numel(extra_t)
    plot([extra_t(k) extra_t(k)], yl, 'b-.', 'LineWidth', 1, 'HandleVisibility', 'off');
end
ylim(yl);
hold off;
end