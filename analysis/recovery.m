function [note, t_rec] = recovery(t, err, window, thresh, t0)
%RECOVERY Time after t0 until err drops below thresh and stays there, within window.
idx = find(window);
bad = idx(err(idx) >= thresh);
if isempty(bad)
    t_rec = NaN;  note = 'never exceeded the threshold';
elseif bad(end) < idx(end)
    t_rec = t(bad(end) + 1) - t0;  note = sprintf('%.1f s', t_rec);
else
    t_rec = NaN;  note = 'not recovered before window end';
end
end