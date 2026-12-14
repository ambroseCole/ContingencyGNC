%RUN_WU_FIGS_REFINED Every write-up figure in the refined style, into
%   figs_wu_refined/ (figs_wu/ is left as it is). Same data, wording and
%   colours as run_wu_figs; only the drawing changes (wu_style_refined).
out = 'figs_wu_refined';
st  = wu_style_refined();
D   = wu_load_results();
s2_wu_figs(D, out, {}, st);
if exist('s2_size.mat', 'file')
    L = load('s2_size.mat');  s2_size_plots(L.SZ, out, st);
end
wu_schematic_readiness(out);                    % rd_0 (already drawn in this style)
wu_geometry(D.cfg, out);                        % geo_1
close all
