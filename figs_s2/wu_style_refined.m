function st = wu_style_refined()
%WU_STYLE_REFINED The write-up style, refined: same colours and meanings as
%   WU_STYLE, with lighter drawing. Data lines thinner (still well above the
%   reference lines), dashed grey reference lines, faint horizontal gridlines,
%   filled markers with a white ring, slightly smaller text, and ordinary
%   legends (WU_KEY) instead of series names written inside the plot. Applied by passing
%   it to s2_wu_figs / s2_size_figs; WU_REFINE does the touches that are not
%   plain parameters (grid, dashes, rings) just before each figure is saved.
st = wu_style();
st.light   = [0.93 0.93 0.92];      % zero lines, bands (a touch lighter)
st.grid    = [0.92 0.92 0.91];      % horizontal gridlines
st.lw      = 3;                     % data lines
st.lw_ref  = 1;                     % reference lines (dashed by WU_REFINE)
st.ms      = 8;                     % markers
st.fs      = 14;                    % axis text
st.fs_lab  = 14;                    % direct labels
st.ax_lw   = 0.8;                   % axis lines
st.legend  = true;                  % ordinary legends instead of labels in the plot
st.refined = true;
if exist('OCTAVE_VERSION', 'builtin')  % same compensation as WU_STYLE
    st.lw = 2.5 * st.lw;  st.lw_ref = 2.5 * st.lw_ref;
end
end
