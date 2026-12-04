function st = wu_style()
%WU_STYLE Shared style for the write-up figures: few colours, thick lines,
%   large text, direct labels instead of legend boxes, light or no grid.
%   One figure per message; every figure function uses these values.
st.ink    = [0.15 0.15 0.14];       % text, axes, the healthy / reference series
st.muted  = [0.45 0.45 0.43];       % secondary text, reference lines
st.light  = [0.86 0.86 0.84];       % zero lines, bands
st.blue   = [0.16 0.47 0.84];       % the main subject (failures)
st.orange = [0.92 0.41 0.20];       % only when a second subject is unavoidable
st.lw     = 5;                      % data lines
st.lw_ref = 1.5;                    % reference lines
st.ms     = 10;                     % markers
st.fs     = 15;                     % axis text
st.fs_lab = 15;                     % direct labels
st.fs_t   = 14;                     % titles
st.size   = [100 100 760 480];      % figure size, px
if exist('OCTAVE_VERSION', 'builtin')  % Octave's gnuplot draws lines ~2.5x thinner than MATLAB
    st.lw = 2.5 * st.lw;  st.lw_ref = 2.5 * st.lw_ref;
end
end