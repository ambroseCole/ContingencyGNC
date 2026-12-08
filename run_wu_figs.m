%RUN_WU_FIGS Every write-up figure, from the saved results (nothing is recomputed).
%   Figures whose files are missing are skipped with a note. Output: figs_wu/,
%   PNG (300 dpi) + vector PDF, plus the caption numbers printed per figure.
%   Wording, colours and units follow the write-up conventions sheet.
D.cfg = mirror_rw250();
files = { ...                                   % field, file, variable in the file
    'R',   's2_ready.mat',          'R';        % rd_1, rd_2 (no-spin rerun of run_s2_ready)
    'R6',  's2_ready.mat',          'R6';       % rd_3
    'RRi', 's2_roll_incidence.mat', 'RR';       % cv_1 grey bar (the old plane-of-incidence F7)
    'RRv', 's2_roll_viale.mat',     'RR';       % cv_1, cv_3 (orbit-normal F7)
    'RRn', 's2_roll_nospin.mat',    'RR';       % cv_1, cv_3 (no-spin F7)
    'Y',   's2_year.mat',           'Y';        % cv_2, sf_1
    'Yv',  's2_year_viale.mat',     'Y';        % cv_2
    'ST',  's2_stuck.mat',          'ST';       % sf_2, sf_3
    'MP',  's2_map.mat',            'MP';       % sf_4
    'TW',  's2_twowheel.mat',       'TW';       % tw_1
    'SW',  's2_twowheel_sweep.mat', 'SW'};      % tw_2, tw_3
for i = 1:size(files, 1)
    if exist(files{i, 2}, 'file')
        L = load(files{i, 2}, files{i, 3});
        if isfield(L, files{i, 3}), D.(files{i, 1}) = L.(files{i, 3}); end
    else
        fprintf('run_wu_figs: %s not found\n', files{i, 2});
    end
end
s2_wu_figs(D, 'figs_wu');
if exist('s2_size.mat', 'file')
    L = load('s2_size.mat');  s2_size_plots(L.SZ, 'figs_wu');
end