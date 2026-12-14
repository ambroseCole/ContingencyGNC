function D = wu_load_results()
%WU_LOAD_RESULTS The saved results the write-up figures draw from, as one struct
%   (the same files and fields as run_wu_figs). Missing files are noted and skipped.
D.cfg = mirror_rw250();
files = { ...                                   % field, file, variable in the file
    'R',   's2_ready.mat',          'R';        % rd_1, rd_2
    'R6',  's2_ready.mat',          'R6';       % rd_3
    'RRi', 's2_roll_incidence.mat', 'RR';       % cv_1 grey bar (optional)
    'RRv', 's2_roll_viale.mat',     'RR';       % cv_1, cv_3
    'RRn', 's2_roll_nospin.mat',    'RR';       % cv_1, cv_3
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
        fprintf('wu_load_results: %s not found\n', files{i, 2});
    end
end
end
