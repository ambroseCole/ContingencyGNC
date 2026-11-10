%% run_test.m -- run any test, single or Monte Carlo
% Every test is  info = test_xxx(cfg, test_spec)  and returns
%   info.pass     logical
%   info.summary  one-line string
%   info.metrics  struct of scalar results
% cfg comes from the scenario; test_spec belongs to the test and may
% override cfg (each test decides what it reads).
% Add a new test = add a case below. Old cases stay, so they can be rerun.
clc; clear;

test_name = 'gravity_gradient';      % <-- pick the test
run_mode  = 'single';            % 'single' or 'mc'

addpath('config', 'dynamics', 'attitude', 'environment', 'control', 'sim', 'tests');
cfg = params_pyramid_mag();

switch test_name
    case 'conservation'
        test_fn = @test_conservation;
        test_spec.dt       = 0.1;
        test_spec.t_final  = 500;
        test_spec.w0_scale = 0.05;       % rad/s
        test_spec.h0_scale = 1e-3;       % N m s
        test_spec.u_scale  = 1e-4;       % N m (0 also checks kinetic energy)
        test_spec.tol      = 1e-8;
        test_spec.N_runs   = 20;
        test_spec.seed     = 1;

    case 'gravity_gradient'
        test_fn = @test_gravity_gradient;
        test_spec.I         = diag([0.030, 0.040, 0.010]);   % Iyy > Ixx > Izz
        test_spec.theta0    = deg2rad(2);
        test_spec.n_periods = 3;
        test_spec.dt        = 1.0;
        test_spec.tol       = 1e-2;
        test_spec.N_runs    = 1;
        test_spec.seed      = 1;

    otherwise
        error('Unknown test: %s', test_name);
end

% --- Run -----------------------------------------------------------------
verdict = {'FAIL', 'PASS'};               % verdict{pass + 1}
switch run_mode
    case 'single'
        rng(test_spec.seed);
        info = test_fn(cfg, test_spec);
        fprintf('[%s] %s: %s\n', verdict{info.pass + 1}, test_name, info.summary);

    case 'mc'
        N = test_spec.N_runs;
        infos = cell(N, 1);
        for i = 1:N
            rng(test_spec.seed + i);             % run i is reproducible on its own
            infos{i} = test_fn(cfg, test_spec);
        end
        passed = cellfun(@(s) s.pass, infos);
        fprintf('[%s] %s: %d / %d runs passed\n', verdict{all(passed) + 1}, ...
                test_name, sum(passed), N);
        names = fieldnames(infos{1}.metrics);
        for j = 1:numel(names)
            v = cellfun(@(s) s.metrics.(names{j}), infos);
            fprintf('  %-12s min %.3e   mean %.3e   max %.3e\n', names{j}, min(v), mean(v), max(v));
        end
        for i = find(~passed)'
            fprintf('  FAILED run %d (seed %d): %s\n', i, test_spec.seed + i, infos{i}.summary);
        end

    otherwise
        error('Unknown run_mode: %s', run_mode);
end
