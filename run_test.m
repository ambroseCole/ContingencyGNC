%% run_test.m -- run any test, single or Monte Carlo
% Every test is  info = test_xxx(cfg, test_spec)  and returns
%   info.pass     logical
%   info.summary  one-line string
%   info.metrics  struct of scalar results
% cfg comes from the scenario; test_spec belongs to the test and may
% override cfg (each test decides what it reads).
% Add a new test = add a case below. Old cases stay, so they can be rerun.
clc; clear;

test_name = 'twowheel_roll';      % pick test
run_mode  = 'single';            % 'single' or 'mc'

addpath('config', 'dynamics', 'attitude', 'environment', 'control', 'sim', 'tests');
cfg = mirror_rw250();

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
    case 'srp'
        test_fn = @test_srp;
        test_spec.n_samples = 200;
        test_spec.tol       = 1e-12;
        test_spec.N_runs    = 1;
        test_spec.seed      = 1;

    case 'drag'
        test_fn = @test_drag;
        test_spec.n_samples = 200;
        test_spec.tol       = 1e-12;
        test_spec.N_runs    = 1;
        test_spec.seed      = 1;
       
    case 'track_gate'
        test_fn = @test_track_gate;
        test_spec.t_search  = [0, 7*86400];
        test_spec.el_target = deg2rad(42);
        test_spec.lead      = 60;
        test_spec.seed      = 0;
        test_spec.h_w0      = zeros(size(cfg.W, 2), 1);
        test_spec.dump_on   = Inf;      % isolate tracking; turn dumping on as a second check
        info = test_track_gate(cfg, test_spec);
    case 's2_spotcheck'
        test_spec.t_search  = [0, 7*86400];
        test_spec.el_target = deg2rad(42);
        test_spec.lead      = 60;
        test_spec.h_w0      = zeros(size(cfg.W, 2), 1);
        test_spec.healthy   = true(size(cfg.W, 2), 1);
        test_spec.dt_ol     = 1;          % open-loop sample step, s
        test_spec.tol_t = 2;
        test_spec.tol_h     = 0.05;       % N m s
        test_spec.psi_deg   = 0;   test_spec.dir = 1;
        test_spec.dt_ol     = 2;   test_spec.tol_h = 0.05;   test_spec.tol_t = 4;
        test_spec.seed = 0;
        test_fn = @test_s2_spotcheck;
    case 'acquire_healthy'
        test_spec.t_search  = [0, 7*86400];
        test_spec.el_target = deg2rad(42);
        test_spec.healthy   = true(size(cfg.W, 2), 1);
        test_spec.H0        = zeros(3, 1);      % at rest after dumping
        test_spec.psi_deg   = 0;   test_spec.dir = 1;
        test_spec.dt_ol     = 2;   test_spec.tol_h = 0.05;   test_spec.tol_t = 4;
        test_spec.seed = 0;
        test_fn = @test_acquire_spotcheck;
    case 'acquire_failed'
        test_spec.t_search  = [0, 7*86400];
        test_spec.el_target = deg2rad(42);
        test_spec.H0        = zeros(3, 1);      % at rest after dumping
        test_spec.psi_deg   = 0;   test_spec.dir = 1;
        test_spec.dt_ol     = 2;   test_spec.tol_h = 0.05;   test_spec.tol_t = 4;
        test_spec.healthy = true(size(cfg.W, 2), 1);  test_spec.healthy(2) = false;
        test_spec.seed = 0;
        test_fn = @test_acquire_spotcheck;
    case 'twowheel_roll'
        test_fn = @test_twowheel_roll;
        test_spec.t_search  = [0 365*86400];   % s, search window for passes
        test_spec.el_target = deg2rad(41.8);   % the 42 deg pass
        test_spec.H0        = [0; 0; 0];       % N m s, ECI, at slew start
        test_spec.dt        = 2;               % s, pass sample step (slew: 10 s)
        test_spec.tol_c     = 0.02;            % N m s, constraint check (~0.5% h_max)
        test_spec.tol_env   = 1e-3;            % N m s, environment re-integration check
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
