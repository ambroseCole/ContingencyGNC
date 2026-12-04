function cfg = params_3u_rw222()
%PARAMS_3U_RW222 3U CubeSat, 3 x AAC Clyde Space RW222 wheels on the body
%   axes, 0.2 A m^2 magnetorquers, full environment (GG, magnetic, SRP, drag).
%   Field names follow the mirror config; reconcile any that differ in yours.
%   UNKNOWN / placeholder values are marked; sweep them before quoting results.

%% --- Simulation and Monte Carlo ---
cfg.dt     = 0.1;                         % s
cfg.tspan  = 0:cfg.dt:3000;
cfg.N_runs = 200;
cfg.convergence_threshold = 0.05;         % rad
cfg.steady_state_window   = 200;          % s

%% --- Epoch, orbit, Earth ---
cfg.mu  = 3.986004418e14;
cfg.Re  = 6.371e6;
cfg.alt = 500e3;
cfg.r_orbit = cfg.Re + cfg.alt;
cfg.n       = sqrt(cfg.mu / cfg.r_orbit^3);
cfg.T_orbit = 2*pi / cfg.n;
cfg.omega_earth = 7.2921159e-5;
cfg.epoch_jd = 2461406.5;                 % 2027-01-01 00:00 UTC (placeholder)
cfg.inc  = deg2rad(97.37);                % sun-synchronous at 500 km (J2)
% Noon-midnight plane (node at the Sun's right ascension): maximum eclipse,
% so this config also serves the eclipse test. Use +pi/2 for dawn-dusk.
[s0, ~]  = sun_vector(0, cfg);
cfg.raan = atan2(s0(2), s0(1));
cfg.u0   = 0;

%% --- Mass properties: 4 kg, 0.10 x 0.10 x 0.34 m, long axis on body z ---
% Uniform box gives Ix = Iy = 0.0419, Iz = 0.0067. x and y are split slightly
% (Iy > Ix > Iz) so nadir hold, with z on nadir, is gravity-gradient stable.
cfg.mass = 4.0;                           % kg (placeholder)
cfg.dims = [0.10 0.10 0.34];              % m
cfg.I    = diag([0.040, 0.044, 0.0067]);  % kg m^2, excludes wheel spin inertia
cfg.Ixx = cfg.I(1,1);  cfg.Iyy = cfg.I(2,2);  cfg.Izz = cfg.I(3,3);

%% --- Reaction wheels: AAC Clyde Space RW222, one per body axis ---
cfg.W = eye(3);
cfg.wheel_momentum_max = 3.0e-3;          % N m s (RW222 +/-3.0 mNms variant)
cfg.wheel_torque_max   = 2.0e-3;          % N m
cfg.wheel_speed_max    = 10000;             % rad/s  <-- FILL IN from the datasheet
cfg.Is = cfg.wheel_momentum_max / cfg.wheel_speed_max * ones(3,1);   % rotor inertia

%% --- Magnetorquers and magnetic field ---
cfg.mtq.m_max      = 0.2 * ones(3,1);     % A m^2 (3U class, e.g. NewSpace NCTR-M002)
cfg.mag.B0         = 3.0e-5;              % T (approximate)
cfg.mag.pole_colat = deg2rad(10);         % approximate
cfg.mag.pole_lon   = deg2rad(-72);        % approximate
cfg.mag.gmst0      = deg2rad(mod(280.46061837 + 360.98564736629*(cfg.epoch_jd - 2451545.0), 360));

%% --- B-dot detumble and momentum dumping ---
cfg.bdot.k       = 5e4;                   % your tuned value (5x the original 1e4)
cfg.bdot.w_enter = 0.02;                  % rad/s
cfg.bdot.w_exit  = 0.005;                 % rad/s
cfg.dump.k       = 2.5e-3;                % 1/s
cfg.dump.on      = 0.6;
cfg.dump.off     = 0.2;

%% --- Control (legacy tuned gains, kept for regression) ---
cfg.Kp = 0.005 * eye(3);
cfg.Kd = 0.1   * eye(3);
cfg.Q_lqr = diag([5,5,5,1,1,1]);
cfg.R_lqr = 15000 * eye(3);
cfg.ref.type = 'lvlh';

%% --- Solar radiation pressure: 6 box facets ---
cfg.srp.P0 = 4.56e-6;                     % N/m^2 at 1 AU
cop_off = [0.01; 0.01; 0.02];             % m, CoP offset from CoM (placeholder; sweep)
d = cfg.dims;
nb = [ 1 0 0; -1 0 0; 0 1 0; 0 -1 0; 0 0 1; 0 0 -1]';
Ab = [d(2)*d(3), d(2)*d(3), d(1)*d(3), d(1)*d(3), d(1)*d(2), d(1)*d(2)];   % 0.034 x4, 0.010 x2
for k = 1:6
    cfg.facets(k) = struct('n', nb(:,k), 'A', Ab(k), ...
                           'r', cop_off + 0.5*d(:).*nb(:,k), ...
                           'rho_s', 0.05, 'rho_d', 0.05);    % solar cells (placeholder)
end

%% --- Drag (exponential atmosphere, 500 km band) ---
cfg.drag.Cd        = 2.2;                 % flat plate, free molecular (typical)
cfg.drag.h0        = 500e3;               % m, band base altitude
cfg.drag.rho0      = 6.967e-13;           % kg/m^3 at h0 (Vallado table, verify)
cfg.drag.H         = 63.822e3;            % m, scale height (Vallado table, verify)
cfg.drag.rho_scale = 1.0;                 % sweep ~0.3-3 for solar min/max

%% --- Faults (none by default; scenarios set their own) ---
cfg.faults = struct('t', {}, 't_end', {}, 'idx', {}, 'type', {});
end