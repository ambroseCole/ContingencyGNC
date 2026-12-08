function cfg = mirror_rw250()
%PARAMS_3U All fixed parameters from the original script, in one struct.
%   Values unchanged from the original script except where marked CHANGE.

% --- Monte Carlo configuration ---
cfg.N_runs = 200;
cfg.convergence_threshold = 0.05;  % rad -- final angle error > this => non-converged
cfg.steady_state_window   = 200;   % last N seconds used for steady-state error
cfg.dt      = 0.5;
cfg.tspan   = 0:cfg.dt:10000;

cfg.ref.type = 'track';

% --- Orbit ---
cfg.mu = 3.986e14;
cfg.alt = 625e3;
cfg.Re = 6.371e6;
cfg.r_orbit = cfg.Re + cfg.alt;
cfg.n = sqrt(cfg.mu/cfg.r_orbit^3);
cfg.T_orbit = 2*pi*sqrt(cfg.r_orbit^3/cfg.mu);
% Orbit orientation: needed now that the truth model has gravity gradient and
% the target is nadir. Placeholders (the linearized GG model does not depend
% on them): sun-synchronous-like inclination, RAAN and start position zero.
cfg.inc  = deg2rad(97.9);
cfg.raan = 0;
cfg.u0   = 0;

%% --- J2 and sun-synchronous orbit ---
cfg.J2    = 1.08263e-3;
cfg.Re_eq = 6.378137e6;                 % J2 is defined with the equatorial radius
k = 1.5*cfg.n*cfg.J2*(cfg.Re_eq/cfg.r_orbit)^2;
cfg.inc      = acos(-(2*pi/(365.2422*86400)) / k);   % exactly sun-synchronous
cfg.raan_dot = -k*cos(cfg.inc);                      % rad/s, ~0.9856 deg/day

%% --- Tracking target and pass conditions ---
cfg.target.lat      = deg2rad(40);
cfg.target.lon      = deg2rad(-75);
cfg.pass.el_min     = deg2rad(30);
cfg.pass.sun_el_max = deg2rad(-6);
cfg.pass.dt_scan    = 20;               % s, coarse scan step (edges are refined)

%% --- Tracking reference ---
cfg.ref.type      = 'track';
cfg.ref.rule      = 'bisector';         % pluggable: add 'sail_cone' etc. later
cfg.ref.h_fd      = 0.5;                % s, finite-difference step
cfg.ref.guard     = 1e-3;               % alignment guard for the baseline roll
cfg.ref.delta_max = deg2rad(0.1);       % pointing requirement (parameter)
% cfg.ref.roll_fun = @(t) 0;            % S4 hook: roll about the normal

% --- Mirror geometry (sources: publicly reported Earendil-1 figures; verify) ---
cfg.geom.m_total = 142;      % kg
cfg.geom.m_mem   = 16;       % kg, membrane
cfg.geom.L       = 18;       % m, side of the square membrane
cfg.geom.lambda  = 0.1;      % kg/m, boom linear density (UNKNOWN: sweep ~0.05-0.2)
cfg.geom.bus_dim = [0.5 0.4 0.3];  % m, "microwave-oven" bus (placeholder)
cfg.geom.bus_d   = 0.3;      % m, bus center behind the membrane plane (placeholder)

g    = cfg.geom;
l_b  = g.L / sqrt(2);                      % boom length, center to corner
m_b  = g.lambda * l_b;                     % one boom
m_bus = g.m_total - g.m_mem - 4*m_b;

I_mem   = g.m_mem * g.L^2 / 12 * diag([1 1 2]);          % thin square plate
I_booms = 2 * m_b * l_b^2 / 3 * diag([1 1 2]);           % 2 booms on x (add to Iy, Iz), 2 on y (Ix, Iz)
a = g.bus_dim;
I_bus   = m_bus / 12 * diag([a(2)^2 + a(3)^2, a(1)^2 + a(3)^2, a(1)^2 + a(2)^2]);

% composite center of mass sits between membrane plane (z = 0) and bus (z = -d)
z_cm = -m_bus * g.bus_d / g.m_total;
m_plane = g.m_mem + 4*m_b;
I_par = (m_plane * z_cm^2 + m_bus * (g.bus_d + z_cm)^2) * diag([1 1 0]);  % parallel axis, x and y only

cfg.I = I_mem + I_booms + I_bus + I_par;

% --- Wheels ---
cfg.Ws_max = 523.6;
cfg.wheel_torque_max   = 0.1;
cfg.wheel_momentum_max = 4;
cfg.Is = cfg.wheel_momentum_max ./ cfg.Ws_max;

function speed = wheel_speed(h_w, w, W, Is)
    speed = h_w ./ Is - W' * w;
end

% CHANGE: the columns were (-+sin b, -+sin b, cos b), length 1.29: each wheel
% held 1.29 h_max along its own axis, and the axes sat 63.4 deg from +z, not b.
% Now unit spin axes, b = 54.74 deg from +z, azimuths 225/315/45/135 deg
% (wheels 1-4). Every result computed with the old W must be rerun.
beta = deg2rad(54.74);
s_b  = sin(beta) / sqrt(2);
cfg.W = [ -s_b,       s_b,       s_b,      -s_b;
          -s_b,      -s_b,       s_b,       s_b;
          cos(beta), cos(beta), cos(beta), cos(beta) ];
assert(all(abs(sqrt(sum(cfg.W.^2, 1)) - 1) < 1e-12), 'mirror_rw250: wheel axes must be unit vectors');

% --- LQR weights ---
theta_max = 0.01;                          % rad, largest acceptable pointing error
w_max     = 0.001;                         % rad/s, largest acceptable rate error
tau_max_axis = 0.1;                        % N m, torque you're willing to use per axis
cfg.Q_lqr = diag([ones(1,3)/theta_max^2, ones(1,3)/w_max^2]);
cfg.R_lqr = eye(3) / tau_max_axis^2;

% --- Target and PD gains ---
% CHANGE: target is now nadir (LVLH, see environment/lvlh_ref.m) instead of
% the identity quaternion (inertial hold). Sensor-noise parameters were
% removed along with the Kalman filter.
cfg.ctrl.wn   = 0.05;     % rad/s, closed-loop bandwidth (slower than the CubeSat: big I, modest torque)
cfg.ctrl.zeta = 0.9;
cfg.Kp = 2 * cfg.ctrl.wn^2           * cfg.I;
cfg.Kd = 2 * cfg.ctrl.zeta * cfg.ctrl.wn * cfg.I;

% --- Magnetic field (tilted dipole; values approximate, placeholders) ---
cfg.omega_earth    = 7.2921159e-5;     % rad/s, Earth rotation rate
cfg.mag.B0         = 3.0e-5;           % T, equatorial surface field (~3.0e-5 T)
cfg.mag.pole_colat = deg2rad(10);      % ~10 deg dipole tilt
cfg.mag.pole_lon   = deg2rad(-72);     % geomagnetic north pole longitude, roughly
cfg.mag.gmst0      = 0;                % Earth rotation angle at t = 0 (placeholder)

% --- Magnetorquers ---
cfg.mtq.m_max      = 15 * ones(3,1);  % A m^2 per rod (placeholder, Q-10)

% --- B-dot detumble ---
cfg.bdot.k         = 5e8;              % gain (tune: see section 3)
cfg.bdot.w_enter = 0.6 * cfg.wheel_momentum_max / max(diag(cfg.I));   % ~0.004 rad/s
cfg.bdot.w_exit  = 0.003; 

% --- Momentum dumping ---
cfg.dump.k         = 2.5e-3;           % 1/s (time constant ~400 s)
cfg.dump.on        = 0.6;              % start when any |h_w| > 60% of h_max
cfg.dump.off       = 0.2;              % stop when all |h_w| < 20% of h_max

%% --- Epoch, orbit plane and Earth rotation (keep these consistent) ---
cfg.epoch_jd = 2461406.5;                 % 2027-01-01 00:00 UTC (placeholder epoch)
cfg.inc      = deg2rad(97.86);            % sun-synchronous at 625 km (J2)
% Dawn-dusk plane: ascending node 90 deg east of the Sun's right ascension (LTAN 18:00)
[s0, ~]   = sun_vector(0, cfg);
cfg.raan  = atan2(s0(2), s0(1)) + pi/2;   % ~11.2 deg at this epoch
cfg.u0    = 0;
% Earth rotation angle at epoch, so the magnetic field matches the date
cfg.mag.gmst0 = deg2rad(mod(280.46061837 + 360.98564736629*(cfg.epoch_jd - 2451545.0), 360));  % ~100.4 deg

%% --- Solar radiation pressure ---
cfg.srp.P0 = 4.56e-6;                     % N/m^2 at 1 AU (scaled by 1/r_AU^2 in srp_torque)

% Center of mass relative to the membrane plane (computed from the mass split)
% With lambda = 0.1 kg/m and bus_d = 0.3 m: m_bus ~ 120.9 kg, z_cm ~ -0.255 m
z_cm = -m_bus * cfg.geom.bus_d / cfg.geom.m_total;
cfg.geom.cop_inplane = [0.05; 0.05];      % m, in-plane CoP offset (UNKNOWN: sweep 0-0.2)

% --- Membrane: one facet per side, same location, different optics ---
r_mem = [cfg.geom.cop_inplane; 0] - [0; 0; z_cm];       % ~[0.05; 0.05; +0.255] m
cfg.facets(1) = struct('n', [0;0; 1], 'A', 324, 'r', r_mem, ...
                       'rho_s', 0.88, 'rho_d', 0.02);   % front: aluminized (placeholder)
cfg.facets(2) = struct('n', [0;0;-1], 'A', 324, 'r', r_mem, ...
                       'rho_s', 0.05, 'rho_d', 0.05);   % back: mostly absorbing (UNKNOWN: sweep)

% --- Bus: 6 facets of a 0.5 x 0.4 x 0.3 m box centered bus_d behind the membrane ---
a  = cfg.geom.bus_dim;                    % [0.5 0.4 0.3]
rb = [0; 0; -cfg.geom.bus_d - z_cm];      % bus center relative to CoM, ~[0; 0; -0.045] m
bus_rho_s = 0.10;  bus_rho_d = 0.10;      % solar cells / MLI (placeholder)
nb = [ 1 0 0; -1 0 0; 0 1 0; 0 -1 0; 0 0 1; 0 0 -1]';
Ab = [a(2)*a(3), a(2)*a(3), a(1)*a(3), a(1)*a(3), a(1)*a(2), a(1)*a(2)];   % 0.12, 0.12, 0.15, 0.15, 0.20, 0.20 m^2
for k = 1:6
    cfg.facets(2+k) = struct('n', nb(:,k), 'A', Ab(k), ...
                             'r', rb + 0.5*a(:).*nb(:,k), ...
                             'rho_s', bus_rho_s, 'rho_d', bus_rho_d);
end

%% --- Drag (exponential atmosphere, 600 km band) ---
cfg.drag.Cd        = 2.2;
cfg.drag.h0        = 600e3;               % m
cfg.drag.rho0      = 1.454e-13;           % kg/m^3 (Vallado table, verify)
cfg.drag.H         = 71.835e3;            % m (Vallado table, verify)
cfg.drag.rho_scale = 1.0;                 % sweep ~0.3-3 for solar min/max

%% --- Pointing reference (nadir by default; scenarios can override) ---
cfg.ref.type      = 'lvlh';
cfg.ref.sun_angle = 0;
cfg.ref.roll      = 0;

end