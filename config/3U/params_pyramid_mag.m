function cfg = params_pyramid_mag()
%PARAMS_3U All fixed parameters from the original script, in one struct.
%   Values unchanged from the original script except where marked CHANGE.

% --- Monte Carlo configuration ---
cfg.N_runs = 200;
cfg.convergence_threshold = 0.05;  % rad -- final angle error > this => non-converged
cfg.steady_state_window   = 200;   % last N seconds used for steady-state error
cfg.dt      = 0.1;
cfg.tspan   = 0:cfg.dt:2000;

% --- Orbit ---
cfg.mu = 3.986e14;
cfg.alt = 500e3;
cfg.Re = 6.371e6;
cfg.r_orbit = cfg.Re + cfg.alt;
cfg.n = sqrt(cfg.mu/cfg.r_orbit^3);
cfg.T_orbit = 2*pi*sqrt(cfg.r_orbit^3/cfg.mu);
% Orbit orientation: needed now that the truth model has gravity gradient and
% the target is nadir. Placeholders (the linearized GG model does not depend
% on them): sun-synchronous-like inclination, RAAN and start position zero.
cfg.inc  = deg2rad(97.4);
cfg.raan = 0;
cfg.u0   = 0;

% --- Inertia ---
cfg.Ixx = 0.010;
cfg.Iyy = 0.040;
cfg.Izz = 0.045;
cfg.I = diag([cfg.Ixx, cfg.Iyy, cfg.Izz]);

% --- Wheels ---
cfg.Ws_max = 1000;
cfg.wheel_torque_max   = 1e-3;
cfg.wheel_momentum_max = 3e-3;
cfg.Is = cfg.wheel_momentum_max ./ cfg.Ws_max;

function speed = wheel_speed(h_w, w, W, Is)
    speed = h_w ./ Is - W' * w;
end

beta = deg2rad(54.74);
cfg.W = [ -sin(beta),  sin(beta),  sin(beta), -sin(beta);
      -sin(beta), -sin(beta),  sin(beta),  sin(beta);
       cos(beta),  cos(beta),  cos(beta),  cos(beta) ];

% --- LQR weights ---
cfg.Q_lqr = diag([5,5,5,1,1,1]);
cfg.R_lqr = 15000*eye(3);

% --- Target and PD gains ---
% CHANGE: target is now nadir (LVLH, see environment/lvlh_ref.m) instead of
% the identity quaternion (inertial hold). Sensor-noise parameters were
% removed along with the Kalman filter.
cfg.Kp = 0.005 * eye(3);
cfg.Kd = 0.1   * eye(3);

% --- Magnetic field (tilted dipole; values approximate, placeholders) ---
cfg.omega_earth    = 7.2921159e-5;     % rad/s, Earth rotation rate
cfg.mag.B0         = 3.0e-5;           % T, equatorial surface field (~3.0e-5 T)
cfg.mag.pole_colat = deg2rad(10);      % ~10 deg dipole tilt
cfg.mag.pole_lon   = deg2rad(-72);     % geomagnetic north pole longitude, roughly
cfg.mag.gmst0      = 0;                % Earth rotation angle at t = 0 (placeholder)

% --- Magnetorquers ---
cfg.mtq.m_max      = 0.2 * ones(3,1);  % A m^2 per rod (placeholder, Q-10)

% --- B-dot detumble ---
cfg.bdot.k         = 5e4;              % gain (tune: see section 3)
cfg.bdot.w_enter   = 0.02;             % rad/s: enter detumble above this
cfg.bdot.w_exit    = 0.005;            % rad/s: hand over to wheels below this

% --- Momentum dumping ---
cfg.dump.k         = 2.5e-3;           % 1/s (time constant ~400 s)
cfg.dump.on        = 0.6;              % start when any |h_w| > 60% of h_max
cfg.dump.off       = 0.2;              % stop when all |h_w| < 20% of h_max

end