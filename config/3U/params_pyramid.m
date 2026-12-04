function cfg = params_pyramid()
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
end
