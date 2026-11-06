function euler_hist = run_single(cfg, K_lqr, q0, omega0)
%RUN_SINGLE One closed-loop run: the body of the original Monte Carlo loop.
%   Changes in this version are marked CHANGE; earlier fixes are marked FIX.
%   euler_hist = 3-2-1 angles of the body RELATIVE TO LVLH (CHANGE: they were
%   relative to the inertial frame, which only made sense for an inertial target).
tspan = cfg.tspan;  dt = cfg.dt;  n_steps = length(tspan);
I = cfg.I;  Kp = cfg.Kp;  Kd = cfg.Kd;
tau_max = cfg.wheel_torque_max;  h_max = cfg.wheel_momentum_max;

% CHANGE: wheel momentum is part of the integrated state.
state = [q0; omega0; zeros(3,1)];
mode = '';

% FIX (earlier): slew plan set on slew entry, from the attitude at that time.
eigenaxis = [0;0;1];  total_angle = 0;  I_eff = I(3,3);  I_mom = I(3,3);
t_slew0 = 0;  h_slew0 = zeros(3,1);

euler_hist = zeros(3, n_steps);

for k = 1:n_steps
    t     = tspan(k);
    q     = state(1:4);
    omega = state(5:7);
    h_rw  = state(8:10);

    % CHANGE: target is nadir (LVLH), which moves.
    [q_L, w_L] = lvlh_ref(t, cfg);
    r = error_quat(q_L, q);
    angle_error = 2*acos(min(1, r(1)));
    rate_error  = norm(omega);

    prev_mode = mode;
    if rate_error > 0.001 && ~strcmp(mode, 'slew') && ~strcmp(mode, 'fine')
        mode = 'despin_coarse';
    elseif angle_error > 0.08 && ~strcmp(mode, 'fine')
        mode = 'slew';
    else
        mode = 'fine';
    end

    if strcmp(mode, 'slew') && ~strcmp(prev_mode, 'slew')
        % Eigenaxis planned toward the LVLH attitude at slew start.
        [eigenaxis, total_angle] = get_eigenaxis(q, q_L);
        I_eff   = eigenaxis' * I * eigenaxis;   % inertia for the torque limit
        Ie = I * eigenaxis;                     % CHANGE: |I*e| for the momentum limit
        t_slew0 = t;                            % (|I*omega| along e is |I*e|*|omega|,
        h_slew0 = h_rw;                         %  which can exceed e'*I*e*|omega|)
                                                % CHANGE: momentum already stored
    end

    if strcmp(mode, 'despin_coarse')
        u = despin_control(omega, h_rw, I, tau_max, h_max, Kd);
    elseif strcmp(mode, 'slew')
        [omega_ref, omega_max] = slew_profile(t - t_slew0, eigenaxis, total_angle, ...
                                 I_eff, Ie, tau_max, h_max, h_slew0);
        % Attitude term uses the CURRENT LVLH error (r). Using the target frozen
        % at slew start deadlocks: the slew converges to it, but LVLH keeps
        % moving, so the exit test (angle to current LVLH < 0.08) never passes.
        omega_cmd = omega_ref - (Kd \ Kp) * r(2:4);        % same law, written as a rate command
        nc = norm(omega_cmd);
        if nc > omega_max
            omega_cmd = omega_cmd * (omega_max / nc);      % scale magnitude, keep direction
        end
        u = -Kd * (omega - omega_cmd);
        u = max(min(u, tau_max), -tau_max);
    else
        % CHANGE: Kalman filter removed. LQR acts on the TRUE state relative
        % to LVLH: angles = 2*r_v (small-angle roll/pitch/yaw), rates = body
        % rate minus the LVLH rate expressed in body axes.
        omega_rel = omega - quat2dcm(r)' * w_L;
        x_lqr = [2*r(2:4); omega_rel];
        u = -K_lqr * x_lqr;
        u = max(min(u, tau_max), -tau_max);
    end

    state = rk4_step(t, state, u, cfg, dt);

    [q_L_next, ~] = lvlh_ref(t + dt, cfg);
    euler_hist(:,k) = quat2euler(error_quat(q_L_next, state(1:4)));
end
end
