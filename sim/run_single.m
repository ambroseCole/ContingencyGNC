function [euler_hist, simlog] = run_single(cfg, K_lqr, q0, omega0)
%RUN_SINGLE One closed-loop run: the body of the original Monte Carlo loop.
%   Changes in this version are marked CHANGE; earlier fixes are marked FIX.
%   euler_hist = 3-2-1 angles of the body RELATIVE TO LVLH (CHANGE: they were
%   relative to the inertial frame, which only made sense for an inertial target).
N = size(cfg.W, 2);
tspan = cfg.tspan;  dt = cfg.dt;  n_steps = length(tspan);
I = cfg.I;  Kp = cfg.Kp;  Kd = cfg.Kd;
tau_max = cfg.wheel_torque_max;  h_max = cfg.wheel_momentum_max;

% magnetic setup
B_prev = [];
dumping = false;

% faults
if isfield(cfg, 'faults')
    faults = cfg.faults;
else
    faults = struct('t', {}, 't_end', {}, 'idx', {}, 'type', {});
end
applied      = false(numel(faults), 1);   % one-time events (seizure) done?
prev_healthy = true(N, 1);
cfg_truth    = cfg;   

% simlog
simlog.t = zeros(1, n_steps); simlog.ang_err = zeros(1, n_steps); simlog.omega = zeros(3, n_steps);
simlog.h_w = zeros(N, n_steps); simlog.tau_cmd = zeros(3, n_steps); simlog.tau_del = zeros(3, n_steps);
simlog.u_w = zeros(N, n_steps); simlog.sat = zeros(N, n_steps); simlog.healthy = zeros(N, n_steps);
simlog.mode = zeros(1, n_steps); simlog.m_app = zeros(3, n_steps); simlog.B_B = zeros(3, n_steps);
simlog.dumping = zeros(1, n_steps); simlog.q = zeros(4, n_steps); simlog.tau_gg = zeros(3, n_steps);  
simlog.tau_srp = zeros(3, n_steps); simlog.tau_mag = zeros(3, n_steps);  simlog.cos_sun = zeros(1, n_steps); 
simlog.nu = zeros(1, n_steps); simlog.q_ref = zeros(4, n_steps);

% CHANGE: wheel momentum is part of the integrated state.
if isfield(cfg, 'h_w0'), h_w0 = cfg.h_w0; else, h_w0 = zeros(N,1); end
state = [q0; omega0; h_w0];
if isfield(cfg, 'mode0'), mode = cfg.mode0; else, mode = ''; end

% FIX (earlier): slew plan set on slew entry, from the attitude at that time.
eigenaxis = [0;0;1];  total_angle = 0;  I_eff = I(3,3);
t_slew0 = 0;  h_slew0 = zeros(3,1);

euler_hist = zeros(3, n_steps);

for k = 1:n_steps
    t     = tspan(k);

    for j = 1:numel(faults)
        f = faults(j);
        if strcmp(f.type, 'seized') && ~applied(j) && t >= f.t
            i = f.idx;  a = cfg_truth.W(:, i);
            I_old = cfg_truth.I;
            I_new = I_old + cfg_truth.Is(i) * (a*a');                  % rotor becomes body mass
            state(5:7) = I_new \ (I_old*state(5:7) + a*state(7+i));    % momentum-conserving jump
            state(7+i) = 0;
            cfg_truth.I = I_new;
            applied(j) = true;
        end
    end

    % state
    q     = state(1:4);
    omega = state(5:7);
    h_rw  = state(8:7+N);
    simlog.omega(:, k) = omega;
    simlog.t(1, k) = t;

    % magnets
    [r_I, ~] = orbit_circular(t, cfg);
    B_B = quat2dcm(q)' * mag_field_dipole(t, r_I, cfg);

    healthy = health_at(t, faults, N);
    health_changed = any(healthy ~= prev_healthy);
    prev_healthy = healthy;
    simlog.healthy(:, k) = healthy;

    % CHANGE: target is nadir (LVLH), which moves.
    [q_R, w_R, wdot_R] = ref_attitude(t, cfg);
    r = error_quat(q_R, q);
    err_angle = 2*acos(min(1, r(1)));
    err_rate  = omega - w_R;
    simlog.ang_err(1, k) = err_angle;

    prev_mode = mode;
    if norm(omega) > cfg.bdot.w_enter && ~strcmp(mode, 'slew') && ~strcmp(mode, 'fine')
        mode = 'detumble';
    elseif strcmp(mode, 'detumble') && norm(omega) > cfg.bdot.w_exit
        mode = 'detumble';
    elseif norm(err_rate) > 0.001 && ~strcmp(mode, 'slew') && ~strcmp(mode, 'fine')
        mode = 'despin_coarse';
    elseif err_angle > 0.08 && (~strcmp(mode, 'fine') || health_changed)
        mode = 'slew';
    else
        mode = 'fine';
    end

    replan = strcmp(mode, 'slew') && strcmp(prev_mode, 'slew') && health_changed;

    if strcmp(mode, 'slew') && (~strcmp(prev_mode, 'slew') || health_changed)
        % Eigenaxis planned toward the LVLH attitude at slew start.
        [eigenaxis, total_angle] = get_eigenaxis(q, q_R);
        I_eff   = eigenaxis' * I * eigenaxis;   % inertia for the torque limit
        Ie = I * eigenaxis;                     % CHANGE: |I*e| for the momentum limit
        omega_max = slew_budget(eigenaxis, cfg.I, cfg.W, healthy, h_rw, h_max);
        t_slew0 = t;                            % (|I*omega| along e is |I*e|*|omega|)
    end

    if strcmp(mode, 'despin_coarse')
        tau_cmd = despin_control(omega, Kd);
        simlog.mode(1, k) = 1;
    elseif strcmp(mode, 'slew')
        [omega_ref, omega_max] = slew_profile(t - t_slew0, eigenaxis, total_angle, ...
                                 I_eff, Ie, tau_max, omega_max);
        % Attitude term uses the CURRENT LVLH error (r). Using the target frozen
        % at slew start deadlocks: the slew converges to it, but LVLH keeps
        % moving, so the exit test (angle to current LVLH < 0.08) never passes.
        omega_cmd = omega_ref - (Kd \ Kp) * r(2:4);        % same law, written as a rate command
        nc = norm(omega_cmd);
        if nc > omega_max
            omega_cmd = omega_cmd * (omega_max / nc);      % scale magnitude, keep direction
        end
        tau_cmd = -Kd * (omega - omega_cmd);
        simlog.mode(1, k) = 2;
    elseif strcmp(mode, 'detumble')
       if isempty(B_prev)
           m_cmd = zeros(3,1);                     % first step: no derivative yet
       else
           Bdot  = (B_B - B_prev) / dt;
           m_cmd = -cfg.bdot.k * Bdot;
       end
       tau_cmd = zeros(3,1);                       % wheels idle during detumble
       simlog.mode(1, k) = 0;
    elseif strcmp(mode, 'fine')
        omega_rel = omega - quat2dcm(r)' * w_R;
        if ~isfield(cfg, 'ref') || strcmp(cfg.ref.type, 'lvlh')
            x_lqr   = [2*r(2:4); omega_rel];
            tau_cmd = -K_lqr * x_lqr;
        elseif any(strcmp(cfg.ref.type, {'track', 'acquire'}))
            C_BR    = quat2dcm(r)';                                   % reference axes -> body axes
            tau_ff  = I*(C_BR*wdot_R) + cross(omega, I*omega + cfg.W*h_rw);
            tau_cmd = -Kp*r(2:4) - Kd*omega_rel + tau_ff;
        else
            tau_cmd = -Kp * r(2:4) - Kd * omega_rel;     % inertial references
        end
        simlog.mode(1, k) = 3;
    end

    if ~strcmp(mode, 'detumble')
        frac = max(abs(h_rw) ./ h_max);
        if ~dumping && frac > cfg.dump.on,  dumping = true;  end
        if  dumping && frac < cfg.dump.off, dumping = false; end
    end
    
    if strcmp(mode, 'detumble')
        % m_cmd already set by the B-dot block above
    elseif dumping
        m_cmd = cfg.dump.k * cross(cfg.W * h_rw, B_B) / (B_B' * B_B);
    else
        m_cmd = zeros(3,1);
    end
    m_app   = mtq_limit(m_cmd, cfg.mtq.m_max);
    tau_mtq = cross(m_app, B_B);

    if dumping
        tau_wheels = tau_cmd - tau_mtq;     % wheels hold attitude while magnetorquers unload
    else
        tau_wheels = tau_cmd;               % detumble: wheels idle, B-dot acts on the body
    end
    u_w = allocate(tau_wheels, cfg.W, healthy, tau_max);

    simlog.tau_cmd(:, k) = tau_cmd;
    [u_app, sat] = wheel_model(u_w, h_rw, healthy, h_max, tau_max, dt);
    simlog.u_w(:, k)     = u_app;
    simlog.tau_del(:, k) = -cfg.W * u_app;
    simlog.sat(:, k)     = sat;
    simlog.replan(k)     = replan;
    simlog.h_w(:, k)     = h_rw;
    simlog.B_B(:, k)     = B_B;
    simlog.m_app(:, k)   = m_app;
    simlog.dumping(k)    = dumping;
    [s_I, r_AU] = sun_vector(t, cfg);
    nu  = shadow_cyl(r_I, s_I, cfg.Re);
    s_B = quat2dcm(q)' * s_I;
    simlog.q(:, k)       = q;
    simlog.q_ref(:, k) = q_R;
    simlog.tau_gg(:, k)  = gravity_gradient(t, q, cfg_truth);
    simlog.tau_srp(:, k) = srp_torque(q, s_I, r_AU, nu, cfg_truth);
    simlog.tau_mag(:, k) = cross(m_app, B_B);
    simlog.cos_sun(k)    = cfg.facets(1).n' * s_B;   % +1: Sun on the front, -1: on the back, 0: edge-on
    simlog.nu(k)         = nu;

    B_prev = B_B;

    state = rk4_step(t, state, u_app, m_app, cfg_truth, dt);

    [q_R_next, ~] = ref_attitude(t + dt, cfg); 
    euler_hist(:,k) = quat2euler(error_quat(q_R_next, state(1:4)));
end
end
