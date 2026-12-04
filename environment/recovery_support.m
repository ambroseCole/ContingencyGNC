function Rs = recovery_support(p, cfg, opts)
%RECOVERY_SUPPORT Reachable momentum change before a pass, in the recovery hold.
%   Window: [p.t_start - T_max, p.t_start] (recovery ends at the pass start).
%   For each direction d (unit, inertial) and each horizon T, the support
%       h(d, T) = integral over [t_start - T, t_start] of sigma(d, t) dt
%   where sigma(d, t) = max over the rod limits of d . tau_mtq
%                     = sum_i m_max,i * | [R_BI (B_I x d)]_i |       (box limit)
%   is the farthest the magnetorquers can push momentum along d. Environmental
%   torques in the hold (gravity gradient, SRP, drag) act regardless; their
%   integral is a fixed drift, stored separately.
%
%   opts.T_max  s, longest horizon        opts.dt_rec  s, time step
%   opts.n_dir  number of directions (antipodal pairs on a Fibonacci sphere)
t  = (p.t_start - opts.T_max) : opts.dt_rec : p.t_start;
if t(end) < p.t_start, t(end+1) = p.t_start; end
K  = numel(t);
D  = fib_sphere(opts.n_dir);                       % 3 x Nd unit directions
Nd = size(D, 2);
mmax = cfg.mtq.m_max(:);

sig   = zeros(Nd, K);                              % sigma(d, t_k)
tau_I = zeros(3, K);                               % environmental torque, inertial
for k = 1:K
    q     = edge_on_ref(t(k), cfg);
    R_BI  = quat2dcm(q)';
    [r_I, v_I] = orbit_circular(t(k), cfg);
    B_I   = mag_field_dipole(t(k), r_I, cfg);
    C     = R_BI * cross(repmat(B_I, 1, Nd), D);   % 3 x Nd: c = R_BI (B_I x d), all d at once
    sig(:, k) = (mmax' * abs(C))';                 % sum_i m_max,i |c_i|
    [s_I, r_AU] = sun_vector(t(k), cfg);
    nu    = shadow_cyl(r_I, s_I, cfg.Re);
    tau_B = gravity_gradient(t(k), q, cfg) + srp_torque(q, s_I, r_AU, nu, cfg) ...
          + drag_torque(q, r_I, v_I, cfg);
    tau_I(:, k) = R_BI' * tau_B;
end

% Integrate backwards from the pass start: horizon T counts back from t_start
dtk   = diff(t);
inc_s = 0.5 * (sig(:, 1:end-1) + sig(:, 2:end)) .* dtk;     % Nd x (K-1), trapezoid
inc_e = 0.5 * (tau_I(:, 1:end-1) + tau_I(:, 2:end)) .* dtk;
Rs.T     = [0, cumsum(fliplr(dtk))];                        % horizons, ascending
Rs.h     = [zeros(Nd, 1), cumsum(fliplr(inc_s), 2)];        % Nd x K
Rs.drift = [zeros(3, 1), cumsum(fliplr(inc_e), 2)];         % 3 x K
Rs.dirs  = D;
Rs.t     = t;
Rs.t_end = p.t_start;
Rs.q_hold = edge_on_ref(p.t_start, cfg);                    % hold attitude at the pass start
Rs.opts  = opts;
end

function D = fib_sphere(n)
%FIB_SPHERE n nearly evenly spread unit vectors, in antipodal pairs (d and -d),
%   so the symmetric magnetorquer reach is sampled symmetrically.
m   = ceil(n / 2);
i   = (0:m-1) + 0.5;
phi = acos(1 - 2*i/m);
th  = pi * (1 + sqrt(5)) * i;
D   = [cos(th).*sin(phi); sin(th).*sin(phi); cos(phi)];
D   = [D, -D];
end