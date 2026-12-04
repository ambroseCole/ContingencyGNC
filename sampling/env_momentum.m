function S = env_momentum(S, cfg)
%ENV_MOMENTUM Environmental angular momentum gained along a pass.
%   Gravity gradient and SRP evaluated along the reference attitude (perfect
%   tracking), rotated to inertial axes and integrated from the pass start.
%   Independent of starting momentum, wheel health and allocation.
%   Magnetorquers are a control input, not environment, so they are excluded.
K = numel(S.t);
S.tau_env_B = zeros(3, K);
tau_I = zeros(3, K);
for k = 1:K
    tau_B = env_torque_B(S.t(k), S.q(:, k), cfg);
    S.tau_env_B(:, k) = tau_B;
    tau_I(:, k)       = S.R_BI(:, :, k)' * tau_B;      % body -> inertial
end
% Trapezoidal integration; uses the actual steps (the last one may be short)
dt_k   = diff(S.t);
incr   = 0.5 * (tau_I(:, 1:end-1) + tau_I(:, 2:end)) .* dt_k;
S.dH_I = [zeros(3, 1), cumsum(incr, 2)];
end