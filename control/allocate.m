function u_w = allocate(tau_cmd, W, healthy, tau_max)
N = size(W, 2);
tau_cmd = tau_cmd(:);
tau_max = tau_max(:);
healthy = logical(healthy);
u_w = zeros(N,1);
idx = healthy;
u_w(idx) = -pinv(W(:,idx)) * tau_cmd;       % minimum-norm
s = max(abs(u_w) ./ tau_max);                  % worst over-limit ratio
if s > 1
    u_w = u_w / s; % Uniform scaling preserves direction
end
end