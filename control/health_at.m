function healthy = health_at(t, faults, N)
%HEALTH_AT Health mask at time t. A wheel is unhealthy while f.t <= t < f.t_end
%   (t_end = Inf for permanent faults, so seized wheels never come back).
healthy = true(N, 1);
for k = 1:numel(faults)
    f = faults(k);
    if t >= f.t && t < f.t_end
        healthy(f.idx) = false;
    end
end
end