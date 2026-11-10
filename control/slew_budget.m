function omega_max = slew_budget(e, I, W, healthy, h0, h_max)
b = zeros(size(W, 2), 1);
for idx = 1:size(W, 2)
    b(idx) = pinv(W(:,idx)) * (I*e);
end
    omega_max = inf;
    for i = 1:size(W, 2)
        if healthy(i)
            if b(i) >  eps
                omega_max = min(omega_max, (h_max + h0(i)) / b(i));
            end
            if b(i) < -eps
                omega_max = min(omega_max, (h_max - h0(i)) / (-b(i)));
            end
        end
    end
    omega_max = max(omega_max, 0);
end