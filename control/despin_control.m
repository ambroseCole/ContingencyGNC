function u = despin_control(omega, h_rw, I, tau_max, h_max, Kd) %#ok<INUSL>
%DESPIN_CONTROL Rate damping with a wheel-headroom cutoff. Unchanged.
%   (Its headroom check is now meaningful in every mode, because h_rw has the
%   correct sign everywhere -- see run_single.)
u = -Kd * omega;
for i = 1:3
    h_headroom = h_max - abs(h_rw(i));
    if h_headroom < 0.0005
        u(i) = 0;
    end
end
u = max(min(u, tau_max), -tau_max);
end
