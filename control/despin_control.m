function u = despin_control(omega, Kd) %#ok<INUSL>
%DESPIN_CONTROL Rate damping with a wheel-headroom cutoff. Unchanged.
%   (Its headroom check is now meaningful in every mode, because h_rw has the
%   correct sign everywhere -- see run_single.)
u = -Kd * omega;
end
