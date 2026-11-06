function [omega_ref, omega_max] = slew_profile(t, eigenaxis, total_angle, I_axis, Ie, tau_max, h_max, h_stored)
%SLEW_PROFILE Bang-coast-bang rate reference along the eigenaxis.
%   t = time since slew start.
%   CHANGE: scalar momentum budget. The peak rate uses the momentum the wheels
%   have LEFT, not their full capacity:
%       omega_max = (h_max - |h_stored|) / I_mom,   I_mom = |I*e|
%   (I_axis = e'*I*e still sets the acceleration limit tau_max / I_axis.)
%   After despin the wheels hold the body's initial momentum, so assuming
%   empty wheels over-commanded the slew. If no budget is left, omega_max = 0
%   and the profile is zero (the PD attitude term still drives the slew, slowly).
omega_max = inf;
for i = 1:3
    if Ie(i) > 1e-12
        omega_max = min(omega_max, (h_max + h_stored(i)) / Ie(i));
    elseif Ie(i) < -1e-12
        omega_max = min(omega_max, (h_max - h_stored(i)) / (-Ie(i)));
    end
end
omega_max = max(omega_max, 0);
alpha_max = tau_max / I_axis;
t_accel = omega_max / alpha_max;
angle_accel = 0.5 * omega_max * t_accel;

if 2 * angle_accel >= total_angle
    omega_peak = sqrt(total_angle * alpha_max);
    t_accel    = omega_peak / alpha_max;
    t_coast    = 0;
else
    omega_peak = omega_max;
    angle_coast = total_angle - 2*angle_accel;
    t_coast     = angle_coast / omega_peak;
end

t_total = 2*t_accel + t_coast;

if t < 0
    omega_mag = 0;
elseif t < t_accel
    omega_mag = alpha_max * t;
elseif t < t_accel + t_coast
    omega_mag = omega_peak;
elseif t < t_total
    omega_mag = omega_peak - alpha_max*(t - t_accel - t_coast);
else
    omega_mag = 0;
end

omega_ref = omega_mag * eigenaxis;
end
