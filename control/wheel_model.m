function [u_app, sat] = wheel_model(u_w, h_w, healthy, h_max, tau_max, dt)
u_w(~healthy) = 0;
u_w = clip(u_w, -tau_max, tau_max);
u_lo = (-h_max - h_w) / dt;
u_hi = (h_max - h_w) / dt;
u_app = clip(u_w, u_lo, u_hi);
sat = (u_app ~= u_w);
end