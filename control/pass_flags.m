function [ok, el, sun_el] = pass_flags(t, cfg)
[r, ~] = orbit_circular(t, cfg);
rT     = target_eci(t, cfg);
[s, ~] = sun_vector(t, cfg);
up     = rT / norm(rT);
rho    = r - rT;
el     = asin(up' * rho / norm(rho));                 % satellite elevation at target
sun_el = asin(up' * s);                               % Sun elevation at target
shadow = (r'*s < 0) && (norm(r - (r'*s)*s) < cfg.Re); % or call your shadow function
ok = el >= cfg.pass.el_min && sun_el <= cfg.pass.sun_el_max && ~shadow;
end