function rho = atm_density(r_I, cfg)
%ATM_DENSITY Exponential atmosphere: rho = rho0 * exp(-(h - h0)/H).
%   One band (h0, rho0, H) chosen to bracket the orbit altitude. Values in
%   the configs are from Vallado's exponential model table (quoted from
%   memory -- verify against the table before citing). Solar activity can
%   change density by ~10x at these altitudes, so sweep cfg.drag.rho_scale.
h = norm(r_I) - cfg.Re;
rho = cfg.drag.rho_scale * cfg.drag.rho0 * exp(-(h - cfg.drag.h0) / cfg.drag.H);
end