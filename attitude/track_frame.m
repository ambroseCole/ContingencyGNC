function R = track_frame(t, cfg)
%TRACK_FRAME Tracking reference frame R_IR (columns = reference axes in ECI).
%   Body +z = the normal from TRACK_DIRECTION. Roll convention for body x:
%     cfg.ref.roll_conv = 'nospin' (default): no spin about the normal, from the
%                         table in cfg.ref.nospin (NOSPIN_TABLE)
%     cfg.ref.roll_conv = 'incidence': x in the plane of n and the Sun
%     cfg.ref.roll_conv = 'orbitnormal': x = orbit normal projected onto the mirror
%                         plane (Viale et al. 2023, ASR 72, Eqs. 28a-b)
%   A constant offset cfg.ref.roll_fun is applied on top of either.
%   TRACK_REF should call this file (delete its local copy of track_frame).
[n, d] = track_direction(t, cfg);
conv = 'nospin';
if isfield(cfg.ref, 'roll_conv'), conv = cfg.ref.roll_conv; end
if strcmp(conv, 'nospin')
    assert(isfield(cfg.ref, 'nospin'), ['track_frame: roll_conv = ''nospin'' needs cfg.ref.nospin ' ...
           '(build it with NOSPIN_TABLE over the window, e.g. via ACQUIRE_SAMPLES or PREPARE_REF)']);
    T  = cfg.ref.nospin;
    x0 = interp1(T.t', T.X', t, 'spline')';
    x0 = x0 - (x0' * n) * n;
elseif strcmp(conv, 'orbitnormal')
    [r, v] = orbit_circular(t, cfg);
    h  = cross(r, v) / norm(cross(r, v));
    x0 = h - (h' * n) * n;                     % y = n x h / |n x h|, x = y x n
else
    x0 = d - (d' * n) * n;                     % x in the plane of n and the Sun
    if norm(x0) < cfg.ref.guard
        k = [0; 0; 1];  if abs(n' * k) > 0.9, k = [1; 0; 0]; end
        x0 = k - (k' * n) * n;
    end
end
x0 = x0 / norm(x0);
y0 = cross(n, x0);
psi = 0;
if isfield(cfg.ref, 'roll_fun'), psi = cfg.ref.roll_fun(t); end
x = cos(psi)*x0 + sin(psi)*y0;
R = [x, cross(n, x), n];
end
