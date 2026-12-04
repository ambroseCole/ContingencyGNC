function T = nospin_table(t_a, t_b, t_ref, cfg, dt)
%NOSPIN_TABLE Roll convention with no spin about the normal ("minimal rotation").
%   Body x is carried along with the moving normal n(t) by the smallest rotation
%   that takes n_k to n_{k+1} at each step (parallel transport), so the frame
%   never rotates about n itself: w_z = 0 for the reference. At t_ref (the pass
%   start) x equals the plane-of-incidence x, so roll offsets keep their meaning
%   at the pass start; a constant offset (cfg.ref.roll_fun) is applied on top by
%   TRACK_FRAME, which commutes with the transport.
%   Returns T.t (1 x K) and T.X (3 x K, unit x vectors in ECI) on [t_a, t_b].
if nargin < 5, dt = 1; end
tf = t_ref : dt : t_b;  if tf(end) < t_b, tf(end+1) = t_b; end
tb = t_ref : -dt : t_a; if tb(end) > t_a, tb(end+1) = t_a; end
c  = cfg;  c.ref.roll_conv = 'incidence';
if isfield(c.ref, 'roll_fun'), c.ref = rmfield(c.ref, 'roll_fun'); end
R0 = track_frame(t_ref, c);                       % plane-of-incidence frame at t_ref
Xf = transport(tf, R0(:, 1), cfg);
Xb = transport(tb, R0(:, 1), cfg);
T.t = [fliplr(tb(2:end)), tf];
T.X = [fliplr(Xb(:, 2:end)), Xf];
end

function X = transport(t, x0, cfg)
X = zeros(3, numel(t));  X(:, 1) = x0;
[n_prev, ~] = track_direction(t(1), cfg);
for k = 2:numel(t)
    [n, ~] = track_direction(t(k), cfg);
    a = cross(n_prev, n);  s = norm(a);  c = n_prev' * n;
    x = X(:, k-1);
    if s > 1e-15                                   % minimal rotation n_prev -> n (Rodrigues)
        u = a / s;  th = atan2(s, c);
        x = x*cos(th) + cross(u, x)*sin(th) + u*(u'*x)*(1 - cos(th));
    end
    x = x - (x' * n) * n;  X(:, k) = x / norm(x);  % keep exactly perpendicular, unit
    n_prev = n;
end
end