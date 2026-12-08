function P = wheel_pair(cfg, healthy)
%WHEEL_PAIR Geometry of a two-wheel state (two of the four wheels healthy).
%   P.idx    indices of the two surviving wheels
%   P.A      3x2 surviving wheel axes (body frame), columns a_i, a_j
%   P.m      unit body axis normal to their plane: the axis the wheels cannot
%            store momentum along. Sign fixed so that m_z >= 0 (and m_y >= 0,
%            then m_x >= 0, if m lies in the mirror plane), so results do not
%            depend on wheel order.
%   P.mz     m . z_B (the normal component): 0.71 for an adjacent pair,
%            0 for an opposite pair (mirror_rw250, unit wheel axes)
%   P.class  'adjacent' (roll rate set by an ODE) or 'opposite' (roll angle
%            set by an algebraic condition), by |mz| > tol
healthy = logical(healthy(:));
assert(nnz(healthy) == 2, 'wheel_pair: exactly two wheels must be healthy');
P.idx = find(healthy)';
P.A   = cfg.W(:, P.idx);
m = cross(P.A(:, 1), P.A(:, 2));  m = m / norm(m);
s = [m(3), m(2), m(1)];  k = find(abs(s) > 1e-12, 1);
if s(k) < 0, m = -m; end
P.m  = m;
P.mz = m(3);
if abs(P.mz) > 1e-6, P.class = 'adjacent'; else, P.class = 'opposite'; end
end