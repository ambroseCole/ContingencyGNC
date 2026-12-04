function T = twowheel_roll(S, cfg, healthy, H0, psi0, opts)
%TWOWHEEL_ROLL Roll trajectory that lets two surviving wheels track the normal.
%   Two wheels store momentum only in their plane; m (WHEEL_PAIR) is the body
%   axis they cannot reach. Exact tracking of the normal then needs, at every
%   instant,
%       m . I w_B = m . (R_BI H_I - W_f h_f0)                         (C)
%   and the roll psi about the normal is the one free variable that can meet it.
%
%   Frames. N = the no-spin frame along the sampled normal path: z_N = n(t),
%   x_N parallel-transported (no rotation about n). Its rate is w_N = n x n_dot,
%   transverse; in body terms that is the transverse part of S.w, so no extra
%   differentiation is needed. Body = N rolled by psi about n:
%       R_IB = R_IN Rz(psi),   w_B = Rz(psi)' w_N + psi_dot z
%   Any symmetric I (products of inertia allowed). Using m.Rz'v = (Rz m).v and
%   m.I Rz' w_N = (Rz I m).w_N, (C) reads
%       (m.I z) psi_dot = g(psi),
%       g(psi) = (Rz m).H_N - (Rz I m).w_N - c,   H_N = R_NI H_I,  c = m.W_f h_f0
%   and g(psi) = A cos(psi) + B sin(psi) + D (w_N has no z part).
%
%   Adjacent pair (m_z ~= 0, so m.I z is not small): an ODE for the roll rate,
%       psi_dot = g(psi) / (m.I z),   integrated from psi0 (the free choice).
%   Opposite pair (m_z = 0): m.I z = I_mz is zero for a diagonal I and small
%   with products of inertia. Then (C) is algebraic,
%       rho cos(psi - alpha) = I_mz psi_dot - D,   rho = |(A, B)|, alpha = atan2(B, A)
%       psi = alpha + s acos((I_mz psi_dot - D) / rho)
%   with s = +1 or -1 the branch (psi0 picks it: s = sign(psi0), psi0 = 0 -> +1).
%   With I_mz ~= 0 the psi_dot term is kept by fixed-point iteration (opts.n_iter,
%   default 3). No solution where rho < |I_mz psi_dot - D| (flagged as a gap).
%
%   Environment (decision Dec 2, coupled): H_I is integrated together with psi,
%       H_I_dot = R_IB(psi) tau_env_B(t, q(psi))
%   so SRP and drag see the actual two-wheel roll.
%   opts.tau_env  handle @(t, q, cfg) -> 3x1 body torque, N m (default
%                 @ENV_TORQUE_B: the same model ENV_MOMENTUM uses)
%   opts.env      'coupled' (default) or 'reference' (use S.dH_I, integrated
%                 along S's own roll; kept for comparison)
%   opts.h_f0     failed wheels' momenta (default zeros: stopped)
%   opts.n_iter   opposite pair with I_mz ~= 0: fixed-point rounds (default 3)
%
%   Inputs
%     S        samples (ACQUIRE_SAMPLES or PASS_SAMPLES): the normal path and its
%              rates. Only the normal is used; the roll in S's reference is
%              discarded. S.dH_I is needed only for opts.env = 'reference'.
%     healthy  4x1 logical mask with exactly two true
%     H0       3x1 system momentum at S.t(1), ECI, N m s (total, incl. stuck wheels)
%     psi0     adjacent: roll at S.t(1), rad (relative to x_N(1)); opposite: branch
%
%   Output T: t, psi, psi_dot, H_I (3xK), h (2xK surviving wheel momenta),
%   w_B (3xK), R_BI (3x3xK), resid (m . x_tilde: zero by construction, not a
%   check; see TEST_TWOWHEEL_ROLL), peak (max |h| / h_max), ok (peak <= 1 and a
%   solution at every sample), gap (opposite pair: samples with no solution),
%   P (WHEEL_PAIR), env.
if nargin < 5 || isempty(psi0), psi0 = 0; end
if nargin < 6, opts = struct(); end
if ~isfield(opts, 'env'), opts.env = 'coupled'; end
if ~isfield(opts, 'tau_env') || isempty(opts.tau_env), opts.tau_env = @env_torque_B; end
if ~isfield(opts, 'n_iter'), opts.n_iter = 3; end
P = wheel_pair(cfg, healthy);
W_f = cfg.W(:, ~logical(healthy(:)));
h_f0 = zeros(size(W_f, 2), 1);
if isfield(opts, 'h_f0') && ~isempty(opts.h_f0), h_f0 = opts.h_f0(:); end
I = cfg.I;
assert(norm(I - I', 'fro') < 1e-9 * norm(I, 'fro'), 'twowheel_roll: I must be symmetric');
Im = I * P.m;  Imz = Im(3);                        % m . I z
K = numel(S.t);  t = S.t;
coupled = strcmp(opts.env, 'coupled');
if ~coupled, assert(isfield(S, 'dH_I'), 'twowheel_roll: env = ''reference'' needs S.dH_I (ENV_MOMENTUM)'); end

% --- No-spin frame along the sampled normal, and w_N in N axes
R_IN = zeros(3, 3, K);  wN = zeros(3, K);
n1 = S.R_BI(3, :, 1)';
x  = S.R_BI(1, :, 1)';  x = x - (x' * n1) * n1;  x = x / norm(x);
for k = 1:K
    R_IB = S.R_BI(:, :, k)';  n = R_IB(:, 3);
    if k > 1                                       % minimal rotation n_{k-1} -> n_k
        x = rodrigues_min(R_IN(:, 3, k - 1), n) * x;
        x = x - (x' * n) * n;  x = x / norm(x);
    end
    R_IN(:, :, k) = [x, cross(n, x), n];
    wI = R_IB * [S.w(1:2, k); 0];                  % n x n_dot, inertial
    wN(:, k) = R_IN(:, :, k)' * wI;  wN(3, k) = 0;
end
cf = P.m' * W_f * h_f0;                            % m . W_f h_f0
Rz = @(a) [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
adj = strcmp(P.class, 'adjacent');
sgn = 1;  if psi0 < 0, sgn = -1; end

% g(psi) = (Rz m).H_N - (Rz I m).w_N - c  =  A cos + B sin + D
gfun  = @(a, RN, w, H) (Rz(a) * P.m)' * (RN' * H) - (Rz(a) * Im)' * w - cf;
f_adj = @(a, RN, w, H) gfun(a, RN, w, H) / Imz;
    function [a, gp] = psi_opp(RN, w, H, a_near, pd)
        HN = RN' * H;
        D  = P.m(3) * HN(3) - cf;                  % psi-independent part (w_N(3) = 0)
        A  = gfun(0, RN, w, H) - D;  B = gfun(pi/2, RN, w, H) - D;
        rho = hypot(A, B);  al = atan2(B, A);  rhs = Imz * pd - D;
        gp = rho < abs(rhs) || rho < 1e-12;
        if gp, a = al + (rhs < 0) * pi;            % closest attainable, flagged
        else,  a = al + sgn * acos(rhs / rho); end
        a = a + 2*pi * round((a_near - a) / (2*pi));   % continuous branch
    end
    function Hd = Hdot(tt, RN, a)
        RIB = RN * Rz(a);
        Hd = RIB * opts.tau_env(tt, dcm2quat(RIB), cfg);
    end

% --- Integrate psi and H_I (RK4; frame and w_N interpolated within each step)
pdv = zeros(1, K);                                 % opposite: psi_dot estimate
n_pass = 1;  if ~adj && abs(Imz) > 0, n_pass = 1 + opts.n_iter; end
for it = 1:n_pass
psi = zeros(1, K);  HI = zeros(3, K);  gap = false(1, K);
HI(:, 1) = H0;
if adj, psi(1) = psi0;
else,   [psi(1), gap(1)] = psi_opp(R_IN(:, :, 1), wN(:, 1), H0, 0, pdv(1)); end
if ~coupled
    for k = 1:K, HI(:, k) = H0 + S.dH_I(:, k); end
end
for k = 1:K - 1
    pd2 = pdv(k + 1);  pdm = 0.5 * (pdv(k) + pd2);
    h  = t(k + 1) - t(k);  tm = t(k) + h/2;
    R1 = R_IN(:, :, k);  R2 = R_IN(:, :, k + 1);  Rm = rot_mid(R1, R2);
    w1 = wN(:, k);  w2 = wN(:, k + 1);  wm = 0.5 * (w1 + w2);
    if ~coupled
        H1 = HI(:, k);  H2 = HI(:, k + 1);  Hm = 0.5 * (H1 + H2);
        if adj
            k1 = f_adj(psi(k),          R1, w1, H1);
            k2 = f_adj(psi(k) + h/2*k1, Rm, wm, Hm);
            k3 = f_adj(psi(k) + h/2*k2, Rm, wm, Hm);
            k4 = f_adj(psi(k) + h*k3,   R2, w2, H2);
            psi(k + 1) = psi(k) + h/6 * (k1 + 2*k2 + 2*k3 + k4);
        else
            [psi(k + 1), gap(k + 1)] = psi_opp(R2, w2, H2, psi(k), pd2);
        end
        continue
    end
    if adj                                          % state [psi; H_I]
        a = psi(k);  H = HI(:, k);
        p1 = f_adj(a, R1, w1, H);                       q1 = Hdot(t(k), R1, a);
        a2 = a + h/2*p1;  H2s = H + h/2*q1;
        p2 = f_adj(a2, Rm, wm, H2s);                    q2 = Hdot(tm, Rm, a2);
        a3 = a + h/2*p2;  H3s = H + h/2*q2;
        p3 = f_adj(a3, Rm, wm, H3s);                    q3 = Hdot(tm, Rm, a3);
        a4 = a + h*p3;    H4s = H + h*q3;
        p4 = f_adj(a4, R2, w2, H4s);                    q4 = Hdot(t(k + 1), R2, a4);
        psi(k + 1)   = a + h/6 * (p1 + 2*p2 + 2*p3 + p4);
        HI(:, k + 1) = H + h/6 * (q1 + 2*q2 + 2*q3 + q4);
    else                                            % state H_I; psi algebraic in it
        H = HI(:, k);  a = psi(k);
        q1 = Hdot(t(k), R1, a);
        H2s = H + h/2*q1;  a2 = psi_opp(Rm, wm, H2s, a, pdm);  q2 = Hdot(tm, Rm, a2);
        H3s = H + h/2*q2;  a3 = psi_opp(Rm, wm, H3s, a, pdm);  q3 = Hdot(tm, Rm, a3);
        H4s = H + h*q3;    a4 = psi_opp(R2, w2, H4s, a, pd2);  q4 = Hdot(t(k + 1), R2, a4);
        HI(:, k + 1) = H + h/6 * (q1 + 2*q2 + 2*q3 + q4);
        [psi(k + 1), gap(k + 1)] = psi_opp(R2, w2, HI(:, k + 1), a, pd2);
    end
end
if ~adj, pdv = gradient(psi, t);  pdv(~isfinite(pdv)) = 0; end
end

% --- Roll rate
if adj
    psid = zeros(1, K);
    for k = 1:K, psid(k) = f_adj(psi(k), R_IN(:, :, k), wN(:, k), HI(:, k)); end
else
    psid = gradient(psi, t);
    psid(gap) = NaN;
end

% --- Body rates, surviving wheel momenta
hw = NaN(2, K);  wB = NaN(3, K);  R_BI = NaN(3, 3, K);  resid = NaN(1, K);
Ap = pinv(P.A);
for k = 1:K
    Rk = R_IN(:, :, k) * Rz(psi(k));               % R_IB
    R_BI(:, :, k) = Rk';
    wB(:, k) = Rz(psi(k))' * wN(:, k) + [0; 0; psid(k)];
    if gap(k), continue; end
    xt = Rk' * HI(:, k) - I * wB(:, k) - W_f * h_f0;
    resid(k) = P.m' * xt;
    hw(:, k) = Ap * xt;
end
T.t = t;  T.psi = psi;  T.psi_dot = psid;  T.H_I = HI;  T.h = hw;  T.w_B = wB;
T.R_BI = R_BI;  T.resid = resid;  T.gap = gap;  T.P = P;  T.env = opts.env;
T.peak = max(abs(hw(:))) / cfg.wheel_momentum_max;
T.ok = ~any(gap) && T.peak <= 1;
end

function R = rodrigues_min(a, b)
%RODRIGUES_MIN Smallest rotation taking unit vector a to unit vector b.
ax = cross(a, b);  s = norm(ax);  c = a' * b;
if s < 1e-15, R = eye(3); return; end
ax = ax / s;  K = [0 -ax(3) ax(2); ax(3) 0 -ax(1); -ax(2) ax(1) 0];
R = eye(3) + s * K + (1 - c) * (K * K);
end

function Rm = rot_mid(R1, R2)
%ROT_MID Rotation halfway between R1 and R2 (geodesic midpoint).
D = R1' * R2;
th = acos(max(-1, min(1, (trace(D) - 1) / 2)));
if th < 1e-12, Rm = R1; return; end
ax = [D(3, 2) - D(2, 3); D(1, 3) - D(3, 1); D(2, 1) - D(1, 2)] / (2 * sin(th));
K = [0 -ax(3) ax(2); ax(3) 0 -ax(1); -ax(2) ax(1) 0];
Rm = R1 * (eye(3) + sin(th/2) * K + (1 - cos(th/2)) * (K * K));
end