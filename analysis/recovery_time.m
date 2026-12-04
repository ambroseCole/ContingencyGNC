function out = recovery_time(H0, C, Rs, cfg, healthy, h_f0)
%RECOVERY_TIME Shortest recovery time T* from starting momentum H0 into an
%   extended pass domain D (hold -> slew -> pass, from ACQUIRE_SAMPLES), using
%   the magnetorquer reach and hold drift from RECOVERY_SUPPORT.
%
%   For a horizon T (column k of Rs), the momentum at the slew start is
%       H_end = H0 + drift_k + dH,   with dH in the reachable set A_T:
%       d_j' * dH <= h_j(T)   for every sampled direction d_j
%   T is long enough when some such dH puts H_end in D. D's first sample is
%   the hold itself, so "H_end can be stored in the wheels in the hold" is
%   already part of D; no separate holdability rows are needed.
%   One LP per horizon:
%       min s  over (dH, s)
%       s.t.   d_j' dH                 <= h_j(T)
%              A_i dH - s ||A_i||       <= b_i - A_i (H0 + drift_k)
%   s* is the signed distance of the best reachable endpoint from D's boundary
%   (<= 0: inside, by depth -s*). T* is the first horizon with s* <= 0, found
%   by bisection (assumes feasibility does not switch back off at longer
%   horizons; checked in out.monotone_check).
%   out.holdable0: can the wheels hold H0 in the hold when recovery begins
%   (at t_end - T*)? Holdability along the recovery path is not checked.
%   h_f0: failed wheels' stuck momenta (default zeros), as used to build C.
if nargin < 6 || isempty(h_f0), h_f0 = zeros(nnz(~healthy), 1); end
K   = numel(Rs.T);
rn  = sqrt(sum(C.A.^2, 2));
out.H0 = H0;

g = @(k) lp_gap(k, H0, C, Rs, rn);                 % returns [s*, dH]
[s1, dH1] = g(1);
[sK, dHK] = g(K);
out.s_Tmax = sK;                                    % best signed distance at the longest horizon
out.monotone_check = NaN;
if s1 <= 0
    out.Tstar = 0;  out.k = 1;  out.dH = dH1;  out.monotone_check = true;
elseif sK > 0
    out.Tstar = Inf;  out.k = Inf;  out.dH = dHK;
else
    lo = 1;  hi = K;  dH = dHK;                     % g(lo) > 0, g(hi) <= 0
    while hi - lo > 1
        mid = floor((lo + hi) / 2);
        [sm, dHm] = g(mid);
        if sm <= 0, hi = mid;  dH = dHm; else, lo = mid; end
    end
    out.Tstar = Rs.T(hi);  out.k = hi;  out.dH = dH;
    ks = unique(round(linspace(hi, K, 5)));         % spot-check the bisection assumption
    out.monotone_check = all(arrayfun(@(k) g(k) <= 0, ks));
end

% Can the wheels hold H0 in the hold when recovery begins?
if isfinite(out.Tstar)
    t0r = Rs.t_end - out.Tstar;
    [q, w] = lvlh_ref(t0r, cfg);                    % hold attitude and rate (body = LVLH)
    W_h = cfg.W(:, healthy);  W_f = cfg.W(:, ~healthy);
    x   = quat2dcm(q)' * H0 - cfg.I * w - W_f * h_f0;
    out.holdable0 = all(abs(pinv(W_h) * x) <= cfg.wheel_momentum_max);
else
    out.holdable0 = NaN;
end
end

function [s, dH] = lp_gap(k, H0, C, Rs, rn)
Hk  = H0 + Rs.drift(:, k);
D   = Rs.dirs;
nD  = size(D, 2);
A_lp = [D',   zeros(nD, 1);                         % reachable in time T
        C.A,  -rn];                                 % in D, with signed distance s
b_lp = [Rs.h(:, k);
        C.b - C.A * Hk];
[z, ok] = solve_lp([0; 0; 0; 1], A_lp, b_lp);
if ok, s = z(4);  dH = z(1:3); else, s = Inf;  dH = nan(3, 1); end
end

function [z, ok] = solve_lp(f, A, b)
%SOLVE_LP linprog if available (Optimization Toolbox), otherwise Octave's glpk.
if exist('linprog', 'file')
    opts = optimoptions('linprog', 'Display', 'off');
    [z, ~, flag] = linprog(f, A, b, [], [], [], [], opts);
    ok = flag == 1;
else
    [z, ~, err, extra] = glpk(f, A, b, -Inf(size(f)), [], repmat('U', size(b)), repmat('C', size(f)), 1);
    ok = err == 0 && extra.status == 5;
end
end