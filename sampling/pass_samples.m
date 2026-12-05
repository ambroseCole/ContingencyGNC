function S = pass_samples(p, cfg, dt)
%PASS_SAMPLES Reference attitude, rate and acceleration along one pass.
%   Under perfect tracking these depend only on the pass geometry, not on
%   the starting momentum, wheel health or allocation, so they are computed
%   once per pass and reused by every later step of the feasibility tool.
if isfield(cfg, 'ref') && strcmp(cfg.ref.type, 'track')
    cfg = prepare_ref(p.t_start, p.t_end, p.t_start, cfg);   % roll-convention table if needed
end
t = p.t_start : dt : p.t_end;
if t(end) < p.t_end                              % include the pass end exactly, without leaving
    if p.t_end - t(end) < dt / 2, t(end) = p.t_end; % a sliver of a step (finite differences
    else, t(end+1) = p.t_end; end                    % over it blow up)
end
K = numel(t);
S.t = t;  S.dt = dt;  S.pass = p;
S.q = zeros(4, K);  S.R_BI = zeros(3, 3, K);  S.w = zeros(3, K);  S.wdot = zeros(3, K);
for k = 1:K
    [q, w, wd] = ref_attitude(t(k), cfg);
    S.q(:, k)       = q;
    S.R_BI(:, :, k) = quat2dcm(q)';               % your quat2dcm gives R_IB
    S.w(:, k)       = w;
    S.wdot(:, k)    = wd;
end
end