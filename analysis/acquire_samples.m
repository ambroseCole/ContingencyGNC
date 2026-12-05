function S = acquire_samples(p, cfg, dt, dt_slew)
%ACQUIRE_SAMPLES Samples of the extended reference: hold -> slew -> pass.
%   Samples the acquisition reference (ACQUIRE_REF, set up by PREPARE_ACQUIRE)
%   on [p.t_start - T_s, p.t_end]: every dt_slew seconds during the slew
%   (default 10 s) and every dt seconds during the pass. The slew is smooth on a
%   scale of minutes, so a coarser step there loses nothing (sampling error is
%   second order at the binding sample) and keeps the domain rows manageable.
%   H0 is the system momentum at the slew start, while still in the hold.
%   S.k_pass = first sample of the pass itself; S.acq = the setup used.
if nargin < 4 || isempty(dt_slew), dt_slew = 10; end
cfg = prepare_acquire(p, cfg);
ts = p.t_start - cfg.acq.T_s;
t_slew = ts : dt_slew : p.t_start;
t_slew = t_slew(t_slew < p.t_start);
t_pass = p.t_start : dt : p.t_end;
if t_pass(end) < p.t_end                          % include the pass end exactly, without leaving
    if p.t_end - t_pass(end) < dt / 2, t_pass(end) = p.t_end;   % a sliver of a step (finite
    else, t_pass(end+1) = p.t_end; end              % differences over it blow up)
end
t = [t_slew, t_pass];
K = numel(t);
S.t = t;  S.dt = dt;  S.dt_slew = dt_slew;  S.pass = p;
S.q = zeros(4, K);  S.R_BI = zeros(3, 3, K);  S.w = zeros(3, K);  S.wdot = zeros(3, K);
for k = 1:K
    [q, w, wd] = ref_attitude(t(k), cfg);
    S.q(:, k)       = q;
    S.R_BI(:, :, k) = quat2dcm(q)';
    S.w(:, k)       = w;
    S.wdot(:, k)    = wd;
end
S.k_pass = numel(t_slew) + 1;
S.T_s    = cfg.acq.T_s;
S.acq    = cfg.acq;
end