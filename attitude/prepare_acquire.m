function cfg = prepare_acquire(p, cfg)
%PREPARE_ACQUIRE Set up the acquisition reference (hold -> slew -> pass) for one pass.
%   Used both by ACQUIRE_SAMPLES (open loop) and before RUN_SINGLE (closed loop),
%   so both see exactly the same reference:
%     cfg.ref.type = 'acquire', cfg.acq.t0 = pass start
%     the no-spin roll table over the slew and the pass (PREPARE_REF)
%     the slew's rotation branch cfg.acq.phi0 (short way, or long way if cfg.acq.dir = -1)
if ~isfield(cfg, 'acq') || ~isfield(cfg.acq, 'T_s'), cfg.acq.T_s = 1800; end
if ~isfield(cfg.acq, 'dir'), cfg.acq.dir = 1; end
cfg.ref.type = 'acquire';
cfg.acq.t0   = p.t_start;
if isfield(cfg.acq, 'phi0'), cfg.acq = rmfield(cfg.acq, 'phi0'); end
cfg = prepare_ref(p.t_start - cfg.acq.T_s, p.t_end, p.t_start, cfg);
Rh = quat2dcm(lvlh_ref(p.t_start, cfg));
R  = Rh' * track_frame(p.t_start, cfg);
c  = max(-1, min(1, (trace(R) - 1) / 2));
a  = acos(c);
if a < 1e-9
    phi0 = zeros(3, 1);
elseif a < pi - 1e-3
    phi0 = a / (2*sin(a)) * [R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)];
else
    B = (R + eye(3)) / 2;  [~, i] = max(diag(B));
    phi0 = a * B(:, i) / sqrt(B(i, i));
end
if cfg.acq.dir < 0 && norm(phi0) > 1e-9, phi0 = phi0 - 2*pi * phi0 / norm(phi0); end
cfg.acq.phi0 = phi0;
end