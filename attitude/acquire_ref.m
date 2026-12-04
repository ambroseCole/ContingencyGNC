function [q_R, w_R, wdot_R] = acquire_ref(t, cfg)
%ACQUIRE_REF Hold -> acquisition slew -> tracking, as one smooth reference.
%   Pass start t0 = cfg.acq.t0, slew duration T_s = cfg.acq.T_s.
%     t <= t0 - T_s : hold (LVLH: normal toward Earth's centre)
%     t0 - T_s < t < t0 : blend   R = R_hold(t) * exp( s(tau) * phi(t) )
%                         phi(t) = log( R_hold(t)' * R_track(t) )
%                         s(tau) = 10 tau^3 - 15 tau^4 + 6 tau^5
%     t >= t0 : tracking reference (TRACK_FRAME)
%   s, ds, d2s are 0 at tau = 0 and (1, 0, 0) at tau = 1, so attitude, rate
%   and acceleration are continuous at both ends: the slew leaves the hold
%   with the hold's own rate and arrives exactly on the tracking reference.
%   Rates come from central differences of frames, as in TRACK_REF; the
%   stencil may straddle a junction because the blend is smooth there.
h   = cfg.ref.h_fd;
Rm2 = acquire_frame(t - 2*h, cfg);  Rm = acquire_frame(t - h, cfg);
R0  = acquire_frame(t, cfg);
Rp  = acquire_frame(t + h, cfg);    Rp2 = acquire_frame(t + 2*h, cfg);
q_R    = dcm2quat(R0);
w_R    = frame_rate(Rm,  Rp,  h);
wm     = frame_rate(Rm2, R0,  h);
wp     = frame_rate(R0,  Rp2, h);
wdot_R = (wp - wm) / (2*h);
end

function R = acquire_frame(t, cfg)
t0 = cfg.acq.t0;  Ts = cfg.acq.T_s;
if t >= t0
    R = track_frame(t, cfg);
    return
end
R_hold = quat2dcm(lvlh_ref(t, cfg));                 % R_IL: hold axes in ECI
if t <= t0 - Ts
    R = R_hold;
    return
end
tau = (t - (t0 - Ts)) / Ts;
s   = 10*tau^3 - 15*tau^4 + 6*tau^5;
phi = rot_log(R_hold' * track_frame(t, cfg));        % hold -> tracking, in hold axes
% Branch continuity: the same rotation can be written as phi or as the other
% way round, phi - 2*pi*phi/|phi|. Near 180 deg the shorter one can flip from
% sample to sample, which spikes the rates. Keep the representation closest to
% the reference branch cfg.acq.phi0 (set once per pass by ACQUIRE_SAMPLES;
% cfg.acq.dir = -1 there picks the long way round).
if isfield(cfg.acq, 'phi0') && norm(phi) > 1e-9
    alt = phi - 2*pi * phi / norm(phi);
    if norm(alt - cfg.acq.phi0) < norm(phi - cfg.acq.phi0), phi = alt; end
end
R   = R_hold * rot_exp(s * phi);
end

function w = frame_rate(Ra, Rb, h)                    % Ra, Rb 2h apart; w in frame axes
dR = Ra' * Rb;
w  = 0.5*[dR(3,2)-dR(2,3); dR(1,3)-dR(3,1); dR(2,1)-dR(1,2)] / (2*h);
end

function R = rot_exp(v)                               % Rodrigues: rotation vector -> matrix
a = norm(v);
if a < 1e-12, R = eye(3); return; end
k = v / a;  K = [0 -k(3) k(2); k(3) 0 -k(1); -k(2) k(1) 0];
R = eye(3) + sin(a)*K + (1 - cos(a))*(K*K);
end

function v = rot_log(R)                               % matrix -> rotation vector, angle in [0, pi]
c = max(-1, min(1, (trace(R) - 1) / 2));
a = acos(c);
if a < 1e-9
    v = zeros(3, 1);
elseif a < pi - 1e-3
    v = a / (2*sin(a)) * [R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)];
else                                                  % near 180 deg: axis from (R + I)/2
    B = (R + eye(3)) / 2;
    [~, i] = max(diag(B));
    k = B(:, i) / sqrt(B(i, i));
    v = a * k;                                        % sign resolved by the branch rule in acquire_frame
end
end