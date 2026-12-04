function [q_R, w_R, wdot_R] = track_ref(t, cfg)
h  = cfg.ref.h_fd;
Rm2 = track_frame(t - 2*h, cfg);  Rm = track_frame(t - h, cfg);
R0  = track_frame(t, cfg);
Rp  = track_frame(t + h, cfg);    Rp2 = track_frame(t + 2*h, cfg);
q_R    = dcm2quat(R0);
w_R    = frame_rate(Rm,  Rp,  h);     % rate at t
wm     = frame_rate(Rm2, R0,  h);     % rate at t - h
wp     = frame_rate(R0,  Rp2, h);     % rate at t + h
wdot_R = (wp - wm) / (2*h);
end

function w = frame_rate(Ra, Rb, h)         % Ra, Rb are 2h apart; w in reference axes
dR = Ra' * Rb;
w  = 0.5*[dR(3,2)-dR(2,3); dR(1,3)-dR(3,1); dR(2,1)-dR(1,2)] / (2*h);
end