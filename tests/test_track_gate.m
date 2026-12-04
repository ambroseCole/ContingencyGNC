function info = test_track_gate(cfg, test_spec)
%TEST_TRACK_GATE S1 gate: healthy wheels, start on the tracking reference,
%   normal-pointing error stays below cfg.ref.delta_max through one pass
P = find_passes(test_spec.t_search(1), test_spec.t_search(2), cfg);
[~, i] = min(abs([P.el_max] - test_spec.el_target));
p = P(i);

cfg.tspan   = (p.t_start - test_spec.lead) : cfg.dt : p.t_end;   % absolute time
cfg.mode0   = 'fine';
cfg.h_w0    = test_spec.h_w0;
cfg.dump.on = test_spec.dump_on;           % Inf = dumping off
cfg.ref.type      = 'track';
cfg.ref.rule      = 'bisector';
cfg.ref.h_fd      = 0.5;
cfg.ref.guard     = 1e-3;
cfg.ref.delta_max = deg2rad(0.1);
cfg = prepare_ref(cfg.tspan(1), cfg.tspan(end), p.t_start, cfg);
[q0, w0]    = ref_attitude(cfg.tspan(1), cfg);                    % body = reference
[~, simlog] = run_single(cfg, [], q0, w0);


in_pass = simlog.t >= p.t_start & simlog.t <= p.t_end;
idx = find(in_pass);
err = zeros(size(idx));
for k = 1:numel(idx)
    z_B = quat2dcm(simlog.q(:, idx(k)));      z_B = z_B(:, 3);    % body normal in ECI
    z_R = quat2dcm(simlog.q_ref(:, idx(k)));  z_R = z_R(:, 3);    % reference normal in ECI
    err(k) = acos(max(-1, min(1, z_B' * z_R)));
end
fill = max(abs(simlog.h_w(:, in_pass)), [], 2) / cfg.wheel_momentum_max;

info.track_pass = p;                 % the generated pass (times, el_max, sun_el)
info.err_max    = max(err);
info.err_rms    = sqrt(mean(err.^2));
info.fill_max   = max(fill);
info.pass       = info.err_max < cfg.ref.delta_max && info.fill_max < 1;
info.summary    = sprintf('el_max %.1f deg: err max %.3f deg, rms %.3f deg, peak fill %.0f%%', ...
                          rad2deg(p.el_max), rad2deg(info.err_max), ...
                          rad2deg(info.err_rms), 100*info.fill_max);
end