function info = test_unloading(cfg, test_spec)
%TEST_UNLOADING Closed loop: start at nadir with momentum stored in the wheels
%   and check that hysteresis dumping turns on, unloads the wheels, and does
%   not disturb pointing (magnetorquer feedforward working).
%
%   Needs run_single to read an initial wheel momentum from cfg.h_w0
%   (default zeros) and to log simlog.h_w, simlog.dumping, simlog.ang_err.
%
%   test_spec fields:
%     h_body0      3x1 stored momentum in body axes [N m s]. Converted to wheel
%                  momenta with the minimum-norm pseudo-inverse, so none of it
%                  sits in the wheel null space (which magnetorquers can't see).
%     t_final      run length [s]
%     max_ratio    pass if |W h_w| at the end < max_ratio * |W h_w| at start
%     max_err_deg  pass if pointing error never exceeds this [deg]
cfg.tspan  = 0:cfg.dt:test_spec.t_final;
cfg.faults = struct('t', {}, 't_end', {}, 'idx', {}, 'type', {});
cfg.h_w0   = pinv(cfg.W) * test_spec.h_body0;

% Start exactly at nadir, rotating with LVLH
[q0, w_L] = lvlh_ref(0, cfg);
omega0 = w_L;                                     % body = LVLH, so the rates match

K_lqr = design_lqr(cfg);
[~, simlog] = run_single(cfg, K_lqr, q0, omega0);

h0    = norm(cfg.W * cfg.h_w0);
h_end = norm(cfg.W * simlog.h_w(:, end));
i_on  = find(simlog.dumping, 1, 'first');

info.metrics.h_start     = h0;
info.metrics.h_end       = h_end;
info.metrics.ratio       = h_end / h0;
if isempty(i_on)
    info.metrics.t_dump_on = NaN;
else
    info.metrics.t_dump_on = simlog.t(i_on);
end
info.metrics.max_err_deg = rad2deg(max(simlog.ang_err));
info.pass = ~isempty(i_on) && info.metrics.ratio < test_spec.max_ratio && ...
            info.metrics.max_err_deg < test_spec.max_err_deg;
info.summary = sprintf(['dumping on at %.0f s; |W h_w| %.2e -> %.2e (ratio %.2f, limit %.2f); ' ...
                        'max pointing error %.4f deg (limit %.3f)'], ...
                       info.metrics.t_dump_on, h0, h_end, info.metrics.ratio, test_spec.max_ratio, ...
                       info.metrics.max_err_deg, test_spec.max_err_deg);
end