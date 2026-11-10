function info = test_mtq(cfg, test_spec)
%TEST_MTQ Magnetorquer actuator properties over random samples:
%   - applied torque m x B is perpendicular to B (no torque along the field)
%   - every rod stays within its dipole limit
%   - limiting keeps the commanded dipole direction (uniform scaling)
%
%   test_spec fields: n_samples, m_scale (A m^2; set above m_max to exercise
%   the limiter), tol
worst_perp = 0;  worst_over = -Inf;  worst_dir = 0;
for k = 1:test_spec.n_samples
    q = randn(4,1);  q = q / norm(q);
    t = rand() * 86400;
    [r_I, ~] = orbit_circular(t, cfg);
    B_B = quat2dcm(q)' * mag_field_dipole(t, r_I, cfg);

    m_cmd = test_spec.m_scale * randn(3,1);
    m = mtq_limit(m_cmd, cfg.mtq.m_max);
    tau = cross(m, B_B);

    worst_perp = max(worst_perp, abs(dot(tau, B_B)) / (norm(tau)*norm(B_B) + eps));
    worst_over = max(worst_over, max(abs(m) ./ cfg.mtq.m_max) - 1);
    worst_dir  = max(worst_dir, norm(cross(m/norm(m), m_cmd/norm(m_cmd))));
end

info.metrics.perp_cos = worst_perp;    % |cos| of angle between torque and B
info.metrics.over_lim = worst_over;    % <= 0 means every rod within its limit
info.metrics.dir_err  = worst_dir;     % sin of angle between applied and commanded dipole
info.pass = worst_perp < test_spec.tol && worst_over <= test_spec.tol && worst_dir < test_spec.tol;
info.summary = sprintf('torque.B %.1e, worst rod over limit %.1e, direction error %.1e (tol %.0e)', ...
                       worst_perp, worst_over, worst_dir, test_spec.tol);
end