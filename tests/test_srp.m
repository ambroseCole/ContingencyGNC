function info = test_srp(cfg, test_spec)
%TEST_SRP Flat-facet SRP model against analytic cases (body = inertial, 1 AU, sunlit):
%   1. perfect mirror at normal incidence:  F = -2*P*A*n
%   2. black plate at random incidence:      F = -P*A*cos(th)*s
%   3. symmetric box, CoP at CoM:            tau = 0 at random Sun directions
%   4. perfect mirror offset ALONG its normal: tau = 0 at random Sun angles
%   5. black plate offset along its normal:  tau = r x (-P*A*cos(th)*s), nonzero
%   6. fully diffuse plate, normal incidence: F = -(5/3)*P*A*n
%   test_spec fields: n_samples, tol
P = cfg.srp.P0;  q = [1; 0; 0; 0];  n = [0; 0; 1];  A = 2.0;
plate = @(rho_s, rho_d, r) struct('n', n, 'A', A, 'r', r, 'rho_s', rho_s, 'rho_d', rho_d);
err = zeros(1, 6);

% 1. mirror, normal incidence
c = cfg;  c.facets = plate(1, 0, [0; 0; 0]);
[~, F] = srp_torque(q, n, 1, 1, c);
err(1) = norm(F - (-2*P*A*n)) / (2*P*A);

% 6. fully diffuse plate, normal incidence: (1 - 0)*s + 2*(0 + 1/3)*n = (5/3)*n
c.facets = plate(0, 1, [0; 0; 0]);
[~, F] = srp_torque(q, n, 1, 1, c);
err(6) = norm(F - (-(5/3)*P*A*n)) / (P*A);

for k = 1:test_spec.n_samples
    s = randn(3,1);  s = s / norm(s);
    if s(3) < 0.05, s(3) = abs(s(3)) + 0.05; s = s / norm(s); end   % keep the front lit
    cth = n' * s;

    % 2. black plate
    c.facets = plate(0, 0, [0; 0; 0]);
    [~, F] = srp_torque(q, s, 1, 1, c);
    err(2) = max(err(2), norm(F - (-P*A*cth*s)) / (P*A));

    % 3. symmetric box with CoP at CoM (any optics): torques cancel
    b = [1 0 0; -1 0 0; 0 1 0; 0 -1 0; 0 0 1; 0 0 -1]';
    for j = 1:6
        c.facets(j) = struct('n', b(:,j), 'A', 1, 'r', 0.5*b(:,j), 'rho_s', 0.6, 'rho_d', 0.2);
    end
    [tau, ~] = srp_torque(q, s, 1, 1, c);
    err(3) = max(err(3), norm(tau) / (P*1*0.5));
    c.facets = c.facets(1);

    % 4. perfect mirror offset along its normal: force parallel to r
    r = [0; 0; 0.3];
    c.facets = plate(1, 0, r);
    [tau, ~] = srp_torque(q, s, 1, 1, c);
    err(4) = max(err(4), norm(tau) / (P*A*norm(r)));

    % 5. black plate offset along its normal: tau = r x F, nonzero off-normal
    c.facets = plate(0, 0, r);
    [tau, ~] = srp_torque(q, s, 1, 1, c);
    tau_exp = cross(r, -P*A*cth*s);
    err(5) = max(err(5), norm(tau - tau_exp) / (P*A*norm(r)));
end

info.metrics.mirror_normal = err(1);
info.metrics.black_plate   = err(2);
info.metrics.sym_box       = err(3);
info.metrics.mirror_offset = err(4);
info.metrics.black_offset  = err(5);
info.metrics.diffuse       = err(6);
info.pass = all(err < test_spec.tol);
info.summary = sprintf('mirror %.1e, black %.1e, sym box %.1e, mirror offset %.1e, black offset %.1e, diffuse %.1e (tol %.0e)', ...
                       err, test_spec.tol);
end