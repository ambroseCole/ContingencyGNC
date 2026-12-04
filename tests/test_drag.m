function info = test_drag(cfg, test_spec)
%TEST_DRAG Flat-facet drag model against analytic cases at t = 0 of cfg's orbit:
%   1. plate facing the flow:  F = -0.5*rho*v^2*Cd*A * v_hat
%   2. plate edge-on:          F = 0
%   3. symmetric box, CoP at CoM, random attitudes: tau = 0
%   4. offset plate facing the flow: tau = r x F
%   test_spec fields: n_samples, tol
[r_I, v_I] = orbit_circular(0, cfg);
v_rel = v_I - cross([0; 0; cfg.omega_earth], r_I);
vh = v_rel / norm(v_rel);
qdyn = 0.5 * atm_density(r_I, cfg) * norm(v_rel)^2;
A = 2.0;  Fref = qdyn * cfg.drag.Cd * A;

% Attitude with body z along the flow
x = cross(vh, [0; 0; 1]);  x = x / norm(x);
q_flow = dcm2quat([x, cross(vh, x), vh]);
plate = @(n, r) struct('n', n, 'A', A, 'r', r, 'rho_s', 0, 'rho_d', 0);
c = cfg;  err = zeros(1, 4);

% 1. facing the flow (normal along +z = flow direction, so n.v_hat = 1)
c.facets = plate([0; 0; 1], [0; 0; 0]);
[~, F] = drag_torque(q_flow, r_I, v_I, c);
err(1) = norm(F - (-Fref * [0; 0; 1])) / Fref;

% 2. edge-on
c.facets = plate([1; 0; 0], [0; 0; 0]);
[~, F] = drag_torque(q_flow, r_I, v_I, c);
err(2) = norm(F) / Fref;

% 3. symmetric box at random attitudes
b = [1 0 0; -1 0 0; 0 1 0; 0 -1 0; 0 0 1; 0 0 -1]';
for j = 1:6
    c.facets(j) = struct('n', b(:,j), 'A', 1, 'r', 0.5*b(:,j), 'rho_s', 0, 'rho_d', 0);
end
for k = 1:test_spec.n_samples
    q = randn(4,1);  q = q / norm(q);
    [tau, ~] = drag_torque(q, r_I, v_I, c);
    err(3) = max(err(3), norm(tau) / (qdyn * cfg.drag.Cd * 0.5));
end

% 4. offset plate facing the flow
r = [0.2; -0.1; 0.05];
c.facets = plate([0; 0; 1], r);
[tau, F] = drag_torque(q_flow, r_I, v_I, c);
err(4) = norm(tau - cross(r, F)) / (Fref * norm(r)) + norm(F - (-Fref*[0;0;1])) / Fref;

info.metrics.facing   = err(1);
info.metrics.edge_on  = err(2);
info.metrics.sym_box  = err(3);
info.metrics.offset   = err(4);
info.pass = all(err < test_spec.tol);
info.summary = sprintf('facing %.1e, edge-on %.1e, sym box %.1e, offset %.1e (tol %.0e)', err, test_spec.tol);
end