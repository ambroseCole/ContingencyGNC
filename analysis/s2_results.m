function R = s2_results(cfg, opts)
%S2_RESULTS Compute the data for the first S2 figures (F1-F5) and save it.
%   Health states: all wheels healthy, then each single wheel lost (no-torque,
%   stuck at zero momentum). Allocation: min-norm (what the controller does);
%   null-space only for the all-healthy case, since with 3 wheels the two are
%   identical. Plotting is separate (s2_plots), so figures can be restyled
%   without recomputing.
%
%   opts.t_search   [t0 t1] s, window searched for passes
%   opts.el_target  rad, F1-F3 and F5 use the pass closest to this max elevation
%   opts.dt_ol      s, open-loop sample step
%   opts.grid_n     points per side of the F2 slice grid
%   opts.psi_deg    roll offsets for F5, deg
%   opts.save_file  optional .mat file name
N    = size(cfg.W, 2);
tic;

%% Health states
R.states = {true(N, 1)};  R.labels = {'All healthy'};
for i = 1:N
    h = true(N, 1);  h(i) = false;
    R.states{end+1} = h;  R.labels{end+1} = sprintf('Wheel %d lost', i);
end
ns = numel(R.states);

%% Passes, and the one studied in F1-F3 and F5
P = find_passes(opts.t_search(1), opts.t_search(2), cfg);
[~, ip] = min(abs([P.el_max] - opts.el_target));
p = P(ip);
R.P = P;  R.ip = ip;
R.hmax = cfg.wheel_momentum_max;
fprintf('s2_results: %d passes found; studying pass %d (el_max %.1f deg)\n', ...
        numel(P), ip, rad2deg(p.el_max));

S = env_momentum(pass_samples(p, cfg, opts.dt_ol), cfg);
R.S = S;
K = numel(S.t);

%% F3 data: domain and metrics for every health state
for s = 1:ns
    R.C_mn{s} = domain_constraints(S, cfg, R.states{s}, 'minnorm');
    R.M_mn{s} = domain_metrics(R.C_mn{s}, S, cfg);
end
R.C_ns = domain_constraints(S, cfg, R.states{1}, 'nullspace');
R.M_ns = domain_metrics(R.C_ns, S, cfg);

%% F1 data: pass anatomy, starting with empty wheels
R.f1.t  = S.t - S.t(1);
R.f1.el = zeros(1, K);
for k = 1:K, [~, R.f1.el(k)] = pass_flags(S.t(k), cfg); end
R.f1.Iw = cfg.I * S.w;                                  % body momentum the reference needs, body axes
H0 = S.R_BI(:, :, 1)' * (cfg.I * S.w(:, 1));            % empty wheels (failed wheel holds zero)
R.f1.H0 = H0;
for s = 1:ns
    hs = R.states{s};  Wp = pinv(cfg.W(:, hs));
    h = zeros(N, K);
    for k = 1:K
        x = S.R_BI(:, :, k) * (H0 + S.dH_I(:, k)) - cfg.I * S.w(:, k);
        h(hs, k) = Wp * x;
    end
    R.f1.h{s} = h;                                      % failed wheel stays at 0
end

%% F2 data: slice of D through zero, the empty-wheel point and the healthy centre
E  = R.M_mn{1}.pt.empty.H0;
Cc = R.M_mn{1}.center;
e1 = E / norm(E);
v  = Cc - (Cc' * e1) * e1;
if norm(v) < 1e-6 * norm(E)                             % centre on the e1 line: pick any normal
    v = cross(e1, [0; 0; 1]);
    if norm(v) < 1e-6, v = cross(e1, [1; 0; 0]); end
end
e2 = v / norm(v);
e3 = cross(e1, e2);                                     % normal to the slice
centres = zeros(3, ns);
for s = 1:ns, centres(:, s) = R.M_mn{s}.center; end
uv   = [e1 e2]' * [zeros(3, 1), E, centres, R.M_ns.center];
rmax = max([cellfun(@(M) abs(M.radius), R.M_mn), abs(R.M_ns.radius)]);
lo   = min(uv, [], 2) - 1.5 * rmax - 1;
hi   = max(uv, [], 2) + 1.5 * rmax + 1;
u    = linspace(lo(1), hi(1), opts.grid_n);
w    = linspace(lo(2), hi(2), opts.grid_n);
[U, V] = meshgrid(u, w);
Hg = e1 * U(:)' + e2 * V(:)';
for s = 1:ns
    R.f2.F{s} = reshape(domain_fill(R.C_mn{s}, Hg), size(U));
end
R.f2.Fns  = reshape(domain_fill(R.C_ns, Hg), size(U));
R.f2.u = u;  R.f2.v = w;  R.f2.e1 = e1;  R.f2.e2 = e2;  R.f2.e3 = e3;
R.f2.zero_uv    = [0; 0];
R.f2.empty_uv   = [e1 e2]' * E;
R.f2.centre_uv  = [e1 e2]' * centres;                   % 2 x ns, projected onto the slice
R.f2.centre_off = e3' * centres;                        % distance off the slice, N m s
R.f2.centre_ns_uv  = [e1 e2]' * R.M_ns.center;
R.f2.centre_ns_off = e3' * R.M_ns.center;

%% F4 data: every pass in the window
np = numel(P);
R.f4.el = [P.el_max];
R.f4.radius     = nan(ns, np);
R.f4.fill_empty = nan(ns, np);
R.f4.fill_zero  = nan(ns, np);
R.f4.radius_ns  = nan(1, np);
for j = 1:np
    Sj = env_momentum(pass_samples(P(j), cfg, opts.dt_ol), cfg);
    for s = 1:ns
        M = domain_metrics(domain_constraints(Sj, cfg, R.states{s}, 'minnorm'), Sj, cfg);
        R.f4.radius(s, j)     = M.radius;
        R.f4.fill_empty(s, j) = M.pt.empty.fill;
        R.f4.fill_zero(s, j)  = M.pt.zero.fill;
    end
    M = domain_metrics(domain_constraints(Sj, cfg, R.states{1}, 'nullspace'), Sj, cfg);
    R.f4.radius_ns(j) = M.radius;
end

%% F5 data: constant roll offset about the normal, studied pass
psi = opts.psi_deg(:)';
R.f5.psi_deg    = psi;
R.f5.radius     = nan(ns, numel(psi));
R.f5.fill_empty = nan(ns, numel(psi));
R.f5.radius_ns  = nan(1, numel(psi));
cfg5 = cfg;
for j = 1:numel(psi)
    ps = deg2rad(psi(j));
    cfg5.ref.roll_fun = @(t) ps;
    Sj = env_momentum(pass_samples(p, cfg5, opts.dt_ol), cfg5);
    for s = 1:ns
        M = domain_metrics(domain_constraints(Sj, cfg5, R.states{s}, 'minnorm'), Sj, cfg5);
        R.f5.radius(s, j)     = M.radius;
        R.f5.fill_empty(s, j) = M.pt.empty.fill;
    end
    M = domain_metrics(domain_constraints(Sj, cfg5, R.states{1}, 'nullspace'), Sj, cfg5);
    R.f5.radius_ns(j) = M.radius;
end

R.opts = opts;
fprintf('s2_results: done in %.0f s\n', toc);
if isfield(opts, 'save_file') && ~isempty(opts.save_file)
    save(opts.save_file, 'R');
end
end