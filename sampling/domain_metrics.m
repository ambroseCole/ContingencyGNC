function M = domain_metrics(C, S, cfg, h_f0)
%DOMAIN_METRICS Chebyshev centre and radius of a pass domain D, and inside /
%   depth / fill / binding limit at three reference starting momenta:
%     zero    total system momentum H0 = 0
%     empty   healthy wheels empty at pass start (body carries its own momentum)
%     center  D's Chebyshev centre (best pre-bias: largest margin in any direction)
%   depth  = signed distance to D's boundary, N m s (exact inside; a lower bound
%            on the distance to D when outside)
%   fill   = peak wheel fill ('minnorm') or envelope fill ('nullspace'); <= 1 inside D
if nargin < 4 || isempty(h_f0), h_f0 = zeros(nnz(~C.healthy), 1); end
W_f   = cfg.W(:, ~C.healthy);
rnorm = sqrt(sum(C.A.^2, 2));                  % ||a_i|| for each row

% --- Chebyshev centre: maximize r subject to A*x + r*||a_i|| <= b
f   = [0; 0; 0; -1];                           % minimize -r
z   = solve_lp(f, [C.A, rnorm], C.b);
M.center   = z(1:3);
M.radius   = z(4);                             % < 0: D is empty, centre = least infeasible
M.nonempty = M.radius >= 0;

% --- Reference points
R1 = S.R_BI(:, :, 1);
pts.zero   = zeros(3, 1);
pts.empty  = R1' * (cfg.I * S.w(:, 1) + W_f * h_f0);   % body momentum + failed wheels, inertial
pts.center = M.center;
names = fieldnames(pts);
for i = 1:numel(names)
    H0 = pts.(names{i});
    slack = (C.b - C.A * H0) ./ rnorm;          % signed distance to each row's plane
    [depth, r] = min(slack);
    M.pt.(names{i}).H0     = H0;
    M.pt.(names{i}).depth  = depth;
    M.pt.(names{i}).inside = depth >= 0;
    M.pt.(names{i}).fill   = 1 + max((C.A * H0 - C.b) ./ C.c);
    M.pt.(names{i}).bind_k = C.k(r);            % sample of the tightest limit
    M.pt.(names{i}).bind_g = C.g(r);            % which wheel (minnorm) or face (nullspace)
    M.pt.(names{i}).bind_t = S.t(C.k(r)) - S.t(1);   % seconds into the pass
end
end

function z = solve_lp(f, A, b)
%SOLVE_LP linprog if available (Optimization Toolbox), otherwise Octave's glpk.
if exist('linprog', 'file')
    opts = optimoptions('linprog', 'Display', 'off');
    z = linprog(f, A, b, [], [], [], [], opts);
else
    z = glpk(f, A, b, -Inf(size(f)), [], repmat('U', size(b)), repmat('C', size(f)), 1);
end
end