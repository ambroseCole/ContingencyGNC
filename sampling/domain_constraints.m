function C = domain_constraints(S, cfg, healthy, alloc, h_f0)
%DOMAIN_CONSTRAINTS Linear constraints A*H0 <= b defining a pass's domain D:
%   the starting system momenta H0 (inertial) from which the pass can be
%   tracked perfectly within the wheel momentum limits.
%   Each limit is |g'*x_k| <= c, with x_k = R_BI,k*H0 + x0_k (affine in H0).
%     'minnorm'   g = rows of pinv(W_h), c = h_max   (what the controller does)
%     'nullspace' g = envelope face normals, c = face offsets (best allocation)
W_h  = cfg.W(:, healthy);
W_f  = cfg.W(:, ~healthy);
hmax = cfg.wheel_momentum_max .* ones(size(cfg.W, 2), 1);
hmax_h = hmax(healthy);
if nargin < 5 || isempty(h_f0), h_f0 = zeros(nnz(~healthy), 1); end
if rank(W_h) < 3
    error('domain_constraints: fewer than 3 independent healthy wheels; perfect tracking is not possible.');
end

% --- The (g, c) list: which linear combinations of x_k are limited, and by how much
switch alloc
    case 'minnorm'
        G = pinv(W_h)';                 % column i = row i of pinv(W_h) -> wheel i
        c = hmax_h;
    case 'nullspace'
        Nh = size(W_h, 2);  G = [];  c = [];
        for i = 1:Nh-1
            for j = i+1:Nh
                n = cross(W_h(:, i), W_h(:, j));
                if norm(n) < 1e-9, continue; end          % parallel wheels: no face
                n = n / norm(n);
                G(:, end+1) = n;                          % face normal
                c(end+1, 1) = sum(abs(n' * W_h) .* hmax_h');   % face offset (support value)
            end
        end
    otherwise
        error('Unknown allocation: %s', alloc);
end

% --- Two rows per (g, k): g'*R*H0 + g'*x0 <= c  and  -(g'*R*H0 + g'*x0) <= c
M = size(G, 2);  K = numel(S.t);
A = zeros(2*M*K, 3);  b = zeros(2*M*K, 1);  crow = b;  krow = b;  grow = b;
for k = 1:K
    R    = S.R_BI(:, :, k);
    x0   = R * S.dH_I(:, k) - cfg.I * S.w(:, k) - W_f * h_f0;   % offset of the affine map
    Ak   = G' * R;                                               % rotation part, per g
    beta = G' * x0;
    rows = (k-1)*2*M + (1:2*M);
    A(rows, :) = [Ak; -Ak];
    b(rows)    = [c - beta; c + beta];
    crow(rows) = [c; c];
    krow(rows) = k;
    grow(rows) = [1:M, 1:M];
end
C.A = A;  C.b = b;  C.c = crow;  C.k = krow;  C.g = grow;
C.G = G;  C.alloc = alloc;  C.healthy = healthy;
end