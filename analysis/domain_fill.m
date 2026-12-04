function F = domain_fill(C, H)
%DOMAIN_FILL Fill at many starting momenta at once (H is 3 x G, inertial).
%   min-norm: peak wheel fill; null-space: envelope fill. H is in D where F <= 1.
%   Evaluated in chunks so A*H never needs more than ~2e6 entries in memory.
G = size(H, 2);
F = zeros(1, G);
chunk = max(1, floor(2e6 / size(C.A, 1)));
for j = 1:chunk:G
    idx = j : min(G, j + chunk - 1);
    F(idx) = 1 + max((C.A * H(:, idx) - C.b) ./ C.c, [], 1);
end
end