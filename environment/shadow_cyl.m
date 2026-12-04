function nu = shadow_cyl(r_I, s_I, Re)
%SHADOW_CYL 1 in sunlight, 0 in Earth's cylindrical shadow.
along = r_I' * s_I;
nu = ~(along < 0 && norm(r_I - along*s_I) < Re);
end