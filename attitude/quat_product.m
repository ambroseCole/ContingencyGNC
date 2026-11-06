function pq = quat_product(p, q)
%QUAT_PRODUCT Hamilton product p (x) q, scalar-first. Unchanged.
%   (Not called anywhere in the 3U study; kept because the new project needs it.)
p0=p(1); p1=p(2); p2=p(3); p3=p(4);
pq = [ p0, -p1, -p2, -p3;
       p1,  p0, -p3,  p2;
       p2,  p3,  p0, -p1;
       p3, -p2,  p1,  p0] * q;
end
