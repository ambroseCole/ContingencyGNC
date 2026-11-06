function r = error_quat(p, q)
%ERROR_QUAT Error quaternion r = p* (x) q (Hamilton, scalar-first).
%   BUG FIX (hemisphere): q and -q are the same attitude. Without forcing
%   r(1) >= 0, the vector part r(2:4) can point the long way round, so the PD
%   law and the eigenaxis both take the >180 deg path (unwinding).
p0=p(1); p1=p(2); p2=p(3); p3=p(4);
r = [ p0,  p1,  p2,  p3;
     -p1,  p0,  p3, -p2;
     -p2, -p3,  p0,  p1;
     -p3,  p2, -p1,  p0] * q;
if r(1) < 0
    r = -r;
end
end
