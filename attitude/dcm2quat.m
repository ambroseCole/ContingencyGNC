function q = dcm2quat(R)
%DCM2QUAT Inverse of quat2dcm (R = R_IB -> q = q_{I<-B}), scalar part >= 0.
%   Shepperd's method (divides by the largest component, so it stays accurate
%   near 180 deg). Needed to turn the LVLH axes into a target quaternion.
tr = trace(R);
[~, k] = max([tr, R(1,1), R(2,2), R(3,3)]);
switch k
    case 1
        s = 0.5*sqrt(1 + tr);
        q = [s; (R(3,2)-R(2,3))/(4*s); (R(1,3)-R(3,1))/(4*s); (R(2,1)-R(1,2))/(4*s)];
    case 2
        s = 0.5*sqrt(1 + 2*R(1,1) - tr);
        q = [(R(3,2)-R(2,3))/(4*s); s; (R(1,2)+R(2,1))/(4*s); (R(1,3)+R(3,1))/(4*s)];
    case 3
        s = 0.5*sqrt(1 + 2*R(2,2) - tr);
        q = [(R(1,3)-R(3,1))/(4*s); (R(1,2)+R(2,1))/(4*s); s; (R(2,3)+R(3,2))/(4*s)];
    case 4
        s = 0.5*sqrt(1 + 2*R(3,3) - tr);
        q = [(R(2,1)-R(1,2))/(4*s); (R(1,3)+R(3,1))/(4*s); (R(2,3)+R(3,2))/(4*s); s];
end
if q(1) < 0, q = -q; end
q = q / norm(q);
end
