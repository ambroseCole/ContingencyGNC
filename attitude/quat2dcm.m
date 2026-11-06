function R = quat2dcm(q)
%QUAT2DCM Rotation matrix for q = q_{I<-B} (your existing convention):
%   v_I = R * v_B.  Needed to rotate the orbit position into body axes.
%   Not the same as the Aerospace Toolbox quat2dcm (that one is the transpose).
q0 = q(1); v = q(2:4);
S = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0];
R = (q0^2 - v'*v)*eye(3) + 2*(v*v') + 2*q0*S;
end
