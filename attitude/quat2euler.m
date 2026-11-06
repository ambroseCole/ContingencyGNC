function euler = quat2euler(q)
%QUAT2EULER 3-2-1 Euler angles [phi; theta; psi]. Unchanged.
q0 = q(1); q1 = q(2); q2 = q(3); q3 = q(4);
phi = atan2(2*(q0*q1 + q2*q3), 1 - 2*(q1^2 + q2^2));
sin_theta = 2*(q0*q2 - q3*q1);
sin_theta = max(-1, min(1, sin_theta));
theta = asin(sin_theta);
psi = atan2(2*(q0*q3 + q1*q2), 1 - 2*(q2^2 + q3^2));
euler = [phi; theta; psi];
end
