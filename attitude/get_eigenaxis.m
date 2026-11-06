function [eigenaxis, total_angle] = get_eigenaxis(q_start, p_target)
%GET_EIGENAXIS Rotation axis (body frame) and angle to go from q_start to p_target.
%   BUG FIX (direction): r = p* (x) q = [cos(th/2); e sin(th/2)] says the body
%   is the target rotated by +th about e. To reach the target the body must
%   rotate about -e. The original returned +e, so omega_ref drove the
%   spacecraft AWAY from the target until the profile ended.
%   (error_quat now guarantees r(1) >= 0, so th <= pi: shortest path.)
r = error_quat(p_target, q_start);
total_angle = 2 * acos(min(1, r(1)));
if total_angle < 1e-6
    eigenaxis = [0; 0; 1];
else
    eigenaxis = -r(2:4) / norm(r(2:4));
end
end
