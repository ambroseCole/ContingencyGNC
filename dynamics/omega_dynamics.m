function omegadot = omega_dynamics(I, tau, omega, h_rw)
%OMEGA_DYNAMICS Euler equation with reaction-wheel momentum.
%   CHANGE: wheel momentum term added.
%     H = I*omega + h_rw   (3 wheels on the body axes, so W = identity)
%     I*omegadot = tau - omega x (I*omega + h_rw)
%   tau = total torque on the body = control body torque + gravity gradient.
%   Assumptions: I excludes the wheels' spin-axis inertia, and h_rw is each
%   wheel's TOTAL axial momentum I_s*(Omega_i + omega_i).
omegadot = I \ (tau - cross(omega, I*omega + h_rw));
end
