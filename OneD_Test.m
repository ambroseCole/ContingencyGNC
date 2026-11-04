clear; clc; close all;

I = 10;
bias = 0.05;
sigma = 0.01;

% Open Loop
A = [0 1; 0 0];
B = [0; 1/I];
C = [1 0];
D = 0;

sys = ss(A,B,C,D);
tspan = 0.1:0.1:20;
pol = pole(sys);
Q = [100 0; 0 1];
K = lqr(sys,Q, 1);
Acl = A-B*K;
syscl = ss(Acl,B,C,D);
polcl = pole(syscl)

% Sensors + Kalman

dcgain(syscl);

impulse(syscl, tspan);