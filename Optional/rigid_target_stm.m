function [Phi,eta,A,b] = rigid_target_stm(n,w,R,t)
% RIGID_TARGET_STM  Affine LVLH motion around a point on the rotating rim.
% State X = [x;y;z;xdot;ydot;zdot] in km and km/s, z positive inward.
% n = sqrt(mu/R^3), w = omega_P. Free motion: Xdot = A*X + b.
%
% In LVLH, r_A = -R*k, a_A = w^2*R*k, Omega = -w*j, Omega_dot = 0.
% Subtract a_A from the inertial chaser acceleration, then use transport:
%   rho_ddot = -mu*(rho-R*k)/|rho-R*k|^3 - w^2*R*k
%              - 2*Omega x rho_dot - Omega x (Omega x rho).
% At rho=0 gravity is n^2*R*k, with derivative n^2*diag(-1,-1,2).
% The centrifugal term adds w^2*diag(1,0,1). Hence
%   xdd =  2*w*zd + (w^2-n^2)*x
%   ydd = -n^2*y
%   zdd = -2*w*xd + (w^2+2*n^2)*z + (n^2-w^2)*R.
% The constant term is the gravity left over after subtracting the actual
% target acceleration. For w=n it vanishes and all three equations reduce
% to HCW. Changing n to w everywhere would also change the gravity gradient.
%
% X(t) = Phi(t)*X(0) + eta(t), eta = integral_0^t exp(A*s)*b ds.
% Augment with a constant 1 to evaluate both blocks without inverting A.
K = diag([w^2-n^2, -n^2, w^2+2*n^2]);
C = [0 0 2*w; 0 0 0; -2*w 0 0];
A = [zeros(3) eye(3); K C];
b = [zeros(5,1); (n^2-w^2)*R];

% Scale position by R, velocity by n*R and time by 1/n before expm.
D = diag([R R R n*R n*R n*R 1]);
G = (D \ [A b; zeros(1,7)]) * D / n;
M = D * expm(G*(n*t)) / D;
Phi = M(1:6,1:6);
eta = M(1:6,7);
end
