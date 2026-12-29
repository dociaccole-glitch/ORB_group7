function [tau,H,P] = arm_inverse_dynamics(q,qd,qdd,A)
% Fixed-base inverse dynamics in F_B, with the Part 3 CoM convention.
% Inputs in rad, rad/s and rad/s^2. Output motor torques in N m.
% This is the approach up to first contact. The chaser is not a payload
% and the 20 N capture force from Task 4 has not yet been applied.
[N,~,~,r,e] = arm_N(q,A);
[~,TE,TJ] = arm_fk(q,A);
P = [reshape(TJ(1:3,4,:),3,3), TE(1:3,4)];  % J1,J2,J3,E
M = link_mass_matrix(q,A,0);
J = N(7:24,7:9);                            % fixed base, links only
H = J.'*M(7:24,7:24)*J;

% Forward Newton-Euler recursion. The joint axis turns with the parent.
omega = zeros(3,1); alpha = zeros(3,1); aJoint = zeros(3,1);
w = zeros(18,1);
for i = 1:3
    alpha = alpha + e(:,i)*qdd(i) + cross(omega,e(:,i)*qd(i));
    omega = omega + e(:,i)*qd(i);
    g = r(:,i+1)-P(:,i);
    aC = aJoint + cross(alpha,g) + cross(omega,cross(omega,g));
    % A uniform straight link has C_i halfway to the next joint (or E).
    aJoint = 2*aC-aJoint;
    idx = 6*i+(1:3);
    I = M(idx,idx);
    moment = I*alpha + cross(omega,I*omega);
    w(6*(i-1)+(1:6)) = [moment; A.m(i)*aC];
end
% Virtual power maps all CoM inertial wrenches back to the three motors.
tau = J.'*w;
end
