function [qA, qB] = arm_ik(rD, A)
% ARM_IK  Analytical inverse kinematics of the 3-R arm for the end-effector
% position rD (3x1, F_B). The arm lies in the vertical plane that contains z_B
% and the direction [cos q1; sin q1; 0]; the planar 2-link problem (J2,J3) has
% two elbow solutions. Mirror solutions [q1 -/+ pi, -q2, -q3] give the same E.
%   qA: q3 < 0 (solution used in the assignment),  qB: q3 > 0.
rho = hypot(rD(1), rD(2));
dz  = rD(3) - (A.a0/2 + A.l(1));
c3  = (rho^2 + dz^2 - A.l(2)^2 - A.l(3)^2)/(2*A.l(2)*A.l(3));
assert(abs(c3) <= 1 + 10*eps, 'D is outside the workspace of the arm');
c3 = max(-1, min(1, c3));        % protect acos at the workspace boundary
q1  = atan2(rD(2), rD(1));
phi = atan2(rho, dz);
q3A = -acos(c3);   q2A = phi - atan2(A.l(3)*sin(q3A), A.l(2) + A.l(3)*cos(q3A));
q3B =  acos(c3);   q2B = phi - atan2(A.l(3)*sin(q3B), A.l(2) + A.l(3)*cos(q3B));
qA = [q1; q2A; q3A];
qB = [q1; q2B; q3B];
end
