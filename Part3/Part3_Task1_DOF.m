%% ORO27 - Final Project - PART 3, Task 1
% Degrees of freedom of the satellite-manipulator system with Grubler's formula
%   DOF = 6*(Nb - 1 - Nj) + sum(f_i)        (spatial mechanism)
% with Nb = number of bodies INCLUDING the ground, Nj = number of joints,
% f_i = freedom of joint i.  Verified as DOF = DOF(base) + DOF(joints).
clear; clc;

nJ = 3;                                   % revolute joints, f = 1 each

%% Case 1: target module rigidly connected to the PSS (ground = PSS + module)
Nb1 = 1 + 3;                              % ground + 3 links
Nj1 = 3;   fsum1 = 3*1;
dof1 = 6*(Nb1 - 1 - Nj1) + fsum1;
dof1_check = 0 + nJ;                      % fixed base (0) + joints

%% Case 2: target module free to move in space
% ground = inertial frame; the free module is connected to it by a 6-dof joint
Nb2 = 1 + 1 + 3;                          % ground + module + 3 links
Nj2 = 1 + 3;   fsum2 = 6 + 3*1;
dof2 = 6*(Nb2 - 1 - Nj2) + fsum2;
dof2_check = 6 + nJ;                      % free base (6) + joints

assert(dof1 == dof1_check && dof2 == dof2_check, 'Grubler check failed');

fprintf('==== PART 3 - Task 1: degrees of freedom (Grubler) ====\n');
fprintf('Case 1 (module fixed to the PSS): Nb = %d, Nj = %d, sum f = %d -> DOF = %d  (= 0 + %d)\n', ...
        Nb1, Nj1, fsum1, dof1, nJ);
fprintf('Case 2 (free module)           : Nb = %d, Nj = %d, sum f = %d -> DOF = %d  (= 6 + %d)\n', ...
        Nb2, Nj2, fsum2, dof2, nJ);
fprintf('Generalised velocities: fixed base qdot in R^3, free base [t0; qdot] in R^9.\n');
fprintf('Free-flying: base position and attitude actively controlled.\n');
fprintf('Attitude-controlled: attitude controlled, translation free.\n');
fprintf('Free-floating: base translation and attitude uncontrolled.\n');
fprintf('At grasp the chaser drifts passively (free-floating). The arm base is fixed to the PSS.\n');
