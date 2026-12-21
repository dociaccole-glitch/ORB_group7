%% ORO27 - Final Project - PART 3, Task 2
% Frame convention and forward kinematics (FK) of the 3R manipulator mounted
% on the target module (Section 1.4 of the assignment).
%
% Frame convention (Unit 15, slides 24-31):
%   L0    : origin in O_B (centre of the target module), axes aligned with F_B
%   J_i   : on joint i, rigidly connected to link i-1
%   J_i^+ : J_i rotated by q_i about e_i, rigidly connected to link i
%   L_i   : origin in the centre of mass of link i (mid-length)
%   In the zero configuration (arm extended along z_B) all frames are
%   parallel to F_B, so every constant HTM is a pure translation along z.
%
% Outputs: end-effector position in q = 0, q0, qg; check against the
% grapple fixture D; symbolic FK; drawing of q0 and qg;
% results_P3_task2.mat (structs A and K) for the following tasks.
%
% Functions used: fk.m, htm.m, rodrigues.m, plot_arm.m, draw_cube.m
% Units: m, kg, rad.

clear all
close all
clc

%% Arm data and constant HTMs
a0 = 2.5;                    % side of the target module [m]
l  = [0.5 2.5 2.5];          % link lengths l1, l2, l3 [m]
e  = {[0;0;1], [0;1;0], [0;1;0]};   % joint axes e_i (components in J_i)

% Constant parts of the chain (zero configuration, translations along z):
%   T_Lprev_J{i} : L_{i-1} -> J_i   (from CoM of link i-1 to joint i)
%   T_Jp_L{i}    : J_i^+   -> L_i   (from joint i to CoM of link i)
T_Lprev_J = cell(1,3);
T_Jp_L    = cell(1,3);

T_Lprev_J{1} = htm(eye(3), [0;0;a0/2]);     % O_B -> mounting face
T_Jp_L{1}    = htm(eye(3), [0;0;l(1)/2]);

T_Lprev_J{2} = htm(eye(3), [0;0;l(1)/2]);
T_Jp_L{2}    = htm(eye(3), [0;0;l(2)/2]);

T_Lprev_J{3} = htm(eye(3), [0;0;l(2)/2]);
T_Jp_L{3}    = htm(eye(3), [0;0;l(3)/2]);

T_L3_E = htm(eye(3), [0;0;l(3)/2]);         % CoM of link 3 -> tip E

%% Forward kinematics: numerical checks
q0 = [0, pi/2, -pi/2];              % initial configuration [rad]
qg = [1.5708, 1.6513, -1.8494];     % grasping configuration [rad]
D  = [0; 2.0; 4.0];                 % grapple fixture, B_r_OBD [m]

% q = 0: only the constant translations act -> expected [0; 0; 6.75]
[~, T_E] = fk(zeros(1,3), e, T_Lprev_J, T_Jp_L, T_L3_E);
rE_zero = T_E(1:3,4)

% q0: arm in the x_B-z_B plane (q1 = 0) -> compare with hand drawing
[~, T_E] = fk(q0, e, T_Lprev_J, T_Jp_L, T_L3_E);
rE_q0 = T_E(1:3,4)

% qg: the end-effector must reach D (residual ~1e-4 m due to the
% 4-decimal rounding of qg in the assignment)
[~, T_E] = fk(qg, e, T_Lprev_J, T_Jp_L, T_L3_E);
rE_qg = T_E(1:3,4)
err   = norm(rE_qg - D)

%% Symbolic forward kinematics
% Same fk function with symbolic joint angles: gives r_E(q) and the link
% poses as functions of q (closed-form expressions for the report).
syms q1 q2 q3 real
qs = [q1 q2 q3];
[TL_s, TE_s] = fk(qs, e, T_Lprev_J, T_Jp_L, T_L3_E);
rE_sym = simplify(TE_s(1:3,4))

% Symbolic pose of each link-fixed frame L_i w.r.t. L0
for i = 1:3
    fprintf('--- Link %d ---\n', i);
    R_Li = simplify(TL_s{i+1}(1:3,1:3))     % orientation
    r_Li = simplify(TL_s{i+1}(1:3,4))       % position of the CoM
end

% Check of the planar structure r_E = b + Rz(q1) f(q2,q3):
% rotating back by -q1 must remove any dependence on q1.
b = [0; 0; a0/2 + l(1)];                    % position of joint 2
f = simplify(rodrigues(e{1}, -q1) * (rE_sym - b))
has(f, q1)                                  % expected: false (0)

%% Drawing of the configurations q0 and qg
[~, TE0, TJ0] = fk(q0, e, T_Lprev_J, T_Jp_L, T_L3_E);
[~, TEg, TJg] = fk(qg, e, T_Lprev_J, T_Jp_L, T_L3_E);

% Chaser centre (assumption): D is the centre of the chaser face pointing
% towards the target. In qg link 3 points almost along +z_B and the capture
% force is along -z_B, so that face is the -z_B one and the chaser centre
% lies a_ch/2 above D.
a_ch = 1.5;                         % side of the chaser [m]
C_ch = D + [0; 0; a_ch/2];

figure('Color','w');
views  = {[-37.5 30], [0 0], [90 0]};
titles = {'3D view', 'x_B-z_B plane (q_0)', 'y_B-z_B plane (q_g)'};
for k = 1:3
    subplot(1,3,k); hold on; grid on; axis equal;
    draw_cube([0;0;0], a0, [0.4 0.4 0.4], 'Target module');
    draw_cube(C_ch, a_ch, [0.9 0.6 0], 'Chaser');
    plot_arm(TJ0, TE0, [0 0.45 0.74], 'q_0');
    plot_arm(TJg, TEg, [0.85 0.33 0.1], 'q_g');
    plot3(D(1), D(2), D(3), 'kp', 'MarkerSize', 12, ...
          'MarkerFaceColor', 'y', 'DisplayName', 'D');
    xlabel('x_B [m]'); ylabel('y_B [m]'); zlabel('z_B [m]');
    view(views{k}); title(titles{k});
end
legend('Location', 'southoutside');

%% Save results for the following tasks of Part 3
% A = arm data and constant HTMs
A.a0        = a0;
A.l         = l;
A.m         = [10 25 25];          % link masses [kg] (needed in Tasks 3-4)
A.e         = e;                   % joint axes in J_i
A.T_Lprev_J = T_Lprev_J;           % L_{i-1} -> J_i
A.T_Jp_L    = T_Jp_L;              % J_i^+  -> L_i
A.T_L3_E    = T_L3_E;              % L_3    -> E
A.D         = D;                   % grapple fixture in F_B [m]

% K = kinematics results in q0 and qg
K.q0 = q0;
[K.T_L_q0, K.T_E_q0, K.T_J_q0] = fk(q0, e, T_Lprev_J, T_Jp_L, T_L3_E);
K.qg = qg;
[K.T_L_qg, K.T_E_qg, K.T_J_qg] = fk(qg, e, T_Lprev_J, T_Jp_L, T_L3_E);
K.err_qg = norm(K.T_E_qg(1:3,4) - D);

save('results_P3_task2.mat', 'A', 'K');
fprintf('Results saved to results_P3_task2.mat\n');