%% ORO27 - Final Project - PART 3, Task 2
% F_B is centred on the target cube, z_B outward, x_B along v_A.
% L_i is at the CoM, J_i^+ is on the proximal joint. All frames coincide
% in orientation when the arm is fully extended at q = 0.
clear;
A = arm_params();
outDir = fileparts(mfilename('fullpath'));
[TL, TE, TJ] = arm_fk(A.qg, A);
[TL0, TE0, TJ0] = arm_fk(A.q0, A);
[~, TEz] = arm_fk(zeros(3,1), A);
rE = TE(1:3,4);
errD = norm(rE - A.rD);
assert(errD < 1e-3, 'Grasp error above 1 mm with the rounded assignment angles.');
assert(norm(TEz(1:3,4) - [0;0;A.a0/2+sum(A.l)]) < 1e-12);
assert(norm(TE0(1:3,4) - [A.l(2);0;A.a0/2+A.l(1)+A.l(3)]) < 1e-12);

fprintf('\n==== PART 3 - Task 2: kinematics ====\n');
fprintf('E at zero angles = [%+.5f %+.5f %+.5f] m\n', TEz(1:3,4));
fprintf('E at q0          = [%+.5f %+.5f %+.5f] m\n', TE0(1:3,4));
fprintf('E at qg          = [%+.7f %+.7f %+.7f] m, error %.4f mm\n', rE, 1e3*errD);
for i = 1:3
    fprintf('Pose of L%d at qg (origin at CoM, in F_B)\n',i);
    disp(TL(:,:,i));
end

%% Closed form and symbolic check (the numerical workflow needs no toolbox)
% rho = l2*sin(q2) + l3*sin(q2+q3), h = l2*cos(q2) + l3*cos(q2+q3).
% E = [rho*cos(q1); rho*sin(q1); a0/2 + l1 + h].
% For q1 = pi/2 the exact grasp lies in the y_B-z_B plane.
q = A.qg;
b = [0;0;A.a0/2 + A.l(1)];
v = rot_y(q(2))*[0;0;A.l(2)] + rot_y(q(2)+q(3))*[0;0;A.l(3)];
assert(norm(rE - (b + rot_z(q(1))*v)) < 1e-12);

%% Use exact IK for interference checks, avoiding qg rounding at the surface.
[Qik, overlap, errIK] = arm_grasp_solutions(A);
qA = Qik(:,1); qB = Qik(:,2);
assert(all(errIK < 1e-10) && norm(qA-A.qg,inf) < 5e-5);
assert(all(overlap(:,1)==0), 'The nominal grasp intersects the chaser.');
labels = {'A','B','A mirror','B mirror'};
for k = 1:4
    fprintf('%-8s q = [%+.6f %+.6f %+.6f] rad, |E-D| = %.2e m', ...
        labels{k}, Qik(:,k), errIK(k));
    fprintf(', link length inside chaser = %.4f m\n',sum(overlap(:,k)));
end
fprintf('B and its mirror are mathematical solutions only. Link 3 enters the cube.\n');

%% Drawings: q0 and qg (3D view and side view)
fig = figure('Name','Task 2: system at q0 and qg','Color','w','Position',[50 50 1100 850]);
cfg = {A.q0, 'q_0 = [0, \pi/2, -\pi/2]'; A.qg, 'q_g = [1.5708, 1.6513, -1.8494]'};
for k = 1:2
    subplot(2,2,k);   draw_system(cfg{k,1}, A, k==1); view(35, 22);
    title(cfg{k,2});
    subplot(2,2,2+k); draw_system(cfg{k,1}, A, false);
    if k == 1, view(0, 0); title('Side view (x-z plane)');
    else,      view(90, 0); title('Side view (y-z plane)'); end
end
save_part3_figure(fig, 'Part3_Task2_system_q0_qg');
T = TJ;  % retain the original MAT field for the joint-frame poses
save(fullfile(outDir,'results_P3_task2.mat'), 'A','T','TL','TJ','TE','TL0','TJ0','TE0', ...
    'qA','qB','Qik','overlap','errD','errIK');

%% Optional symbolic derivation, after all numerical outputs have been saved
if exist('sym','file') && license('test','Symbolic_Toolbox')
    qs = sym('q',[3 1],'real');
    [Ls, Es] = arm_fk(qs,A);
    for i = 1:3
        fprintf('L%d(q) in F_B\n',i);
        disp(simplify(Ls(:,:,i)));
    end
    fprintf('End-effector position as a function of q\n');
    disp(simplify(Es(1:3,4)));
    localE = simplify(rot_z(-qs(1))*(Es(1:3,4)-b));
    assert(~any(has(localE,qs(1))), 'Unexpected q1 dependence in the arm plane.');
else
    fprintf('Closed-form FK checked numerically. Symbolic display skipped.\n');
end

%% Local functions
function draw_system(q, A, showLegend)
% DRAW_SYSTEM  Target module (grey), arm links (blue, red, green), chaser at
% the hold position (yellow) and grapple fixture D (magenta star).
hold on; grid on; box on; axis equal;
draw_cube([0;0;0], A.a0, [0.69 0.72 0.77]);
draw_cube(A.chaserCentre, A.ach, [0.95 0.76 0.31]);
[~, TE, TJ] = arm_fk(q, A);
P = [reshape(TJ(1:3,4,:),3,3), TE(1:3,4)].';
col = {[0.12 0.47 0.71], [0.84 0.15 0.16], [0.17 0.63 0.17]};
for i = 1:3
    plot3(P(i:i+1,1), P(i:i+1,2), P(i:i+1,3), '-', 'Color', col{i}, 'LineWidth', 4);
end
hj = plot3(P(1:3,1), P(1:3,2), P(1:3,3), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 7);
he = plot3(P(4,1), P(4,2), P(4,3), 'ks', 'MarkerFaceColor', 'c', 'MarkerSize', 7);
hd = plot3(A.rD(1), A.rD(2), A.rD(3), 'p', 'Color', 'm', 'MarkerFaceColor', 'm', 'MarkerSize', 13);
if showLegend
    legend([hj,he,hd],{'Joints','Tip E','Fixture D'},'Location','northwest','FontSize',8);
end
xlabel('x_B [m]'); ylabel('y_B [m]'); zlabel('z_B [m]');
xlim([-3 5]); ylim([-3 5]); zlim([-1.5 7]);
end

function draw_cube(c, s, colr)
h = s/2;
V = c(:).' + h*[-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; -1 -1 1; 1 -1 1; 1 1 1; -1 1 1];
F = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
patch('Vertices', V, 'Faces', F, 'FaceColor', colr, 'FaceAlpha', 0.35, 'EdgeColor', 'k');
end
