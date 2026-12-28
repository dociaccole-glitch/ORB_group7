%% ORO27 - Final Project - PART 3, Task 4
% Capture loads and impulse, adapted from feat/part3/Part3_Task4_Forces.m.
% The chaser applies F_E to E. tau = N'*w is the external load on the system.
% For quasi-static balance the actuators supply -tau_m and the mount -tau_0.
clear;
A = arm_params();
outDir = fileparts(mfilename('fullpath'));
FE = A.FE;
[Qik, overlap] = arm_grasp_solutions(A);
names = {'q_g','Alt. IK','q_0','Vertical','Horizontal'};
Q = [A.qg,Qik(:,2),A.q0,[pi/2;0;0],[pi/2;pi/2;0]];
nc = size(Q,2);
TAU = zeros(9,nc); RE = zeros(3,nc);
fprintf('\n==== PART 3 - Task 4: capture loads ====\n');
fprintf('All forces in N, moments in N m. Moments about O_B.\n');
for k = 1:nc
    q = Q(:,k);
    [N,~,~,r,e,~,JE] = arm_N(q,A);
    [~,TE,TJ] = arm_fk(q,A);
    rE = TE(1:3,4);
    % Transport the wrench from E to the CoM of link 3.
    w = zeros(24,1);
    w(19:24) = [cross(rE-r(:,4),FE);FE];
    tau = N.'*w;
    TAU(:,k) = tau;
    RE(:,k) = rE;

    % Check the tip Jacobian, direct moment arms and closed-form torques.
    tauJoint = zeros(3,1);
    for i = 1:3
        tauJoint(i) = e(:,i).'*cross(rE-TJ(1:3,4,i),FE);
    end
    s23 = sin(q(2)+q(3));
    formula = A.Fc*[0; A.l(2)*sin(q(2))+A.l(3)*s23; A.l(3)*s23];
    assert(norm(tau-JE.'*[zeros(3,1);FE]) < 1e-10);
    assert(norm(tau-[cross(rE,FE);FE;tauJoint]) < 1e-10);
    assert(norm(tauJoint-formula) < 1e-10);
    fprintf('%-10s M0 = [%7.2f %7.2f %7.2f], F0 = [%5.1f %5.1f %5.1f]',names{k},tau(1:6));
    fprintf(', tau_m = [%7.2f %7.2f %7.2f]\n',tau(7:9));
end
peakJoint = max(abs(TAU(7:9,:)),[],1);
normJoint = vecnorm(TAU(7:9,:),2,1);
[~,iMin] = min(normJoint); [~,iMax] = max(normJoint);
fprintf('Minimum norm: %s. Maximum norm: %s (%.2f N m, peak single joint %.2f N m).\n', ...
    names{iMin},names{iMax},normJoint(iMax),peakJoint(iMax));
fprintf('The alternative IK pose is for load comparison only (%.3f m inside chaser).\n',sum(overlap(:,2)));
fprintf('J1 is parallel to the load. J2 depends on tip offset, J3 on the last link angle.\n');

%% Capture impulse on the chaser (opposite force, fixed base)
Fch = -FE;
J_cap = Fch(3)*A.dtc;
vAnalytic = -A.vres+J_cap/A.mch;
Mch = cross(A.rD-A.chaserCentre,Fch);
assert(norm(Mch) < 1e-12 && abs(vAnalytic) < 1e-12);
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[t,x] = ode45(@(~,y) [y(2);Fch(3)/A.mch], [0 A.dtc], [A.rD(3);-A.vres], opts);
v_final = x(end,2);
travel = A.rD(3)-x(end,1);
assert(abs(v_final-vAnalytic) < 1e-10 && abs(travel-A.vres*A.dtc/2) < 1e-10);
fprintf('Impulse %.4f N s, m_ch*v_res %.4f N s, final v_z %.2e m/s, travel %.2f mm.\n', ...
    J_cap,A.mch*A.vres,v_final,1e3*travel);

%% Configurations in the local arm plane
fig = figure('Name','Task 4: configurations','Color','w','Position',[60 60 1360 425]);
for k = 1:nc
    q = Q(:,k);
    [~,TE,TJ] = arm_fk(q,A);
    P = [reshape(TJ(1:3,4,:),3,3), TE(1:3,4)];
    h = [cos(q(1)),sin(q(1)),0]*P;
    subplot(1,nc,k); hold on; grid on; axis equal;
    a = A.a0/2;
    fill([-a a a -a],[-a -a a a],[0.83 0.85 0.88]);
    if k <= 2
        rectangle('Position',[norm(A.rD(1:2))-A.ach/2,A.rD(3),A.ach,A.ach], ...
            'FaceColor',[1 0.91 0.68],'EdgeColor',[0.75 0.48 0.10]);
    end
    plot(h,P(3,:),'-o','Color',[0 0.40 0.75],'LineWidth',2.2,'MarkerFaceColor','w');
    if k == 2
        % Highlight the portion of the last link that runs through the cube.
        f = overlap(3,2)/A.l(3);
        plot(h(4)+[0 f]*(h(3)-h(4)),P(3,4)+[0 f]*(P(3,3)-P(3,4)), ...
            '-','LineWidth',4,'Color',[0.71 0 0.49]);
        text(1.95,6.1,'Interference','Color',[0.71 0 0.49],'HorizontalAlignment','center');
    end
    % A filled arrowhead stays visible over the joint marker and points to E.
    hE = h(end); zE = P(3,end);
    plot([hE hE],zE+[1.4 0.5],'r-','LineWidth',1.8);
    fill(hE+[-0.26 0 0.26],zE+[0.55 0 0.55],'r','EdgeColor','none');
    text(hE+0.25,zE+1.1,'F_E','Color',[0.75 0 0]);
    axis([-2 6.5 -2 9]); xlabel('\rho [m]'); ylabel('z_B [m]'); title(names{k});
end
save_part3_figure(fig,'Part3_Task4_configs');

%% Signed joint loads and base moment
fig = figure('Name','Task 4: loads','Color','w','Position',[80 80 1140 455]);
subplot(1,2,1); bar(TAU(7:9,:).'); grid on;
set(gca,'XTick',1:nc,'XTickLabel',names); ylabel('\tau_m [N m]'); ylim([-30 120]);
legend('\tau_1','\tau_2','\tau_3','Location','northwest');
title('Joint loads due to F_E');
subplot(1,2,2); bar(TAU(1:3,:).'); grid on;
set(gca,'XTick',1:nc,'XTickLabel',names); ylabel('M_0 [N m]'); ylim([-130 70]);
legend('M_{0x}','M_{0y}','M_{0z}','Location','southwest');
title(sprintf('Base moment about O_B (F_{0z} = %g N)',FE(3)));
save_part3_figure(fig,'Part3_Task4_torques');

fig = figure('Name','Task 4: chaser velocity','Color','w');
plot(t,1e3*x(:,2),'LineWidth',2); grid on; hold on;
plot(t(end),1e3*v_final,'o','MarkerFaceColor',[0 0.5 0.35],'MarkerEdgeColor','k');
xlabel('Time [s]'); ylabel('Chaser velocity along z_B [mm/s]');
title('Cancellation of the residual velocity (fixed base)');
save_part3_figure(fig,'Part3_Task4_impulse');
save(fullfile(outDir,'results_P3_task4.mat'),'Q','TAU','RE','names','peakJoint', ...
    'normJoint','J_cap','v_final','travel','t','x','Mch','overlap');
