%% ORO27 - Final Project - PART 3, Task 5
% Quantitative discussion adapted from feat/part3/Part3_Task5_Analysis.m.
% The fixed PSS is the assignment case. The free-floating model below is an
% illustrative instantaneous, locked-arm calculation with an assumed base.
clear;
A = arm_params();
outDir = fileparts(mfilename('fullpath'));
Fc = A.Fc; wE = [zeros(3,1); A.FE];
[Ng,~,~,~,~,~,JE] = arm_N(A.qg,A);
tau = JE.'*wE;

%% 5.1 Geometry and torque demand (no joint limits or collision constraints)
% q1 rotates the arm around the load direction and does not change the torques.
q2 = linspace(-pi,pi,361); q3 = q2;
[Q2,Q3] = meshgrid(q2,q3);
T2 = Fc*(A.l(2)*sin(Q2)+A.l(3)*sin(Q2+Q3));
T3 = Fc*A.l(3)*sin(Q2+Q3);
Tn = hypot(T2,T3);
Tmax = max(Tn(:));
Tmin = min(Tn(:));
assert(Tmin < 1e-10 && abs(Tmax-Fc*hypot(A.l(2)+A.l(3),A.l(3))) < 1e-10);

% Check the closed form using 50 poses and the full CoM wrench calculation.
stream = RandStream('mt19937ar','Seed',27);
for k = 1:50
    q = 2*pi*rand(stream,3,1)-pi;
    [N,~,~,r] = arm_N(q,A);
    [~,TE] = arm_fk(q,A);
    w3 = [cross(TE(1:3,4)-r(:,4),A.FE);A.FE];
    tauTest = N(19:24,7:9).'*w3;
    s23 = sin(q(2)+q(3));
    formula = Fc*[0;A.l(2)*sin(q(2))+A.l(3)*s23;A.l(3)*s23];
    assert(norm(tauTest-formula) < 1e-10);
end
fprintf('\n==== PART 3 - Task 5: geometry and base reactions ====\n');
fprintf('Among the five test poses, vertical minimises and horizontal maximises demand.\n');
fprintf('Norm range %.2f to %.2f N m. Peak joint torques %.2f (J2), %.2f (J3) N m.\n', ...
    Tmin,Tmax,max(abs(T2(:))),max(abs(T3(:))));

% A solution of the position equations can still intersect the chaser.
[Qik,overlap,errIK] = arm_grasp_solutions(A);
feasible = (errIK < 1e-9) & all(overlap==0,1);
TIK = zeros(3,size(Qik,2));
ikNames = {'A','B','A mirror','B mirror'};
for k = 1:size(Qik,2)
    [~,~,~,~,~,~,Jik] = arm_N(Qik(:,k),A);
    TIK(:,k) = Jik(:,7:9).'*wE;
    fprintf('%-8s norm %.2f N m, length inside cube %.4f m, feasible at D = %d\n', ...
        ikNames{k},norm(TIK(:,k)),sum(overlap(:,k)),feasible(k));
end
assert(isequal(feasible,[true false true false]), 'Unexpected grasp geometry.');
fprintf('A and its mirror have the same demand. B intersects the chaser.\n');

fig = figure('Name','Task 5: torque demand','Color','w','Position',[90 80 810 595]);
contourf(rad2deg(Q2),rad2deg(Q3),Tn,24,'LineColor','none'); hold on;
cb = colorbar; cb.Label.String = '||\tau_m||_2 [N m]';
hg = plot(rad2deg(A.qg(2)),rad2deg(A.qg(3)),'kp','MarkerSize',14,'MarkerFaceColor','w');
hi = plot(rad2deg(A.q0(2)),rad2deg(A.q0(3)),'ks','MarkerSize',8,'MarkerFaceColor','w');
legend([hg hi],{'q_g','q_0'},'Location','northeast');
xlabel('q_2 [deg]'); ylabel('q_3 [deg]');
title('Joint torque norm over the unconstrained angle grid');
save_part3_figure(fig,'Part3_Task5_torquemap');

%% 5.2 From the mounting face through the module to the PSS rim
% F_E is radial. Shifting the moment from O_B to the disk centre adds
% no moment from the radial offset. The moment is about a disk diameter.
M0 = tau(1:3); F0 = tau(4:6);
I_P = A.mP*A.RP^2/4;                       % uniform thin disk
dV_P = norm(F0)*A.dtc/A.mP;
dW_P = norm(M0)*A.dtc/I_P;
fprintf('The module passes the arm load to the PSS. The mount supplies the opposite wrench.\n');
fprintf('Base moment [%+.3f %+.3f %+.3f] N m, force [%+.2f %+.2f %+.2f] N.\n',M0,F0);
fprintf('Disk changes: |dV| %.3e m/s, |dOmega| %.3e rad/s. Rotation during contact %.3e rad.\n', ...
    dV_P,dW_P,A.omegaP*A.dtc);
fprintf('The short contact and small recoil justify the fixed-base approximation.\n');

%% 5.3 Free-floating comparison: local impulse model at qg
% The servicer starts at rest with joints locked. Its base is a uniform
% cube of side a0. The assignment does not prescribe its mass.
% There is no base actuator wrench. The external contact load still acts.
% Jstar'*wE gives the effective joint loads, the holding torques have
% opposite sign. W gives tip velocity change per impulse on the arm.
Ms_ref = A.Ms;
Ms = logspace(2,6,81);
% Only the base inertia changes with mass. Precompute the link contribution.
Hlinks = Ng.'*link_mass_matrix(A.qg,A,0)*Ng;
tau_ff = zeros(3,numel(Ms));
J_req = zeros(size(Ms));
for k = 1:numel(Ms)
    s = locked_arm(A,Ms(k),Hlinks,JE);
    tau_ff(:,k) = s.tau;
    J_req(k) = s.Jnormal;
end
heavy = locked_arm(A,A.mP,Hlinks,JE);
assert(norm(heavy.tau-tau(7:9)) < 1e-6);
assert(abs(heavy.Jnormal-A.mch*A.vres) < 1e-6);

ref = locked_arm(A,Ms_ref,Hlinks,JE);
Hcheck = Ng.'*link_mass_matrix(A.qg,A,Ms_ref)*Ng;
assert(norm(ref.H0-Hcheck(1:6,1:6),'fro') < 1e-9);
tau_ref = ref.tau;
J_ref = ref.Jnormal;
% Positive normal impulse on chaser, equal negative impulse on arm.
% v_rel = v_chaser - v_tip. With no tangential impulse only its normal
% component is targeted. The offset contact also rotates the servicer.
z = [0;0;1];
vAfter = @(J) -A.vres*z + (eye(3)/A.mch+ref.W)*(J*z);
v_rel_normal = vAfter(J_ref);
v_rel_same = vAfter(A.Fc*A.dtc);
assert(abs(v_rel_normal(3)) < 1e-12);
fprintf('\nIllustrative free-floating case: %.0f kg base, locked joints, frozen geometry.\n',Ms_ref);
fprintf('Joint loads [N m], fixed [%+.2f %+.2f %+.2f], free [%+.2f %+.2f %+.2f]\n',tau(7:9),tau_ref);
fprintf('Impulse to cancel normal velocity only: %.4f N s\n',J_ref);
fprintf('Relative velocity after this impulse [%.6f %.6f %.6f] m/s\n',v_rel_normal);
fprintf('With the prescribed %.2f N s, relative velocity [%.6f %.6f %.6f] m/s\n', ...
    A.Fc*A.dtc,v_rel_same);
fprintf('The free base translates and rotates. A normal impulse alone leaves lateral slip.\n');

fig = figure('Name','Task 5: free-floating comparison','Color','w','Position',[90 90 1140 450]);
subplot(1,2,1);
semilogx(Ms,tau_ff(2,:),'b',Ms,tau_ff(3,:),'r','LineWidth',2); hold on; grid on;
yline(tau(8),'b--','LineWidth',1.3);
yline(tau(9),'r--','LineWidth',1.3);
ylim([-20 45]);
xlabel('Servicer mass [kg]'); ylabel('Joint load [N m]');
legend('\tau_2 free','\tau_3 free','\tau_2 fixed','\tau_3 fixed','Location','east');
title('Joint loads at q_g');
subplot(1,2,2);
semilogx(Ms,J_req,'k','LineWidth',2); hold on; grid on;
yline(A.mch*A.vres,'k--','LineWidth',1.3);
ylim([0 11]);
plot(Ms_ref,J_ref,'o','MarkerFaceColor',[0 0.5 0.35],'MarkerEdgeColor','k');
xlabel('Servicer mass [kg]'); ylabel('Normal impulse [N s]');
legend('Free-floating','Fixed base',sprintf('%.0f kg example',Ms_ref),'Location','southeast');
title('Impulse for zero relative velocity along z_B');
save_part3_figure(fig,'Part3_Task5_freefloating');
save(fullfile(outDir,'results_P3_task5.mat'),'Qik','TIK','feasible','overlap','Tmax','Tmin', ...
    'M0','F0','dV_P','dW_P','Ms','Ms_ref','tau_ff','J_req','ref','tau_ref','J_ref', ...
    'v_rel_normal','v_rel_same');

function s = locked_arm(A,mass,Hlinks,JE)
H = Hlinks;
H(1:6,1:6) = H(1:6,1:6) + mass*blkdiag((A.a0^2/6)*eye(3),eye(3));
H0 = H(1:6,1:6); H0m = H(1:6,7:9);
J0 = JE(:,1:6); Jm = JE(:,7:9);
s.H0 = H0; s.H0m = H0m;
s.Hstar = H(7:9,7:9)-H0m.'*(H0\H0m);
s.Jstar = Jm-J0*(H0\H0m);
s.tau = s.Jstar.'*[zeros(3,1);A.FE];
s.u0dot = H0\(J0(4:6,:).'*A.FE);
s.W = J0(4:6,:)*(H0\J0(4:6,:).');
s.Jnormal = A.vres/(1/A.mch+s.W(3,3));
assert(all(eig((H+H.')/2)>0), 'Generalised inertia must be positive definite.');
end
