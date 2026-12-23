%% ORO27 - Final Project - PART 3, Task 4
% Generalized forces tau = N'*w due to the capture force F_E = -Fc*z_B applied
% by the chaser on the end-effector, for five arm configurations, and check
% that the capture impulse cancels the residual velocity of the chaser.
%
% Sign convention: tau is the generalized force OF THE EXTERNAL LOAD. The
% joint actuators must apply -tau_m; the PSS interface reacts with -tau_0.
%
% Requires results_P3_task2.mat.
% Functions used: system_jacobian.m
% Outputs: results_P3_task4.mat, Part3_Task4_configs.png,
%          Part3_Task4_torques.png, Part3_Task4_impulse.png

clear; close all; clc
load('results_P3_task2.mat', 'A', 'K');

Fc = 20;  dtc = 0.5;                 % capture force [N] and duration [s]
m_ch = 500;  v_res = 0.02;           % chaser mass [kg], residual velocity [m/s]
a_ch = 1.5;                          % chaser side [m]
FE = [0; 0; -Fc];

qg = K.qg;
names = {'qg', 'qg alt', 'q0', 'vertical', 'horizontal'};
Q = [qg;
     qg(1), qg(2)+qg(3), -qg(3);     % other elbow solution reaching D
     K.q0;
     pi/2, 0,    0;                  % fully extended along z_B
     pi/2, pi/2, 0];                 % fully extended, perpendicular to z_B
nc = size(Q,1);
TAU = zeros(9, nc);  RE = zeros(3, nc);

%% Generalized forces
fprintf('%-11s %22s %26s %22s %8s %8s %8s\n', 'config', 'r_E [m]', ...
        'n0 [Nm]', 'f0 [N]', 'tau1', 'tau2', 'tau3');
for k = 1:nc
    q = Q(k,:);
    S = system_jacobian(q, A);

    % wrench w = [w0; w1; w2; w3], w_i = [n_i; f_i] at the CoM of link i.
    % F_E acts in E (link 3): it is moved to the CoM of link 3.
    w = zeros(24,1);
    w(19:24) = [cross(S.rE - S.r(:,4), FE); FE];

    tau = S.N' * w;
    TAU(:,k) = tau;  RE(:,k) = S.rE;

    % check 1: same result with the end-effector Jacobian
    assert(norm(tau - S.JE' * [zeros(3,1); FE]) < 1e-10);
    % check 2: closed-form expressions
    s23  = sin(q(2)+q(3));
    taum = Fc * [0; A.l(2)*sin(q(2)) + A.l(3)*s23; A.l(3)*s23];
    tau0 = [cross(S.rE, FE); FE];
    assert(norm(tau - [tau0; taum]) < 1e-10);

    fprintf('%-11s [%6.3f %6.3f %6.3f] [%8.2f %7.2f %6.2f] [%5.2f %5.2f %7.2f] %8.2f %8.2f %8.2f\n', ...
            names{k}, S.rE, tau(1:3), tau(4:6), tau(7:9));
end
fprintf('\nNorm of the joint torques |tau_m| [Nm]:\n');
for k = 1:nc
    fprintf('  %-11s %7.2f\n', names{k}, norm(TAU(7:9,k)));
end

%% Capture impulse on the chaser
% The arm pushes back on the chaser with -F_E = +Fc*z_B; the chaser drifts
% towards the target with velocity -v_res*z_B.
J_cap    = Fc*dtc;                       % impulse [N s]
P_before = m_ch*v_res;                   % momentum to be cancelled [kg m/s]
% numerical integration of the chaser motion along z_B, state [z; zdot]
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
[t, x] = ode45(@(t,x) [x(2); Fc/m_ch], [0 dtc], [A.D(3); -v_res], opts);
v_final = x(end,2);
travel  = A.D(3) - x(end,1);
fprintf('\nImpulse Fc*dtc          = %.4f N s\n', J_cap);
fprintf('Momentum m_ch*v_res     = %.4f kg m/s\n', P_before);
fprintf('Final chaser velocity   = %.2e m/s\n', v_final);
fprintf('Distance travelled      = %.2f mm\n', 1000*travel);
assert(abs(v_final) < 1e-10);

% the line of action of the force passes through the chaser CoM
C_ch = A.D(:) + [0;0;a_ch/2];
M_ch = cross(A.D(:) - C_ch, -FE);
fprintf('Moment about chaser CoM = [%g %g %g] N m\n', M_ch);

% variation of the lever arm during the capture (quasi-static assumption)
fprintf('Travel / lever arm y_E  = %.3f %%\n', 100*travel/A.D(2));

%% Figure 1: analysed configurations (side view in the plane of the arm)
figure('Color','w', 'Position', [100 100 1400 340]);
for k = 1:nc
    q = Q(k,:);
    S = system_jacobian(q, A);
    P = [S.T_J{1}(1:3,4), S.T_J{2}(1:3,4), S.T_J{3}(1:3,4), S.rE];
    h = [cos(q(1)), sin(q(1)), 0] * P;            % in-plane horizontal coord.
    subplot(1,nc,k); hold on; grid on; axis equal;
    a = A.a0/2;
    fill([-a a a -a], [-a -a a a], [0.85 0.85 0.85]);       % target module
    plot(h, P(3,:), '-o', 'LineWidth', 2.5, 'MarkerFaceColor', 'b');
    quiver(h(end), P(3,end)+1.5, 0, -1.4, 0, 'r', 'LineWidth', 2);  % F_E
    text(h(end)+0.2, P(3,end)+1.2, 'F_E');
    axis([-2 6.5 -2 9]);
    xlabel('\rho [m]'); ylabel('z_B [m]'); title(names{k});
end
print('-dpng', '-r150', 'Part3_Task4_configs.png');

%% Figure 2: joint torques and base reaction moment
figure('Color','w', 'Position', [100 100 1100 420]);
subplot(1,2,1); bar(TAU(7:9,:)'); grid on;
set(gca, 'XTickLabel', names); ylabel('\tau_m [N m]'); ylim([-30 120]);
legend('\tau_1', '\tau_2', '\tau_3', 'Location', 'northwest');
title('Joint generalized forces due to F_E');
subplot(1,2,2); bar(TAU(1:3,:)'); grid on;
set(gca, 'XTickLabel', names); ylabel('n_0 [N m]'); ylim([-130 70]);
legend('n_{0x}', 'n_{0y}', 'n_{0z}', 'Location', 'southwest');
title('Base moment about O_B (f_{0z} = -20 N in all cases)');
print('-dpng', '-r150', 'Part3_Task4_torques.png');

%% Figure 3: chaser velocity during the capture
figure('Color','w');
plot(t, 1000*x(:,2), 'LineWidth', 2); grid on;
xlabel('t [s]'); ylabel('chaser velocity along z_B [mm/s]');
title('Cancellation of the residual velocity');
print('-dpng', '-r150', 'Part3_Task4_impulse.png');

save('results_P3_task4.mat', 'Q', 'TAU', 'RE', 'names', 'J_cap', 'v_final', 'travel');
fprintf('Results saved to results_P3_task4.mat\n');
