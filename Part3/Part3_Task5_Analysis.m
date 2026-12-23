%% ORO27 - Final Project - PART 3, Task 5
% Quantitative support to the comments of Task 5:
%   5.1  configurations minimising / maximising the joint torque demand
%   5.2  transmission of the base reactions tau_0 to the PSS
%   5.3  same capture with the arm on a free-floating servicer
%
% Requires results_P3_task2.mat.
% Functions used: system_jacobian.m, link_mass_matrix.m, fk.m
% Outputs: results_P3_task5.mat, Part3_Task5_torquemap.png,
%          Part3_Task5_freefloating.png

clear; close all; clc
load('results_P3_task2.mat', 'A', 'K');

Fc = 20;  dtc = 0.5;  m_ch = 500;  v_res = 0.02;
FE = [0;0;-Fc];  wE = [0;0;0;FE];
qg = K.qg;

%% 5.1  Torque demand over the whole (q2,q3) space
% q1 has no influence, since F_E is parallel to the axis of J1.
n = 361;                                  % 1 deg step
q2 = linspace(-pi, pi, n);  q3 = linspace(-pi, pi, n);
[Q2, Q3] = meshgrid(q2, q3);
T2 = Fc*(A.l(2)*sin(Q2) + A.l(3)*sin(Q2+Q3));
T3 = Fc*A.l(3)*sin(Q2+Q3);
Tn = sqrt(T2.^2 + T3.^2);

% check of the closed form against N'*w on random configurations
for k = 1:50
    q = 2*pi*rand(1,3) - pi;
    S = system_jacobian(q, A);
    tau = S.JE'*wE;
    taum = Fc*[0; A.l(2)*sin(q(2)) + A.l(3)*sin(q(2)+q(3)); ...
               A.l(3)*sin(q(2)+q(3))];
    assert(norm(tau(7:9) - taum) < 1e-10);
end

Tmax = max(Tn(:));
[imax, jmax] = find(Tn > Tmax - 1e-6);
[imin, jmin] = find(Tn < 1e-6);
fprintf('max |tau_m| = %.2f N m, max |tau2| = %.2f, max |tau3| = %.2f\n', ...
        Tmax, max(abs(T2(:))), max(abs(T3(:))));
fprintf('  attained at (q2,q3) [deg]:\n');
fprintf('    (%5.0f, %5.0f)\n', [q2(jmax(:)); q3(imax(:))]*180/pi);
fprintf('min |tau_m| = %.2e N m, attained at (q2,q3) [deg]:\n', min(Tn(:)));
fprintf('    (%5.0f, %5.0f)\n', [q2(jmin(:)); q3(imin(:))]*180/pi);

% all the inverse solutions that reach D
ql = qg(2);  qm = qg(2)+qg(3);            % absolute link angles of qg
Qik = [ pi/2,  ql, qm - ql;
        pi/2,  qm, ql - qm;
       -pi/2, -ql, ql - qm;
       -pi/2, -qm, qm - ql];
fprintf('\nConfigurations reaching D:\n');
fprintf('     q1       q2       q3    |r_E-D|[m]   tau2    tau3   |tau_m|\n');
for k = 1:4
    S = system_jacobian(Qik(k,:), A);
    tau = S.JE'*wE;
    fprintf('%8.4f %8.4f %8.4f  %9.2e %7.2f %7.2f %8.2f\n', Qik(k,:), ...
            norm(S.rE - A.D(:)), tau(8), tau(9), norm(tau(7:9)));
end

figure('Color','w');
contourf(Q2*180/pi, Q3*180/pi, Tn, 20); colorbar; hold on;
plot(qg(2)*180/pi, qg(3)*180/pi, 'wp', 'MarkerSize', 14, 'MarkerFaceColor', 'w');
plot(K.q0(2)*180/pi, K.q0(3)*180/pi, 'ws', 'MarkerSize', 10, 'MarkerFaceColor', 'w');
text(qg(2)*180/pi+6, qg(3)*180/pi, 'q_g', 'Color', 'w');
text(K.q0(2)*180/pi+6, K.q0(3)*180/pi, 'q_0', 'Color', 'w');
xlabel('q_2 [deg]'); ylabel('q_3 [deg]');
title('|\tau_m| [N m] due to F_E');
print('-dpng', '-r150', 'Part3_Task5_torquemap.png');

%% 5.2  Base reactions transmitted to the PSS
G = 6.67430e-11;  R_P = 1400e3;  m_P = 1e14;  T_P = 4*365.25*86400;
w_P = 2*pi/T_P;
S = system_jacobian(qg, A);
tau = S.JE'*wE;
n0 = tau(1:3);  f0 = tau(4:6);
I_P  = m_P*R_P^2/4;                       % diametral inertia of the disk
dV_P = norm(f0)*dtc/m_P;
dW_P = norm(n0)*dtc/I_P;
a_c  = w_P^2*R_P;
fprintf('\nBase load in qg: n0 = [%.2f %.2f %.2f] N m, f0 = [%.2f %.2f %.2f] N\n', n0, f0);
fprintf('PSS velocity change         = %.2e m/s\n', dV_P);
fprintf('PSS angular velocity change = %.2e rad/s (omega_P = %.2e rad/s)\n', dW_P, w_P);
fprintf('Rim centripetal acceleration = %.2e m/s^2\n', a_c);
fprintf('Point-mass gravity at rim    = %.2e m/s^2\n', G*m_P/R_P^2);
fprintf('Rotation of F_B during capture = %.2e rad\n', w_P*dtc);

%% 5.3  Arm mounted on a free-floating servicer
% The servicer is NOT defined in the assignment. ASSUMPTION: same cube as the
% target module (side a0), with mass Ms as a parameter; reference Ms = 500 kg.
% Capture with joints locked, system initially at rest.
Ms_ref = 500;
Ms = [logspace(2, 6, 81), 1e14];
tau_ff = zeros(3, numel(Ms));  J_req = zeros(1, numel(Ms));
z = [0;0;1];
for k = 1:numel(Ms)
    M  = link_mass_matrix(qg, A, Ms(k));
    H  = S.N'*M*S.N;
    H0 = H(1:6,1:6);  H0m = H(1:6,7:9);
    J0 = S.JE(:,1:6); Jm  = S.JE(:,7:9);
    Jstar = Jm - J0*(H0\H0m);             % generalized Jacobian of E
    tau_ff(:,k) = Jstar'*wE;
    % mobility of E along z_B due to base motion, and required impulse
    Wz = z'*(J0(4:6,:)*(H0\J0(4:6,:)'))*z;
    J_req(k) = v_res/(1/m_ch + Wz);
end
% check: an infinitely heavy servicer gives back the fixed-base case
assert(norm(tau_ff(:,end) - tau(7:9)) < 1e-6);
assert(abs(J_req(end) - m_ch*v_res) < 1e-6);

M  = link_mass_matrix(qg, A, Ms_ref);
H  = S.N'*M*S.N;
H0 = H(1:6,1:6);  H0m = H(1:6,7:9);  Hm = H(7:9,7:9);
Hstar = Hm - H0m'*(H0\H0m);
assert(all(eig((H+H')/2) > 0));
Jstar = S.JE(:,7:9) - S.JE(:,1:6)*(H0\H0m);
tau_ref = Jstar'*wE;
u0dot   = H0\(S.JE(:,1:6)'*wE);           % base acceleration, joints locked
Wz = z'*(S.JE(4:6,1:6)*(H0\S.JE(4:6,1:6)'))*z;
J_ref = v_res/(1/m_ch + Wz);
v_rel_same = -v_res + Fc*dtc*(1/m_ch + Wz);

fprintf('\nFree-floating servicer, Ms = %d kg, configuration qg:\n', Ms_ref);
H0, H0m, Hstar, Jstar
fprintf('base angular acceleration [rad/s^2] = [%.4f %.4f %.4f]\n', u0dot(1:3));
fprintf('base linear acceleration  [m/s^2]   = [%.4f %.4f %.4f]\n', u0dot(4:6));
fprintf('joint torques, fixed base    = [%.2f %.2f %.2f] N m\n', tau(7:9));
fprintf('joint torques, free-floating = [%.2f %.2f %.2f] N m\n', tau_ref);
fprintf('impulse to stop the relative motion = %.3f N s (fixed base %.1f)\n', J_ref, m_ch*v_res);
fprintf('relative velocity with 20 N, 0.5 s  = %+.4f m/s (was %+.4f)\n', v_rel_same, -v_res);

figure('Color','w', 'Position', [100 100 1100 420]);
Mp = Ms(1:end-1);
subplot(1,2,1);
semilogx(Mp, tau_ff(2,1:end-1), 'b', Mp, tau_ff(3,1:end-1), 'r', 'LineWidth', 2);
hold on; grid on;
semilogx(Mp, tau(8)*ones(size(Mp)), 'b--', Mp, tau(9)*ones(size(Mp)), 'r--');
xlabel('servicer mass M_s [kg]'); ylabel('[N m]');
legend('\tau_2 free-floating', '\tau_3 free-floating', '\tau_2 fixed', ...
       '\tau_3 fixed', 'Location', 'east');
title('Joint torques due to F_E in q_g');
subplot(1,2,2);
semilogx(Mp, J_req(1:end-1), 'k', 'LineWidth', 2); hold on; grid on;
semilogx(Mp, m_ch*v_res*ones(size(Mp)), 'k--');
xlabel('servicer mass M_s [kg]'); ylabel('[N s]');
legend('free-floating', 'fixed base', 'Location', 'southeast');
title('Impulse needed to cancel v_{res}');
print('-dpng', '-r150', 'Part3_Task5_freefloating.png');

save('results_P3_task5.mat', 'Qik', 'dV_P', 'dW_P', 'Ms_ref', 'H0', 'H0m', ...
     'Hstar', 'Jstar', 'tau_ref', 'J_ref', 'v_rel_same', 'u0dot');
fprintf('Results saved to results_P3_task5.mat\n');
