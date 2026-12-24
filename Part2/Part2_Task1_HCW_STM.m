%% ORO27 - Final Project - PART 2, Task 1
% HCW equations in state-space form and state transition matrix.
%
% Linearised dynamics (eq. 21, LVLH: x = V-bar, y = H-bar, z = R-bar inward):
%   xdd - 2 n zd           = fx
%   ydd + n^2 y            = fy
%   zdd + 2 n xd - 3 n^2 z = fz
% State X = [x y z xd yd zd]':   Xdot = A*X + B*f,   X(t) = Phi(t)*X(0)
% The analytical derivation is in the report (Part2_Report.pdf); here the
% closed-form Phi(t) of hcw_stm.m is VERIFIED numerically against expm(A*t).
%
% Internal units: km, s, rad.
% Required files: part2_setup.m, hcw_stm.m, lvlh_dcm.m, target_state.m,
% results_P1_task3.mat, pss_parameters.m
clear; clc;

S = part2_setup();
n = S.nA;

%% State-space matrices
A = [0    0    0    1    0    0;
     0    0    0    0    1    0;
     0    0    0    0    0    1;
     0    0    0    0    0    2*n;
     0   -n^2  0    0    0    0;
     0    0    3*n^2 -2*n 0   0];
B = [zeros(3); eye(3)];

%% Verification of the closed-form STM
tList = [1 10 45 90 180 365]*86400;             % [s]
errExpm = zeros(size(tList));
for k = 1:numel(tList)
    Phi_cf = hcw_stm(n, tList(k));
    Phi_ex = expm(A*tList(k));
    errExpm(k) = norm(Phi_cf - Phi_ex, 'fro')/norm(Phi_ex, 'fro');
end
errId    = norm(hcw_stm(n, 0) - eye(6), 'fro');
t1 = 30*86400;  t2 = 60*86400;                  % group property
errGroup = norm(hcw_stm(n, t1+t2) - hcw_stm(n, t2)*hcw_stm(n, t1), 'fro') ...
           /norm(hcw_stm(n, t1+t2), 'fro');
assert(all(errExpm < 1e-9) && errId == 0 && errGroup < 1e-9, ...
       'STM verification failed');

%% Print results
fprintf('==== PART 2 - Task 1: HCW state transition matrix ====\n');
fprintf('nA = sqrt(muP/RP^3) = %.6e rad/s  (period %.1f days)\n', n, 2*pi/n/86400);
fprintf('omegaP/nA           = %.6f  (HCW assumes omegaP ~ nA)\n', S.wP/n);
fprintf('\nA matrix eigenvalues (should be 0,0,0,0,+-i*n):\n'); disp(eig(A).');
fprintf('Relative error closed-form STM vs expm(A*t):\n');
for k = 1:numel(tList)
    fprintf('  t = %4.0f days : %.2e\n', tList(k)/86400, errExpm(k));
end
fprintf('||Phi(0) - I||_F             = %.2e\n', errId);
fprintf('Group property error         = %.2e\n', errGroup);

Tr  = S.P.Tr;
Phi = hcw_stm(n, Tr);
fprintf('\nPhi_rr(Tr) [-]:\n');   disp(Phi(1:3,1:3));
fprintf('Phi_rv(Tr) [s]:\n');    disp(Phi(1:3,4:6));
fprintf('Phi_vr(Tr) [1/s]:\n');  disp(Phi(4:6,1:3));
fprintf('Phi_vv(Tr) [-]:\n');    disp(Phi(4:6,4:6));
fprintf('n*Tr = %.4f rad -> Phi_rv is far from its singular times (see Task 4).\n', n*Tr);

save('results_P2_task1.mat', 'A', 'B', 'n', 'Phi', 'errExpm', 'tList');
