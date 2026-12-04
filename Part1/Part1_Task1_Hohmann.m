%% ORO27 - Final Project - PART 1, Task 1
% Two-impulse Hohmann transfer from the initial circular orbit
% (R1 = RP + Hm) to the circular parking orbit (R2 = RP + Hp).
% Computes dV1, dV2, the minimum total cost dVH and the transfer time tH.
%
% Internal units: km, s, rad. Results are also printed in m/s, mm/s and days.
% Required files in the same folder: pss_parameters.m, hohmann.m,
% vcirc.m, visviva.m
clear; clc;

P = pss_parameters();
H = hohmann(P.muP, P.R1, P.R2);

%% Independent check with the closed-form expressions from the lectures
% dV1 = sqrt(mu/R1)*( sqrt(2*R2/(R1+R2)) - 1 )
% dV2 = sqrt(mu/R2)*( 1 - sqrt(2*R1/(R1+R2)) )
dV1_check = sqrt(P.muP/P.R1)*(sqrt(2*P.R2/(P.R1+P.R2)) - 1);
dV2_check = sqrt(P.muP/P.R2)*(1 - sqrt(2*P.R1/(P.R1+P.R2)));
assert(abs(dV1_check - H.dV1) < 1e-15 && abs(dV2_check - H.dV2) < 1e-15, ...
       'Closed-form and vis-viva results do not match');

%% Print results
km2m = 1e3;  s2day = 1/86400;
fprintf('==== PART 1 - Task 1: Hohmann transfer ====\n');
fprintf('mu_P                  = %.6e km^3/s^2\n', P.muP);
fprintf('R1 (initial orbit)    = %.1f km\n', P.R1);
fprintf('R2 (parking orbit)    = %.1f km\n', P.R2);
fprintf('Ellipse: a_T = %.1f km,  e_T = %.6f\n', H.aT, H.eT);
fprintf('         r_apo = %.1f km, r_peri = %.1f km\n', max(P.R1,P.R2), min(P.R1,P.R2));
fprintf('\nVelocities:\n');
fprintf('  v_c1 (circular at R1) = %.4e m/s\n', H.vc1*km2m);
fprintf('  v_T1 (ellipse at R1)  = %.4e m/s\n', H.vT1*km2m);
fprintf('  v_T2 (ellipse at R2)  = %.4e m/s\n', H.vT2*km2m);
fprintf('  v_c2 (circular at R2) = %.4e m/s\n', H.vc2*km2m);
fprintf('\nImpulses (sign: + prograde, - retrograde):\n');
fprintf('  dV1 = %+.4e m/s = %+.4f mm/s\n', H.dV1*km2m, H.dV1*km2m*1e3);
fprintf('  dV2 = %+.4e m/s = %+.4f mm/s\n', H.dV2*km2m, H.dV2*km2m*1e3);
fprintf('  dVH = |dV1|+|dV2| = %.4e m/s = %.4f mm/s\n', H.dVH*km2m, H.dVH*km2m*1e3);
fprintf('\nTransfer time:\n');
fprintf('  tH = %.4e s = %.3f days = %.4f years\n', H.tH, H.tH*s2day, H.tH/P.year);

%% Summary table (useful for the report)
Quantity = {'dV1';'dV2';'dVH';'tH'};
Value    = [H.dV1*km2m*1e3; H.dV2*km2m*1e3; H.dVH*km2m*1e3; H.tH*s2day];
Unit     = {'mm/s';'mm/s';'mm/s';'days'};
if exist('table','file') || exist('table','builtin')   % 'table' exists in MATLAB only
    T = table(Quantity, Value, Unit);
    disp(T);
end

% Save results for the following tasks of Part 1
save('results_P1_task1.mat', 'P', 'H');
