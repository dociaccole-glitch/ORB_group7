%% ORO27 - Final Project - PART 1, Task 2
% Orbital angular velocities of the spacecraft on the initial (R1) and final
% parking (R2) circular orbits, compared with the angular velocity of the
% rotating PSS (omegaP = 2*pi/TP).
%
% Baseline: reuses pss_parameters.m and hohmann.m from Task 1.
% For a circular orbit the angular rate is the mean motion
%   n = v_c / r = sqrt(mu/r^3)
% (same reasoning as Lab 2, Exercise 1: ratio of angular rates between two
% circular orbits, n1/n2 = (R2/R1)^(3/2)).
%
% Internal units: km, s, rad. Results also in deg/day and orbital periods in days.
clear; clc;

P = pss_parameters();
H = hohmann(P.muP, P.R1, P.R2);          % Task 1 results (vc1, vc2, tH, ...)

%% Angular velocities
n1 = H.vc1/P.R1;                         % initial orbit mean motion  [rad/s]
n2 = H.vc2/P.R2;                         % parking orbit mean motion  [rad/s]
wP = P.omegaP;                           % PSS rotation rate          [rad/s]

% Independent check with n = sqrt(mu/r^3) and with the Lab 2 ratio
assert(abs(n1 - sqrt(P.muP/P.R1^3)) < 1e-18 && abs(n2 - sqrt(P.muP/P.R2^3)) < 1e-18, ...
       'Mean motion check failed');
assert(abs(n1/n2 - (P.R2/P.R1)^(3/2)) < 1e-12, 'Angular-rate ratio check failed');

%% Periods
T1 = 2*pi/n1;                            % initial orbit period  [s]
T2 = 2*pi/n2;                            % parking orbit period  [s]
TP = P.TP;                               % PSS rotation period   [s]

%% Comparison with the PSS
% Relative angular velocity of the spacecraft with respect to the rotating
% disk (both rotate about +Z, prograde). dn < 0 means the disk is FASTER than
% the spacecraft, i.e. the assembly point gains on it. The synodic period is
% the time needed for the relative angle to change by one full revolution.
dn1 = n1 - wP;   Tsyn1 = 2*pi/abs(dn1);
dn2 = n2 - wP;   Tsyn2 = 2*pi/abs(dn2);

% Keplerian angular velocity of a free particle orbiting exactly at the rim
nRim = sqrt(P.muP/P.RP^3);

%% Print results
rad2degday = 180/pi*86400;  s2day = 1/86400;
fprintf('==== PART 1 - Task 2: orbital angular velocities ====\n');
fprintf('                        omega [rad/s]    omega [deg/day]   period [days]\n');
fprintf('Initial orbit  (R1)     %.6e     %10.6f       %10.3f\n', n1, n1*rad2degday, T1*s2day);
fprintf('Parking orbit  (R2)     %.6e     %10.6f       %10.3f\n', n2, n2*rad2degday, T2*s2day);
fprintf('PSS rotation  (omegaP)  %.6e     %10.6f       %10.3f\n', wP, wP*rad2degday, TP*s2day);

fprintf('\nRatios:\n');
fprintf('  n2/n1      = %.6f   (= (R1/R2)^(3/2))\n', n2/n1);
fprintf('  n1/omegaP  = %.4f\n', n1/wP);
fprintf('  n2/omegaP  = %.4f\n', n2/wP);

fprintf('\nRelative angular velocity spacecraft - PSS:\n');
fprintf('  n1 - omegaP = %+.6e rad/s  -> synodic period %.1f days (%.2f years)\n', dn1, Tsyn1*s2day, Tsyn1/P.year);
fprintf('  n2 - omegaP = %+.6e rad/s  -> synodic period %.1f days (%.2f years)\n', dn2, Tsyn2*s2day, Tsyn2/P.year);
if dn1 < 0 && dn2 < 0
    fprintf('  -> omegaP > n1, n2: the PSS rotates FASTER than both orbits,\n');
    fprintf('     so the assembly point drifts AHEAD of the spacecraft.\n');
end

fprintf('\nKeplerian rate at the rim r = RP: n_rim = %.6e rad/s (n_rim/omegaP = %.4f)\n', nRim, nRim/wP);
fprintf('  rim speed omegaP*RP = %.4e m/s  vs  circular speed at RP = %.4e m/s\n', ...
        wP*P.RP*1e3, vcirc(P.muP,P.RP)*1e3);
fprintf('  -> the rim moves faster than a free orbit there: the assembly point is NOT\n');
fprintf('     on a Keplerian orbit (relevant for the rendezvous in Part 2).\n');

fprintf('\nAngles swept during the Hohmann transfer (tH = %.3f days):\n', H.tH*s2day);
fprintf('  spacecraft on transfer ellipse : 180.000 deg (by definition)\n');
fprintf('  assembly point on PSS rim      : %.3f deg  (omegaP*tH)\n', wP*H.tH*180/pi);

%% Plot: comparison of angular velocities
figure('Name','Part 1 - Task 2: angular velocities');
vals = [n1 n2 nRim wP]*rad2degday;
bar(vals);
set(gca,'XTickLabel',{'Initial orbit R_1','Parking orbit R_2','Free orbit at R_P','PSS \omega_P'});
ylabel('Angular velocity [deg/day]');
title('Orbital angular velocities vs PSS rotation rate');
grid on;  ylim([0 1.15*max(vals)]);
for k = 1:numel(vals)
    text(k, vals(k), sprintf('%.4f', vals(k)), ...
         'HorizontalAlignment','center','VerticalAlignment','bottom');
end

% Save results for the following tasks (Task 3 phasing uses n1, n2, omegaP)
W = struct('n1',n1,'n2',n2,'nRim',nRim,'omegaP',wP,'T1',T1,'T2',T2, ...
           'dn1',dn1,'dn2',dn2,'Tsyn1',Tsyn1,'Tsyn2',Tsyn2);
save('results_P1_task2.mat', 'P', 'H', 'W');
