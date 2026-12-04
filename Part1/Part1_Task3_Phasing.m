%% ORO27 - Final Project - PART 1, Task 3
% Initial phasing angle thetaA0 of the assembly point A such that the
% spacecraft and A are angularly aligned at the end of the Hohmann transfer.
%
% Method:
%   - the spacecraft sweeps exactly pi rad during the transfer (half ellipse),
%     so thetaS(tH) = thetaS0 + pi;
%   - A moves rigidly with the disk: thetaA(tH) = thetaA0 + omegaP*tH;
%   - alignment thetaA(tH) = thetaS(tH) (mod 2*pi) gives
%         thetaA0 = thetaS0 + pi - omegaP*tH   (mod 2*pi)
%
% Internal units: km, s, rad. Results also in deg.
% Required files in the same folder: pss_parameters.m, hohmann.m,
% vcirc.m, visviva.m
clear; clc;

P = pss_parameters();
H = hohmann(P.muP, P.R1, P.R2);          % Task 1 results (tH)

%% Analytical phasing angle
dthS = pi;                               % angle swept by the spacecraft [rad]
dthA = P.omegaP*H.tH;                    % angle swept by A on the rim   [rad]

thetaS_f = P.thetaS0 + dthS;             % spacecraft angle at t = tH    [rad]
thetaA0  = mod(P.thetaS0 + dthS - dthA, 2*pi);   % in [0, 2*pi)
thetaA_f = thetaA0 + dthA;               % A angle at t = tH             [rad]

%% Verification with the position vectors, eqs. (7)-(8)
rs_f = P.R2*[cos(thetaS_f); sin(thetaS_f); 0];   % spacecraft at end of transfer
rA_f = P.RP*[cos(thetaA_f); sin(thetaA_f); 0];   % assembly point at t = tH

angErr = mod(thetaA_f - thetaS_f + pi, 2*pi) - pi;   % wrapped to [-pi, pi]
crossZ = rs_f(1)*rA_f(2) - rs_f(2)*rA_f(1);          % ~0 if collinear with O_P
gap    = norm(rs_f) - norm(rA_f);                    % radial gap [km]

assert(abs(angErr) < 1e-12, 'Phasing check failed: angular error too large');
assert(abs(gap - (P.Hp)) < 1e-9, 'Radial gap should equal Hp');

%% Print results
fprintf('==== PART 1 - Task 3: initial phasing angle ====\n');
fprintf('tH                         = %.4e s = %.3f days\n', H.tH, H.tH/86400);
fprintf('omegaP                     = %.6e rad/s\n', P.omegaP);
fprintf('Angle swept by spacecraft  = %.3f deg\n', rad2deg(dthS));
fprintf('Angle swept by A (omegaP*tH) = %.3f deg\n', rad2deg(dthA));
fprintf('thetaS0                    = %.3f deg\n', rad2deg(P.thetaS0));
fprintf('thetaS(tH)                 = %.3f deg (mod 360: %.3f)\n', ...
        rad2deg(thetaS_f), mod(rad2deg(thetaS_f),360));
fprintf('\nthetaA0 = thetaS0 + pi - omegaP*tH  (mod 2*pi)\n');
fprintf('thetaA0                    = %.6f rad = %.3f deg\n', thetaA0, rad2deg(thetaA0));
fprintf('thetaA(tH)                 = %.3f deg (mod 360: %.3f)\n', ...
        rad2deg(thetaA_f), mod(rad2deg(thetaA_f),360));
fprintf('\nCheck: angular error at tH = %.2e rad, cross product = %.2e km^2\n', angErr, crossZ);
fprintf('       radial gap spacecraft-rim = %.3f km (= Hp)\n', gap);
fprintf('Note: the solution is defined up to 2*pi*k; the value in [0, 2*pi) is adopted.\n');

%% Save results for the following tasks (plots of Task 4, Part 2)
Ph = struct('thetaA0',thetaA0,'thetaS_f',thetaS_f,'thetaA_f',thetaA_f, ...
            'dthS',dthS,'dthA',dthA);
save('results_P1_task3.mat', 'P', 'H', 'Ph');
