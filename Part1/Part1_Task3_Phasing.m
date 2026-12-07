%% ORO27 - Final Project - PART 1, Task 3
% Departure phasing and waiting time such that the spacecraft and assembly
% point A are angularly aligned at the end of the Hohmann transfer.
%
% Method:
%   - the spacecraft sweeps exactly pi rad during the transfer (half ellipse),
%     so thetaS(tw+tH) = thetaS_d + pi;
%   - A moves rigidly with the disk: thetaA(tw+tH) = thetaA_d + omegaP*tH;
%   - alignment gives phi = thetaA_d - thetaS_d = pi - omegaP*tH (mod 2*pi);
%   - thetaS0 = pi/4 and thetaA0 = 0 are given; both bodies move during tw.
%
% Internal units: km, s, rad. Results also in deg.
% Required files in the same folder: pss_parameters.m, hohmann.m,
% vcirc.m, visviva.m
clear; clc;

taskDir = fileparts(mfilename('fullpath'));
P = pss_parameters();
H = hohmann(P.muP, P.R1, P.R2);          % Task 1 results (tH)

%% Analytical phasing angle and waiting time
dthS = pi;                               % angle swept by the spacecraft [rad]
dthA = P.omegaP*H.tH;                    % angle swept by A on the rim   [rad]

thetaA0 = 0;                            % given initial assembly point angle [rad]
n1 = sqrt(P.muP/P.R1^3);                % spacecraft rate during the wait [rad/s]
phi = pi - dthA;                        % required thetaA_d - thetaS_d [rad]
assert(P.omegaP > n1, 'This waiting-time expression requires omegaP > n1');
tw = mod(P.thetaS0 + phi - thetaA0, 2*pi)/(P.omegaP - n1);

thetaS_d = P.thetaS0 + n1*tw;            % spacecraft angle at departure [rad]
thetaA_d = thetaA0 + P.omegaP*tw;        % A angle at departure [rad]
thetaS_f = thetaS_d + dthS;             % spacecraft angle at tw + tH [rad]
thetaA_f = thetaA_d + dthA;             % A angle at tw + tH [rad]

%% Verification with the position vectors, eqs. (7)-(8)
rs_f = P.R2*[cos(thetaS_f); sin(thetaS_f); 0];   % spacecraft at end of transfer
rA_f = P.RP*[cos(thetaA_f); sin(thetaA_f); 0];   % assembly point at tw + tH

angErr = mod(thetaA_f - thetaS_f + pi, 2*pi) - pi;   % wrapped to [-pi, pi]
crossZ = rs_f(1)*rA_f(2) - rs_f(2)*rA_f(1);          % ~0 if collinear with O_P
gap    = norm(rs_f) - norm(rA_f);                    % radial gap [km]

assert(abs(angErr) < 1e-12, 'Phasing check failed: angular error too large');
assert(abs(gap - (P.Hp)) < 1e-9, 'Radial gap should equal Hp');

%% Print results
fprintf('==== PART 1 - Task 3: phasing and waiting time ====\n');
fprintf('tH                         = %.4e s = %.3f days\n', H.tH, H.tH/86400);
fprintf('omegaP                     = %.6e rad/s\n', P.omegaP);
fprintf('Angle swept by spacecraft  = %.3f deg\n', rad2deg(dthS));
fprintf('Angle swept by A (omegaP*tH) = %.3f deg\n', rad2deg(dthA));
fprintf('thetaS0                    = %.3f deg\n', rad2deg(P.thetaS0));
fprintf('thetaS(tw+tH)              = %.3f deg (mod 360: %.3f)\n', ...
        rad2deg(thetaS_f), mod(rad2deg(thetaS_f),360));
fprintf('\nInitial assembly point angle (given):\n');
fprintf('thetaA0                    = %.6f rad = %.3f deg\n', thetaA0, rad2deg(thetaA0));
fprintf('phi = thetaA_d - thetaS_d   = %+.3f deg\n', rad2deg(mod(phi+pi,2*pi)-pi));
fprintf('tw                         = %.4e s = %.3f days\n', tw, tw/86400);
fprintf('thetaS_d                   = %.3f deg\n', mod(rad2deg(thetaS_d),360));
fprintf('thetaA_d                   = %.3f deg\n', mod(rad2deg(thetaA_d),360));
fprintf('thetaA(tw+tH)              = %.3f deg (mod 360: %.3f)\n', ...
        rad2deg(thetaA_f), mod(rad2deg(thetaA_f),360));
fprintf('\nCheck: angular error at tw+tH = %.2e rad, cross product = %.2e km^2\n', angErr, crossZ);
fprintf('       radial gap spacecraft-rim = %.3f km (= Hp)\n', gap);
fprintf('Note: tw is the first non-negative departure window (omegaP > n1).\n');

%% Save results for the following tasks (Task 4, Task 5, Part 2)
Ph = struct('thetaA0',thetaA0,'thetaS_f',thetaS_f,'thetaA_f',thetaA_f, ...
            'dthS',dthS,'dthA',dthA,'phi',phi,'tw',tw,'n1',n1, ...
            'thetaS_d',thetaS_d,'thetaA_d',thetaA_d);
save(fullfile(taskDir, 'results_P1_task3.mat'), 'P', 'H', 'Ph');
