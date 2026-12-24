function S = part2_setup()
% PART2_SETUP  Common data of Part 2: loads the Part 1 results and builds
% the initial relative state of the chaser at the completion of the Hohmann
% transfer (time origin of the proximity manoeuvre).
%
% Required files in the same folder: results_P1_task3.mat (P, H, Ph) from
% Part1_Task3_Phasing.m, pss_parameters.m.
%
% Output struct S:
%   P, H, Ph      Part 1 data
%   mu, nA, n2, wP  gravitational parameter, HCW mean motion sqrt(mu/RP^3),
%                 parking-orbit mean motion, PSS rate
%   thf           angle of chaser and A at t = 0 [rad]
%   r0, v0        inertial chaser state on the parking orbit [km, km/s]
%   rA0, vA0      inertial target state [km, km/s]
%   C0            C_LI at t = 0
%   omL           angular velocity of LVLH wrt inertial, LVLH components [rad/s]
%   rho0, rhod0   initial relative state in LVLH [km, km/s]
dirHere = fileparts(mfilename('fullpath'));
% Part 1 functions and results live in the sibling folder ../Part1
dirP1 = fullfile(dirHere, '..', 'Part1');
if isfolder(dirP1), addpath(dirP1); end
f = fullfile(dirP1, 'results_P1_task3.mat');
if ~isfile(f), f = fullfile(dirHere, 'results_P1_task3.mat'); end   % fallback: same folder
assert(isfile(f), 'Run Part1/Part1_Task3_Phasing.m first: results_P1_task3.mat is missing.');
D  = load(f, 'P', 'H', 'Ph');
P  = D.P;  H = D.H;  Ph = D.Ph;

S.P = P;  S.H = H;  S.Ph = Ph;
S.mu = P.muP;
S.nA = sqrt(P.muP/P.RP^3);          % eq. (20)
S.n2 = sqrt(P.muP/P.R2^3);
S.wP = P.omegaP;

% angular alignment at the end of the Hohmann transfer (Part 1, Task 3)
assert(abs(mod(Ph.thetaA_f - Ph.thetaS_f + pi, 2*pi) - pi) < 1e-9, ...
       'Chaser and A are not aligned at the end of the Hohmann transfer.');
S.thf = Ph.thetaA_f;

u  = [cos(S.thf); sin(S.thf); 0];       % radial unit vector
tt = [-sin(S.thf); cos(S.thf); 0];      % prograde tangential unit vector

% chaser on the circular parking orbit R2 (after dV2 of the Hohmann)
S.r0 = P.R2*u;
S.v0 = sqrt(P.muP/P.R2)*tt;
% target A on the rim, eqs. (8)-(11) at t = 0
[S.rA0, S.vA0] = target_state(P, S.thf, 0);

S.C0  = lvlh_dcm(S.rA0, S.vA0);
S.omL = [0; -S.wP; 0];                  % eq. (18), LVLH components

% eqs. (17) and (19)
S.rho0  = S.C0*(S.r0 - S.rA0);
S.rhod0 = S.C0*(S.v0 - S.vA0) - cross(S.omL, S.rho0);
end
