%% ORO27 - Final Project - PART 2, Task 7
% Collision check with the physical disk before the rendezvous time.
%
% Disk model: rigid, zero-thickness disk of radius RP centred at the origin
% of the inertial frame, lying in the plane normal to its symmetry axis Z_P
% (planar x-y geometry used by eqs. (7)-(8)). For a point r = [x y z]':
%   in-plane radial clearance : dr = sqrt(x^2 + y^2) - RP
%   Euclidean distance to the disk: d = sqrt( max(dr,0)^2 + z^2 )
% The trajectory intersects the disk if dr <= 0 and z = 0 at some t < Tr.
% The disk is axisymmetric, so its rotation does not change the check.
% Both the HCW trajectory (mapped to inertial coordinates) and the
% nonlinear Keplerian trajectory are checked.
%
% Run Part2_Task6_Nonlinear.m first.
% Internal units: km, s, rad.
clear; clc; close all;

S = part2_setup();
P = S.P;  Tr = P.Tr;
assert(isfile('results_P2_task6.mat'), 'Run Part2_Task6_Nonlinear.m first.');
R = load('results_P2_task6.mat', 'T', 'X', 'Xlin');
T = R.T;  N = numel(T);

%% Inertial trajectories
rNl  = R.X(:,1:3);                                  % nonlinear Keplerian
rLin = zeros(N,3);                                  % HCW mapped to inertial
for k = 1:N
    [rA, vA] = target_state(P, S.thf, T(k));
    C = lvlh_dcm(rA, vA);
    rLin(k,:) = (rA + C.'*R.Xlin(k,1:3).').';
end

[dNl,  drNl ] = disk_clearance(rNl,  P.RP);
[dLin, drLin] = disk_clearance(rLin, P.RP);

%% Check the 3D distance at samples strictly before the rendezvous
idx = T < Tr;                                       % exclude contact at Tr
tol = 1e-9;                                         % contact tolerance [km]
minNl  = min(dNl(idx));
minLin = min(dLin(idx));
hit = (minNl <= tol) || (minLin <= tol);

fprintf('==== PART 2 - Task 7: collision check with the PSS disk ====\n');
fprintf('Max |z_I|: HCW %.2e km, nonlinear %.2e km\n', ...
        max(abs(rLin(:,3))), max(abs(rNl(:,3))));
fprintf('Initial radial clearance          = %.4f km (= Hp)\n', drNl(1));
fprintf('Minimum sampled 3D distance to the disk for t < Tr: HCW %.2f m, nonlinear %.4f km\n', ...
        minLin*1e3, minNl);
fprintf('3D distance at Tr: HCW %.2e km, nonlinear %.4f km\n', dLin(end), dNl(end));
if hit
    fprintf('RESULT: disk contact detected within %.1e km at a sample before Tr.\n', tol);
else
    fprintf('RESULT: no disk contact at any sample before Tr (tolerance %.1e km).\n', tol);
end
assert(~hit, 'Sampled 3D distance to the disk is within the contact tolerance before Tr');

%% Figures
td = T/86400;
fig1 = figure('Name','Task 7: radial clearance','Color','w');
ax = axes(fig1); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax, td, drLin, '-',  'Color', [0 0.4 0.85], 'LineWidth', 2);
plot(ax, td, drNl,  '--', 'Color', [0.85 0.1 0.1], 'LineWidth', 2);
yline(ax, 0, 'k-', 'Disk rim', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlabel(ax, 't [days]'); ylabel(ax, 'r - R_P [km]');
title(ax, 'Radial clearance from the rim of the PSS disk');
legend(ax, {'HCW (mapped to inertial)','Nonlinear Keplerian'}, 'Location','northeast');
save_fig(fig1, 'Part2_Task7_clearance');

fig2 = figure('Name','Task 7: top view near the rim','Color','w');
ax = axes(fig2); hold(ax,'on'); grid(ax,'on'); box(ax,'on'); axis(ax,'equal');
ang = linspace(0, 2*pi, 10001);                     % resolve the rim at the arrival zoom
fill(ax, P.RP*cos(ang), P.RP*sin(ang), [0.80 0.82 0.85], 'FaceAlpha', 0.65, 'EdgeColor', [0.25 0.25 0.25]);
plot(ax, rLin(:,1), rLin(:,2), '-',  'Color', [0 0.4 0.85], 'LineWidth', 2);
cNl = [0.85 0.1 0.1];
plot(ax, rNl(:,1), rNl(:,2), '--', 'Color', cNl, 'LineWidth', 2);

% Final separation from target A, distinct from the clearance to the disk.
[rAf, ~] = target_state(P, S.thf, Tr);
rNlf = rNl(end,:).';
dTarget = norm(rNlf - rAf);
mid = (rNlf + rAf)/2;
plot(ax, [rAf(1) rNlf(1)], [rAf(2) rNlf(2)], 'k--', ...
     'LineWidth', 1.3, 'HandleVisibility', 'off');
text(ax, mid(1) + 0.1, mid(2) + 0.2, sprintf('%.4f km', dTarget), ...
     'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'BackgroundColor', 'w');

% At Tr, the nearest point on the rim has the chaser's azimuth.
rRim = [P.RP * rNlf(1:2) / norm(rNlf(1:2)); 0];
dRim = norm(rNlf - rRim);
midRim = (rNlf + rRim)/2;
cRim = [0 0.45 0.32];
plot(ax, [rRim(1) rNlf(1)], [rRim(2) rNlf(2)], '-o', 'Color', cRim, ...
     'LineWidth', 1.6, 'MarkerIndices', 1, 'MarkerSize', 6, 'MarkerFaceColor', 'w');
text(ax, midRim(1) - 0.18, midRim(2) - 0.45, sprintf('%.4f km', dRim), ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
     'Color', cRim, 'FontWeight', 'bold', 'BackgroundColor', 'w');

plot(ax, rAf(1), rAf(2), 'p', 'MarkerSize', 14, 'MarkerFaceColor', [0.95 0.65 0.05], 'MarkerEdgeColor','k');
plot(ax, rNlf(1), rNlf(2), 's', 'MarkerSize', 8, 'MarkerFaceColor', cNl, 'MarkerEdgeColor', cNl);
rc = rAf(1:2).';                                    % centre on A at rendezvous
w  = 4;                                             % half-width [km], 8 x 8 km view
xlim(ax, rc(1) + w*[-1 1]);  ylim(ax, rc(2) + w*[-1 1]);
xlabel(ax, 'X_P [km]'); ylabel(ax, 'Y_P [km]');
title(ax, 'Top view near the rim (inertial frame, disk plane)');
legend(ax, {'PSS disk','HCW','Nonlinear Keplerian','Nearest rim point', ...
       'A at T_r','Nonlinear at T_r'}, 'Location','northeast');
save_fig(fig2, 'Part2_Task7_topview');

save('results_P2_task7.mat', 'T', 'drLin', 'drNl', 'dLin', 'dNl', 'minLin', 'minNl');

%% Local functions
function [d3, dr] = disk_clearance(r, RP)
% DISK_CLEARANCE  Distance of points r (N x 3) from a disk of radius RP in the
% plane z = 0 centred at the origin. dr: signed in-plane radial clearance,
% d3: Euclidean distance to the closed disk.
dr = hypot(r(:,1), r(:,2)) - RP;
d3 = hypot(max(dr, 0), r(:,3));
end

function save_fig(fig, name)
% SAVE_FIG  Export figure as a 300-dpi PNG image.
try
    exportgraphics(fig, [name '.png'], 'Resolution', 300);
catch
    print(fig, [name '.png'], '-dpng', '-r300');
end
end
