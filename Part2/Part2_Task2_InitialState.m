%% ORO27 - Final Project - PART 2, Task 2
% Initial relative state of the chaser with respect to the virtual target A
% at the completion of the Hohmann transfer, and uncontrolled HCW
% propagation over the rendezvous duration Tr.
%
%   rho0  = C_LI (r - rA)                          eq. (17)
%   rhod0 = C_LI (v - vA) - omega^L_{L/I} x rho0   eq. (19)
%
% Analytical expectation (chaser and A on the same radial line, R2 > RP):
%   rho0  = [0; 0; -Hp]            (R-bar points inward, chaser is OUTSIDE the rim)
%   rhod0 = [R2*(n2 - omegaP); 0; 0]
%
% Internal units: km, s, rad (velocities also in mm/s).
% Required files: part2_setup.m, hcw_propagate.m, hcw_stm.m, lvlh_dcm.m,
% target_state.m, results_P1_task3.mat, pss_parameters.m
clear; clc; close all;

S  = part2_setup();
P  = S.P;  n = S.nA;  Tr = P.Tr;
rho0 = S.rho0;  rhod0 = S.rhod0;

%% Checks against the analytical expectation
rhoAn  = [0; 0; -P.Hp];
rhodAn = [P.R2*(S.n2 - S.wP); 0; 0];
assert(norm(rho0 - rhoAn) < 1e-9, 'rho0 does not match [0;0;-Hp]');
assert(norm(rhod0 - rhodAn) < 1e-12, 'rhod0 does not match [R2(n2-omegaP);0;0]');
% i-hat must coincide with the target velocity direction (V-bar)
assert(norm(S.C0(1,:).' - S.vA0/norm(S.vA0)) < 1e-12, 'x axis is not along vA');

%% Uncontrolled HCW propagation
N  = 2001;
t  = linspace(0, Tr, N).';
Xu = hcw_propagate(n, [rho0; rhod0], t);

%% Print
fprintf('==== PART 2 - Task 2: initial relative state ====\n');
fprintf('Angle of chaser and A at t=0 : %.6f rad (%.3f deg)\n', S.thf, mod(rad2deg(S.thf),360));
fprintf('Chaser inertial r0 = [%.3f %.3f %.3f] km, |v0| = %.4f mm/s\n', S.r0, norm(S.v0)*1e6);
fprintf('Target inertial rA = [%.3f %.3f %.3f] km, |vA| = %.4f mm/s\n', S.rA0, norm(S.vA0)*1e6);
fprintf('\nrho0  = [%.6f %.6f %.6f] km\n', rho0);
fprintf('rhod0 = [%+.6f %+.6f %+.6f] mm/s\n', rhod0*1e6);
fprintf('  R2*(n2 - omegaP) = %+.6f mm/s  (n2 = %.4e < omegaP = %.4e rad/s)\n', ...
        rhodAn(1)*1e6, S.n2, S.wP);
fprintf('\nUncontrolled motion after Tr = %.0f days (HCW):\n', Tr/86400);
fprintf('  rho(Tr)  = [%+.4f %+.4f %+.4f] km\n', Xu(end,1:3));
fprintf('  rhod(Tr) = [%+.4f %+.4f %+.4f] mm/s\n', Xu(end,4:6)*1e6);

%% Figures
fig1 = figure('Name','Task 2: uncontrolled relative motion (3D)','Color','w');
ax = axes(fig1); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot3(ax, Xu(:,1), Xu(:,2), Xu(:,3), 'b-', 'LineWidth', 1.8);
plot3(ax, rho0(1), rho0(2), rho0(3), 'bo', 'MarkerFaceColor','b', 'MarkerSize', 8);
plot3(ax, Xu(end,1), Xu(end,2), Xu(end,3), 'bs', 'MarkerFaceColor','b', 'MarkerSize', 8);
plot3(ax, 0, 0, 0, 'p', 'MarkerSize', 14, 'MarkerFaceColor',[0.95 0.65 0.05], 'MarkerEdgeColor','k');
set(ax, 'ZDir', 'reverse');                 % R-bar points toward the PSS centre
xlabel(ax,'x (V-bar) [km]'); ylabel(ax,'y (H-bar) [km]'); zlabel(ax,'z (R-bar) [km]');
title(ax, sprintf('Uncontrolled HCW relative motion over %.0f days (LVLH)', Tr/86400));
legend(ax, {'Chaser (free)','Chaser, t = 0','Chaser, t = T_r','Target A (origin)'}, 'Location','best');
view(ax, 35, 25);

fig2 = figure('Name','Task 2: uncontrolled relative motion (x-z)','Color','w');
ax2 = axes(fig2); hold(ax2,'on'); grid(ax2,'on'); box(ax2,'on');
plot(ax2, Xu(:,1), Xu(:,3), 'b-', 'LineWidth', 1.8);
plot(ax2, rho0(1), rho0(3), 'bo', 'MarkerFaceColor','b', 'MarkerSize', 8);
plot(ax2, Xu(end,1), Xu(end,3), 'bs', 'MarkerFaceColor','b', 'MarkerSize', 8);
plot(ax2, 0, 0, 'p', 'MarkerSize', 14, 'MarkerFaceColor',[0.95 0.65 0.05], 'MarkerEdgeColor','k');
set(ax2, 'YDir', 'reverse');
xlabel(ax2,'x (V-bar) [km]'); ylabel(ax2,'z (R-bar) [km]');
title(ax2, 'Uncontrolled relative motion in the orbital plane (x-z)');
legend(ax2, {'Chaser (free)','t = 0','t = T_r','Target A'}, 'Location','best');

%% Save
save('results_P2_task2.mat', 'rho0', 'rhod0', 't', 'Xu');
save_fig(fig1, 'Part2_Task2_3D');
save_fig(fig2, 'Part2_Task2_xz');

%% Local functions
function save_fig(fig, name)
% SAVE_FIG  Export figure as a 300-dpi PNG image.
try
    exportgraphics(fig, [name '.png'], 'Resolution', 300);
catch
    print(fig, [name '.png'], '-dpng', '-r300');
end
end
