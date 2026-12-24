%% ORO27 - Final Project - PART 2, Task 5
% Controlled and uncontrolled relative trajectories in the LVLH frame
% (target at the origin), in-plane (x-z) and out-of-plane (y) motion, time
% histories of relative position and velocity, and verification of the
% terminal conditions within the HCW approximation.
%
% Internal units: km, s, rad (velocities plotted in mm/s).
% Required files: part2_setup.m, hcw_propagate.m, hcw_stm.m,
% rendezvous_dv.m, lvlh_dcm.m, target_state.m, results_P1_task3.mat,
% pss_parameters.m
clear; clc; close all;

S  = part2_setup();
P  = S.P;  n = S.nA;  Tr = P.Tr;
[dV1, dV2] = rendezvous_dv(n, Tr, S.rho0, S.rhod0);

N  = 2001;
t  = linspace(0, Tr, N).';
td = t/86400;
Xu = hcw_propagate(n, [S.rho0; S.rhod0],       t);   % uncontrolled
Xc = hcw_propagate(n, [S.rho0; S.rhod0 + dV1], t);   % controlled (after dV1)
vEndPlus = Xc(end,4:6).' + dV2;                      % after dV2

%% Verification of the terminal conditions
fprintf('==== PART 2 - Task 5: terminal conditions (HCW) ====\n');
fprintf('Controlled:   rho(Tr)   = [%.2e %.2e %.2e] km\n', Xc(end,1:3));
fprintf('              rhod(Tr+) = [%.2e %.2e %.2e] mm/s\n', vEndPlus*1e6);
fprintf('Uncontrolled: rho(Tr)   = [%+.4f %+.4f %+.4f] km\n', Xu(end,1:3));
fprintf('Out-of-plane motion: max|y| = %.2e km (y0 = 0, yd0 = 0 -> y(t) = 0)\n', max(abs(Xc(:,2))));
assert(norm(Xc(end,1:3)) < 1e-9 && norm(vEndPlus) < 1e-15, 'Terminal conditions not met');

cU = [0.00 0.40 0.85];   cC = [0.85 0.10 0.10];   cA = [0.95 0.65 0.05];

%% Figure 1: 3D LVLH
fig1 = figure('Name','Task 5: 3D LVLH','Color','w');
ax = axes(fig1); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot3(ax, Xu(:,1), Xu(:,2), Xu(:,3), '--', 'Color', cU, 'LineWidth', 1.8);
plot3(ax, Xc(:,1), Xc(:,2), Xc(:,3), '-',  'Color', cC, 'LineWidth', 2.2);
plot3(ax, S.rho0(1), S.rho0(2), S.rho0(3), 'ko', 'MarkerFaceColor','k', 'MarkerSize', 8);
plot3(ax, Xu(end,1), Xu(end,2), Xu(end,3), 's', 'Color', cU, 'MarkerFaceColor', cU, 'MarkerSize', 8);
plot3(ax, 0, 0, 0, 'p', 'MarkerSize', 15, 'MarkerFaceColor', cA, 'MarkerEdgeColor','k');
set(ax, 'ZDir', 'reverse');
xlabel(ax,'x (V-bar) [km]'); ylabel(ax,'y (H-bar) [km]'); zlabel(ax,'z (R-bar) [km]');
title(ax, 'Relative trajectories in the LVLH frame of the target');
legend(ax, {'Uncontrolled','Controlled (\DeltaV_{r,1}, \DeltaV_{r,2})','Chaser at t = 0', ...
            'Uncontrolled at T_r','Target A (origin)'}, 'Location','best');
view(ax, 35, 25);
save_fig(fig1, 'Part2_Task5_3D');

%% Figure 2: in-plane (x-z) and out-of-plane (y)
fig2 = figure('Name','Task 5: in-plane and out-of-plane','Color','w', 'Position', [100 100 1100 450]);
subplot(1,2,1); hold on; grid on; box on;
plot(Xu(:,1), Xu(:,3), '--', 'Color', cU, 'LineWidth', 1.8);
plot(Xc(:,1), Xc(:,3), '-',  'Color', cC, 'LineWidth', 2.2);
plot(S.rho0(1), S.rho0(3), 'ko', 'MarkerFaceColor','k', 'MarkerSize', 8);
plot(0, 0, 'p', 'MarkerSize', 15, 'MarkerFaceColor', cA, 'MarkerEdgeColor','k');
set(gca, 'YDir', 'reverse');
xlabel('x (V-bar) [km]'); ylabel('z (R-bar) [km]');
title('In-plane motion (x-z)');
legend({'Uncontrolled','Controlled','t = 0','Target A'}, 'Location','best');
subplot(1,2,2); hold on; grid on; box on;
plot(td, Xu(:,2), '--', 'Color', cU, 'LineWidth', 1.8);
plot(td, Xc(:,2), '-',  'Color', cC, 'LineWidth', 2.2);
xlabel('t [days]'); ylabel('y (H-bar) [km]');
title('Out-of-plane motion (y)');
legend({'Uncontrolled','Controlled'}, 'Location','best');
save_fig(fig2, 'Part2_Task5_xz_y');

%% Figure 3: relative position and velocity components
names = {'x','y','z'};
fig3 = figure('Name','Task 5: time histories','Color','w', 'Position', [100 100 1100 750]);
for k = 1:3
    subplot(3,2,2*k-1); hold on; grid on; box on;
    plot(td, Xu(:,k), '--', 'Color', cU, 'LineWidth', 1.5);
    plot(td, Xc(:,k), '-',  'Color', cC, 'LineWidth', 1.8);
    ylabel([names{k} ' [km]']);
    if k == 1, title('Relative position'); legend({'Uncontrolled','Controlled'}, 'Location','best'); end
    if k == 3, xlabel('t [days]'); end

    subplot(3,2,2*k); hold on; grid on; box on;
    plot(td, Xu(:,3+k)*1e6, '--', 'Color', cU, 'LineWidth', 1.5);
    plot(td, Xc(:,3+k)*1e6, '-',  'Color', cC, 'LineWidth', 1.8);
    plot(0, Xc(1,3+k)*1e6, 'ko', 'MarkerFaceColor','k');                 % after dV1
    plot(td(end), vEndPlus(k)*1e6, 'ks', 'MarkerFaceColor','k');         % after dV2
    ylabel(['d' names{k} '/dt [mm/s]']);
    if k == 1, title('Relative velocity (dots: after \DeltaV_{r,1} and \DeltaV_{r,2})'); end
    if k == 3, xlabel('t [days]'); end
end
save_fig(fig3, 'Part2_Task5_time_histories');

save('results_P2_task5.mat', 't', 'Xu', 'Xc', 'dV1', 'dV2', 'vEndPlus');

%% Local functions
function save_fig(fig, name)
% SAVE_FIG  Export figure as a 300-dpi PNG image.
try
    exportgraphics(fig, [name '.png'], 'Resolution', 300);
catch
    print(fig, [name '.png'], '-dpng', '-r300');
end
end
