%% ORO27 - Final Project - PART 2, Tasks 3 and 4
% Two-impulse HCW rendezvous with the virtual target and delta-V budget.
%
%   rho(Tr) = Phi_rr*rho0 + Phi_rv*(rhod0 + dV1) = 0
%   dV1     = -Phi_rv^{-1}*Phi_rr*rho0 - rhod0
%   dV2     = -[Phi_vr*rho0 + Phi_vv*(rhod0 + dV1)]    (cancels rhod(Tr-))
%   dVr     = |dV1| + |dV2|,      dVtot = dVH + dVr   (dVH from Part 1)
%
% Task 4 also investigates the influence of the duration Tr (sweep).
% Internal units: km, s, rad. Velocities are printed in mm/s.
% Required files: part2_setup.m, hcw_stm.m, rendezvous_dv.m, lvlh_dcm.m,
% target_state.m, results_P1_task3.mat, pss_parameters.m
clear; clc; close all;

S = part2_setup();
P = S.P;  H = S.H;  n = S.nA;  Tr = P.Tr;

%% Rendezvous manoeuvre for the prescribed Tr = 90 days
[dV1, dV2, vMinus] = rendezvous_dv(n, Tr, S.rho0, S.rhod0);
dVr1  = norm(dV1);  dVr2 = norm(dV2);
dVr   = dVr1 + dVr2;                     % eq. (26)
dVH   = H.dVH;                           % Part 1, Task 1
dVtot = dVH + dVr;

%% Verification of the terminal conditions (within HCW)
Phi = hcw_stm(n, Tr);
rhoEnd      = Phi(1:3,1:3)*S.rho0 + Phi(1:3,4:6)*(S.rhod0 + dV1);
rhodEndPlus = Phi(4:6,1:3)*S.rho0 + Phi(4:6,4:6)*(S.rhod0 + dV1) + dV2;
assert(norm(rhoEnd) < 1e-9 && norm(rhodEndPlus) < 1e-15, ...
       'Terminal rendezvous conditions not satisfied');

fprintf('==== PART 2 - Tasks 3-4: two-impulse rendezvous (Tr = %.0f days) ====\n', Tr/86400);
fprintf('rho0  = [%.4f %.4f %.4f] km\n', S.rho0);
fprintf('rhod0 = [%+.4f %+.4f %+.4f] mm/s\n', S.rhod0*1e6);
fprintf('\ndV_r,1 (LVLH) = [%+.4f %+.4f %+.4f] mm/s, |dV_r,1| = %.4f mm/s\n', dV1*1e6, dVr1*1e6);
fprintf('rhod(Tr-)     = [%+.4f %+.4f %+.4f] mm/s\n', vMinus*1e6);
fprintf('dV_r,2 (LVLH) = [%+.4f %+.4f %+.4f] mm/s, |dV_r,2| = %.4f mm/s\n', dV2*1e6, dVr2*1e6);
fprintf('\ndV_r  = |dV_r,1| + |dV_r,2| = %.4f mm/s\n', dVr*1e6);
fprintf('dV_H  (Part 1)              = %.4f mm/s\n', dVH*1e6);
fprintf('dV_tot = dV_H + dV_r        = %.4f mm/s\n', dVtot*1e6);
fprintf('\nCheck: |rho(Tr)| = %.2e km, |rhod(Tr+)| = %.2e mm/s\n', norm(rhoEnd), norm(rhodEndPlus)*1e6);

%% Task 4: influence of the rendezvous duration
daysSel = [10 20 30 45 60 90 120 180 365 730 1000];
fprintf('\nInfluence of Tr (dV in mm/s):\n');
fprintf('   Tr[d]    |dV1|     |dV2|     dV_r    dV_tot\n');
for k = 1:numel(daysSel)
    [a, b] = rendezvous_dv(n, daysSel(k)*86400, S.rho0, S.rhod0);
    fprintf('  %6.0f  %8.4f  %8.4f  %8.4f  %8.4f\n', daysSel(k), norm(a)*1e6, ...
            norm(b)*1e6, (norm(a)+norm(b))*1e6, (dVH + norm(a)+norm(b))*1e6);
end

warning('off','MATLAB:nearlySingularMatrix');   % y-channel Phi_rv is singular at n*Tr = k*pi (y = 0 here)
warning('off','MATLAB:singularMatrix');
days = linspace(10, 1200, 1191).';
dVs  = zeros(numel(days), 3);
for k = 1:numel(days)
    [a, b] = rendezvous_dv(n, days(k)*86400, S.rho0, S.rhod0);
    dVs(k,:) = [norm(a), norm(b), norm(a) + norm(b)];
end
[dVmin, kMin] = min(dVs(:,3));
fprintf('\nMinimum of dV_r in [10, 1200] days: %.4f mm/s at Tr = %.0f days (n*Tr = %.2f rad)\n', ...
        dVmin*1e6, days(kMin), n*days(kMin)*86400);
fprintf('Phi_rv (in-plane) becomes singular at n*Tr = 0 and n*Tr ~ 8.87 rad (~%.0f days).\n', ...
        8.87/n/86400);
fprintf('Beyond a few tens of days the HCW/rigid-target assumptions degrade (see Task 6).\n');

%% Figure: delta-V versus Tr
fig = figure('Name','Task 4: dV vs Tr','Color','w');
ax = axes(fig); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
semilogy(ax, days, dVs(:,1)*1e6, 'b-', 'LineWidth', 1.5);
semilogy(ax, days, dVs(:,2)*1e6, 'r-', 'LineWidth', 1.5);
semilogy(ax, days, dVs(:,3)*1e6, 'k-', 'LineWidth', 2);
semilogy(ax, days, (dVH + dVs(:,3))*1e6, 'k--', 'LineWidth', 1.5);
set(ax, 'YScale', 'log');
xline(ax, Tr/86400, ':', 'T_r = 90 d', 'HandleVisibility', 'off');
xlabel(ax, 'Rendezvous duration T_r [days]'); ylabel(ax, '\DeltaV [mm/s]');
title(ax, 'Influence of the rendezvous duration (HCW, two impulses)');
legend(ax, {'|\DeltaV_{r,1}|','|\DeltaV_{r,2}|','\DeltaV_r','\DeltaV_{tot} = \DeltaV_H + \DeltaV_r'}, ...
       'Location','northeast');
xlim(ax, [0 1200]);
save_fig(fig, 'Part2_Task4_dV_vs_Tr');

save('results_P2_task34.mat', 'dV1', 'dV2', 'vMinus', 'dVr1', 'dVr2', 'dVr', 'dVH', ...
     'dVtot', 'days', 'dVs');

%% Local functions
function save_fig(fig, name)
% SAVE_FIG  Export figure as a 300-dpi PNG image.
try
    exportgraphics(fig, [name '.png'], 'Resolution', 300);
catch
    print(fig, [name '.png'], '-dpng', '-r300');
end
end
