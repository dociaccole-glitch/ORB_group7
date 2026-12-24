%% ORO27 - Final Project - PART 2, Task 6
% Nonlinear Keplerian propagation of the SAME impulsive rendezvous designed
% with HCW (dV_r,1 and dV_r,2 expressed in LVLH components), and comparison
% with the linear HCW solution.
%
%   - chaser: eq. (4), ode45, inertial frame, impulse dV_r,1 at t = 0;
%   - target A: rigid rotation, eqs. (8)-(11)  (NOT a Keplerian orbit);
%   - relative state in the LVLH frame of A: eqs. (17) and (19).
%
% A diagnostic run replaces the rigid target by a Keplerian circular one
% (angular rate nA) to separate the effect of the nonlinear gravity from the
% effect of the non-Keplerian target.
%
% Internal units: km, s, rad (velocities in mm/s in the printouts).
% Required files: part2_setup.m, twobody_ode.m (Part 1), hcw_propagate.m,
% hcw_stm.m, rendezvous_dv.m, lvlh_dcm.m, target_state.m,
% results_P1_task3.mat, pss_parameters.m
clear; clc; close all;

S  = part2_setup();
P  = S.P;  mu = S.mu;  n = S.nA;  Tr = P.Tr;
N  = 3001;
opts = odeset('RelTol',1e-12, 'AbsTol',[1e-9*ones(3,1); 1e-16*ones(3,1)]);

%% HCW design and nonlinear propagation
[dV1, dV2] = rendezvous_dv(n, Tr, S.rho0, S.rhod0);
X0 = [S.r0; S.v0 + S.C0.'*dV1];                    % dV1 is given in LVLH components
[T, X] = ode45(@(t,Y) twobody_ode(t, Y, mu), linspace(0, Tr, N), X0, opts);

[Rho, Rhod] = to_lvlh(P, S.thf, S.wP, T, X);       % relative state, rigid target
Xlin = hcw_propagate(n, [S.rho0; S.rhod0 + dV1], T);

% consistency of the initial relative state
assert(norm(Rho(1,:).' - S.rho0) < 1e-9 && norm(Rhod(1,:).' - (S.rhod0 + dV1)) < 1e-12, ...
       'Initial relative state mismatch between inertial and LVLH propagation');

%% Errors
dRho  = Rho  - Xlin(:,1:3);                        % nonlinear - linear
dRhod = Rhod - Xlin(:,4:6);
rhoF      = Rho(end,:).';                          % rho(Tr), target missed by this much
rhodMinus = Rhod(end,:).';
rhodPlus  = rhodMinus + dV2;                       % after the HCW terminal impulse
posErr = norm(rhoF);
velErr = norm(rhodPlus);

% analytical estimate of the residual acceleration of a rigid target
aRes = (S.wP^2 - n^2)*P.RP;                        % [km/s^2], radial (outward)

fprintf('==== PART 2 - Task 6: nonlinear Keplerian propagation ====\n');
fprintf('dV_r,1 = %.4f mm/s, dV_r,2 = %.4f mm/s (HCW design, Tr = %.0f d)\n', ...
        norm(dV1)*1e6, norm(dV2)*1e6, Tr/86400);
fprintf('\n                          HCW (linear)        nonlinear\n');
fprintf('rho(Tr-)  [km]    : [%+9.4f %+9.4f %+9.4f]  [%+9.4f %+9.4f %+9.4f]\n', Xlin(end,1:3), Rho(end,:));
fprintf('rhod(Tr-) [mm/s]  : [%+9.4f %+9.4f %+9.4f]  [%+9.4f %+9.4f %+9.4f]\n', Xlin(end,4:6)*1e6, Rhod(end,:)*1e6);
fprintf('\nFinal rendezvous position error |rho(Tr)|   = %.4f km (HCW: %.2e km)\n', posErr, norm(Xlin(end,1:3)));
fprintf('Final rendezvous velocity error |rhod(Tr+)| = %.4f mm/s (HCW: ~0)\n', velErr*1e6);
fprintf('   components rhod(Tr+) = [%+.4f %+.4f %+.4f] mm/s\n', rhodPlus*1e6);
fprintf('Max |rho_nl - rho_lin|   = %.4f km\n', max(vecnorm(dRho,2,2)));
fprintf('Max |rhod_nl - rhod_lin| = %.4f mm/s\n', max(vecnorm(dRhod,2,2))*1e6);
fprintf('\nResidual acceleration of the rigid target: (omegaP^2 - nA^2)*RP = %.3e km/s^2\n', aRes);
fprintf('   0.5*aRes*Tr^2 = %.4f km   aRes*Tr = %.4f mm/s  (compare with the errors above)\n', ...
        0.5*aRes*Tr^2, aRes*Tr*1e6);

%% Diagnostic: Keplerian circular target (rate nA), nonlinear gravity only
vAK     = cross([0;0;n], S.rA0);
omK     = [0; -n; 0];
rhodK0  = S.C0*(S.v0 - vAK) - cross(omK, S.rho0);
[dV1K, dV2K] = rendezvous_dv(n, Tr, S.rho0, rhodK0);
[TK, XK] = ode45(@(t,Y) twobody_ode(t, Y, mu), linspace(0, Tr, N), ...
                 [S.r0; S.v0 + S.C0.'*dV1K], opts);
[RhoK, RhodK] = to_lvlh(P, S.thf, n, TK, XK);
posErrK = norm(RhoK(end,:));
velErrK = norm(RhodK(end,:).' + dV2K);
fprintf('\nDiagnostic with a KEPLERIAN target (rate nA): |rho(Tr)| = %.4f km, |rhod(Tr+)| = %.4f mm/s\n', ...
        posErrK, velErrK*1e6);
fprintf('  -> the nonlinearity of the gravity field alone is negligible; the large error above\n');
fprintf('     comes from the rigid (non-Keplerian) target, i.e. omegaP ~= nA.\n');

%% Figures
td = T/86400;
cU = [0.00 0.40 0.85];   cC = [0.85 0.10 0.10];   cA = [0.95 0.65 0.05];

fig1 = figure('Name','Task 6: x-z trajectories','Color','w');
ax = axes(fig1); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax, Xlin(:,1), Xlin(:,3), '-',  'Color', cU, 'LineWidth', 2);
plot(ax, Rho(:,1),  Rho(:,3),  '--', 'Color', cC, 'LineWidth', 2);
plot(ax, S.rho0(1), S.rho0(3), 'ko', 'MarkerFaceColor','k', 'MarkerSize', 8);
plot(ax, 0, 0, 'p', 'MarkerSize', 15, 'MarkerFaceColor', cA, 'MarkerEdgeColor','k');
plot(ax, Rho(end,1), Rho(end,3), 's', 'Color', cC, 'MarkerFaceColor', cC, 'MarkerSize', 8);
set(ax, 'YDir', 'reverse');
xlabel(ax,'x (V-bar) [km]'); ylabel(ax,'z (R-bar) [km]');
title(ax, 'Rendezvous in the LVLH frame: HCW vs nonlinear Keplerian');
legend(ax, {'HCW (linear)','Nonlinear Keplerian','t = 0','Target A','Nonlinear, t = T_r'}, 'Location','best');
save_fig(fig1, 'Part2_Task6_xz');

fig2 = figure('Name','Task 6: relative state vs time','Color','w', 'Position', [100 100 1100 750]);
names = {'x','y','z'};
for k = 1:3
    subplot(3,2,2*k-1); hold on; grid on; box on;
    plot(td, Xlin(:,k), '-',  'Color', cU, 'LineWidth', 1.8);
    plot(td, Rho(:,k),  '--', 'Color', cC, 'LineWidth', 1.8);
    ylabel([names{k} ' [km]']);
    if k == 1, title('Relative position'); legend({'HCW','Nonlinear'}, 'Location','best'); end
    if k == 3, xlabel('t [days]'); end
    subplot(3,2,2*k); hold on; grid on; box on;
    plot(td, Xlin(:,3+k)*1e6, '-',  'Color', cU, 'LineWidth', 1.8);
    plot(td, Rhod(:,k)*1e6,   '--', 'Color', cC, 'LineWidth', 1.8);
    ylabel(['d' names{k} '/dt [mm/s]']);
    if k == 1, title('Relative velocity (before \DeltaV_{r,2})'); end
    if k == 3, xlabel('t [days]'); end
end
save_fig(fig2, 'Part2_Task6_time_histories');

fig3 = figure('Name','Task 6: linear vs nonlinear difference','Color','w', 'Position', [100 100 1000 420]);
subplot(1,2,1); hold on; grid on; box on;
plot(td, vecnorm(dRho,2,2), 'k-', 'LineWidth', 1.8);
plot(td, 0.5*aRes*(T.^2), 'r:', 'LineWidth', 1.5);
xlabel('t [days]'); ylabel('Position difference norm [km]');
title('Position difference'); legend({'Numerical','0.5 a_{res} t^2'}, 'Location','northwest');
subplot(1,2,2); hold on; grid on; box on;
plot(td, vecnorm(dRhod,2,2)*1e6, 'k-', 'LineWidth', 1.8);
plot(td, aRes*T*1e6, 'r:', 'LineWidth', 1.5);
xlabel('t [days]'); ylabel('Velocity difference norm [mm/s]');
title('Velocity difference'); legend({'Numerical','a_{res} t'}, 'Location','northwest');
save_fig(fig3, 'Part2_Task6_differences');

save('results_P2_task6.mat', 'T', 'X', 'Rho', 'Rhod', 'Xlin', 'dV1', 'dV2', 'rhoF', ...
     'rhodPlus', 'posErr', 'velErr', 'posErrK', 'velErrK', 'aRes');

%% Local functions
function [Rho, Rhod] = to_lvlh(P, thf, wT, T, X)
% TO_LVLH  Relative state of the chaser (inertial states X, one per row) in
% the LVLH frame of a target moving on a circle of radius RP with angular
% rate wT (rigid rim: wT = omegaP; Keplerian diagnostic: wT = nA).
omL  = [0; -wT; 0];
N    = numel(T);
Rho  = zeros(N,3);  Rhod = zeros(N,3);
for k = 1:N
    th  = thf + wT*T(k);
    rA  = P.RP*[cos(th); sin(th); 0];
    vA  = cross([0; 0; wT], rA);
    C   = lvlh_dcm(rA, vA);
    rho = C*(X(k,1:3).' - rA);
    Rho(k,:)  = rho.';
    Rhod(k,:) = (C*(X(k,4:6).' - vA) - cross(omL, rho)).';
end
end

function save_fig(fig, name)
% SAVE_FIG  Export figure as a 300-dpi PNG image.
try
    exportgraphics(fig, [name '.png'], 'Resolution', 300);
catch
    print(fig, [name '.png'], '-dpng', '-r300');
end
end
