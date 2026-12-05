%% ORO27 - Final Project - PART 1, Task 6
% Constants of motion from the numerical propagation of Task 5.
% Run Task 5 first, then run this script from the folder containing
% results_P1_task5.mat. No other Task 5 functions are needed here.
% Units: km, s, rad; all vectors are inertial and PSS-centred.
clear; clc; close all;

inputFile = 'results_P1_task5.mat';
assert(isfile(inputFile), 'Run Task 5 first: results_P1_task5.mat is missing.');
S = load(inputFile, 'P', 'H', 'Num');
P = S.P; H = S.H; Num = S.Num;
mu = P.muP;
outDir = fullfile(pwd, 'outputs_P1_task6');
if ~isfolder(outDir), mkdir(outDir); end

%% States before/after the impulses and the two unpowered arcs
tH = Num.tH_num;
t1 = Num.T1(:); X1 = Num.X1;
t2 = Num.T2(:); X2 = Num.X2;
X0 = Num.X0(:).';                       % before the first impulse
assert(size(X1,2)==6 && size(X2,2)==6 && numel(X0)==6, ...
       'Expected state rows [rx ry rz vx vy vz].');
assert(numel(t1)==size(X1,1) && numel(t2)==size(X2,1), ...
       'Time and state arrays have inconsistent lengths.');
assert(all(isfinite([t1; t2; X1(:); X2(:); X0(:)])) && mu>0, ...
       'States and times must be finite, and mu must be positive.');
timeTol = max(1e-6, 100*eps(max(1,abs(tH))));
assert(abs(t1(1))<=timeTol && abs(t2(1)-tH)<=timeTol, ...
       'Expected arc 1 to start at zero and arc 2 at tH_num.');
assert(all(diff(t1)>0) && all(diff(t2)>0), 'Times must increase on each arc.');

% With a prescribed output grid, ode45 may return the event state only in
% its event outputs, which Task 5 does not save separately in Num.
% If necessary recover the pre-burn arrival state from X2(1,:).
% Task 5 uses v_plus = v_minus + H.dV2 * v_minus/|v_minus|.
% The burn preserves the velocity direction (and does not reverse it).
if abs(t1(end)-tH)>timeTol
    assert(t1(end)<tH, 'Transfer samples extend beyond the arrival event.');
    vPlus = X2(1,4:6);
    assert(norm(vPlus)>0 && norm(vPlus)-H.dV2>0, ...
           'Cannot recover the arrival velocity from the signed second burn.');
    Xminus = [X2(1,1:3), vPlus-H.dV2*vPlus/norm(vPlus)];
    t1 = [t1; tH];
    X1 = [X1; Xminus];
else
    t1(end) = tH;
end
t2(1) = tH;

%% Evaluate the invariants independently on each unpowered arc
C0 = invariants(X0, mu);
C1 = invariants(X1, mu);
C2 = invariants(X2, mu);
D1 = conservationErrors(C1);
D2 = conservationErrors(C2);

% Duplicate times deliberately retain both sides of each impulsive jump.
% The initial circular orbit is represented by its state at t=0 minus.
% No fictitious initial coast is added to Task 5's simulation.
t = [0; t1; t2];
C.energy = [C0.energy; C1.energy; C2.energy];
C.h = [C0.h; C1.h; C2.h];
C.e = [C0.e; C1.e; C2.e];
C.hnorm = vecnorm(C.h,2,2);
C.enorm = vecnorm(C.e,2,2);
days = t/86400;

%% Analytical reference values (initial circle, transfer ellipse, final circle)
Theory.energy = -mu./(2*[P.R1, H.aT, P.R2]);
Theory.hnorm = sqrt(mu*[P.R1, H.aT*(1-H.eT^2), P.R2]);
Theory.enorm = [0, H.eT, 0];
% The departure is the apoapsis: the transfer e-vector points opposite r0.
Theory.eTransfer = -H.eT*X0(1:3)/norm(X0(1:3));

%% Figure 1: specific orbital energy and conservation error
fig1 = figure('Name','Task 6: specific orbital energy','Color','w');
subplot(2,1,1);
plot(days,C.energy,'LineWidth',1.4); grid on; box on;
ylabel('\epsilon [km^2/s^2]');
title('Specific orbital energy');
markBurns(tH);
subplot(2,1,2);
plotDrift(t1,D1.energyRelative,t2,D2.energyRelative);
ylabel('|\epsilon-\epsilon_0|/|\epsilon_0|');
title('Conservation error, referenced separately on each unpowered arc');
markBurns(tH);

%% Figure 2: specific angular momentum (vector and magnitude)
fig2 = figure('Name','Task 6: specific angular momentum','Color','w');
subplot(2,1,1);
ph = plot(days,C.h,'LineWidth',1.2); hold on;
pm = plot(days,C.hnorm,'k--','LineWidth',1.1);
grid on; box on; ylabel('h [km^2/s]');
title('Specific angular momentum');
legend([ph(:);pm],{'h_x','h_y','h_z','||h||'},'Location','best');
markBurns(tH);
subplot(2,1,2);
plotDrift(t1,D1.hRelative,t2,D2.hRelative);
ylabel('||h-h_0||/||h_0||');
title('Vector conservation error on each unpowered arc');
markBurns(tH);

%% Figure 3: eccentricity vector and its conservation error
fig3 = figure('Name','Task 6: eccentricity vector','Color','w');
subplot(2,1,1);
pe = plot(days,C.e,'LineWidth',1.2); hold on;
pm = plot(days,C.enorm,'k--','LineWidth',1.1);
grid on; box on; ylabel('e [-]'); title('Eccentricity vector');
legend([pe(:);pm],{'e_x','e_y','e_z','||e||'},'Location','best');
markBurns(tH);
subplot(2,1,2);
plotDrift(t1,D1.eAbsolute,t2,D2.eAbsolute);
ylabel('||e-e_0|| [-]');
title('Absolute vector error (also defined for a circular orbit)');
markBurns(tH);

%% Numerical summary: drift within arcs, and jumps at the impulses
summary = sprintf(['PART 1 - TASK 6: KEPLERIAN CONSTANTS OF MOTION\n' ...
    'Units: km, s. Transfer time: %.9f days\n\n' ...
    'Analytical values: initial circle / transfer ellipse / final circle\n' ...
    'Energy [km^2/s^2]: %+.12e  %+.12e  %+.12e\n' ...
    '|h| [km^2/s]:      %.12e  %.12e  %.12e\n' ...
    'Eccentricity [-]:  %.12e  %.12e  %.12e\n' ...
    'Transfer e-vector: [%+.12e %+.12e %+.12e]\n\n'], ...
    tH/86400, Theory.energy, Theory.hnorm, Theory.enorm, Theory.eTransfer);
summary = [summary, sprintf(['Maximum conservation errors (each arc uses its own initial state)\n' ...
    '                                Transfer          Parking\n' ...
    'Relative energy drift:          %.6e      %.6e\n' ...
    'Relative angular momentum drift: %.6e      %.6e\n' ...
    'Absolute eccentricity-vector drift: %.6e   %.6e\n\n'], ...
    max(D1.energyRelative),max(D2.energyRelative), ...
    max(D1.hRelative),max(D2.hRelative),max(D1.eAbsolute),max(D2.eAbsolute))];
jump1 = [C1.energy(1)-C0.energy, C1.h(1,:)-C0.h, C1.e(1,:)-C0.e];
jump2 = [C2.energy(1)-C1.energy(end), C2.h(1,:)-C1.h(end,:), C2.e(1,:)-C1.e(end,:)];
summary = [summary, sprintf(['Impulsive changes (after minus before)\n' ...
    'Burn 1: delta energy = %+.12e km^2/s^2\n' ...
    '        delta h = [%+.12e %+.12e %+.12e] km^2/s\n' ...
    '        delta e = [%+.12e %+.12e %+.12e]\n' ...
    'Burn 2: delta energy = %+.12e km^2/s^2\n' ...
    '        delta h = [%+.12e %+.12e %+.12e] km^2/s\n' ...
    '        delta e = [%+.12e %+.12e %+.12e]\n'], jump1, jump2)];
fprintf('%s',summary);
fid = fopen(fullfile(outDir,'task6_summary.txt'),'w');
assert(fid>=0, 'Cannot create the summary file.');
fprintf(fid,'%s',summary); fclose(fid);

%% Save figures and numerical results
figs = [fig1 fig2 fig3];
names = {'task6_energy','task6_angular_momentum','task6_eccentricity'};
for k = 1:numel(figs)
    axs = findall(figs(k), 'Type', 'axes');

for j = 1:numel(axs)
    % Numeri e linee degli assi in nero
    axs(j).XColor = 'k';
    axs(j).YColor = 'k';

    % Etichette degli assi in nero
    axs(j).XLabel.Color = 'k';
    axs(j).YLabel.Color = 'k';
    axs(j).Title.Color = 'k';
end
    exportgraphics(figs(k),fullfile(outDir,[names{k} '.png']),'Resolution',200);
    exportgraphics(figs(k),fullfile(outDir,[names{k} '.pdf']),'ContentType','vector');
    savefig(figs(k),fullfile(outDir,[names{k} '.fig']));
end
save(fullfile(outDir,'results_P1_task6.mat'), ...
     'P','H','t','C','C0','C1','C2','D1','D2','Theory','jump1','jump2');
fprintf('\nFigures and results saved in: %s\n',outDir);

%% Local functions
function C = invariants(X,mu)
    r = X(:,1:3); v = X(:,4:6);
    radius = vecnorm(r,2,2);
    assert(all(radius>0), 'Position magnitude must be nonzero.');
    C.energy = sum(v.^2,2)/2 - mu./radius;
    C.h = cross(r,v,2);
    C.e = cross(v,C.h,2)/mu - r./radius;
    C.hnorm = vecnorm(C.h,2,2);
    C.enorm = vecnorm(C.e,2,2);
end

function D = conservationErrors(C)
    D.energyRelative = abs(C.energy-C.energy(1))/abs(C.energy(1));
    D.hRelative = vecnorm(C.h-C.h(1,:),2,2)/norm(C.h(1,:));
    % A relative error divided by |e(0)| is unsuitable for circular orbits.
    D.eAbsolute = vecnorm(C.e-C.e(1,:),2,2);
end

function plotDrift(t1,d1,t2,d2)
    % The floor only makes exact zero visible on a logarithmic axis.
    % The saved arrays and printed maxima retain the actual errors.
    semilogy(t1/86400,max(d1,1e-18),'b-', ...
             t2/86400,max(d2,1e-18),'r-','LineWidth',1.1);
    grid on; box on; xlabel('t [days]');
    legend('Transfer arc','Parking arc','Location','best');
end

function markBurns(tH)
    xline(0,':','\DeltaV_1','HandleVisibility','off');
    xline(tH/86400,':','\DeltaV_2','HandleVisibility','off');
end
