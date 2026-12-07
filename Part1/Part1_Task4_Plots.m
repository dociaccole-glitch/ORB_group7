%% ORO27 - Final Project - PART 1, Task 4
% Mission geometry visualization:
%   1) Full 3D view of the transfer;
%   2) Top-down view (X_P-Y_P plane with out-of-plane +Z_P symbol);
%   3) 3D close-up at arrival (t = t_H) showing the radial gap H_p.
%
% Input : results_P1_task3.mat (P, H, Ph) from Part1_Task3_Phasing.m
% Output: Part1_Task4_3D.png, Part1_Task4_TopView.png, Part1_Task4_Zoom3D.png
% Internal units: km, s, rad.
% Figure times are measured from Hohmann departure, at mission time t = tw.

clear; clc; close all;

%% 1. Load Mission Data
taskDir = fileparts(mfilename('fullpath'));
load(fullfile(taskDir, 'results_P1_task3.mat'), 'P', 'H', 'Ph');

G.thS0 = Ph.thetaS_d;    % spacecraft angle at departure [rad]
G.thSf = Ph.thetaS_f;    % spacecraft angle at t = t_H    [rad]
G.thA0 = Ph.thetaA_d;    % assembly point angle at departure [rad]
G.thAf = Ph.thetaA_f;    % assembly point angle at t = t_H[rad]

G.rs0 = P.R1 * [cos(G.thS0), sin(G.thS0), 0];
G.rsf = P.R2 * [cos(G.thSf), sin(G.thSf), 0];
G.rA0 = P.RP * [cos(G.thA0), sin(G.thA0), 0];
G.rAf = P.RP * [cos(G.thAf), sin(G.thAf), 0];

%% 2. Hohmann Transfer Trajectory & Consistency Checks
pT   = H.aT * (1 - H.eT^2);              % semi-latus rectum [km]
nu   = linspace(pi, 2*pi, 400);          % apoapsis -> periapsis
rT   = pT ./ (1 + H.eT * cos(nu));       % orbital radius along transfer [km]
angT = (G.thS0 + pi) + nu;              % polar angle (omega + nu) [rad]
G.xT = rT .* cos(angT);
G.yT = rT .* sin(angT);

assert(abs(rT(1) - P.R1) < 1e-6 && abs(rT(end) - P.R2) < 1e-6, ...
       'Ellipse radii do not match R1 / R2.');
assert(norm([G.xT(1) - G.rs0(1),   G.yT(1) - G.rs0(2)])   < 1e-6, ...
       'Transfer start does not match spacecraft initial position.');
assert(norm([G.xT(end) - G.rsf(1), G.yT(end) - G.rsf(2)]) < 1e-6, ...
       'Transfer end does not match spacecraft final position.');

lim  = 1.12 * P.R1;      % axis framing around the orbital plane [km]
az3D = -125;             % 3D azimuth [deg]
el3D = 38;               % 3D elevation [deg]

%% 3. Figure 1: Full 3D View
f1   = figure('Name', 'Task 4 - 3D view', 'Color', 'w', 'Position', [60 60 1180 790]);
ax1  = axes(f1);
lgd1 = plot_geometry(ax1, P, G, 'full3D');

set(ax1, 'XLim', lim*[-1 1], 'YLim', lim*[-1 1], 'ZLim', [-0.15 1.05]*P.R1, 'FontSize', 13);
view(ax1, az3D, el3D);
camzoom(ax1, 1.03);
title(ax1, sprintf('Planetary Sunshade assembly: orbital transfer (t_{ H} = %.1f days)', H.tH/86400), ...
      'FontSize', 16);
subtitle(ax1, 'Time measured from Hohmann departure');

drawnow;
center_3d_axis_labels(ax1, az3D, el3D, 430, 360, 400);
lgd1.Position(1) = ax1.Position(1) + 0.5*(ax1.Position(3) - lgd1.Position(3));
lgd1.Position(2) = lgd1.Position(2) - 0.025;

save_fig(f1, fullfile(taskDir, 'Part1_Task4_3D'));

%% 4. Figure 2: Top-Down View (X_P-Y_P Plane)
f2  = figure('Name', 'Task 4 - top view', 'Color', 'w', 'Position', [90 60 1180 790]);
ax2 = axes(f2);
plot_geometry(ax2, P, G, 'top');

set(ax2, 'XLim', lim*[-1 1], 'YLim', lim*[-1 1], 'ZLim', [-50 50], 'FontSize', 13);
view(ax2, 2);
title(ax2, 'Top view (X_P-Y_P plane)', 'FontSize', 16);
subtitle(ax2, 'Time measured from Hohmann departure');

save_fig(f2, fullfile(taskDir, 'Part1_Task4_TopView'));

%% 5. Figure 3: 3D Close-Up at Arrival (t = t_H)
f3   = figure('Name', 'Task 4 - 3D zoom', 'Color', 'w', 'Position', [120 60 1180 790]);
ax3  = axes(f3);
lgd3 = plot_geometry(ax3, P, G, 'zoom');

rMid = 0.5 * (G.rsf + G.rAf);
w    = 50;                                         % half-window size [km]
set(ax3, 'XLim', rMid(1) + w*[-1 1], ...
         'YLim', rMid(2) + w*[-1 1], ...
         'ZLim', [-25 25], ...
         'FontSize', 13);
view(ax3, az3D, el3D);
camzoom(ax3, 1.04);
title(ax3, '3D close-up at arrival (t = t_{ H}): spacecraft S aligned with assembly point A', ...
      'FontSize', 16);
subtitle(ax3, 'Time measured from Hohmann departure');

drawnow;
center_3d_axis_labels(ax3, az3D, el3D, 13.5, 10.5, 11.0);
lgd3.Position(1) = ax3.Position(1) + ax3.Position(3) - lgd3.Position(3) - 0.025;

save_fig(f3, fullfile(taskDir, 'Part1_Task4_Zoom3D'));

%% 6. Console Summary
fprintf('==== PART 1 - Task 4: plot data ====\n');
fprintf('R1 = %.1f km, R2 = %.1f km, RP = %.1f km\n', P.R1, P.R2, P.RP);
fprintf('Transfer ellipse: a = %.1f km, e = %.6f\n', H.aT, H.eT);
fprintf('Plot time t=0 is departure, after tw = %.3f days on the initial orbit.\n', Ph.tw/86400);
fprintf('Spacecraft S angle : %.3f deg (t=0)  ->  %.3f deg (t=tH)\n', ...
        rad2deg(G.thS0), mod(rad2deg(G.thSf), 360));
fprintf('Assembly point A   : %.3f deg (t=0)  ->  %.3f deg (t=tH)\n', ...
        rad2deg(G.thA0), mod(rad2deg(G.thAf), 360));
fprintf('Figures saved as Part1_Task4_*.png\n');

%% ========================================================================
%  Local Functions
%  ========================================================================
function lgd = plot_geometry(ax, P, G, mode)
% PLOT_GEOMETRY  Draw the mission geometry on axes ax.
%   mode: 'full3D' -> 3D view with 2-column top legend
%         'top'    -> 2D top-down view with external legend & +Z_P symbol
%         'zoom'   -> 3D close-up at t = t_H showing the radial gap H_p

hold(ax, 'on');
th = linspace(0, 2*pi, 720);
z0 = zeros(size(th));

% Color palette
cDisk = [0.80 0.82 0.85];   % PSS disk (light gray)
cI    = [0.00 0.40 0.85];   % initial orbit (cobalt blue)
cP    = [0.68 0.00 0.75];   % parking orbit (violet/magenta)
cT    = [0.85 0.10 0.10];   % Hohmann transfer (crimson red)
cA    = [0.95 0.65 0.05];   % assembly point path (amber/gold)
cDV1  = [0.05 0.05 0.05];   % impulse 1 (black)
cDV2  = [0.00 0.52 0.45];   % impulse 2 (deep teal)

is3D   = strcmp(mode, 'full3D');
isTop  = strcmp(mode, 'top');
isFull = is3D || isTop;
isZoom = strcmp(mode, 'zoom');

% 1. PSS disk, circular orbits, and Hohmann transfer arc
hDisk = fill3(ax, P.RP*cos(th), P.RP*sin(th), z0, cDisk, ...
              'FaceAlpha', 0.65, 'EdgeColor', [0.25 0.25 0.25], 'LineWidth', 1.2);
if isFull
    hOrb1 = plot3(ax, P.R1*cos(th), P.R1*sin(th), z0, '--', 'Color', cI, 'LineWidth', 1.8);
end
hOrb2 = plot3(ax, P.R2*cos(th), P.R2*sin(th), z0, '--', 'Color', cP, 'LineWidth', 1.9);
hHohm = plot3(ax, G.xT, G.yT, zeros(size(G.xT)), '-', 'Color', cT, 'LineWidth', 2.6);

% 2. Path of assembly point A along the PSS rim
thArc  = linspace(G.thA0, G.thAf, 300);
hPathA = plot3(ax, P.RP*cos(thArc), P.RP*sin(thArc), zeros(size(thArc)), ...
               '-', 'Color', cA, 'LineWidth', 3.8);

% 3. Initial/final radial lines, velocity impulses, and t = 0 markers (full views)
if isFull
    Ls = 0.38 * P.R1;

    % Departure (t = 0)
    plot3(ax, [0 G.rA0(1)], [0 G.rA0(2)], [0 0], ':', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off');
    plot3(ax, [0 G.rs0(1)], [0 G.rs0(2)], [0 0], ':', 'Color', [0.45 0.45 0.45], 'HandleVisibility', 'off');

    tg0  = [-sin(G.thS0), cos(G.thS0), 0];
    er0  = [ cos(G.thS0), sin(G.thS0), 0];
    hDV1 = quiver3(ax, G.rs0(1), G.rs0(2), 0, -Ls*tg0(1), -Ls*tg0(2), 0, 0, ...
                   'Color', cDV1, 'LineWidth', 3.4, 'MaxHeadSize', 1.05);
    if is3D
        tip1 = G.rs0 - Ls*tg0 + 115*er0;
        text(ax, tip1(1), tip1(2), 95, '\DeltaV_1', 'Color', cDV1, ...
             'FontSize', 13, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
    else
        midDV1 = G.rs0 - 0.50*Ls*tg0 + 65*er0;
        text(ax, midDV1(1), midDV1(2), 20, '\DeltaV_1', 'Color', cDV1, ...
             'FontSize', 14, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    end

    hA0 = plot3(ax, G.rA0(1), G.rA0(2), 0, 's', 'MarkerSize', 10, 'MarkerFaceColor', cA, ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
    hS0 = plot3(ax, G.rs0(1), G.rs0(2), 0, 'o', 'MarkerSize', 9, 'MarkerFaceColor', cI, ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1.2);

    % Arrival (t = t_H)
    plot3(ax, [0 G.rAf(1)], [0 G.rAf(2)], [0 0], '--', 'Color', [0.25 0.25 0.25], 'HandleVisibility', 'off');

    tgf  = [-sin(G.thSf), cos(G.thSf), 0];
    erf  = [ cos(G.thSf), sin(G.thSf), 0];
    hDV2 = quiver3(ax, G.rsf(1), G.rsf(2), 0, -Ls*tgf(1), -Ls*tgf(2), 0, 0, ...
                   'Color', cDV2, 'LineWidth', 3.4, 'MaxHeadSize', 1.05);
    if is3D
        tip2 = G.rsf - Ls*tgf + 135*erf;
        text(ax, tip2(1), tip2(2), 95, '\DeltaV_2', 'Color', cDV2, ...
             'FontSize', 13, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
    else
        midDV2 = G.rsf - 0.50*Ls*tgf - 28*erf;
        text(ax, midDV2(1), midDV2(2), 25, '\DeltaV_2', 'Color', cDV2, ...
             'FontSize', 14, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    end
end

% 4. Final markers at t = t_H
hAf = plot3(ax, G.rAf(1), G.rAf(2), 0, 's', 'MarkerSize', 10, 'MarkerFaceColor', [0.85 0.33 0.10], ...
            'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
hSf = plot3(ax, G.rsf(1), G.rsf(2), 0, 'o', 'MarkerSize', 9, 'MarkerFaceColor', cT, ...
            'MarkerEdgeColor', 'k', 'LineWidth', 1.2);

% 5. Close-up annotations (zoom view)
if isZoom
    plot3(ax, [G.rAf(1) G.rsf(1)], [G.rAf(2) G.rsf(2)], [0 0], '--', ...
          'Color', [0.15 0.15 0.15], 'LineWidth', 1.6, 'HandleVisibility', 'off');
    er = G.rsf / norm(G.rsf);
    et = [-er(2), er(1), 0];

    posA = G.rAf - 2.8*er - 1.9*et;
    text(ax, posA(1), posA(2), 4.2, 'A(t_{ H})', ...
         'FontSize', 13, 'FontWeight', 'bold', 'Color', [0.65 0.22 0.05], ...
         'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

    posGap = 0.5*(G.rAf + G.rsf) + 1.5*er + 1.8*et;
    text(ax, posGap(1), posGap(2), 2.2, sprintf('H_p = %.0f km', P.Hp), ...
         'FontSize', 13, 'FontWeight', 'bold', 'Color', [0.15 0.15 0.15], ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

    posS = G.rsf + 2.8*er - 0.9*et;
    text(ax, posS(1), posS(2), 1.8, 'S(t_{ H})', ...
         'FontSize', 13, 'FontWeight', 'bold', 'Color', cT, ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
end

% 6. PSS-centered reference frame (full views)
if isFull
    Lxy = 0.42 * P.R1;
    quiver3(ax, 0, 0, 0, Lxy, 0, 0, 0, 'r', 'LineWidth', 1.6, 'MaxHeadSize', 0.55, 'HandleVisibility', 'off');
    quiver3(ax, 0, 0, 0, 0, Lxy, 0, 0, 'g', 'LineWidth', 1.6, 'MaxHeadSize', 0.55, 'HandleVisibility', 'off');

    if is3D
        text(ax, 1.05*Lxy, -0.02*Lxy, 42, 'X_P', 'FontSize', 12, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
        text(ax, 0.04*Lxy, 1.03*Lxy, 42, 'Y_P', 'FontSize', 12, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
        text(ax, -0.04*Lxy, 0.03*Lxy, 25, 'O_P', 'FontSize', 12, 'FontWeight', 'bold', ...
             'VerticalAlignment', 'bottom');
    else
        text(ax, 1.05*Lxy, 0, 20, 'X_P', 'FontSize', 13, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        text(ax, 0, 1.05*Lxy, 20, 'Y_P', 'FontSize', 13, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        text(ax, -0.025*Lxy, -0.025*Lxy, 20, 'O_P', 'FontSize', 13, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    end

    % Z_P axis: 3D conical arrow + out-of-plane circled dot in top view
    Lz    = 0.58 * P.R1;
    hCone = 0.07 * P.R1;
    rCone = 0.022 * P.R1;
    plot3(ax, [0 0], [0 0], [0 Lz - hCone], 'b-', 'LineWidth', 1.8, 'HandleVisibility', 'off');

    [phiC, zC] = meshgrid(linspace(0, 2*pi, 32), [0 1]);
    Xc = rCone * (1 - zC) .* cos(phiC);
    Yc = rCone * (1 - zC) .* sin(phiC);
    Zc = (Lz - hCone) + hCone * zC;
    surf(ax, Xc, Yc, Zc, 'FaceColor', 'b', 'EdgeColor', 'none', 'HandleVisibility', 'off');

    if is3D
        text(ax, -0.026*P.R1, -0.036*P.R1, Lz - 0.02*P.R1, 'Z_P', ...
             'Color', 'b', 'FontSize', 12, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    else
        plot3(ax, 0, 0, 18, 'o', 'MarkerSize', 11, 'MarkerEdgeColor', 'b', ...
              'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot3(ax, 0, 0, 19, '.', 'MarkerSize', 11, 'Color', 'b', 'HandleVisibility', 'off');
        text(ax, 0.04*Lxy, 0.04*Lxy, 20, 'Z_P', 'Color', 'b', 'FontSize', 13, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    end
end

% 7. Axes formatting & legend
grid(ax, 'on');
box(ax, 'on');
daspect(ax, [1 1 1]);
xlabel(ax, 'X_P [km]', 'FontSize', 14, 'HorizontalAlignment', 'center');
ylabel(ax, 'Y_P [km]', 'FontSize', 14, 'HorizontalAlignment', 'center');
zlabel(ax, 'Z_P [km]', 'FontSize', 14, 'HorizontalAlignment', 'center');

if isFull
    h = [hDisk, hOrb1, hOrb2, hHohm, hA0, hAf, hPathA, hS0, hSf, hDV1, hDV2];
    n = {'PSS disk', ...
         'Initial orbit', ...
         'Parking orbit', ...
         'Hohmann transfer', ...
         'Assembly point A at t = 0', ...
         'Assembly point A at t = t_{ H}', ...
         'Path of A on the rim', ...
         'Spacecraft at t = 0', ...
         'Spacecraft at t = t_{ H}', ...
         '\DeltaV_1', ...
         '\DeltaV_2'};
    if is3D
        n{5} = [n{5} '     '];   % widen column gap in 2-column legend
        lgd  = legend(ax, h, n, 'Location', 'north', 'NumColumns', 2, 'FontSize', 12.8);
    else
        lgd  = legend(ax, h, n, 'Location', 'eastoutside', 'FontSize', 12.5);
    end
else
    h = [hDisk, hOrb2, hHohm, hAf, hPathA, hSf];
    n = {'PSS disk', ...
         'Parking orbit', ...
         'Hohmann transfer', ...
         'Assembly point A at t = t_{ H}', ...
         'Path of A on the rim', ...
         'Spacecraft S at t = t_{ H}'};
    lgd = legend(ax, h, n, 'Location', 'northeast', 'FontSize', 12.8);
end

set(lgd, 'Color', [1 1 1], 'EdgeColor', [0.7 0.7 0.7]);
hold(ax, 'off');
end

function center_3d_axis_labels(ax, azDeg, elDeg, offX, offY, offZ)
% CENTER_3D_AXIS_LABELS  Center 3D axis labels at the midpoint of each
% represented axis range, offset orthogonally to the screen projection.
xl = ax.XLim; yl = ax.YLim; zl = ax.ZLim;
xm = mean(xl); ym = mean(yl); zm = mean(zl);

az = deg2rad(azDeg);
el = deg2rad(elDeg);

kX =  (cos(az)*cos(el)) / sin(el);
kY = -(sin(az)*cos(el)) / sin(el);

ax.XLabel.HorizontalAlignment = 'center';
ax.XLabel.VerticalAlignment   = 'middle';
ax.XLabel.Position = [xm, yl(2) + offX, zl(1) + kX*offX];

ax.YLabel.HorizontalAlignment = 'center';
ax.YLabel.VerticalAlignment   = 'middle';
ax.YLabel.Position = [xl(1) - offY, ym, zl(1) - kY*offY];

ax.ZLabel.HorizontalAlignment = 'center';
ax.ZLabel.VerticalAlignment   = 'middle';
ax.ZLabel.Position = [xl(2) - cos(az)*offZ, yl(2) - sin(az)*offZ, zm];
end

function save_fig(fig, name)
% SAVE_FIG  Export figure as a 300-dpi PNG image.
try
    exportgraphics(fig, [name '.png'], 'Resolution', 300);
catch
    print(fig, [name '.png'], '-dpng', '-r300');
end
end
