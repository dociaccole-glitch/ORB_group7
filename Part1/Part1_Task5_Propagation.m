%% ORO27 - Final Project - PART 1, Task 5
% Numerical propagation (ode45) of the Keplerian equations of motion, eq. (4),
% throughout the Hohmann transfer and comparison with the analytical solution
% (transfer time and final orbital elements).
%
%   t = 0    departure after waiting tw, spacecraft at thetaS_d, impulse dV1
%   arc 1    transfer ellipse, integrated until the periapsis (event r.v = 0)
%            -> numerical transfer time tH_num
%   t=tH_num impulse dV2
%   arc 2    parking orbit R2 (check that it is circular)
%
% Uses the results of Task 3: results_P1_task3.mat (P, H, Ph).
% Integration time is measured from departure; mission time = Ph.tw + t.
% Required files: twobody_ode.m, periapsis_event.m, kepler_E.m, rv2coe.m
% Internal units: km, s, rad.
clear; clc; close all;

taskDir = fileparts(mfilename('fullpath'));
load(fullfile(taskDir, 'results_P1_task3.mat'), 'P', 'H', 'Ph');   % Task 3 results
mu = P.muP;  R2 = P.R2;  th0 = Ph.thetaS_d;

%% ode45 settings
% positions ~1e3 km, velocities ~1e-4 km/s -> separate absolute tolerances
opts  = odeset('RelTol',1e-12, 'AbsTol',[1e-9*ones(3,1); 1e-16*ones(3,1)]);
optsE = odeset(opts, 'Events', @periapsis_event);   % stop at the periapsis
f = @(t,X) twobody_ode(t, X, mu);
N = 2001;                                            % output points per arc

%% Departure state (eq. 7 at mission time tw) and first impulse
r0   = P.R1*[cos(th0); sin(th0); 0];
tdir = [-sin(th0); cos(th0); 0];        % prograde tangential unit vector
X0   = [r0; H.vc1*tdir];                % before dV1 (circular orbit R1)
X1_0 = [r0; (H.vc1 + H.dV1)*tdir];      % after  dV1 (dV1 < 0: braking)

%% Arc 1: transfer ellipse, until the periapsis
[T1, X1, tH_num, Xarr] = ode45(f, linspace(0, 1.1*H.tH, N), X1_0, optsE);
Xarr = Xarr(end,:)';  tH_num = tH_num(end);

%% Analytical position and velocity on the ellipse (Kepler's equation)
% departure at the apoapsis: mean anomaly M = pi + nT*t
aT = H.aT;  eT = H.eT;  pT = aT*(1 - eT^2);
E    = kepler_E(pi + sqrt(mu/aT^3)*T1, eT);
beta = eT/(1 + sqrt(1 - eT^2));
nu   = E + 2*atan(beta*sin(E)./(1 - beta*cos(E)));   % true anomaly (continuous)
r_an = aT*(1 - eT*cos(E));
th   = th0 + nu - pi;                                % inertial angle
vr   = sqrt(mu/pT)*eT*sin(nu);                       % radial velocity
vt   = sqrt(mu/pT)*(1 + eT*cos(nu));                 % transverse velocity
R_an = [r_an.*cos(th), r_an.*sin(th), 0*T1];
V_an = [vr.*cos(th) - vt.*sin(th), vr.*sin(th) + vt.*cos(th), 0*T1];

dr = sqrt(sum((X1(:,1:3) - R_an).^2, 2));            % position error [km]
dv = sqrt(sum((X1(:,4:6) - V_an).^2, 2));            % velocity error [km/s]

%% Arrival, second impulse, arc 2
r_arr  = norm(Xarr(1:3));
th_arr = mod(atan2(Xarr(2), Xarr(1)), 2*pi);
Ktr    = rv2coe(mu, Xarr(1:3), Xarr(4:6));           % transfer ellipse

v_arr = Xarr(4:6);
Xb2   = [Xarr(1:3); v_arr + H.dV2*v_arr/norm(v_arr)]; % dV2 along the velocity
Kfin  = rv2coe(mu, Xb2(1:3), Xb2(4:6));              % final orbit

[T2, X2] = ode45(f, linspace(tH_num, tH_num + 0.25*H.tH, N), Xb2, opts);
rad2 = sqrt(sum(X2(:,1:3).^2, 2));

%% Print results
fprintf('==== PART 1 - Task 5: numerical (ode45) vs analytical ====\n');
fprintf('Transfer time: tH = %.6f days, tH_num = %.6f days, diff = %+.2e s\n', ...
        H.tH/86400, tH_num/86400, tH_num - H.tH);
fprintf('Arrival: r - R2 = %+.2e m, theta = %.6f deg (anal. %.1f), |v| - vT2 = %+.2e um/s\n', ...
        (r_arr - R2)*1e3, rad2deg(th_arr), rad2deg(mod(th0+pi,2*pi)), (norm(v_arr) - H.vT2)*1e9);
fprintf('Max error on the transfer: |dr| = %.2e m, |dv| = %.2e um/s\n', max(dr)*1e3, max(dv)*1e9);
fprintf('\n                 analytical       numerical\n');
fprintf('Transfer  a [km]  %12.6f   %12.6f\n', aT, Ktr.a);
fprintf('          e [-]   %12.10f   %12.10f\n', eT, Ktr.e);
fprintf('Final     a [km]  %12.6f   %12.6f\n', R2, Kfin.a);
fprintf('          e [-]   %12.10f   %12.3e\n', 0, Kfin.e);
fprintf('          i [deg] %12.6f   %12.3e\n', 0, rad2deg(Kfin.i));
fprintf('Arc 2: max |r - R2| = %.2e m\n', max(abs(rad2 - R2))*1e3);

%% Figure 1: trajectory
a = linspace(0, 2*pi, 400);
figure('Name','Task 5: trajectory'); hold on; axis equal; grid on; box on;
hp(1) = fill(P.RP*cos(a), P.RP*sin(a), [0.85 0.85 0.85]);
hp(2) = plot(P.R1*cos(a), P.R1*sin(a), 'b--');
hp(3) = plot(R2*cos(a), R2*sin(a), 'g--');
hp(4) = plot(R_an(:,1), R_an(:,2), 'k-', 'LineWidth', 1.5);      % analitica: linea
k = round(linspace(1, numel(T1), 25));
hp(5) = plot(X1(k,1), X1(k,2), 'ro', 'MarkerFaceColor', 'r');    % ode45: punti
hp(6) = plot(X2(:,1), X2(:,2), 'g-', 'LineWidth', 1.5);
xlabel('X [km]'); ylabel('Y [km]');
title('Hohmann transfer: ode45 vs analytical solution');
legend(hp, {'PSS disk','Initial orbit R_1','Parking orbit R_2', ...
            'Transfer (analytical)','Transfer (ode45)','Parking orbit (ode45)'}, ...
       'Location','eastoutside');

%% Figure 2: error w.r.t. the analytical solution
figure('Name','Task 5: error');
subplot(2,1,1); semilogy(T1/86400, max(dr*1e3, eps)); grid on;
ylabel('|r_{num} - r_{an}| [m]'); title('ode45 vs analytical solution on the transfer');
subplot(2,1,2); semilogy(T1/86400, max(dv*1e9, eps)); grid on;
xlabel('Time since Hohmann departure [days]'); ylabel('|v_{num} - v_{an}| [\mum/s]');

%% Save (state before dV1, transfer arc, parking arc)
Num = struct('X0',X0,'T1',T1,'X1',X1,'tH_num',tH_num,'T2',T2,'X2',X2,'tw',Ph.tw);
save(fullfile(taskDir, 'results_P1_task5.mat'), 'P', 'H', 'Num');
