function Optional_P2_NonKeplerian()
% ORO27 optional extension 1. Compare two independent two-burn designs.
% Exact and first-order LVLH equations are derived in rigid_target_stm.m.
% Units of all stored states and impulses: km, s, km/s.
out = fileparts(mfilename('fullpath'));
oldPath = path;
restorePath = onCleanup(@() path(oldPath));
addpath(fullfile(out,'..','Part2'));
S = part2_setup();                 % same Part 1 data and initial state as Task 6
T = S.P.Tr;
n = S.nA;
w = S.wP;
R = S.P.RP;
X0 = [S.rho0; S.rhod0];
t = linspace(0,T,1201).';

%% Linear designs: the post-burn initial velocity is the shooting variable.
[Phi,eta,A,b] = rigid_target_stm(n,w,R,T);
theory = check_linearization(S,A,b,T);

[hcw.dv1,hcw.dv2] = rendezvous_dv(n,T,S.rho0,S.rhod0);
[rigid.dv1,rigid.dv2] = target_burns(Phi,eta,X0);
[theory.dv1,theory.dv2] = target_burns(theory.Phi,theory.eta,X0);
assert(max(norm(theory.dv1-rigid.dv1),norm(theory.dv2-rigid.dv2)) < 1e-14, ...
    'Spectral and augmented targeting give different impulses.');
hcw.X = hcw_propagate(n,X0+[zeros(3,1);hcw.dv1],t);
rigid.X = zeros(numel(t),6);
for k = 1:numel(t)
    [F,g] = rigid_target_stm(n,w,R,t(k));
    rigid.X(k,:) = (F*(X0+[zeros(3,1);rigid.dv1])+g).';
end
% X contains the coast (0+ to T-). Keep T+ separately to show the jump.
hcw = check_design(hcw,t,S);
rigid = check_design(rigid,t,S);
% Separate diagnostic: refine the initial burn using exact gravity. Keep
% both linear designs unchanged for the comparison required by the brief.
corrected = nonlinear_correction(rigid,Phi(1:3,4:6),t,S);
opts = odeset('RelTol',1e-11,'AbsTol',[1e-11*ones(3,1);1e-18*ones(3,1)]);
[~,linearCheck] = ode45(@(~,X) A*X+b,t,rigid.X(1,:).',opts);
assert(max(vecnorm(linearCheck(:,1:3)-rigid.X(:,1:3),2,2)) < 1e-8 && ...
       max(vecnorm(linearCheck(:,4:6)-rigid.X(:,4:6),2,2)) < 1e-14, ...
       'Affine STM disagrees with direct integration.');

%% Same time grid as Part 2, Task 4. Each duration gets its own impulses.
days = (10:1200).';
dvHCW = zeros(numel(days),3);
dvRigid = zeros(numel(days),3);
for k = 1:numel(days)
    Tk = days(k)*86400;
    [u,v] = rendezvous_dv(n,Tk,S.rho0,S.rhod0);
    dvHCW(k,:) = [norm(u),norm(v),norm(u)+norm(v)];
    [F,g] = rigid_target_stm(n,w,R,Tk);
    [u,v] = target_burns(F,g,X0);
    dvRigid(k,:) = [norm(u),norm(v),norm(u)+norm(v)];
end
assert(all(isfinite([dvHCW(:);dvRigid(:)])),'Invalid duration sweep.');
% Replay each pair of burns with exact gravity at representative durations.
% A miss after rim crossing describes a mathematical continuation only.
sweep = duration_errors(S,X0);
nominal = find(sweep.days==T/86400,1);
assert(norm(sweep.pos(nominal,:)-[norm(hcw.XnlPlus(1:3)),norm(rigid.XnlPlus(1:3))])<1e-7 ...
    && norm(sweep.vel(nominal,:)-[norm(hcw.XnlPlus(4:6)),norm(rigid.XnlPlus(4:6))])<1e-13, ...
    'Duration sweep disagrees with the nominal nonlinear replay.');
fprintf('\n=== OPTIONAL 1 | Rigid target vs HCW, %.0f days ===\n',T/86400);
fprintf('n_A = %.9e rad/s, omega_P = %.9e rad/s, b_z = %+.6e km/s^2\n',n,w,b(6));
fprintf('Scaled Jacobian error %.3e, max STM error %.3e, max affine offset error %.3e\n', ...
    theory.errJac,max(theory.errSTM),max(theory.errEta));
fprintf('In-plane eigenvalues / n_A: +/- i %.6f, +/- i %.6f. Out of plane: +/- i.\n', ...
    theory.nu(1:2)/n);
fprintf('Periods [days], in-plane and out-of-plane: %.3f, %.3f, %.3f\n',theory.periodDays);
fprintf('Linear equilibrium z_eq = %.6f km inward. Exact synchronous radius = %.6f km (%.6f km inward).\n', ...
    theory.Xeq(3),theory.rSync,R-theory.rSync);
fprintf('Both equilibria are inside the disk and are only mathematical references.\n');
fprintf('Initial LVLH position [km]    = [%+.6f %+.6f %+.6f]\n',S.rho0);
fprintf('Initial LVLH velocity [mm/s] = [%+.6f %+.6f %+.6f]\n',1e6*S.rhod0);
print_design('HCW',hcw,T);
print_design('Generalized',rigid,T);
fprintf('Hohmann plus rendezvous [mm/s]: HCW %.6f, generalized %.6f\n', ...
    1e6*(S.H.dVH+hcw.cost(3)),1e6*(S.H.dVH+rigid.cost(3)));
fprintf('\nExtra nonlinear correction, %d updates (separate from the two linear designs)\n', ...
    numel(corrected.miss)-1);
fprintf('  dV1 [%+.6f %+.6f %+.6f] mm/s\n',1e6*corrected.dv1);
fprintf('  dV2 [%+.6f %+.6f %+.6f] mm/s\n',1e6*corrected.dv2);
fprintf('  Total %.6f mm/s, final error %.3e m. No early rim crossing detected.\n', ...
    1e6*corrected.cost(3),1e3*corrected.miss(end));
fprintf('Peak linear model differences: %.3f m, %.6f mm/s\n', ...
    1e3*max(vecnorm(rigid.X(:,1:3)-hcw.X(:,1:3),2,2)), ...
    1e6*max(vecnorm(rigid.X(:,4:6)-hcw.X(:,4:6),2,2)));
fprintf('\nLinear total dV_r [mm/s] vs duration\n  Days       HCW    Generalized\n');
for k = find(ismember(days,[10 30 60 90 120 180 365 730 1000 1200])).'
    fprintf('%6d %10.5f %12.5f\n',days(k),1e6*dvHCW(k,3),1e6*dvRigid(k,3));
end
[mH,iH] = min(dvHCW(:,3)); [mR,iR] = min(dvRigid(:,3));
fprintf('Grid minima only: HCW %.5f mm/s at %d d, generalized %.5f mm/s at %d d.\n', ...
    1e6*mH,days(iH),1e6*mR,days(iR));
fprintf('Long-duration costs do not establish nonlinear feasibility or disk clearance.\n');
fprintf('\nNonlinear replay: each pair of columns is HCW, generalized.\n');
fprintf(' Days | position error [m]    | post-burn error [mm/s] | early contact (1=yes)\n');
for k = 1:numel(sweep.days)
    fprintf('%5g | %10.3f %10.3f | %10.6f %10.6f   | %d %d\n',sweep.days(k), ...
        1e3*sweep.pos(k,:),1e6*sweep.vel(k,:),sweep.early(k,:));
end
fprintf('After rim contact the errors refer to continued free propagation.\n');

save(fullfile(out,'results_optional_P2.mat'),'S','X0','t','A','b','Phi','eta', ...
    'hcw','rigid','corrected','days','dvHCW','dvRigid','theory','sweep');
plot_optional_rendezvous(out,t,X0,hcw,rigid,days,dvHCW,dvRigid,corrected,sweep);
end

function theory = check_linearization(S,A,b,T)
% Difference the exact dynamics in dimensionless coordinates. This compares
% all four blocks fairly despite the very small SI-scale orbital rates.
n = S.nA; w = S.wP; R = S.P.RP;
D = diag([R R R n*R n*R n*R]);
h = 1e-5;
J = zeros(6);
for k = 1:6
    step = h*D(:,k);
    J(:,k) = D\(relative_rhs(step,S)-relative_rhs(-step,S))/(2*h*n);
end
[theory.Phi,theory.eta,modes] = rigid_target_spectral(n,w,R,A,T);
theory.nu = modes.nu;
theory.eigenvalues = modes.eigenvalues;
theory.Xeq = modes.Xeq;
theory.rSync = modes.rSync;
theory.periodDays = 2*pi./theory.nu/86400;
theory.errJac = norm(J-(D\A)*D/n,'fro');
assert(theory.errJac<1e-7 && norm(relative_rhs(zeros(6,1),S)-b)<1e-22, ...
    'Nonlinear dynamics disagree with A or b.');
assert(norm(D\(A*theory.Xeq+b)/n)<1e-12,'Invalid linear equilibrium.');
theory.times = unique([0 1 30 90 365 1000 1200 T/86400])*86400;
theory.errSTM = zeros(size(theory.times));
theory.errEta = zeros(size(theory.times));
for k = 1:numel(theory.times)
    tk = theory.times(k);
    [F,g] = rigid_target_stm(n,w,R,tk);
    [Fs,gs] = rigid_target_spectral(n,w,R,A,tk);
    theory.errSTM(k) = norm((D\(Fs-F))*D,'fro');
    theory.errEta(k) = norm(D\(gs-g));
end
assert(max([theory.errSTM theory.errEta])<1e-9,'Spectral STM or offset mismatch.');
% HCW has a zero-frequency mode and repeated frequencies. Test both solvers.
[F,g,Ak] = rigid_target_stm(n,n,R,T);
[Fs,gs] = rigid_target_spectral(n,n,R,Ak,T);
Fhcw = hcw_stm(n,T);
assert(norm((D\(F-Fhcw))*D,'fro')<1e-12 && norm((D\(Fs-Fhcw))*D,'fro')<1e-12 ...
    && norm([g;gs])<1e-12,'The Keplerian limit must recover HCW.');
end

function s = duration_errors(S,X0)
% Column 1: HCW. Column 2: generalized. Recompute both burns at every T.
s.days = unique([10 20 30 45 60 90 120 180 270 365 S.P.Tr/86400]).';
s.pos = zeros(numel(s.days),2);
s.vel = zeros(size(s.pos));
s.firstContact = nan(size(s.pos));
for k = 1:numel(s.days)
    Tk = s.days(k)*86400;
    [uH,vH] = rendezvous_dv(S.nA,Tk,S.rho0,S.rhod0);
    [F,g] = rigid_target_stm(S.nA,S.wP,S.P.RP,Tk);
    [uG,vG] = target_burns(F,g,X0);
    first = [uH uG]; last = [vH vG];
    for j = 1:2
        [X,hits] = replay(first(:,j),[0;Tk],S);
        s.pos(k,j) = norm(X(end,1:3));
        s.vel(k,j) = norm(X(end,4:6).'+last(:,j));
        if ~isempty(hits), s.firstContact(k,j) = hits(1); end
    end
end
s.early = s.firstContact < s.days*86400-1e-3;
end

function [dv1,dv2] = target_burns(F,g,X0)
% r(T) = Frr*r0 + Frv*v(0+) + g_r = 0. Cancel v(T-) with burn 2.
Frv = F(1:3,4:6);
assert(rcond(Frv)>1e-12,'Singular transfer time in the generalized model.');
vPlus = -(Frv \ (F(1:3,1:3)*X0(1:3)+g(1:3)));
dv1 = vPlus-X0(4:6);
dv2 = -(F(4:6,:)*[X0(1:3);vPlus]+g(4:6));
end

function dX = relative_rhs(X,S)
% Exact nonlinear acceleration in the actual rotating frame (no thrust).
r = X(1:3); v = X(4:6);
rA = [0;0;-S.P.RP];
aA = -S.wP^2*rA;
aC = -S.mu*(rA+r)/norm(rA+r)^3;
dX = [v; aC-aA-2*cross(S.omL,v)-cross(S.omL,cross(S.omL,r))];
end

function d = check_design(d,t,S)
d.cost = [norm(d.dv1),norm(d.dv2),norm(d.dv1)+norm(d.dv2)];
d.Xplus = d.X(end,:).' + [zeros(3,1);d.dv2];
assert(norm(d.Xplus(1:3))<1e-9 && norm(d.Xplus(4:6))<1e-15, ...
    'The linear rendezvous constraints are not satisfied.');
[d.Xnl,d.rimTimes,d.clearance] = replay(d.dv1,t,S);
d.XnlPlus = d.Xnl(end,:).' + [zeros(3,1);d.dv2];
check_inertial(d,t,S);
end

function d = nonlinear_correction(seed,Frv,t,S)
% Fixed-sensitivity shooting: dr(T) ~= Frv * d(v0). Trial integrations
% are offline calculations. Only two impulses are applied in the final run.
d.dv1 = seed.dv1;
d.Xnl = seed.Xnl;
d.rimTimes = seed.rimTimes;
d.clearance = seed.clearance;
d.miss = norm(d.Xnl(end,1:3));
for iter = 1:8
    if d.miss(end)<1e-9, break; end
    d.dv1 = d.dv1 - (Frv \ d.Xnl(end,1:3).');
    [d.Xnl,d.rimTimes,d.clearance] = replay(d.dv1,t,S);
    d.miss(end+1) = norm(d.Xnl(end,1:3));
end
d.dv2 = -d.Xnl(end,4:6).';
d.cost = [norm(d.dv1) norm(d.dv2) norm(d.dv1)+norm(d.dv2)];
d.XnlPlus = d.Xnl(end,:).' + [zeros(3,1);d.dv2];
assert(d.miss(end)<1e-9 && all(d.clearance(1:end-1)>0) && ...
    ~any(d.rimTimes<t(end)-1e-3),'Nonlinear targeting or rim clearance failed.');
check_inertial(d,t,S);
end

function [Xnl,rimTimes,clearance] = replay(dv1,t,S)
% Diagnostic only: replay the same burns with exact gravity. The prescribed
% motion is coplanar, so a descending crossing of r=R is actual rim contact.
% Continue mathematically through the rim to measure the model error at T.
opts = odeset('RelTol',1e-11,'AbsTol',[1e-11*ones(3,1);1e-18*ones(3,1)], ...
    'Events',@(~,X) rim_event(X,S.P.RP));
[~,Xnl,rimTimes] = ode45(@(~,X) relative_rhs(X,S),t,[S.rho0; S.rhod0+dv1],opts);
assert(max(abs(Xnl(:,2)))<1e-9,'Rim test assumes coplanar motion.');
clearance = hypot(Xnl(:,1),S.P.RP-Xnl(:,3))-S.P.RP;
end

function check_inertial(d,t,S)
% Independent check: propagate the inertial chaser, then apply (17)-(19).
optsI = odeset('RelTol',1e-12,'AbsTol',[1e-10*ones(3,1);1e-17*ones(3,1)]);
[~,Y] = ode45(@(s,y) twobody_ode(s,y,S.mu),t,[S.r0;S.v0+S.C0.'*d.dv1],optsI);
for k = unique([1:60:numel(t),numel(t)])
    [ra,va] = target_state(S.P,S.thf,t(k));
    C = lvlh_dcm(ra,va);
    r = C*(Y(k,1:3).'-ra);
    v = C*(Y(k,4:6).'-va)-cross(S.omL,r);
    assert(norm(d.Xnl(k,1:3).'-r)<1e-7 && norm(d.Xnl(k,4:6).'-v)<1e-13, ...
        'Nonlinear LVLH and inertial trajectories disagree.');
end
% Check both post-burn terminal conditions independently for the refinement.
if isfield(d,'miss')
    assert(norm(r)<1e-7 && norm(v+d.dv2)<1e-13,'Inertial targeting check failed.');
end
end

function [value,isterminal,direction] = rim_event(X,R)
value = hypot(X(1),R-X(3))-R;
isterminal = 0;
direction = -1;
end

function print_design(name,d,T)
fprintf('\n%s (LVLH, mm/s)\n',name);
fprintf('  dV1 [%+.6f %+.6f %+.6f]  norm %.6f\n',1e6*d.dv1,1e6*d.cost(1));
fprintf('  dV2 [%+.6f %+.6f %+.6f]  norm %.6f\n',1e6*d.dv2,1e6*d.cost(2));
fprintf('  Total dV_r %.6f mm/s\n',1e6*d.cost(3));
fprintf('  Linear terminal errors: %.3e m, %.3e mm/s\n', ...
    1e3*norm(d.Xplus(1:3)),1e6*norm(d.Xplus(4:6)));
fprintf('  Nonlinear replay at T: %.3f m, %.6f mm/s\n', ...
    1e3*norm(d.XnlPlus(1:3)),1e6*norm(d.XnlPlus(4:6)));
if any(d.rimTimes<T-1e-3)
    fprintf('  Nonlinear rim contact at day %.6f. Later states are a mathematical continuation.\n', ...
        d.rimTimes(1)/86400);
end
end
