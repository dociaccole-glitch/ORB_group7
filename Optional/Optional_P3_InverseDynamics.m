function Optional_P3_InverseDynamics()
% ORO27 optional extension 2. Fixed PSS, negligible gravity, ideal joints.
% Time starts at q0 and ends at first grasp, before the capture impulse.
out = fileparts(mfilename('fullpath'));
oldPath = path;
restorePath = onCleanup(@() path(oldPath));
addpath(fullfile(out,'..','Part3'));
A = arm_params();
q0 = A.q0;

%% Analytical IK, calculated from D without using the given rounded qg.
% The shoulder is at z = a0/2+l1. The law of cosines gives two signs of
% q3. Subtract the elbow correction from the direction to D to get q2.
% Reversing the arm plane and negating q2,q3 gives the two mirror poses.
[Qik,overlap,errIK] = arm_grasp_solutions(A);
feasible = all(overlap==0,1) & errIK<1e-10;
delta = Qik-q0;
distance = vecnorm(atan2(sin(delta),cos(delta)),2,1);
valid = find(feasible);
assert(~isempty(valid),'No collision-free grasp at D.');
[~,iBest] = min(distance(valid));
chosen = valid(iBest);
qg = Qik(:,chosen);
assert(norm(qg-A.qg,inf)<5e-5,'Selected grasp inconsistent with rounded assignment angles.');
fprintf('\n=== OPTIONAL 2 | Inverse kinematics and inverse dynamics ===\n');
fprintf('Poses from D: A, B, A mirror, B mirror. Joint distances use wrapped angles.\n');
fprintf('           q1          q2          q3 [rad]     |E-D| [m]   inside [m]   |dq| [rad]\n');
for i = 1:size(Qik,2)
    fprintf('%d   %+10.6f  %+10.6f  %+10.6f       %.2e     %8.5f     %.5f\n', ...
        i,Qik(:,i),errIK(i),sum(overlap(:,i)),distance(i));
end
fprintf('Chosen pose %d: shortest joint displacement among grasps clear of the cube.\n',chosen);

%% Rest-to-rest trajectory. s and its first two derivatives at the endpoints
% are (0,0,0) and (1,0,0). A straight joint interpolation cuts into the
% chaser. A smooth shoulder offset, maximum 5 deg at s=1/2, lowers E first.
Td = 60;
t = linspace(0,Td,1201).';
u = t/Td;
s = u.^3.*(10-15*u+6*u.^2);
sd = 30*u.^2.*(1-u).^2/Td;
sdd = 60*u.*(1-u).*(1-2*u)/Td^2;
beta = deg2rad(5);
offset = [0 beta 0];
dq = (qg-q0).';
qDirect = q0.' + s*dq;
q = qDirect + (4*s.*(1-s))*offset;
qd = sd*dq + (4*(1-2*s).*sd)*offset;
qdd = sdd*dq + (4*((1-2*s).*sdd-2*sd.^2))*offset;
assert(norm(q(1,:).'-q0)<1e-12 && norm(q(end,:).'-qg)<1e-12);
assert(norm([qd([1 end],:),qdd([1 end],:)],'fro')<1e-12);
check_clearance(A,qg,beta);

%% Motor torques including joint coupling, centripetal and Coriolis effects.
tau = zeros(size(q));
tauChristoffel = zeros(size(q));
tauEL = zeros(size(q));
kinetic = zeros(size(t));
points = zeros(3,4,numel(t));
tipDirect = zeros(size(q));
for k = 1:numel(t)
    qk = q(k,:).'; vk = qd(k,:).'; ak = qdd(k,:).';
    [torque,H,P] = arm_inverse_dynamics(qk,vk,ak,A);
    [torqueC,torqueEL] = arm_christoffel(qk,vk,ak,H,A);
    tau(k,:) = torque.';
    tauChristoffel(k,:) = torqueC.';
    tauEL(k,:) = torqueEL.';
    if k==1, M0 = H; end
    if k==numel(t), Mg = H; end
    points(:,:,k) = P;
    kinetic(k) = 0.5*vk.'*H*vk;
    [~,E] = arm_fk(qDirect(k,:).',A);
    tipDirect(k,:) = E(1:3,4).';
end
tip = reshape(points(:,4,:),3,[]).';
assert(norm(tip(end,:).'-A.rD)<1e-10 && norm(tau([1 end],:),'fro')<1e-10);
errDynamics = max(vecnorm(tau-tauEL,2,2));
errChristoffel = max(vecnorm(tau-tauChristoffel,2,2));
assert(errDynamics<1e-7,'Newton-Euler and Euler-Lagrange torques disagree.');
assert(errChristoffel<1e-7,'Newton-Euler and Christoffel torques disagree.');
directInside = all(abs(tipDirect-A.chaserCentre.') < A.ach/2-1e-10,2);
assert(any(directInside),'Recheck the direct-path interference diagnosis.');
assert(~any(all(abs(tip-A.chaserCentre.') < A.ach/2-1e-10,2)));
power = sum(tau.*qd,2);
work = cumtrapz(t,power);
errWork = max(abs(work-kinetic));
assert(errWork < 1e-4*max(kinetic),'Work-energy check failed.');
errPower = max(abs(power-gradient(kinetic,t)));
assert(errPower<1e-4 && abs(work(end))<1e-6,'Instantaneous power or net work check failed.');
[peak,idx] = max(abs(tau),[],1);
peakTime = t(idx);
rmsTorque = sqrt(trapz(t,tau.^2,1)/Td);
peakSpeed = max(abs(qd),[],1);
peakAccel = max(abs(qdd),[],1);
fprintf('Duration %.1f s. Shoulder offset %.1f deg. Final |E-D| %.3e m.\n', ...
    Td,rad2deg(beta),norm(tip(end,:).'-A.rD));
fprintf('Direct path: tip enters the cube. Planned path: first contact at D only.\n');
fprintf('Peak speeds [rad/s]: %.6f %.6f %.6f\n',peakSpeed);
fprintf('Peak accelerations [rad/s^2]: %.6f %.6f %.6f\n',peakAccel);
fprintf('Joint inertia at q0 [kg m^2]\n'); disp(M0);
fprintf('Joint inertia at qg [kg m^2]\n'); disp(Mg);
fprintf('Joint    max |torque| [N m]    time [s]    RMS [N m]\n');
for i = 1:3
    fprintf('  %d          %10.6f         %6.2f      %10.6f\n',i,peak(i),peakTime(i),rmsTorque(i));
end
fprintf('Max torque differences vs Newton-Euler over %d samples [N m]\n',numel(t));
fprintf('  Christoffel %.3e, Euler-Lagrange %.3e\n',errChristoffel,errDynamics);
fprintf('Power error %.3e W. Work-energy error %.3e J. Net work %.3e J.\n', ...
    errPower,errWork,work(end));
save(fullfile(out,'results_optional_P3.mat'),'A','Qik','overlap','errIK','feasible', ...
    'distance','chosen','q0','qg','Td','t','s','beta','q','qd','qdd','tau', ...
    'qDirect','tipDirect','directInside','points','tip','peak','peakTime','rmsTorque', ...
    'M0','Mg','peakSpeed','peakAccel','tauChristoffel','tauEL','errChristoffel', ...
    'kinetic','power','work','errDynamics','errWork','errPower');
plot_optional_arm(out,A,t,q,qd,qdd,tau,points,tip,tipDirect);
end

function check_clearance(A,qg,beta)
% Continuous check for the specified geometry (zero-radius link centrelines).
% q1=pi*s/2. Let d=q2-pi/2=a*s+4*beta*s*(1-s) and
% f=q2+q3=c*s+4*beta*s*(1-s). Then 0<=d<=dMax and |f|<=fMax.
% The elbow stays above the module and below the chaser. Only link 3
% can reach the chaser, and its highest point is E (cos(f)>0).
a = qg(2)-pi/2; c = qg(2)+qg(3);
dMax = a+beta; fMax = max(abs(c),beta);
L2 = A.l(2); L3 = A.l(3); zShoulder = A.a0/2+A.l(1);
assert(norm(A.q0-[0;pi/2;-pi/2])<1e-12 && abs(qg(1)-pi/2)<1e-12);
assert(a>0 && c<0 && max(dMax,fMax)<pi/2 && zShoulder<A.rD(3));
assert(zShoulder-L2*sin(dMax)>A.a0/2,'Elbow can reach the module.');
% Until s0 both ends of link 3 are to the right of the cube.
s0 = 0.75;
xLower = (L2*cos(dMax)-L3*sin(fMax))*cos(pi*s0/2);
assert(xLower>A.rD(1)+A.ach/2,'Insufficient lateral clearance.');
% For s0<=s<1, d-a=(1-s)*(4*beta*s-a), f-c=(1-s)*(4*beta*s-c).
% Bound the sine and cosine differences by their derivatives on these
% intervals: z_D-z_E(s) >= (1-s)*margin, strictly positive before grasp.
margin = L2*cos(dMax)*(4*beta*s0-a)-L3*sin(fMax)*(4*beta-c);
assert(margin>0,'Insufficient clearance under the chaser.');
end

