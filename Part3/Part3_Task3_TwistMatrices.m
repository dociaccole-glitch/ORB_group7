%% ORO27 - Final Project - PART 3, Task 3
% CoM formulation from feat/part3. For each link, t_i = [omega_i; v_Ci].
% All components are in F_B. The first six speeds are the base twist.
% The base is fixed during capture, but N includes its columns as required.
clear;
A = arm_params();
outDir = fileparts(mfilename('fullpath'));
Q = [A.q0,A.qg];
names = {'q0','qg'};
for k = 1:2
    q = Q(:,k);
    [N,Nl,Nd,r,e,p,JE] = arm_N(q,A);
    Res.(names{k}) = struct('q',q,'N',N,'Nl',Nl,'Nd',Nd,'r',r,'e',e,'p',p,'JE',JE);
    fprintf('\n==== PART 3 - Task 3: %s ====\n',names{k});
    fprintf('Origins [O_B, C1, C2, C3] in F_B [m]\n'); disp(r);
    fprintf('Joint axes e_i (columns)\n'); disp(e);
    fprintf('p_i = [e_i; e_i x g_i] (columns)\n'); disp(p);
    for i = 1:3
        for j = 0:i-1
            fprintf('B_%d%d\n',i,j);
            disp(Nl(6*i+(1:6),6*j+(1:6)));
        end
    end
    fprintf('Nl (24 x 24) and Nd (24 x 9)\n'); disp(Nl); disp(Nd);
    fprintf('N = Nl*Nd (24 x 9), rank %d\n',rank(N)); disp(N);
end

%% Check both prescribed poses and 20 reproducible test poses
stream = RandStream('mt19937ar','Seed',7);
Qtest = [Q, 2*pi*rand(stream,3,20)-pi];
errB = 0; errCF = 0; errFD = 0; errTip = 0;
h = 1e-6;
for k = 1:size(Qtest,2)
    u = Qtest(:,k);
    [Nk,L,D,rk,~,pk,J] = arm_N(u,A);
    assert(isequal(size(L),[24 24]) && isequal(size(D),[24 9]));
    assert(isequal(size(Nk),[24 9]) && rank(Nk)==9 && istril(L));
    B = @(i,j) L(6*i+(1:6),6*j+(1:6));
    errB = max([errB,norm(B(2,1)*B(1,0)-B(2,0)), ...
                norm(B(3,2)*B(2,1)-B(3,1)),norm(B(3,1)*B(1,0)-B(3,0))]);

    % Closed forms for the CoMs and revolute propagation vectors.
    z = [0;0;1]; ey = [-sin(u(1));cos(u(1));0];
    d = @(a) [sin(a)*cos(u(1));sin(a)*sin(u(1));cos(a)];
    w = @(a) [cos(a)*cos(u(1));cos(a)*sin(u(1));-sin(a)];
    a = u(2); b = u(2)+u(3); r2 = (A.a0/2+A.l(1))*z;
    rc = [zeros(3,1), (A.a0+A.l(1))/2*z, r2+A.l(2)/2*d(a), ...
          r2+A.l(2)*d(a)+A.l(3)/2*d(b)];
    pc = [[z;zeros(3,1)],[ey;A.l(2)/2*w(a)],[ey;A.l(3)/2*w(b)]];
    errCF = max([errCF,norm(rc-rk),norm(pc-pk)]);

    % Differentiate all CoM positions and the end-effector position.
    for m = 1:3
        dq = zeros(3,1); dq(m) = h;
        [Lp,Ep] = arm_fk(u+dq,A); [Lm,Em] = arm_fk(u-dq,A);
        for i = 1:3
            fd = (Lp(1:3,4,i)-Lm(1:3,4,i))/(2*h);
            errFD = max(errFD, norm(fd-Nk(6*i+(4:6),6+m)));
        end
        fd = (Ep(1:3,4)-Em(1:3,4))/(2*h);
        errFD = max(errFD, norm(fd-J(4:6,6+m)));
    end
    [~,E] = arm_fk(u,A);
    errTip = max(errTip, norm(J-twist_B(E(1:3,4),rk(:,4))*Nk(19:24,:)));
end
assert(max([errB,errCF,errTip]) < 1e-11 && errFD < 1e-7, 'Jacobian verification failed.');
fprintf('%d poses verified. Max errors: B %.2e, closed form %.2e, FD %.2e, JE %.2e\n', ...
        size(Qtest,2),errB,errCF,errFD,errTip);

%% Independent velocity check at qg, with a fixed and a moving base
qd = [0.1;-0.2;0.3];
base = [zeros(6,1),[0.01;-0.02;0.03;0.1;0.2;-0.3]];
[~,TE] = arm_fk(A.qg,A);
[~,Tp] = arm_fk(A.qg+h*qd,A); [~,Tm] = arm_fk(A.qg-h*qd,A);
vRel = (Tp(1:3,4)-Tm(1:3,4))/(2*h);
errVel = zeros(1,2);
for k = 1:2
    t0 = base(:,k);
    vRef = t0(4:6)+cross(t0(1:3),TE(1:3,4))+vRel;
    errVel(k) = norm(Res.qg.JE(4:6,:)*[t0;qd]-vRef);
end
assert(all(errVel < 1e-7));
fprintf('Tip velocity errors (fixed, moving base) = %.2e, %.2e m/s\n',errVel);
% Legacy top-level variables refer to qg. Res also contains q0.
save(fullfile(outDir,'results_P3_task3.mat'),'Res','N','Nl','Nd','r','e','p','q','JE', ...
    'errB','errCF','errFD','errTip','errVel');
