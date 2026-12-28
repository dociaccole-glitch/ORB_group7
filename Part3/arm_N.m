function [N, Nl, Nd, r, e, p, JE] = arm_N(q, A)
% ARM_N  System and tip Jacobians, following feat/part3/system_jacobian.m.
% The base twist and the three link CoM twists are expressed in F_B.
% [t0;t1;t2;t3] = N*[omega0;v0;qdot], t_i = [omega_i;v_Ci].
% With the module fixed to the PSS the first six input speeds vanish.
[TL, TE, TJ] = arm_fk(q, A);
r = [zeros(3,1), reshape(TL(1:3,4,:),3,3)];   % O_B, C1, C2, C3
rE = TE(1:3,4);
e = zeros(3,3);
p = zeros(6,3);
for i = 1:3
    e(:,i) = TJ(1:3,1:3,i) * A.axes(:,i);
    g = r(:,i+1) - TJ(1:3,4,i);                 % joint to link CoM
    p(:,i) = [e(:,i); cross(e(:,i),g)];
end

Nl = eye(24);
for i = 1:3
    for j = 0:i-1
        Nl(6*i+(1:6),6*j+(1:6)) = twist_B(r(:,i+1), r(:,j+1));
    end
end
Nd = blkdiag(eye(6),p(:,1),p(:,2),p(:,3));
N = Nl * Nd;

% Direct propagation to E, independent of the last block row of N.
JE = [twist_B(rE,r(:,1)), zeros(6,3)];
for i = 1:3
    JE(:,6+i) = twist_B(rE,r(:,i+1))*p(:,i);
end
end
