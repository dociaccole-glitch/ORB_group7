function [tau,tauEL] = arm_christoffel(q,v,a,H,A)
% Christoffel check of fixed-base inverse dynamics, adapted from arm_tau.m.
% H is the joint inertia at q. dH(i,j,k) is dH_ij/dq_k.
% Reuse the derivatives for the Euler-Lagrange power-gradient formulation.
h = 1e-5;
dH = zeros(3,3,3);
Hdot = zeros(3);
grad = zeros(3,1);
for k = 1:3
    step = zeros(3,1); step(k) = h;
    dH(:,:,k) = (joint_inertia(q+step,A)-joint_inertia(q-step,A))/(2*h);
    Hdot = Hdot+v(k)*dH(:,:,k);
    grad(k) = 0.5*v.'*dH(:,:,k)*v;
end

% C_ij = sum_k Gamma_ijk * qdot_k. For ideal joints, Hdot-2*C is skew.
C = zeros(3);
for i = 1:3
    for j = 1:3
        for k = 1:3
            gamma = 0.5*(dH(i,j,k)+dH(i,k,j)-dH(j,k,i));
            C(i,j) = C(i,j)+gamma*v(k);
        end
    end
end
assert(norm(Hdot-C-C.','fro')<1e-8,'Invalid inertia derivative or Christoffel indices.');
tau = H*a+C*v;
tauEL = H*a+Hdot*v-grad;
end

function H = joint_inertia(q,A)
% In Part3/arm_N, the translational rows already give CoM velocities.
% Applying a further half-link shift here would count the offset twice.
N = arm_N(q,A);
J = N(7:24,7:9);
M = link_mass_matrix(q,A,0);
H = J.'*M(7:24,7:24)*J;
end
