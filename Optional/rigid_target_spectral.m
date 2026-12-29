function [Phi,eta,modes] = rigid_target_spectral(n,w,R,A,t)
% Closed-form check of rigid_target_stm, adapted from gen_model/gen_stm.
% For Xdot=A*X+b, Xeq satisfies A*Xeq+b=0. Thus
% X(t)=Xeq+Phi(t)*(X0-Xeq), eta=(I-Phi)*Xeq.
% The in-plane characteristic polynomial is
% s^4+(2*w^2-n^2)*s^2+(w^2-n^2)*(w^2+2*n^2).
% Use time n*t and normalized rates. The roots are +/- i*sqrt(lambda_j)
% with lambda_j = nu_j^2/n^2. The y oscillator is independent, so its
% frequency can coincide with an in-plane frequency in the HCW limit.
u = n*t;
r2 = (w/n)^2;
gap = sqrt(9-8*r2);
lambda2 = (2*r2-1+gap)/2;
lambda1 = (r2-1)*(r2+2)/lambda2;
modes.nu = n*[sqrt(lambda1);sqrt(lambda2);1];
modes.eigenvalues = 1i*[modes.nu; -modes.nu];
modes.Xeq = [0;0;R*(r2-1)/(2+r2);0;0;0];
modes.rSync = R*(n/w)^(2/3);     % exact Keplerian co-rotation radius

D = diag([R R R n*R n*R n*R]);
B = (D\A)*D/n;
plane = [1 3 4 6];
F = B(plane,plane);
I = eye(4);
% P_j = (F^2+lambda_k I)/(lambda_k-lambda_j), k ~= j.
% At w=n the zero-frequency mode contributes I+u*F on its subspace.
if abs(gap) > 1e-7
    P1 = (F*F+lambda2*I)/gap;
    planar = P1*mode_flow(F,lambda1,u) + (I-P1)*mode_flow(F,lambda2,u);
else
    % Repeated in-plane eigenvalues give singular projectors. Use the
    % scaled exponential for this exceptional rate only.
    planar = expm(F*u);
end
E = zeros(6);
E(plane,plane) = real(planar);
E([2 5],[2 5]) = [cos(u) sin(u);-sin(u) cos(u)];
Phi = D*E/D;
eta = (eye(6)-Phi)*modes.Xeq;
end

function E = mode_flow(F,lambda,u)
nu = sqrt(lambda);
if nu==0
    E = eye(4)+u*F;
else
    E = cos(nu*u)*eye(4) + (sin(nu*u)/nu)*F;
end
end
