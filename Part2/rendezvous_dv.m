function [dV1, dV2, vMinus] = rendezvous_dv(n, Tr, rho0, rhod0)
% RENDEZVOUS_DV  Two-impulse HCW rendezvous with the target at the origin
% of the LVLH frame (terminal conditions rho(Tr) = 0, rhod(Tr+) = 0).
%   rho(Tr) = Phi_rr*rho0 + Phi_rv*(rhod0 + dV1) = 0
%   dV1     = -Phi_rv^{-1}*Phi_rr*rho0 - rhod0
%   vMinus  = Phi_vr*rho0 + Phi_vv*(rhod0 + dV1)     (velocity before dV2)
%   dV2     = -vMinus
% Input : n [rad/s], Tr [s], rho0 [km], rhod0 [km/s]  (3x1, LVLH)
% Output: dV1, dV2 [km/s] (3x1, LVLH components), vMinus [km/s]
rho0 = rho0(:);  rhod0 = rhod0(:);
Phi = hcw_stm(n, Tr);
Prr = Phi(1:3,1:3);  Prv = Phi(1:3,4:6);
Pvr = Phi(4:6,1:3);  Pvv = Phi(4:6,4:6);

dV1    = -(Prv\(Prr*rho0)) - rhod0;
vMinus = Pvr*rho0 + Pvv*(rhod0 + dV1);
dV2    = -vMinus;
end
