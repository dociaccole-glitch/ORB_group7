function Phi = hcw_stm(n, t)
% HCW_STM  State transition matrix of the HCW equations (eq. 21 of the
% assignment) for the state X = [x y z xdot ydot zdot]' in the LVLH frame
% (x = V-bar, y = H-bar, z = R-bar pointing INWARD).
%   X(t) = Phi(t)*X(0),   Phi = [Phi_rr Phi_rv; Phi_vr Phi_vv]
% Input : n  mean motion [rad/s],  t  scalar time [s]
% Output: Phi (6x6), units consistent with km and km/s.
s  = sin(n*t);  c = cos(n*t);  nt = n*t;

Prr = [1,  0,  6*(nt - s);
       0,  c,  0;
       0,  0,  4 - 3*c];
Prv = [(4*s - 3*nt)/n,  0,    2*(1 - c)/n;
       0,               s/n,  0;
       -2*(1 - c)/n,    0,    s/n];
Pvr = [0,  0,     6*n*(1 - c);
       0, -n*s,   0;
       0,  0,     3*n*s];
Pvv = [4*c - 3,  0,  2*s;
       0,        c,  0;
       -2*s,     0,  c];

Phi = [Prr, Prv; Pvr, Pvv];
end
