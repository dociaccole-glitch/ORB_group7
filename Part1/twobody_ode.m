
function dX = twobody_ode(~, X, mu)
% TWOBODY_ODE  Keplerian equations of motion, eq. (4) of the assignment:
%   r_ddot = -mu/|r|^3 * r
% State X = [r; v] (6x1) in km and km/s, inertial frame F_I.
r  = X(1:3);
v  = X(4:6);
dX = [v; -mu/norm(r)^3*r];
end
