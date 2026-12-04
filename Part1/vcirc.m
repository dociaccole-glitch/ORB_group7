function v = vcirc(mu, r)
% VCIRC  Circular orbital velocity (as in Lab 2, Exercise 1):
%   v = sqrt(mu/r)
% mu [km^3/s^2], r [km] (vector allowed)  ->  v [km/s]
v = sqrt(mu./r);
end
