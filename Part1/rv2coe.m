function K = rv2coe(mu, r, v)
% RV2COE  Orbital elements from the Cartesian state (r, v).
% Input : mu [km^3/s^2], r [km] (3x1), v [km/s] (3x1)
% Output: struct K with
%   a   semi-major axis  a = -mu/(2*eps),  eps = v^2/2 - mu/r   [km]
%   e   eccentricity     |(v x h)/mu - r/|r||,  h = r x v        [-]
%   i   inclination      acos(h_z/|h|)                           [rad]
r = r(:);  v = v(:);
h   = cross(r, v);
eps = 0.5*dot(v,v) - mu/norm(r);
K.a = -mu/(2*eps);
K.e = norm(cross(v, h)/mu - r/norm(r));
K.i = acos(h(3)/norm(h));
end
