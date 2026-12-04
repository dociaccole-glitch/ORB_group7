function H = hohmann(mu, R1, R2)
% HOHMANN  Two-impulse Hohmann transfer between coplanar circular orbits
% of radius R1 (departure) and R2 (arrival). Valid both for R2>R1
% (outward transfer) and R2<R1 (inward transfer).
%
% Input : mu [km^3/s^2], R1, R2 [km]
% Output: struct H with
%   aT, eT        semi-major axis [km] and eccentricity of the transfer ellipse
%   vc1, vc2      circular velocities on the initial and final orbits [km/s]
%   vT1, vT2      velocities on the transfer ellipse at R1 and R2 [km/s]
%   dV1, dV2      SIGNED (tangential) velocity increments:
%                 >0 acceleration (prograde), <0 braking (retrograde)
%   dVH           minimum total cost |dV1|+|dV2| [km/s]
%   tH            transfer time (half period of the ellipse) [s]

H.aT  = (R1 + R2)/2;                       % transfer ellipse semi-major axis
H.eT  = abs(R1 - R2)/(R1 + R2);            % transfer ellipse eccentricity

H.vc1 = vcirc(mu, R1);                     % initial circular orbit
H.vc2 = vcirc(mu, R2);                     % final circular orbit

H.vT1 = visviva(mu, R1, H.aT);             % ellipse, departure point
H.vT2 = visviva(mu, R2, H.aT);             % ellipse, arrival point

H.dV1 = H.vT1 - H.vc1;                     % first impulse  (at R1)
H.dV2 = H.vc2 - H.vT2;                     % second impulse (at R2)
H.dVH = abs(H.dV1) + abs(H.dV2);           % total cost

H.tH  = pi*sqrt(H.aT^3/mu);                % half period of the ellipse
end
