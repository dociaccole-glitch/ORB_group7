function [rA, vA] = target_state(P, thf, t)
% TARGET_STATE  Inertial position and velocity of the assembly point A on
% the rotating rim, eqs. (8)-(11). Time t is measured from the completion
% of the Hohmann transfer, when A is at the angle thf.
% Input : P (pss_parameters struct), thf [rad], t [s] (scalar)
% Output: rA [km], vA [km/s]  (3x1, inertial)
th = thf + P.omegaP*t;
rA = P.RP*[cos(th); sin(th); 0];
vA = cross([0; 0; P.omegaP], rA);
end
