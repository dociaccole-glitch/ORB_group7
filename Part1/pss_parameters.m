function P = pss_parameters()
% PSS_PARAMETERS  Mission data for "Planetary Sunshade In-Orbit Assembly"
% (ORO27 assignment, Sec. 1). Returns a struct P with all parameters in
% consistent units: km, kg, s, rad.
% Meant to be reused in the following tasks as well.

P.G      = 6.67430e-20;          % universal gravitational constant [km^3/(kg s^2)]
P.RP     = 1400;                 % PSS disk radius             [km]
P.mP     = 1e14;                 % PSS disk mass               [kg]
P.muP    = P.G*P.mP;             % gravitational parameter     [km^3/s^2]  eq.(3)

P.year   = 365.25*86400;         % one year                    [s]
P.TP     = 4*P.year;             % PSS rotational period       [s]         eq.(2)
P.omegaP = 2*pi/P.TP;            % PSS angular velocity        [rad/s]     eq.(9)

P.Hm     = 200;                  % initial orbit clearance     [km]        eq.(5)
P.Hp     = 20;                   % parking orbit clearance     [km]        eq.(13)
P.R1     = P.RP + P.Hm;          % initial orbit radius        [km]        eq.(6)
P.R2     = P.RP + P.Hp;          % parking orbit radius        [km]        eq.(14)

P.thetaS0 = pi/4;                % spacecraft initial phase    [rad]       eq.(7)
P.Tr      = 90*86400;            % rendezvous duration (Part 2) [s]        eq.(20)
end
