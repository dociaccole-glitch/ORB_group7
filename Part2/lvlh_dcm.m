function C = lvlh_dcm(rA, vA)
% LVLH_DCM  Rotation matrix C_LI from the inertial frame to the LVLH frame
% attached to the target A, eqs. (15)-(16):
%   k = -rA/|rA|,  j = -hA/|hA|  (hA = rA x vA),  i = j x k
% Input : rA, vA (3x1) inertial position and velocity of A
% Output: C (3x3), rows = [i; j; k] expressed in the inertial frame
rA = rA(:);  vA = vA(:);
kh = -rA/norm(rA);
hA = cross(rA, vA);
jh = -hA/norm(hA);
ih = cross(jh, kh);
C  = [ih.'; jh.'; kh.'];
end
