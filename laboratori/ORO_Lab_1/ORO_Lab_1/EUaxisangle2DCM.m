function C = EUaxisangle2DCM (e, theta)

e = e / norm(e);
E = eye(3);
e_cross = crossmatrix (e);

C = cos(theta)*E + (1-cos(theta))*(e * e') - sin(theta)*e_cross;

end