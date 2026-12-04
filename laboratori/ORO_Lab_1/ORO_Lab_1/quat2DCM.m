function C = quat2DCM(q)

e(3);
eps = [q(1) q(2) q(3)]';
eta = q(4);
eps_cross = crossmatrix(eps);

C = (eta^2 - eps'*eps)*E + 2*(eps*eps') - 2*eta*eps_cross;

end