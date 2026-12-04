function v = visviva(mu, r, a)
% VISVIVA  Speed on a Keplerian orbit with semi-major axis a at distance r
% from the focus (vis-viva equation):
%   v^2 = mu*(2/r - 1/a)
% For a = r it reduces to the circular velocity (vcirc).
v = sqrt(mu.*(2./r - 1./a));
end
