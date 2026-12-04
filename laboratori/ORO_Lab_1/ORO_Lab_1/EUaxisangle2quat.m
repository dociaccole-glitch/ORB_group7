function q = EUaxisangle2quat(e, theta)

e = e / norm(e);

qv = e * sin(theta/2);
qs = cos(theta/2);

q = [qv; qs];
end