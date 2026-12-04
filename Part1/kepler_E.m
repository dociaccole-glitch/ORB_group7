function E = kepler_E(M, e)
% KEPLER_E  Solves Kepler's equation  M = E - e*sin(E)  with Newton's method.
% M [rad] (vector allowed), 0 <= e < 1  ->  E [rad]
E = M + e*sin(M);                         % starting guess
for k = 1:50
    dE = (E - e*sin(E) - M)./(1 - e*cos(E));
    E  = E - dE;
    if max(abs(dE)) < 1e-14, break; end
end
end
