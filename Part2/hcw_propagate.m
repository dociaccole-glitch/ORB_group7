function X = hcw_propagate(n, X0, t)
% HCW_PROPAGATE  Free (uncontrolled) HCW propagation X(t) = Phi(t)*X0.
% Input : n [rad/s], X0 (6x1) [km, km/s], t vector of times [s]
% Output: X (numel(t) x 6), one state per row.
X0 = X0(:);
t  = t(:);
X  = zeros(numel(t), 6);
for k = 1:numel(t)
    X(k,:) = (hcw_stm(n, t(k))*X0).';
end
end
