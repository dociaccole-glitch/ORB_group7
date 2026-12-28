function M = link_mass_matrix(q, A, mBase)
% LINK_MASS_MATRIX  Spatial inertias at the four CoMs, expressed in F_B.
% The illustrative servicer is a uniform cube of side a0. The links are
% modelled as slender rods (negligible axial inertia, radius unspecified).
TL = arm_fk(q, A);
I0 = mBase*A.a0^2/6 * eye(3);
M = blkdiag(I0, mBase*eye(3));
for i = 1:3
    R = TL(1:3,1:3,i);
    Ib = A.m(i)*A.l(i)^2/12 * diag([1 1 0]);
    M = blkdiag(M, R*Ib*R.', A.m(i)*eye(3));
end
end
