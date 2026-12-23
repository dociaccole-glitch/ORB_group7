function M = link_mass_matrix(q, A, m_base)
% System mass matrix M = blkdiag(M0..M3), M_i = [I_i 0; 0 m_i*E3], in F_B.
% Base: homogeneous cube of side a0 and mass m_base.
% Links: homogeneous slender cylinders (axis = z of L_i).
    T_L = fk(q, A.e, A.T_Lprev_J, A.T_Jp_L, A.T_L3_E);
    I0 = m_base*A.a0^2/6 * eye(3);
    M  = blkdiag(I0, m_base*eye(3));
    for i = 1:3
        m  = double(A.m(i));
        R  = T_L{i+1}(1:3,1:3);
        Ib = m*A.l(i)^2/12 * diag([1 1 0]);
        M  = blkdiag(M, R*Ib*R', m*eye(3));
    end
end
