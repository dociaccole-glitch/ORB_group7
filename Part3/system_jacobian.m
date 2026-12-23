function S = system_jacobian(q, A)
% System Jacobian N = Nl*Nd of the base + 3R arm (Unit 15, slides 16-33).
%   u = [omega0; v0; qdot] (6+n),   t = [t0; t1; t2; t3] = N*u,  t_i = [omega_i; v_i]
%   All vectors are expressed in F_B (treated as inertial), so P0 = eye(6).
    n = 3;
    [T_L, T_E, T_J] = fk(q, A.e, A.T_Lprev_J, A.T_Jp_L, A.T_L3_E);

    r = zeros(3, n+1);                  % origins of L0..L3 (link CoMs)
    for i = 0:n
        r(:,i+1) = T_L{i+1}(1:3,4);
    end
    rE = T_E(1:3,4);

    P0 = eye(6);
    p  = cell(1,n);  eI = zeros(3,n);  g = zeros(3,n);
    for i = 1:n
        eI(:,i) = T_J{i}(1:3,1:3) * A.e{i};     % joint axis in F_B
        g(:,i)  = r(:,i+1) - T_J{i}(1:3,4);     % joint i -> CoM of link i
        p{i}    = [eI(:,i); cross(eI(:,i), g(:,i))];
    end

    B  = cell(n+1, n+1);
    Nl = zeros(6*(n+1));
    for i = 0:n
        for j = 0:i
            B{i+1,j+1} = twist_B(r(:,i+1), r(:,j+1));
            Nl(6*i+(1:6), 6*j+(1:6)) = B{i+1,j+1};
        end
    end
    Nd = blkdiag(P0, p{1}, p{2}, p{3});
    N  = Nl * Nd;

    % Jacobian of the end-effector point E (slide 33)
    JE = [twist_B(rE, r(:,1))*P0, zeros(6,n)];
    for i = 1:n
        JE(:,6+i) = twist_B(rE, r(:,i+1)) * p{i};
    end

    S.r = r;  S.rE = rE;  S.e = eI;  S.g = g;  S.p = p;  S.B = B;
    S.Nl = Nl;  S.Nd = Nd;  S.N = N;  S.JE = JE;  S.T_J = T_J;  S.T_E = T_E;
end
