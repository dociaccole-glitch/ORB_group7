function B = twist_B(r_i, r_j)
% Twist Propagation Matrix B_ij (Unit 15, slide 16), twist t = [omega; v].
% c_ij = r_j - r_i points FROM i TO j, so that v_i = v_j + skew(c_ij)*omega_j.
    B = [eye(3),          zeros(3);
         skew(r_j - r_i), eye(3)];
end
