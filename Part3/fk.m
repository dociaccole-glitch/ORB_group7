function [T_L, T_E, T_L0_J] = fk(q, e, T_Lprev_J, T_Jp_L, T_L3_E)
    n = numel(q);
    T_L = cell(1, n+1);
    
    T_L{1} = eye(4);%T_l0 
    T_L0_J= cell(1, n);
    for i = 1:n
        T_J = htm(rodrigues(e{i}, q(i)), zeros(3,1));   % J_i -> J_i^+
        T_L{i+1} =T_L{i}*T_Lprev_J{i}*T_J*T_Jp_L{i};
        T_L0_J{i}= T_L{i}*T_Lprev_J{i}*T_J; % pose of J_i^+ wrt L0 (same origin and axis as J_i)
    end
    T_E = T_L{end}* T_L3_E;
end