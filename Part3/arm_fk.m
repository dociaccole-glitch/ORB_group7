function [TL, TE, TJ] = arm_fk(q, A)
% ARM_FK  Poses in F_B of link centres of mass, tip E and joint frames J_i^+.
% L_0 = F_B. J_i is attached to link i-1, J_i^+ to link i.
% Unit 15 recursion as in feat/part3/fk.m, with arrays of 4-by-4 HTMs.
% TJ and TL have the same orientation, but different origins.
q = q(:);
TL = zeros(4,4,3);
TJ = zeros(4,4,3);
if isa(q, 'sym')
    TL = sym(TL);
    TJ = sym(TJ);
end

Tprev = eye(4);
for i = 1:3
    % Rodrigues rotation about the unit joint axis expressed in J_i.
    e = A.axes(:,i);
    R = cos(q(i))*eye(3) + (1-cos(q(i)))*(e*e.') + sin(q(i))*cpm(e);
    TJ(:,:,i) = Tprev * A.T_Lprev_J(:,:,i) * htm(R, zeros(3,1));
    TL(:,:,i) = TJ(:,:,i) * A.T_Jp_L(:,:,i);
    Tprev = TL(:,:,i);
end
TE = TL(:,:,3) * A.T_L3_E;
end
