function B = twist_B(ri, rj)
% TWIST_B  Shift [omega; v] from point j to i, in the same frame.
% v_i = v_j + omega x (r_i - r_j). Unit 15, slide 16.
B = [eye(3), zeros(3); cpm(rj - ri), eye(3)];
end
