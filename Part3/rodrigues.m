function R = rodrigues(e, q)
    % q must be in rad, e Euler's axis
    e = e(:);
    e_x = [   0   -e(3)  e(2);
            e(3)    0   -e(1);
           -e(2)  e(1)    0  ];
       
    R = cos(q)*eye(3) + (1 - cos(q))*(e*e') + sin(q)*e_x;
end