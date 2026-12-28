function T = htm(R, p)
% HTM  Homogeneous transformation matrix from rotation R (3x3) and translation p (3x1).
T = [R, p(:); 0 0 0 1];
end
