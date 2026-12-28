function R = rot_y(a)
% ROT_Y  Elementary rotation about y by angle a [rad] (right-hand rule).
c = cos(a);  s = sin(a);
R = [c 0 s; 0 1 0; -s 0 c];
end
