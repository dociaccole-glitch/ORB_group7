function R = rot_z(a)
% ROT_Z  Elementary rotation about z by angle a [rad] (right-hand rule).
c = cos(a);  s = sin(a);
R = [c -s 0; s c 0; 0 0 1];
end
