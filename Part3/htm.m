function T = htm(R, b)
% Costruisce una HTM 4x4 da rotazione R (3x3) e traslazione b (3x1)
    T = [R, b; 0 0 0 1];
end