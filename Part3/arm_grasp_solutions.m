function [Qik, overlap, err] = arm_grasp_solutions(A)
% ARM_GRASP_SOLUTIONS  Exact IK solutions at D and link lengths inside the chaser.
% Check the three centreline segments against the open cube at the hold pose.
% Touching its boundary at E is allowed. No link radius is specified.
[qA, qB] = arm_ik(A.rD, A);
Qik = [qA, qB, [qA(1)-pi; -qA(2:3)], [qB(1)-pi; -qB(2:3)]];
overlap = zeros(3,4);
err = zeros(1,4);
for k = 1:4
    [~, TE, TJ] = arm_fk(Qik(:,k), A);
    P = [reshape(TJ(1:3,4,:),3,3), TE(1:3,4)];
    err(k) = norm(P(:,end)-A.rD);
    for i = 1:3
        overlap(i,k) = length_inside_cube(P(:,i)-A.chaserCentre, ...
                                         P(:,i+1)-A.chaserCentre, A.ach/2);
    end
end
end

function len = length_inside_cube(p, q, halfSide)
% Intersect the interval 0 <= t <= 1 on p + t*(q-p) with each coordinate slab.
d = q-p;
lo = 0; hi = 1; len = 0;
for j = 1:3
    if abs(d(j)) < 1e-12
        if abs(p(j)) >= halfSide-1e-12, return; end
    else
        bounds = ([-halfSide,halfSide]-p(j))/d(j);
        lo = max(lo,min(bounds));
        hi = min(hi,max(bounds));
        if hi <= lo, return; end
    end
end
len = (hi-lo)*norm(d);
if len < 1e-10, len = 0; end
end
