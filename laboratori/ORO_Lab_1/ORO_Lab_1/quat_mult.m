function q = quat_mult(q1, q2)

q = [q2(4) q2(3) -q2(2) q2(1);
     -q2(3) q2(4) q2(1) q2(2);
     q2(2) -q2(1) q2(4) q2(3);
     -q2(1) -q2(2) -q2(3) q2(4)]*q1;

end