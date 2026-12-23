%% ORO27 - Final Project - PART 3, Task 3
% Twist Propagation Matrices B_ij, Twist Propagation Vectors p_i, matrices
% Nl, Nd and System Jacobian N = Nl*Nd (Unit 15, slides 14-33), in q0 and qg.
%
% Conventions:
%   twist   t_i = [omega_i; rdot_i]   (CoM of link i), components in F_B
%   u       = [omega_0; rdot_0; q1dot; q2dot; q3dot]     (6+n = 9)
%   t       = [t0; t1; t2; t3] = N*u                     (6(n+1) = 24)
%
% Requires results_P3_task2.mat (Part3_Task2_FK.m).
% Functions used: system_jacobian.m, twist_B.m, skew.m, fk.m
% Output: results_P3_task3.mat

clear; close all; clc
load('results_P3_task2.mat', 'A', 'K');

configs = {K.q0, K.qg};
names   = {'q0', 'qg'};

for k = 1:2
    q = configs{k};
    S = system_jacobian(q, A);
    fprintf('\n==================== %s = [%.4f %.4f %.4f] rad ====================\n', ...
            names{k}, q);

    fprintf('\nJoint axes e_i and vectors g_i (joint i -> CoM of link i), in F_B:\n');
    for i = 1:3
        fprintf('  e%d = [%8.4f %8.4f %8.4f]   g%d = [%8.4f %8.4f %8.4f] m\n', ...
                i, S.e(:,i), i, S.g(:,i));
    end

    fprintf('\nTwist Propagation Vectors p_i = [e_i; e_i x g_i]:\n');
    for i = 1:3
        fprintf('  p%d = [%8.4f %8.4f %8.4f | %8.4f %8.4f %8.4f]^T\n', i, S.p{i});
    end

    fprintf('\nVectors c_ij = r_j - r_i  (B_ij = [I 0; skew(c_ij) I]), in m:\n');
    for i = 1:3
        for j = 0:i-1
            fprintf('  c%d%d = [%8.4f %8.4f %8.4f]\n', i, j, S.r(:,j+1) - S.r(:,i+1));
        end
    end

    fprintf('\nTwist Propagation Matrices B_ij (i > j; B_ii = eye(6)):\n');
    for i = 1:3
        for j = 0:i-1
            fprintf('B_%d%d =\n', i, j);
            fprintf('  %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f\n', S.B{i+1,j+1}');
        end
    end

    fprintf('\nMatrix Nl (24x24, block-lower-triangular):\n');
    disp(S.Nl)
    fprintf('\nMatrix Nd (24x9, block-diagonal):\n');
    disp(S.Nd)

    fprintf('\nSystem Jacobian N (rows grouped by link 0..3):\n');
    for i = 0:3
        fprintf('  -- t%d --\n', i);
        fprintf('  %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f\n', ...
                S.N(6*i+(1:6),:)');
    end
    Res.(names{k}) = S;
end

%% Checks (in q0, qg and 20 random configurations)
rng_q = [K.q0; K.qg; 2*pi*rand(20,3) - pi];
z = [0;0;1];
err_cf = 0; err_fd = 0; err_B = 0;
h = 1e-6;
for k = 1:size(rng_q,1)
    q = rng_q(k,:);
    S = system_jacobian(q, A);

    % 1) dimensions and rank
    assert(isequal(size(S.Nl), [24 24]) && isequal(size(S.Nd), [24 9]));
    assert(isequal(size(S.N),  [24 9])  && rank(S.N) == 9);

    % 2) transitive property B_ik*B_kj = B_ij
    err_B = max([err_B, norm(S.B{3,2}*S.B{2,1} - S.B{3,1}), ...
                        norm(S.B{4,3}*S.B{3,1} - S.B{4,1})]);

    % 3) closed-form expressions of p_i and c_ij
    u = @(th) [sin(th)*cos(q(1)); sin(th)*sin(q(1));  cos(th)];
    w = @(th) [cos(th)*cos(q(1)); cos(th)*sin(q(1)); -sin(th)];
    e2 = [-sin(q(1)); cos(q(1)); 0];
    a = q(2);  b = q(2) + q(3);
    p_cf = {[z; 0;0;0], [e2; 1.25*w(a)], [e2; 1.25*w(b)]};
    r_cf = [zeros(3,1), 1.5*z, 1.75*z + 1.25*u(a), ...
            1.75*z + 2.5*u(a) + 1.25*u(b)];
    for i = 1:3
        err_cf = max(err_cf, norm(S.p{i} - p_cf{i}));
    end
    err_cf = max(err_cf, norm(S.r - r_cf));

    % 4) joint columns of N (and of J_E) against central finite differences
    for m = 1:3
        dq = zeros(1,3); dq(m) = h;
        Sp = system_jacobian(q+dq, A);  Sm = system_jacobian(q-dq, A);
        for i = 1:3
            v_fd   = (Sp.r(:,i+1) - Sm.r(:,i+1))/(2*h);
            err_fd = max(err_fd, norm(v_fd - S.N(6*i+(4:6), 6+m)));
        end
        vE_fd  = (Sp.rE - Sm.rE)/(2*h);
        err_fd = max(err_fd, norm(vE_fd - S.JE(4:6, 6+m)));
    end
end
fprintf('\nChecks on %d configurations:\n', size(rng_q,1));
fprintf('  size(N) = 24 x 9, rank 9                      : OK\n');
fprintf('  B_ik*B_kj - B_ij (transitivity)       max err : %.2e\n', err_B);
fprintf('  closed-form p_i, r_i vs numeric       max err : %.2e\n', err_cf);
fprintf('  N, J_E vs finite differences          max err : %.2e\n', err_fd);
assert(err_B < 1e-12 && err_cf < 1e-12 && err_fd < 1e-6);

save('results_P3_task3.mat', 'Res');
fprintf('Results saved to results_P3_task3.mat\n');
