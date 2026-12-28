function A = arm_params()
% ARM_PARAMS  Data of the robotic capture phase (assignment, Sec. 1.4).
% Units: m, kg, s, rad. All vectors expressed in the base frame F_B
% (z_B = outward radial at A, x_B along vA, y_B = z_B x x_B), origin O_B at
% the centre of the target module.
A.a0   = 2.5;                    % target module cube side            [m]
A.l    = [0.5; 2.5; 2.5];        % link lengths l1,l2,l3              [m]
A.m    = [10; 25; 25];           % link masses                        [kg]
A.ach  = 1.5;                    % chaser cube side                   [m]
A.mch  = 500;                    % chaser mass                        [kg]
A.Fc   = 20;                     % capture force magnitude            [N]
A.dtc  = 0.5;                    % capture duration                   [s]
A.vres = 0.02;                   % chaser residual velocity           [m/s]
A.rD   = [0; 2.0; 4.0];          % grapple fixture D in F_B           [m]
A.q0   = [0; pi/2; -pi/2];       % initial arm configuration          [rad]
A.qg   = [1.5708; 1.6513; -1.8494];   % grasping configuration        [rad]

% J_i precedes the rotation, J_i^+ follows it, L_i is at the link CoM.
% In the zero configuration all axes are aligned with F_B.
A.axes = [0 0 0; 0 1 1; 1 0 0];       % columns: z, y, y in the joint frames
offset = [A.a0; A.l(1:2)]/2;
for i = 1:3
    A.T_Lprev_J(:,:,i) = htm(eye(3), [0; 0; offset(i)]);
    A.T_Jp_L(:,:,i)    = htm(eye(3), [0; 0; A.l(i)/2]);
end
A.T_L3_E = htm(eye(3), [0; 0; A.l(3)/2]);
A.chaserCentre = A.rD + [0; 0; A.ach/2];
A.FE = [0; 0; -A.Fc];                 % chaser on end-effector, in F_B [N]

% Task 5 uses SI units throughout (Part 1 stores lengths in km).
A.RP = 1400e3;                        % disk radius [m]
A.mP = 1e14;                          % disk mass [kg]
A.omegaP = 2*pi/(4*365.25*86400);     % disk angular speed [rad/s]
A.Ms = 500;                           % illustrative servicer mass [kg], assumed
end
