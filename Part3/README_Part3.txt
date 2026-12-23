ORO27 - Final Project - PART 3
==============================
Task 1: degrees of freedom (Grubler)   -> no script (analytical, see below)
Task 2: frames and forward kinematics  -> Part3_Task2_FK.m
Task 3: twist propagation, N           -> Part3_Task3_Jacobian.m
Task 4: generalized forces, impulse    -> Part3_Task4_Forces.m
Task 5: comments and supporting numbers-> Part3_Task5_Analysis.m

How to run
----------
1. Open MATLAB in the Part3 folder (or addpath the folder).
2. Run the scripts in this order:
       >> Part3_Task2_FK
       >> Part3_Task3_Jacobian
       >> Part3_Task4_Forces
       >> Part3_Task5_Analysis
   Part3_Task2_FK saves results_P3_task2.mat (A = arm data and constant
   HTMs, K = kinematics results in q0 and qg), which is loaded by the
   scripts of Tasks 3, 4 and 5 (they do not depend on each other).
   Each script saves its own results_P3_taskN.mat; the figures of Tasks 4
   and 5 are saved as PNG files in the current folder.

Files
-----
Part3_Task2_FK.m      Task 2: main script. Defines the arm data (a0, l, joint
                       axes), the constant HTMs of each joint, runs the forward
                       kinematics in q = 0, q0 and qg, checks the end-effector
                       position against the grapple fixture D, symbolic check
                       of the closed-form FK, drawing of q0 and qg.
fk.m                   Recursive forward kinematics (Unit 15, slides 29 and 32).
                       Input: q, joint axes e_i, constant HTMs L_{i-1}->J_i,
                       J_i^+->L_i and L_3->E. Output: poses of the link frames
                       L_i w.r.t. L0, pose of E, poses of the joint frames
                       J_i^+ w.r.t. L0 (same origin and axis as J_i).
                       Works with numeric and symbolic q.
htm.m                  Builds a 4x4 HTM from a rotation R (3x3) and a
                       translation b (3x1).
rodrigues.m            Joint displacement rotation by Euler/Rodrigues formula
                       R = cos(q) E3 + (1 - cos(q)) e e' + sin(q) [e x]
                       (Unit 15, slide 30).
plot_arm.m             Draws the arm as segments joining the joint origins and
                       the end-effector point E.
draw_cube.m            Draws a cube of given side and centre, aligned with F_B
                       (target module and chaser).

Part3_Task3_Jacobian.m Task 3: main script. Builds p_i, B_ij, Nl, Nd and N in q0
                       and qg, prints them and checks the results.
system_jacobian.m      Computes Nl, Nd, N and the end-effector Jacobian J_E for
                       a given q.
twist_B.m              Twist Propagation Matrix between two points.
skew.m                 Cross-product matrix.
Part3_Task4_Forces.m   Task 4: main script. Generalized forces in five
                       configurations, capture impulse and figures.
Part3_Task5_Analysis.m Task 5: main script. Joint torques over (q2,q3), base
                       reactions on the PSS and free-floating case.
link_mass_matrix.m     System mass matrix (used only for the free-floating case).

Units: m, kg, rad.


Task 1 - Method and results
---------------------------
Task 1 involves only elementary arithmetic, so no MATLAB script is provided;
the computation is reported here and in the report.

Grubler's formula in 3D space (m = 6):
  DOF = m (N - 1 - J) + sum(f_i)
N = number of bodies including the ground, J = number of joints, f_i = DOF
of the i-th joint (f_i = 1 for the three revolute joints).

  Target module rigidly connected to the PSS (fixed base):
    ground = PSS + target module (one body), links 1-3 -> N = 4, J = 3
    DOF = 6 (4 - 1 - 3) + 3 = 3
    check: D_base + D_joints = 0 + 3 = 3

  Target module free to move in space (free-flying base):
    ground (inertial space), target module, links 1-3 -> N = 5, J = 3
    (no joint between the module and the ground)
    DOF = 6 (5 - 1 - 3) + 3 = 9
    check: D_base + D_joints = 6 + 3 = 9

Operational control modes of a satellite-manipulator system (discussed in
the report): free-flying (base position and attitude actively controlled),
attitude-controlled (only the base attitude is controlled), free-floating
(base not controlled, the system momentum is conserved). During the capture
the chaser is not controlled (Section 1.4 of the assignment), i.e. it is
treated as a free-floating body.


Task 2 - Method and results
---------------------------
Frame convention (Unit 15, slides 24-31):
  - L0: origin in O_B (centre of the target module, assumed homogeneous, so
    it is also its centre of mass), axes aligned with F_B. With this choice
    the position of E is directly comparable with B_r_OBD given in the text.
  - J_i: origin on joint i, rigidly connected to link i-1; J_i^+: rotated
    from J_i by q_i about e_i, rigidly connected to link i.
  - L_i: origin in the centre of mass of link i (mid-length of the
    homogeneous slender cylinder).
  - In the zero configuration (arm fully extended along z_B) all the frames
    are parallel to F_B, so every constant HTM is a pure translation along z.
  - Joint axes (components in J_i): e1 = [0;0;1], e2 = e3 = [0;1;0].

Two successive link frames (slide 29):
  L_{i-1}T_{L_i} = L_{i-1}T_{J_i} * J_iT_{J_i^+}(q_i) * J_i^+T_{L_i}
Recursion (slide 32):
  L0T_{L_i} = L0T_{L_{i-1}} * L_{i-1}T_{L_i},     L0T_E = L0T_{L3} * L3T_E

Constant translations (along z, zero configuration):
  L0 -> J1 : a0/2 = 1.25 m      J1+ -> L1 : l1/2 = 0.25 m
  L1 -> J2 : l1/2 = 0.25 m      J2+ -> L2 : l2/2 = 1.25 m
  L2 -> J3 : l2/2 = 1.25 m      J3+ -> L3 : l3/2 = 1.25 m
  L3 -> E  : l3/2 = 1.25 m

Closed-form forward kinematics (rho = in-plane distance, h = height above J2):
  rho = l2 sin(q2) + l3 sin(q2+q3)
  h   = l2 cos(q2) + l3 cos(q2+q3)
  r_E(q) = [ rho cos(q1) ;  rho sin(q1) ;  a0/2 + l1 + h ]
         = b + Rz(q1) [rho; 0; h],    b = [0; 0; a0/2 + l1]
  Link orientations: R_L1 = Rz(q1), R_L2 = Rz(q1) Ry(q2),
                     R_L3 = Rz(q1) Ry(q2+q3)
The symbolic check in the script confirms that Rz(-q1) (r_E - b) does not
depend on q1.

Planar analysis: J1 only rotates about z_B the plane in which J2 and J3
work, without changing the shape of the arm. D has x = 0, so it lies in the
y_B-z_B plane, which is reached with q1 = pi/2 (qg). Note that q0 has
q1 = 0, i.e. the arm lies in the x_B-z_B plane: same planar shape, rotated
by 90 deg about z_B.

Verification:
                  r_E [m]                       expected
  q = 0           [0; 0; 6.75]                  a0/2 + l1 + l2 + l3 along z_B               
  qg              [-0.0000; 1.9999; 4.0001]     D = [0; 2.0; 4.0]

  |r_E(qg) - D| ~ 1e-4 m: residual due to qg being given with 4 decimals
  (1.5708 > pi/2 gives cos(q1) ~ -3.7e-6, hence x ~ -7e-6 m).
The positive sign of e2 and e3 (+y_B) is consistent with the data: qg
brings the end-effector onto the grapple fixture D.

Drawing: 3D view and two planar views (x_B-z_B for q0, y_B-z_B for qg) with
the target module, the chaser and D. Links are drawn as segments joining the
joint origins (thickness not represented). The chaser centre is assumed at
D + [0; 0; a_ch/2] (D at the centre of the face pointing towards the target,
attitude aligned with F_B).


Task 3 - Method and results
---------------------------
Twist propagation (Unit 15, slides 14-22), with t_i = [omega_i; rdot_i] the
twist of link i referred to its centre of mass:
  t_i  = B_{i,i-1} t_{i-1} + p_i qdot_i
  B_ij = [E3, 0; skew(c_ij), E3],    c_ij = r_j - r_i
  p_i  = [e_i; e_i x g_i]            (revolute joints)
g_i goes from joint i to the centre of mass of link i. All vectors are
expressed in F_B, treated as inertial, so P0 = E6.

System Jacobian (slides 29-31):
  t = N u,   N = Nl Nd,   u = [omega_0; rdot_0; qdot]
  Nl = block-lower-triangular, blocks B_ij (identity on the diagonal)
  Nd = blkdiag(P0, p1, p2, p3)
Sizes: Nl 24x24, Nd 24x9, N 24x9 = 6(n+1) x (6+n) with n = 3.
The full numerical matrices in q0 and qg are printed by the script and saved
in results_P3_task3.mat (struct Res).

Verification (q0, qg and random configurations):
  size and rank of N             24x9, rank 9
  B_ik B_kj = B_ij               satisfied
  N and J_E (joint columns)      agree with finite differences of the FK


Task 4 - Method and results
---------------------------
F_E = [0; 0; -20] N acts in E. It is moved to the centre of mass of link 3,
w3 = [(r_E - r_3) x F_E; F_E] (the other wrenches are zero), and then
  tau = N' w = [tau_0; tau_m],   tau_0 = [n_0; f_0]
Since F_E is along z_B the result also has a simple closed form:
  f_0   = F_E,   n_0 = r_E x F_E
  tau_1 = 0
  tau_2 = Fc (l2 sin(q2) + l3 sin(q2+q3))
  tau_3 = Fc l3 sin(q2+q3)
tau is the effect of the external force: the actuators have to apply -tau_m.

Results (f_0 = [0; 0; -20] N and tau_1 = 0 in all cases, moments in N m):
  configuration             n_0             tau_2    tau_3
  qg                        [-40; 0; 0]      40.0     -9.8
  qg, other elbow           [-40; 0; 0]      40.0     49.8
  q0                        [0; 50; 0]       50.0      0.0
  vertical   [pi/2,0,0]     [0; 0; 0]         0.0      0.0
  horizontal [pi/2,pi/2,0]  [-100; 0; 0]    100.0     50.0

n_0 and tau_2 grow with the distance of E from the z_B axis, while tau_3
depends on the inclination of the last link (q2+q3). The two elbow solutions
give the same base reactions but different joint torques.

Capture impulse: Fc dtc = 10 N s = m_ch v_res, so the final velocity of the
chaser is zero (checked also with ode45). The force passes through its centre
of mass, so no rotation is induced. The chaser moves only 5 mm during the
capture, hence the configuration is considered constant.

Figures: Part3_Task4_configs.png, Part3_Task4_torques.png,
         Part3_Task4_impulse.png


Task 5 - Comments
-----------------
Joint torques: the minimum (zero) is obtained with the links aligned with F_E
and the maximum (|tau_m| = 111.8 N m) with the arm extended perpendicular to
it (q2 = +-90 deg, q3 = 0). The aligned configurations are singular and do
not reach D. Among the configurations reaching D, qg is one of those with the
lowest torques (41.2 against 63.9 N m).

Base reactions: tau_0 is transmitted through the module to its interface with
the PSS rim. The module can be considered fixed because of the very large mass
of the PSS: the velocity change is about 1e-13 m/s and the angular velocity
change about 4e-25 rad/s (omega_P = 5e-8 rad/s).

Free-floating servicer: no external reaction balances tau_0, so the base moves.
The joint torques depend on the inertia properties through the generalized
Jacobian J* = J_Em - J_E0 H0^-1 H0m, with H = N' M N, and a smaller impulse is
needed to stop the relative motion.
Example in qg with locked joints, assuming a servicer equal to the target
module (cube of side a0) with mass 500 kg, not given in the assignment:
                                 fixed base    free-floating
  tau_2 [N m]                       40.0           27.6
  tau_3 [N m]                       -9.8          -12.7
  required impulse [N s]            10.0            2.7
With the same force and duration the chaser would bounce back at about
0.05 m/s.

Figures: Part3_Task5_torquemap.png, Part3_Task5_freefloating.png
