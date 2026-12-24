ORO27 - Final Project - PART 2 (Relative dynamics and rendezvous)
=================================================================
Task 1    HCW state-space form and state transition matrix -> Part2_Task1_HCW_STM.m
Task 2    Initial relative state + uncontrolled propagation -> Part2_Task2_InitialState.m
Tasks 3-4 Two-impulse rendezvous, dV budget, dependence on Tr -> Part2_Task3_Task4_Rendezvous.m
Task 5    Controlled/uncontrolled trajectories, time histories -> Part2_Task5_Plots.m
Task 6    Nonlinear Keplerian propagation and comparison    -> Part2_Task6_Nonlinear.m
Task 7    Collision check with the disk                     -> Part2_Task7_Collision.m
Derivations and results (formulas, figures)                 -> Part2_Report.pdf

How to run
----------
1. Keep the repository layout: Part1/ and Part2/ side by side. part2_setup.m adds
   ../Part1 to the MATLAB path (pss_parameters.m, hohmann.m, vcirc.m, visviva.m,
   twobody_ode.m) and loads ../Part1/results_P1_task3.mat (produced by
   Part1_Task3_Phasing.m; it contains P, H, Ph).
2. With Part2/ as the current folder, run in order:
       >> Part2_Task1_HCW_STM
       >> Part2_Task2_InitialState
       >> Part2_Task3_Task4_Rendezvous
       >> Part2_Task5_Plots
       >> Part2_Task6_Nonlinear          (must precede Task 7)
       >> Part2_Task7_Collision
3. Results are printed in the Command Window, figures are saved as PNG and
   numerical results as results_P2_taskXX.mat.

Files
-----
part2_setup.m      Loads results_P1_task3.mat and builds the common data of Part 2:
                   mean motion nA = sqrt(muP/RP^3) (eq. 20), angle thf of chaser and
                   A at the end of the Hohmann, inertial states, LVLH matrix C_LI,
                   initial relative state rho0, rhod0 (eqs. 17, 19).
hcw_stm.m          Closed-form 6x6 state transition matrix Phi(n,t) of the HCW equations.
hcw_propagate.m    Free HCW propagation X(t) = Phi(t)*X0 on a time grid.
rendezvous_dv.m    Two-impulse HCW rendezvous: dV1, dV2, rhod(Tr-).
lvlh_dcm.m         C_LI of the LVLH frame attached to A, eqs. (15)-(16).
target_state.m     Inertial position/velocity of A on the rotating rim, eqs. (8)-(11).
Part2_Task*.m      Main scripts (one per task, see above).

Conventions and units
---------------------
LVLH frame of A: x = V-bar (along vA), y = H-bar (opposite to hA), z = R-bar
(radially INWARD). Plots use a reversed z axis so that "up" is radially outward.
Internal units: km, s, rad. Velocities and dV are printed in mm/s.
The time origin of Part 2 is the completion of the Hohmann transfer.

Method and key results (Tr = 90 days)
-------------------------------------
Initial relative state (analytical = numerical):
  rho0  = [0; 0; -Hp] = [0; 0; -20] km        (chaser outside the rim, R2 > RP)
  rhod0 = [R2*(n2 - omegaP); 0; 0] = [-2.1232; 0; 0] mm/s
HCW rendezvous (eq. 21 with nA, the target is the origin):
  dV_r,1 = [+1.1017; 0; +2.8140] mm/s, |dV_r,1| = 3.0220 mm/s
  dV_r,2 = [-0.9513; 0; -2.2668] mm/s, |dV_r,2| = 2.4583 mm/s
  dV_r   = 5.4803 mm/s,  dV_H = 3.9679 mm/s  ->  dV_tot = 9.4482 mm/s
  y(t) = 0 (no out-of-plane initial offset or velocity).
Dependence on Tr: dV_r decreases from ~46 mm/s (10 d) to ~1.0 mm/s (~1000 d); the
  in-plane Phi_rv is singular at n*Tr ~ 8.87 rad (~2080 d). Long durations are not
  reliable (see Task 6: the error grows as Tr^2).
Nonlinear propagation (rigid rotating target, same dV): final position error
  |rho(Tr)| = 1.93 km, velocity error |rhod(Tr+)| = 0.51 mm/s.
  With a Keplerian target (diagnostic) the errors drop to 0.031 km and 0.0056 mm/s:
  the error is due to the target being non-Keplerian (omegaP/nA = 1.0093, residual
  acceleration (omegaP^2 - nA^2)*RP = 6.34e-14 km/s^2, 0.5*a*Tr^2 = 1.92 km), not to
  the nonlinearity of gravity. This is the physical motivation of the optional
  "Generalized Relative Dynamics" extension.
Collision: the trajectory lies in the disk plane and approaches the rim from outside;
  radial clearance > 0 for all t < Tr (HCW: clearance decreases monotonically to 0 at Tr; nonlinear:
  ends 1.89 km outside the rim). No intersection with the disk.

Open point on the assignment
----------------------------
The text states that "at the initial time the disk lies on the x-z plane", but eqs. (7)-(8),
the rotation about Z and the planar trajectories imply a disk in the x-y plane. The code
assumes the x-y plane (disk normal = Z_P). Please confirm with the instructors.
