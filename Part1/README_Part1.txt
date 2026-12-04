ORO27 - Final Project - PART 1
==============================
Task 1: Hohmann transfer        -> Part1_Task1_Hohmann.m
Task 2: angular velocities      -> Part1_Task2_AngularVelocities.m
Task 3: initial phasing angle   -> Part1_Task3_Phasing.m
Task 4: mission geometry plots  -> Part1_Task4_Plots.m
Task 5: numerical propagation   -> Part1_Task5_Propagation.m

How to run
----------
1. Open MATLAB in the Part1 folder (or addpath the folder).
2. Run the scripts in order:
       >> Part1_Task1_Hohmann
       >> Part1_Task2_AngularVelocities
       >> Part1_Task3_Phasing
       >> Part1_Task4_Plots
       >> Part1_Task5_Propagation
3. Results are printed in the Command Window and saved to
   results_P1_task1.mat (P = parameters, H = Hohmann results),
   results_P1_task2.mat (P, H, W = angular velocities),
   results_P1_task3.mat (P, H, Ph = phasing angles) and
   results_P1_task5.mat (P, H, Num = propagated arcs), to be reused in the
   following tasks of Part 1. 
   Part1_Task4_Plots exports the three geometry figures (Part1_Task4_3D.png
   Part1_Task4_TopView.png, Part1_Task4_Zoom3D.png).


Files
-----
Part1_Task1_Hohmann.m  Main script: computes dV1, dV2, dVH, tH, checks them
                       against the closed-form expressions and prints them.
pss_parameters.m       All assignment data (RP, mP, muP = G*mP, TP, omegaP,
                       Hm, Hp, R1, R2, thetaS0, Tr) in km, kg, s.
hohmann.m              Generic Hohmann function between two circular orbits
                       (also valid for inward transfers).
vcirc.m                Circular velocity sqrt(mu/r)   (as in Lab 2, Ex. 1).
visviva.m              Vis-viva equation sqrt(mu(2/r - 1/a)).
Part1_Task2_AngularVelocities.m
                       Task 2: mean motions n1, n2 of the initial and parking
                       orbits vs PSS rate omegaP; ratios, relative rates,
                       synodic periods, bar plot.
Part1_Task3_Phasing.m  Task 3: initial phasing angle thetaA0 of the assembly
                       point so that spacecraft and A are aligned at the end
                       of the Hohmann transfer; verification with the position
                       vectors of eqs. (7)-(8) (angular error, radial gap).
                       Saves Ph (thetaA0, thetaS_f, thetaA_f, dthS, dthA).
Part1_Task4_Plots.m    Task 4: loads results_P1_task3.mat (P, H, Ph) and plots
                       the mission geometry in three figures (3D view, top-down
                       X_P-Y_P view, and 3D close-up at arrival t = tH); saves
                       Part1_Task4_3D.png, Part1_Task4_TopView.png and
                       Part1_Task4_Zoom3D.png.
Part1_Task5_Propagation.m
                       Task 5: loads results_P1_task1.mat (P, H) and integrates
                       eq. (4) with ode45 over the transfer ellipse (stopped at
                       the periapsis) and an arc of the parking orbit;
                       compares transfer time, arrival state and final orbital
                       elements with the analytical Hohmann solution; 2 figures.
                       Saves Num (state before dV1, arcs 1-2) for Task 6.
twobody_ode.m          Right-hand side of eq. (4): [v; -mu r/|r|^3].
periapsis_event.m      ode45 event function r.v = 0 (from - to +): stops the
                       integration at the periapsis -> numerical transfer time.
kepler_E.m             Kepler's equation M = E - e sin E (Newton's method),
                       used for the analytical position on the ellipse.
rv2coe.m               a, e, i from the Cartesian state (r, v).

Units: internally km, s, rad. Output in m/s, mm/s, days, deg.

Method
------
R1 = RP + Hm = 1600 km,  R2 = RP + Hp = 1420 km  ->  R2 < R1, INWARD
transfer: impulse 1 is applied at the apoapsis of the ellipse (R1), impulse 2
at the periapsis (R2); both are BRAKING burns (negative sign, retrograde).
  a_T = (R1+R2)/2
  dV1 = v_T(R1) - v_c1 = sqrt(mu/R1)*(sqrt(2R2/(R1+R2)) - 1)
  dV2 = v_c2 - v_T(R2) = sqrt(mu/R2)*(1 - sqrt(2R1/(R1+R2)))
  dVH = |dV1| + |dV2|,   tH = pi*sqrt(a_T^3/mu)

Results (G = 6.67430e-20 km^3/(kg s^2), muP = 6.6743e-6 km^3/s^2)
-------
  a_T = 1510 km,  e_T = 0.059603
  v_c1 = 6.4587e-2 m/s,   v_c2 = 6.8558e-2 m/s
  dV1  = -1.9543 mm/s
  dV2  = -2.0136 mm/s
  dVH  =  3.9679 mm/s
  tH   =  7.1353e7 s = 825.85 days = 2.261 years

Note: the values are very small because muP is about 6e10 times smaller than
Earth's (disk mass 1e14 kg).


Task 2 - Method and results
---------------------------
Circular orbit angular rate (mean motion): n = v_c/r = sqrt(mu/r^3)
(ratio between two circular orbits n1/n2 = (R2/R1)^(3/2), as in Lab 2 Ex. 1).
PSS rate: omegaP = 2*pi/TP, TP = 4 years.

               omega [rad/s]   omega [deg/day]   period [days]
  n1 (R1)      4.0367e-8       0.19983           1801.5
  n2 (R2)      4.8280e-8       0.23901           1506.2
  omegaP       4.9776e-8       0.24641           1461.0

  n1/omegaP = 0.811,  n2/omegaP = 0.970,  n2/n1 = 1.196
  n1 - omegaP = -9.41e-9 rad/s (synodic period 21.2 years)
  n2 - omegaP = -1.50e-9 rad/s (synodic period 133.2 years)

The PSS rotates FASTER than both orbits, so the assembly point drifts ahead of
the spacecraft. During the Hohmann transfer (tH = 825.8 days) the spacecraft
sweeps 180 deg while the assembly point sweeps omegaP*tH = 203.5 deg
(input for Task 3). Even a free orbit exactly at the rim (n_rim = 4.932e-8
rad/s) is slower than the disk: the rim speed (6.969e-2 m/s) exceeds the local
circular speed (6.905e-2 m/s), so the assembly point is not on a Keplerian
orbit, which matters for the rendezvous in Part 2.


Task 3 - Method and results
---------------------------
Alignment condition at t = tH between spacecraft (angle thetaS) and assembly
point A (angle thetaA), both prograde about +Z:
  - the spacecraft sweeps exactly pi rad during the Hohmann transfer (half
    ellipse, apoapsis -> periapsis):  thetaS(tH) = thetaS0 + pi = 225 deg;
  - A rotates rigidly with the disk:  thetaA(tH) = thetaA0 + omegaP*tH;
  - imposing thetaA(tH) = thetaS(tH) (mod 2*pi):

      thetaA0 = thetaS0 + pi - omegaP*tH   (mod 2*pi)

The solution is defined up to 2*pi*k; the value in [0, 2*pi) is adopted.

  thetaS0 = 45 deg,  omegaP*tH = 203.5 deg
  thetaA0 ~ 21.5 deg (~ 0.375 rad)

Interpretation: A starts about 23.5 deg behind the final angular position of
the spacecraft (225 deg); since omegaP > n1, n2 the disk gains exactly these
23.5 deg during tH.

Verification (in the script): thetaA(tH) and thetaS(tH) are used in eqs.
(7)-(8) to build rs(tH) = R2*[cos; sin; 0] and rA(tH) = RP*[cos; sin; 0];
the angular error is zero (assert < 1e-12 rad), the cross product is ~0 and
the radial gap equals Hp = 20 km, which is the starting geometry for the
proximity manoeuvre of Part 2.


Task 4 - Method and results
---------------------------
Input: P, H, Ph loaded from results_P1_task3.mat.
Geometry reconstruction:
  - PSS disk of radius RP = 1400 km in the X_P-Y_P plane (Z_P = 0) with the
    PSS-centered reference frame {O_P; X_P, Y_P, Z_P};
  - initial circular orbit (R1 = 1600 km) and circular parking orbit
    (R2 = 1420 km) plotted as dashed circles;
  - Hohmann transfer arc computed analytically from the conic equation
    r(nu) = p_T / (1 + e_T*cos(nu)) for nu in [pi, 2*pi] (apoapsis at
    thetaS0 = 45 deg to periapsis at thetaS(tH) = 225 deg), verified against
    the initial and final spacecraft positions;
  - trajectory of assembly point A along the PSS rim from thetaA0 ~ 21.5 deg
    to thetaA(tH) = 225 deg, and retrograde velocity impulses dV1, dV2.

Output figures:
  - Part1_Task4_3D.png       full 3D view of the transfer, reference frame and
                             retrograde impulses dV1, dV2;
  - Part1_Task4_TopView.png  orthogonal top-down view in the X_P-Y_P plane;
  - Part1_Task4_Zoom3D.png   3D close-up at arrival (t = tH) highlighting the
                             radial alignment of spacecraft S and assembly point
                             A across the Hp = 20 km gap.


Task 5 - Method and results
---------------------------
Input: results of Task 1 (results_P1_task1.mat). Eq. (4) is integrated with
ode45 (Runge-Kutta 4(5), Dormand-Prince), RelTol = 1e-12, AbsTol = 1e-9 km on
positions and 1e-16 km/s on velocities (velocities are only ~1e-4 km/s, so a
single scalar AbsTol would not resolve them).
  t = 0   state of eq. (7) (R1, 45 deg); dV1 applied along the velocity;
  arc 1   transfer ellipse, stopped by the event r.v = 0 at the periapsis
          -> numerical transfer time tH_num;
  dV2     applied along the velocity at tH_num;
  arc 2   parking orbit, t in [tH_num, tH_num + tH/4], radius checked.
Analytical reference on the ellipse: M = pi + nT*t, Kepler's equation solved
with Newton's method, true anomaly, position and velocity.

Results:
  tH_num - tH                   ~ -3e-4 s   (relative ~ 4e-12)
  arrival: r - R2 ~ 7e-7 m, theta = 225 deg, |v| - vT2 ~ 1e-8 um/s
  max error on the transfer:    |dr| ~ 2e-6 m, |dv| ~ 9e-8 um/s
  transfer ellipse: a = 1510 km, e = 0.0596026 (as analytical)
  after dV2: a = 1420 km = R2, e ~ 7e-14, i = 0; |r - R2| on arc 2 ~ 7e-7 m
The numerical solution reproduces the analytical Hohmann design (transfer time
and final circular orbit of radius R2) to the integration tolerance.
