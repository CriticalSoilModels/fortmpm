#import "template.typ": *

= MPM variants and roadmap <ch-methods>

#callout("Sources", orange)[
  Numbers in brackets refer to the list at the end. [1], [4] and [7]-[9] were read for their method sections and
  main 1D results, [2], [3], [5] and [6] only as abstracts. Statements without a number are from general
  knowledge.
]

== An MPM code is a set of choices

Most variants differ in one of these, and the first four can mostly be mixed freely:

#table(
  columns: (auto, 1fr),
  align: (left, left),
  table.header([*Choice*], [*Options, simplest first*]),
  [Formulation], [updated Lagrangian (UL), total Lagrangian (TL)],
  [Stress update order], [USL, USF, MUSL],
  [Velocity transfer], [PIC, FLIP, a blend, APIC, XPIC],
  [Shape functions], [linear, GIMP, quadratic B-spline, cubic B-spline (IGA), CPDI],
  [Grid solution], [continuous (shared nodes), discontinuous (DG, with a Riemann solver)],
  [Time integration], [explicit, then implicit],
)

== Stress update order

All three do P2G, a momentum update and G2P. They differ in when the stress is updated:
- *USL* (last): after the momentum update, from the new grid velocity.
- *USF* (first): before the internal force is computed, from the velocity just mapped to the grid.
- *MUSL* (modified USL): the updated _particle_ velocities are mapped to the grid again, and the stress is
  updated from that velocity. This costs a second momentum P2G, and avoids dividing by tiny nodal
  masses in the strain.

In an elastic impact test in [1], USL was unstable for Courant numbers of 0.7 and above. USF ran at 1
but oscillated more, and the authors preferred USL. [4] uses MUSL, for better stability and accuracy
than USF.

== Updated and total Lagrangian MPM in 1D

#table(
  columns: (auto, 1fr, 1fr),
  align: (left, left, left),
  table.header([], [*Updated (UL)*], [*Total (TL)*]),
  [Grid covers], [current space $x$], [reference space $X$],
  [Shape functions at], [$x_p$, every step], [$X_p$, once],
  [Nodal mass], [every step], [once],
  [Internal force], [$-sum_p V_p sigma_p partial_x N_i (x_p)$], [$-sum_p V_p^0 P_p partial_X N_i (X_p)$],
  [Deformation], [$F arrow.l (1 + Delta t thin partial_x v) F$], [$F arrow.l F + Delta t thin partial_X v$],
  [Time step], [$h \/ c$, current wave speed], [$h \/ c$, where $c$ grows with $J$ [4]],
)

- $P$ is the first Piola-Kirchhoff stress, $bold(P) = J bold(sigma) bold(F)^(-T)$. In 1D strain $J = F$, so
  $P = sigma$.
- #insight In TL the particles never move relative to the grid, so they never cross cells. TL is free of
  numerical fracture and cell-crossing instability [4, 5].
- In TLMPM each solid has its own grid, so there is no built-in contact [5]. Contact algorithms for it
  have been published [4b, 5].
- The scheme in [4] is MUSL with a PIC/FLIP blend. It tests pure PIC and 0.99 FLIP, and notes that 0.99 is
  an empirical value.
- #insight Going from UL to TL in 1D is a small change: compute the shape functions once at $X_p$ and use
  $V_p^0$ and $P_p$. For small strains the two should agree, which is a good test of both.

== Discontinuous Galerkin MPM (DGMPM)

From [1], total Lagrangian, written here for 1D:
- Unknowns are the velocity and the deformation gradient, _both_ solved on the grid, from
  $ rho_0 (partial v) / (partial t) = (partial P) / (partial X), quad
    (partial F) / (partial t) = (partial v) / (partial X). $
- Each cell has its _own_ nodes, so there are two at every interface and the solution may jump.

One step:
+ *Once, at the start:* $M_i = sum_p N_(i p) m_p$ and $K_(i j) = sum_p partial_X N_(i p) thin m_p N_(j p)$.
+ *P2G:* project $v$ and $F$, and also $P$, with the same mass weighting as ordinary MPM.
+ *Time step* from the fastest wave and the smallest cell.
+ *Boundary conditions*, through ghost nodes at the ends.
+ *Interfaces:* solve a Riemann problem between the two nodes. For linear elasticity:
  $ v^* = (v_L + v_R) / 2 + (P_R - P_L) / (2 rho_0 c), quad
    P^* = (P_L + P_R) / 2 + (rho_0 c) / 2 (v_R - v_L). $
+ *Grid update*, forward Euler, per unit cross-section. $n = -1$ at the left node of a cell and $+1$ at the
  right:
  $ M_i (Delta v_i) / (Delta t) = - sum_j K_(i j) P_j / rho_0 + n_i P_i^*, quad
    M_i / rho_0 (Delta F_i) / (Delta t) = - sum_j K_(i j) v_j / rho_0 + n_i v_i^*. $
+ *G2P:* interpolate the new $v$ and $F$ directly (PIC), move the particles, then get $P$ from $F$.

(The interface states and the signs in the grid update were worked out here for 1D, not copied from [1].
A short Python check on the elastic impact test of [1] behaved as the paper describes: sharp step wave
for one particle per cell at Courant number 1, smeared but free of oscillations at 0.5 for one or two
particles per cell, and unstable at 1 with two.)

- #insight There is no USF or USL choice, because $F$ is an unknown on the grid [1].
- The lumped mass matrix is needed: with one particle per cell the full one is singular [1].
- *Time step.* One particle per cell allows a Courant number of 1, and the elastic step wave is then exact.
  With two particles per cell, forward Euler used 0.5 in [1], with more diffusion than ordinary MPM but no
  spurious oscillations. A second-order Runge-Kutta version ran at 1 when the two particles were placed
  symmetrically.
- #insight So the particle layout controls the accuracy. The jump terms remove the oscillations, and they
  are also the numerical dissipation in the energy budget.
- [3] extends the method to higher order, and keeps the constitutive update on the particles.

== Isogeometric MPM (IGA-MPM)

From [7]. The grid uses the smooth spline functions of isogeometric analysis (NURBS) instead of linear hats.
The rest of the MPM algorithm stays the same.
- *Why:* linear gradients jump at cell edges, so the stress jumps when a particle crosses. Spline gradients
  are continuous, which removes the jump at the cell edge [7]. The integration error stays (see S3.2).
- Nodes become _control points_. The grid values are coefficients, and in general they are not the field's
  value at that point.
- #insight NURBS are B-splines with weights. With equal weights they _are_ B-splines, and the weights only
  matter for curved geometry such as circles. So in 1D on a straight grid, IGA-MPM is B-spline MPM.

*Quadratic B-splines in 1D* (equal cells, $xi = (x_p - x_"left") \/ h$ inside the cell, three functions per
particle, worked out here from the standard definition):

#table(
  columns: 4,
  table.header([Cell], [$N_1$], [$N_2$], [$N_3$]),
  [Interior], [$1/2 (1 - xi)^2$], [$1/2 (1 + 2 xi - 2 xi^2)$], [$1/2 xi^2$],
  [First], [$(1 - xi)^2$], [$2 xi - 3/2 xi^2$], [$1/2 xi^2$],
)

The last cell mirrors the first. This needs at least three cells. $n$ cells have $n + 2$ control points.

- The first cell differs because the end knots are repeated (an _open_ knot vector). The first function is then
  1 at the wall and the others are 0, so a fixed end is set just as with linear functions.
- On the vibrating bar in [7], quadratic matched the exact stress very well. Cubic still oscillated near the
  ends, so quadratic comes first.
- Remaining error: the particles are still the integration points, so convergence is below optimal [7].

== Water: explicit or implicit

#question Why do Chandra et al. [8, 9] solve the water implicitly?

Water barely changes volume, and there are three ways to handle that:

#table(
  columns: 3,
  table.header([Method], [Pressure from], [Main drawback]),
  [Weakly compressible, explicit], [equation of state: density gives pressure], [pressure noise from locking, very small steps],
  [Fractional step (projection)], [a separate pressure equation], [sensitive to the pressure set at the free surface],
  [Mixed (monolithic)], [solved together with the motion], [a large system at every step, needs stabilization],
)

[8, 9] use the third, with displacement and pressure as unknowns. Their reasons:
+ *Pressure.* In an incompressible fluid, pressure is whatever keeps the volume constant everywhere at once. It
  is not a local material law, so it has to be solved for over the whole grid [8].
+ *Smoother pressure.* Weakly compressible explicit MPM gives pressure oscillations, because of volumetric
  locking [8].
+ *No free-surface detection.* Fractional step must find the surface and set the pressure there, and errors in
  that cause instability. The mixed form does not need it [8].
+ *Seepage.* In low-permeability soil, fractional step is held to very small steps. The mixed form was more than
  10 000 times faster in some of those cases [9].

- #insight There is also no sound wave to follow. With 1 cm cells, real water limits an explicit code to about
  3e-6 s, while their dam break runs use 1e-3 s: roughly 300 times fewer steps (estimated here).
- #insight Reason 4 is the drag limit $k \/ g$ again. Making only the drag implicit removes that limit too,
  without solving for the pressure.
- *Cost:* each step in [9] needs Newton iterations, each with a large linear solve. Both papers list larger 3D
  runs and better parallel scaling as future work.
- *Limit for us:* the soil in [9] is rigid. It gives flow through soil, not the impact of a penetrometer.

#table(
  columns: 3,
  table.header([Problem], [Water], [Why]),
  [PFFP impact], [explicit, drag implicit], [short event, pressure waves may matter],
  [Flume, first version], [explicit, weakly compressible], [simple, fast on a GPU, done at flume scale (Bonus 2023)],
  [Flume, if pressure is too noisy], [fractional step or mixed], [smooth pressure, large steps],
  [Slow seepage, consolidation], [implicit], [long event, no waves to follow],
)

#proposed Use this table as the starting choice. Smooth bed pressure matters for sediment and liquefaction, so
check the pressure noise early, in a still water column and a dam break.

== Roadmap

#proposed Each step has to pass the tests of the earlier ones before the next is started.

+ *Baseline:* UL, linear, USL, with a PIC/FLIP blend. Vibrating bar and energy budget.
+ *USF and MUSL.* Same kernels in a different order. Compare the energy over many periods.
+ *Total Lagrangian.* Check that it agrees with UL at small strain, then at large strain.
+ *GIMP, then quadratic B-splines (this is IGA-MPM in 1D).* Test with particles that cross cells. This needs the number of nodes
  per particle to be variable.
+ *Contact on a fixed grid.* Two velocity fields, a rigid block on an elastic column (see the discussion log, 2026-12-22).
+ *APIC, then XPIC.* Compare energy and noise with the PIC/FLIP blend.
+ *First-order DGMPM.* Repeat the elastic impact test of [1], one and two particles per cell. This is a new grid solver, not
  an option in the old one.
+ *Later:* cubic B-splines, NURBS on curved grids (2D and up), CPDI, MLS-MPM, high-order DGMPM, implicit integration. Several of these only
  differ usefully from the earlier ones in 2D.

#proposed Pick the variant outside the particle loops (`select case` around whole kernels), so that the loops
themselves stay simple and suitable for a GPU.

== References

+ Renaud, Heuzé, Stainier (2018). _A DGMPM for the solution of impact problems in solid dynamics._ J. Comput.
  Phys. #link("https://doi.org/10.1016/j.jcp.2018.05.001")[10.1016/j.jcp.2018.05.001]
+ Renaud, Heuzé, Stainier (2020). _The DGMPM for variational hyperelastic-plastic solids._ CMAME.
  #link("https://doi.org/10.1016/j.cma.2020.112987")[10.1016/j.cma.2020.112987]
+ Lakiss, Heuzé, Tannous, Stainier (2023). _ADER DGMPM._ IJNME.
  #link("https://doi.org/10.1002/nme.7365")[10.1002/nme.7365]
+ de Vaucorbeil, Nguyen, Hutchinson (2020). _A Total-Lagrangian MPM for solid mechanics problems involving
  large deformations._ CMAME. #link("https://doi.org/10.1016/j.cma.2019.112783")[10.1016/j.cma.2019.112783];
  and [4b] de Vaucorbeil, Nguyen (2021), _Modelling contacts with a TLMPM_,
  #link("https://doi.org/10.1016/j.cma.2020.113503")[10.1016/j.cma.2020.113503] (title only)
+ Bui, Nguyen, de Vaucorbeil (2025). _A New Contact Algorithm for the Total-Lagrangian MPM._ IJNME.
  #link("https://doi.org/10.1002/nme.70105")[10.1002/nme.70105]
+ Renaud, Heuzé, Stainier (2020). _Stability properties of the DGMPM._ IJNME.
  #link("https://doi.org/10.1002/nme.6239")[10.1002/nme.6239]
+ Moutsanidis, Long, Bazilevs (2020). _IGA-MPM: The Isogeometric Material Point Method._ CMAME.
  10.1016/j.cma.2020.113346
+ Chandra, Hashimoto, Matsumi, Kamrin, Soga (2024). _Stabilized mixed MPM for incompressible fluid flow
  analysis._ CMAME. #link("https://doi.org/10.1016/j.cma.2023.116644")[10.1016/j.cma.2023.116644]
+ Chandra, Hashimoto, Kamrin, Soga (2024). _Mixed MPM formulation, stabilization, and validation for a unified
  analysis of free-surface and seepage flow._ arXiv preprint, February 2024.
