#import "template.typ": *
#let julia-tip = status("JULIA", purple)

= 1D tutorial <ch-tutorial>

A simple 1D explicit MPM, built step by step as a tutorial. The goal is to learn Julia and
rebuild the MPM fundamentals while producing code that is verifiably accurate. Started
2026-09-29.

*This chapter is a working notebook, not polished documentation.* It records the questions
asked, the answers given (including wrong ones), where things were confusing and how they were
resolved, and the review of each exercise. It will be cleaned up later into material for other
users. Entries are tagged:
#question a question posed during the tutorial;
#confusion something that was unclear or wrong, with the correction;
#insight a point worth keeping in the cleaned-up version;
#julia-tip a Julia language or idiom point.

== How we work

- *You write the code, Claude guides and reviews.* Each step starts with the idea, then a small
  task, then a review of the code, including where it is not idiomatic Julia and why.
- *Every piece is tested before moving on*, against a mathematical property (e.g. the shape
  functions sum to 1) or an exact solution.
- *The pace follows the answers.* Steps are skipped when something is easy and broken down when
  it is not; "too slow" or "back up" at any point adjusts it.
- *Decisions go in the notes.* Anything settled along the way is recorded in @ch-design.

== Roadmap

Updated 2026-12-22. The original plan (physics, shape functions, P2G, force, G2P, bar) is done.

*A. 1D core*
+ Done: linear shape functions, P2G, internal force, grid update, G2P; USL and MUSL; PIC, FLIP, blend; vibrating bar
  with an energy budget.
+ Done (2026-12-24): large-amplitude bar, to see cell crossing.
+ Done (2026-12-24): convergence check against the exact solution as the grid is refined. Second order in the tip
  displacement without crossings, no convergence with them.
+ USF, for completeness.

*B. Main path to the PFFP impact*
+ Quadratic B-splines in 1D (IGA-MPM in 1D), then cubic. Variable number of nodes per particle.
+ Gravity and a soil column, with critical-soil-models for the stress.
+ *Contact in 1D:* a rigid block dropped on an elastic column, on a fixed grid. Compare contact at the nodes with contact at
  the real surface (@sec-piston). Checks: the piston bar, then stress $rho c v$ at contact and the block's exact slowing.
+ Saturated column: two-phase velocity-velocity, only the drag implicit. Consolidation and a pressure wave.
+ *Objective stress rate* before any 2D rotation: Jaumann first (the usual choice in geotechnical MPM codes), with a
  rigid-rotation test (a stressed block spun by 90 degrees must keep its stress invariants). Not needed in 1D, where
  nothing rotates.
+ 2D axisymmetric dry sand impact against Albatal's chamber test, with strain smoothing, the PFFP as a rigid body
  and frictional contact on a fixed uniform grid (no moving mesh).
+ Saturated impact.
+ Multipatch IGA only if needed.

*C. Variants, for understanding:* total Lagrangian, GIMP, APIC then XPIC, first-order DGMPM; later NURBS, CPDI,
MLS-MPM.

*D. Water and sediment:* weakly compressible water, then fractional step or mixed if needed; flume-scale waves and
sediment as a 2D slice against flume tests; bed consolidation for soft mud.

*E. Real time: fortMPM as a game engine* (user's long-term goal, added 2026-12-25; not started)
+ *Goal:* fast enough to play with, using the real solver, a surrogate model, or both.
+ *Measure first:* particle updates per second on one core, then all cores, then a GPU.
+ *What it takes* (estimate): the 2D dry sand impact has 80 000 particles and a step of about 17 µs, half the limit for 5 mm cells. That is 60 000 steps per simulated second, or about $5 dot 10^9$ particle
  updates per second. A saturated soil needs about ten times more.
+ *Cheaper first:* coarser grid, softer material (slower waves, larger steps), implicit steps, active cells only, single precision. Softer material is fine for a game, not for research results.
+ *Surrogate:* a graph neural network trained on fortMPM runs, as Kumar's group does with CB-Geo. See @sec-gns.
+ *Automatic differentiation:* gradients through the solver, for fitting soil parameters to PFFP data, design, and training a network together with the solver. A surrogate trained on stored runs does not need it.
  Which tools work with Fortran is not checked.
+ *Keep possible now:* pure kernels on plain arrays, no hidden state, precision set by `wp`, and output that can be used as training data.

*Implicit (added 2026-12-24):* goal, recreate Chandra et al. (2024a, b). Newton loop in 1D, then displacement-pressure in 1D, 2D fluid, 2D
porous, and one 3D test. Order and reasons in @ch-discussion.

*E. Performance, after the physics:* parallel P2G (colouring or per-thread grids), one fused G2P loop, GPU through
`do concurrent`, serial code kept as the reference.

== Warm-up questions

Answered in your own words, without looking anything up; "not sure" is a useful answer. The
answers set where the tutorial starts. Follow-up questions are numbered under their parent
question: Q1.1 is the first follow-up to Q1, Q2.1 the first to Q2, and so on.

+ *The MPM cycle.* Describe one time step as the list of things that happen, in order. Which
  quantities belong to the particles permanently, and which exist on the grid only during the
  step?

+ *Where the internal force comes from.* In most MPM codes the internal force at grid node $i$
  is written (in 1D)
  $ f_i^"int" = - sum_p V_p sigma_p (partial N_i) / (partial x) (x_p). $
  Why is there a _gradient_ of the shape function, and where does the minus sign come from? Say
  what mathematical step produces it, even roughly.

+ *Shape functions.* For a linear hat function $N_i (x)$ on a uniform grid with spacing $h$,
  what is $partial N_i \/ partial x$ at a particle? What problem does that cause when a particle
  crosses from one cell into the next?

+ *Julia.* Have you written your own Julia functions or `struct`s before? Do you know what
  `Vector{Float64}` means, or what the `!` at the end of a name like `push!` signals?

=== Answers

==== Q1: the MPM cycle (2026-09-29)

*Answer given.* Particles carry strain and stress history, velocity, displacement,
acceleration, mass, volume (density). What is mapped to the grid depends on the integration
scheme. In the original MPM, particle mass, velocity and acceleration are mapped to the grid,
and the grid is then updated with a scheme similar to FEM.

*Review.* The overall picture is right: particles carry the history, the grid is where the
equations of motion are solved, and the grid solve looks like explicit FEM with a lumped mass
matrix. Corrections:

- #confusion *Momentum is mapped, not velocity.* The grid receives mass
  $m_i = sum_p N_(i p) m_p$ and momentum $p_i = sum_p N_(i p) m_p v_p$ (where
  $N_(i p) = N_i (x_p)$). Grid velocity is recovered as $v_i = p_i \/ m_i$, a mass-weighted
  average. See the follow-up question below.
- #confusion *Acceleration is not mapped from the particles.* It is computed on the grid from
  forces, $a_i = (f_i^"int" + f_i^"ext") \/ m_i$. It does not need to be stored on the
  particles. The FLIP update uses it transiently to increment particle velocity.
- #confusion *Stress is not mapped either.* It stays on the particles and enters the grid only
  through the internal force, $f_i^"int" = - sum_p V_p sigma_p partial_x N_i (x_p)$.
- #confusion *The scheme does not change what is mapped, only when stress is updated.* USF,
  USL and MUSL all map mass and momentum. They differ in whether the particle stress is updated
  before or after the grid momentum update, and whether the grid velocity is recomputed before
  the stress update. Schemes that _do_ map more are APIC and MLS-MPM, which also transfer an
  affine velocity field.
- Particle state, precisely: position $x_p$, velocity $v_p$, mass $m_p$ (constant), volume
  $V_p$ (or deformation gradient $F_p$, with $V_p = F_p V_p^0$), stress $sigma_p$, and any
  constitutive history variables. Displacement is just $x_p - x_p^0$; position is what the code
  needs.
- Missing from the answer: the order of the steps, that the grid is wiped every step, and how
  the particle strain increment is obtained (from the grid velocity gradient at the particle).

#insight *One explicit MPM step (USL), 1D:*
+ Reset the grid to zero.
+ P2G: $m_i = sum_p N_(i p) m_p$, $p_i = sum_p N_(i p) m_p v_p$,
  $f_i = - sum_p V_p sigma_p partial_x N_(i p) + f_i^"ext"$.
+ Grid update: $p_i arrow.l p_i + Delta t f_i$; apply boundary conditions.
+ G2P: $v_p arrow.l v_p + Delta t sum_i N_(i p) f_i \/ m_i$ (FLIP),
  $x_p arrow.l x_p + Delta t sum_i N_(i p) p_i \/ m_i$.
+ Particle strain and stress: $Delta epsilon_p = Delta t sum_i partial_x N_(i p) v_i$ using the
  updated grid velocity, then $sigma_p$ from the constitutive model, $V_p arrow.l
  (1 + Delta epsilon_p) V_p$.

#question *Q1.1:* why is momentum mapped and velocity recovered as $p_i \/ m_i$, rather than
mapping velocity directly as $v_i = sum_p N_(i p) v_p$? What goes wrong in the second version?

*Answer given.* Momentum is mapped so the velocity is weighted by mass. Particles can have
different masses/densities, so when they are combined at a node they need to be weighted. It
probably also makes the numerics smoother.

*Review.* The key idea is right: grid velocity is a *mass-weighted average* of nearby particle
velocities, $v_i = (sum_p N_(i p) m_p v_p) \/ (sum_p N_(i p) m_p)$. (The answer said "momentum
instead of mass"; it meant "instead of velocity".) Two things were missing, and "smoother" is
not the reason:

- #insight *It reproduces a uniform velocity exactly.* If every particle moves at the same
  $v$, the mass-weighted average gives $v_i = v$ at every node. The direct version gives
  $v_i = v sum_p N_(i p)$, which is not $v$ in general. For a single particle halfway between
  two nodes, $N_(i p) = 1\/2$ and each node gets $v\/2$: a rigid translation is wrongly slowed
  down.
- #insight *It conserves momentum exactly.* Because the shape functions sum to one at every
  point (*partition of unity*, $sum_i N_i (x) = 1$), the total grid momentum equals the total
  particle momentum. See Q1.2.
- #confusion "Smoother numerics" is not the reason; it is consistency (a uniform field is
  reproduced) and conservation.

#insight *The small-mass problem.* Dividing by $m_i$ is also a known weakness. A node at the
edge of the material may be touched only by the tail of one particle's shape function, so
$m_i$ is tiny and $f_i \/ m_i$ can be huge. This shows up later as spurious particle velocities
at free surfaces; codes guard against it with a mass cutoff.

#question *Q1.2:* using partition of unity, show in one or two lines that total momentum is
conserved in P2G, i.e. $sum_i p_i = sum_p m_p v_p$.

*Answer given.* The shape functions are a partition of unity, so weighting by them at the
particle location ensures momentum is conserved.

*Review.* Correct reasoning, stated rather than shown. The two lines:
$ sum_i p_i = sum_i sum_p N_i (x_p) m_p v_p
  = sum_p m_p v_p underbrace(sum_i N_i (x_p), = 1)
  = sum_p m_p v_p. $
The only step is *swapping the order of the two sums*, which lets partition of unity act at each
particle. The same argument gives mass conservation, $sum_i m_i = sum_p m_p$.

#insight *Why write it out.* Each such identity becomes a unit test: after P2G, check
`sum(grid.m) ≈ sum(particles.m)` and `sum(grid.p) ≈ sum(particles.m .* particles.v)` to
round-off. The shape-function test is `sum(N) ≈ 1` at arbitrary points. Knowing _why_ a
property holds is what tells you which tests to write.

==== Q2: where the internal force comes from (2026-09-29)

*Answer given.* It comes from the Galerkin formulation: the divergence of the stress is
transferred onto the shape function. The minus sign comes from solving for the acceleration.

*Review.* The first half is right: the weak form moves the derivative from the stress onto the
test function, and in Galerkin the test functions are the shape functions $N_i$. The explanation
of the minus sign is not right.

#confusion *The minus sign comes from integration by parts, not from solving for the
acceleration.* It is already there before anything is solved for. Derivation in 1D:

+ Strong form (momentum balance): $rho a = (partial sigma) / (partial x) + rho b$.
+ Multiply by a test function $w$ and integrate over the body:
  $ integral w rho a dif x = integral w (partial sigma) / (partial x) dif x
    + integral w rho b dif x. $
+ Integrate the stress term by parts:
  $ integral w (partial sigma) / (partial x) dif x
    = [w sigma]_"boundary" - integral (partial w) / (partial x) sigma dif x. $
  *This is where the minus sign comes from.* The boundary term $[w sigma]$ is the applied
  traction $overline(t)$ at the ends of the bar.
+ Galerkin: $w = N_i$ and $a = sum_j N_j a_j$. This gives one equation per node,
  $ sum_j M_(i j) a_j = - integral (partial N_i) / (partial x) sigma dif x
    + N_i overline(t) |_"boundary" + integral N_i rho b dif x, $
  i.e. $bold(M) bold(a) = bold(f)^"int" + bold(f)^"ext"$ with the minus sign inside
  $bold(f)^"int"$.
+ MPM step: the integrals are evaluated with the *particles as quadrature points*,
  $integral g(x) dif x approx sum_p V_p g(x_p)$, and the mass matrix is lumped
  ($M_i = sum_p N_(i p) m_p$). That gives
  $f_i^"int" = - sum_p V_p sigma_p partial_x N_i (x_p)$.

#insight *Why move the derivative onto the shape function at all.* With linear hat functions
the strain, and so the stress, is piecewise constant and jumps between cells, so
$partial sigma \/ partial x$ does not exist in the ordinary sense. After integration by parts
only $sigma$ itself is needed, and $partial N_i \/ partial x$ is known exactly. The weak form
also produces the traction boundary condition naturally, through the boundary term.

#insight *Particles are the quadrature points.* In FEM the integrals use Gauss points fixed in
each element. In MPM they use the particles, which move and are not at optimal locations.
This is the root of several MPM accuracy problems, including the grid-crossing error (Q3).

#question *Q2.1:* the boundary term $[N_i sigma]$ at the end of the bar is the applied
traction. What does it equal at a free end, and what does that mean for how a traction-free
surface has to be enforced in the code?

*Answer given (2026-09-30).* The code has to treat the surface as a new surface to interpolate
over: in 2D there are basis functions on the boundary line, in 3D a surface of shape functions.
Not entirely sure.

*Review.* This answers a different question: how to apply a _non-zero_ traction. For that, the
answer is right in spirit: the traction is integrated over the boundary, which is a line in 2D
and a surface in 3D. (In MPM this is awkward because the boundary is not tracked explicitly;
tractions are usually applied as forces on the particles near the surface.)

#confusion *At a free end the boundary term is zero, so the code does nothing.* A free
surface has zero traction, $sigma n = 0$, so $[N_i sigma]_"free end" = 0$ and the term
drops out of $f_i$. The weak form satisfies the traction-free condition automatically, in an
average (weak) sense, without any code. This is why a traction condition is called a *natural*
boundary condition.

#insight *Natural vs essential boundary conditions.*
- *Natural* (traction, Neumann): enters through the boundary term of the weak form. Zero
  traction needs no code at all; a non-zero traction is added to $f^"ext"$.
- *Essential* (displacement / velocity, Dirichlet): not in the weak form. It must be imposed
  directly on the grid, by setting the nodal momentum (or velocity) and force components to
  the prescribed values after P2G and after the grid update.

In MPM the free surface usually lies _inside_ a cell, not at a node. The weak form still holds,
because the integrals run over the material (the particles), and the material boundary is where
$sigma n = 0$. Nodes just outside the material simply receive small contributions, which is
where the small-mass problem (Q1.1) comes from.

#question *Q2.2 (open):* the verification problem is a 1D bar fixed at $x = 0$ and free at
$x = L$. Which end needs code in the solver, and what exactly does that code do to the grid,
and at which points in the step?

==== Q3: shape functions and cell crossing (2026-09-30)

*Answer given.* For linear functions there is a cell-crossing instability. The derivatives of
the shape functions are discontinuous, which makes quantities that depend on them (stresses
and strains) oscillate, and numerical instabilities result.

*Review.* The right problem and the right root cause. The first half of the question (what the
gradient actually is) was skipped, and the mechanism can be made more precise.

- *The gradient.* For node $i$ at $x_i$ with spacing $h$,
  $N_i (x) = 1 - |x - x_i| \/ h$ for $|x - x_i| < h$ (zero outside), so
  $ (partial N_i) / (partial x) = cases(
      + 1 \/ h & "for" x_i - h < x < x_i,
      - 1 \/ h & "for" x_i < x < x_i + h,
      0 & "otherwise".
    ) $
  It is constant inside each cell and jumps by $2\/h$ at the node.
- #insight *The mechanism is a quadrature error in the internal force.* Take a uniform stress
  $sigma$. That is an equilibrium state, so every interior node should get
  $f_i^"int" = 0$. From Q2, $f_i^"int" = -sigma sum_p V_p partial_x N_(i p)$, which is zero
  only if the particle sum reproduces $integral partial_x N_i dif x = 0$: the $+1\/h$
  contributions from the left cell must exactly cancel the $-1\/h$ contributions from the right
  cell. When a particle crosses the node, its contribution flips sign in one step. The balance
  is broken and a node that should be in equilibrium gets a sudden, spurious force. That force
  does not shrink as the grid is refined, because $partial_x N$ scales like $1\/h$.
- #confusion Strictly, it is not the stresses and strains that oscillate first: it is the
  _nodal forces_, through bad quadrature. The spurious forces then cause spurious velocities,
  which pollute the strain and stress on the next step.
- Fixes all make the gradient continuous or smooth out the quadrature: GIMP (particles have a
  finite size, so the gradient is averaged over it), B-splines (continuous gradients), and
  CPDI.

#question *Q3.1 (open):* node $0$ at $x = 0$, $h = 1$, uniform stress $sigma$, every particle
has volume $V$. The left cell $(-1, 0)$ holds 2 particles and the right cell $(0, 1)$ holds 3.
Compute $f_0^"int"$ by hand. What should it be for a uniform stress, and what does the
difference tell you?

== Switch to Fortran (2026-12-19)

- The 1D code will be written in Fortran, in `~/Documents/CriticalSoilModels/fortMPM`, not in Julia. The physics
  answers above carry over unchanged; the Julia tips and Julia-specific design choices do not.
- Way of working: the user writes most of the 1D code by hand, Claude acts as an advisor
  (poses the step, reviews, suggests tests). Once the code is verified, different ways to
  optimize it are explored, with the simple version kept as the reference.
- Q2.2 and Q3.1 are still open. Q2.2 is needed at the grid update step, Q3.1 at the
  internal force step.

=== Step 1: grid and shape functions (set 2026-12-19)

*Task.* For a particle at $x_p$ on a uniform grid with origin $x_0$ and spacing $h$, write a
pure procedure that returns the left node index, the two values $N$ and the two gradients
$partial_x N$. Test at many random points that $sum_i N_i = 1$,
$sum_i partial_x N_i = 0$ and $sum_i N_i x_i = x_p$.

#question *S1.1 (open):* what should happen when a particle sits exactly on a node, and when it
sits exactly on the last node of the grid?

*Answer given (2026-12-19).* A particle exactly on a node belongs to the cell on its right. On
the last node it just belongs to that node: the shape function is 1 and it will just sit there.

*Review.* The first part is right, and it is what `floor` gives. For the last node the value
$N = 1$ is right, but two points were missed:

- #confusion *The last node has no cell on its right.* The same rule makes the last node the
  _left_ node, so the routine points to a right node that does not exist. Its weight is 0, but
  P2G still reads and writes that array entry, which is out of bounds.
- #confusion *$N = 1$ does not mean the particle stays put.* It moves with the velocity of that
  node. Its gradients are $plus.minus 1\/h$, not zero, so it also contributes internal force.

#question *S1.2 (open):* which cell should own a particle on the last node, what are $N$ and
$partial_x N$ there, and what is the smallest change to the index calculation that does it? What
should happen to a particle that is truly outside the grid?

==== Exercise S1.2: shape functions by hand (set 2026-12-19)

Grid: $x_0 = 0$, $h = 1$, 4 nodes at $x = 0, 1, 2, 3$, so cells 1 to 3. The left node is found with
`i = floor((xp - x0)/h) + 1`.

*Part 1.* Fill in what the formula gives, before fixing anything.

// FILL IN: type inside the empty [ ] brackets. Use $ $ for math, e.g. [$-1$].
#table(
  columns: (auto, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr),
  align: center,
  table.header([$x_p$], [`i`], [`i+1`], [$N_1$], [$N_2$], [$partial_x N_1$], [$partial_x N_2$]),
  //         i    i+1  N1   N2   dN1  dN2
  [$0.25$], [1], [2], [$0.75$], [$0.25$], [$-1$], [1],
  [$1.0$],  [2], [3], [1], [0], [$-1$], [1],
  [$3.0$],  [4], [5], [1], [dne], [$-1$], [dne],
)

*Part 2.* What goes wrong in the $x_p = 3.0$ row, and which cell should own that particle?

_Answer:_

In the last cell the provided formula puts the particle wants the function to calculate the value for a cell that doesn't exist.

Alright let's think about this. can't i just set the formula for the mapping to only let the index be the max value.

*Review of parts 1 and 2 (2026-12-19).* The table above has since been corrected. As first filled
in, $partial_x N_1$ was $1, 1, 1$ and $partial_x N_2$ was $-1, -1$, dne, and $N_1$ was 0 in the
$x_p = 3.0$ row.

- The indices are right in every row, and so are $N_1$ and $N_2$ for $x_p = 0.25$ and $1.0$.
- #confusion *The gradient signs are swapped.* The particle is to the _right_ of its left node, on
  the falling side of that node's hat, so $partial_x N_1 = -1\/h$. It is on the rising side of
  the right node's hat, so $partial_x N_2 = +1\/h$.
- #insight *The check $partial_x N_1 + partial_x N_2 = 0$ does not catch this*, since swapped signs
  still cancel. A check that does: $x_i partial_x N_1 + x_(i+1) partial_x N_2 = 1$, the slope of
  the field $f(x) = x$. In the solver, swapped signs would reverse both the strain and the
  internal force. For a linear elastic bar the two reversals cancel, so the motion can look right
  while every stress has the wrong sign. A soil model, which treats tension and compression
  differently, would then fail.
- #confusion In the $x_p = 3.0$ row, $N_1 = 1$, not 0: the particle is exactly on node 4.
- Part 2 is right: the formula asks for a cell that does not exist. Limiting the index to a
  maximum value is the right idea.

#question *S1.3:* what should that maximum be, given that `i` is the _left_ node of a cell?

*Answer given.* The largest value `i` can have is `Nn - 1`.

*Review.* Correct: `Nn` nodes make `Nn - 1` cells, and each cell is named by its left node.

*Part 3.* Redo that row with the cell you chose, then check it.

#table(
  columns: (auto, 1fr, 1fr, 1fr, 1fr, 1fr, 1fr),
  align: center,
  table.header([$x_p$], [`i`], [`i+1`], [$N_1$], [$N_2$], [$partial_x N_1$], [$partial_x N_2$]),
  //         i    i+1  N1   N2   dN1  dN2
  [$3.0$],  [3], [4], [0], [1], [$-1$], [1],
)

#table(
  columns: (1fr, auto, auto),
  align: (left, center, center),
  table.header([*Check*], [*Value*], [*Passes?*]),
  [$N_1 + N_2 = 1$], [1], [yes],
  [$partial_x N_1 + partial_x N_2 = 0$], [0], [yes],
  [$N_1 x_i + N_2 x_(i+1) = x_p$], [3], [yes],
  [$x_i partial_x N_1 + x_(i+1) partial_x N_2 = 1$], [1], [yes],
)

*Answer given.* $N_1 = 1$ and $N_2 = 0$.

*Review.* #confusion These are swapped (the table shows the corrected values). Once `i` is limited
to 3, the cell runs from node 3 to node 4 and the particle sits on its _right_ node, so $N_1 = 0$ and
$N_2 = 1$. The particle still takes everything from node 4; only its place in the pair changed.

*Part 4.* Write a formula for `i` that picks that cell on its own.

```fortran
i = min(floor((xp - x0)/h) + 1, Nn - 1)
```

*Review.* The answer was given as `min(float((xp - x0)/h+1, Nn-1)`, which is right apart from a
missing parenthesis and `float` for `floor`. #confusion In Fortran, `float` converts an integer to a
real. `floor` rounds down to an integer, which is what an index needs.

*Part 5.* What does the new formula give for $x_p = 3.7$, which is outside the grid? Is that what
you want to happen?

*Answer given.* The particle has left the mesh if `xp > h*(Nn-1)` or `xp < 0`.

*Review.* The right check, and it correctly keeps a particle exactly on the last node. It assumes
$x_0 = 0$; in general the limits are `x0` and `x0 + h*(Nn-1)`. The values at $x_p = 3.7$ were not
worked out:

- `i = 3`, $N_1 = 3 - 3.7 = -0.7$ and $N_2 = 3.7 - 2 = 1.7$.
- #insight *All four checks still pass*, because they hold for any point on the two straight lines,
  inside the cell or not. P2G would give node 3 a _negative_ mass, while total mass and momentum
  would still be conserved exactly. A test for $0 <= N <= 1$, or the position check, catches it.
- On the left, `min` does nothing: $x_p < 0$ gives `i = 0` or less, which is out of bounds.

==== Code review: `mpm_shape.f90`, first version (2026-12-19)

The structure and the shape function formulas are right. It does not compile yet. Points found:

- #confusion *Parenthesis in the index.* `floor(xp - x0)/h + 1` rounds down before dividing by `h`.
  The division has to happen inside `floor`. LFortran caught it, because dividing by `h` makes the
  argument of `min` real while the other is an integer.
- #confusion *Off by one in the local coordinate.* `x0 + i*h` is the position of the _right_ node.
  With node $j$ at $x_0 + (j - 1) h$, the left node is at `x0 + (i - 1)*h`.
- #confusion *The gradients are missing $1\/h$.* `[-1, 1]` is only right when $h = 1$. The table tests
  use $h = 1$ and cannot see this; the random-point test uses $h = 0.37$.
- `if(...)` does not return a value in Fortran. A comparison is already a logical, so it can be
  assigned directly.
- `is_inside` uses `>` and `<`, which leaves out particles exactly on the first or last node.

*Second version.* The index and the gradients are now right. Still open:

- #confusion *The local coordinate divides where it should subtract.* `(xp - x0)/(h*i)` happens to be
  right in cell 1 with $h = 1$, but at $x_p = 1.0$ (`i = 2`) it gives 0.5 instead of 0.
- #insight *Units find this without a test.* `(xp - x0)/(h*i)` has no units, and dividing by `h` again
  gives 1/length, but a shape function has no units.
- `is_inside` still uses `if(...)` as a value, and still leaves out the two ends.

*Third version.* The local coordinate now subtracts, and the logic of `is_inside` is right, with both
ends included. Still open:

- #confusion *`h*i` is not the position of node `i`.* Node 1 is at `x0`, not at `h`: the grid origin is
  missing, and the count starts from 1, so it is `x0 + (i - 1)*h`.
- `not(...)` is Fortran's _bitwise_ function for integers. The logical operator is `.not.`, with dots.

*Final version: all 5 tests pass with LFortran and gfortran (2026-12-19).* The user found and fixed the
last bug, `i` instead of `i - 1` in the node position, using the printed test values. Claude then
tidied the file without changing the method.

#insight *Draw it first.* The index arithmetic was hard to hold in the head. What helps: sketch the
cell, label it with easy numbers, read the answer off the sketch, and only then write the formula.

=== Step 2: particle-to-grid, P2G (set 2026-12-19)

#question *S2.1 (open):* two nodes at $x = 0$ and $1$, and one particle at $x_p = 0.25$ with mass 2 and
velocity 3. Draw it. How much mass and momentum does each node get, and what are the totals?

*Answer given (2026-12-19).* Node 1 gets mass 1.5 and momentum 4.5, node 2 gets the rest, and both
totals match. It was surprising that both nodes have the same velocity; the first guess was that they
would differ. In hindsight it makes sense: there is only one particle, and the grid should reflect the
particles.

*Review.* All correct. Node 2 gets mass 0.5 and momentum 1.5, and both nodes have velocity 3.

#insight *Why the velocities are equal.* With one particle the weight cancels:
$v_i = (N_i m_p v_p) \/ (N_i m_p) = v_p$. The shape function decides how _much_ a particle contributes to
a node, not what velocity it brings. Nodal velocities differ only when particles with different
velocities are weighted differently.

#question *S2.2 (open):* add a second particle at $x_p = 0.75$ with mass 2 and velocity $-1$. Find the mass,
momentum and velocity of each node, and the totals. Then compare the total kinetic energy of the
particles with that of the grid.

*Answer given (2026-12-19).* Node 1 has mass 2 and momentum 4. The kinetic energies should not match, and
the particles should have more: for the particles the velocity is squared before adding, while for the
nodes it is squared after adding.

*Review.* Correct, and the reason is exactly right. The rest: node 2 has mass 2 and momentum 0, so the
velocities are 2 and 0. The particles have kinetic energy $9 + 1 = 10$ and the grid has $4 + 0 = 4$.

#insight *P2G conserves mass and momentum but not kinetic energy.* Averaging opposing velocities removes
the part of the motion that the grid cannot represent. The two are equal only when the particles
sharing a node move together, as in S2.1. This is why the way velocity is mapped back (PIC or FLIP)
matters so much.

=== Step 2 code: `particles_to_grid`

The template is in `src/mpm_transfer.f90` and the tests are in `test/test_transfer.f90`. S2.1 and S2.2
are the first two tests.

==== Code review: `particles_to_grid` (2026-12-20)

The user wrote the loop in three passes. All 9 tests pass with LFortran and gfortran. Found along the way:
- #confusion The loop ran over `i`, the cell number, up to `p_i`, which never had a value. The loop counts
  _particles_, `do p_i = 1, size(mp)`, and the cell comes back from the shape function routine.
- The whole array `xp` was passed where one position, `xp(p_i)`, was expected. The compiler caught this.
- A typo, `p_1` for `p_i`.
- #insight The momentum lines first had no shape function, so both nodes received the particle's full momentum and
  the total doubled. Mass and momentum are shared between the nodes with the same weights.

=== Step 3: internal force and the grid update (set 2026-12-20)

The stress in a particle pushes or pulls on the nodes of its cell:
$ f_i^"int" = - sum_p V_p sigma_p (partial N_i) / (partial x) (x_p). $

#question *S3.1 (open):* one particle at $x_p = 0.25$ in a cell of length $h = 1$, with volume $V_p = 1$ and stress
$sigma_p = 10$ (tension positive).
+ What is the force on node 1 and on node 2?
+ What do they add up to, and why should it be that?
+ Draw the arrows. Do they pull the nodes together or push them apart? Does that fit tension?
+ The particle moves to $x_p = 0.75$. What changes?

*S3.1, answered (2026-12-20):* $f_1 = +10$, $f_2 = -10$. The nodes are pulled together, as tension should do, and
moving the particle within the cell changes nothing.
- #confusion The first answer was $-2.5$ and $+2.5$: the position $0.25$ was used in place of the gradient, and the
  minus sign in front was missed. The gradient is the _slope_ of the shape function, $plus.minus 1 \/ h$.
- #insight Self-check: if 0.25 were in the force, moving the particle would change it. But the gradient is constant.
- #insight The forces sum to zero because the gradients are equal and opposite, since the shape functions sum to 1.
  So internal forces never change the total momentum.

=== Step 3 code: `internal_force`

The template is in `src/mpm_force.f90` and the tests are in `test/test_force.f90`. It is a separate kernel from P2G,
because USF and MUSL update the stress at other points in the step.

==== Code review: `internal_force` (2026-12-20)

Written by the user and correct on the first try. All 13 tests pass with LFortran and gfortran.

#question *S3.2 (open): cell crossing.* Three nodes at $x = 0, 1, 2$. Four particles at $0.25, 0.75, 1.25, 1.75$, each
with $V_p = 0.5$ and the same stress $sigma_p = 10$.
+ What is the force on the middle node? Does that fit a bar in uniform tension?
+ The particle at $0.75$ moves to $1.01$. Nothing else changes. What is the force on the middle node now?
+ What would that force do to the node, although the stress is still uniform?

*S3.2, answered (2026-12-20), correct:*
- Before: $-5 - 5 + 5 + 5 = 0$ on the middle node. Equilibrium, as it should be in uniform tension.
- After the particle crosses: $-5$ from the one particle on the left and $+15$ from the three on the right, so $+10$.
  The node is pulled right although the stress is uniform.
- #insight Cell crossing: the gradient of a linear shape function jumps from $+1\/h$ to $-1\/h$ at the node, so a tiny
  move flips the sign of a particle's force. The force is wrong although the stress is right. Smooth gradients
  (B-splines) or particles with a width (GIMP) make the change gradual.
- For the vibrating bar, keep the motion small enough that no particle crosses a cell.

=== Step 4: the grid update (set 2026-12-20)

On the grid, force changes momentum: $p_i^"new" = p_i + Delta t thin f_i$, and velocity is $v_i = p_i \/ m_i$.

#question *S4.1 (open):* the middle node of S3.2 has mass 2 and starts at rest. The false force is $+10$ and
$Delta t = 0.1$.
+ What are its new momentum and velocity?
+ Node 1 is fixed to a wall. The particles still give it a force. What must its momentum be after the update, and
  what supplies the balancing force?
+ Node 5 of a longer grid has no particles near it. What goes wrong when computing $v_i = p_i \/ m_i$ there, and
  what should the code do?

#question *Do B-splines fix cell crossing, or only reduce it?* (asked by the user, who was right to doubt it)

There are two errors. B-splines remove the first and reduce the second.
+ *The jump:* a linear gradient flips sign at the node, so the force jumps. B-spline gradients are continuous
  (quadratic and higher), so the jump is gone.
+ *The integration error:* the particles are the integration points, and once they are unevenly placed the sum is
  not exact. This stays, but is smaller for smoother functions.

False force near the node in S3.2, as the one particle moves (exact answer: 0):
#table(
  columns: 4,
  table.header([Particle at], [0.75], [0.99], [1.01]),
  [Linear], [0], [0], [10],
  [Quadratic], [0], [2.40], [2.45],
)

Largest false force inside a long, evenly stretched bar with stress 10 and 2 particles per cell:
#table(
  columns: 4,
  table.header([Stretch], [Linear], [Quadratic], [Cubic]),
  [1%], [5.05], [0.04], [0.000],
  [10%], [5.5], [0.41], [0.04],
  [30%], [6.5], [1.8], [0.33],
)
- #insight With linear functions the error is large even at 1% stretch. With B-splines it grows gradually with the
  deformation.

*S4.1, answered (2026-12-20), correct:* (1) momentum 1, velocity 0.5. (2) Zero momentum: the wall supplies the
reaction. (3) Skip the empty nodes.
- For an empty node the problem is the division: $0 \/ 0$ gives NaN, which then spreads to the particles.
- #insight A _nearly_ empty node is worse. When a particle only just reaches a node, the mass it gives is tiny, but the
  force is full size because the gradient is constant. Then $f \/ m$ is enormous. So nodes at or below a small
  `min_mass` are treated as empty.

=== Step 4 code: `update_grid`

The template is in `src/mpm_grid.f90` and the tests are in `test/test_grid.f90`. It returns both the acceleration and
the new velocity, because FLIP uses the acceleration and PIC uses the velocity.

#question *Can a `pure` procedure contain an `if`? (2026-12-21)* Yes. `pure` forbids _side effects_, not decisions:
no changes to `intent(in)` arguments or module variables, no printing or file I/O, no `stop`, and only `pure`
procedures may be called. `if`, `select case`, loops and `merge` are all allowed. A draft line `dt = if (...)` failed
for two other reasons: `if` is a statement, not a value, and `dt` is `intent(in)`.

#question *Should the grid update skip inactive nodes, like Taichi?*
- Taichi stores the grid in blocks (for example 4 by 4 by 4 nodes). A block is allocated when a particle writes into
  it, and loops visit only active blocks. Reading an inactive node gives zero. (Taichi docs, "Spatially Sparse Data
  Structures".)
- #insight It pays off when most of the domain is empty, as in 3D with air above a slope or a flume. It saves memory
  as well as time.
- #insight In 1D the grid is small next to the particles, and the update is a few operations per node. A test of
  `if` per node costs about as much as a list of active nodes would save.
- #proposed Dense grid with the `if` now. Keep kernels taking whole arrays, so blocks can replace them in 2D or 3D
  without changing the methods.

==== Code review: `update_grid` (2026-12-21)

Written by the user, with `cycle` to skip fixed and nearly empty nodes after setting both outputs to zero. All 18
tests pass with LFortran and gfortran.
- The check is `mass < min_mass`, while the documentation says "at or below". Use `<=` so the two agree.
- #insight The updated momentum is not stored: the grid is a scratch pad, rebuilt from the particles every step.

=== Step 5: grid to particles, G2P (set 2026-12-21)

#question *S5.1 (open):* one particle at $x_p = 0.25$ in a cell with $h = 1$, old velocity $v_p = 1.5$, $Delta t = 0.1$.
After the grid update, node 1 has velocity 1 and acceleration 0, and node 2 has velocity 3 and acceleration 10.
+ New particle velocity with PIC: interpolate the new nodal velocities.
+ New particle velocity with FLIP: old velocity plus $Delta t$ times the interpolated acceleration.
+ New position, moving with the grid velocity at the particle.
+ Strain increment $Delta epsilon = Delta t sum_i (partial N_i) / (partial x) v_i$. With $E = 100$, what is the stress
  increment?

*Grid update in parallel? (answered 2026-12-21, correct):* P2G has many particles writing to the same node, so threads
collide. In the grid update each node reads and writes only its own entries, so it is safe to run in parallel.

=== Step 5 code: PIC, FLIP and the blend

Templates in `src/mpm_g2p.f90`, tests in `test/test_g2p.f90` (7 tests).
- `pic_velocity`: $v_p = sum_i N_i v_i$. Overwrites the velocity.
- `flip_velocity`: $v_p arrow.l v_p + Delta t sum_i N_i a_i$. Keeps the particle's own velocity (`intent(inout)`).
- `update_particle_velocity`: $(1 - alpha) v_"PIC" + alpha v_"FLIP"$, with `flip_fraction` $alpha$: 0 is PIC, 1 is FLIP.
- Expected for S5.1: PIC 1.5, FLIP 1.75. The tests also check that PIC keeps the grid's momentum and that FLIP adds
  exactly $Delta t$ times the grid's force.
- Position, strain and stress are the next routine.

*Which method remembers a fast particle? (answered 2026-12-21, correct):* FLIP, because it adds the grid's change to
the particle's own velocity. PIC overwrites it with the grid velocity at the particle, interpolated from the nodes.
- #insight Two more tests: old velocity 5 on the S5.1 grid (PIC 1.5, FLIP 5.25), and two particles moving apart at
  $plus.minus 1$ in one cell with no force: PIC gives $plus.minus 0.25$, so the kinetic energy falls from 1 to
  0.0625 in one step. FLIP keeps it. This is the energy loss of PIC, and why it is so stable.

#question *Is PIC an average? (2026-12-21)* The user pointed out that it is, and was right; my "it isn't an average"
was too narrow. One G2P step only interpolates two nodes, but the whole P2G and G2P round trip is a weighted average
over the particles in the cells around:
$ v_p^"new" = sum_q w_(p q) v_q, quad w_(p q) = sum_i (N_i (x_p) thin N_i (x_q) thin m_q) / m_i, quad sum_q w_(p q) = 1 $
- In the energy test: the particle at 0.25 gets weights $0.625$ for itself and $0.375$ for the other, so
  $0.625 dot 1 - 0.375 dot 1 = 0.25$.
- #insight Averaging is why PIC loses energy: differences between neighbouring particles are smoothed away every step.

==== Code review: PIC, FLIP and the blend (2026-12-21)

Written by the user. All 27 tests pass with LFortran 0.71 (strict flags) and gfortran. The first PIC attempt was
wrong (it passed the one-particle tests but failed the many-particle ones); the user fixed it without being shown
the answer.
- `vp = 0.0_wp` at the top of `pic_velocity` is not needed: every entry is set in the loop.
- Naming: here `i` is the particle and `node_id` the cell, while P2G and the internal force use `p_i` and `i`. Pick one. (Done 2026-12-25: `p_i` and `n_id` everywhere, see @ch-naming.)

*S5.1 parts 3 and 4, answered (2026-12-21):* stress increment $E thin Delta epsilon$, correct. The user skipped the
arithmetic ($x = 0.4$, $Delta epsilon = 0.2$, $Delta sigma = 20$; these are in the tests).
- #confusion Volume: proposed $V arrow.l V + Delta epsilon$. Units do not match: $Delta epsilon$ has none. Strain is a
  _relative_ change, $Delta V \/ V = Delta epsilon$ in 1D, so $V arrow.l V (1 + Delta epsilon)$. Example: $V = 1$,
  $Delta epsilon = 0.2$ gives $1.2$.
- #insight In 3D the same idea uses the trace: $V arrow.l V (1 + Delta epsilon_(i i))$, or exactly $V = J V_0$ with
  $J = det F$.

=== Step 5 code: strain, moving and stress (split 2026-12-21)

The user asked whether `update_particles` should also update the velocity, and asked to split the strain and stress.
- The velocity stays in `update_particle_velocity`: PIC, FLIP and the blend are already there, and the strain and
  position both use the grid velocity, not the particle's.
- `update_strain` (strain increment, total strain, volume) and `move_particles` are in `src/mpm_g2p.f90`.
  `update_stress_elastic(deps, young, sig)` is in `src/mpm_stress.f90`. It sees no grid, only the strain
  increment, like `integrate_stress(model, sig, deps, ...)` in critical-soil-models, which will replace it.
- #insight The split also fits the update schemes: USF updates the stress _before_ the grid update, USL after,
  MUSL after a second P2G. Separate routines let the time loop call them in any order.
- #insight Order still matters: call `update_strain` before `move_particles`, so the gradients are taken where the
  particle was at the start of the step. The time loop is responsible for that now.

==== Code review: strain, moving and stress (2026-12-21)

Written by the user; all 35 tests pass with LFortran (strict) and gfortran. The particle loops now use `p_i` and
`node_id` throughout G2P. Every piece of one MPM step now exists.

#question *Is the strain computed at the nodes and mapped to the particles?* No: the nodes hold only velocities. The
gradient of the velocity field is taken at the particle, $Delta epsilon_p = Delta t sum_i N'_i (x_p) v_i$. With linear
functions it is constant in a cell (the user expected this), so each cell is a constant-strain element. Strain at a
node is not even defined, since the slope jumps there. Strain smoothing does map to nodes and back, on purpose.

=== Step 6: the time loop (next)
- One USL step: `particles_to_grid`, `internal_force`, `update_grid`, `update_particle_velocity`, `update_strain`,
  `update_stress_elastic`, `move_particles`.
- Then the vibrating bar: fixed at $x = 0$, free at $x = L$ (Q2.2), small starting velocity, energy budget.

*Q2.2 and the time step, answered (2026-12-21):*
- Fixed end: set the grid velocity and acceleration to zero there (acceleration too, because FLIP uses it). It must
  happen after the particles write to the grid. Correct; `update_grid` already does it through `is_fixed`.
- #insight The starting conditions go on the _particles_, not the grid: the grid is rebuilt every step, so the
  fixity is applied again every step, and every time a grid velocity is made from particles (the second P2G of MUSL,
  the start-of-step velocity of USF). There is no stored grid displacement.
- Free end: nothing to do, zero traction is a natural boundary condition. Correct.
- Time step: the user knew the method and skipped the numbers: $c = 10$, $Delta t < h \/ c = 0.01$, $T = 4 L \/ c =
  0.4$, so at least 40 steps per period. The example uses half the limit, 80 per period.

=== Step 6 code: `example/elastic_bar/vibrating_bar.f90`

Setup, recording, CSV and plots are written; the loop body is left for the user. 10 cells, 2 particles per cell,
$v_0 = 0.1$ in the first mode, 3 periods, `flip_fraction = 1`. It prints the largest relative change in total energy
and plots the tip displacement against the exact solution.

#question *Why is even FLIP dissipative for the total energy? (2026-12-21)*
Tested on the bar (scratch copy with a USL loop, 3 periods). Change in total energy:
#table(
  columns: 4,
  table.header([], [Time step], [Range], [End]),
  [FLIP], [$0.5 h\/c$], [$-4.5$% to $+4.2$%], [$-1.1$%],
  [FLIP], [$0.1 h\/c$], [$-1.0$% to $+0.9$%], [$-0.2$%],
  [PIC], [$0.5 h\/c$], [down only], [$-67$%],
  [PIC], [$0.1 h\/c$], [down only], [$-99.6$%],
)
- #insight Here FLIP is _not_ dissipative: its energy wobbles up and down and the wobble shrinks with the time step.
  That is the time stepping. Euler–Cromer conserves a nearby "shadow" energy, so the measured one oscillates
  without drifting.
- #insight PIC loses more with the _smaller_ step: it averages every step, so more steps means more averaging.
- FLIP can still lose energy in general: the strain and motion use the grid velocity, which is a projection of
  the particle velocities, so particle-scale motion is invisible to the stress; the lumped mass matrix adds
  dissipation (Fern et al. 2019, Ch. 4.2: a consistent mass matrix "is expected" to conserve energy); and the
  cut-off at nearly empty nodes and cell crossing remove or add energy.

*Correction (2026-12-21): over 100 periods FLIP does lose energy.* Asked by the user. Same scratch USL loop:
#table(
  columns: 4,
  table.header([], [Time step], [Last period, mean], [Tip amplitude, last period (exact 0.00636)]),
  [FLIP], [$0.5 h\/c$], [$-20$%], [0.00571],
  [FLIP], [$0.1 h\/c$], [$-4.4$%], [0.00619],
  [PIC], [both], [$-100$%], [0],
)
- #confusion The 3-period run showed only the wobble ($plus.minus 4$%), which hid a steady loss of about 0.2% per
  period. "FLIP is not dissipative here" was wrong; short runs can hide drift.
- #insight The loss scales with the time step (5 times smaller step, about 4.5 times less loss), so it is a
  first-order error of the step, not the averaging of PIC. Exact symplectic schemes do not drift, but this one is
  not exactly symplectic: the strain uses the grid velocity, and the shape functions change as particles move.

==== Code review: the USL time loop (2026-12-21)

Written by the user, in the right order: P2G, internal force, grid update, particle velocity, strain, stress, move.
With FLIP for 3 periods it matches the scratch reference exactly (largest energy change 4.49%). The user's own run,
PIC for 20 periods, loses 99.9% of the energy and the tip motion dies away, as expected.
- The comment above the loop lists the MUSL steps; the code is USL. Fix the comment, or keep it for the MUSL step.

*First working MPM code: a vibrating bar.* Next: add the second P2G to turn it into MUSL and compare.

=== MUSL (added by Claude at the user's request, 2026-12-21)

`example/elastic_bar/vibrating_bar.f90` has `scheme = "usl"` or `"musl"`. The second P2G reuses the existing routines:
`particles_to_grid` with the new velocities, then `update_grid` with zero force, which gives momentum over mass with
fixed and empty nodes zeroed. The strain uses that velocity (`grid_vel_strain`); the move keeps `grid_vel`.

Bar, $0.5 h\/c$, change in total energy (mean of the last period) and tip amplitude in the last period (exact 0.00636):
#table(
  columns: 4,
  table.header([], [Periods], [Energy], [Tip amplitude]),
  [USL, FLIP], [20], [$-4.2$%], [0.00622],
  [MUSL, FLIP], [20], [$+0.2$%], [0.00636],
  [MUSL, FLIP], [100], [$+0.2$% (wobble $-3.8$% to $+4.2$%, unchanged)], [],
  [USL or MUSL, PIC], [20], [$-99.9$%], [0.00018],
)
- #insight MUSL with FLIP does not drift, even over 100 periods. So the steady loss seen before belongs to USL, and
  the "time step" explanation was incomplete. Likely reason: in MUSL the strain comes from the same particle
  velocities that carry the kinetic energy, so the energy given to the stress and taken from the motion agree.
- PIC is the same in both: its particle velocity already is the grid velocity, so the second P2G changes little.

#question *Are displacement conditions applied to the nodes, not the particles? (2026-12-21)* Yes: in standard MPM,
fixed and prescribed velocities are set on the grid nodes, as `is_fixed` does, because the equations are solved
there. It is exact only when the boundary lies on grid nodes (lines in 2D).
- #insight If the boundary is not on the grid, or moves through it, as a penetrometer does, the usual options are:
  move the grid with the body (the moving mesh in Anura3D, the moving patch of Alsardi et al.); a contact algorithm
  between two bodies on the grid; or weak conditions at the particles or boundary points (penalty, Nitsche).

=== 1D wrappers, external force and free fall (added by Claude at the user's request, 2026-12-24)

- `src/mpm_model_1d.f90`: `create_grid`, `create_particles` and `step_motion`, so that an example holds only what is
  specific to it. The stress update stays in the example. `example/elastic_bar/vibrating_bar_wrapped.f90` gives the same CSV as
  `vibrating_bar.f90`, byte for byte.
- `external_force` maps `particles%f_ext` to the nodes, $f_i^"ext" = sum_p N_i (x_p) f_p$. Zero unless set.
- `example/gravity/free_fall.f90`: a block falling under gravity, with an animation. The strain stays at round-off ($4 times
  10^(-16)$). It falls too far by $g t Delta t \/ 2$, because each move uses the velocity at the end of the step.

=== Step 7: the large-amplitude bar (set 2026-12-24)

`example/elastic_bar/large_bar.f90`: the vibrating bar with a larger $v_0$, so that particles cross cells. Setup, time loop, `cell_of`
and the crossing count were left for the user. 10 cells, `ppc` $= 2$, MUSL with FLIP, 3.25 periods, $0.5 h\/c$.

#question *S7.1: at what $v_0$ does the first particle cross, and which one is it?*

*Answer given, correct:* particles start $0.025$ from a cell edge; the one at the end of the bar crosses first;
$v_0 = 0.3925$ from $(v_0 \/ 15.7) sin(pi L \/ (2 L)) = 0.025$.
- *Review.* The last particle is at $0.975$, not at $L$, which gives $0.3930$: no difference in practice. The code
  agrees: no crossings at $v_0 = 0.38$, 9 at $0.40$.
- #insight In general a particle starts $h \/ (2 "ppc")$ from an edge, so crossing starts near
  $ v_0^"crit" approx (omega h) / (2 "ppc"). $

==== Code review: `large_bar` (2026-12-24)

Written by the user. The set-up and the time loop were right on the first try.
- #confusion `cell_of` first returned `grid%x0 + (i-1)*grid%h`: the _position_ of the left node, cut to an integer,
  instead of the cell number `i`. It gave 0 for every particle. At $v_0 = 0.1$ the output looked perfect, because the
  right number of crossings there is 0. At $0.5$ it counted 7 instead of 41. Fixed by the user.
- #insight A check whose right answer is 0 cannot tell working code from code that never counts. Test a case
  with a nonzero answer too.
- Comparing arrays: `count(cell /= cell_old)`. The user saw that updating `cell_old` before the comparison would
  always give 0.

==== Particles per cell

*Observed by the user:* the answer is worst for a medium `ppc`, and gets close to the theory again for a very large
one. *The user's explanation, correct:* the crossing particles are outweighed by all the others.

Run at $v_0 = 0.5$, 10 cells. Tip error is the largest over the run, in % of the exact amplitude. Stress error is the rms at the
end, in % of the peak stress:
#table(
  columns: 4,
  table.header([ppc], [Crossings], [Tip error], [Stress error]),
  [1], [0], [9.0], [4.1],
  [2], [41], [37.4], [27.0],
  [3], [83], [28.1], [35.4],
  [4], [99], [23.6], [26.5],
  [8], [195], [14.3], [18.7],
  [16], [422], [9.6], [9.2],
  [32], [841], [7.6], [7.0],
  [128], [3381], [7.4], [2.3],
)
- #insight One particle's force on a node is $V_p sigma \/ h = sigma \/ "ppc"$, since $V_p = h \/ "ppc"$. That is
  what flips sign when it crosses, so more particles make each crossing milder.
- #insight The number of crossings does not measure the damage: 80 times more crossings, 5 times less tip error.
- One particle per cell looks good only because nothing crosses: it starts at mid-cell, so $v_0^"crit" approx 0.79$.
- The tip error levels off at about 7.4%, similar to the 5 to 7% at $v_0 = 0.1$ without crossings. That part is not
  a crossing error.

==== Refining the grid

#question *S7.2: with `ppc` $= 2$, does a finer grid make the answer better or worse?*

*Answer given, correct:* better in some cases and worse in others, because more cells mean more crossings and a
lower $v_0$ at which they start.

Largest tip error, in % of the exact amplitude. Bold where particles crossed cells:
#table(
  columns: 5,
  table.header([Cells], [$v_0^"crit"$], [$v_0 = 0.04$], [$v_0 = 0.1$], [$v_0 = 0.5$]),
  [10], [0.39], [5.85], [5.93], [*37.4*],
  [20], [0.20], [1.47], [1.52], [*34.2*],
  [40], [0.10], [0.37], [*3.3*], [*135.6*],
  [80], [0.05], [0.14], [*25.3*], [*241.3*],
)
- #insight Without crossings the error drops by about 4 when $h$ is halved: second order (a little less at 80 cells).
- #insight The false force of a crossing, about $sigma \/ "ppc"$, does not depend on $h$. The nodal mass, about
  $rho h$, does. So the false acceleration is about $sigma \/ ("ppc" rho h)$ and doubles when $h$ is halved.
  *Linear MPM with a fixed `ppc` does not converge once particles cross cells.*
- More particles help, but 32 per direction is over 32,000 per cell in 3D. The soil near a penetrometer tip moves
  through many cells, so crossings cannot be avoided there. Hence B-splines next.
- The exact solution is for small strain. The largest strain is $v_0 \/ c$: 5% at $v_0 = 0.5$, and 10% at $1.0$, where the
  comparison is less fair.

#question *S7.3: a particle moves a tiny distance across a cell edge. How much does its force on a node change with linear functions
and with quadratic B-splines, and does that remove all of the error?*

*Answer given, correct:* a derivative that varies linearly reduces the error, but some remains from the imbalance in
the particles' mass or volume and stress. Even a bar in uniform stress would still have errors, only smaller and less
jarring.
- *Review.* With linear functions the force jumps by $2 V_p sigma \/ h$ at the node, however small the move. With
  quadratic B-splines the gradient changes at a rate of at most $2 \/ h^2$, so a move $delta$ changes the force by at most
  $2 V_p sigma delta \/ h^2$, which goes to zero with $delta$.
- What remains is the integration error: the particles are the integration points, and once they are unevenly spaced
  the sum no longer gives $integral partial_x N_i dif x = 0$ exactly. So a uniform stress still gives small false forces.

*Next:* quadratic B-splines in 1D, rerunning the two tables above to compare.

== Step 8: quadratic B-splines <sec-step8>

#question *S8.1: when the refinement table is rerun with quadratic B-splines, what happens to the 25.3% (80 cells, $v_0 = 0.1$)?*

*Prediction (user, 2026-12-24, before any code):* it shrinks a lot but does not disappear, since there are other errors. Crossing a node
changes the gradient linearly instead of as a step. *Scored 2026-12-25: right.* 25.3% became 0.69%, see @sec-s81.

#question *S8.2: do particles get out of order in memory?*

*Answer given, correct:* not in 1D, unless an instability launches a particle. In 2D yes, since particles can rotate.
- *Review.* In 1D a swap needs $Delta t thin partial v \/ partial x < -1$. In 2D a rigid rotation keeps neighbours together; shear is what mixes them.

*Exercise S8.3 (done 2026-12-25):* `quadratic_shape_functions` in `src/mpm_shape.f90`, away from the walls. The function of one node, with $d$ the distance to it
divided by $h$:
$ N(d) = cases(3/4 - d^2 & "if" |d| <= 1/2, 1/2 (3/2 - |d|)^2 & "if" 1/2 < |d| <= 3/2, 0 & "otherwise") $

*By hand, $x = 2.25$, node 1 at $x = 0$, $h = 1$.* _Answer given, correct:_ the nearest node is 3, the first is $i = 2$, and the shape functions of nodes 2, 3 and 4 are
0.03125, 0.6875 and 0.28125.
- *Review.* They add up to 1 and give back the position: $0.03125 dot 1 + 0.6875 dot 2 + 0.28125 dot 3 = 2.25$.

=== Quadratic B-splines, written up (2026-12-25)

*Why.* The gradient of a linear shape function jumps at a node, so a particle that crosses it causes a sudden false force. A quadratic B-spline has a continuous gradient.
Each particle feels three nodes instead of two: the nearest one and its two neighbours.

#let bspline(d) = { let a = calc.abs(d); if a <= 0.5 { 0.75 - a * a } else if a <= 1.5 { 0.5 * calc.pow(1.5 - a, 2) } else { 0 } }
#let sx(x) = (x + 0.6) * 75pt
#let sy(n) = 95pt - n * 110pt
#figure(
  box(width: 400pt, height: 125pt, {
    place(line(start: (sx(-0.5), sy(0)), end: (sx(4.6), sy(0)), stroke: 0.6pt + gray))
    for (x, col) in ((1, blue), (2, black), (3, orange)) {
      let n = 60
      for k in range(n) {
        let a = x - 1.5 + 3 * k / n
        let b = x - 1.5 + 3 * (k + 1) / n
        place(line(start: (sx(a), sy(bspline(a - x))), end: (sx(b), sy(bspline(b - x))), stroke: 1.2pt + col))
      }
      place(dx: sx(2.25) - 2.5pt, dy: sy(bspline(2.25 - x)) - 2.5pt, circle(radius: 2.5pt, fill: col))
    }
    place(line(start: (sx(2.25), sy(0)), end: (sx(2.25), sy(0.8)), stroke: (paint: gray, dash: "dashed", thickness: 0.6pt)))
    place(dx: sx(2.25) + 3pt, dy: sy(0.84), text(8pt)[$x_p = 2.25$])
    for k in range(5) {
      place(line(start: (sx(k), sy(0) - 2pt), end: (sx(k), sy(0) + 2pt), stroke: 0.6pt))
      place(dx: sx(k) - 20pt, dy: sy(0) + 6pt, box(width: 40pt, align(center, text(8pt)[node #(k + 1)\ $x = #k$])))
    }
  }),
  caption: [Shape functions of nodes 2, 3 and 4. The dots are the values the particle at $x = 2.25$ gets.],
)

*Which nodes.* Node IDs start at 1, but spaces are counted from 0, like fence posts and the gaps between them.
#table(
  columns: (2.2fr, 2.4fr, 1fr),
  table.header([*Quantity*], [*Formula*], [*At $x = 2.25$*]),
  [Spaces from node 1 to the nearest node], [$n = "nint"((x_p - x_0) \/ h)$], [2],
  [ID of the nearest (middle) node], [$n + 1$], [3],
  [ID of the furthest left node, $i$], [$(n + 1) - 1 = n$], [2],
)
- #confusion Is $i$ a node ID or a number of spaces, and should it be one less than the test expects? $i$ is the _ID_ of the furthest left node. It has the same value as the number of spaces
  because the $+1$ and the $-1$ cancel. The test was right.
- The middle node has ID $i + 1$, so it is at $x_0 + i h$.

*One variable for all three.* With $r = (x_p - x_"middle") \/ h$, between $-1\/2$ and $1\/2$, the distances to the left, middle and right nodes are $1 + r$, $|r|$ and $1 - r$. Putting them into $N(d)$:
$ N_i = 1/2 (1/2 - r)^2, quad N_(i+1) = 3/4 - r^2, quad N_(i+2) = 1/2 (1/2 + r)^2 $
- #insight Each node always uses the same piece of $N(d)$, so no `if` is needed.
- At $r = 1\/4$: $1\/32$, $22\/32$ and $9\/32$, as found by hand.
- Exactly on a node, that node gets only $3\/4$ and its neighbours $1\/8$ each. This matters at a wall: fixing the wall node alone does not stop the material there.

*Status.*
- Done (user, 2026-12-25): shape functions and gradients. All 47 tests pass with LFortran and gfortran, including the identities at 1000 random points and the "no jump" test.
- Gradients, by the chain rule with $dif r \/ dif x = 1 \/ h$: $(r - 1\/2) \/ h$, $-2 r \/ h$ and $(r + 1\/2) \/ h$. They add up to 0.
- At $x = 2.5$, where the nearest node changes, nodes 3 and 4 have gradients $-1$ and $1$ on both sides and the others 0: no jump.
- #todo Walls. #proposed Ghost nodes outside the wall, so that these functions stay the same everywhere.

*Exercise S8.4 (done 2026-12-25):* `shape_functions` in `src/mpm_shape.f90`, which picks linear or quadratic, then `particles_to_grid` in `src/mpm_transfer.f90` for any number of nodes.
Written by the user with array slices instead of a loop, `grid_mass(n_id:n_id_right)` with `shp(1:n_shp)`.
- *Review.* The momentum line first missed the factor `vp(p_i)`; ten tests caught it. Fixed, all 50 pass.
- Next: the other six kernels, then the walls.

*Exercise S8.5 (done 2026-12-25):* the force and G2P kernels, converted by the user with slices, `sum`, and the new variables in the `local(...)` lists. Correct at the first review.
- `basis` comes straight after `nn` in every routine, `shape_functions` included, and is a required input of `create_grid`.
- All 60 tests pass with LFortran and gfortran. Ten are new: quadratic versions of the forces, G2P and `step_motion`.
- Until the walls are treated, `step_motion` stops if a quadratic particle is within half a cell of either end of the grid.
- Next: ghost nodes. Then the large bar again, and score the prediction of S8.1.

#question *S8.6: with a ghost node outside a fixed wall and $v_1 = 0$, what must $v_"ghost"$ be so that the wall stays still?*

*Answer given, correct:* $v_"ghost" = -v_2$. The material on the other side of the wall pushes or pulls in the opposite direction.
- *Review.* It is a mirror image: the material beyond the wall always moves opposite to the material inside, so the wall between them stays still. Then $v_"wall" = 1/8 (-v_2) + 3/4 dot 0 + 1/8 v_2 = 0$.

#question *S8.7: the ghost node has mass 1 and momentum $-2$, node 2 has mass 3 and momentum 10, and $v_"ghost" = -v_2$. What is $v_2$?*

*Answer given, correct:* mass 4, momentum 12, $v_2 = 3$ (so $v_"ghost" = -3$).
- *Review.* The mass adds up. Momentum changes sign when it is moved to node 2, $10 - (-2) = 12$, and so does the force. Ignoring the ghost would give $10\/3$ instead of 3.
- With linear functions no particle reaches the ghost node, so its mass is zero and the rule reduces to $v_1 = 0$, as now. One routine covers both.

*Exercise S8.8 (done 2026-12-25):* `fold_ghosts` and `mirror_ghosts` in `src/mpm_grid.f90`, two TODOs each. Written by the user, correct at the first review: all 65 tests pass.
- Grid arrays now run from `1 - N_GHOST` to `nn + N_GHOST` in every routine. The linear examples give exactly the same output as before.
- `step_motion` already calls both routines around each grid update. They act only where `is_fixed(1)` or `is_fixed(nn)` is true, so models do not change.
- #insight Checked with a solved scratch copy, small vibration ($v_0 = 0.001$), 20 periods. Frequency error for 10, 20 and 40 cells:
  linear $-0.31$, $-0.08$, $-0.02$ %; quadratic $-0.61$, $-0.15$, $-0.04$ %. Both are second order, so the wall rule works. Quadratic is about twice as far off here, probably because the lumped mass is
  spread over more nodes (not proven). So B-splines should help when particles cross cells, not in this test.

==== The refinement table again, with quadratic B-splines <sec-s81>

Largest tip error in % of the exact amplitude, `ppc` $= 2$, MUSL, FLIP, 3.25 periods. Run in a scratch program; its linear results match the earlier table.
#table(
  columns: 7,
  table.header([Cells], [$v_0 = 0.04$ linear], [quadratic], [$v_0 = 0.1$ linear], [quadratic], [$v_0 = 0.5$ linear], [quadratic]),
  [10], [5.85], [11.7], [5.93], [11.9], [37.4], [12.4],
  [20], [1.47], [2.95], [1.52], [3.06], [34.2], [4.62],
  [40], [0.37], [0.88], [3.29], [1.14], [135.6], [3.38],
  [80], [0.14], [0.37], [*25.3*], [*0.69*], [241.3], [4.00],
)
- #insight With crossings, quadratic wins by far: 37 times better at 80 cells and $v_0 = 0.1$. The error now falls as the grid is refined.
- #insight Without crossings, linear is two to three times better, as in the small vibration test.
- At $v_0 = 0.5$ the tip error stops improving at about 4%. Part of that may be the exact solution, which is for small strain (the strain reaches 5%).
- *Stress is less settled.* The largest stress error of any particle at $v_0 = 0.5$ is 9.4, 10.5 and 29% of the peak for 20, 40 and 80 cells (linear: 152, 227 and 325%). The tip looks fine while single particles do
  not. A likely cause is the integration error of S7.3, since the particles are unevenly spaced.
- #insight The vibrating bar with quadratic B-splines is now in the tests (67 in total). One halves the cells without crossings and needs the error to drop by more than 3.5. The other has 20 cells and $v_0 = 0.5$, where
  particles cross cells: it needs a tip error below 6% (linear gives 34%). The second fails if the basis is switched to linear or the ghost rule is removed.

== Step 9: gravity and a soil column <sec-step9>

#question *S9.1: a column of density $rho$ is at rest under gravity. What is the stress at depth $d$ below the surface, and what sign does it have?*

*Answer given, correct:* $sigma = -rho g d$, negative because tension is positive.

#question *S9.2: gravity is switched on suddenly, with zero stress in the column. Does the stress settle to $-rho g d$?*

*Answer given, correct:* no. Without damping, numerical or applied, it does not settle: the column oscillates up and down.
- *Review.* It swings about the static answer, $-rho g d$, because gravity's work has nowhere to go. In our code FLIP has very little numerical damping and PIC has a lot, so `flip_fraction` decides whether it dies out.

#question *S9.3 (open): how large does the compression at the base get during the swing, compared with $rho g H$?*

#question *S9.4 (open): how do we get a column that starts at rest, as the seabed must before the penetrometer arrives?*

*S9.3, answer given:* the base goes down until the spring's force equals the weight above it, $x = W \/ k$, with $k$ from the oedometric modulus.
- *Review.* That is the balance point, not the lowest point. The column arrives there still moving, so it overshoots. Energy: $W x = 1/2 k x^2$ gives $x = 2 W \/ k$, so the base reaches $-2 rho g H$.
  Using the oedometric (constrained) modulus is right, since nothing moves sideways in 1D.

*S9.4, answer given, correct:* build all three in time: damping, ramped gravity, and starting stress. Start with the starting stress, which is the $K_0$ method in 1D. For a slope the stress is not known beforehand, so 2D and 3D need at least one of the others.
- #decided (2026-12-25, user) Starting stress first; damping and ramped gravity later, for 2D and 3D.

*Exercise S9.5 (open):* fill in `set_gravity` and `set_static_stress` in `example/gravity/soil_column.f90`. Checked with a solved copy (10 m, $rho = 1800$, $M = 20$ MPa, 20 cells, 2 particles per cell):
#table(
  columns: (2.4fr, 1fr, 1fr, 1fr),
  table.header([*Start = sudden*], [*Exact*], [*Linear*], [*Quadratic*]),
  [Largest compression at the base (kPa)], [353], [345], [340],
  [Largest settlement of the top (mm)], [88.3], [88.3], [87.9],
)
The two MPM values are for the lowest particle, slightly above the base (at rest $-174.4$ there, $-176.6$ at the base).
- #insight With `start = "k0"`, linear stays still to round-off, but quadratic trembles at 5 mm/s, about 0.6% of the speed of the sudden start. The forces are out of balance only next to the base (1/32 of a cell's weight) and at the free
  surface (1/64). Everywhere else they balance exactly.
  With 2, 4 and 8 particles per cell the tremble is 5.3, 1.4 and 0.5 mm/s, so it is an integration error: too few particles where the material ends or meets the wall.

*S9.5, first attempt:* gravity and the depth are right. The stress divided the mass by `soil%v`, the velocity, instead of `soil%vol`, the volume. The velocity is zero at the start, so every stress was $-infinity$ and the first step
crashed with an array index of $-2147483648$, in `particles_to_grid` and far from the cause. With `soil%vol` it gives the expected results.
- Using mass over volume for the density is fine at the start of the run, and it would still work if the density varied between particles.
- #insight An index of $-2147483648$ nearly always means that a position became NaN or infinite. Look for a division by zero earlier on.
- #decided (2026-12-25, done) Renamed `particles%v` to `particles%vel`, to match `grid%vel` and to be harder to confuse with `vol`.

*S9.5, done (2026-12-25):* fixed by the user. With `start = "sudden"` the lowest particle reaches $-339.9$ kPa and the top settles 87.9 mm, as in the solved copy.

==== The constrained modulus from $G$ and $nu$

#question *S9.6 (user asked to be walked through it): what is $M$ in terms of $G$ and $nu$, and what are the sideways stresses?*

Vertical direction $v$, both sideways directions $h$. Two facts: Hooke's law, and no sideways strain.
+ Sideways strain: $epsilon_h = (sigma_h - nu (sigma_h + sigma_v)) \/ E = 0$, so $sigma_h = nu / (1 - nu) sigma_v$. This ratio is $K_0$ of an elastic soil.
+ Vertical strain: $epsilon_v = (sigma_v - 2 nu sigma_h) \/ E$. Insert step 1: $epsilon_v = sigma_v / E (1 - (2 nu^2)/(1 - nu)) = sigma_v / E ((1 + nu)(1 - 2 nu))/(1 - nu)$.
+ $M = sigma_v \/ epsilon_v = E (1 - nu) / ((1 + nu)(1 - 2 nu))$.
+ With $E = 2 G (1 + nu)$: $ M = (2 G (1 - nu))/(1 - 2 nu) $
- Check: $G = 1000$, $nu = 0.25$ gives $M = 3000$ and $K_0 = 1\/3$. critical-soil-models gave $-3, -1, -1$ for a strain of $-0.001$ (@sec-interfaces).
- #insight As $nu$ approaches 0.5, $M$ grows without limit: nothing can move sideways and the volume cannot change, so the soil cannot compress. Saturated undrained soil is close to this, hence its small time step.

#question *S9.7 (open): the column has $M = 20$ MPa. With $nu = 0.3$, what $G$ do we give critical-soil-models, and what is the sideways stress at the base at rest?*

*S9.7, answer given, correct method (the user skipped the arithmetic):* solve the $M$ formula for $G$, and use the sideways stress formula with the known vertical stress.
- $G = M (1 - 2 nu) \/ (2 (1 - nu)) = 5.714$ MPa. $K_0 = 0.4286$, so $sigma_h = 0.4286 times (-176.6) = -75.7$ kPa at the base.
- Checked with critical-soil-models (gfortran): $G = 5.714$ MPa, $nu = 0.3$ and the strain $-rho g H \/ M$ give $-176.58$ vertically and $-75.68$ kPa sideways.

=== Mohr--Coulomb soil column: does the base yield? (2026-12-26)

*Question.* The 10 m column with $phi = 30 degree$ and $nu = 0.3$: does the soil at the base yield?

*Answer given.* No (gut feeling): the sides are constrained, so the mean stress is high enough to raise the yield stress. "Otherwise all the 10 m hills with 30 deg friction would be falling down."

*Review.* Right. The side constraint is the reason. Depth is not: with $c = 0$ strength and shear stress grow by the same factor, so every depth is equally close to yield. A hill has a free side, so its slope angle matters instead. The user asked for the calculation: with $sigma_3 = K_0 sigma_1$, yield needs $sin phi = (1 - K_0) \/ (1 + K_0)$, so $23.6 degree$ for the elastic $K_0 = nu \/ (1 - nu) = 0.43$, and $19.5 degree$ for Jaky's $K_0 = 1 - sin phi' = 0.5$. Both are below $30 degree$.

#insight Turned around: yielding holds $sigma_h \/ sigma_v$ at $K_a = (1 - sin phi) \/ (1 + sin phi) = 1\/3$. Loaded from zero stress, the column yields if $nu \/ (1 - nu) < 1\/3$, so if $nu < 0.25$, whatever its height.

*Checked* with `example/soil_models/soil_column_mc.f90`: gravity ramped up over 10 periods, $c = 0.1$ kPa, no dilation, elastic constrained modulus 20 MPa.
#table(
  columns: 5,
  table.header([$nu$], [*Elastic $K_0$*], [*Expected ratio*], [*MPM, base*], [*Yielded*]),
  [0.3], [0.429], [0.429], [0.4286], [0 of 40],
  [0.2], [0.250], [0.333], [0.3343], [39 of 40],
)
- The small difference from $1\/3$ is mostly the rounded corners of the yield surface in the soil model.
- The yielding column also settles 11% more. Without plastic volume change its modulus drops from 20 to $9 K \/ 5 = 18$ MPa, with $K$ the bulk modulus, which predicts 11%.
- Sudden gravity gives the same ratios on the first swing (peak 340 kPa).
- #todo *Tension.* On the way back up, particles near the top are pulled apart. The soil has almost no strength there, and the stress update fails (hundreds of times; reported by the status codes). Fails less with more cohesion. A tension cut-off, or stress set to zero when particles separate, would be the proper fix. Put off for now (2026-12-26, user). Written out in the theory manual of critical-soil-models, "Tension cut-off".

=== Does the column stay at rest from a $K_0$ start? (2026-12-26)

*Question* (user). With a $K_0$ start, does the column still vibrate? Run for 20 periods, 2 particles per cell, FLIP, no damping:
#table(
  columns: 4,
  table.header([*Basis*], [*Largest speed*], [*Largest error, base*], [*Top particle*]),
  [Linear], [$5 times 10^(-15)$ m/s], [$7 times 10^(-13)$ kPa], [none],
  [Quadratic], [$5.3 times 10^(-3)$ m/s], [0.58 kPa of 174], [2.0 kPa, 0.04 mm],
)
- Mohr--Coulomb ($c = 0.1$ kPa) gives the same, starting from the elastic $K_0 = 0.43$ or Jaky's 0.5: nothing yields.
- #insight The quadratic column starts slightly out of balance, only at the nodes next to the free surface and the wall. The particles do not integrate the quadratic shape functions exactly there. Calculated separately, the imbalance drops 4 times each time the particles per cell are doubled. Without damping the vibration does not die out.
- For comparison, sudden gravity gives 0.88 m/s and 88 mm.

== Step 10: two dimensions <sec-step10>

Started 2026-12-26. #proposed order: shape functions, grid and node numbers, particle to grid and back, strain increments with shear, then two tests: a block in
free fall, and the 1D bar as a 2D strip.

=== S10.1 Shape functions in 2D

*Task.* Linear shape functions, a square cell, a particle at 0.25 of the way across in $x$ and 0.5 of the way up in $y$. How many nodes does it touch, how do the 1D functions
combine, and what do the weights add up to?

*Answer given, correct* (user): it touches 4 nodes. Multiply the 1D shape functions: $N_1(x) N_1(y)$, $N_2(x) N_1(y)$, and so on, 4 values. They must add up to 1.

*Review.*
- With $N(x) = (0.75, 0.25)$ and $N(y) = (0.5, 0.5)$, the weights are 0.375, 0.125, 0.375, 0.125, which add up to 1.
- Why always 1: the sum of the products is the product of the sums, $(N_1(x) + N_2(x)) (N_1(y) + N_2(y)) = 1 dot 1$.
- The same works for the quadratic functions: $3 times 3 = 9$ nodes.
- #proposed Order as in the answer: $x$ runs fastest, bottom row first.

=== S10.2 Gradients in 2D

*Task.* Same particle, $h = 1$ m. (1) $partial N \/ partial x$ and $partial N \/ partial y$ of node 1. (2) What do the four $partial N \/ partial x$ add up to, and why? (3) Is $partial N \/ partial x$ constant in a cell, as in 1D?

*Answer given* (user):
+ $partial N \/ partial x = (partial N_1(x) \/ partial x) N_1(y)$. _Correct._ No numbers given, and not $partial N \/ partial y$.
+ "Must add up to 1. The shape functions are opposites of one another so the total change is zero." _The reason is right, the number is not: they add up to 0._
+ Not constant, because $N_1(y)$ still varies. _Correct._ "Angled planes": _not quite, see below._

*Review.*
#table(
  columns: 4,
  table.header([*Node*], [*Weight*], [*$partial N \/ partial x$*], [*$partial N \/ partial y$*]),
  [1, bottom left], [0.375], [$-1 times 0.5 = -0.5$], [$0.75 times -1 = -0.75$],
  [2, bottom right], [0.125], [$+0.5$], [$0.25 times -1 = -0.25$],
  [3, top left], [0.375], [$-0.5$], [$+0.75$],
  [4, top right], [0.125], [$+0.5$], [$+0.25$],
  [*Sum*], [1], [0], [0],
)
- #insight The weights add up to 1 everywhere, and a constant has zero gradient. So if all nodes move at the same velocity, the velocity gradient is zero: no strain.
- A plane has the same slope everywhere. Here the slope in $x$ changes with $y$, so the surface is twisted: $N_1 = (1 - x)(1 - y) = 1 - x - y + x y$, and the $x y$ term is the twist.
  Along any line parallel to an axis it is straight.

=== S10.3 The 2D shape functions in code

*Task.* Fill in the three lines of `combine_shape_functions` in `mpm_shape.f90`.

*Answer given, correct the first time* (user): `shp(a) = shp_x(i) * shp_y(j)`, `dshp(1, a) = dshp_x(i) * shp_y(j)`, `dshp(2, a) = dshp_y(j) * shp_x(i)`.

*Review.* Nothing to change. The tests compare with the table of S10.2, check the sums (1 and 0) and compare the gradients with finite differences, for linear and quadratic. All 84 tests pass with both compilers.

=== S10.4 Node numbers on a 2D grid

*Task.* $5 times 4$ nodes ($x$, $y$), $h = 1$ m, first node at (0, 0), numbered from 1, left to right and row by row from the bottom.
A particle at (2.25, 1.5), linear shape functions. (1) Column and row of its bottom left node? (2) Formula for the node number from column $i$ and row $j$? (3) The numbers of its four nodes?

*Answer given* (user):
+ Column 3, row 2, which is node 8. _Correct._
+ "Are we going to store the array, or make a formula to calculate the node id dynamically? I'm not sure what the formula should be."
+ "Not fully the same, I think we have to go clockwise or counterclockwise. `shp(1:4)` goes 1,1 - 2,1 - 1,2 - 2,2. I think we need to switch the last two in the node id mapping." _The order of `shp` is right, but nothing needs switching._

*Review.*
- The formula: below row $j$ there are $j - 1$ full rows of $n_x$ nodes, then $i$ more. So the number is $(j - 1) n_x + i$. For column 3, row 2: $1 times 5 + 3 = 8$. Calculated, not stored: one multiplication and one addition.
- The four nodes are 8, 9, 13, 14, in the order of `shp`.
- #confusion Counterclockwise (8, 9, 14, 13) is the usual finite element order, where elements can have any shape and the order says which corners are neighbours. On a regular grid that is not needed. The only rule: entry `a` of the
  weights and entry `a` of the node numbers are the same node. Switching only one would give node 14's weight (0.125) to node 13 (0.375).
- #decided (2026-12-26, user) Store the grid as one long list, `mass(node)`, `vel(2, node)`, not as a table `mass(i, j)`. Then the loops over nodes are the same in 2D and 3D. Only the function that calculates the node numbers knows the number of dimensions.
- *Question* (user). Why does the order not matter here, unlike in FEM? Because we are on a regular grid and do not map to a reference element? _Yes, mainly._ Elements of any shape get their geometry from their corners, so a wrong order
  crosses the sides or flips the element, and the Jacobian goes negative. Also, in FEM the order comes from a mesh file; here the weights and the numbers come from the same `i` and `j`. In FEM too it is only a convention that both sides must share.

=== Lumped and consistent mass matrix

*Question* (user). What is the difference in MPM? (Partly from general knowledge, no paper read.)
$ M_(i j) = sum_p m_p N_i (x_p) N_j (x_p) quad "(consistent)", quad quad m_i = sum_p m_p N_i (x_p) = sum_j M_(i j) quad "(lumped)" $
- Lumped is the row sum of consistent, because $sum_j N_j = 1$. fortMPM uses lumped.
- Example: one particle, $m_p = 1$, $N = (0.75, 0.25)$: $M = mat(0.5625, 0.1875; 0.1875, 0.0625)$, lumped $(0.75, 0.25)$. The determinant is 0: one particle cannot fix two node velocities.
  In MPM the consistent matrix is singular whenever there are too few particles, and it changes every step.
- Lumped: no system to solve, momentum is still conserved, but moving velocity to the grid and back smooths it. That is part of why PIC loses energy.

*S10.5.* The node number inside the double loop of `node_numbers` in `mpm_shape.f90`.

#confusion (user, 2026-12-26) What is the `node` array for? Are we generating a connectivity array for the entire grid?
- No. It is a small list for one particle, recalculated for each particle each step and then overwritten. `node(a)` says which entry of the grid arrays `shp(a)` goes to.
- In 1D the nodes a particle feels are consecutive, so `n_id` alone was enough: `grid_mass(n_id:n_id_right)`. In 2D, with the grid stored as one long list, they are not: 8, 9, then 13, 14. The jump is one row.
- A finite element connectivity array holds the same kind of information, stored for every element, because an unstructured mesh has no formula for it.

*Question* (user, 2026-12-26). Why do we need `i_first` and `j_first`? Will they be used to order the ghost nodes?
- They say where the particle is on the grid: column and row of the bottom left node it feels. They are the `n_id` of the 1D shape functions, once in $x$ and once in $y$. The loop's `i` and `j` only count 1 to `n` within the particle's own nodes.
- They do not order the ghosts, but they can point at one: quadratic, $x = 0.25$, $h = 1$ gives `i_first = 0`.
- #insight The numbering of S10.4 has no room for ghosts. With 5 nodes in a row, column 0 of row 2 gets number $1 times 5 + 0 = 5$, which is the right end of row 1. No error, just mass at the wrong wall.
- #proposed Count the ghosts as ordinary columns and rows: the caller passes `i_first + N_GHOST`, `j_first + N_GHOST` and `n_row = nn_x + 2*N_GHOST`. `node_numbers` itself does not change. The $5 times 4$ grid becomes $7 times 6 = 42$ entries, and the ghost above becomes $2 times 7 + 1 = 15$.

*S10.5, answer given, correct* (user): `node(a) = (j_first + j - 2) * n_row + i_first + (i - 1)`.

*Review.* Nothing to change. The grid row is `j_first + j - 1`, and the full rows below it are one fewer, hence the $-2$. All 86 tests pass with both compilers.

=== Ghost nodes: one rule for 1D and 2D (2026-12-26)

*Concern* (user). Adding `N_GHOST` in every future function is confusing and easy to forget. The grid should know its total number of nodes and its ghosts.
- #decided (user) Whatever the rule is, it is the same in 1D and 2D.
- #proposed Replaces the shift by the caller, above. `x0` is the outermost node, ghost included: one spacing `h` before the wall for quadratic. Ghosts are then ordinary nodes numbered from 1, and the shape functions return the right number without a shift. The grid type holds the total number of nodes, the positions of the walls, and a list of ghost and mirror node pairs.
- *Question* (user). Does this remove the need to start the grid arrays at zero in the subroutines? _Yes._ They run from 1 to the total number of nodes. It also removes a trap: a dummy argument `mass(:)` always starts at 1, so today forgetting the bounds shifts every node by one without an error.
- #proposed No ghosts for linear shape functions, which never need them. The `min` in `linear_shape_functions` then still puts a particle on the last wall in the last real cell.

*Done* (2026-12-26, by Claude; the user agreed to the idea and did not need to write it). Both proposals above are now #decided and in the 1D code. `fold_ghosts` and `mirror_ghosts` loop over the lists of ghost, wall and mirror nodes, so they hold no row or column arithmetic.

*Names* (user, 2026-12-26). #decided `i_first` and `j_first` are now `n_id_x` and `n_id_y`, and `dshp_x`, `dshp_y` are now `dshp_by_dx`, `dshp_by_dy`, with $z$ the same way later. The entries above keep the old names.

=== `is_inside` in 2D, and what `x0` means (2026-12-26)

*Question* (user). How should `is_inside` work beyond 1D? A wrapper, with a version per dimension below it?
- #decided (user, done) No wrapper: make the function `elemental`. It then checks one direction, and `all(is_inside(x(:, p_i), x_min, x_max))` checks 1, 2 or 3. Tried in a small program with both compilers.
- A wrapper (generic `interface`) is right when the calculation differs per dimension. The compiler picks by rank, and a point in 2D and one in 3D are both rank 1, so it could not tell those two apart anyway.

#confusion (user) Why does `create_grid` take `x_min`? Is `x0` not the origin, so the start of the domain?
- `x_min` is the start of the domain, the wall. `x0` is the position of node 1. They were the same until the ghosts were numbered from 1; for quadratic `x0` is now `x_min - h`.
- #decided (user, done) `x0` is renamed to `x_node_1` in all the code, since `x0` reads as the origin. Older entries keep `x0`.

=== S10.6 Particle to grid in 2D

Set up (2026-12-26, by Claude): `grid_2d_t` and its `create_grid` in `mpm_model_2d.f90`, with tests.

*Task.* Fill in the particle loop of `particles_to_grid_2d` in `mpm_transfer.f90`: the 1D shape functions once per direction, combine them, get the node numbers, then add the particle's share to each node. The tests are in `test_transfer_2d.f90`: the particle of S10.4 by hand, conservation, the centre of mass, and the sum of each column against the 1D version.

*Answer given, correct* (user, in words; Claude typed it): call the shape functions twice, with the $x$ and the $y$ values, combine them, get the node numbers, then update mass and momentum at `node(a)`. All 95 tests pass with both compilers.

*Question* (user). Does `grid_mass(node(:))` update all the nodes at once? _Yes, it is a vector subscript_, but with `node(1:n_shp**2)`: the unused entries are 0. It needs every node to appear once, which holds for one particle. With a node twice, gfortran added both and LFortran only one (small test).

*Idea* (user). Turn the loop into `do concurrent`.
- The loop over nodes: safe, since they are all different, but there are only 4 or 9.
- #confusion The loop over particles: not as it stands. Particles share nodes, so two threads add to the same entry and one is lost. Tested by adding 20 million ones to 4 entries: LFortran with threads kept about half. gfortran was right only because it uses one thread.
- `do concurrent (...) reduce(+:grid_mass, grid_mom)` gives each thread its own copy and adds them up at the end. The same test was then right in both compilers.
- #proposed Leave P2G serial until the 2D code works, then measure `reduce`. Grid to particles has no such problem: each particle writes only to itself.

=== S10.7 Internal force in 2D

*Task.* The particle of S10.2: node 1 has $partial N \/ partial x = -0.5$ and $partial N \/ partial y = -0.75$. Volume 1, stresses $sigma_(11) = 10$, $sigma_(22) = -20$, $sigma_(12) = 4$.
+ In 1D, $f_i = -V sigma_(11) partial N_i \/ partial x$. In 2D the force has an $x$ and a $y$ component. Write both. Which of the six stresses appear?
+ The force on node 1, in numbers.
+ What do the forces on the four nodes add up to, and why, without calculating all of them?

#decided (2026-12-26, user) *2D means plane strain.* Nothing strains in $z$: $epsilon_(33) = epsilon_(13) = epsilon_(23) = 0$. The shears on the $z$ face, $sigma_(13)$ and $sigma_(23)$, are zero, and $sigma_(33)$ takes whatever value keeps $epsilon_(33)$ at zero.
- In the code: `update_strain` leaves components 33, 13 and 23 of `deps` at zero and the soil model returns $sigma_(33)$. Nothing sets it by hand. The same as the 1D column, where $sigma_(22)$ and $sigma_(33)$ came out as $K_0 sigma_(11)$.
- It is the total $epsilon_(33)$ that is zero. Once the soil yields, the elastic and plastic parts can each be non-zero and cancel, so $sigma_(33) = nu (sigma_(11) + sigma_(22))$ only holds while elastic (from zero stress).
- Volumes and masses are per metre in $z$.
- $sigma_(13) = sigma_(23) = 0$ needs a material that does not couple those shears to the in-plane strains, such as an isotropic one, and a start without them.

*S10.7, answer given, part 1 for $x$, correct* (user): $f_x = -V (partial N \/ partial x sigma_(11) + partial N \/ partial y sigma_(12))$, with $sigma_(12) = sigma_(21)$. Still open: $f_y$, the numbers and the sum.

*S10.7, answer given, the rest* (user): $f_y$ is "the same idea": the normal stress sits on the $y$ face, so it gets the $y$ derivative, and the shear on the $x$ face gets the $x$ derivative. _Correct:_ $f_y = -V (partial N \/ partial x sigma_(12) + partial N \/ partial y sigma_(22))$. The user skipped the numbers.

"$sigma_(33)$ doesn't get mapped, since it'll be constant and updated in the stress integration." _Right that it is not mapped. The reason is different:_ it is not constant, it changes with every strain increment. It gives no force because it only pushes in $z$, and $partial N \/ partial z = 0$: the pushes on the two $z$ faces cancel.

*Review.*
- Forces on nodes 1 to 4: $f_x = 8, -4, 2, -6$ and $f_y = -13, -7, 17, 3$. The squeezed particle pushes the two nodes below it down and the two above it up.
- They add up to zero in each direction, because the gradients do (S10.2): stress inside the body cannot push the body as a whole.
- In the code: `internal_force_2d` and `external_force_2d` in `mpm_force.f90` (typed by Claude). The four shape function calls are now one helper, `shape_functions_2d`, also used by P2G. All 99 tests pass with both compilers.
- #insight A strong test: the sum of nodal force times node position equals $-sum_p V_p sigma_p$, component by component. It fails if a stress is paired with the wrong gradient.

=== S10.8 Grid update and walls in 2D (2026-12-27, typed by Claude)

#decided (user) Two kinds of wall, chosen for each side: _fixed_ (nothing moves, as if glued) and _roller_ (nothing goes through, but the soil slides along without friction). A side without a wall is open. For a penetrometer model: rollers on the sides, a fixed base.
- `is_fixed(2, nn)` has one flag per direction at each node, set with `call set_wall(grid, "left", "roller")`.
- `update_grid` is the 1D one, direction by direction: a node on a roller is held in the normal direction and free in the other.
- *Ghosts of a roller.* The normal component is opposite to the mirror node's, as in 1D. The component along the wall is the _same_, so the soil slides. Mass always adds up.
- *Corners* need no special case: the left and right ghosts are done first, for every row, ghost rows included, then the bottom and top ones. A corner ghost goes through both.
- #insight A frictionless wall is a plane of symmetry. The main test uses this: soil in a quarter of the domain with two rollers against the full problem with the soil mirrored and no walls. Every shared node, ghosts included, must have the same velocity. In a mirror the shear stress changes sign, the normal stresses do not.

=== S10.9 Grid to particles in 2D (2026-12-27)

*Task.* The strain increments $Delta epsilon_(22)$ and $Delta epsilon_(12)$ in 2D, and the volume update.

*Answer given, correct* (user): $Delta epsilon_(i j) = 1/2 (v_(i,j) + v_(j,i))$ (times $Delta t$), with the shear doubled, so without the $1/2$: "engineering strain is the work conjugate of the stress assumption we're using". The volume update was not answered.

*Review.*
- $Delta epsilon_(22) = Delta t sum_i partial N_i \/ partial y v_y$ and $Delta gamma_(12) = Delta t sum_i (partial N_i \/ partial y v_x + partial N_i \/ partial x v_y)$. Components 33, 13 and 23 are zero (plane strain).
- Volume: $V (1 + Delta epsilon_(11) + Delta epsilon_(22))$. Shear does not change it.
- #decided (user) *Engineering shear strain*, $gamma_(12) = 2 epsilon_(12)$. All the models in critical-soil-models expect it.
- Why it is the conjugate: the work is $sigma_(i j) Delta epsilon_(i j)$ over all nine components, and the shear appears twice, as 12 and 21. With six stored components the 2 goes into the strain.
- #insight A test of exactly this: for any node velocities, $Delta t sum_i bold(f)_i dot bold(v)_i = -sum_p V_p sigma_p dot Delta epsilon_p$. It holds to rounding, and fails with half the shear. It ties the internal force and the strain together, whatever the velocities.
- In the code (typed by Claude): 2D versions of all five routines in `mpm_g2p.f90`, under the same names. 109 tests pass with both compilers.
- #superseded (done 2026-12-27, see S10.13) *Large rotation.* A small rotation gives no strain, but the stress must turn with the soil, and nothing does that yet. It needs an objective stress rate, such as Jaumann's, before any problem in which the soil rotates much.

=== S10.10 The 2D time step, and two checks (2026-12-27, typed by Claude)

`particles_2d_t`, `create_particles` for a rectangle and `step_motion` in `mpm_model_2d.f90`, with the same names and the same order of steps as in 1D.

*Thrown block* (`example/gravity/thrown_block.f90`): thrown sideways and up, quadratic, 1.1 s. $x$ is right to $10^(-13)$ m, and $y$ is $g t Delta t \/ 2 = 15.4$ mm too low, as expected from the time stepping.

*Soil strip* (`example/gravity/soil_strip.f90`): the 10 m column as a strip 4 cells wide between two rollers, gravity switched on at once, 3 periods. Every particle against the 1D particle at its height: stress within $2 times 10^(-12)$ kPa, displacement within $2 times 10^(-15)$ m, no sideways motion. So the 2D code reduces to the 1D one.

#insight *The cutoff for empty nodes matters.* The thrown block should not strain at all, but strained by $4 times 10^(-7)$. The cause is `min_mass = 1e-10`: with quadratic functions a particle can barely touch a node, with a tiny mass but a gradient that is not as tiny, and the cutoff sets that node's velocity to zero. With a cutoff of $10^(-6)$ the strain was $1.5 times 10^(-3)$; with $10^(-30)$ it was rounding.
- #todo The cutoff is an absolute mass, so its effect depends on the units and the particle size. Make it relative to the particle mass?

#decided (2026-12-27, user) *Tests run with LFortran only*, no longer with gfortran as well. LFortran also runs `do concurrent` on threads, gfortran 15.2 does not. What we give up: gfortran checks that everything called inside `do concurrent` is `pure`, which LFortran accepts silently.

=== S10.11 More 2D examples (2026-12-27, asked for by the user, typed by Claude)

*Cantilever* (`example/elastic_bar/cantilever.f90`): 8 m by 1 m, held at the left, gravity switched on at once. Tests bending and shear.
- Largest deflection of the tip 232.1 mm. Thin beam theory gives 228.9, and about 232.7 with shear added.
- The largest deflection comes at 0.281 s with 4 cells in the height, 0.277 with 8, 0.276 with 16 (thin beam: 0.267). It converges; the rest is the difference between a thick and a thin beam.
- The stress at the wall keeps growing with finer cells (6300, 7100, 8000 kPa): the outermost particles get closer to the surface, and the corner at a fixed wall is a stress concentration.

*Soil strip*, now also with Mohr--Coulomb ($nu = 0.2$, first swing down): yields as in 1D, stress within $5 times 10^(-10)$ kPa, sideways to vertical stress 0.335 at the base ($K_a = 0.333$).

*Soil collapse* (`example/soil_models/soil_collapse.f90`): half of a block 4 m wide and 2 m high, $phi = 30 degree$, $c = 0.5$ kPa, loses its side support. It slides out from 2.0 m to 4.4 m and stops within 2 s, over a core that does not move.
- #insight At first 5% of the stress updates failed, nearly all of them at almost no pressure: soil that is pulled apart. Now a failed particle below 0.5 kPa is given zero stress, as if it came loose (2.2% of the updates). Another 0.2% fail at higher pressure and keep their old stress. This is only in the example, not in the library.
- Not validated. The stress does not rotate with the soil yet, there is no tension cut-off, and the result was not compared with an experiment or a finer grid.

=== S10.12 GIFs, and which compiler is fastest (2026-12-27)

The four 2D examples now write a GIF as well. In `soil_strip` the movement is drawn 10 times larger.

*Question* (user). LFortran, gfortran, flang or ifx: which is fastest? Release builds of everything; soil collapse, 2637 steps, 1600 particles; middle of three runs, on a laptop with 14 threads.

#table(columns: 6,
  [], [*Clean build*], [*1 thread*], [*4 threads*], [*14 threads*], [*Cantilever, 1 thread*],
  [LFortran 0.71, default], [140 s], [12.9 s], [7.2 s], [5.9 s], [1.1 s],
  [LFortran, `--separate-compilation`], [55 s], [22.4 s], [12.0 s], [8.4 s], [1.4 s],
  [gfortran 15.2], [31 s], [21.2 s], [20.7 s], [18.4 s (one run)], [1.6 s],
  [flang 23.1, `-O3`], [34 s], [21.4 s], [12.3 s], [9.6 s], [1.9 s],
  [ifx 2026.3, `-O3`], [19 s], [19.6 s], [11.2 s], [8.5 s], [1.3 s],
)

- All five give the same result to the printed digits, apart from 1 to 3 failed stress updates in 92 000.
- #insight By default LFortran leaves the compiling to the link step, and does the whole library again for every program: 11 programs, a minute each. That gives the fastest programs and the slowest build. After changing one example, a rebuild with `--separate-compilation` takes 1.3 s (gfortran 1.5 s).
- #proposed `pixi run example` uses `--separate-compilation`; `pixi run example-fast` does not.
- gfortran runs `do concurrent` on one thread, so more threads do not help it. The small cantilever (512 particles) gets slower with more threads in flang and ifx.
- fpm passes no optimisation flags to flang: give `-O3` yourself, or it is about 17 times slower. flang also needs `--target=x86_64-unknown-linux-gnu`, `-fdo-concurrent-to-openmp=host` for threads, and the path to its runtime library.
- flang and ifx have their own pixi environments (`-e flang`, `-e ifx`), and there are no tasks for them yet. The tests have not been run with them.

=== S10.13 Stress rotation (started 2026-12-27)

*Question.* A particle carries $sigma_11 = -10$ and $sigma_22 = -20$. The soil turns by 90° without straining. What are the two stresses afterwards, and what does the code give?

*Answer given* (user). They switch: the new $sigma_11$ is the old $sigma_22$. The body has not deformed any more, so only the direction rotates.

*Review.* Correct: $-20$ and $-10$. The code keeps $-10$ and $-20$: turning gives no strain increment, so the soil model has nothing to do and the stress stays as it was.

*Next* (open). For a small turn $dif omega$ per step (positive anticlockwise), $bold(sigma)^"new" = bold(R) bold(sigma) bold(R)^T$ with $bold(R) = mat(1, -dif omega; dif omega, 1)$. Multiply out, drop $dif omega^2$: what are the changes of $sigma_11$, $sigma_22$ and $sigma_12$? And how does $dif omega$ follow from the velocity gradients?

*Answer given* (user), for $dif omega$: the anti-symmetric part. The strain formula with the plus changed to a minus.

*Review.* Correct; it is called the spin (or vorticity) tensor. The order sets the sign: $dif omega = 1/2 (partial v_y \/ partial x - partial v_x \/ partial y) dif t$ is positive anticlockwise. A block spinning at rate $w$ gives $1/2 (w + w) dif t = w dif t$. The stress change is still open.

*Answer given* (user), for the stress: $sigma_11^"new" = sigma_11 - 2 dif omega sigma_12$ and $sigma_22^"new" = sigma_22 + 2 dif omega sigma_12$.

*Review.* Both correct. The third is $sigma_12^"new" = sigma_12 + dif omega (sigma_11 - sigma_22)$. Together: the Jaumann rate.

*In the code* (typed by Claude). `update_strain` also returns the angle `domega`, and `step_motion` turns the old stress with `rotate_stress` before the soil model adds the new increment.
- #insight `rotate_stress` uses cos and sin instead of the small angle formula. After 90° in 1000 steps the small angle formula gives $-20.025$ and $-9.975$, the exact one $-20$ and $-10$. The error adds up, because dropping $dif omega^2$ makes the stress a little larger every step.
- Tests: the user's 90° example, 45° on the way, and one `step_motion` on a spinning block. They fail with the sign of the angle wrong; the last one fails if the call is left out. All 115 tests pass with LFortran.
- Effect: the front of the soil collapse ends at 4.52 m instead of 4.41 m. The cantilever turns little and hardly changes. The strip and the thrown block do not turn and stay the same.
- #todo In the collapse, stress updates that fail at more than 0.5 kPa went from 0.22 % to 0.42 % of all. Not looked into.
- Not turned: the total strain `eps`, and any direction-dependent state inside a soil model. Mohr--Coulomb here has none.

*Moved to csm-tensors* (user, 2026-12-27). `rotate_stress` has to work in 3D too, follow the csm conventions, and the formulas for tensors in the plane belong in csm-tensors.
- csm-tensors has two new modules. `mod_stress_plane`: `calc_mean_stress_2d`, `calc_half_diff_stress_2d`, `calc_max_shear_2d`. `mod_tensor_rotation`: `calc_rotation_matrix`, `calc_rotated_stress` (3D), `calc_rotated_stress_2d`.
- The mean in the plane, $(sigma_11 + sigma_22)\/2$, is not $p$: it leaves out $sigma_33$. In plane strain, use `calc_p_inv` for $p$.
- In fortMPM `rotate_stress` is only the loop over the particles. One angle per particle picks 2D, three angles (about x, y and z) pick 3D.
- Checked: 2D and 3D agree for random stresses and angles, $p$ and $q$ do not change, and 120° about the diagonal takes x to y, y to z and z to x. The examples give the same numbers as before the move.
- fortMPM uses the folder `../csm-tensors`, instead of the older commit that critical-soil-models asks for.

=== S10.14 Plotting library, printing, and ifx as the default (2026-12-27)

- #decided (user) *ifx in release mode* for the examples and the tests: `pixi run test`, `pixi run example NAME`. It balances build time and speed best for now. LFortran may come back when the models get larger (`example-lfortran-fast`). Release mode does not check array bounds, so `pixi run test-debug` runs the same tests with ifx's checks.
- #decided (user) *Plots, analysis and printing are part of fortMPM for now*, so that examples do not write them again. `mpm_analysis.f90` (energies, centre of mass, pictures for a GIF, CSV), `mpm_plot.f90` (`plot_history`, `plot_energy`, `draw_particles`, `animate_particles`), `mpm_print.f90` (`print_heading`, `print_result`, `print_columns`, `print_row`). The numerical modules do not use them.
- `update_stress_elastic` is gone (user). The bars use the elastic model of critical-soil-models with $nu = 0$ and $G = E\/2$. The two bar CSVs are the same to every printed digit.
- #decided (user) *Tension cut-off waits* for a separate sprint on the soil models.

*Debug builds* (user's question). The same source and laptop as the table in S10.12; one run each, stopped at 60 s.

#table(columns: 5,
  [], [*Clean build*], [*Cantilever, 1 thread*], [*Collapse, 1 thread*], [*Collapse, 14 threads*],
  [gfortran], [10 s], [5.9 s], [49 s], [49 s],
  [LFortran], [13 s], [16.4 s], [> 60 s], [43 s],
  [LFortran, `--separate-compilation`], [7 s], [16.1 s], [> 60 s], [45 s],
  [flang, `-O0`], [20 s], [31.7 s], [> 60 s], [> 60 s],
  [ifx, `-check all`], [7 s], [10.2 s], [> 60 s], [not measured],
)

- The checks differ, so this is not an even race: gfortran checks array bounds, ifx much more, flang nothing.
- #insight ifx's debug build warns, with a call stack, each time it copies an array for a call. In the collapse that filled a log of 107 MB. Use it for the tests, not for long runs.

=== S10.15 A window for the cantilever (2026-12-27)

- #decided (user) *qt-fortran* (Jacob Williams) for windows. It is at an early stage, so it is pinned to one commit. `pixi run gui` starts the window; `pixi run test-gui` checks its model.
- It is a separate project in `gui/`, so fortMPM does not need Qt. `gui/src/cantilever_model.f90` is the model with run-time numbers, `gui/app/cantilever_gui.f90` the window: cells in the height, particles per cell side, shape functions, Young's modulus and speed. A change of any but the speed starts again.
- Checks: with the example's numbers the largest tip deflection is the example's, 232.121 mm, also after a restart. All 96 meshes the window offers run for five steps.
- #decided (user) *Windows are compiled with LFortran*, in its fastest mode, so that they respond quickly: `pixi run gui`, with `--fast --fast-math` and no array checks. qt-fortran compiles with it too. Same tip deflection, 232.121 mm. The clean build took 74 s. The model check, three runs each: 1.6 to 1.9 s with LFortran, 1.7 to 2.1 s with ifx, so no clear difference.

*Question (user):* why the thin beam formula, and what does it mean?

- It is the known answer to check MPM against. Thin: much longer than high, so the beam only bends. Cross-sections stay flat and at a right angle to the centre line, and shear is ignored.
- $rho H (partial^2 w)/(partial t^2) + E I (partial^4 w)/(partial x^4) = rho g H$, with $E I = E H^3 \/ (12 (1 - nu^2))$ in plane strain. Solved with the first three vibration shapes.
- At rest $rho g H L^4 \/ (8 E I) = 113$ mm. Gravity comes on at once, so the beam swings to about twice that, 229 mm.
- #insight MPM gives 232.1 mm. Our beam is 8 to 1, so it also shears: with shear added the formula gives about 232.7 mm. Most of the difference is the formula's simplification.
- #question (open) What happens to the deflection at rest if $H$ is doubled?

=== S10.16 ParaView, result files and restarts (2026-12-27)

*Questions (user):* What use is ParaView now? When do we start with restarts and writing files? HDF5?

- *ParaView:* not needed for the present 2D examples; our plots and the window do that. It becomes useful when a run is saved: look at any variable afterwards without running again, and later 3D.
- #proposed *When:* after the axisymmetric geometry, before contact and the PFFP. The examples take seconds, so a restart saves nothing yet. Result files first, restarts second.
- #proposed *HDF5 for both.* Results in the VTKHDF layout, which is HDF5 that ParaView reads. Restarts in our own plain layout: time, step, grid settings, particles, and the state of the soil models, in full precision.
- #proposed *Test of a restart:* a run stopped halfway and continued must give the same numbers as one that never stopped.
- #todo Not tested: the installed ParaView is 5.11, probably too old for VTKHDF with time steps; and HDF5's Fortran modules only work with the compiler that built them, so with ifx we may have to call its C interface.

=== S10.17 Two disks that collide (2026-12-27)

- *Request (user):* two spheres in contact with MPM's built-in contact, as Sulsky did. `example/contact/two_disks.f90`: $E = 1$ kPa, $nu = 0.3$, $rho = 1$ t/m³, radius 0.2 m, speeds $plus.minus (0.1, 0.1)$ m/s, 20 cells per metre. The setup is taken from later papers that repeat it, not checked in Sulsky et al. (1994). In plane strain the disks are long cylinders. Real spheres that meet head on need axisymmetry.
- New: `create_particles` from any set of points, and `disk_points`. GIFs now have the same scale in x and y.
- *Built-in contact:* a node has one velocity, so particles near the same node move together. No algorithm is needed, but bodies touch before their surfaces meet, and cannot slide freely.

#table(columns: 5,
  [*Cell size (m)*], [*First stress (s)*], [*Gap then (cells)*], [*Speed kept*], [*Energy left*],
  [0.05], [1.05], [3.1], [0.903], [98.7 %],
  [0.025], [1.35], [2.7], [0.926], [99.6 %],
  [0.0125], [1.46], [3.0], [0.925], [100.7 %],
)

- The surfaces should meet at 1.586 s. #insight The gap is about three cells on every grid, so it shrinks with the cells but does not go away. For the PFFP this is why contact at the real surface is planned.
- The total momentum is zero to rounding. The speed that is not kept is in the vibration of the disks.
- #question (open) On the coarse grid the total energy drops by about 9 % while they touch and comes back afterwards; on the finest it ends 0.7 % too high. Not explained.

*Exact solutions:* none that is simple for two disks. For two *spheres*, Hertz's theory (slow, elastic, small contact). For two equal *bars* that meet end to end, the wave equation: they touch for $2 L \/ c$ with stress $rho c v$, where each has speed $v$, and separate with their speeds swapped. #proposed The bars as a 1D test of contact, and Hertz once axisymmetry works.

=== S10.18 Bouncy castle, films in the browser, and balls that break up (2026-12-27)

- *Requests (user):* fixed walls and a longer run for the two disks; ten balls in a larger box for 15 s; the energy graph next to the particles; a film that can be zoomed.
- `film_particles` writes one web page: double click it to play. A first version was an animated SVG, which image viewers show as an empty box because they do not run its script. fplotlib itself can only animate GIF and PNG. GIFs stay for the short examples.
- New: `elastic_energy`. The two disks now run for 24 s between fixed walls. In S10.17 the walls were open; the first bounce is the same.
- *First version of the ten balls:* $E = 800$ kPa with gravity. They came apart like a gas.
- #confusion Claude blamed gravity. The user did not believe it, rightly. One ball, 0.3 m radius:

#table(columns: 4,
  [*Test*], [*E (kPa)*], [*Impact (m/s)*], [*Furthest particle, third bounce*],
  [free fall, before contact], [800], [none], [0.99 radii, no strain],
  [dropped, gravity], [800], [7.4], [3.8 radii],
  [thrown, no gravity], [800], [7.4], [9.8 radii],
  [dropped, gravity], [80 000], [7.4], [1.00 radii],
)

- #insight What counts is the impact speed over the wave speed, $v \/ c$: 0.22 for the soft ball, 0.02 for the stiff one. A grid twice as fine did not help. Suspected, not tested apart: the linear elastic model does not stiffen when squeezed, and FLIP keeps the noise of each impact.
- A PIC/FLIP mix is no way out: PIC acts every step, and there are tens of thousands. With 0.01 % PIC, 39 % of the energy was left after 15 s ($E = 800$ kPa, no gravity).
- *Now:* $E = 2500$ kPa, no gravity. After 15 s 99 % of the energy is left and the furthest particle is at 1.29 radii, but the balls have slowed from 1.9 to 0.15 m/s. #insight A constant total energy does not show that a run is right: the motion went into vibration and noise.
- #proposed *APIC next*, before axisymmetry: each particle also carries how the velocity varies around it. Test: the soft ball at 7.4 m/s, and the speed the ten balls keep. If balls are still crushed: a neo-Hookean model.
- #question (open) If all particles of a ball have the same velocity, what is $B$ in APIC?

=== S10.19 `reduce` with `do concurrent` (2026-12-27)

- *Question (user):* can the last serial loops run in parallel with `reduce`? They are P2G, internal force and external force: particles share nodes, so two threads could add to the same entry. `reduce(+:mass, mom)` gives every thread its own grid and adds them up at the end.
- It works in ifx 2026.3 and in our LFortran, and agrees with the serial loop to rounding (largest difference $1.3 dot 10^(-15)$).
- Also tried: the three loops merged into one, so that the shape functions are computed once instead of three times.
- Tried on a scratch copy, quadratic, plane strain, 102 400 particles, laptop with 12 cores. Best times in ms for P2G and both forces together:

#table(columns: 5,
  [], [*Now, three serial loops*], [*Merged, serial*], [*Merged, `reduce`, 4 threads*], [*Merged, `reduce`, 8 threads*],
  [ifx], [9.8], [4.2], [2.6], [2.0],
  [LFortran], [6.1], [3.2], [2.2], [1.9],
)

- #insight Merging the loops helps as much as the threads. With 14 threads `reduce` was slower than with 8.
- At 8 threads with ifx the serial loops are 66 % of a step, at 1 thread 39 %.
- The slowest of the others is the particle velocity (PIC and FLIP are computed in separate loops): 9.9 ms with ifx and 29 ms with LFortran on one thread.
- Strips of the grid that share no nodes, in two passes, need no copies: 1.6 ms with ifx on 14 threads and the best for 490 000 particles, but no faster than one thread in LFortran. Not looked into.
- #proposed Merge the loops. Left for the review of the kernels (user).

*In the library (user's choice): the loops stay separate, each with `reduce`.* Also in 1D, since the rules are the same, and the check that no particle is outside the grid and `elastic_energy` run in parallel. The ghost node loops stay serial: at a corner one entry uses the result of an earlier one.

Best time of a whole step, ifx, elastic, MUSL, in ms:

#table(columns: 6,
  [*Particles*], [*1 thread, before*], [*1 thread, now*], [*8 threads, before*], [*8 threads, now*], [*Gain at 8*],
  [4 624], [1.74], [1.74], [1.17], [0.70], [1.7 x],
  [40 000], [15.6], [15.8], [8.6], [5.3], [1.6 x],
  [490 000], [195], [190], [111], [68], [1.6 x],
  [3 240 000], [], [], [752], [460], [1.6 x],
)

- 8 threads are faster than 14 on this laptop.
- Small models got slower, because starting the threads costs more than the work: the cantilever (512 particles) 2.4 to 2.8 s, the vibrating bar 0.3 to 0.4 s. The soil collapse gained 4 %.
- #insight ifx puts each thread's grid on the stack. With the usual limit of 8 MB a program crashes between 130 000 and 260 000 nodes. The pixi tasks now lift the limit (`scripts/fpm.sh`). ifx's `-heap-arrays` did not help and made steps about a third slower.

=== S10.20 Profiles, a task per example, and pictures per second (2026-12-27)

*Can each example have its own compiler flags in fpm (user)?* No. fpm 0.14.0, the latest, refuses `flags` in `[[example]]` (tried). Flags apply to the whole build, the library included, where the time is spent. It does have features (named groups of flags) and profiles (groups of features).

- #decided Profiles in `fpm.toml` set the flags, so that all users compile the same way (user): `debug`, `release`, `native` and `quick`. pixi chooses the compiler, the profile and the threads. A profile of our own does not include fpm's flags, so all are listed.
- ifx's `release` now has `-O3`. Step times were 0 to 10 % shorter. `native` adds `-xHost`: another 5 to 20 % on most sizes, but the program may not run on other processors.
- #decided A pixi task per example (user), with the fastest of 1, 4 and 8 threads.

#table(columns: 4,
  [*Example, ms*], [*1 thread*], [*4 threads*], [*8 threads*],
  [`cantilever`], [1851], [2301], [2616],
  [`soil_column_mc`], [194], [599], [922],
  [`soil_strip`], [1555], [1721], [1722],
  [`vibrating_bar`], [114], [297], [368],
  [`soil_collapse`], [22009], [12320], [9782],
  [`two_disks`], [15509], [11110], [9736],
)

One run each, plots included. The other small ones also were fastest on one thread. `bouncy_castle` took 50 s on 8 threads and was stopped after 40 s on one, so its comparison is missing.

- #decided Films show at most 60 pictures per second (user). They never held every time step: a GIF has 60 pictures in all, the bouncy castle 25 per second. Now `film_particles` leaves out pictures above the limit, and a GIF cannot play faster than it.

=== S10.21 Hash maps, Taichi, and speed next to CB-Geo (2026-12-27, questions of the user)

- *Why a hash map in CB-Geo?* Its particles, nodes and cells are separate objects behind pointers, with a number as their name. The map finds an object by number, also when numbers are missing: particles move between MPI ranks, and meshes may be unstructured (read in its source: `map.h`, `mesh.h`; the reasons are our reading). Loops go over a list of pointers, not the map. The values of soil models are in a map too, by name. fortMPM's node numbers follow from the position, so it needs no map.
- *Taichi style types?* #proposed Not now. Taichi separates the formulas from the layout in memory. fortMPM already has an array per quantity, which suits CPUs and GPUs. Sorting particles by cell comes first; blocks of grid only if a large, mostly empty domain needs them.
- *Speed, order of magnitude only.* CB-Geo: 900 000 particles, 3D, Mohr-Coulomb, 128 threads, a bit over 63 s for 1000 steps (from "more than 7 times" 9 s in the JAX-MPM paper, arXiv 2507.04192), so about 14 million particle steps per second, 0.1 million per thread. fortMPM: 490 000 particles, 2D, elastic, 8 threads: 7.4 million, 0.9 million per thread. 3D and Mohr-Coulomb cost several times more, so per thread the two are probably within a few times of each other. Not run by us.

=== S11.1 Axisymmetry in 2D: setup, stubs and tests (2026-12-29)

- #decided Direction 1 is $r > 0$, direction 2 is $z$, direction 3 is hoop $theta$. Full $2 pi r_p$ ring volumes so total mass, energy and reaction forces match 3D directly. `particles_2d_t%geometry` (`GEOM_PLANE_STRAIN` or `GEOM_AXISYMMETRIC`) selects `internal_force_axisymmetric` and `update_strain_axisymmetric` inside `step_motion_2d`; every other 2D kernel is reused unchanged.
- *Stubs left for the user to implement:*
  + `create_particles_axisymmetric_at_points` in `src/mpm_model_2d.f90` (ring volume $2 pi r_p A_p$ and mass $rho V_p$);
  + `internal_force_axisymmetric` in `src/mpm_force.f90` (extra hoop term $(N_i \/ r_p) sigma_(theta theta)$ in $f_r$);
  + `update_strain_axisymmetric` in `src/mpm_g2p.f90` (hoop strain $Delta epsilon_(theta theta) = Delta t thin v_r \/ r_p$ in `deps(3, p_i)` and volume update $1 + Delta epsilon_(r r) + Delta epsilon_(z z) + Delta epsilon_(theta theta)$).
- #insight Under uniform hydrostatic pressure, $r (N'_i + N_i \/ r) = (r N_i)'$ is linear in $r$ for linear shape functions, so midpoint particles integrate interior nodal forces to zero to machine precision. For quadratic B-splines, the folded ghost basis at the $r = 0$ roller wall leaves an $O(1 \/ "ppc"^2)$ quadrature residual, while the discrete virtual work identity still holds to machine precision for both bases.
- Test suite `test/test_axisymmetric.f90` added (7 tests).
- *Review (2026-12-29):* All three routines implemented cleanly by the user. One bug caught by the hand check: the hoop stress term had initially been added to $f_z$ as well as $f_r$, and was removed once pointed out. The generic `internal_force` and `update_strain` interfaces were removed in favour of explicit `_1d`, `_plane_strain`, and `_axisymmetric` names (dispatched once per step by `particles%geometry` in `step_motion_2d`, avoiding procedure pointers for GPU portability and restarts). All 18 test suites pass with `ifx` (`release` and `debug`) and `gfortran` (`debug`): linear cylindrical column matches 1D to $3.6 times 10^(-15)$ kPa; quadratic B-spline matches to $0.3$ µm in $z$ and ~0.1 kPa (~0.3%) in stress at `ppc = 2`, and the folded-ghost virtual work identity holds to machine precision for both bases.

=== S11.2 Axisymmetric verification examples (`fortMPM-analysis`, 2026-12-29)

Two examples added in `../fortMPM-analysis`:
+ *Thick-walled cylinder (`lame_cylinder`)* against Lamé's exact plane-strain solution ($a = 1$ m, $b = 2$ m, $p_i = 10$ kPa, $E = 10^4$ kPa, $nu = 0.3$, quadratic B-splines, viscous damping $c_"damp" = 25$ s#super[-1] to reach static equilibrium):
  - Radial displacement $L_2$ error: 0.86% ($h = 0.1$ m) #sym.arrow 0.44% ($h = 0.05$ m) #sym.arrow 0.19% ($h = 0.025$ m).
  - Interior hoop stress ($r > a + 2h$): 0.95% #sym.arrow 0.64% #sym.arrow 0.44%. A 2-cell stress wiggle sits at $r = a$ where the surface traction is lumped onto the innermost particle ring.
+ *Two colliding elastic spheres (`two_spheres`)*, revolved half-disks along $r = 0$ ($R = 0.2$ m, $E = 1$ kPa, $nu = 0.3$, $v_0 = plus.minus 0.1$ m/s, Hertz duration 1.55 s):
  - Volume error: 5.47% ($h = 0.05$ m) #sym.arrow 1.48% ($h = 0.025$ m) #sym.arrow 0.50% ($h = 0.0125$ m).
  - Energy kept after bounce: 97.9% #sym.arrow 99.4% #sym.arrow 99.75%; speed kept: 0.935 #sym.arrow 0.985 #sym.arrow 0.991; axial momentum conserved to $10^(-14)$; built-in contact gap stays ~2.3 cells across all three grids (same as `two_disks`).

=== S11.3 Volumetric locking: Cook's membrane in 2D plane strain (`fortMPM-analysis`, 2026-12-29)

Added `example/elastic_bar/cooks_membrane.f90` in `../fortMPM-analysis`: standard trapezoid $(0,0)$--$(48,44)$--$(48,60)$--$(0,44)$, clamped at $x = 0$, $E = 240.565$, $h = 2$, `ppc = 2`, small load $F = 1$ scaled by 100 to isolate pure volumetric locking from geometric stiffening (incompressible plane-strain reference $u_y approx 8.075$ at $nu arrow 0.5$).

#table(
  columns: 7,
  table.header([*$nu$*], [*$u_y$ lin*], [*$u_y$ quad*], [*lin\/ref (%)*], [*quad\/ref (%)*], [*$p_"std"$ lin*], [*$p_"std"$ quad*]),
  [0.300], [8.940], [9.049], [110.7], [112.1], [5.10], [5.11],
  [0.450], [7.869], [7.995], [97.5],  [99.0],  [6.05], [5.91],
  [0.490], [7.325], [7.592], [90.7],  [94.0],  [8.98], [6.73],
  [0.495], [7.125], [7.522], [88.2],  [93.2],  [13.22], [7.58],
  [0.499], [6.427], [7.403], [79.6],  [91.7],  [40.14], [13.74],
)

- #insight Linear MPM locks severely at $nu = 0.499$ (20% too stiff, 8#sym.times pressure standard deviation, heavy red--blue checkerboarding across the membrane). Quadratic B-splines remove most of the interior checkerboarding but still lock ~8% in tip deflection with localized pressure noise at the clamped corner $(0, 44)$ and sloped boundary.
- #todo Re-run `cooks_membrane` once cell-averaged volumetric strain smoothing ($bar(F)$ / B-bar) is added.

=== S11.4 Cubic B-splines (`BASIS_CUBIC`, 2026-12-29)

Implemented `cubic_shape_functions` in `src/mpm_shape.f90` ($C^2$ continuous, 4 nodes in 1D, 16 in 2D, 1 ghost layer, existing `fold_ghosts` / `mirror_ghosts` unchanged) and added `test/test_shape_cubic.f90` plus `BASIS_CUBIC` in `test_g2p_2d` and `test_axisymmetric`. All 19 test suites pass under `ifx` (`release` and `debug`) and `gfortran` (`debug`).

- On the axisymmetric cylindrical column (`ppc = 2`), cubic cuts the quadratic quadrature residual at $r = 0$ in half ($0.156$ µm vs. $0.311$ µm in $z$; $0.030$ vs. $0.055$ kPa in $sigma_(z z)$).
- On Cook's membrane at $nu = 0.499$: $u_y = 7.382$ (vs. $7.403$ quadratic, $6.427$ linear, ref $approx 8.075$) and $p_"std" = 12.21$ (vs. $13.74$ quadratic, $40.14$ linear).
- #insight Moving from linear to quadratic removes almost all interior checkerboarding; moving to cubic smooths the pressure further, but *higher-order B-splines alone do not remove the remaining ~8% volumetric locking* at $nu = 0.499$, because 4 particles per cell still over-constrain $nabla dot bold(v) approx 0$. Volumetric strain smoothing (B-bar) is needed for that.

=== S11.5 Cook's membrane: Q9 SRI FEM reference and $h$ / `ppc` parametric study (`fortMPM-analysis`, 2026-12-29)

Added a built-in locking-free body-fitted Q9 FEM solver with selective reduced integration (SRI: $3 times 3$ Gauss for deviatoric, $2 times 2$ for volumetric; $24 times 24$ Q9 elements, converged to $< 0.05\%$) to `cooks_membrane.f90` and `cooks_membrane_study.f90`, giving an exact small-strain plane-strain reference $u_"ref"(nu)$ for any $nu$ ($9.560$ at $nu = 0.30$, $8.094$ at $nu = 0.495$, $8.054$ at $nu = 0.499$, $8.045$ at $nu = 0.4999$).

Parametric study (`cooks_membrane_study.f90`, 42 runs in 86.8 s with `ifx --profile native` on 8 threads; all values are $u_y \/ u_"ref"(nu)$ in %):

*Grid refinement (`ppc = 2`, 4 MPs/cell):*
#table(
  columns: 8,
  table.header([*$h$ (m)*], [*cells in $x$*], [*lin (0.30)*], [*quad (0.30)*], [*cub (0.30)*], [*lin (0.495)*], [*quad (0.495)*], [*cub (0.495)*]),
  [8], [6],  [76.4], [81.3], [81.9], [58.4], [79.1], [77.7],
  [4], [12], [87.6], [90.4], [88.8], [77.3], [87.7], [86.4],
  [2], [24], [93.5], [94.7], [93.8], [88.0], [92.9], [92.3],
  [1], [48], [96.5], [97.2], [96.8], [93.7], [96.2], [95.8],
)

*Particles per cell ($h = 2$ m, 24 cells in $x$):*
#table(
  columns: 8,
  table.header([*`ppc` (1D)*], [*MPs/cell*], [*lin (0.30)*], [*quad (0.30)*], [*cub (0.30)*], [*lin (0.495)*], [*quad (0.495)*], [*cub (0.495)*]),
  [1], [1],  [92.5], [92.7], [94.2], [90.3], [90.5], [92.3],
  [2], [4],  [93.5], [94.7], [93.8], [88.0], [92.9], [92.3],
  [3], [9],  [94.1], [95.1], [95.3], [88.2], [93.2], [93.8],
  [4], [16], [95.1], [96.2], [96.2], [88.8], [94.3], [94.6],
)

- #insight *First-order $O(h)$ convergence at $nu = 0.30$* for all three bases (halving $h$ halves the error from ~24% #sym.arrow 12% #sym.arrow 6% #sym.arrow 3%): the error is dominated by staircasing the slanted trapezoidal boundary on a Cartesian grid, not by the interior basis order.
- #insight *Volumetric locking on coarse grids:* at $h = 8$ m and $nu = 0.495$, linear drops 18 percentage points relative to its $nu = 0.30$ value (76.4% #sym.arrow 58.4%), whereas quadratic drops only 2.2 points (81.3% #sym.arrow 79.1%).
- #insight *Adding MPs/cell makes linear locking worse:* at $nu = 0.495$, 1 MP/cell acts like reduced integration (90.3%), while going to 4 MPs/cell over-constrains $nabla dot bold(v) = 0$ on each Q1 cell and drops the tip deflection to 88.0%; 9 and 16 MPs/cell barely recover (88.2%, 88.8%). Quadratic and cubic improve monotonically with `ppc` (up to 94.3% and 94.6% at 16 MPs/cell).

=== S11.6 GPU offloading, `(np, ncomp)` layout benchmark, and cell sorting (2026-12-29)

Reviewed AMD ROCm (`amdflang` targeting `gfx1100` / RX 7900 XTX), NVIDIA (`nvfortran` `-stdpar=gpu`, OpenMP target, OpenACC), and Jorge Gálvez Vallejo's `do concurrent` notes (`jorgeg94.github.io/posts/2025.11.21-doconcurrent/`).

- *What changes in `fortMPM` for GPUs:* (1) replace full-grid `reduce(+:grid_mass, grid_mom)` in P2G and `internal_force` with atomics or cell-sorted scatters; (2) wrap the time loop in an explicit device data region (`!$omp target data`) so arrays stay resident on the GPU; (3) mark `critical-soil-models` routines device-callable (`!$omp declare target`); (4) sort particles by grid cell periodically so consecutive threads in a warp/wavefront access nearby grid nodes (random particle order causes uncoalesced grid accesses and atomic contention even if particle arrays are stride-1).
- *CPU overhead of GPU-preferred `(np, ncomp)` layout* (2D plane strain, Quadratic B-splines, MUSL, 8 threads, ms/step):
#table(
  columns: 7,
  table.header([*Case*], [*`np`*], [*`ifx` old*], [*`ifx` new*], [*LFortran old*], [*LFortran new*], [*LFortran gain*]),
  [Elastic 40k],      [40 000],  [5.33],  [4.55],  [10.77], [4.70],  [2.3#sym.times],
  [Mohr-Coulomb 40k], [40 000],  [18.27], [18.19], [18.80], [13.43], [1.4#sym.times],
  [Elastic 490k],     [490 000], [62.13], [65.21], [105.4], [57.5],  [1.8#sym.times],
  [Mohr-Coulomb 490k],[490 000], [79.13], [79.69], [119.6], [72.9],  [1.6#sym.times],
)
- #insight In LFortran `--profile release` (`--fast --fast-math`), the new `(np, ncomp)` kernels are 1.4#sym.times; to 2.3#sym.times faster on 8 threads (and 2.1#sym.times; to 2.4#sym.times faster on 1 thread) and *beat `ifx --profile native` on the 490k runs* (57.5 vs. 65.2 ms elastic, 72.9 vs. 79.7 ms Mohr-Coulomb). The big LFortran win comes from replacing inner-loop 2-element array slices (`vp(:, p_i)`, `deps(:, p_i)`) with scalar accumulators (`vx`, `vy`, `de1`, `de2`, `de4`), which cut `map_to_grid` and `map_to_particles` in half.
- #decided (2026-12-29, user) Switched all 1D and 2D particle and material arrays (`x`, `x_start`, `vel`, `f_ext`, `sig`, `deps`, `eps`, `state`) to `(np, ncomp)` now so future 3D/GPU loops do not need a later rewrite, while keeping `grid_2d_t` arrays as `(2, nn)` so both components of a node stay adjacent in cache during P2G/G2P. All 19 `fortMPM` test suites pass on `ifx` (`release` and `debug`), `gfortran` (`debug`), and `lfortran` (`debug`), and all 16 examples + tests + GUI in `fortMPM-analysis` are updated and verified.

*Particle memory footprint and future 3D/GPU trims (2026-12-30, `wp = 8` B):*
#table(
  columns: 4,
  table.header([*Field*], [*2D (B/p)*], [*3D (B/p)*], [*Role*]),
  [`x`, `vel`, `f_ext`, `m`, `vol`, `sig`], [112], [136], [Core state needed every step],
  [`deps` (`(np, 6)`)],                      [48],  [48],  [Step interface (`map_to_particles` #sym.arrow `update_stress`)],
  [`c_affine` (`(np, 4)` / `(np, 9)`)],      [32],  [72],  [APIC only],
  [`eps` (`(np, 6)`)],                       [48],  [48],  [Diagnostic only (soil models never read it)],
  [`x_start` (`(np, 2)` / `(np, 3)`)],       [16],  [24],  [Post-processing convenience (`x - x_start`)],
  [`domega` (`(np)` / `(np, 3)`)],           [8],   [24],  [Internal scratch between `update_strain` and `rotate_stress`],
  [`mat` (`(np)`, `integer`)],               [4],   [4],   [Setup only (`assign_particles`)],
  [*Total*],                                 [*268*], [*356*], [~26.8 GB (2D) / ~35.6 GB (3D) at 100M particles],
)
- On CPU today, the flat SoA layout has zero cache penalty for unused fields (268 MB at 1M particles), so no refactor yet.
- Future 3D/GPU trims when scaling to 10M--100M particles: (1) allocate `c_affine` lazily (only for `TRANSFER_APIC`); (2) drop `domega` from the particle type (keep it local to `map_to_particles` or rotate stress inline); (3) make `eps` and `x_start` optional; (4) fuse strain + stress rotation + constitutive update (or chunk it) to keep `deps` in registers, cutting core 3D state down to ~136--140 B/particle (~14 GB at 100M, fitting a 24 GB GPU alongside grid and material state).
- *Removing `particles%eps` (2026-12-30):* `eps` is a holdover from the early 1D elastic bar examples and is never read by the solver or any constitutive model (constitutive models consume `deps`, and softening models like MCSS track their own plastic strain inside `materials(m)%state`). Across both repos it is only read in 4 small-strain examples (`large_bar`, `vibrating_bar_wrapped`, `thrown_block`, `free_fall`) and 3 tests (`test_model_1d`, `test_model_2d`, `test_g2p_2d`). Moreover, naive `eps = eps + deps` is never rotated by `rotate_stress`, so it becomes physically inconsistent with `sig` under large rotations. Removing `eps` from `particles_*_t` and `update_strain_*` (saving 48 B/particle and a hot-loop write stream) is clean: any small-strain example that wants cumulative strain can simply maintain its own array with `eps = eps + particles%deps` outside the particle type (and `elastic_energy` already computes strain energy directly from `sig` without `eps`).

=== S11.7 Volumetric locking mitigation: cell-centre $bar(B)$ and cell-averaged smoothing (2026-12-29)

Added `BBAR_NONE`, `BBAR_CELL_CENTRE` (1-pass cell-centre $bar(B)$: `update_strain_plane_strain_bbar`, `update_strain_axisymmetric_bbar`), and `BBAR_CELL_AVERAGE` (2-pass volume-weighted cell average: `apply_bbar_cell_average`) in `src/mpm_bbar.f90` (split out from `src/mpm_g2p.f90` alongside `src/mpm_strain.f90`, sharing the per-particle strain/spin helpers `particle_strain_plane_strain` and `particle_strain_axisymmetric`), dispatched once per step via optional `bbar` on `map_to_particles_2d` (zero branches inside hot loops). Plane strain shifts 2 active normal components (keeping $Delta epsilon_(33) = 0$); axisymmetry shifts all 3 normal components (hoop active). Added 7-test suite `test/test_bbar.f90`; all 20 suites pass on `ifx` (`release`, `debug`), `gfortran` (`debug`), and `lfortran` (`debug`).

Verified on Cook's membrane (`cooks_membrane_bbar.f90`, $h = 2$ m, `ppc = 2`, against $24 times 24$ Q9 SRI FEM ref):

#table(
  columns: 7,
  table.header([*Basis*], [*`BBAR_NONE` (0.30 #sym.arrow 0.499)*], [*`BBAR_CELL_CENTRE`*], [*`BBAR_CELL_AVERAGE`*], [*$p_"std"$ none*], [*$p_"std"$ centre*], [*$p_"std"$ avg*]),
  [Linear],    [93.5% #sym.arrow 79.8%], [93.6% #sym.arrow *93.0%*], [94.0% #sym.arrow *93.5%*], [40.14], [*6.16*], [*6.17*],
  [Quadratic], [94.6% #sym.arrow 91.9%], [97.6% #sym.arrow *97.8%*], [97.0% #sym.arrow *96.1%*], [13.74], [*6.20*], [*6.17*],
  [Cubic],     [93.7% #sym.arrow 91.6%], [95.0% #sym.arrow *94.8%*], [95.3% #sym.arrow *95.0%*], [12.21], [*6.18*], [*6.16*],
)

- #insight Both methods remove intra-cell volumetric locking across all three bases (every particle inside a cell shares one volumetric strain, cutting Linear's $p_"std"$ at $nu = 0.499$ from 40.14 to 6.16). However, on Linear (Q1/P0), a faint *cell-to-cell* pressure checkerboard mode still remains visible in the pressure field because Q1/P0 violates the LBB (inf--sup) condition.
- #insight `BBAR_CELL_CENTRE` is 1-pass (no cell `reduce`, no atomics on GPU) and gave slightly higher tip displacement on coarse $h = 2$ Quadratic B-splines (97.8% vs. 96.1%), but see S11.8 for its stability failure on partial boundary cells and axisymmetric Quadratic B-splines.

=== S11.8 Cell-averaged vs. cell-centre $bar(B)$ and incompressible benchmark suite (2026-12-29)

Both `BBAR_CELL_CENTRE` and `BBAR_CELL_AVERAGE` are *strictly cell-local* $bar(B)$ methods — neither maps volumetric strain to grid nodes, so neither diffuses across cell boundaries:

- *Cell-centre $bar(B)$ (`BBAR_CELL_CENTRE`, 1 pass):* replaces each particle's volumetric strain with the divergence evaluated at the centre of its background cell $x_"cell"$. Because `internal_force` integrates stress back to the grid using $nabla N(x_p)$ at particle positions rather than $x_"cell"$, the volumetric stiffness $K_"vol" ~ sum_(p in c) V_p B_p^T D_"vol" B_"cell"$ is *non-symmetric* on partially filled boundary cells, axisymmetric $2 pi r$ weighting, and higher-order B-splines.
- *Cell-averaged $bar(B)$ (`BBAR_CELL_AVERAGE`, 2 passes):* computes the volume-weighted average $Delta bar(epsilon)_(v,c) = (sum_(p in c) V_(p,0) Delta epsilon_(v,p)) \/ (sum_(p in c) V_(p,0))$ over the cell and shifts each particle's active normal components to match (keeping deviatoric strain and spin untouched). Defining $bar(B)_c = (1 \/ V_c) sum_(p in c) V_p B_p$ gives $K_"vol" = V_c bar(B)_c^T D_"vol" bar(B)_c$, which is *always symmetric positive semi-definite* for any particle distribution, basis, or geometry, and avoids a second `shape_functions_2d` call per particle.

Cook's membrane $h$-refinement (`cooks_membrane_study.f90`, $h = 8, 4, 2, 1$ m, `ppc = 2`, $nu = 0.495$): `BBAR_CELL_CENTRE` went unstable at $h = 1$ m on *all three bases* (a single particle near the slanted top-right corner left the grid around steps 5,200--7,600 / 10,142), whereas `BBAR_CELL_AVERAGE` remained stable and matched the $nu = 0.30$ convergence curve (Linear 96.4%, Quadratic 98.0%, Cubic 97.7% of Q9 SRI FEM).

Added five incompressible / nearly-incompressible benchmarks in `fortMPM-analysis/example/incompressible/` using shared analytical solutions in `fortMPM-analysis/src/mpma_analytical.f90`:

#table(
  columns: 4,
  table.header([*Benchmark*], [*Exact / ref*], [*`BBAR_NONE` (Linear)*], [*`BBAR_CELL_AVERAGE` (Linear)*]),
  [Lamé cylinder ($nu = 0.499$, axi)],        [Exact Lamé],   [`srr` err 823%, $p_"std"$ = 28.35 kPa], [*2.53%*, $p_"std"$ = 0.0060 kPa (Quad: 1.07--1.44%)],
  [Timoshenko cantilever ($nu = 0.499$, PS)], [20.66 mm],     [16.4% ($h = 0.5$) / 37.2% ($h = 0.25$)], [*94.0%* / *94.3%*, clean bending $p$],
  [Prandtl strip footing (PS, Tresca)],       [5.1416 $c_u$], [6.3990 $c_u$ (+24.5%)],                 [*5.0087 $c_u$ (-2.58%)*],
  [Circular footing (axi, rough, Tresca)],    [6.0500 $c_u$], [12.4673 $c_u$ (+106.1%)],               [*5.9629 $c_u$ (-1.44%)*],
  [Cavity expansion (axi, Tresca)],           [2.7594 $c_u$], [3.6850 $c_u$ (+33.5%, #sym.plus.minus;30 $c_u$ noise)], [*2.8369 $c_u$ (+2.81%)*],
)

- #insight On `lame_incompressible`, Quadratic `BBAR_CELL_CENTRE` blew up to 600% stress error while Quadratic `BBAR_CELL_AVERAGE` achieved 1.07--1.44% across displacement and all stress components.
- #decided (2026-12-29, user) Renamed the volumetric locking API to consistent `BBAR_*` / `bbar` nomenclature (`BBAR_NONE`, `BBAR_CELL_CENTRE`, `BBAR_CELL_AVERAGE`, `apply_bbar_cell_average`, and `map_to_particles(..., bbar=...)`). Keep `BBAR_CELL_CENTRE` in the code for now (e.g. for comparison when testing 3D), but plan to remove it later since `BBAR_CELL_AVERAGE` is strictly superior in stability and generality and `BBAR_CELL_CENTRE` is expected to suffer the same non-symmetry instability in 3D.

=== S11.9 Affine Particle-In-Cell (APIC) and unified transfer dispatch (2026-12-30)

Added 1D and 2D APIC (`TRANSFER_PIC_FLIP`, `TRANSFER_APIC`) in `src/mpm_apic.f90` for `BASIS_QUADRATIC` and `BASIS_CUBIC` (rejecting `BASIS_LINEAR` via `MPM_BAD_INPUT` because the inertia matrix $D_p$ becomes singular on linear hat functions):

- *Transfer equations on uniform B-spline grids:* $D_p = (h^2 \/ 4) I$ for quadratic and $D_p = (h^2 \/ 3) I$ for cubic.
  - P2G: $p_i = sum_p N_i(x_p) m_p (v_p + C_p (x_i - x_p))$.
  - G2P: $v_p = sum_i N_i(x_p) v_i$, $B_p = sum_i N_i(x_p) v_i (x_i - x_p)^T$, $C_p = D_p^(-1) B_p$.
- *Storage & layout:* `particles_1d_t%c_affine(np)` and `particles_2d_t%c_affine(np, 4)` in Fortran's native *column-major* order `[c11, c21, c12, c22]` (`col 1 = dvx/dx`, `col 2 = dvy/dx`, `col 3 = dvx/dy`, `col 4 = dvy/dy`), matching `(np, ncomp)` GPU-coalesced layout and `reshape(..., [2, 2])`.
- *Zero-overhead dispatch layer:* `grid%transfer` (default `TRANSFER_PIC_FLIP`, set via `create_grid(..., transfer=TRANSFER_APIC)`) is checked once per step inside private helpers `p2g_transfer(grid, particles)` and `g2p_velocity(grid, particles, dt, flip_fraction)` in `mpm_model_1d.f90` and `mpm_model_2d.f90`. Hot kernels keep minimal plain-array signatures with zero `optional` arguments.
- *Single-pass fused PIC/FLIP:* `update_particle_velocity` fast-paths `flip_fraction = 0` (`pic_velocity`) and `1` (`flip_velocity`), and fuses intermediate blends into one `do concurrent` loop (one shape-function evaluation per particle, zero heap allocations).
- *Verification (`test/test_apic.f90`, 7 tests; 21/21 suites pass on `ifx` release/debug and `gfortran` debug):*
  - Exact 1D & 2D linear momentum conservation and exact affine field reproduction (distinct `a11, a21, a12, a22` verifying column-major order).
  - Exact angular momentum round-trip on a spinning patch (`Lz_0 = Lz_1 = 6.210938` quadratic, `6.617188` cubic vs. `4.992188` pure PIC).
  - 80-step free-spinning elastic disk: APIC retains *100.00%* of initial angular momentum ($K_"apic" = 24.90$ vs. $K_"pic" = 4.70 times 10^(-6)$).
- *Branches:* Goal-only stubs + failing unit tests are preserved on `apic-stubs` (`5702b04`) for hand-derivation; full kernels live on `main`.
- #decided (2026-12-30) *Defer MLS-MPM (Hu et al. 2018) until the 3D GPU phase:* on uniform quadratic/cubic B-splines, MLS-MPM only differs from APIC by replacing exact shape-function gradients $nabla N_i(x_p)$ with $D_p^(-1) N_i(x_p)(x_i - x_p)$ to fuse P2G momentum and internal force into one scatter. Keeping exact `dshp` with APIC preserves the clean `grid%f` separation (nodal reactions, contact/drag forces before `solve_grid`, MUSL), avoids extra work around axisymmetric hoop terms, and has no accuracy downside — while constitutive integration dominates CPU runtime anyway. Revisit fused single-scatter MLS-MPM as a ~1.5--2#sym.times atomic-scatter optimization when scaling to 10M--100M particles on GPU.








