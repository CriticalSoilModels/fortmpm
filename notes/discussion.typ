#import "template.typ": *

= Discussion log <ch-discussion>

A dated record of discussions that shape the project but are not tutorial steps. Newest day last.
Settled points are also recorded in @ch-design.

== 2026-12-19

=== Goals and choice of method

#question Which numerical method is most physically sound for large soil deformation, judged by
conservation and by how well it tracks state variables?

- No method wins on every count. Lagrangian FEM is the most accurate while the mesh survives. MPM
  has the best overall balance once it does not.
- In MPM the particles carry mass and state variables, so mass is conserved and history is not
  smeared by advection. Linear momentum is conserved. Angular momentum and energy depend on the
  variant.
- The variant matters: GIMP, CPDI or B-splines against cell crossing, APIC for transfers with low
  dissipation, and F-bar or similar against locking.
- #insight Conservation is not accuracy. For soil, the larger errors often come from the
  constitutive model, mesh-dependent softening and stress integration.

*Goals stated:* model both penetration and landslides, then extend to 3D printing, ideally in real
time.

=== Is real time possible?

Explicit MPM has to resolve stress waves, so $Delta t approx 0.5 Delta x \/ c$. These are rough
estimates, assuming an optimistic $10^9$ particle updates per second on a good GPU:

#table(
  columns: (1.5fr, auto, auto, auto, auto),
  align: (left, right, right, right, right),
  table.header([*Problem*], [$Delta x$], [$c$ (m/s)], [*Steps per second*], [*Particles*]),
  [Landslide], [1 m], [100], [200], [5 million],
  [Penetration, drained], [1 cm], [100], [20 000], [50 000],
  [Penetration, undrained], [1 cm], [1500], [300 000], [3 000],
  [Printing soft paste], [2 mm], [10], [10 000], [100 000],
)

#insight Real time is realistic for landslides and hard for penetration. For penetration, the
suggestion is to run MPM offline and use it to build a fast surrogate or reduced model.

#todo Decide what "real time" has to mean here: live feedback, or only quick turnaround.

=== `do concurrent` on CPU and GPU

#question Does `do concurrent` let the same kernels run on both CPU and GPU?

- Yes in principle, but the compiler decides. From general knowledge, `nvfortran` is the most
  mature for GPUs and `gfortran` should not be counted on for them.
- #insight P2G is the exception. Several particles add to the same node, which is a race, so a
  plain `do concurrent` over particles is not valid there. Options: atomics, colouring, or looping
  over nodes and gathering.
- Grid update, G2P and stress update are naturally parallel.
- `integrate_stress` in `critical-soil-models` takes a `class` argument and picks its method by
  string. A GPU kernel will need a version using plain types.
- Found on this machine: `gfortran` 12.2 on the default path, and integrated Intel graphics only.

=== Existing libraries

- `critical-soil-models` has Mohr-Coulomb with softening and with strain rate, NorSand, Bingham
  and linear elastic models. Its README says the code is untested, so each model needs validating.
- #confusion The concern about an unmaintained library with type overhead seemed to describe `ttb`,
  a fork last changed in February 2025, rather than `csm-tensors`, which is the user's own and uses
  plain arrays. #todo Confirm that this is what was meant.
- Plotting from Fortran: `fplotlib` has more features than `fortplot`, including plots of
  scattered data (`tricontourf`, `tripcolor`). It is version 0.1.0, and neither was built or run.

=== Proving code correct

- `fortopt-proofs` has 24 Lean theorems about the algorithms in `fortopt`, in exact arithmetic. It
  does not prove the Fortran itself.
- LFortran is developing a Lean backend that translates Fortran source into Lean. It was partly
  merged when checked.
- #insight A natural first theorem for MPM is that P2G conserves mass and momentum when the shape
  functions sum to one. In practice, a test of this at every step will catch more bugs.

=== Way of working

- The user writes most of the 1D code by hand, with Claude as advisor. Optimization comes after
  the simple version is verified.
- These notes were copied from `GeoMPM.jl` so that the discussions are logged here.

=== Architecture: one shape function routine or several?

#question Should one subroutine return both the shape functions and their gradients, or should they
be split? How do the two scale on a GPU? (Answers from general knowledge, not measured here.)

- #proposed One `pure` subroutine per basis returns `i`, `N` and `dN` together. They share the index
  and the offset within the cell, and P2G and G2P both need all of them.
- #insight On a GPU the split itself hardly matters once the routine is inlined. What matters is
  inlining, fixed-size local arrays, and how much memory each particle reads and writes.
- #proposed Recompute the shape functions where they are used instead of storing them per particle.
  In 3D with quadratic B-splines, storing $N$ and $nabla N$ takes $27 times 4 times 8 = 864$ bytes
  per particle; the 1D pieces they are built from are only $3 times 3 times 2 = 18$ numbers.
- #insight The 1D routine is the building block for 2D and 3D: call it once per direction and
  multiply, $N_(i j k) = N_i (x) N_j (y) N_k (z)$.
- #proposed Storing versus recomputing is the first optimization experiment once the bar is verified.

=== Can MPM conserve energy?

#question Losing kinetic energy in P2G seems like a major problem. How much does FLIP's velocity
increment help, when the grid solution does not represent the same system as the particles?
(Answers from general knowledge, except the worked numbers.)

- #insight The energy missing from the grid is only lost if the particle velocities are _overwritten_
  by grid velocities. The grid is scratch space, wiped every step.
- Worked example, S2.2 with no forces, so the grid velocities stay 2 and 0. The kinetic energy starts
  at 10. PIC gives the particles 1.5 and 0.5, with energy 2.5. FLIP leaves them at 3 and $-1$, with 10.
- #insight PIC filters the velocities once per step, however short the step is, so a _smaller_ time step
  means more dissipation over the same time. FLIP's loss gets smaller with the time step.
- #insight The objection is right, and it is the known weakness of FLIP. Particles move with the grid
  velocity (1.5 and 0.5) while storing 3 and $-1$. The part the grid cannot see gets no force to
  correct it, and shows up as noise.
- Options in between: a PIC/FLIP blend, APIC (also carries the velocity gradient), XPIC (filters mostly
  the noise), and energy-consistent implicit schemes. FLIP with a full rather than a lumped mass
  matrix conserves kinetic energy in the transfer, but needs a linear solve every step.
- #proposed Log kinetic, strain and total energy every step. The vibrating elastic bar should keep its
  energy, so any loss there is numerical. In soil, plastic dissipation can hide it.

=== Tracking numerical and plastic energy loss separately

#question Can the energy loss be bounded and tracked, so that the scheme's loss is separate from plastic
dissipation?

Yes. Over one step, with everything evaluated on the particles:
$ underbrace(W_"ext", "work put in") = Delta K + Delta W_"elastic" + underbrace(sum_p V_p sigma_p Delta epsilon_p^p, "plastic")
  + underbrace(E_"num", "numerical") $

- #insight Plastic dissipation is measured directly from the stress and the plastic strain increment, and
  must not be negative. $E_"num"$ is whatever is left over. With hardening, part of the plastic work
  may be stored rather than dissipated.
- $E_"num"$ can be split further: the transfer loss (particle minus grid kinetic energy at P2G, plus
  grid minus particle kinetic energy at G2P), and the rest from time and stress integration.
- *Bounding.* PIC with a lumped mass can only lose kinetic energy. FLIP can lose or gain it.
  With a blend $v = alpha v_"FLIP" + (1 - alpha) v_"PIC"$, the new kinetic energy is quadratic in
  $alpha$, so each step one can solve for the $alpha$ that keeps the loss under a chosen limit.
  Momentum is conserved for any $alpha$ that is the same for all particles. #proposed Try this on the bar.

=== Riemann solvers in MPM

- The discontinuous Galerkin MPM (DGMPM) computes fluxes at cell interfaces with an approximate Riemann
  solver, and is derived in a total Lagrangian form
  (#link("https://hal.archives-ouvertes.fr/hal-02555676")[HAL 02555676], abstract only, not read in full).
- #insight In a Riemann scheme the numerical loss sits at the interfaces and has a formula. For linear
  elastic waves with an exact (acoustic) solver, per unit area and time it is
  $ D = 1/2 rho c [v]^2 + [sigma]^2 / (2 rho c) >= 0, $
  where $[dot]$ is the jump across the interface. It can be summed separately from plastic
  dissipation, and it shrinks where the solution is smooth. The particle transfer adds its own loss.

=== Folding, self-contact and fluids

- #insight Total Lagrangian: neighbours are fixed by the reference configuration. Two parts that fold and
  touch are far apart there, so they do not feel each other and can pass through. A contact search in
  the current configuration is needed. The mapping also becomes badly distorted in a long runout.
- Updated Lagrangian MPM: the grid is in current space, so parts that meet share nodes and one
  velocity field. They cannot pass through, but they stick, and feel each other up to about a cell early.
- #insight Particles move with $x arrow.l x + Delta t v(x)$, using the _grid_ velocity. In 1D, order is kept
  as long as $Delta t thin (partial v)/(partial x) > -1$ everywhere, so particles cannot cross. Moving them
  with their own FLIP velocities would lose this.
- A simple fluid needs no reference shape: its stress depends on the density and the strain rate.
- #proposed Updated Lagrangian for landslides and penetration. Total Lagrangian only for moderate
  deformation, such as the elastic bar.

=== Total Lagrangian when mass is added (3D printing)

#question How does a total Lagrangian description work when material is added, as in extrusion? What does
it mean to have a reference for material that is not there yet? (From general knowledge.)

- #insight A reference position $X$ is a _label_ for a piece of material. It does not have to be a shape
  the whole body ever had at one time, nor be stress-free. The motion $x(X, t)$ is only defined after
  the piece arrives, at its deposition time $tau(X)$.
- The set of labels grows, $cal(B)_0 (t)$. The mass balance gains a source at the growing surface, and
  new material also brings in momentum and energy.
- #insight New material is usually stress-free where it _lands_, on a body that is already deformed. So
  elastic deformation is measured from deposition:
  $ bold(F)_e (X, t) = bold(F)(X, t) thin bold(F)(X, tau)^(-1). $
  The stress-free states of neighbouring pieces then need not fit together, which is how printed parts
  get residual stress.
- Ways to choose the labels: (1) the position where the piece lands; (2) the planned final shape, with
  elements inactive until their turn ("element birth"); (3) the position along the filament, where the
  material does already exist, upstream in the nozzle.
- With (3), two beads that touch are far apart in the reference, which is the folding problem again.
- #insight When stiffness grows as the material cures, use the rate form $dot(sigma) = E(t) dot(epsilon)$.
  With $sigma = E(t) epsilon$, the stress would rise under constant strain just because $E$ changed.
- In updated Lagrangian MPM: add particles with their own mass, volume, velocity and stress, starting
  from $bold(F) = bold(I)$. The energy budget needs a term for what they bring in.

=== What the project is for: PFFP impact, waves and sediment

Goals, in order: understanding, then a research tool. The target problem is the impact of the portable
free fall penetrometer (PFFP), continuing the master's thesis (Moore 2025). Waves and sediment transport
are also wanted, at a scale useful to practising engineers.

- The thesis models (Anura3D, dry sand, after Albatal's chamber test) were limited by volumetric locking,
  cell crossing and the cost of the strain-rate model. Underwater impact was left as future work.
- #question Is multipatch IGA a good framework for the impact? Alsardi, Yerro, Long (2026),
  #link("https://doi.org/10.1016/j.compgeo.2025.107743")[10.1016/j.compgeo.2025.107743], already have it
  in Anura3D (abstract, footing sections and conclusions read). It targets two of those limits: cell crossing
  with splines, locking with strain smoothing. Their penetration example is a flat footing at a constant
  2 cm/s, not a free-falling cone.
- #insight They find cubic functions are often needed, and that quadratic ones show errors where particles
  cross between patches. Quadratic is still a good first step in 1D, with cubic needed before multipatch.
- #insight Better shape functions remove numerical noise. They do not settle the physics of the impact:
  strain rate, dilation, pore pressure and friction on the cone.
- #proposed Separate three water problems: (1) pore water during impact, two-phase MPM; (2) water around the
  PFFP, a drag law first; (3) waves and sediment over a beach, an established wave model, with MPM only for a
  local region it drives.
- Why not MPM for a whole beach: a vertical slice 1 km by 10 m with 0.1 m cells and 4 particles per cell has
  4 million particles, and one hour takes about 54 million explicit steps with the real sound speed of water.
  #superseded That is 25 days at an assumed $10^8$ particle updates per second. The rate was a guess, and low for
  a tuned code: see the flume entry below.
- #proposed Path: 1D baseline, 1D B-splines, 1D saturated column (consolidation and pressure wave),
  2D axisymmetric impact in dry sand against Albatal's test, then saturated, then multipatch if needed.

=== Wave flumes as the target, and GPU speed

The target for waves is now reproducing flume tests, not a whole beach. Source: Bonus (2023), PhD dissertation,
University of Washington, _Evaluation of Fluid-Driven Debris Impacts in a High-Performance Multi-GPU Material
Point Method_ (flume, performance and scaling sections read). It models Oregon State's 100 m Large Wave Flume
with explicit MPM, in 3D.

- 1 billion particles, 1 million steps, four H100 GPUs, 23.5 h. That works out at about $3 times 10^9$ particle
  updates per second per GPU.
- 140 million particles, 25 s of waves, 20 h on three A100 GPUs. With their 7.5e-6 s step, that is about
  $2 times 10^9$ per GPU.
- #insight At that speed the 1 km slice takes about 20 h on one H100, not 25 days.
- Estimate for a 2D slice of the flume (100 m by 2 m, 2.5 cm cells, 4 particles per cell, 60 s, real water):
  1.3 million particles and 8 million steps. 28 h at $10^8$ updates per second, 3 h at $10^9$, 1 h at
  $3 times 10^9$.
- #insight More GPUs help most when the problem grows with them. A 2D flume fits on one GPU.
- Their limits: breaking waves were only preliminary, and a 20-25 cm wave needed 2.5 cm cells. Lowering the
  bulk modulus changed the far field little, but the errors grew near the structure.
- #insight 2.5 cm cells cannot resolve a thin layer of moving sand, so sediment is the harder part.

=== Which formulation, and explicit or implicit?

#question Which MPM formulation should we use? Was the Alsardi et al. (2026) scheme implicit, and why?

- It is explicit: they use Euler-Cromer "due to its simplicity". They also say it amplifies high-frequency
  noise in wave problems.
- Implicit pays off when the event is much longer than a wave crossing one cell: consolidation, slow loading.
  An impact has to follow the waves anyway, so small steps are needed for accuracy.
- Estimate for an impact of about 50 ms with 5 mm cells and a wave speed of 1600 m/s: steps of 1.4e-6 s, about
  36 000 steps.
- #insight In saturated soil a second limit can be smaller than the wave limit: the drag between water and
  grains settles in a time of order $k \/ g$ ($k$ = hydraulic conductivity). That is about 1e-5 s for sand at
  $k = 10^(-4)$ m/s, but 1e-7 s at $10^(-6)$ and 1e-10 s at $10^(-9)$. Treating only the drag term implicitly
  removes it, and needs just a 2 by 2 solve at each node in 1D.
- #proposed Updated Lagrangian, explicit, MUSL, with B-splines and volumetric strain smoothing. Two-phase with
  the velocities of solid and water as unknowns and the drag implicit. One set of particles for the impact,
  two sets (double-point) for sediment, where water and grains separate.

=== Consolidation with finite volumes, and how fluid models treat the bed

#question How is consolidation solved with finite volumes? How do fluid models handle the different time steps of
water and soil, especially for clay?

Sources: Winterwerp and van Kesteren (2004), _Introduction to the Physics of Cohesive Sediment in the Marine
Environment_, parts of ch. 7; the XBeach 1.24 manual, groundwater and bed updating sections. The rest is general
knowledge.

*Finite volume scheme*, small strain, excess pore pressure $u$ in cells of height $Delta z$:
$ m_v (u_i^(n+1) - u_i^n) / (Delta t) Delta z = q_(i-1\/2)^(n+1) - q_(i+1\/2)^(n+1), quad
  q_(i+1\/2) = - k_(i+1\/2) / gamma_w (u_(i+1) - u_i) / (Delta z). $
- Each cell balances the water in and out through its faces, so water is conserved exactly.
- At a face between two soils, use the harmonic mean of $k$: the tight layer controls the flow.
- New-time fluxes (backward Euler) give a tridiagonal system. It is stable for any step, so accuracy sets
  $Delta t$, and the step can grow as the pressure dissipates.
- Soft mud settles a lot, so use the Gibson equation, with void ratio as the unknown and cells that hold a fixed
  amount of _solids_. With deposition and erosion at the surface this loses its advantage, and the book goes
  back to fixed coordinates.

#table(
  columns: 5,
  table.header([Soil], [$c_v$ (m²/s)], [Explicit limit, 1 cm cells], [90% consolidation, 1 m], [Reach of a 10 s wave]),
  [Sand], [$10^(-2)$], [0.005 s], [1.4 min], [18 cm],
  [Silt], [$10^(-5)$], [5 s], [1 day], [6 mm],
  [Soft clay], [$10^(-8)$], [5000 s], [2.7 years], [0.2 mm],
)
($c_v$ values are typical orders of magnitude. Limit $Delta z^2 \/ (2 c_v)$, time $0.85 H^2 \/ c_v$, reach
$sqrt(c_v T \/ pi)$.)

- #insight Clay consolidation is slow, not stiff. Its explicit limit is over an hour. The tiny steps come from the
  sound wave and the drag, which appear only when water and soil each have their own momentum equation.
- #insight Under one wave, clay is undrained, so the flow and the consolidation can be solved separately.
- Fluid models usually drop the soil's momentum. The bed is a stack of layers with a mass, a density and a critical
  shear stress. Erosion is often $E = M (tau_b \/ tau_c - 1)$, and consolidation appears as $tau_c$ rising with
  depth and age.
- They use different clocks: many small flow steps, then one large bed step with the accumulated erosion and
  deposition. XBeach can also multiply bed changes by a factor (`morfac`) of order 1 to 10.
- `morfac` speeds up the bed but not consolidation, unless its clock is scaled too.
- What this misses: pore pressure building up over many waves, liquefaction, and failure of the bed in lumps.
- #proposed For the PFFP: explicit two-phase MPM during the impact, then pass the pore pressure to an implicit
  consolidation solver for the dissipation. A 1D finite volume solver would also check the saturated MPM column.

=== "No numerical consideration of shell theory" in Alsardi et al. (2026), section 4.2

#question Why does it matter that the thin cylinder is a solid "with no numerical consideration of shell theory"?

- Shell theory reduces a thin wall to its middle surface and _assumes_ how it deforms through the thickness.
  Bending stiffness is then an input, $D = E t^3 \/ (12 (1 - nu^2))$.
- Their cylinder is ordinary 3D solid material, so bending has to _emerge_ from the stress varying across the wall.
- #insight That makes the comparison a real test: shell theory is only in the analytical solution, not in the code.
- It is hard because the wall is thin, bending is concentrated near the fixed ends, and low-order solid elements are
  too stiff in bending (shear locking). Smooth cubic functions help.
- Result: good agreement away from the fixed ends, worse near them. They blame the traction boundary condition.
  Above 7 kPa only the finest mesh (40 elements along the length) was stable.
- For the PFFP: not needed, since the probe can be treated as rigid. It matters for tunnel linings and sheet piles.
- Scales worked out here, not in the paper ($R$ = 1 m, $t$ = 1 cm, $L$ = 5 m, $E$ = 1000 kPa):
  - The bending near the ends lives in a length of about $sqrt(R t) \/ 1.29 approx$ 8 cm, but the finest elements
    are 12.5 cm long. That could explain some of the mismatch there, but see the tension effect below.
  - If the 10 radial elements are equal, each is 4 cm, so the 1 cm wall sits inside part of one element.
  - Their Fig. 11 shows about 0.09 m at 10 kPa. With the stated inputs, the formula $P R^2 (1 - nu^2) \/ (E t)$
    gives 0.91 m, ten times more. The curve shape fits $t$ = 1 cm, so the plotted case looks like
    $E$ = 10 000 kPa. Possibly a typo in the paper: check before reproducing it.
  - #question Does the large displacement matter, when the comparison is code against analytical solution? Yes: the
    two then solve _different problems_. The code has large displacements, the linear shell formula does not.
  - The fixed ends stop the wall shortening, so pressure puts it in tension along its length, about $N = nu P R$.
    The linear formula leaves out the term $N w''$ in
    $ D w^((4)) - N w'' + (E t) / (R^2 (1 - nu^2)) w = P. $
  - At 10 kPa (using $E$ = 10 000 kPa, clamped end), against values read by eye from Fig. 11:

    #table(
      columns: 4,
      table.header([Distance from end], [Linear], [With tension], [MPM, Fig. 11]),
      [0.25 m], [0.095 m], [0.069 m], [about 0.063 m],
      [0.35 m], [0.092 m], [0.079 m], [about 0.075 m],
      [0.50 m], [0.091 m], [0.086 m], [about 0.085 m],
      [0.75 m], [0.091 m], [0.090 m], [about 0.090 m],
    )
  - #insight Most of the mismatch near the ends looks like a limit of the reference solution, not an MPM error. It
    also explains why the mismatch grows with load. Away from the ends the two formulas agree.
  - #insight Before blaming the code, check that the reference solves the same problem.

=== Several backends, and several MPM variants on top

#question How can the solver be split so that it has different backends, with different MPM variants on top? Would
ForCAD make it faster?

- #proposed Three layers:
  + *Point functions:* `pure`, one particle or one node: shape functions, stress update. Written once.
  + *Kernels:* one loop each over particles or nodes: P2G, grid update, G2P, stress. Plain arrays in and out. Only
    this layer knows about threads or GPUs.
  + *Methods:* USL, USF, MUSL: the order in which kernels are called. No particle loops here.
- #insight Methods and backends then add instead of multiplying: a new backend changes kernels only, and a new
  update order changes the method layer only.
- #insight Most kernels need no second version. Each particle or node writes only to itself, so `do concurrent` is
  valid and the compiler flags choose CPU or GPU. P2G is the exception: particles share nodes.
- fpm can choose the backend with a feature (tested with fpm 0.14): `fpm run --features omp`.
- ForCAD builds NURBS geometry and meshes, and its core uses `do concurrent`. On a uniform grid the closed-form
  B-splines need no general NURBS evaluation. Useful later for multipatch grids, and to check our B-splines.

Timing of a throwaway 1D P2G (gfortran 15.2, 14 threads on the laptop, million particles per second):

#table(
  columns: 4,
  table.header([Version], [400 particles], [100 000], [4 million]),
  [Serial], [222], [328], [292],
  [Threads, no protection (*wrong answers*)], [19], [692], [748],
  [Threads, atomic], [19], [176], [213],
  [Threads, reduction], [19], [220], [127],
)

- #insight In 1D, safe threading was slower than serial. One particle does very little work, so the overhead wins.
  This should change in 2D and 3D and with real soil models. Measure again then.
- #insight The unprotected version gave the right answer in the 4 million run, by luck. A race can pass a test.
- #proposed Serial reference first, always kept. Every backend must match it to rounding.

== 2026-12-21

=== What time scheme does Anura3D use?
- *Explicit, Euler–Cromer* (symplectic Euler): new velocity from the acceleration first, then the position from the
  new velocity. Alsardi et al. (2026), Sec. 2.2, chose it for simplicity and because the constitutive model runs
  once per step with no iterations; they note it can carry high-frequency noise.
- *MUSL* for the stress update order: Fern et al. (2019), _The Material Point Method for Geotechnical Engineering: a
  Practical Guide_ (written around Anura3D), Ch. 4.2, presents the "widely used" MUSL scheme. Neither source says in
  so many words "Anura3D uses MUSL", so this is a strong reading, not a quote.
- Bisht's cone penetration thesis uses USL instead and found USL better than USF.
