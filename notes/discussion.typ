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

=== Does `do concurrent` speed up the CPU code? (2026-12-21)

Long bar, 4 million particles (2 million cells), MUSL with FLIP, 40 steps, best of 3. LFortran 0.71 `--fast`,
`--openmp` (which turns `do concurrent` into OpenMP loops; it needs LLVM's `libomp`, taken from the conda package
cache with `--openmp-lib-dir`). Milliseconds per step:
#table(
  columns: 7,
  table.header([Kernel], [Serial], [1 thread], [2], [4], [8], [14]),
  [P2G], [16.5], [16.3], [16.2], [16.5], [17.2], [16.4],
  [internal force], [6.7], [6.6], [6.6], [6.7], [6.8], [6.6],
  [update grid], [5.4], [5.6], [4.7], [4.6], [4.6], [4.5],
  [velocity (blend)], [16.4], [27.0], [17.7], [16.1], [13.9], [14.1],
  [second P2G], [21.8], [22.1], [20.7], [21.0], [21.2], [20.7],
  [strain], [5.4], [8.1], [4.5], [4.3], [4.0], [3.8],
  [stress], [2.4], [2.4], [2.4], [2.5], [2.6], [2.6],
  [move], [5.6], [9.6], [4.9], [3.8], [2.5], [2.5],
  [*total*], [*80.5*], [98.2], [77.6], [75.7], [73.1], [*71.8*],
)
Results identical in every case. Overall only 11% faster with 14 threads.
- #insight More than half the step is P2G (twice) and the internal force, which stay serial. Even if everything
  else took no time, the step could not get more than about twice as fast (Amdahl's law).
- #insight The parallel loops do little arithmetic per number read, so they are limited by memory speed, not cores:
  the move gains 2.2 times, the strain 1.4 times, and nothing improves past about 8 threads.
- #insight One thread with OpenMP is slower than the serial build: the parallel loop setup costs, and the compiler
  may optimize the outlined loop less well.
- A stiffer bar only makes the time step smaller, so more steps; the cost of one step depends on the number of
  particles. Scaling is tested with more particles, not more stiffness.
- To scale: parallel P2G (colouring or per-thread grids), and fewer passes over memory (for example the blend
  recomputes the shape functions twice and uses two temporary arrays; one fused G2P loop would read them once).

=== The PFFP tip without moving the grid (2026-12-22)

The user does not want non-uniform or moving cells. Option: *frictional contact on a fixed uniform grid*.
- Precedent: Mohapatra et al. (2024, IJNAMG, #link("https://doi.org/10.1002/nag.3929")[10.1002/nag.3929]),
  laboratory free fall cone in marine clay with GIMP in Uintah: fixed grid, friction contact with coefficient
  $mu$, the interface between the materials found by logistic regression. Zambrano-Cruzatty and Yerro (2020,
  #link("https://doi.org/10.1016/j.sandf.2020.04.002")[10.1016/j.sandf.2020.04.002]) used a moving mesh plus a
  frictional contact algorithm and a rigid body algorithm in Anura3D, so the contact part carries over.
- How it works: the penetrometer and the soil each get their own velocity field on the shared grid. Where both
  have mass at a node, their velocities are corrected so they do not interpenetrate, with Coulomb friction along
  the surface. The correction is the contact force.
- #insight The PFFP measures _deceleration_: the total force on a rigid body. That sum over many nodes is much
  smoother than the local stress at the tip. Treat the PFFP as a rigid body: one velocity, its motion from the total
  contact force (and gravity, buoyancy, drag).
- Known weakness: contact is felt up to about a cell early, because nodes see both bodies before they touch. Fixes:
  use the exact penetrometer geometry (distance to its surface) for the normal and the gap instead of
  particle-mapped values; B-splines; a finer uniform grid (affordable on a GPU).
- Alternative: penalty or barrier contact at points on the exact surface, with no velocity field for the PFFP.
- #proposed 1D stepping stone: a rigid block dropped onto an elastic column, with two velocity fields. Checked
  against the exact impact solution (stress $= rho c v$ at contact).

=== What recent MPM papers use for frictional contact (2026-12-22)

From the Zotero library and a web search. Five families:
+ *Grid-based, two velocity fields* (Bardenhagen et al. 2001; Huang et al. 2011). Still the most common in
  geotechnics: Uintah (Mohapatra et al. 2024, free fall cone), Anura3D (Zambrano-Cruzatty and Yerro 2020;
  Martinelli and Galavi 2022), a B-spline version for impact and penetration (Li, Lian, Li, Gao 2023, Comput. Mech.,
  #link("https://doi.org/10.1007/s00466-023-02414-8")[10.1007/s00466-023-02414-8]), and a two-phase version
  (Sung, Kularathna, Kumar 2023, arXiv 2303.00860). Simple, explicit, no parameters; contact felt about a cell early.
+ *Penalty at boundary points:* a hybrid with penalty normal forces and grid friction (CMAME 2021); boundary
  material points against segments (Kakouris et al. 2025, IJNME). Needs a stiffness, allows some interpenetration.
+ *Barrier* (as in incremental potential contact): mortar segment-to-segment detection with an energy barrier, no
  penalty parameter (CMAME 431, 2024, 117294).
+ *Nitsche:* weak enforcement, variationally consistent, no extra unknowns (Comput. Part. Mech. 2024).
+ *Rigid bodies by level sets or distance fields:* soils against rigid objects of complex shape (Zhao, Choo, Jiang,
  Li); a dynamic distance field with a non-linear penalty (Flores Azua, UMaine thesis 2025); implicit GIMP contact
  with a rigid body (Bird et al. 2024, Comput. Geotech. 174; 3D dynamic version arXiv 2412.01565).
- #insight The trend is away from detecting the surface from particles on the grid and towards the exact surface:
  boundary points, level sets or distance fields. That fits the PFFP, which is rigid and has a known shape.
- #proposed 1D: start with two velocity fields (simplest, fits the explicit code). 2D impact: the PFFP as a rigid
  body with its exact distance field, with penalty or barrier contact; compare with the grid-based method.
- Not yet read beyond abstracts and search summaries; read the papers before choosing.

=== Why track state on particles, if the two frames are equivalent? (2026-12-22)

#question Lagrangian and Eulerian descriptions are mathematically the same, so why can't a fixed grid track state
variables just as well?
- It can: $D q \/ D t = partial q \/ partial t + v thin partial q \/ partial x$. The difference is numerical.
  On a fixed grid every state variable needs its own advection equation, and the advection term smears sharp
  features (first-order upwind adds a diffusion of about $v h (1 - C) \/ 2$) or overshoots with higher-order
  schemes. Interfaces need extra machinery (VOF, level sets), and stress needs an objective rate during advection.
- On particles the advection term vanishes: history moves with the material exactly. MPM keeps the history on
  particles and solves momentum on a grid rebuilt every step.
- This led to the decision to add an objective stress rate before 2D (see the design chapter).

== 2026-12-24

=== Why B-splines rather than GIMP or CPDI?

From general knowledge, not a literature check.
- The premise is partly right: GIMP is still widely used, also in geotechnics (Mohapatra et al. 2024, above). The move to
  B-splines is clearest in methods research and computer graphics.
- GIMP gives the particle a width, which must be updated or stretched particles separate. CPDI tracks a deforming
  parallelogram, which becomes badly distorted under extreme shear. B-splines smooth the grid functions
  instead, so particles stay points with no shape to track. Their costs: more nodes, special functions at walls, contact
  felt from further away.
- #insight In 1D, GIMP with a particle width of exactly $h$ gives the quadratic B-spline. With 2 particles per cell
  the width is $h\/2$, so GIMP lies between the linear functions and the B-spline.

=== IGA-MPM or B-spline MPM for the impact?

#question *Does IGA have global basis functions, while B-splines are local?* No: both are local. A function of degree
$p$ spans $p + 1$ cells per direction in either. B-splines are the functions; IGA is the approach of
using the functions that describe the geometry (often NURBS, weighted B-splines) for the solution too.
- #insight On one uniform straight grid the two methods are the same. IGA-MPM adds curved or fitted grids, uneven
  cells and several patches joined together.
- #proposed For the PFFP: B-splines on the fixed uniform grid, with the exact cone surface handled by contact. A curved
  IGA grid fits the cone only if it moves with it, which the user wants to avoid (2026-12-22). Multipatch
  stays "only if needed".
- #question *Does IGA not give more smoothness, and so remove cell crossing?* It does compared with linear MPM, but the
  smoothness comes from the B-splines, so B-spline MPM of the same degree has exactly the same. Degree $p$ gives $p - 1$
  continuous derivatives inside a patch: linear, the gradient jumps; quadratic, it is continuous; cubic, its slope is
  continuous too.
- #insight It is the smoothness, not the degree, that removes the jump: ordinary quadratic finite elements still
  have a gradient that jumps between elements. Where IGA patches are joined with only $C^0$ continuity, the jump comes back.
- #question *Why did Alsardi, Yerro and Long use IGA rather than plain B-splines?* Asked by the user, who was right that there
  is more to it than curved geometry. Read in the paper (from Zotero; introduction, framework, 1D wave, footing set-up,
  conclusions): #link("https://doi.org/10.1016/j.compgeo.2025.107743")[10.1016/j.compgeo.2025.107743].
  + _Joining grid regions._ Their footing sits in a moving patch and the soil in a compressing patch. This is Anura3D's
    moving mesh technique carried over to smooth functions.
  + _A deliberate break between patches._ Open knot vectors make the functions reach 1 at the patch edge, so a boundary
    condition is applied exactly at the interface, and the reaction force is easy to integrate there.
    The price, which they state, is some cell crossing error at that line.
  + _Geometry._ NURBS give exact cylinders, and work from CAD geometry. In simple geometries they use
    plain B-splines themselves (all weights 1).
  + Cell crossing is given as the reason for B-splines; NURBS are added for geometry. Moutsanidis, Long and Bazilevs (2020),
    #link("https://doi.org/10.1016/j.cma.2020.113346")[10.1016/j.cma.2020.113346] (introduction read), also give exact
    conic sections, and the symmetry that follows, as the main advantage of NURBS over B-splines.
- #insight For the PFFP the real choice is how the soil meets the tip: a moving patch with a sharp interface, or a
  fixed grid with a contact algorithm. The first gives exact conditions at the interface but needs a moving, compressing grid.
- #insight In their 1D large-strain wave, _quadratic_ B-splines stop converging above 16 elements and then get worse; cubic
  ones do not. Their explanation: the second derivative of a quadratic B-spline still jumps between cells. So quadratic
  may not be enough for our large bar either.
- #proposed Write the 1D B-splines so that the degree can be raised, and run the refinement table with quadratic and cubic.

=== One program for porous and non-porous materials

#question How should the types be designed so that the program solves both ordinary mechanics and poromechanics? Do the
particle and grid types add overhead on a GPU? (User's view: no, they are only groups of long arrays, and the arrays are
what gets passed.)

*Four levels of water.* Each adds to the one before:
#table(
  columns: (1.3fr, 2fr, 1fr, 1fr),
  table.header([*Level*], [*Extra data*], [*Velocity fields*], [*Particle sets*]),
  [Dry, drained, or non-porous], [none], [1], [1],
  [Undrained], [pore pressure, porosity], [1], [1],
  [Two-phase, single-point], [also water mass and velocity], [2], [1],
  [Two-phase, double-point], [water has its own particles], [2], [2],
)

Single-point: the particles follow the solid and carry the water's data, and water flows relative to them (Fern et al. 2019,
Ch. 2). In Martinelli and Galavi (2022, eqs. 5 and 7), with $p$ positive in tension:
$ rho_L a_L = nabla p + rho_L b - (n mu_L)/kappa_L (v_L - v_S), quad
  (1 - n) rho_S a_S + n rho_L a_L = nabla dot (sigma' + p I) + rho_m b $

- #insight Without water the second equation is ordinary mechanics with $sigma' = sigma$. So the solid is the base and water is an
  addition. The soil model always sees effective stress; `internal_force` is given $sigma' + p$ and does not know why.
- #insight The grid needs one set of nodal arrays per _velocity field_. Water is a second field, and so is a second body
  in multi-field contact. One type serves both.
- Reused unchanged: `particles_to_grid`, `internal_force`, `update_particle_velocity`, called again with water arrays. New: drag at the
  nodes (implicit, a 2 by 2 solve per node) and the pore pressure update. `update_strain` must be split, because it also
  changes the particle volume, which only the solid may do.
- A steel cone in saturated soil is two bodies: the cone has no water data, and the two meet through contact.

*GPU overhead* (from general knowledge; not measured, no suitable GPU or `nvfortran` on this machine).
- #insight The user is right: the types cost nothing that matters, _because_ the kernels take plain arrays. An array of
  particle types, `type(particle) :: p(np)`, would be the slow layout
  (#superseded the same day: not always, see @sec-layouts).
- What would cost time is work left on the CPU between kernels, since the data must travel back and forth each step. `step_motion` has
  some now: whole-array statements, the loop that checks for particles leaving the grid, and work arrays created every call.
- #confusion The proposed layout `sig(6, np)` is not a set of long arrays: it keeps one particle's six components together. That suits a
  CPU and a call to the soil model with `sig(:, p)`. A GPU usually prefers `sig(np, 6)` (#superseded: only if the particles stay sorted, see @sec-layouts). No difference in 1D. #todo Measure before 2D.

=== Keeping the solver open: stress measures, hardware, FEM, heat and fluids

*Stress measures* (derived here or general knowledge). #insight The grid never needs to know which one is used: the internal force always takes
Cauchy stress and the current volume. Two families of material model sit behind that:
- _Rate form_ (soil models): $Delta epsilon$ and the old stress go in, with an objective rate (Jaumann, Green-Naghdi, Truesdell) for rotation.
- _Total form_ (hyperelastic): the deformation gradient $F$ goes in. Neo-Hookean, Hencky, or Green-Lagrange strain with second Piola-Kirchhoff
  stress. The model converts to Cauchy before returning.
- So each particle must carry $F$. In 1D that is one number, $F_(n+1) = (1 + Delta t thin partial v \/ partial x) F_n$. Our 1D strain is a sum of
  increments, so it approaches $ln F$ and the present model is already Hencky-like: $sigma = E ln F$.
- #confusion Linear elasticity in Green-Lagrange strain is unsafe in strong compression. In 1D $P = E F (F^2 - 1) \/ 2$, whose slope is zero at
  $F = 1 \/ sqrt(3) approx 0.58$: beyond that, more compression needs less force.

#question *Does the CB-Geo version used by Soga's group run on GPUs?* No sign of it. #link("https://github.com/geomechanics/mpm")[geomechanics/mpm]
(Soga and Kamrin groups, Berkeley) is C++ with MPI and OpenMP. Its master branch has no CUDA, Kokkos or OpenACC files or build options, and no branch
is named for it (checked 2026-12-24; private work would not show). It has Green-Lagrange and Hencky hyperelastic models and a branch
called `thermo-mechanical`, both worth reading.

*Which hardware?*
#table(
  columns: (1fr, 3fr),
  table.header([*Hardware*], [*For this solver*]),
  [NVIDIA GPU], [Best target. Most GPU MPM work uses it, and Fortran support is the most mature. Memory bandwidth matters most.],
  [AMD GPU], [Possible, less mature for Fortran (#link("https://arxiv.org/abs/2408.07843")[2408.07843], abstract only).],
  [Apple GPU], [Metal has no double precision. Fine for developing on the CPU cores.],
  [TPU], [Poor fit: built for dense matrices, while MPM scatters to a grid; no Fortran route known. General knowledge.],
  [CPU], [Right for 1D and small 2D.],
)
- Precision: JAX-MPM took 22 s in single and 98 s in double for 2.7 million particles and 1000 steps
  (#link("https://arxiv.org/abs/2507.04192")[2507.04192], abstract). Buckland et al. (2024) gained only 24% from single. So keep `wp` switchable.
- Buckland, Nguyen, de Vaucorbeil (2024), #link("https://doi.org/10.1007/s40571-024-00768-1")[10.1007/s40571-024-00768-1]: up to 85 times faster
  on a GPU, but against _one_ CPU. Splitting particle and node structs into one array per quantity gave 37%, and splitting vectors and matrices into one
  array per component gave 16% and 27% more. Taichi found the opposite for particles: see the next section.
- LFortran 0.71, already installed, has `--gpu` (metal, cuda, cuda_cpu, hip) for `do concurrent`. Not tried.

*What Taichi does for you* (Hu et al. 2019, #link("https://doi.org/10.1145/3355089.3356506")[10.1145/3355089.3356506], parts read): it separates the data
layout from the computation, stores only active grid blocks, caches a block locally during P2G, and parallelizes automatically. Fortran compilers do not do
the first three. #proposed Do by hand only what pays: sort particles by cell now and then, a safe parallel P2G, and later blocks of active nodes.

*What usually limits extending MPM codes* (mostly general knowledge):
+ Choices multiply: basis, transfer, stress, phases and contact are mixed in one loop, so each new option touches all the others.
+ The number of nodes per particle is hard-coded. Ours is: every kernel uses `i` and `i+1`.
+ One velocity field is assumed, which blocks contact and pore water.
+ The time step is one closed routine, so nothing can be inserted. Ours is: `step_motion`.
+ Class hierarchies with one object per particle, which are hard to move to a GPU.
- GeoTaichi (Shi et al. 2024, #link("https://doi.org/10.1016/j.cpc.2024.109219")[10.1016/j.cpc.2024.109219]) uses similar layers to ours: kernels, solvers that
  combine them, and a user layer.

*FEM and fluid coupling.* #insight Both need the same thing: a time step split into phases, so that another solver can read the grid velocity and add
nodal force between "forces" and "grid update". Contact and drag go in the same place.
- FEM: Singer et al. (2021) solve MPM and FEM separately and exchange motion and force at the interface
  (#link("https://research.unipd.it/retrieve/6bf6e937-1f64-4678-9926-d2b0f7dff215/Singer_coupled2021.pdf")[PDF], search summary only). The PFFP is nearly rigid, so it does
  not need FEM.
- Fluid: Baumgarten, Couchman, Kamrin (2021) use finite volumes for the fluid and MPM for the sediment (#link("https://dspace.mit.edu/handle/1721.1/138830")[MIT],
  search summary only). The fluid solver then replaces our water velocity field, and drag and porosity are exchanged at the grid.

#question *Is thermal MPM worth it, since energy is not conserved well?*
- #insight Two different energies. The _mechanical_ energy lost by PIC is a numerical error. _Heat_ is mapped like mass and momentum: with shape functions that sum
  to one, a lumped grid and temperature _increments_ sent back to the particles, total heat is conserved exactly. Lost mechanical energy vanishes
  unless it is counted; only plastic work and friction should become heat, never the PIC loss.
- For the PFFP it is small: 1 MPa of plastic work per unit volume over $rho c approx 2.5 "MJ" \/ ("m"^3 "K")$ is about 0.4 K.
- It matters for fast landslides, where a thin shear band heats and raises the pore pressure. There the band thickness depends on the grid, and
  Pinyol et al. (#link("https://meetingorganizer.copernicus.org/EGU22/EGU22-7549.html")[EGU 2022 abstract]) set it as a material parameter.
- #proposed Not now. It is one more scalar on the particles and grid, so nothing needs to be prepared.

=== How Taichi and CB-Geo store their data <sec-layouts>

#question What made MPM fast in Taichi: a hash map, a tree? What did CB-Geo use?

*Taichi* (Hu et al. 2019, Section 6.1 and the data structure sections read). A shallow tree of fixed depth, not an octree:
- _Grid:_ a dense array of pointers to small dense blocks (4 by 4 by 4 nodes in the scratchpad example). A block is allocated when a particle touches it. Inside
  a block, one array per quantity.
- _Particles:_ all quantities of one particle stored together (array of structures). Each block keeps a list of the particle _numbers_ inside it, so the particle
  data itself is never sorted.
- _Hash table:_ optional, only at the top level, for a domain without limits. A lookup is slow (they quote about 50 cycles), so it is not used per node.

#table(
  columns: (2.4fr, 1.6fr),
  table.header([*Change (GPU)*], [*Effect*]),
  [Work on a local copy of a block's nodes (scratchpad)], [P2G 2.54 times faster, G2P 2.73 times],
  [Shift the particle blocks so each touches 8 grid blocks, not 27], [1.29 times],
  [All compiler optimizations together], [7.24 ms to 3.15 ms per step],
  [Best hand-written code (Gao et al. 2018, tuned further)], [3.85 ms],
)

*Particle layout* (their Table 2, time per step):
#table(
  columns: 3,
  table.header([Layout], [Particles in order], [Particles shuffled]),
  [One array per quantity], [3.52 ms], [21.23 ms],
  [Each particle kept together], [3.15 ms], [4.28 ms],
)
- #insight The order of the particles in memory matters more than the layout. With one array per quantity, a shuffled particle needs a separate slow memory
  access for each quantity. Kept together, one or two accesses fetch it all.
- This corrects what Claude said earlier today. Buckland et al. (2024) did gain from splitting, in another code and test. So measure; do not assume.
- #proposed Keep plain arrays, with vectors and tensors as `(component, np)`, for example `sig(6, np)`. Sort particles by cell now and then. Compare layouts
  with shuffled and sorted particles in 2D.

*CB-Geo* (Kumar et al. 2019, #link("https://arxiv.org/abs/1909.13380")[1909.13380], read; headers of `cb-geo/mpm` checked). Object-oriented C++:
- Every particle, node and cell is an object, reached through a shared pointer. `Mesh` holds lists of them, and a particle points to its cell, the cell to its nodes.
- A Robin Hood _hash map_ finds a particle or node from its number, for example to apply boundary conditions. It is not the grid.
- Fixed-size matrices through C++ templates, so the compiler can unroll loops. Each node has a lock for parallel P2G. MPI across machines. The paper uses Intel TBB
  for threads; the present code uses OpenMP.
- Cells may be distorted, to follow terrain. Then finding a particle's cell needs a search and often an iteration; on our uniform grid it is one division.
- Reported: 40 156 particles, 1000 steps, 59.3 s on 1 thread and 18.1 s on 16, so 3.3 times faster. No gain beyond 16.
- #insight It was built to be modular and to run on clusters. Objects scattered in memory, behind pointers and locks, are hard to move to a GPU.

=== Organising the files, and a plan for implicit solvers

#question How should the source be organised once there is 1D, 2D plane, 2D axisymmetric and 3D? (User: leave it for now, but it must be planned.)

- #insight Dimension need not multiply the files. On a uniform grid a 2D or 3D B-spline is a product of 1D ones, so the 1D functions are written once and
  combined. Plane strain and axisymmetric share almost everything: axisymmetric adds the hoop strain, the hoop stress in the internal force, and volumes that
  grow with the radius.
- #proposed Folders by role, not by dimension (fpm finds modules in subfolders of `src/`):
```
src/core/      kinds, grid and particle types
src/basis/     1D functions (linear, quadratic, cubic), and their products for 2D and 3D
src/kernels/   to grid, forces, grid update, to particles, strain, water and drag
src/stress/    elastic, hyperelastic, objective rates, link to critical-soil-models
src/solvers/   explicit step, Newton loop, linear solvers
src/models/    set-up helpers
src/ref_1d/    today's simple 1D code, kept as the reference
```
- #proposed Move the files when 2D starts. Then moving and generalizing happen once.

#question What is the plan for implicit solvers? Goal: recreate Chandra et al. (2024a, fluid; 2024b, free surface and seepage) in fortMPM.

- #insight *Nearly all of it is 1D or 2D.* All five tests in 2024a are 2D. In 2024b the six flow tests are 1D or quasi-1D, two are 2D, and one is 3D. That one
  has 30 625 nodes, 350 208 particles and steps of 0.002 s: 122 500 unknowns with three displacements and a pressure per node.
- The particle-to-grid and grid-to-particle kernels are shared with the explicit code. The grid update is what becomes a loop.
- What implicit needs from the design:
  + Shape functions computed once per step and stored, since the particles do not move during the Newton loop.
  + Trial stress and state, kept only when the loop has converged. The old values must survive until then.
  + Material models that also return a stiffness. critical-soil-models has a continuum elastoplastic tangent; Newton converges faster with the consistent
    (algorithmic) one.
  + The linear solver behind one small routine, `solve(matrix, rhs, x)`, so that it can be swapped.
- *Linear solver.* 1D: a banded direct solve. 2D: a sparse direct solve, or an iterative one. 3D: iterative with a good preconditioner. They use PETSc: flexible GMRES with a
  block preconditioner (Jacobi for the pressure, algebraic multigrid for the displacement). #question PETSc or our own? PETSc has a Fortran interface, but whether LFortran
  can compile against it is unknown (not tried).
- What they combine, all needed to match them: quadratic B-splines with a correction at the walls, displacement and pressure as unknowns with Newmark time stepping,
  pressure stabilization (VMS or PSPG), $delta$-correction against particle clumping, and FLIP, APIC or TPIC transfer.

#proposed *Order:*
+ 1D, Newton loop: the vibrating bar with steps well above the explicit limit. Check that Newton's error falls quadratically.
+ 1D, pressure as an unknown: a still water column, then the six flow cases of 2024b, which have analytical solutions.
+ 2D fluid: rotating square patch, oscillating droplet, driven cavity, sloshing, dam break (2024a).
+ 2D porous: channel flow and dam break through a porous block (2024b).
+ 3D porous dam break (2024b), once the iterative solver works in 2D.

- #insight The explicit path to the penetrometer does not wait for any of this. Both need the quadratic B-splines first.

=== SPH instead of MPM for the PFFP?

#question Would SPH be better for the PFFP, since it might make the water and solid solver easier? The outer boundaries can be far away in 3D. (Answer from general knowledge unless
cited; SPH work on cone penetration was not searched.)

- #proposed Stay with MPM. The hard part of this problem is stress and friction at the cone in a soil with history, and that is where SPH is weakest: its sums are
  cut off at a surface, and it needs corrections against tensile instability.
- #insight The PFFP is axisymmetric, so 2D is enough for a vertical impact. With 5 mm cells and soil 0.5 m in radius and 1 m deep: 20 000 cells and about 80 000
  particles (4 per cell), against 6.3 million cells and 50 million particles (8 per cell) in 3D. Axisymmetric SPH is awkward near the axis, which is where the tip is.
- MPM has been used for this: Zambrano-Cruzatty and Yerro (2020), free fall penetrometer,
  #link("https://doi.org/10.1016/j.sandf.2020.04.002")[10.1016/j.sandf.2020.04.002]; Martinelli and Galavi (2022), cone in a centrifuge.
- SPH does not remove the pore water problem: drag, two velocities and the small time step for stiff water are the same.
- SPH is better for splashing water, craters and free surfaces, and has mature GPU codes. It suits the water side of the flume work.
- Far boundaries still reflect waves. From 1 m away the echo returns after about 13 ms in soil at 150 m/s, and 1.3 ms in saturated soil at 1500 m/s, which is within the impact.
  Absorbing boundaries help: Kurima, Chandra, Soga (2024), in Zotero, not read.

=== The PFFP as a rigid body

#decided (user) The PFFP is modelled as a rigid body, so that waves in the probe do not limit the explicit time step.

- The step limit is $Delta t < h \/ c$ for the fastest wave. Without the steel, the soil sets it.
#table(
  columns: (1.5fr, 1fr, 1.4fr),
  table.header([*Fastest wave*], [*$c$ (m/s)*], [*$h \/ c$ for $h = 5$ mm*]),
  [Steel], [about 5900], [0.8 µs],
  [Saturated soil], [about 1600], [3 µs],
  [Dry sand], [about 150], [33 µs],
)
- #insight So the step grows about 40 times in dry sand, but only about 4 times in saturated soil, where the pore water takes over as the limit. (Typical wave speeds, general knowledge.)
- *It has been done:* Zambrano-Cruzatty and Yerro (2020), #link("https://doi.org/10.1016/j.sandf.2020.04.002")[10.1016/j.sandf.2020.04.002], Sections 4.1 and 5.1 read, dry sand. Computing time
  fell by 57%, from 14 h to 6 h, against a _soft_ elastic probe ($E = 20$ MPa). The deceleration curve also lost the oscillations of the vibrating probe.
- *Their algorithm*, for vertical motion:
  + Add up the forces from the soil on all contact nodes.
  + $a = (m g + t - sum f_"soil") \/ m$, one acceleration for the whole body ($t$ is any other load).
  + Update its velocity, and give that velocity to every node of the body.
  + Apply contact and friction with the body's velocity prescribed (Bardenhagen et al. 2001).
- #insight The PFFP measures its own deceleration, so $a$ can be compared directly with the accelerometer data.
- #proposed A type `rigid_body`: mass, position, velocity, and shape as a formula for the distance to the surface. No particles are needed inside. Vertical motion only at first; rotation
  adds a moment of inertia and an angular velocity, for tilted impacts in 3D.
- *Checks:* free fall with no contact; momentum lost by the body equals momentum gained by the soil (without gravity); then the 1D block on an elastic column, with stress $rho c v$ at first contact.
- A stiff penalty contact would bring back a small time step. The contact method above has no such spring.

#question *What stress does the soil feel when a heavy block lands on it at speed $v$?*

*Answer given, correct:* the wave has reached a depth $c Delta t$. The soil at the surface moves with the block, otherwise they would overlap. That speed is slightly below the
initial one, since the soil slows the block.
- *Review, last step added:* per unit area the moving mass is $rho c Delta t$ and its momentum $rho c Delta t thin v$. Stress is momentum per unit time and area, so $sigma = rho c v$.
- With no gravity and no reflected wave yet, a block of mass $m$ on an area $A$ slows as $v(t) = v_0 e^(-rho c A t \/ m)$. This is the exact solution for the 1D contact test.
- In 1D the wave cannot spread. Under a cone it spreads and the contact area grows gradually, so the real stress is lower.

=== Prescribed motion with a rigid piston: the 2026 MPM Workshop challenge <sec-piston>

#question How should a prescribed displacement be applied? (User: a rigid body hitting an elastic one should cause a stress oscillation, so what is a better way?)

*The problem* (#link("https://www.mpmworkshop.com/2026-challenge-problems")[MPM Workshop 2026], second challenge). Elastic bar, $L = 0.1$ m, $rho = 1000$, constrained modulus $4000$ Pa,
cells of 0.01 m, 2 CPDI particles per cell. A rigid piston moves down at 0.001 m/s for 10 s, to 10% strain. The particle next to the piston ends at $-229$ Pa and the next two at about
$-593$, where $-400$ is expected. The mean stress is about 5% too high.

- #insight *It is not a wave.* The piston does cause one, but its stress is $rho c v = 1000 dot 2 dot 0.001 = 2$ Pa. A wave crosses the bar in 0.05 s, so the 10 s test is almost static. The error is a
  hundred times larger and fixed in space.
- *Cause:* contact applied at the nodes. Every node the piston touches gets the piston's velocity, also the first node inside the bar. If all nodes of a cell move together, the cell cannot strain, so the
  nearest particle is under-loaded. The next cell must take up the missing strain, so it is over-loaded.
- *The 5% at the end:* a hypoelastic model adds up strain increments, giving $4000 ln(0.9) = -421$ Pa, not $-400$. That matches the end of their curve. The expected line should be the logarithmic one.

*Test* (throwaway Python script, 1D, GIMP functions, MUSL; not in the repository). Stress of the four particles nearest the piston at 10% strain, 10 cells, and the worst error of any particle at
any time between 2% and 10% strain:
#table(
  columns: (2.2fr, 2.2fr, 1fr),
  table.header([*How the piston is applied*], [*Stress (Pa)*], [*Worst error*]),
  [At every node it touches (as in the challenge)], [$-228, -588, -594, -338$], [100%],
  [One condition at the real surface], [$-421, -422, -422, -422$], [1.8%],
  [Grid that moves with the piston], [$-421, -422, -422, -422$], [1.8%],
)
- The first row reproduces their pattern. With 40 cells it is still 73% wrong, and the other two stay below about 3%. Part of what remains is probably the real 2 Pa wave, which is 2.5% of the stress at 2% strain.
- *Surface condition.* With the piston surface at $x_s$, require $sum_i N_i (x_s) v_i = v_"piston"$ instead of $v_i = v_"piston"$ at each node. Correct the trial velocities with
  $ v_i <- v_i + (N_i)/(m_i) (v_"piston" - sum_j N_j v_j) / (sum_j N_j^2 \/ m_j) $
  Each node gets a share of one force, applied at $x_s$. The total is the reaction on the piston.
- #insight The same error would hit the PFFP: the soil next to the cone would have the wrong stress, exactly where it matters. So contact should use the real surface.
- *Limits.* Tested only in 1D, with the bar stuck to the piston. For impact it must also allow separation and, in 2D, sliding with friction. In 2D many surface points act at once, and too many of them
  can lock the soil. A penalty version of such conditions for implicit MPM is in a paper by Chandra, Singer, Teschemacher, Wuechner and Larese (title seen only).
- A real oscillation from a sudden start can be reduced by ramping the piston velocity up smoothly.
- #proposed Use this as the first test of the contact code in fortMPM. It can also be an answer to the challenge.

#question *Does the surface condition need a Newton solve or an optimization?* (user)
- No iteration for one surface point: the condition is linear in the nodal velocities, so the formula above solves it exactly.
- #insight It _is_ the solution of an optimization: the smallest change in velocity, weighted by nodal mass, that satisfies the condition. That is why light nodes change most.
- If the cone is free to slow down, its mass $M$ joins in. The impulse is $J = (v_"cone" - sum_i N_i v_i) \/ (sum_i N_i^2 \/ m_i + 1 \/ M)$. The nodes get $+N_i J \/ m_i$ and the cone $-J \/ M$, so
  momentum is conserved. For a heavy cone, $1 \/ M arrow 0$ gives the earlier formula.
- Several surface points that share nodes: a small linear system. Separation ("push, never pull") and friction add inequalities, solved with a few passes over the points.
- Implicit: the condition becomes extra equations inside the Newton loop that is there anyway.

=== Surface contact in 2D and 3D: cost, comparison, and who has done it

#question *How does it work in 2D and 3D, what does it cost, how does it compare with normal MPM contact, and why has nobody done it?* (user)
- *It is not new.* Conditions at a surface that cuts through cells, all for implicit MPM: Cortis et al. (2018, #link("https://doi.org/10.1002/nme.5606")[10.1002/nme.5606], search summary only);
  Chandra et al. (2021, penalty at boundary particles, with slip and release, #link("https://doi.org/10.1007/s11440-020-01123-3")[10.1007/s11440-020-01123-3], abstract and excerpts);
  Singer et al. (2023, Lagrange multipliers, #link("https://doi.org/10.1007/s00466-023-02412-w")[10.1007/s00466-023-02412-w], abstract only).
- *Closest to the PFFP:* Bird et al. (2024, #link("https://arxiv.org/abs/2412.01565")[arXiv 2412.01565], abstract, introduction and conclusion): 3D, dynamic, moving rigid body, friction, penalty at the corners of the GIMP
  domains, implicit. Compared with centrifuge tests of a cone and a plough. They report that the correct stress at the contact boundary is only obtained when contact is applied consistently.
- *2D and 3D:* points on the cone surface, each with a normal $bold(n)$. Only the normal velocity is constrained, and only when it is a push. The tangential impulse is limited to $mu$ times the normal one.
  Neighbouring points share nodes, so make several passes over them.
- *Cost, estimate, not measured* (5 mm cells, probe 9 cm across, 0.3 m of contact, 2 points per cell and direction): 2D axisymmetric about 120 points against 80 000 particles; 3D about 13 000 against 50 million.
  With 10 passes that is about 1.5% and 0.3% as many point visits as particles. On a GPU the passes need colouring or averaging, so the real cost can be higher.
- *Not tested:* the explicit impulse version with many points, friction or a cone. Too many points per cell may lock the soil.

=== Graph network surrogates of MPM (Kumar's group) <sec-gns>

Looked up 2026-12-25 for the real-time goal. The first is in Zotero, the others are open on arXiv. Abstracts, set-up, timing and limitations were read, not the full papers.
#table(
  columns: (1.9fr, 3.3fr),
  table.header([*Paper*], [*What it adds*]),
  [Kumar and Vantassel (2023), #link("https://doi.org/10.21105/joss.05025")[10.21105/joss.05025]], [The open code, GNS (PyTorch, MIT licence). Trained on Taichi MPM for sand and SPH for water],
  [Choi and Kumar (2023), #link("https://arxiv.org/abs/2305.05218")[arXiv 2305.05218]], [Granular column collapse and barriers, trained on CB-Geo MPM. Timings below],
  [Kumar and Choi (2023), #link("https://arxiv.org/abs/2309.13348")[arXiv 2309.13348]], [Hybrid: alternate GNS and MPM steps, so that MPM restores the conservation laws. 20 to 24 times faster than MPM alone],
  [Choi and Kumar (2024), #link("https://arxiv.org/abs/2401.13695")[arXiv 2401.13695]], [Differentiate through the network to find friction angle, starting velocity or barrier positions from a runout],
)
- *How it works:* each particle is a node, joined to its neighbours. From the last five velocities the network predicts the acceleration, and the positions follow. One step is 0.0025 s, far longer than an MPM step.
- *Accuracy:* runout errors of 0.1 to 5.7% for column shapes not in the training set.
- *Training:* about 15 days for the 2D model.
- *Speed* (2305.05218, Table 4), time per 0.0025 s step in 2D, MPM on 56 cores against GNS on one A100 GPU:
#table(
  columns: (1fr, 1fr, 1fr, 1fr, 1.3fr),
  table.header([*Particles*], [*MPM (s)*], [*GNS (s)*], [*Speed-up*], [*GNS against real time*]),
  [3 600], [37], [0.050], [740], [20 times too slow],
  [40 000], [227], [0.616], [369], [246 times too slow],
  [90 000], [596], [1.515], [393], [606 times too slow],
)
- #insight The last column is our own division by 0.0025 s. *A surrogate can be hundreds of times faster than MPM and still not run in real time.*
- The speed-up depends on the baseline: soil with $E = 2$ GPa, which forces very small MPM steps, on CPUs. They note that GPU MPM is 5 to 10 times faster than their CPU code. The first paper states 5000 times, but its own times, 2.5 hours and 20 s, give 450.
- *Limits they state:* errors outside the training data, and memory when differentiating (about 20 000 particles on a 16 GB GPU).
- *Alternative, also in Zotero:* NeuralMPM (Sharabi et al. 2024, #link("https://arxiv.org/abs/2408.15753")[arXiv 2408.15753]) keeps the MPM grid and lets a network do the grid update, so there is no graph to build. The authors report hours of training instead of days, and
  faster prediction: 600 steps of a small water problem in 0.61 s, against 8.3 s for GNS (their Table 2). If a step is 0.0025 s, as in Choi and Kumar (not checked), that is faster than real time.
- #proposed For us: make the solver fast first. Then try the hybrid, or a network on the grid. Positions alone are not enough for the PFFP: the surrogate must also give the force on the probe.
- #todo Fitting soil parameters to PFFP decelerations through a differentiable surrogate, as in 2401.13695.

=== A library for strings and printing

#question (user, 2026-12-25) Is there a stable Fortran library, so that the prints in the examples look simpler? Tried in a scratch project with gfortran 15.2 and LFortran 0.71:
- *stdlib* (`to_string`): the community standard and maintained, but it does not link with LFortran (undefined `to_string` symbols). It works with gfortran.
- *M_strings* 2.0.1 (`str`, `fmt`): works with both compilers.
- #proposed Our own `print_value(label, value, unit)`, about 45 lines and no dependency. It also lines the values up, which neither library call does by itself.

=== What to take from SELF for our types <sec-self>

#question (user, 2026-12-25) How does SELF (`/home/jmoore/SELF`, Fluid Numerics, spectral elements) design its models and grid, and what should we copy? Read: `SELF_Model`, `SELF_Data`, `SELF_Mesh_1D`, `SELF_Geometry_1D`, `SELF_DGModel1D_t`,
`SELF_Burgers1D_t`, the Burgers example, and part of the GPU code.

#decided (2026-12-25, user) *Not now.* We don't know well enough yet how fortMPM will interface with other codes, and that should shape the types. Until then `grid_1d_t` and `particles_1d_t` stay as they are. The table below is a list of ideas to come back to, not a plan.

*How it is built:* `Model` (abstract: time, step size, time loop, output) #sym.arrow `DGModel1D_t` (mesh, fields, the numerics) #sym.arrow `Burgers1D` (the physics: only a few overridden functions) #sym.arrow the user's own case. The mesh is a separate object that the model points to.
#table(
  columns: (1.5fr, 0.8fr, 3fr),
  table.header([*Idea in SELF*], [*Worth copying?*], [*For fortMPM*]),
  [Procedures belong to the type: `mesh%Init`], [Yes], [`grid%init(...)`, `particles%init(...)`],
  [One model object with `t`, `dt` and a time loop], [Yes], [`model%run(t_end)` replaces the loop in every example],
  [New physics by overriding one function], [Yes], [`material_t` with one deferred `update_stress`; elastic first, critical-soil-models later],
  [Empty hooks, such as `PreTendency`], [Yes], [`before_step` and `after_step`, for loads and recording],
  [Boundary type per side, as named constants], [Yes], [`BC_FIXED`, `BC_ROLLER`, `BC_FREE`: the side types already planned for 2D],
  [Loop over the arrays inside the methods], [No], [Kernels keep taking plain arrays: simple to test, and to move to a GPU],
  [Type for every field (`Scalar1D`, ...)], [No], [Needed there for interpolation inside each element. Ours are plain arrays],
  [Second version of the types with C++ GPU kernels], [No], [Try `do concurrent` first],
  [Base type holds 1D, 2D and 3D versions of every hook], [No], [`grid_1d_t` and `grid_2d_t` each with their own],
  [Pointers to the mesh, and `Free` for everything], [No], [Allocatable components, which Fortran frees itself],
)
- One possible shape: `model_1d_t` holds `grid`, `particles` and `material`, plus `t`, `dt`, `scheme` and `flip_fraction`.
- Call `update_stress` once per step with all the particles, not once per particle, so that the lookup of which material it is costs nothing.
- `_t` means something else there: the shared base of a CPU and a GPU version. Ours just marks a type, as in CSM.
- Checked in a scratch project: type-bound procedures, an abstract material, a `class` component and an overridden hook work in LFortran 0.71 and gfortran 15.2.
- Possible bug in SELF: the right boundary in `SELF_DGModel1D_t.f90` (lines 357 and 419) tests `bcid(1)`, the left side's type, where `bcid(2)` seems meant. Read only, not run.
- The questions about other codes were answered the same day: everything in Fortran, and a later multiphysics solver calls fortMPM. See @sec-interfaces. #todo Come back to the types once critical-soil-models is connected.

== 2026-12-29

=== What it takes to run 100 million and 1 billion particles on a GPU

#question What would it take for fortMPM to model 100 million particles on a GPU? How about 1 billion?

*Memory footprint* (counted from `particles_2d_t` in `src/mpm_model_2d.f90` and `material_t` in `src/mpm_material.f90`). Today `particles_2d_t` holds 29 reals and 1 `int32` per particle (`x`, `x_start`, `m`, `vel`, `vol`, `eps`, `deps`, `domega`, `sig`, `f_ext`, `mat`), plus `p_id` and `state` per material, plus per-step temporaries (`vp_pic`, `vp_flip`, `outside`, `code`). A *lean 3D* layout drops `x_start`, unrotated `eps`, uniform-gravity `f_ext` and per-step temporaries, keeping 14 reals (`x(3)`, `vel(3)`, `m`, `vol`, `sig(6)`) + `mat`/`p_id` + `state`:

#table(
  columns: (2.2fr, 1fr, 1.1fr, 1.1fr),
  align: (left, right, right, right),
  table.header([*Layout and model*], [*Bytes / particle*], [*100M particles*], [*1B particles*]),
  [Current fortMPM (`real64`, elastic)], [280--330], [28--33 GB], [280--330 GB],
  [Current fortMPM (`real64`, MCSS 10 states)], [360--410], [36--41 GB], [360--410 GB],
  [Lean 3D (`real64`, elastic)], [116], [11.6 GB], [116 GB],
  [Lean 3D (`real64`, MCSS 10 states)], [196], [19.6 GB], [196 GB],
  [Lean 3D (`real64`, NorSand 25 states)], [316], [31.6 GB], [316 GB],
  [Lean 3D (`real32`, elastic)], [60], [6.0 GB], [60 GB],
  [Lean 3D (`real32`, MCSS 10 states)], [100], [10.0 GB], [100 GB],
)

Add +72 B (`real64`) or +36 B (`real32`) if storing the deformation gradient $bold(F)$, plus about 20--30% for active grid nodes and sorting buffers.
- #insight In 3D at 8 particles per cell, 1 billion particles occupy about 125 million active cells. In a mostly empty domain (10% fill, as in a landslide or wave flume), a dense grid has 1.25 billion nodes, or 150--200 GB of empty air. A sparse active-block grid (e.g. 4#sym.times 4#sym.times 4 node blocks) is mandatory at 1B in 3D.

*Hardware and speed* (estimates from hardware memory bandwidth and Bonus 2023; not measured in fortMPM):
- *100M particles:* fits on *one GPU*. Lean `real32` (10--15 GB) fits on a 24--32 GB workstation GPU (RTX 4090/5090); `real64` soil (25--45 GB) needs one datacenter GPU (80 GB A100/H100, 141 GB H200 or 192 GB B200; consumer GPUs have 1\/64 FP64 throughput). Estimated 0.15--0.5 s\/step in `real64` with Mohr-Coulomb on 1#sym.times H100 (~35--50 ms\/step in tuned `real32` elastic).
- *1B particles:* needs *multi-GPU (4--8#sym.times 80 GB GPUs)* for `real64` soil (matches Bonus 2023: 1B particles on 4#sym.times H100 in `float32`, ~85 ms\/step). Lean `real32` elastic (~75--90 GB with sparse grid) barely fits on one H200 (141 GB) or B200 (192 GB). Expect roughly 0.3--1.0 s\/step in `real64` with Mohr-Coulomb on 4--8#sym.times H100.

*Code changes needed in fortMPM and critical-soil-models:*
+ *P2G without `reduce(+: grid_*)`* (`mpm_transfer.f90`, `mpm_force.f90`): per-thread grid copies cannot scale to GPU thread counts. Replace with GPU atomics first (for 100M), then cell-sorted shared-memory block accumulation for high throughput.
+ *No `class(csm_model_t)` inside particle loops* (`mpm_material.f90`): dispatch by concrete model type outside the loop on the host and call critical-soil-models' pure plain-data layer directly on device.
+ *Device residency and kernel fusion:* pre-allocate work arrays (`vel_strain`, `f_ext`, `code`, etc.) once before the time loop, keep arrays on GPU across steps, and fuse G2P (`pic`, `flip`, `strain`, `move`) and P2G + forces.
+ *Coalesced SoA layout and sorting:* flip `(6, np)` to `(np, 6)` (or separate 1D arrays) for warp coalescing on GPU, and sort particles by cell\/Morton curve periodically.
+ *64-bit indexing (`int64`):* default `int32` overflows at $2.14 times 10^9$; at 1B particles, `6 * np`, `n_state * np` and dense 3D `nn` overflow `int32`.
+ *For 1B specifically:* sparse active-block grid, CUDA-aware MPI\/NCCL domain decomposition (grid halo exchange + particle migration), and downsampled or asynchronous parallel I\/O (one full 1B-particle `float32` snapshot is ~48 GB).
- #proposed Compiler route (general knowledge): `nvfortran` (`do concurrent` with `-stdpar=gpu` + OpenACC atomics for 100M; CUDA Fortran for shared-memory P2G if needed).

