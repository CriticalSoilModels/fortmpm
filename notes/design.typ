#import "template.typ": *

= Design decisions <ch-design>

#callout("Copied from the GeoMPM.jl notes on 2026-12-19", orange)[
  fortMPM is written in Fortran. Entries below that name Julia types or packages are kept for
  their reasoning and have not been revised yet. Decisions made for fortMPM come first.
]

== fortMPM decisions

- #decided The code is written in Fortran, in `~/Documents/CriticalSoilModels/fortMPM`, built with `fpm`.
- #proposed `ttb` (TensorToolBox) is not used. Tensors are plain arrays.
- #proposed `csm-tensors` is kept, since `critical-soil-models` depends on it and it has no
  derived types. Neither library is needed for the 1D elastic bar.
- #decided (2026-12-19) All processing is in Fortran. To run a model, the user writes a Fortran
  program that sets up and runs it, then plots the results in Fortran.
- #decided Plotting uses `fplotlib`, pinned to a commit because it is version 0.1.0.
- #proposed `test-drive` is used for tests. `critical-soil-models` is added at the soil column step.
- #proposed Model scripts live in `example/`, one program per file, and write to `output/`, which
  git ignores.
- #decided (2026-12-19) LFortran is the default compiler, for its stricter checks. It needs
  `conda activate fpm` (originally a separate `lfortran` environment). By default it checks array bounds, rejects undeclared variables, and
  does not allocate an array automatically on assignment, so arrays are allocated explicitly.
  LFortran calls itself alpha, so `gfortran` is kept as a second opinion.
- #decided (2026-12-21) One conda environment, `fpm`, holds LFortran 0.71 and gfortran 15. It sets
  `FPM_FFLAGS="--std=f23 --strict-array-bounds-checking"`: standard Fortran only, and arrays passed to a
  routine must be exactly the expected size. `-g` is left out because it breaks fpm's link step with LFortran.
  gfortran: `FPM_FC=gfortran FPM_FFLAGS= fpm test --profile debug`.
- #insight `gfortran` does _not_ check array bounds in a plain `fpm build`; it needs
  `--profile debug`.
- #superseded (2026-12-25, now follows `critical-soil-models`, see @ch-naming) Code is all lower case, since Fortran ignores case. This differs from
  `critical-soil-models`, which uses upper case for constants and for symbols such as `G`.
- #proposed Particle data is stored as plain arrays, such as `x(:,:)` with shape `(dim, np)` and
  `sig(:,:)` with shape `(6, np)`.
- #proposed The working precision is a kind parameter `wp` everywhere.
- #decided (2026-12-19) Names follow `fortfem` where it fits, adapted to this code:
  `<kind>_shape_functions` for the routines (`linear_shape_functions`), `shp` for the shape functions
  and `dshp_by_dx` for the gradients. They are not called `N` in the code, to avoid confusion with
  `nn`, the number of nodes; the notes still write $N$ in equations. The kind is spelled out instead of using `p1`, because `p` means
  particle in MPM.
- #decided Other variable names will follow `critical-soil-models/CONVENTIONS.md`: `sig`, `eps`,
  `deps` and so on.
- #decided Partial derivatives are written `dshp_by_dx`, following the `_by_` rule in that file, rather
  than fortfem's `dN_dxi` style.
- #proposed The simple, readable 1D version is kept as the reference that every optimized version
  is checked against.

Each decision is tagged #decided or #proposed. A proposed decision is the current
recommendation and becomes decided once it is agreed or implemented.

== Language and scope

- #decided (2026-12-19) The 1D code is written in Fortran, in `~/Documents/CriticalSoilModels/fortMPM`. This
  supersedes the Julia decision below for the 1D code; the Julia-specific proposals in this
  chapter have not been revised yet.
- #decided (superseded for the 1D code) GeoMPM is written in Julia. `critical-soil-models` stays in Fortran for now; its
  models are ported to Julia when GeoMPM needs them, and the Fortran code (run through
  `element-driver`) is the reference the ports are checked against.
- #decided Automatic differentiation is not needed for the first milestones. Work starts on
  basis functions, integration schemes and parallelization, tested with a linear
  infinitesimal-strain or simple finite-strain elastic model.
- #proposed Code is kept AD-ready from the start at no extra cost: the number type is a type
  parameter `T` (never hardcoded `Float64`), there is no global mutable state, and the
  constitutive update is a pure function. Enzyme.jl is the intended AD tool, since Zygote
  cannot differentiate the in-place array updates MPM relies on.

== Data layout

- #proposed Particles are stored as a struct of arrays (one array per field: `x`, `v`, `m`,
  `V`, `F`, `σ`, state), via StructArrays.jl or a plain struct of vectors. This matches the
  `*_params_t` / `*_state_t` split in `critical-soil-models` and is the layout GPUs and SIMD
  need.
- #proposed The spatial dimension `D` is a type parameter. Small vectors and tensors are
  `SVector{D,T}` / `SMatrix{D,D,T}`, so one code path covers 1D, 2D and 3D with no
  per-particle allocation.

== Background grid

- #proposed A uniform structured Cartesian grid. A particle's cell is found by arithmetic,
  $i = floor((x - x_0) \/ h)$, so no connectivity search is needed.

== Basis functions

- #proposed Basis functions are types selected by dispatch, added in the order linear,
  uGIMP / cpGIMP, quadratic and cubic B-spline, then CPDI if needed.
- #proposed The interface is `shape(basis, xp, grid)`, returning a fixed-size stencil of node
  indices with their $N$ and $nabla N$. The stencil size is known from the basis type, so the
  result is static and allocation-free.

== Particle–grid transfers and time integration

- #proposed Transfer schemes are swappable types: PIC, FLIP, a PIC/FLIP blend, then APIC and
  optionally MLS-MPM.
- #proposed Explicit time integration first, with the update order (USF, USL, MUSL) as an
  option and a CFL-limited time step. Implicit integration waits until consistent tangents are
  available, which is where AD returns.

== Kinematics and constitutive interface

- #proposed The deformation gradient $bold(F)$ is always tracked. Small strain is a model
  that reads the symmetric part of the velocity gradient; finite-strain models use
  $bold(F)$ directly, updated as $bold(F)_(n+1) = (bold(I) + Delta t nabla bold(v)) bold(F)_n$.
- #proposed The constitutive update is a pure function,
  `σ, state = update(model, state, F_or_Δε, Δt)`, with the same parameters/state split as
  `critical-soil-models`.
- #proposed First models: small-strain linear elastic, then Neo-Hookean or Hencky. Objective
  stress rates (e.g. Jaumann) come later for rate-form plasticity.

== Parallelism

- #proposed Every step is written as a kernel over one particle or one node, with no
  allocation inside.
- #proposed Particle-to-grid (P2G) accumulation, where many particles add to the same node, is
  a swappable strategy: atomics (standard on GPU), colouring / blocking (deterministic), or
  per-thread grid copies that are summed (simple on CPU).
- #proposed Start serial, then add threads. Moving to KernelAbstractions or CUDA later should
  mean changing the backend that runs the kernels, not rewriting them.

== Verification

- #proposed Verification is part of the test suite from the start: the 1D vibrating bar
  (analytic solution), manufactured solutions, patch tests, energy conservation, and
  grid-crossing error tests for comparing basis functions.

== Input and output

- #proposed Output: WriteVTK.jl for ParaView and HDF5 for checkpoints.
- #proposed Input: JSON, matching the decision for `critical-soil-models`.

== Multiphase

- #proposed Particle and grid fields are kept extensible (a material / phase ID and optional
  field groups) so the single-point and double-point two-phase formulations can be added
  without a redesign.

== First milestone

- #proposed A 1D explicit MPM with linear basis functions, USL update order, FLIP/PIC
  transfers and a linear elastic model, validated against the vibrating-bar solution. Then
  2D, then GIMP and B-splines with grid-crossing tests.

- #decided (2026-12-21) Loops whose iterations each write only their own entries use `do concurrent`, with
  `local(...)` for the scratch variables: the grid update and the G2P loops (PIC, FLIP, strain, move). P2G and the
  internal force stay plain `do` loops, because several particles add to the same node. No change in results.

- #decided (2026-12-22) An objective stress rate must be added before 2D. In 1D there is no rotation, so the plain
  update $sigma arrow.l sigma + E Delta epsilon$ is correct. In 2D and 3D a material that rotates without
  deforming must carry its stress around with it; adding $D thin Delta epsilon$ alone would leave the stress fixed
  in space and create stress from pure rotation. Start with the Jaumann rate (spin from the antisymmetric part of
  the velocity gradient), the usual choice in geotechnical MPM codes; Green-Naghdi or Truesdell later if needed. It belongs at the particle,
  before the call to the constitutive model, so `integrate_stress` from critical-soil-models stays unchanged.
  Test: rigid rotation of a stressed block by 90 degrees.

- #decided (2026-12-24) Set-up and time stepping shared by all 1D models are in `src/mpm_model_1d.f90`. The types
  `grid_1d` and `particles_1d` only bundle plain arrays; the kernels still take plain arrays. The stress update
  is called by the example, after `step_motion`.
- #proposed (2026-12-24, implemented) External forces are set on the particles (`particles%f_ext`) and mapped to the
  grid, so gravity and end loads use the same path. An end load acts at the last particle, half a particle spacing
  inside the end of the bar.
- #decided (2026-12-24) Each example writes to its own folder, `output/<example>/`.

- #proposed (2026-12-24) Porous and non-porous materials share one solid core, and water is added by composition, not
  inheritance. `grid_1d` keeps only the geometry; `grid_field_1d` holds the nodal arrays and fixed nodes of one velocity
  field (solid, water, or a second body in contact); `particles_1d` stays as it is, with `sig` meaning effective stress;
  `pore_water_1d` holds the per-particle water arrays and exists only for porous bodies. Each formulation has its own step
  routine, so no kernel asks whether there is water. Do the split when the saturated column is started.
- #proposed (2026-12-24) No `class` or type-bound procedures in anything called per particle or per node.

- #proposed (2026-12-24) Every material model returns Cauchy stress. Models take either $Delta epsilon$ (rate form) or $F$ (total form). Particles
  carry $F$; add it in 1D before the large-strain manufactured bar.
- #proposed (2026-12-24) Split `step_motion` into phases (to grid, forces, grid update, to particles) that are called in turn, so contact, drag, FEM or a fluid
  solver can act between forces and grid update.
- #proposed (2026-12-24) Kernels loop over the nodes a particle feels, `do a = 1, n_shp`, instead of naming `i` and `i+1`. Do this with the B-splines.

- #decided (2026-12-24) The source files stay as they are for now; they will be reorganised later.
- #proposed (2026-12-24) Later layout: folders by role, not by dimension, moved when 2D starts.
- #proposed (2026-12-24) Explicit and implicit share the transfer kernels and types. Only the grid update differs. Linear solvers sit behind one routine.
- #decided (2026-12-24) The PFFP is a rigid body, coupled to the soil through contact at the grid.
- #proposed (2026-12-24) Contact and prescribed motion are imposed at the real surface of the body, not at every node it touches. See @sec-piston.
- #decided (2026-12-25, user agreed) *Choosing the shape function.* Pass a `basis` (`linear`, `quadratic`, later `cubic`), stored in `grid_1d`. One routine `shape_functions` picks the function and returns
  `n_shp`. Local arrays have a fixed size `max_shp = 4`, and loops run over `1:n_shp`.
  - Not a global setting: linear and quadratic could not be compared in one run or one test program.
  - Not `n_shp` as an input: it follows from the basis, and arrays sized at run time inside a particle loop are risky on a GPU.
  - Later option: evaluate once per step and store per particle. Fewer evaluations but more memory traffic; the implicit solver will want it. Measure first.
  - *In 2D and 3D:* call the same 1D routine once per direction and multiply, $N = N_x N_y N_z$. Store only the 1D values (3 directions, `max_shp` each), not all the products. Quadratic: 9 nodes per
    particle in 2D, 27 in 3D, against 4 and 8 for linear. Loop over nodes rather than use `i:last`, since the nodes are no longer consecutive.
  - Limit: only for grids of rectangular cells. Triangles, CPDI and curved patches need another routine.
- #decided (2026-12-25, user) *Ghost nodes on every side of every grid*, for any basis. In 2D and 3D we cannot control where the particles go. One layer is enough for linear, quadratic and cubic.
  - #proposed Every side has a boundary type: _fixed_ (every velocity component mirrored with opposite sign), _roller_ (only the normal component; the tangential one is mirrored with the same sign) or
    _open_ (no condition; particles that leave are switched off). In 1D fixed and roller are the same.
  - #superseded (2026-12-25, same day) `x0` as the position of the ghost node, with a separate start and end of the domain.
  - #decided (2026-12-25, user's idea, done) *Grid arrays run from `1 - n_ghost` to `nn + n_ghost`.* Real nodes are 1 to `nn`, the ghosts are 0 and `nn + 1`, and `x0` is still the wall. So the shape functions, `is_inside` and the
    node numbers in models do not change: near the left wall `nint` already gives 0.
  - Trap: a dummy argument `grid_vel(:)` starts at 1 again inside the routine, whatever the caller used, and the compiler says nothing. Declare every grid array as `grid_vel(1-n_ghost:nn+n_ghost)`.
    Checked in a small program with LFortran and gfortran: both keep the bounds when declared, and both shift by one with `(:)`.
  - Ghost nodes give a particle near an edge all its nodes. They do not stop it from leaving: the boundary type decides what happens then.
  - #decided (user) `N_GHOST` is one global constant, the most any basis needs, like `max_shp`. Set by the basis it would have to be passed to every routine, because the array bounds use it.
  - A B-spline of degree $k$ needs $floor(k \/ 2)$ ghost layers when the wall is on a node: linear 0, quadratic 1, cubic 1, quartic and quintic 2. So `n_ghost = 1` covers everything planned.
- #question (user, 2026-12-25) *Do `fold_ghosts` and `mirror_ghosts` scale to 2D?* The rule does, the 1D code does not. #decided Write the 1D version now and return to it when 2D starts.
  - #proposed In 2D: one boundary type per side, and the same rule applied along each row of nodes on that side, separately for each velocity component. Doing $x$ and then $y$ takes care of the corners.
  - Only for the straight edges of the grid. Walls inside the grid, sloping or curved, need contact at the real surface (@sec-piston).
- #decided (2026-12-25, user) *No redesign of the types yet.* First find out how fortMPM will interface with other codes. Ideas from SELF, and the questions to answer first, are in @sec-self.

== How fortMPM connects to other codes <sec-interfaces>

#decided (2026-12-25, user)
- *Everything is in Fortran.* No Python interface.
- *fortMPM sets up and solves the MPM model.* That is its only job.
- *A separate Fortran multiphysics solver comes later.* It calls fortMPM's routines to connect the models. Other models may call them too.
- *Soil behaviour comes from critical-soil-models* (CSM), which may be changed along the way to suit MPM.

#proposed What follows for fortMPM:
- The multiphysics solver owns the time loop, so *one step must be callable by itself*. `step_motion` already is. A `run` routine is only a convenience.
- It must be able to act between the parts of a step, for example to add a contact or fluid force to the grid before `update_grid`. Today `step_motion` does the whole step in one call.
- It needs the largest stable step from each model, to choose a common one.
- No global state, so that two MPM models can exist at once. True today.
- Library routines should report a failure to the caller. Today `step_motion` uses `error stop`, which would end the whole coupled run.
- Since the caller is Fortran, our types can be passed directly.

*critical-soil-models today* (read 2026-12-25):
- `integrate_stress(model, sig, deps, method)` does one point at a time, with 6 components. Tension positive, order 11, 22, 33, 12, 13, 23, the same as planned here.
- The model object also holds the state of the point, so each particle's state must be loaded and saved around the call.
- For a 1D column, `deps = [deps_11, 0, 0, 0, 0, 0]`. It then needs all of `sig(6)` per particle, since the side stresses matter for yield.
- Checked with a scratch program: $G = 1000$, $nu = 0.25$, $epsilon_11 = -0.001$ gives $-3, -1, -1$, as it should. gfortran works. LFortran works with the committed version, but not with the working copy: `fortnum`, new there for the
  implicit integrator, does not compile (`ldh` used before its declaration).

#proposed Changes to CSM, when we need them:
+ A routine for many particles, `sig(6, np)` and `state(n_state, np)`, on its plain functions. Its `ARCHITECTURE.md` already plans for this.
+ Make `fortnum` optional, or get it fixed, so that LFortran still builds.
+ The wave speed of a model, for the time step.

