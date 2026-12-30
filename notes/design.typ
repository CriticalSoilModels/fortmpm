#import "template.typ": *

= Design decisions <ch-design>

#callout("Copied from the GeoMPM.jl notes on 2026-12-19", orange)[
  fortMPM is written in Fortran. Entries below that name Julia types or packages are kept for
  their reasoning and have not been revised yet. Decisions made for fortMPM come first.
]

== fortMPM decisions

- #decided (2026-12-26, user) *fortMPM is a general code.* It assumes no soil properties outside the examples, and its code, tests and README do not say it is for soil. Soil belongs in the examples and in critical-soil-models.
- #decided The code is written in Fortran, in `~/Documents/CriticalSoilModels/fortMPM`, built with `fpm`.
- #proposed `ttb` (TensorToolBox) is not used. Tensors are plain arrays.
- #proposed `csm-tensors` is kept, since `critical-soil-models` depends on it and it has no
  derived types. Neither library is needed for the 1D elastic bar.
- #decided (2026-12-19) All processing is in Fortran. To run a model, the user writes a Fortran
  program that sets up and runs it, then plots the results in Fortran.
- #decided Plotting uses `fplotlib`, pinned to a commit because it is version 0.1.0.
- #proposed `test-drive` is used for tests. `critical-soil-models` is added at the soil column step.
- #decided (2026-12-29, user) *`step_motion` is dropped in favour of three composable phase calls* (`map_to_grid`, `solve_grid`, `map_to_particles`), generic over 1D and 2D, all `pure`, with grid scratch arrays (`f_ext`, `vel_strain`, `acc_work`) pre-allocated on `grid_1d_t` and `grid_2d_t`. Contact forces and two-phase drag plug in between `map_to_grid` and `solve_grid`; rigid-body surface velocity constraints (piston / PFFP) plug in between `solve_grid` and `map_to_particles`. All examples and the cantilever GUI in `fortMPM-analysis` updated to match.
- #decided (2026-12-29, user) *2D axisymmetry $(r, z, theta)$ shares `grid_2d_t` and `particles_2d_t`.*
  - Direction 1 is $r > 0$, direction 2 is $z$, direction 3 is hoop $theta$ (matching Voigt slots `rr, zz, tt, rz, rtheta, ztheta`).
  - Particle ring volumes use the full $2 pi r_p$ factor ($V_p = 2 pi r_p Delta r Delta z$, $m_p = rho V_p$) so masses, energies and forces match the real 3D body directly (important for the rigid PFFP cone).
  - `particles_2d_t` carries `geometry` (`GEOM_PLANE_STRAIN` or `GEOM_AXISYMMETRIC`), and `step_motion_2d` dispatches `internal_force` and `update_strain` on it. All other 2D kernels (P2G, external force, walls, ghosts, G2P velocity, stress rotation, move, soil models) are shared unchanged.
- #decided (2026-12-29, user) *Examples, plotting, films, reporting and the Qt GUI move to a separate repository, `fortMPM-analysis`* (sibling folder `../fortMPM-analysis`). `fortMPM` stays a pure solver library with no plotting (`fplotlib`) or Qt dependency, keeping only the pure physics diagnostics (`kinetic_energy`, `elastic_energy`, `centre_of_mass`). A future `fortMPM-examples` repo can split the example test cases from `fortMPM-analysis` later if needed.
- #superseded (2026-12-29, moved to `fortMPM-analysis`) (2026-12-26, user) `example/` has subfolders, grouped by what is tested: `elastic_bar`, `gravity`, `soil_models`, `plotting`. Model scripts live there, one program per file, and write to `output/`, which
  git ignores.
- #decided (2026-12-19) LFortran is the default compiler, for its stricter checks. It needs
  `conda activate fpm` (originally a separate `lfortran` environment). By default it checks array bounds, rejects undeclared variables, and
  does not allocate an array automatically on assignment, so arrays are allocated explicitly.
  LFortran calls itself alpha, so `gfortran` is kept as a second opinion. #superseded (2026-12-27, user: tests run with LFortran only; the gfortran task stays for tracking down problems)
- #superseded (2026-12-26: pixi, see below) One conda environment, `fpm`, holds LFortran 0.71 and gfortran 15. It sets
  `FPM_FFLAGS="--std=f23 --strict-array-bounds-checking"` (changed 2026-12-26, see @sec-interfaces): standard Fortran only, and arrays passed to a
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
- #decided (2026-12-26, user) *Ghosts are ordinary nodes, numbered from 1, by the same rule in 1D and 2D.* `x_node_1` (then called `x0`) is the outermost node, `nn` counts every node, and grid arrays run from 1 to `nn`. The grid type holds the domain (`x_min`, `x_max`, `node_min`, `node_max`) and lists of ghost, wall and mirror nodes. Done in 1D.
  - Why: with the ghosts outside 1 to `nn`, every new routine has to remember them, and in 2D column 0 of a row gets the number of the last node of the row below.
  - Models fix the wall with `grid%is_fixed(grid%node_min) = .true.`, not node 1.
  - Only as many ghosts as the basis needs: none for linear, one for quadratic. `ghost_layers` in `mpm_shape.f90` decides, for 1D and 2D.
- #proposed (2026-12-26, in the code) *One name for 1D and 2D* where the job is the same: `create_grid` and `particles_to_grid` are generic, and the compiler picks the version from the arguments. `grid_2d_t` has square cells, one `h`.
- #decided (2026-12-27, user, done) *Walls in 2D:* each side is open, _fixed_ or _roller_, with one flag per direction at each node, `is_fixed(2, nn)`. See S10.8 in the tutorial log.
- #superseded (2026-12-26) (2026-12-25, user) *Ghost nodes on every side of every grid*, for any basis. In 2D and 3D we cannot control where the particles go. One layer is enough for linear, quadratic and cubic.
  - #proposed Every side has a boundary type: _fixed_ (every velocity component mirrored with opposite sign), _roller_ (only the normal component; the tangential one is mirrored with the same sign) or
    _open_ (no condition; particles that leave are switched off). In 1D fixed and roller are the same.
  - #superseded (2026-12-25, same day) `x0` as the position of the ghost node, with a separate start and end of the domain.
  - #superseded (2026-12-26) (2026-12-25, user's idea) *Grid arrays run from `1 - n_ghost` to `nn + n_ghost`.* Real nodes are 1 to `nn`, the ghosts are 0 and `nn + 1`, and `x0` is still the wall. So the shape functions, `is_inside` and the
    node numbers in models do not change: near the left wall `nint` already gives 0.
  - Trap: a dummy argument `grid_vel(:)` starts at 1 again inside the routine, whatever the caller used, and the compiler says nothing. Declare every grid array as `grid_vel(1-n_ghost:nn+n_ghost)`.
    Checked in a small program with LFortran and gfortran: both keep the bounds when declared, and both shift by one with `(:)`.
  - Ghost nodes give a particle near an edge all its nodes. They do not stop it from leaving: the boundary type decides what happens then.
  - #superseded (2026-12-26, the array bounds no longer use it) `N_GHOST` is one global constant, the most any basis needs, like `max_shp`. Set by the basis it would have to be passed to every routine, because the array bounds use it.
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
- Library routines should report a failure to the caller. Done 2026-12-26 with `mpm_status_t`; before, `error stop` would have ended the whole coupled run.
- Since the caller is Fortran, our types can be passed directly.

*critical-soil-models today* (read 2026-12-25):
- `integrate_stress(model, sig, deps, method)` does one point at a time, with 6 components. Tension positive, order 11, 22, 33, 12, 13, 23, the same as planned here.
- The model object also holds the state of the point, so each particle's state must be loaded and saved around the call.
- For a 1D column, `deps = [deps_11, 0, 0, 0, 0, 0]`. It then needs all of `sig(6)` per particle, since the side stresses matter for yield.
- Checked with a scratch program: $G = 1000$, $nu = 0.25$, $epsilon_11 = -0.001$ gives $-3, -1, -1$, as it should. gfortran works. LFortran works with the committed version, but not with the working copy: `fortnum`, new there for the
  implicit integrator, does not compile (`ldh` used before its declaration).

#proposed Changes to CSM, when we need them:
+ A routine for many particles, `sig(6, np)` and `state(n_state, np)`, on its plain functions. Its `ARCHITECTURE.md` already plans for this.
+ Build `fortnum` with LFortran. #superseded (2026-12-26) The first idea, moving the implicit integrator into its own package, is not needed. The failures came from our own settings. With LFortran 0.71.0 the whole working copy builds and gives the
  right stresses after three changes, tested in scratch only:
  - without `--std=f23`, which rejects a dimension used before its declaration;
  - with `--legacy-array-sections`, which allows passing `h(2, 2)` where an array is expected;
  - without the line `openmp = "*"` in `fortnum`'s `fpm.toml`. LFortran does not support `!$omp declare target` yet.
  fortMPM's 67 tests pass with these flags too.
  Building LFortran's development version (2026-12-26, commit `d40216804`) from source took about 10 minutes and 4.8 GB. It needs the same three changes, so it does not solve this by itself.
- #decided (2026-12-26, user) *Use the development version of LFortran anyway.* It is in `~/opt/lfortran/`, one folder per version, and `~/opt/lfortran/current` points to the one in use. `conda activate fpm` puts it first through
  `lfortran_dev.sh` in the environment's `etc/conda/activate.d` and `deactivate.d`. Deleting both files brings back conda's 0.71.0. All 67 tests pass with it.
  - To update: `~/opt/lfortran/update.sh`, or with a release such as `v0.72.0`. `--list` shows the installed versions and `--use VERSION` switches between them.
- *LFortran does support OpenMP:* a test loop ran on 14 cores with `--openmp`. Only `!$omp declare target`, a GPU instruction, is not supported, in the release and in the development version (LFortran issue 18847, open). No flag turns that off.
  `fortnum` has 59 such lines, and its newest version (2026-12-26, commit `e278cf1`) still switches OpenMP on. With those lines removed, `fortnum` builds with OpenMP on too.
- #decided (2026-12-26, user) *Stay with LFortran for the connected codes.* Done:
  - the environment's flags are now `--realloc-lhs-arrays --legacy-array-sections --strict-array-bounds-checking`;
  - critical-soil-models uses `../fortnum`, a copy of the commit it already used, without the `openmp` line. Replaced the same day by our fork, see below.
  - Its 78 tests pass with gfortran (before and after) and with LFortran. fortMPM's 67 pass with the new flags.
- #decided (2026-12-26, user) *Every particle stores all six stresses, also in 1D:* `sig(6, np)`, used as `sig(1, p_i)`. Order 11, 22, 33, 12, 13, 23. In 1D the column axis is direction 1.
  - Fortran stores the first index together, so the six stresses of a particle are neighbours in memory. `sig(:, p_i)` goes to critical-soil-models without a copy.
  - Timed against `sig(np, 6)`, for 1 million particles, in ms per pass. Stress: a 6 by 6 stiffness times `deps`. Force: stress to 8 nodes. One core.
#table(
  columns: (2.2fr, 1fr, 1fr, 1fr, 1fr),
  table.header([*Particles visited*], [*Stress*, `(6, np)`], [*Stress*, `(np, 6)`], [*Force*, `(6, np)`], [*Force*, `(np, 6)`]),
  [In order, gfortran], [5.0], [4.7], [4.4], [4.2],
  [In order, LFortran], [4.7], [3.6], [3.4], [3.6],
  [Shuffled, gfortran], [49], [82], [41], [67],
  [Shuffled, LFortran], [21], [64], [25], [62],
)
  - #insight In order, the layouts are close, and `(np, 6)` is often slightly faster. Shuffled, `(6, np)` is 1.6 to 3 times faster. *The order of the particles matters more than the layout:* shuffling costs a factor of 5 to 18. So sort the particles by cell now and then in 2D and 3D (see S8.2).
  - On a GPU `(np, 6)` is often recommended (general knowledge, not tested). Only the kernels index `sig`, so it can be changed later.
  - #proposed The same rule for every particle quantity with components: `deps(6, np)`, `eps(6, np)`, `state(n_state, np)`, and in 2D and 3D `x(n_dim, np)`, `vel(n_dim, np)`. One number per particle stays `m(np)`, `vol(np)`.
- *Done (2026-12-26):* `sig`, `eps` and `deps` are `(6, np)` in the kernels, `particles_1d_t`, the examples and the tests. All 67 tests pass with both compilers, and the five examples print the same as before. The tests also put 99 in the other five stresses, to check that they do not push on the nodes in 1D.
  - #insight LFortran compiled a call that passed a one-index array for `sig(6, np)`. gfortran refused it. Always run both.
- *Why was `(np, 6)` slightly faster in order?* (user's question) Not explained. The loop reads all six stresses of particle 1, then of particle 2, so `(np, 6)` jumps `np` numbers between stresses. In order that costs little: each of the six columns is read from start to end, so the processor can fetch ahead (general knowledge). Both layouts use every number they load. Turning vector instructions off did not remove the difference, and repeated runs vary by about as much as the difference itself. Do not read anything into it.
- #question *How do we store the state variables?* (2026-12-26, user's idea: one 2D array sized for the model with the most, and the particles know how many they have.)
  - #proposed `state(n_state_max, np)`, plus `mat(np)`, the material number of each particle. The count is kept per material: `materials(mat(p_i))%n_state`. The material number is needed anyway, to know which model to call, and the count follows from it.
  - Counts in critical-soil-models: linear elastic 0, Mohr-Coulomb with softening 10, NorSand's older routine 25.
  - Each call: `restore` the particle's state into its material's model, `integrate_stress`, `snapshot` it back. Tried with 4 particles, 2 materials and one array: the same stress, to the last digit, as a particle with a model of its own. Copying the state costs 23 ns with gfortran and 140 ns with LFortran.
  - The state must start from the model, not from zero: Mohr-Coulomb with a state of zeros has no strength, and stopped with an error.
  - `size(model%state_names())` crashes gfortran 15.2 when the model is a component of another type. Taking the size of a `snapshot` works. A model could also report `n_state` itself (small change in critical-soil-models).
  - A model object used for many particles in turn cannot be shared by threads: one copy per thread, later.
- #decided (2026-12-26, user) *Each particle has a material number*, `mat(np)`, and the number of state variables is kept with the material.
- *Waste in one shared `state(n_state_max, np)`.* Example: 900 000 elastic (0 state variables) and 100 000 NorSand (25). The array is 25 x 1 000 000 x 8 bytes = 200 MB, of which 20 MB is used: 90% wasted. The user does not want that.
  - The waste is wherever the array is: in main memory now, and on the GPU too if the array is copied there. It costs memory and copying more than computing time, because elastic particles never read their columns.
  - #proposed *One state array per material*, only for its own particles: `state(n_state, n_particles)` inside `material_t`, with `p_id(:)`, the particle number that each column belongs to. Example: 20 MB of state, and 4 MB for `p_id` over all particles. The stress update then loops over materials, and inside that over the material's particles, so the inner loop calls one soil model only. That should also suit a GPU (general knowledge, not tested).
  - The price: when particles are sorted, added or removed, `p_id` must be updated too.
- #decided (2026-12-26, user) *One state array per material.* `material_t` in `src/mpm_material.f90`: `model`, `n_state`, `p_id`, `state(n_state, size(p_id))`. `create_material` stores the soil model, `assign_particles` builds the lists and fills in the starting state. Particles have `mat(np)`, 1 unless changed. fortMPM now depends on `../critical-soil-models`. 4 new tests, 71 in all, pass with both compilers. The stress loop is not written yet.
- #decided *Stress stays with the particles* (user's leaning, agreed). Every particle has six stresses, so nothing is wasted, and the grid forces, plots and energies use it whatever the material. State is only used by the soil model.
- #question *Change critical-soil-models so that state is not loaded and unloaded* (user, 2026-12-26). Under discussion.
  - Why it is this way: `snapshot` and `restore` were made for the integrator, which tries a hardening step and may have to undo it, without knowing what a model's state is (`csm_model.f90`, `ARCHITECTURE.md`). And one model object per material point suits element-driver, which restarts an iteration by copying the whole object.
  - The guide already plans the other way for MPM: state passed explicitly, with the caller owning the storage.
  - #proposed `call integrate_stress(model, sig, state, deps, method)`: `state` is an argument like `sig`, and `model` holds parameters only and is not changed. Then undoing a step is `state = saved`, `snapshot` and `restore` go, one model can serve all threads, and each model reports `n_state` and its starting state.
  - Still there: turning the numbers into names (`state%c`) inside a model, and back. Small copies without allocation, but more often than now. To be timed.
  - Affected: element-driver (`ed_csm_model.f90` and tests), csm-testing (studies that set `model%state`), csm-analysis (one example), critical-soil-models' own tests and demo, later the `sciml` branch. They use the folder directly, so they break at once and must be changed together. Not affected: the UMAT interface, so also Incremental_Driver.
- #decided (2026-12-26, user) *State is an argument in critical-soil-models:* `integrate_stress(model, sig, state, deps, method)`. The model holds parameters only. `model%n_state()` gives the count and `model%initial_state(state)` the starting state. `snapshot`, `restore`, `mcss_load_state` and `mcss_save_state` are gone.
  - The implicit integrator was committed first (`5479975`, branch `architecture-prototype`). This change and the C interface (`sciml-capi`) are merged into `architecture-prototype` and pushed.
  - Its 78 tests pass with gfortran and LFortran. Compared with the old version in a small timing program: the same stresses to the last digit, and between 5% slower and 20% faster per call.
  - element-driver's wrapper now holds the state next to the model; csm-testing and the csm-analysis example were changed to match.
- *Done (2026-12-26), was an exercise:* the body of `update_stress` in `src/mpm_material.f90`. Checked in a scratch copy: with it, the soil column (sudden, $nu = 0.3$, $G = 5.714$ MPa) gives the same −339.889 kPa and 87.902 mm as before, with both compilers, and a sideways to vertical stress ratio of 0.4286.
- *The stress update* (2026-12-26). The user's first version passed `state(:, p_i)`. #insight It is `state(:, i)`: `sig` and `deps` have a column for every particle, but `state` only for the particles of its own material. If material 2 owns particles 2, 4 and 5, particle 5 is column 3.
  - `update_stress(materials, deps, method, sig, iparams)`: the caller chooses the integration method (user). `iparams` is optional; its `ftol` is a stress, so it depends on the units.
  - With linear elastic soil, `soil_column` prints the same results as with `update_stress_elastic`.
  - The cutting plane is inaccurate for a large step: 20% shear at once gave $-50.6$ kPa instead of $37.4$; in 101 steps it gave $37.4$.
- #decided (2026-12-26, user) *The loop over the particles runs in parallel*, with OpenMP and `schedule(dynamic, 64)` (#superseded the same day by `do concurrent`, see below). 200 000 Mohr-Coulomb particles, half of them yielding, 10 updates, 14 threads: gfortran 2.84 s to 0.44 s, LFortran 1.55 s to 0.30 s, same results. With equal blocks (`static`), gfortran only reached 1.1 s, because particles that yield take longer.
  - LFortran needed the `declare target` lines removed from our `fortnum` fork (commit `635a012`).
- #question (user, 2026-12-26) *Why not `do concurrent`, for portability?* It is the better goal for GPUs, but gfortran 15.2 runs it in one thread (tested), and everything called inside must be `pure`, which `integrate_stress` is not.
  - *Measured again (2026-12-26)*, now that `euler_substep` is pure: 200 000 Mohr-Coulomb particles, half yielding, 10 updates, up to 14 threads, best of 3. All the stresses are identical.
    #table(
      columns: 4,
      table.header([*Compiler*], [*Serial*], [*OpenMP, `dynamic, 64`*], [*`do concurrent`*]),
      [gfortran 15.2], [0.93 s], [0.18 s], [0.97 s],
      [LFortran], [0.50 s], [0.09 s], [0.14 s],
    )
  - gfortran still runs `do concurrent` in one thread, also with `-ftree-parallelize-loops=14`. LFortran runs it in parallel with `--openmp`.
  - #question (user) *Can `do concurrent` really not share the work out?* The standard has no scheduling option; the compiler decides. LFortran's time matches OpenMP with equal blocks (`static`): 0.13 to 0.14 s both, against 0.09 s for `dynamic, 64`. Dealing the particles out by hand (1, 15, 29, ...) so that every block has the same mix did not help: 0.13 to 0.17 s. So the uneven particles alone don't explain the gap. Likely cause (not tested by itself): this laptop's cores run at 4.9, 3.8 or 2.1 GHz (Core Ultra 7 165U), so with equal blocks the fast cores wait for the slow ones. On a machine with equal cores the gap may be smaller.
  - At the time `integrate_stress` was not pure, so the test called `euler_substep` directly.
  - #decided (2026-12-26, user) *`do concurrent` for the stress update*, for portability. We can go back to OpenMP if needed: replace the loop header by `!$omp parallel do private(i, p_i) schedule(dynamic, 64)` and `do i = 1, ...`. Cost today: gfortran runs on one thread (0.97 s against 0.2 s), LFortran takes about 1.6 times as long as with OpenMP.
  - #question (user) *How can `update_stress` separate the call trees? Doesn't everything have to be pure?* Yes, all the way down. gfortran checks it when compiling; LFortran accepts an impure call without a word (tested), so `pixi run test-gfortran` is the check. An impure `integrate_stress` cannot be called there at all; it could only be bypassed, with one loop per method. #decided (user) Not that: one loop, and `integrate_stress` made pure. For this the implicit method and fortnum moved to the branch `implicit-return` of critical-soil-models, and the cutting-plane warning became an output (`n_reversed`). See "Implicit return" in its theory manual.
- #decided (2026-12-26, user) *Pixi instead of conda*, here and in other projects from now on. `pixi.toml` lists the tools, flags and tasks; `scripts/activate.sh` finds the LFortran development build.
- #decided (2026-12-26, user) *Status codes for the stress update.* The integrators in critical-soil-models return an integer per increment, 0 = `CSM_OK`; `status_message` gives the text.
  - `update_stress(materials, deps, method, sig, iparams, status, codes)`: a failed particle keeps its old stress and state, and the others are updated. `codes(np)`, optional, has the code of every particle; `status` is described below.
  - `soil_column` counts the failures and prints the first one. #proposed Results after a failure need a second look: the particle has deformed without its stress changing.
  - #question (user) *Which format, LAPACK's or fortnum's?* LAPACK's: a plain integer, with named constants. fortnum returns a derived type with the message in it, which is more detail but too much to keep for every particle.
- #decided (2026-12-26, user) *One way of handling errors in fortMPM:* `src/mpm_status.f90`, the only file in `src` that stops the program.
  - The routines a model calls (`create_grid`, `create_particles`, `step_motion`, `assign_particles`, `update_stress`) have an optional argument `type(mpm_status_t) :: status`: code, first failed particle, number of failed particles, message. Without it the program stops with that message.
  - Inside loops over particles only integers are set. The message is made once, after the loop.
  - Wrong input is found before anything changes. When a particle leaves the grid, the step is not undone. The next step refuses to start.
  - #insight `is_inside` was true for NaN, because `.not. (xp < x0 .or. xp > ...)` is true when every comparison fails. A run that blew up passed the check. Now `xp >= x0 .and. xp <= ...`, with a test.
- #decided (2026-12-26, user) *Units: kPa, kN, m, s and tonnes.* Consistent, because 1 t #sym.times 1 m/s#super[2] = 1 kN; density becomes 1.8 t/m#super[3]. Some constants in critical-soil-models assume kPa. The soil column and free fall examples use them; the bar examples have no units.
- *Dependent codes, before and after the state change (2026-12-26, gfortran).* The same output: element-driver's 35 tests and its Mohr-Coulomb triaxial example, and all four csm-testing studies. The softening triaxial example, in element-driver and in csm-analysis, stops with the same error in both versions, so not because of this change.
- #decided (2026-12-26, user) *Our own fork of fortnum:* https://github.com/CriticalSoilModels/fortnum. Its `main` is upstream's newest (`e278cf1`) without the line `openmp = "*"`, and critical-soil-models pins it. To update: in `../fortnum`, merge `upstream/main` into `main`, push, then change `rev` in critical-soil-models' `fpm.toml`. If upstream changed the neighbouring line, `fpm.toml` conflicts: keep theirs, without `openmp`. critical-soil-models' tests pass with both compilers on the newest version.
- #todo critical-soil-models' `main` on GitHub has 47 commits that `architecture-prototype` lacks, with NorSand and strain-rate Mohr-Coulomb models written for an older interface, and CI. They conflict and must be brought together by hand.
- #todo (2026-12-30, user) `fortMPM-analysis/example/soil_models/soil_collapse.f90` and `fortMPM-analysis/example/apic/apic_soil_collapse.f90` temporarily zero `soil%sig` on failed low-pressure particles (`mean stress > -p_loose`, `p_loose = 0.5 kPa`) as a stand-in for a tension cut-off / cone-apex return. Remove this workaround in both examples once `mcss_model` in `critical-soil-models` implements a proper tension cut-off.

== Automatic differentiation (forward and reverse mode) <sec-ad>

- #decided (2026-12-30, user) *Target both forward-mode and reverse-mode (adjoint) AD* across `fortMPM` and `critical-soil-models`, keeping the core solver kernels AD-ready rather than rewriting in Python or Julia.
- *Toolchain options (status as of late 2026):*
  - *Primary path — Enzyme (LLVM IR):* Works with LLVM-based Fortran frontends (`flang`, `LFortran`, `ifx`) in both forward and reverse mode. Teams (e.g., Pasteur Labs / Tesseract) have demonstrated `LFortran` + Enzyme wrapped into JAX/PyTorch for multi-step inverse problems. Active rough edges in Enzyme are reverse-mode polymorphism (`class(...)` / vtables), `flang` runtime wrappers around assumed-shape descriptors / `matmul`, and LLVM plugin flag churn across releases. Manage pre-AD optimization levels carefully (aggressive `-O3` before AD can cancel terms and trigger artifacts).
  - *Fallback — Tapenade (source-to-source):* Most mature Fortran tangent/adjoint generator, with built-in binomial checkpointing (`!$AD BINOMIAL-CKP`) for long time loops. Prefers non-OOP Fortran; no LLVM plugin dependency.
  - *Lightweight forward mode — dual numbers:* ~100 lines of pure Fortran, works on every compiler with zero external tooling. Practical for small parameter counts (3--8 soil parameters from a BlueDrop / CPT curve, or exact yield-surface gradients $partial f \/ partial bold(sigma)$ in `critical-soil-models`), not suited for high-dimensional reverse-mode problems.
- *AD-readiness design constraints for `fortMPM`:*
  - Already satisfied in the hot solver kernels (`mpm_shape`, `mpm_transfer`, `mpm_apic`, `mpm_force`, `mpm_grid`, `mpm_g2p`, `mpm_strain`, `mpm_bbar`, `mpm_stress`): `pure`, plain arrays, explicit loops, no global mutable state, no I/O, no `matmul`, no `class(...)`.
  - *Polymorphism gap:* `material_t%model` is `class(csm_model_t)` inside `update_stress`. When differentiating through constitutive updates with Enzyme (especially reverse mode) or Tapenade, add a concrete, non-polymorphic stress-update entry point that bypasses `class(csm_model_t)` dispatch.
  - *Long explicit time loops (reverse mode):* Full reverse-mode differentiation of tens of thousands of explicit steps requires checkpointing (e.g., store snapshots every $K$ steps and replay windows) so memory stays bounded.
