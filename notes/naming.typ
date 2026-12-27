#import "template.typ": *

= Names and conventions <ch-naming>

Started 2026-12-25. The list of variable names in fortMPM and the rules behind them. Update it whenever a name is added or changed.

- #decided (2026-12-25, user) Stress and strain names follow `critical-soil-models/CONVENTIONS.md` (CSM below), and so does the use of upper and lower case, in general.

== Rules

#table(
  columns: (1.5fr, 2.6fr, 1.7fr),
  table.header([*What*], [*Rule*], [*Example*]),
  [Variables, procedures], [Lower case with underscores], [`grid_mass`, `update_grid`],
  [Symbols that are capitals in the literature], [Capital, as in CSM], [`F`, `G`, `K`],
  [Constants], [Upper case], [`MAX_SHP`, `DEG_TO_RAD`],
  [Precision kind], [Lower case, the exception in both codes], [`wp`],
  [Types], [End in `_t`], [`grid_1d_t`],
  [Modules], [Start with `mod_mpm_`], [`mod_mpm_shape`],
  [Logicals], [Start with `is_` or `has_`], [`is_fixed`],
  [Increment], [`d` in front], [`deps`, `dsig`],
  [Partial derivative], [`d..._by_d...`], [`dshp_by_dx`, `dF_by_dsig`],
  [Grid array], [Starts with `grid_`], [`grid_vel`],
  [Particle array], [Ends in `p`, except stress and strain], [`xp`, `vp`, but `sig`],
  [Sign], [Tension positive, also for mean stress and pore pressure], [],
)
All of these are applied in the code (2026-12-25).

== Counters and sizes

#table(
  columns: (1fr, 4fr),
  table.header([*Name*], [*Meaning*]),
  [`p_i`], [Which particle, in a loop],
  [`n_i`], [Which node, in a loop over the whole grid],
  [`n_id`], [ID of the furthest left node a particle feels],
  [`n_id_x`, `n_id_y`], [The same in 2D, one per direction: column and row of the bottom left node. `n_id_z` in 3D],
  [`n_id_right`], [ID of the furthest right node it feels, `n_id + n_shp - 1`],
  [`a`], [Which of those nodes, from 1 to `n_shp`, in a loop. It is node `n_id + a - 1`],
  [`n_shp`], [Number of nodes a particle feels: 2 linear, 3 quadratic],
  [`MAX_SHP`], [Largest `n_shp` of any basis; size of the local arrays],
  [`nn`, `np`], [Number of nodes, ghosts included; number of particles],
  [`n_x`, `n_y`], [In 2D: nodes in a row and in a column, ghosts included. `nn` is `n_x*n_y`],
  [`n_cells`], [Number of cells in the domain; one per direction in 2D],
  [`node_min`, `node_max`], [Nodes at the ends of the domain, in the grid type],
  [`ghost`, `wall`, `mirror`], [Lists in the grid type: `ghost(k)` is behind `wall(k)` and mirrors `mirror(k)`],
)

== Grid and shape functions

#table(
  columns: (1.4fr, 3.6fr),
  table.header([*Name*], [*Meaning*]),
  [`x_node_1`, `h`], [Position of node 1, a ghost if there are any; node spacing],
  [`x_min`, `x_max`], [Ends of the domain, without ghosts],
  [`basis`], [Which shape functions to use, `BASIS_LINEAR` or `BASIS_QUADRATIC`. Always the argument after `nn`],
  [`shp`, `dshp_by_dx`], [Shape functions $N$ and their gradients],
  [`shp_x`, `dshp_by_dx`, `shp_y`, `dshp_by_dy`], [In 2D: the 1D ones in each direction. `shp_z`, `dshp_by_dz` in 3D],
  [`dshp`], [In 2D: gradients in all directions together, `dshp(1, a)` in $x$ and `dshp(2, a)` in $y$],
  [`r`], [Distance from the middle node to the particle, divided by `h`],
  [`grid_mass`, `grid_mom`], [Nodal mass and momentum],
  [`grid_f_int`, `grid_f_ext`, `grid_f`], [Nodal force: internal, external, total],
  [`grid_acc`, `grid_vel`], [Nodal acceleration, and velocity at the end of the step],
  [`is_fixed`], [True where a node is held still; in 2D one flag per direction, `is_fixed(2, nn)`],
  [`normal`], [In 2D: direction through the wall, 1 is $x$ and 2 is $y$],
  [`min_mass`], [Nodes at or below this mass count as empty],
  [`dt`, `flip_fraction`], [Time step; 0 is PIC and 1 is FLIP],
)

== Particles and stress

#table(
  columns: (1.3fr, 1.2fr, 2.6fr),
  table.header([*Name*], [*Before 2026-12-25*], [*Meaning*]),
  [`xp`, `vp`, `mp`], [same], [Position, velocity, mass],
  [`volp`, `fp`], [same], [Volume, external force],
  [`sig`], [`sigp`], [Stress. In 2D and 3D `sig(6, np)`, order 11, 22, 33, 12, 13, 23],
  [`eps`], [`epsp`], [Total strain],
  [`deps`], [`depsp`], [Strain increment],
  [`eps_p`, `eps_e`], [not used yet], [Plastic and elastic strain (CSM)],
  [`p`, `q`, `lode_angle`], [not used yet], [Mean stress, deviatoric stress, Lode angle (CSM)],
  [`stiff_e`, `stiff_ep`], [not used yet], [Elastic and elastoplastic stiffness (CSM)],
  [`p_w`], [not used yet], [Pore water pressure],
  [`def_grad`], [not used yet], [Deformation gradient],
)
Inside the types the names have no prefix or suffix: `grid%mass`, `particles%x`, `particles%sig`. Velocity is `vel` in both types, and never `v`, which is too close to `vol`.

== Conflicts with critical-soil-models <sec-naming-conflicts>

#callout("Fortran ignores case", orange)[`F` and `f` are the same variable. Capitals help the reader, but they never keep two names apart.]

+ *`epsp` against `eps_p`.* Ours was the total strain of a particle, theirs is the plastic strain. One underscore apart, and the compiler cannot notice a mix-up. The same for `depsp` and `deps_p`.
  #decided (2026-12-25, done) Drop the `p` from stress and strain: `sig`, `eps`, `deps`.
+ *Constants.* Ours are lower case, CSM uses capitals and a group name (`INTEGRATION_EULER`). #decided (2026-12-25, done) `BASIS_LINEAR`, `BASIS_QUADRATIC`, `MAX_SHP`, all in `src/mpm_constants.f90`. (`N_GHOST` was removed on 2026-12-26.)
+ *Types.* CSM ends every type in `_t`. #decided (2026-12-25, done) `grid_1d_t`, `particles_1d_t`.
+ *`F` has three meanings:* yield function (CSM), deformation gradient, and force. #proposed Keep `F` for the yield function, write `def_grad`, and give a force a longer name such as `f_ext`.
+ *`p` has three meanings:* mean stress (CSM), pore pressure, and particle. #proposed `p` only for mean stress, `p_w` for pore pressure, `p_i` for the particle.
+ *Same letter in two cases:* `H` (hardening modulus) and `h` (node spacing); `G` (shear modulus) and `g` (gravity); `K` (bulk modulus) and `k` (loop counter or permeability). Harmless in separate routines, a clash in one.
  #proposed `GRAVITY` for gravity, `perm` for permeability, and no `H` or `K` in a routine that has `h` or `k`.

No conflict: `sig`, `eps`, `deps`, the `_by_d` rule, the `mod_` prefix, `is_` for logicals, `wp`, and tension positive.

- *2D* (user, 2026-12-27): names must leave room for axisymmetric problems. `_2d` is for code that works for any 2D problem; code that is only right in plane strain ends in `_plane_strain`. Not `_ps`, which could also mean plane stress. The axisymmetric versions will end in `_axisym` (#proposed).
