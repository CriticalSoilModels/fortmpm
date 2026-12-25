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
  [Constants], [Upper case], [`DEG_TO_RAD`],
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
The rules for constants, types and particle stress and strain are not applied in the code yet: see the conflicts below.

== Counters and sizes

#table(
  columns: (1fr, 4fr),
  table.header([*Name*], [*Meaning*]),
  [`p_i`], [Which particle, in a loop],
  [`n_i`], [Which node, in a loop over the whole grid],
  [`n_id`], [ID of the furthest left node a particle feels],
  [`n_id_right`], [ID of the furthest right node it feels, `n_id + n_shp - 1`],
  [`a`], [Which of those nodes, from 1 to `n_shp`, in a loop. It is node `n_id + a - 1`],
  [`n_shp`], [Number of nodes a particle feels: 2 linear, 3 quadratic],
  [`max_shp`], [Largest `n_shp` of any basis; size of the local arrays],
  [`nn`, `np`], [Number of nodes, number of particles],
  [`n_cells`], [Number of cells],
)

== Grid and shape functions

#table(
  columns: (1.4fr, 3.6fr),
  table.header([*Name*], [*Meaning*]),
  [`x0`, `h`], [Position of node 1, node spacing],
  [`basis`], [Which shape functions to use, `linear` or `quadratic`. Always the argument after `nn`],
  [`shp`, `dshp_by_dx`], [Shape functions $N$ and their gradients],
  [`r`], [Distance from the middle node to the particle, divided by `h`],
  [`grid_mass`, `grid_mom`], [Nodal mass and momentum],
  [`grid_f_int`, `grid_f_ext`, `grid_f`], [Nodal force: internal, external, total],
  [`grid_acc`, `grid_vel`], [Nodal acceleration, and velocity at the end of the step],
  [`is_fixed`], [True where a node is held still],
  [`min_mass`], [Nodes at or below this mass count as empty],
  [`dt`, `flip_fraction`], [Time step; 0 is PIC and 1 is FLIP],
)

== Particles and stress

#table(
  columns: (1.3fr, 1.2fr, 2.6fr),
  table.header([*Now*], [*Proposed*], [*Meaning*]),
  [`xp`, `vp`, `mp`], [same], [Position, velocity, mass],
  [`volp`, `fp`], [same], [Volume, external force],
  [`sigp`], [`sig`], [Stress. In 2D and 3D `sig(6, np)`, order 11, 22, 33, 12, 13, 23],
  [`epsp`], [`eps`], [Total strain],
  [`depsp`], [`deps`], [Strain increment],
  [], [`eps_p`, `eps_e`], [Plastic and elastic strain (CSM)],
  [], [`p`, `q`, `lode_angle`], [Mean stress, deviatoric stress, Lode angle (CSM)],
  [], [`stiff_e`, `stiff_ep`], [Elastic and elastoplastic stiffness (CSM)],
  [], [`p_w`], [Pore water pressure],
  [], [`def_grad`], [Deformation gradient],
)
Inside the types the names have no prefix or suffix: `grid%mass`, `particles%x`, `particles%sig`.

== Conflicts with critical-soil-models <sec-naming-conflicts>

#callout("Fortran ignores case", orange)[`F` and `f` are the same variable. Capitals help the reader, but they never keep two names apart.]

+ *`epsp` against `eps_p`.* Ours is the total strain of a particle, theirs is the plastic strain. One underscore apart, and the compiler cannot notice a mix-up. The same for `depsp` and `deps_p`.
  #proposed Drop the `p` from stress and strain: `sig`, `eps`, `deps`.
+ *Constants.* Ours are lower case, CSM uses capitals and a group name (`INTEGRATION_EULER`). #proposed `BASIS_LINEAR`, `BASIS_QUADRATIC`, `MAX_SHP`.
+ *Types.* CSM ends every type in `_t`. #proposed `grid_1d_t`, `particles_1d_t`.
+ *`F` has three meanings:* yield function (CSM), deformation gradient, and force. #proposed Keep `F` for the yield function, write `def_grad`, and give a force a longer name such as `f_ext`.
+ *`p` has three meanings:* mean stress (CSM), pore pressure, and particle. #proposed `p` only for mean stress, `p_w` for pore pressure, `p_i` for the particle.
+ *Same letter in two cases:* `H` (hardening modulus) and `h` (node spacing); `G` (shear modulus) and `g` (gravity); `K` (bulk modulus) and `k` (loop counter or permeability). Harmless in separate routines, a clash in one.
  #proposed `GRAVITY` for gravity, `perm` for permeability, and no `H` or `K` in a routine that has `h` or `k`.

No conflict: `sig`, `eps`, `deps`, the `_by_d` rule, the `mod_` prefix, `is_` for logicals, `wp`, and tension positive.
