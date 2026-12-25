#import "template.typ": *

= Benchmark tests <ch-benchmarks>

Started 2026-12-24. Relatively simple tests for checking an MPM implementation, who has run them, and what they say. Then
what the SPH community runs.

*How this was made.* The text of 87 MPM documents in the Zotero library was searched for each test, and the relevant
passages were read; almost none were read in full. "Run by" lists examples, not everyone.
Entries marked #sym.dagger are from general knowledge and have not been checked against a source.

*Verification or validation?* Verification asks whether the equations are solved correctly (compare with an exact
solution). Validation asks whether they are the right equations (compare with an experiment). Do them in that order.

== What the sources recommend

- *Kamojjala, Brannon, Sadeghirad, Guilkey (2015)*, _Verification tests in solid mechanics_,
  #link("https://doi.org/10.1007/s00366-013-0342-x")[10.1007/s00366-013-0342-x]. The closest thing to a standard set, illustrated
  with MPM: patch tests of frame indifference and traction boundaries first, then two large-deformation problems with
  manufactured solutions. #todo Only descriptions of it were read; it is behind a paywall and not in Zotero.
- *Brannon, Kamojjala, Sadeghirad (2011)*, _Establishing credibility of particle methods through verification testing_
  (#link("https://csm.mech.utah.edu/content/wp-content/uploads/2012/03/VerificationMMS.pdf")[PDF], read). Particle methods, unlike
  FEM, have no agreed basic tests. They must still pass patch tests, convergence and frame indifference, plus tests with
  massive deformation, which is what they are for. Traction boundaries need their own test.
- *Nguyen, de Vaucorbeil, Bordas (2023)*, the MPM book, #link("https://doi.org/10.1007/978-3-031-24070-6")[10.1007/978-3-031-24070-6].
  + First 2D test: two elastic disks colliding. No boundary conditions, no plasticity, and the stress must be exactly zero
    before contact; if not, the shape function gradients are wrong.
  + Use _very fine_ grids in convergence tests: coarse ones hide the divergence of many MPM variants (they credit Gong 2015).
  + Do not use an error averaged over all time steps: it can seem to converge just by taking smaller steps.
- *Bui and Nguyen (2021)*, SPH review, #link("https://doi.org/10.1016/j.compgeo.2021.104315")[10.1016/j.compgeo.2021.104315]. One of
  the first tests of a soil model in the code should be *simple shear*, compared with a single-element integration of the same
  model. Compare with FEM at small deformation (bearing capacity, slope stability) before trusting large deformation.
- *Li (2023)*, PhD thesis on spudcan penetration, #link("https://doi.org/10.26182/D5XZ-TR76")[10.26182/D5XZ-TR76]. Run triaxial
  and oedometer tests twice: feed the strain path straight into the soil model (the reference answer), then simulate
  the test with MPM. The difference is the error of the MPM code.
- *Fern et al. (2019)*, the Anura3D book. Real landslides are too uncertain to validate a code; use simple, well-defined experiments,
  such as the granular column collapse.
- *Alsardi, Yerro, Long (2026)*, #link("https://doi.org/10.1016/j.compgeo.2025.107743")[10.1016/j.compgeo.2025.107743]. Test at
  large strain with refinement: quadratic B-splines diverge there, cubic do not.

== MPM tests

=== 1D: can be run now, or nearly

#table(
  columns: (1.2fr, 1.7fr, 1.5fr, 1.5fr),
  table.header([*Test*], [*What it checks*], [*Compare with*], [*Run by*]),
  [Vibrating bar], [Time stepping, energy, cell crossing], [Exact, small strain], [Tielen 2016; Moutsanidis et al. 2020; Nguyen et al. 2023. *Done here*],
  [Manufactured bar, $u = G sin(pi X) sin(c pi t)$], [Convergence at _large_ strain, with an exact answer], [Exact by design; $G = 10^(-4)$ and $0.05$], [Nguyen et al. 2023; de Vaucorbeil et al. 2020],
  [Column under its own weight], [Gravity, stress profile, crossing at large settlement], [Exact], [Bardenhagen and Kober 2004; Tielen 2016; Coombs et al. 2018; Alsardi et al. 2026],
  [Oedometer (1D compression)], [Traction boundary, stress oscillations, soil model], [$sigma = M epsilon$ for elastic; strain-driven integration for soil], [Beuth 2012; Li 2023],
  [Step load on a column], [Wave speed, reflection, ringing], [Fourier series], [Fern et al. 2019, Ch. 20; Alsardi et al. 2026],
  [Two bars colliding], [Contact, shock], [Stress $rho c v \/ 2$ for equal bars closing at speed $v$#sym.dagger], [Li, Lian et al. 2023 (symmetric rods)],
  [Rigid piston on an elastic bar], [Prescribed motion on a fixed grid], [$M ln(1 - epsilon)$, uniform], [MPM Workshop 2026 challenge, see @sec-piston],
  [Terzaghi consolidation], [Two-phase coupling], [Terzaghi series], [Yerro 2015; Sung et al. 2023; Xie et al. 2024],
  [Large-strain consolidation], [Two-phase at large strain], [Xie and Leo 2004 (Gibson theory)], [Martinelli and Galavi 2022],
)

- #insight The manufactured bar is what our large bar lacks: at $v_0 = 0.5$ we compare with a small-strain solution that is
  only approximate. A body force chosen to make a given motion exact removes that doubt. `f_ext` can already apply it.
- #insight Beuth (2012) found severe stress oscillations in the oedometer when integrating with the material points, and not
  with Gauss integration of filled elements. So even this simple test shows integration error.
- Traction boundaries are a known weak point. Remmerswaal, Vardon, Hicks (2024),
  #link("https://doi.org/10.1016/j.compgeo.2024.106494")[10.1016/j.compgeo.2024.106494], compared four ways to apply them
  and found none both accurate and generally applicable in standard MPM.

=== Axisymmetric, 2D and 3D

#table(
  columns: (1.2fr, 1.7fr, 1.5fr, 1.5fr),
  table.header([*Test*], [*What it checks*], [*Compare with*], [*Run by*]),
  [Rigid rotation of a stressed block], [Objective stress rate], [Stress turns with the block, invariants constant], [Part of the frame indifference patch tests, Kamojjala et al. 2015],
  [Two elastic disks], [First 2D test, energy, contact], [Zero stress before contact; energy], [Sulsky et al. 1994; Nguyen et al. 2023; Huo et al. 2025],
  [Simple shear], [Soil model, shear strain, rotation], [Strain-driven integration], [SPH: Zhao et al. 2019, in Bui and Nguyen 2021],
  [Triaxial], [Soil model, confining pressure on a moving boundary], [Strain-driven integration; laboratory data], [Li 2023; SPH: Zhao et al. 2019],
  [Generalized vortex], [Large shear with rotation, convergence], [Exact by design], [Brannon et al. 2011; Nguyen et al. 2023; *also SPHERIC test 24*],
  [Cantilever beam], [Bending, large rotation], [FEM], [Sadeghirad et al. 2011; Iaconeta et al. 2017],
  [Disk rolling on an incline], [Frictional contact: stick and slip], [Exact, below], [Bardenhagen et al. 2000, 2001; Iaconeta et al. 2017; Nguyen et al. 2023],
  [Taylor bar], [Fast impact, large plastic strain], [Experiment: final length, bulge, diameter], [Sulsky and Schreyer 1996; Ma et al. 2009; de Vaucorbeil et al. 2020; Zhang et al. 2024],
  [Cook's membrane], [Volumetric locking], [Published values], [Iaconeta et al. 2019; Telikicherla (dissertation)],
  [Strip or square footing], [Locking, plasticity, penetration], [Plasticity limit loads], [Coombs et al. 2018; Martinelli and Galavi 2022; Alsardi et al. 2026],
  [Granular column collapse], [Flow, friction, free surface], [Experiments: run-out against aspect ratio], [Fern et al. 2019, Ch. 9; Iaconeta et al. 2017 (cohesive)],
  [Dam break], [Fluid, free surface], [Experiments], [Martinelli and Galavi 2022; Chandra et al. 2024],
)

*Disk rolling on an incline* (rigid disk, from rest, friction $mu$, slope $theta$, for the centre; Nguyen et al. 2023 after Bardenhagen et al.
2000):
$ x(t) = x_0 + cases(
    1/2 g t^2 (sin theta - mu cos theta) & "slip, if" tan theta > 3 mu,
    1/3 g t^2 sin theta & "stick, if" tan theta <= 3 mu,
  ) $
#confusion The book (Nguyen et al. 2023, eq. 8.38) has $3.5 mu$ as the limit. The original paper, Bardenhagen et al. (2000), has
$3 mu$, and so does a check by hand: rolling needs a friction force $1/3 m g sin theta$, and at most $mu m g cos theta$ is
available. $3.5 mu$ is the limit for a sphere.

*Taylor bar* (OFHC copper, $L_0 = 25.4$ mm, $D_0 = 7.6$ mm, $190$ m/s, after Johnson and Holmquist 1988). Results in Ma, Zhang, Qiu
(2009), #link("https://doi.org/10.1016/j.ijimpeng.2008.07.001")[10.1016/j.ijimpeng.2008.07.001]. Error is the mean relative error of the
three lengths:
#table(
  columns: 5,
  table.header([], [Length (mm)], [Diameter (mm)], [Bulge (mm)], [Error]),
  [Experiment], [16.2], [13.5], [10.1], [],
  [MPM], [16.3], [13.0], [9.6], [0.031],
  [FEM], [16.3], [13.2], [10.1], [0.009],
  [SPH, two settings], [15.4, 15.5], [15.6, 14.7], [9.9, 10.0], [0.075, 0.047],
)
It needs a Johnson-Cook metal model and an equation of state, which are of no use for soil. Its geotechnical relative is a soil cylinder
hitting a rigid surface (below), which would use critical-soil-models.

== SPH tests

=== SPHERIC, the SPH community's list

#link("https://www.spheric-sph.org/validation-tests")[SPHERIC] keeps 24 numbered cases, some with data files. Most are fluids. Relevant here:
- *Test 24, manufactured torsional deformation:* the vortex problem above, proposed by Brannon et al. (2011) _for MPM_ and since used in SPH.
  The one test both communities have in common, so results can be compared directly.
- *Test 1, oscillating drop* under a central force: exact solution, no walls. Recommended there as a basic, long-running test.
- *Tests 8 and 22, Gresho-Chan and Taylor-Green vortices:* lost angular momentum and dissipation show directly. Baumgarten and Kamrin
  (2023), #link("https://doi.org/10.1002/nme.7217")[10.1002/nme.7217], run the Taylor-Green vortex in MPM to measure integration errors.
- *Tests 2 and 5, dam breaks* (3D with data; over a wet bed). *Test 10, sloshing.*
- *Test 7, landslide-generated waves:* granular slide into water, with measured waves. Close to the long-term flume goal.

=== SPH for solids

#table(
  columns: (1.2fr, 1.7fr, 2.2fr),
  table.header([*Test*], [*What it checks*], [*Run by*]),
  [Oscillating plate or beam], [Bending, dissipation; has a theoretical solution], [Gray et al. 2001; Wu et al. 2022 (#link("https://arxiv.org/abs/2212.00753")[2212.00753]); Zhang et al. 2024 (#link("https://arxiv.org/abs/2409.11474")[2409.11474])],
  [Wave in a cable], [Wave speed; exact solution], [Zhang et al. 2021 (#link("https://arxiv.org/abs/2102.04898")[2102.04898])],
  [Colliding rubber rings], [Tensile instability: rings must bounce, not break up], [Gray et al. 2001; Zhang et al. 2024],
  [Bending and twisting columns], [Large 3D bending and torsion], [Zhang et al. 2021; Wu et al. 2022; Rahimi and Moutsanidis 2026 (#link("https://arxiv.org/abs/2602.15149")[2602.15149])],
  [Spinning plate], [Rotation, angular momentum], [Zhang et al. 2024],
  [Taylor bar, round and square], [Plastic impact], [Zhang et al. 2024; Ma et al. 2009],
)

=== SPH for soil

- *Simple shear* and *triaxial* (Zhao et al. 2019, in Bui and Nguyen 2021). The triaxial sample is 25 mm by 100 mm at 50 and 100 kPa
  confinement, which tests a constant pressure on a moving surface.
- *Granular column collapse*, the standard large-deformation test: aluminium bars in 2D, aspect ratios from 0.25 to 10 (Bui and Nguyen
  2021). Also dry sand, plane strain and axisymmetric, and the force on a wall (Borja group 2018,
  #link("https://doi.org/10.1007/s11440-018-0700-3")[10.1007/s11440-018-0700-3]).
- *Footing and slope* against FEM (Bui and Nguyen 2021).
- *Soil cylinder hitting a rigid surface*: 5 cm across, 5 m/s, Drucker-Prager, against FEM
  (#link("https://arxiv.org/abs/2405.09654")[2405.09654]). #insight The closest simple test to a penetrometer impact: impact, contact and
  soil plasticity, without a cone.
- Consolidation: none of the SPH sources read here run it. Not searched thoroughly.

=== Can we run them?

- *Same problem, no change:* waves, oscillating beam, vortex, rings, spinning plate, soil cylinder, column collapse, footing. They need 2D,
  not SPH.
- *Rings* target a weakness of SPH. Ma et al. (2009) state that MPM avoids tensile instability, so expect an easy pass; in MPM the rings test
  contact and numerical fracture instead.
- *Fluid tests* (drop, vortices, dam break) need a weakly compressible water model. Later, with part D of the roadmap.

== Proposed order for fortMPM

#proposed All of this is Claude's suggestion.
+ *Now, 1D:* manufactured bar with linear, quadratic and cubic functions; column under its own weight; step load on a column.
+ *1D with soil:* oedometer with critical-soil-models, against strain-driven integration through `element-driver`.
+ *1D contact and water:* two bars or a block on a bar; Terzaghi, then large-strain consolidation.
+ *First 2D:* two elastic disks; rigid rotation of a stressed block; simple shear; generalized vortex.
+ *2D axisymmetric with soil:* triaxial; disk on an incline (plane strain) for friction; footing for locking; soil cylinder impact.
+ *Then* column collapse, and the PFFP against Albatal's chamber tests.

The Taylor bar is optional: well known and easy to compare, but its metal model does not serve the soil work.
