#import "template.typ": *
#show: note.with(
  title: "fortMPM",
  subtitle: [Design, tutorial and discussion notes · started 2026-12-19],
)

This is the working notebook for `fortMPM`, a material point method code for geomechanics in
Fortran. It starts from a copy of the `GeoMPM.jl` notes. Compile it from the repository root with
`typst compile --root . notes/fortmpm.typ`; the chapters are separate files under `notes/` and
are not compiled on their own.

- @ch-design records the design decisions and their status.
- @ch-naming lists the variable names and the naming rules.
- @ch-methods compares the MPM variants and sets the order for implementing them.
- @ch-tutorial is the step-by-step 1D tutorial: questions, answers, exercises and reviews.
- @ch-benchmarks lists standard tests for MPM and SPH, who has run them, and what they recommend.
- @ch-discussion is the dated log of wider discussions: methods, tools and direction.

#outline(depth: 2)

#include "design.typ"
#include "naming.typ"
#include "methods.typ"
#include "tutorial.typ"
#include "benchmarks.typ"
#include "discussion.typ"
