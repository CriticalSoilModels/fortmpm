# fortMPM

A material point method (MPM) code in modern Fortran, written step by step to understand the method and to grow
into a research tool. The first target is a 1D explicit code; the longer-term target is the impact of a
portable free fall penetrometer on the seabed, and flume-scale waves and sediment.

The code is general: material models plug in through the stress update, which only sees a strain increment.

## Status

1D, linear shape functions, USL and MUSL, PIC, FLIP or a blend. Verified on a vibrating bar against the exact
solution, with an energy budget.

## Build and test

Needs [fpm](https://fpm.fortran-lang.org). LFortran is the main compiler, gfortran the second opinion.

```sh
fpm test
fpm run --example vibrating_bar      # writes a CSV and plots to output/vibrating_bar/
fpm run --example free_fall          # writes a CSV and an animation to output/free_fall/
FPM_FC=gfortran fpm test --profile debug
```

## Notes

`notes/fortmpm.typ` (compiled to `notes/fortmpm.pdf`) holds the design decisions, a comparison of MPM variants,
and the tutorial log: each step's questions, answers, mistakes and code reviews, kept as a working notebook.

## License

BSD-3-Clause.
