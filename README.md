# fortMPM

A material point method (MPM) solver library in modern Fortran, written step by step to understand the method and to grow
into a research tool.

The code is general and assumes nothing about the material: material models plug in through the stress update, which
only sees a strain increment. Examples, plotting, animations and the cantilever GUI live in the sibling repository
[fortMPM-analysis](../fortMPM-analysis).

## Status

1D and 2D (plane strain), linear and quadratic B-spline shape functions, USL and MUSL, PIC, FLIP or a blend, stress
rotation in 2D/3D, and `critical-soil-models` integration. Verified against exact solutions and an energy budget.

## Units

fortMPM uses m, s, t, kN and kPa. They are consistent: 1 t x 1 m/s2 = 1 kN.

| Quantity | Unit | Example |
|---|---|---|
| Stress, modulus | kPa | 20 MPa is 20000 |
| Density | **t/m3** | water 1.0, steel 7.85; not kg/m3 |
| Gravity | m/s2 | 9.81 |

The solver itself has no units built in, but some constants in critical-soil-models assume kPa.

## Errors

The routines a model calls take an optional argument `status`. Without it, the program stops with a message.

```fortran
type(mpm_status_t) :: status

call map_to_grid(grid, particles, status)
call solve_grid(grid, dt)
call map_to_particles(grid, particles, dt, scheme, flip_fraction, status)
if (status%failed()) then
   print '(a)', trim(status%message)   ! map_to_particles: particle 3 left the grid (2 in total)
   exit
end if
```

## Build and test

[pixi](https://pixi.sh) installs the tools, for Linux. [critical-soil-models](https://github.com/CriticalSoilModels/critical-soil-models)
and [csm-tensors](https://github.com/CriticalSoilModels/csm-tensors) must be in folders next to this one.

```sh
pixi run test                      # with ifx, compiled for speed
pixi run test-debug                # the same with array and other checks
pixi run notes                     # compile notes/fortmpm.pdf
```

Compiler flags are in `fpm.toml`, as profiles that everybody uses: `debug`, `release`, `native` (faster, only for this
processor) and `quick` (a shorter build with LFortran).

The default compiler is ifx (Intel's licence applies); pixi downloads it. Other compilers: `test-lfortran`,
`test-gfortran`. LFortran must be a development build newer than 0.71.0, in `~/opt/lfortran/current` or the folder in
`LFORTRAN_HOME`.

The stress update and particle-to-grid loops use `do concurrent`. ifx and LFortran run them in parallel, and
`OMP_NUM_THREADS` sets the number of threads. gfortran 15.2 runs `do concurrent` on one thread.

## Notes

`notes/fortmpm.typ` (compiled to `notes/fortmpm.pdf`) holds the design decisions, a comparison of MPM variants,
and the tutorial log: each step's questions, answers, mistakes and code reviews, kept as a working notebook.

## License

BSD-3-Clause.
