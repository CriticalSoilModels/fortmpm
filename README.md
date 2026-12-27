# fortMPM

A material point method (MPM) code in modern Fortran, written step by step to understand the method and to grow
into a research tool. The first target is a 1D explicit code.

The code is general and assumes nothing about the material: material models plug in through the stress update, which
only sees a strain increment. Material properties are set in the examples.

## Status

1D, linear shape functions, USL and MUSL, PIC, FLIP or a blend. Verified on a vibrating bar against the exact
solution, with an energy budget.

## Units

fortMPM uses m, s, t, kN and kPa. They are consistent: 1 t x 1 m/s2 = 1 kN.

| Quantity | Unit | Example |
|---|---|---|
| Stress, modulus | kPa | 20 MPa is 20000 |
| Density | **t/m3** | water 1.0, steel 7.85; not kg/m3 |
| Gravity | m/s2 | 9.81 |

The solver itself has no units built in, but some constants in critical-soil-models assume kPa. The bar examples use
made-up numbers without units.

## Errors

The routines a model calls take an optional argument `status`. Without it, the program stops with a message.

```fortran
type(mpm_status_t) :: status

call step_motion(grid, particles, dt, scheme, flip_fraction, status)
if (status%failed()) then
   print '(a)', trim(status%message)   ! step_motion: particle 3 left the grid (2 in total)
   exit
end if
```

## Build and test

[pixi](https://pixi.sh) installs the tools, for Linux. [critical-soil-models](https://github.com/CriticalSoilModels/critical-soil-models)
and [csm-tensors](https://github.com/CriticalSoilModels/csm-tensors) must be in folders next to this one.

```sh
pixi run test                      # with ifx, compiled for speed
pixi run test-debug                # the same with array and other checks
pixi run vibrating_bar             # writes a CSV and plots to output/vibrating_bar/
pixi run soil_column               # soil from critical-soil-models under its own weight, output/soil_column/
pixi run soil_collapse             # 2D: a block of soil slides out, with a GIF in output/soil_collapse/
pixi run soil_column_mc            # the same with Mohr-Coulomb: does it yield? output/soil_column_mc/
```

Every example has a task with its name, which runs it with ifx and the number of threads that was fastest.
`pixi run example NAME THREADS` runs it on another number.

Compiler flags are in `fpm.toml`, as profiles that everybody uses: `debug`, `release`, `native` (faster, only for this processor) and
`quick` (a shorter build with LFortran). For example, in `pixi shell -e ifx`: `scripts/fpm.sh run --profile native --example two_disks`.

`pixi run gui` opens a window for the cantilever: change the mesh, the particles and the stiffness without recompiling. It is
a separate project in `gui/`, so fortMPM itself does not need Qt. It is compiled with LFortran, in its fastest mode.

The examples are grouped by what they test. The names are enough to run them, without the folder.

| Folder in `example/` | Tests | Programs |
|---|---|---|
| `elastic_bar/` | time stepping, energy, particles crossing cells | `vibrating_bar`, `vibrating_bar_wrapped`, `large_bar`; in 2D `cantilever` |
| `contact/` | bodies that touch, through the grid they share | in 2D `two_disks`, `bouncy_castle` |
| `gravity/` | external force | `free_fall`, `soil_column`; in 2D `thrown_block`, `soil_strip` |
| `soil_models/` | soil models from critical-soil-models in a moving column | `soil_column_mc`; in 2D `soil_collapse` |

The default compiler is ifx (Intel's licence applies); pixi downloads it. Other compilers: `test-lfortran`,
`example-lfortran NAME`, `test-gfortran`, `example-gfortran NAME`. LFortran must be a development build newer than 0.71.0,
in `~/opt/lfortran/current` or the folder in `LFORTRAN_HOME`.

The stress update is a `do concurrent` loop. ifx and LFortran run it in parallel, and `OMP_NUM_THREADS` sets the number of
threads. gfortran 15.2 runs it on one thread.

## Notes

`notes/fortmpm.typ` (compiled to `notes/fortmpm.pdf`) holds the design decisions, a comparison of MPM variants,
and the tutorial log: each step's questions, answers, mistakes and code reviews, kept as a working notebook.

## License

BSD-3-Clause.
