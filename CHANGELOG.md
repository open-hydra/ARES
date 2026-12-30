# Changelog

All notable changes to ARES are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Changed

- A run that cannot write its solution three times in a row (disk full, quota, permission) stops, every MPI rank together,
  with exit code 1 and the message `3 solution outputs in a row were not written`: it went on to its end, and could compute
  for days and save nothing. One or two failed outputs are a warning, as before, and one that is written starts the count
  again. The solution files written at one iteration are one output; the walls and the diagnostic do not count. See
  [Output](docs/user-guide/configure/output.md#when-the-disk-is-full).

### Fixed

- A row of `residual-history.dat` or a probe file that cannot be written (disk full, quota) is lost with a
  warning, the file keeps whole rows only and the run goes on; the number of the rows lost is printed when a row is written
  again and at the end. Built with ifx the run stopped; built with gfortran nothing was said, and the file could be left with
  NUL characters in place of rows.

## [1.4.0] - 2026-12-28

### Added

- `atomic-output` in `[ARES-IO]` (`true`, `nosync`, `false`; default `true`): the field, wall and diagnostic outputs
  replace the previous files only with complete ones. Each is written under a temporary name (`field.part.tec`), forced
  to the disk and renamed over the old file (ORION's `Lib_AtomicFile`); a vtk output takes in turn two sets of block
  files, `vtk/fieldBlock1.vts` and `vtk/fieldBlock1.b.vts`. `nosync` skips the sync, `false` writes in place as before.
  Without the key, a run takes `ARES_atomic_default`, which a program that runs ARES (hydra) sets before the set-up. See
  [Output](docs/user-guide/configure/output.md#files-written-whole).

### Changed

- An output that cannot be written leaves the previous file, and its warning names the file, `OUTPUT/field.tec` or
  `OUTPUT/field.vtm`. The temporary files that a run stopped during a write left are deleted at the start and at the
  normal end of every run.
- ORION is required from release 2.3.0 on, whose writers replace a file only with a complete one (`Lib_AtomicFile`).

## [1.3.0] - 2026-12-11

### Added

- `Shared_Step_Begin`, `Shared_Step_Stage`, `Shared_Step_End` (`Mod_Explicit.f90`): a time-accurate step a coupler
  drives stage by stage, as MOSE's and FUSS's, so that hydra-AF couples ARES and FUSS at the order of their common RK2
  or RK3. The end of `Explicit_Step` (residual monitor, run controls) is the new `End_Of_Step`, unchanged.
- The parts of the FAS cycle are public (`FAS_Cycle_Begin`, `FAS_Smooth`, `FAS_Restrict`, `FAS_Forcing`,
  `FAS_Correct`, `FAS_Cycle_End` in `Mod_FAS.f90`; `FAS_Level` is made of them, its results unchanged), so that
  hydra-AF drives ARES's levels with FUSS's in one cycle (`[HYDRA-Multigrid] cycle`, flag `HYDRA_FAS`). Under it ARES
  allocates the arrays of the cycle and reads `damp-restriction`, `damp-prolongation`, `cycle-turbulence` and
  `cycle-turbulence-start` from `[ARES-Multigrid]`. See [Multigrid](docs/user-guide/advanced/multigrid.md#under-the-hydra-coupling).

### Changed

- The low-Mach preconditioning (`integration-variables = prec`) is refused in time-accurate runs, also of a hydra
  coupling, as IRS and the FAS cycle: it changes the acoustic waves of the transient.

## [1.2.0] - 2026-12-09

### Added

- Multigrid FAS cycle (`cycle = v | w` in `[ARES-Multigrid]`), with the keys and defaults of MOSE; steady runs only.
  See [Multigrid](docs/user-guide/advanced/multigrid.md).
- `point-implicit` and `k-energy-coupling` for SSG/LRR.
- `ARES.sh solve` copies the files ATLAS wrote in `fromATLAStoSolver/` into `INPUT/`, without the phase prefix.
- V&V: turbulent flat plate of the NASA TMR (SA, SST, Wilcox 2006, SSG/LRR on three grids), as in MOSE.
- V&V: SU2 reference for the supercritical hydrogen pipe, and the W cycle on it (2.3 times faster).
- `test/common/ares_sections.py`: section-averaged duct quantities from the files ARES writes.

### Changed

- Documentation: User and Theoretical Guides restructured as in MOSE; V&V pages rewritten, figures as SVG.
- `ARES.sh solve` refreshes the solver of the case whenever it differs from `bin/ARES`, not only when newer.
- `test/Prt-correction` takes its constant-property table from ATLAS GPB (`thermo = constant`).
- `test/HTD`, `test/Prt-correction`: axis nodes at a small radius, so the axis faces have an area.
- `test/HTD`, `test/Prt-correction`, `test/compressible-nozzle` share one `ARES.sh`.

### Removed

- `test/flat-plate-SA`, `-SST`, `-Wilcox2006`, `-SSGLRR`: replaced by `test/flat-plate-turbulent-tmr`.
- `extract1d`, `make-ares-table.py` and the old reference fields and figures of the test folders.

### Fixed

- `sst-asymptotic` with a model other than SST: a re-read of `input.ini` turned it on and corrupted the solution.
- `time-accurate` and `k-energy-coupling` are read at set-up only; a change during the run is ignored, with a warning.
- The null boundary type `0` of `bc.txt` is accepted again.
- Supersonic inlet `405`: the message of a temperature outside the fluid tables.
- `-DBASIC_TEST=ON`: the unit tests link the ARES library.

## [1.1.0] - 2026-11-22

### Added

- Manifold boundary `501`: outlet and inlet faces joined by a lumped plenum, on any ranks.
  See [Manifold](docs/user-guide/boundaries/manifold.md).
- `wall-distance = face-centre`, the wall distance of earlier versions; the default `exact` follows the NASA TMR.

### Changed

- IRS is switched on by `irs-beta > 0` alone (the key `irs` is gone), read at set-up only.
- Preconditioning: the reference velocity is bounded by the local speed of sound.
- Heat-flux wall `301`: the wall temperature takes the laminar and turbulent conductivity across the half cell.
- The set-up no longer prints the range of the tables.

### Fixed

- Heat-flux wall `301`: the wall state takes the no-slip velocity.
- The format of the numbers in the messages of the wall distance.

## [1.0.0] - 2026-11-17

### Changed (breaking)

- Input layout aligned with MOSE: `equations` + `turbulence` replace `simulation-type`.
  Old keys stop the run and say where they went ([Input file basics](docs/user-guide/input-file.md)).
- `time-scheme` is required.
- New names of the turbulence variables in input and output.

### Added

- Chimera boundary condition `102`, with per-level MPI and multigrid exchange.
- Boundary conditions `103` (multidomain coupling) and `104`, both with wall roughness.
- Wall `301` and wall output; probes placed by position, MPI-safe.
- SSG/LRR variants; SST asymptotic, `sst-production`, SST-RC; `omega-wall-bc` (`practical` or `asymptotic`).
- Point-implicit turbulence sources.
- `diffusive-metric`, `irs-variables`, `decomposition-map`; additive time step; reports of inflow through `400` faces.
- Mesh checks, wall distance, quasi-2D meshes.
- Restart counters; a warning when a newer numbered solution exists.
- Checks of `input.ini` and `bc.txt`: unknown keys, bad records, out-of-range cells and faces.
- Real-fluid states outside the tables are counted and reported.
- Wall-clock instrumentation, ported from MOSE.
- IPO in RELEASE builds (`USE_IPO`); ifx 2024.1 refused at `-O2` and above without IPO.
- A [Versioning](docs/development/versioning.md) page: the releases ARES requires of its libraries.
- CI on every pull request: a gfortran build with OpenMP and MPI, then the CI tests (`ctest -L ci`).
- This changelog.

### Changed

- ORION, OSLO and FLINT required by release range (ORION 2.1, OSLO 1.1, FLINT 2.1), no longer submodules.
- FiNeR moved to `lib/FiNeR`, pinned at v2.3.0; its libraries are fetched by the configure.
- A library at another release than ARES requires stops the configure (`-DARES_PIN_CHECK=WARNING` to override).
- MPI: exchange on the primary thread, short tags, output by the owner rank; stops are collective.
- `flux-limiter` accepts `mc` as well as `MC`.
- Documentation ported to Zensical; theory and user pages aligned with the code.
- `extract1d` of the tests is built from its source, no longer tracked.

### Fixed

- Prandtl correction of rough pipes; wall eddy viscosity in the boundary fluxes.
- SA, SA-rough, Wilcox and SA-comp fixes; RSM symmetry; SSG/LRR floor of omega.
- Multigrid: restriction, level checks, file names on coarse levels.
- HLLC Prec and time step with the true speed of sound; LIMO3, van Albada and QCR fixes.
- `CITATION.cff` is valid CFF 1.2.0 (GitHub's "Cite this repository" works).

## [0.1.0-alpha] - 2026-06-13

First tagged version.

[Unreleased]: https://github.com/open-hydra/ARES/compare/v1.4.0...HEAD
[1.4.0]: https://github.com/open-hydra/ARES/compare/v1.3.0...v1.4.0
[1.3.0]: https://github.com/open-hydra/ARES/compare/v1.2.0...v1.3.0
[1.2.0]: https://github.com/open-hydra/ARES/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/open-hydra/ARES/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/open-hydra/ARES/compare/v0.1.0-alpha...v1.0.0
[0.1.0-alpha]: https://github.com/open-hydra/ARES/releases/tag/v0.1.0-alpha
