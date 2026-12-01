# Changelog

All notable changes to ARES are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- Boundary codes `105` and `106` (cut-overlap) stop the run at set-up with
  `[ERROR] ARES: boundary code 105/106 (cut-overlap) is not supported by this version`, in place of the message of a
  type ARES does not have; test `CutOverlap`.
- Multigrid cycle (FAS, Jameson 1983), the cycle of MOSE with its keys and defaults: `cycle` (`none`, `v`, `w`),
  `pre-iter`, `post-iter`, `coarse-iter`, `damp-restriction`, `damp-prolongation`, `cycle-start`, `cycle-turbulence`
  and `cycle-turbulence-start` in `[ARES-Multigrid]`, for steady runs. The forcing term is built on the conservative
  residual before the update maps it to the primitive or preconditioned variables, so the coarse levels take the
  update of the run, `prim` or `prec`; restricted state and correction in the primitive variables; on the coarse
  levels first-order reconstruction, the RANS equations at the restricted state unless `cycle-turbulence`, and a stage
  update or a correction whose state is not physical (outside the fluid tables) halved, then dropped. The correction
  is exchanged across MPI ranks. `cycle = none`, the default, writes the files of the grid sequencing bit for bit. CI
  tests `Multigrid.NoneInert`, `Multigrid.Start`, `Multigrid.Checks` and, with MPI, `MPIMultigrid`
  (`test/multigrid-fas`). `test/HTD-fas`: the HTD case on four grid levels with a W cycle, 2.3 times faster than one
  level at equal cores to the same solution (`docs/vv/htd.md`).
- `test/flat-plate-turbulent-tmr`: the turbulent flat plate of the NASA TMR set up as the MOSE case of the same name:
  SA, SST, Wilcox 2006 and SSG/LRR-omega on the three TMR grids 35x25, 69x49 and 137x97 (300,000 iterations each),
  at 555 K and 1e5 Pa with a perfect gas of constant viscosity (the gas of MOSE: a (p,h) table of ATLAS GPB,
  `thermo = custom`, committed with `tables/make_tables.sh`), the TMR free-stream turbulence, the practical omega wall value, RK3 with IRS 0.5 on the
  flow equations, MUSCL van Leer and the point-implicit factor; HLLC and the primitive update for every model. The
  inlet is the mass flux and the static temperature of the free stream (`404`: ARES has no inlet at total pressure
  and temperature). `ARES.sh test` (full form), `testfast` (restarts from the stored 35x25 solutions), `solve <model>
  <grid>`, with `-p`, `-j` (runs at a time), `-i`, `-b`; `make_case.py` writes the inputs of each run (no ATLAS);
  `verify.py` gives, as in MOSE, the iterative error, observed order, grid limit and GCI of c_f(0.97), c_f(1.90) and
  C_D, and the criteria against CFL3D, FUN3D and TAU. The docs (V&V, Testing, Quick Start, README) describe this
  procedure. `reference/` holds the full form (`levels.json`, the twelve final wall outputs, the converged 35x25
  fields, the SSG/LRR profile): the four models pass, with grid limits of c_f(0.97) 0.29 to 0.53 % above CFL3D on its
  545x385 grid (SA: observed order 1.85, GCI 0.43 %), about 0.35 % above MOSE on every grid, as the flow outside the
  boundary layer (0.19 % faster than in MOSE). The V&V page gives the tables and the figures.
- HTD: SU2 field (`test/HTD/reference/su2_field.txt`: SU2 8.6 patched so that the convection of the SA variable is in
  conservation form, the SA equation of ARES; peak of Tw 456.2 K, ARES 460.7 K, within 5.2 K of ARES along the heated
  section); `validate_htd.py` overlays its wall and bulk temperatures on ARES and the experiment, and takes the ARES
  profiles from `field.tec`.
- `test/common/ares_sections.py`: the section-averaged quantities of a duct (bulk state, Dh, Re, Pr, wall tau, qw, Tw,
  hs) computed from `field.tec`, `wall.tec` and `INPUT/`, with the definitions of `extract1d`, whose `1d.dat` it
  reproduces to its six printed digits.
- `point-implicit` for SSG/LRR (all its variants): the factor 1/(1 + dt d) on the increment of the six Reynolds
  stresses and of omega, as for SA, SST and Wilcox 2006 (with `point-implicit = .true.` the set-up already said ON
  for SSG/LRR, which ignored it). `k-energy-coupling` for SSG/LRR: the mean-flow energy gives up the source of k, half
  the trace of the sources of the normal stresses, as MOSE always does (the stress tensor is the whole -rho R_ij anyway).
- `README.md` in `test/HTD`, `test/Prt-correction` and `test/common`, as in the other test folders: the case, its
  setup, how to run and check it (for `common/`, its tools).
- `ARES.sh solve` copies into `INPUT/` the files that ATLAS wrote into `fromATLAStoSolver/` after the last copy,
  without the phase prefix: `ATLAS GPB ICB BCB` and `./ARES.sh solve` prepare and run a case.

### Changed

- `ARES.sh solve` copies the solver `bin/ARES` into the case when it differs from the copy there (was: when newer, so
  that a newer copy of another build stayed in use).
- `validate_Prt_correction.py` reads `field.tec` / `wall.tec` through `ares_sections.py`: no validation script needs
  `extract1d` any more.
- `test/Prt-correction`: the constant-property water table comes from ATLAS GPB (`[GPB-Phase1]`, `thermo = constant`,
  the same values as `make-ares-table.py` to machine precision, on 100 x 301 points in place of 600 x 600: every
  property but T is constant and T is linear in h, so the interpolation is exact on any grid); the case is prepared
  with `ATLAS GPB ICB BCB` as the other ATLAS cases. `input.ini`: `res-diter = 100` (the residual history of the
  7e6 iterations was 1 GB). The figures (`docs/vv/img/prt_*.png`) come from the run of this
  `input.ini`: in the developed region f_D/f_D,theo = 0.934 (the paper's extrapolated CFD 0.95) and
  Nu/Nu_theo = 0.969 (Dipprey-Sabersky 1; the uncorrected SA about 2.6).
- `test/Prt-correction` and `test/HTD`, `MESH/mesh.tec`: the axis nodes at 1e-6 of the radial size of the first cell
  (one radius for the mesh, the nodes of the two HTD blocks on the axis coincide), turned with their k plane
  (+-0.5 degrees); only those nodes moved. With the axis at 1e-8 m and the nodes of the two k planes in the same point,
  the faces on the axis had zero area and the set-up stopped (`Check_Wedge_Axis`).
- `test/HTD`, `input.ini`: `cfl` and `vnn` 0.5 (were 0.3) and `iter-threshold = 4000000` (was 6000000), the settings of
  the run of the figures; `sol-diter = 100000`, `shell-diter = 5000`; `[GPB-Phase1]` without `name`.
- `test/HTD/ARES.sh` and `test/Prt-correction/ARES.sh` are links to `test/compressible-nozzle/ARES.sh`, one script for
  the three ATLAS cases (the two copies had not taken the copy of `fromATLAStoSolver/` into `INPUT/`).
- Docs checked against the code: the parameter registry against the output of `DocGen`;
  `[GPB-*]` selects its source with `thermo` (`model` is its former name), with `custom` and `constant` as well;
  ARES does not print the range of the tables; the
  library is `libARESL.a` (target `ARESL`) and ARES has no install step; the routine of `HLLC Rotated` is
  `riemann_HLLCHLLE`; the dependencies between the folders of the library as they are; the validation of the
  tables; the authors are in `CITATION.cff`.
- Docs: `ARES.sh` takes its options before the task (`./ARES.sh -b -p 8 solve`); the V&V index describes how to run
  and check every case; the flat-plate pages describe the TMR setup.

### Removed

- `test/Prt-correction/make-ares-table.py`: the table comes from ATLAS GPB (`thermo = constant`).
- `test/common/Extract1D.f90` (`extract1d`), which no script used any more: `ares_sections.py` computes the same
  quantities from the files ARES writes.
- The mesh-generator sections of `test/HTD/input.ini` and `test/Prt-correction/input.ini`: the meshes are committed
  in `MESH/`.
- `test/HTD/reference/field.szplt` and `test/Prt-correction/reference/field.szplt`: fields of older versions of ARES,
  which no script read; the validation scripts read the `OUTPUT/` of a run.
- `test/HTD/reference/*.png` and `test/Prt-correction/reference/*.png`: the figures that the validation scripts write
  there are not versioned (`.gitignore`), as in MOSE the test folders keep only what the tests need; the docs keep
  them in `docs/vv/img/`.
- `test/flat-plate-SA`, `flat-plate-SST`, `flat-plate-Wilcox2006`, `flat-plate-SSGLRR` (one grid each, inputs from
  ATLAS, real-fluid air at 300 K), `test/common/_fp_turb_common.py` and their figures `docs/vv/img/fp_*.png`: replaced
  by `test/flat-plate-turbulent-tmr`. On them the preconditioned update (`prec`, `HLLC Prec`) settled into a limit
  cycle near the wall and above the leading edge, while `prim` + `HLLC` converged, and without `point-implicit` omega
  went negative in a few cells near the wall at every stage (the residuals stalled, the SST cf moved by about 0.6 %).

### Fixed

- `sst-asymptotic = .true.` with a model other than SST: the set-up turned it off, but the first reading of
  `input.ini` during the run (every `ini-diter` iterations, 10000 by default) turned it on again, and every stage then
  wrote the asymptotic omega into the second turbulence variable of the cells next to the walls: with SA past the
  variables of the cell, into the pressure of the next cell along i; with SSG/LRR into v'v'; with Wilcox 2006 into
  omega, with the beta_1 of SST. The option now acts with an SST model only, for the whole run.
- `time-accurate` and `k-energy-coupling` are read at set-up only, as `irs-beta`: a new value at a reading of
  `input.ini` during the run is ignored, with a warning. A change of `time-accurate` switched the stepping of the run
  without the checks of the set-up (IRS stayed on in a time-accurate run), one of `k-energy-coupling` the source of k
  in the energy equation and not the -2/3 rho k of the stress tensor, chosen at set-up.
- The null type `0` of `bc.txt` is accepted again (1.0.0 stopped the set-up on it): no flux through the face, ghost
  cells at the value of the cell. ATLAS BCB writes it for the faces 3 to 6 of a 2-D plane mesh that its input does not
  name, the k faces of a 2-D case among them.
- Supersonic inlet `405`: the message of a temperature outside the fluid tables gives the pressure of the line, and at
  a pressure where the tables hold no temperature (their two rows around it have none in common) the message says so,
  in place of a range of a single value.
- `-DBASIC_TEST=ON`: the unit tests of `src/test/` link the ARES library (`src/test/CMakeLists.txt` named an
  undefined variable in its place).

## [1.1.0] - 2026-11-22

### Added

- Manifold boundary `501`: outlet and inlet faces of a group joined by a lumped plenum, on any ranks; tests
  `Manifold`, `MPIManifold`. See [Boundary Conditions](docs/user/boundary-conditions.md#manifold).
- `wall-distance` (`[ARES-Turbulence]`): `face-centre`, the wall distance of the earlier versions (the distance to the
  nearest centre of a wall face), to compare with their runs; the default `exact` is the minimum distance from the
  cell centre to the wall surface (NASA TMR).

### Changed

- IRS: `irs-beta` is the only switch (the key `irs` is gone): IRS is on when `irs-beta > 0`, and `irs-beta` is read
  at set-up only (a new value at a reading of `input.ini` during the run is ignored, with a warning).
- Preconditioning: the reference velocity U_r is bounded by the local speed of sound (a positive
  `preconditioning-Uref` above it gave alpha < 0).
- Heat-flux wall `301`: the wall temperature takes the conductivity k_l + k_t across the half cell (k_t from the wall
  values of the turbulence variables, with the rough-wall Delta Pr_t) and the metric of the wall gradient, in place
  of the laminar conductivity and the metric of the cell.
- The set-up no longer prints the range of the tables.

### Fixed

- Heat-flux wall `301`: the wall state takes the no-slip velocity (it took that of the cell).
- The format of the numbers in the messages of the wall distance.

## [1.0.0] - 2026-11-17

### Changed (breaking)

- Input layout aligned with MOSE: `equations` + `turbulence` replace `simulation-type`; `[ARES-Turbulence]`, `schmidt`, `ic-format`.
  Old keys stop the run and say where they went (see `docs/user/input.md`).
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
- CI (`.github/workflows/build.yml`) on every pull request: one build (gfortran, OpenMP + MPI, RELEASE), then the CI
  tests (`ctest -L ci`): CO2 shock tube, low-Mach cylinder, smoke runs of every turbulence model.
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

[Unreleased]: https://github.com/open-hydra/ARES/compare/v1.0.0...HEAD
[1.0.0]: https://github.com/open-hydra/ARES/compare/v0.1.0-alpha...v1.0.0
[0.1.0-alpha]: https://github.com/open-hydra/ARES/releases/tag/v0.1.0-alpha
