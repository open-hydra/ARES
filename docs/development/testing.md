# Testing

ARES ships with a validation test suite that exercises the solver on real-fluid turbulent flows with reference or experimental data. This page describes the test organisation, how to run cases, and how to add new ones.

---

## Test Organisation

```
test/
├── flat-plate-turbulent-tmr/  # turbulent flat plate, SA / SST / Wilcox 2006 / SSG-LRR on 3 grids — NASA TMR
├── HTD/                       # supercritical para-H₂ heat-transfer deterioration
├── Prt-correction/            # turbulent-Prandtl roughness correction (axisymmetric)
├── compressible-nozzle/       # non-ideal supersonic nozzle (MDM)
├── real-fluid-shock-tube/     # CI: CO2 shock tube
├── low-mach-cylinder/         # CI: preconditioning, CO2 cylinder
├── manifold/                  # CI: manifold (501), CO2 duct cut in two
├── turbulence-smoke/          # CI: every turbulence model, 300 iterations
└── common/                    # shared validation tooling (ares_io.py, ares_sections.py)
```

| Case | Verification script | What is checked |
|------|--------------------|-----------------|
| `flat-plate-turbulent-tmr/` | `verify.py` | $c_f(0.97)$, $c_f(1.90)$, $C_D$ on three grids: iterative error, observed order, grid limit and GCI against CFL3D / FUN3D / TAU (NASA TMR) |
| `HTD/` | `reference/validate_htd.py` | Wall / bulk temperature vs. NASA experimental pipe-H₂ data and an SU2 solution |
| `Prt-correction/` | `validate_Prt_correction.py` | $f_D/f_{D,theo}$ and $\mathrm{Nu}/\mathrm{Nu}_{theo}$ vs. rough-pipe correlations |
| `compressible-nozzle/` | `reference/verify.py` | centreline $P/P_T$ and Mach vs. the experiment and SU2 |

See the [V&V section](../vv/index.md) for the worked cases.

### Shared tooling (`test/common/`)

- **`ares_sections.py`** — section-averaged (1-D) quantities of a duct, one station per column of cells: bulk $p$, $h$, $T$, $\rho$, $U$, $c_p$, $\mu$, $k$ from the tables of `INPUT/`, hydraulic diameter, Re, Pr, and the wall shear stress, heat flux, temperature and roughness averaged on the wall faces. It reads `field.tec`, `wall.tec` and `INPUT/` only. Used by `validate_Prt_correction.py`; `validate_htd.py` computes its bulk temperature with the same definitions, from `field.tec` only (its wall temperature is extrapolated from the wall cells).
- **`ares_io.py`** — readers in the Python standard library: the $(p,h)$ table of ATLAS GPB, interpolated as ARES does, and the ASCII Tecplot solution. Used by the `make_case.py` of the CI cases and of `flat-plate-turbulent-tmr`.

---

## Test Case Structure

Two layouts. The **ATLAS cases** (`HTD`, `Prt-correction`, `compressible-nozzle`) take their table, initial condition
and boundary conditions from ATLAS:

```
HTD/
├── input.ini          # Solver (+ ATLAS pre-processing) configuration
├── README.md          # The case, its setup, how to run and check it
├── ARES.sh            # Run script (compile / solve / kill); in HTD and Prt-correction a link to that of compressible-nozzle
├── MESH/mesh.tec      # Mesh (committed; copy it into the case folder before ATLAS)
├── fromATLAStoSolver/ # Case data written by ATLAS GPB, ICB, BCB (not versioned)
├── INPUT/             # The same, copied by ARES.sh solve, where ARES reads them (not versioned)
├── reference/         # Reference solution data (experiment, SU2, …)
├── validate_*.py      # Verification script (prints stats + PASS/FAIL, shows plots)
└── OUTPUT/            # (created at runtime)
```

| File / dir | Purpose |
|------------|---------|
| `input.ini` | Solver (`[ARES-*]`) + ATLAS (`[GPB/ICB/BCB]`) configuration |
| `README.md` | The case, its setup, how to run and check it |
| `MESH/mesh.tec` | The case mesh, versioned with the case: copy it into the case folder before ATLAS |
| `fromATLAStoSolver/` | Real-fluid table, initial condition, boundary conditions — written by `ATLAS GPB ICB BCB` (not versioned) |
| `INPUT/` | The same files, copied by `ARES.sh solve` (the files ATLAS wrote after the last copy, without the phase prefix): ARES reads them here (not versioned) |
| `reference/` | Reference data (experimental, other codes, …) |
| `validate_*.py` | Reads `OUTPUT/`, compares to `reference/`, prints error metrics and a PASS/FAIL verdict with comparison plots |
| `ARES.sh` | Convenience script (`compile`, `[-b] [-p N] [-m N] solve`, `kill`; the options go before the task). One script for the three cases: `HTD/ARES.sh` and `Prt-correction/ARES.sh` are links to `compressible-nozzle/ARES.sh`, which takes every path from the case folder |

!!! note "Two layout variants"
    `HTD` keeps its verification script inside `reference/` (`reference/validate_htd.py`, run from within that directory), and `Prt-correction` takes a constant-property table from GPB (`thermo = constant`), so that no property of the fluid varies.

The **multi-run case** `flat-plate-turbulent-tmr`, set up as the MOSE case of the same name, needs no ATLAS to run: its
table, written by ATLAS GPB (`thermo = custom`, a perfect gas), is committed with the recipe that rebuilds it
(`tables/make_tables.sh`), and `make_case.py` writes the initial condition and the boundary conditions of each run.

```
flat-plate-turbulent-tmr/
├── ARES.sh              # test (full form) / testfast (short form) / solve <model> <grid> / kill
├── input-<model>.ini    # input.ini of each model (ARES.sh sets the iterations of the form)
├── make_case.py         # INPUT/ic.tec and INPUT/bc.txt of one run, from the grid and the table
├── verify.py            # tables, criteria and figures of the V&V page
├── MESH/                # the three TMR grids, flatplate_clust2_*.p2dfmt
├── tables/              # perfect-gas (p,h) table of ATLAS GPB (committed), input.ini + custom.py + make_tables.sh
├── reference/           # TMR data (tmr/) and the stored results of the full form
├── README.md            # setup, differences from the TMR and from MOSE, criteria
└── RUN/<model>-<grid>/  # one folder per run (not versioned)
```

---

## Running a Single Case

```bash
cd test/HTD
cp MESH/mesh.tec . && ATLAS GPB ICB BCB   # case data -> fromATLAStoSolver/

./ARES.sh compile        # build a local bin/ARES from the master build
./ARES.sh solve          # run in foreground
./ARES.sh -p 8 solve     # run with 8 OpenMP threads
./ARES.sh -m 2 -p 8 solve  # 2 MPI processes × 8 OpenMP threads (hybrid)
./ARES.sh -b -p 8 solve  # run in background (stdout → logfile, PID → .ID)
./ARES.sh kill           # kill the background run

cd reference && python3 validate_htd.py  # verify against the reference
```

`ARES.sh solve` sets `ulimit -s unlimited` and `KMP_STACKSIZE`, creates `OUTPUT/` and `bin/`, copies into `INPUT/` the files that ATLAS wrote into `fromATLAStoSolver/` after the last copy, copies the master `bin/ARES` into the case when it differs from the copy there, and launches it.

### Step by step: the turbulent flat plate

`flat-plate-turbulent-tmr` runs four models on three grids (twelve runs) and checks them together: the procedure is
that of the MOSE case of the same name ([Turbulent Flat Plate](../vv/2D-flat-plate-turbulent.md)).

1. **Build ARES** once, from the repository root: `./install.sh compile` writes `bin/ARES`. With a build that links
   MPI, put its runtime in the environment (Intel MPI: `source <oneAPI>/mpi/<version>/env/vars.sh`), also for runs
   of one process.
2. **Run the full form**, in the case folder, with the options before the task:
   ```bash
   cd test/flat-plate-turbulent-tmr
   ./ARES.sh -b -p 4 -j 3 test   # 12 runs, 3 at a time with 4 threads each, then verify.py, in the background
   tail -f RUN/ARES.log          # one line at the end of each run; RUN/<model>-<grid>/log.txt for the residual
   ./ARES.sh kill                # only to stop it early
   ```
   With `-b` the task is detached from the terminal (`setsid`, the hang-up signal ignored): it goes on when the
   terminal is closed or the user logs out, also over `ssh`, with the environment of the shell that launched it.
   `test SA SST` runs only those models, `solve <model> <grid>` one run; `-i <n>` changes the iterations (300 000
   by default, a numbered solution every $n/15$). Each run starts from the uniform field in its folder
   `RUN/<model>-<grid>`, which `ARES.sh` rebuilds: `make_case.py` writes `INPUT/ic.tec` and `INPUT/bc.txt`,
   `input-<model>.ini` becomes its `input.ini`, `INPUT/` links the tables of `tables/`.
3. **Check**: at the end of `test`, `ARES.sh` runs `python3 -B verify.py` (also by hand; output in `RUN/verify.log`
   and in `RUN/ARES.log`; `-n` skips it), which prints, for each model, $c_f(0.97)$, $c_f(1.90)$ and $C_D$ on the three grids
   with their iterative error, the observed order, the grid limit, the GCI and the criteria (d), (1), (2) against the
   TMR codes, with a PASS/FAIL status (exit code 0/1); it writes the figures into `RUN/figures/` (copy them into
   `docs/vv/img/` to update the V&V page) and the results into `RUN/reference/`. After runs made with `solve`:
   `python3 -B verify.py --full [model ...]`.
4. **Store** the full form when ARES changes the steady state on purpose: `cp RUN/reference/* reference/`.
5. **Short form**, after any change: `./ARES.sh testfast` restarts each model from its stored converged 35 × 25
   solution for 5000 iterations (a few minutes), and then `verify.py` checks that $c_f$ and $C_D$ stay within
   $10^{-5}$ of the stored values and recomputes the criteria from the stored full form.

At one thread a run takes 25 to 45 min on the 35 × 25 grid and 8 to 10 h on the 137 × 97 grid, about 50 h of one
core for the twelve runs; keep `-p` × `-j` within the cores free on the machine.

---

## Test Workflow

The workflow of the ATLAS cases; in `flat-plate-turbulent-tmr`, `ARES.sh test` writes the case data of each run with
`make_case.py` in place of ATLAS, and `verify.py` checks the twelve runs together.

```mermaid
flowchart LR
    Build["Build ARES<br/>(install.sh compile)"] --> Pre["ATLAS GPB ICB BCB<br/>→ fromATLAStoSolver/"]
    Pre --> Run["ARES.sh solve"]
    Run --> Solve["ARES writes<br/>OUTPUT/field.tec, wall.tec"]
    Solve --> Compare["validate_*.py vs reference/"]
    Compare --> Pass{"Verdict"}
    Pass -->|RMS within tolerance| OK["✅ PASS"]
    Pass -->|otherwise| Fail["❌ FAIL"]

    style Build fill:#263238,stroke:#90a4ae,color:#eceff1
    style OK fill:#1b5e20,stroke:#a5d6a7,color:#fff
    style Fail fill:#b71c1c,stroke:#ef9a9a,color:#fff
```

Every verification script reads `OUTPUT/field.tec` and `OUTPUT/wall.tec` (and `INPUT/` for the tables) directly.

---

## Adding a New Case

1. Create a directory under `test/`, with a `README.md`: the case, its setup, how to run and check it.
2. Provide an `input.ini` with both the `[ARES-*]` solver blocks and the `[GPB/ICB/BCB]` pre-processing blocks of ATLAS, and the mesh in `MESH/mesh.tec`.
3. Run the solver to generate a solution; save the trusted result (or an external reference) under `reference/`.
4. Write a `validate_*.py` that reads `OUTPUT/field.tec` and `wall.tec`, compares the quantity of interest against `reference/`, and prints the error metrics and a PASS/FAIL verdict. Reuse the helpers in `test/common/` where possible: `ares_io.py` for the tables and the solutions, `ares_sections.py` for the section-averaged quantities of a duct.
5. Link `ARES.sh` to that of `compressible-nozzle`, as `HTD` and `Prt-correction` do (`ln -s ../compressible-nozzle/ARES.sh`): it takes every path from the case folder. A case of several runs (models, grids) can follow `flat-plate-turbulent-tmr`: `make_case.py` writes the inputs of each run, `ARES.sh test` runs them, `verify.py` checks them together.

!!! tip "Tables for isolating a model"
    ATLAS GPB writes simple fluids too: `thermo = constant` (the `cp`, `rho`, `mu`, `k`, `a` of the section; `Prt-correction`) and `thermo = custom` (a `RealFluid` class of `custom.py`, as the perfect gas of `flat-plate-turbulent-tmr/tables/`). The table of every case comes from a `[GPB-*]` section, written by ATLAS when the case is prepared or committed with the recipe that rebuilds it (`tables/`).

---

## CI Tests

Fast cases run on every pull request (`.github/workflows/build.yml`): one build with gfortran, OpenMP + MPI, RELEASE,
then `ctest -L ci`, each run as one process without `mpirun`. Each case is a `test/<case>/run.sh` that builds its
inputs, runs ARES, prints its checks and exits 0 when all pass; `test/CMakeLists.txt` registers them with CTest.

```bash
cmake --build build
ctest --test-dir build -L ci --output-on-failure -j 4
ARES_BIN=$PWD/bin/ARES test/low-mach-cylinder/run.sh      # one case by hand
ARES_BIN=$PWD/bin/ARES test/turbulence-smoke/run.sh SST   # one turbulence model
```

They need `python3` (standard library only), not ATLAS nor CoolProp: the real-fluid tables are committed in
`test/<case>/tables/`, with the `[GPB]` block and `make_tables.sh` that rebuild them. Mesh, `ic.tec` and `bc.txt` are
written at run time by `make_case.py`, which reads the free-stream enthalpy from the table. The run folders,
`test/<case>/runs/`, are not versioned.

| Test | Case | Checks | Time (gfortran 13, RELEASE) |
|------|------|--------|------|
| `RealFluidShockTube` | [CO2 shock tube](../vv/real-fluid-shock-tube.md) | plateaus within 0.5% of the exact real-fluid solution, waves within one cell | 0.5 s |
| `LowMachCylinder` | [low-Mach cylinder](../vv/low-mach-cylinder.md), three runs side by side | `prec` converges with a Mach-independent Cp; `prim` loses it | 15 s |
| `Manifold` | `manifold/`: a CO2 duct cut in two blocks joined by a manifold (501), straight and turned back, then with the ratios of the link | the converged field equals the one-block duct (1e-9; 3e-12), mass, total enthalpy and total pressure cross the manifold (1e-10; 0), mdot-ratio, dh0, K and p0-ratio act as the record says | about 3 s |
| `AtomicOutput` | `atomic-output/`: the coarse flat plate of `turbulence-smoke/`, 5 iterations, a folder at the temporary name of each output | an output that cannot be written warns, the run goes on and the previous file stays (Tecplot ASCII, vtk raw); `nosync` writes through the temporary names; `false` writes in place the bytes of the default; the default of hydra (`ARES_atomic_default`, the driver `test/unit/atomic_default_check.f90`) and the key over it, also at a reading of `input.ini` during the run; the temporary files of a stopped run removed at the start and at the end; a value not allowed stops the run | not measured |
| `FullDisk` | `full-disk/`: the coarse flat plate of `turbulence-smoke/`, a folder at the temporary name of the field, then a limit on the size of the files | the third solution in a row not written stops the run, two and the end do not, and one written starts the count again; a row of the residual history or of a probe that cannot be written is lost whole, with a warning, and the rows go on when there is space | about 15 s |
| `Multigrid.NoneInert` | `multigrid-fas/`: the coarse flat plate of `turbulence-smoke/` cut in two blocks of 20 x 32 cells, three grid levels | `cycle = none` with the other keys of the cycle set writes the files of the run without them, bit for bit | about 4 s |
| `Multigrid.Start` | `multigrid-fas/`, W cycle | the cycle from `cycle-start`, and Spalart–Allmaras in it from `cycle-turbulence-start`, gives the files of a restart at that iteration, bit for bit | about 25 s |
| `Multigrid.Checks` | `multigrid-fas/` | a cycle that cannot work stops at set-up (`levels = 1`, `pre-iter + post-iter` 0, `cycle-turbulence` with SSG/LRR, `time-accurate`) and at a reading of `input.ini` (`cycle = w` in a run started without it, `pre-iter + post-iter` 0); the grid level in the shell line | about 25 s |
| `TurbulenceSmoke.<model>` | `turbulence-smoke/`: coarse flat plate in air, 300 iterations from a turbulent boundary layer, one test per model | the field is finite, the turbulence variables and mut are not negative, mut/mu stays between 5 and 1e4, the residual falls | about 2 s each |

`MPIManifold` (label `mpi`, registered in an MPI build only, not run by the CI, which runs one process per test) runs
the two manifold layouts of `Manifold` on 1 and on 2 ranks, the two sides of the manifold on two ranks, and requires
the same fields bit for bit: `ctest --test-dir build -L mpi` (`ARES_MPIEXEC` names `mpiexec` when run by hand). `MPIMultigrid` (label `mpi` too, about 9 s) runs the W cycle of `multigrid-fas/`, with `cycle-turbulence = .true.`, on 1 and on 2 ranks, one block per rank, the correction of the coarse levels prolongated across the connection face between them, and requires the same files bit for bit.

The turbulence runs cover the 13 models that ARES accepts (`SAcomp` is refused at set-up). They check that a model runs,
not its accuracy: that is the flat-plate validation. The run scripts list the measured values next to each tolerance.

---

## Unit Tests

Building with `-DBASIC_TEST=ON` (CMake) compiles every `*.f90` / `*.F90` placed under `src/test/`: each file becomes a standalone executable linked against `libARESL` (plus FiNeR, OSLO, ORION), written to `test/basic/<name>/<name>.exe`. The directory currently contains only the CMake scaffold — no unit tests are present; the suite above is validation-level.

---

## Reference Solution Generation

ARES does not bundle an exact-solution generator. Each case carries its trusted reference data and the script that compares against it:

| Case | Reference source | Where it lives |
|------|------------------|----------------|
| Turbulent flat plate | **NASA Turbulence Modeling Resource**: $c_f$ along the plate and $c_f(0.97)$ of CFL3D, FUN3D, TAU on five grids; the stored full form of ARES | `test/flat-plate-turbulent-tmr/reference/` (`tmr/` and the stored results) |
| HTD | Experimental wall-temperature data for the supercritical para-hydrogen pipe; SU2 field (`su2_field.txt`) | `reference/` in `test/HTD` |
| Prt-correction | Analytic rough-pipe correlations (Colebrook–White friction, Dipprey–Sabersky Nusselt) | embedded in `validate_Prt_correction.py` |

For the turbulence-model verification the canonical references assume a calorically simple gas: the flat plate runs a perfect gas with constant viscosity (the gas of the MOSE case), tabulated on the $(p,h)$ grid that ARES reads. The HTD case keeps the full table too, since there the property variation *is* the physics under test.
