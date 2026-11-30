# Verification & Validation

ARES ships with a suite of test cases that exercise the solver on real-fluid, wall-bounded turbulent flows with known reference or experimental data. Each case is a self-contained directory under `test/` with its own `input.ini`, run script (`ARES.sh`), reference data, and (where applicable) a Python verification script.

The validation cases are 2-D real-fluid turbulent flows; two fast verification cases run in CI on every pull request
([CI tests](../development/testing.md#ci-tests)).

<div class="grid cards" markdown>

-   :material-chart-line:{ .lg .middle } __Turbulent Flat Plate__

    ---

    Skin friction of four RANS models on three grids, its grid limit compared with the **NASA Turbulence Modeling Resource** codes.

    [:octicons-arrow-right-24: Turbulent flat plate](2D-flat-plate-turbulent.md)

-   :material-pipe:{ .lg .middle } __Supercritical Heat Transfer (HTD)__

    ---

    Heat-transfer deterioration of supercritical **para-hydrogen** in a heated pipe, validated against experimental wall-temperature data.

    [:octicons-arrow-right-24: HTD case](htd.md)

-   :material-grain:{ .lg .middle } __Turbulent Prandtl Correction__

    ---

    The wall-roughness turbulent-Prandtl correction on a heated axisymmetric rough pipe.

    [:octicons-arrow-right-24: Prt correction](prt-correction.md)

-   :material-rocket-launch:{ .lg .middle } __Non-Ideal Supersonic Nozzle__

    ---

    Siloxane **MDM** expanding to Mach 1.5 near its dew line, validated against TROVA measurements and SU2.

    [:octicons-arrow-right-24: NICFD nozzle](nicfd-nozzle.md)

-   :material-wave:{ .lg .middle } __Real-Fluid Shock Tube__

    ---

    A Riemann problem in supercritical **CO2**, against the exact solution of the reference equation of state. Run in CI.

    [:octicons-arrow-right-24: Shock tube](real-fluid-shock-tube.md)

-   :material-circle-outline:{ .lg .middle } __Low-Mach Cylinder__

    ---

    Preconditioning in dense **CO2** at Mach 0.01 and 0.001: a Mach-independent pressure field. Run in CI.

    [:octicons-arrow-right-24: Low-Mach cylinder](low-mach-cylinder.md)

</div>

---

## The current test set

| Case directory | Page | Fluid | Highlights |
|----------------|------|-------|-----------|
| `test/flat-plate-turbulent-tmr` | [Turbulent flat plate](2D-flat-plate-turbulent.md) | air (perfect gas) | SA, SST, Wilcox 2006, SSG-LRR on three TMR grids: grid limit vs. CFL3D / FUN3D / TAU |
| `test/HTD` | [HTD](htd.md) | para-hydrogen | supercritical, preconditioned, 2-block axisymmetric |
| `test/HTD-fas` | [HTD, multigrid cycle](htd.md#multigrid-cycle) | para-hydrogen | W cycle on 4 grid levels against one level |
| `test/Prt-correction` | [Prt correction](prt-correction.md) | water (constant-property table) | SA-rough + `Prt-correction` |
| `test/compressible-nozzle` | [NICFD nozzle](nicfd-nozzle.md) | MDM (siloxane) | non-ideal transonic expansion, SST, planar 2-D |
| `test/real-fluid-shock-tube` | [Shock tube](real-fluid-shock-tube.md) | CO2 | exact real-fluid Riemann solution, 1-D, CI |
| `test/low-mach-cylinder` | [Low-Mach cylinder](low-mach-cylinder.md) | CO2 | preconditioning, Mach 0.01 and 0.001, CI |

`test/turbulence-smoke` runs every turbulence model for 300 iterations in CI. It checks that the models run, not their
accuracy, and has no page here: see [CI tests](../development/testing.md#ci-tests).

---

## Running the cases

Every validation case runs in its own folder under `test/`, in four steps: build, inputs, run, check. The page of each
case has its details.

**1. Build ARES.** From the repository root, `./install.sh build ...` the first time, then `./install.sh compile`: the
solver is `bin/ARES`. `ARES.sh` copies it into the `bin/` of the case when it differs from the copy there, so every
run uses the last build. With a build that links MPI, its runtime must be in the environment (Intel MPI:
`source <oneAPI>/mpi/<version>/env/vars.sh`), also for runs of one process.

**The turbulent flat plate** needs nothing else: its table is committed and `ARES.sh` writes the inputs of each run.

```bash
cd test/flat-plate-turbulent-tmr
./ARES.sh -b -p 4 -j 3 test     # full form: 4 models x 3 grids, 300,000 iterations each, then verify.py
tail -f RUN/ARES.log            # the end of each run, then grid convergence, criteria, PASS/FAIL
./ARES.sh -b testfast           # short form: 5000 iterations per model from the stored 35x25 solutions
python3 -B verify.py --reference # the tables and figures of the stored full form, without running ARES
```

The options go before the task (`-p` threads per run, `-j` runs at a time, `-i` iterations, `-b` background,
detached from the terminal, so that closing it or logging out does not stop the task; `solve <model> <grid>` for one
run). See [Turbulent flat plate](2D-flat-plate-turbulent.md#running-and-verifying).

**2. Write the case data (the other cases).** The table, the initial condition and the boundary conditions are not
versioned: ATLAS writes them into `fromATLAStoSolver/` from the `[GPB-*]`, `[ICB-*]` and `[BCB-*]` blocks of
`input.ini` and from the mesh `mesh.tec`, which it reads in the case folder:

```bash
cd test/HTD
cp MESH/mesh.tec .
ATLAS GPB ICB BCB
```

`ARES.sh solve` copies them into `INPUT/`, where ARES reads them: the files that ATLAS wrote after the last copy, without
the prefix of the phase (`parahydrogen-thermo.dat` becomes `thermo.dat`). `HTD`, `Prt-correction` and
`compressible-nozzle` keep their mesh in `MESH/`. `compressible-nozzle` needs CoolProp ([NICFD nozzle](nicfd-nozzle.md));
`Prt-correction` takes a constant-property table from GPB (`thermo = constant`, [Prt correction](prt-correction.md)).

**3. Run.**

```bash
./ARES.sh -b solve               # in the background, 1 thread: log in logfile, PID in .ID
./ARES.sh -b -p 8 solve          # 8 OpenMP threads
./ARES.sh -b -m 2 -p 4 solve     # 2 MPI processes x 4 threads
./ARES.sh kill                   # stops the background run
```

The options go before the task. The run stops at `iter-threshold` iterations (table below), or before when the
pressure residual has fallen by `res-threshold`, and writes `OUTPUT/field.tec` and `OUTPUT/wall.tec`.

**4. Check.** The verification script of the case reads `OUTPUT/field.tec`, `OUTPUT/wall.tec` and, for the pipe cases,
the tables of `INPUT/`. It prints its error metrics, shows the figures
and writes them into `reference/` (not versioned: copy them into `docs/vv/img/` to update these pages).

| Case | `iter-threshold` | Check (from the case folder) | Passes when |
|------|------------------|------------------------------|-------------|
| `flat-plate-turbulent-tmr` | 300,000 per run (12 runs) | `python3 -B verify.py` | per model: iterative error below GCI/10, $c_f(0.97)$ in the CFL3D–FUN3D (TAU) band on 137×97, grid limit on CFL3D 545×385 within $U + m\,c_f$ |
| `HTD` | 4,000,000 | `cd reference && python3 validate_htd.py` | $T_w$, $T_b$ against the experiment and SU2 (peak and RMS printed) |
| `Prt-correction` | 7,000,000 | `python3 validate_Prt_correction.py` | $f_D/f_{D,theo}$ and $Nu/Nu_{theo}$ close to the reference lines in the developed region |
| `compressible-nozzle` | 40,000 | `python3 reference/verify.py` | centreline $P/P_T$ and Mach on the experiment and SU2 |

`verify.py` of the flat plate exits with 1 when a criterion fails; `ARES.sh test` runs it at the end of the runs.

The CI cases (`real-fluid-shock-tube`, `low-mach-cylinder`, `turbulence-smoke`) build their own inputs and check
themselves: `ctest --test-dir build -L ci --output-on-failure` ([CI tests](../development/testing.md#ci-tests)).

---

## What "verification" and "validation" mean here

- **Verification** checks that the equations are solved *correctly* — e.g. the skin friction of each turbulence model on the flat plate converges with the grid to the limit of the NASA TMR codes.
- **Validation** checks that the *models* reproduce reference or experimental data — e.g. HTD matches measured pipe wall temperatures for supercritical hydrogen.

Each case reads its `OUTPUT/`, compares against the `reference/` data (or against reference correlations / experimental points embedded in the script), and reports the error metrics. Every script reads only `OUTPUT/field.tec` and `OUTPUT/wall.tec` (and the tables of `INPUT/`). The turbulent flat plate reads its twelve runs with the Tecplot reader of ORION; the pipe cases (`HTD`, `Prt-correction`) compute their section-averaged quantities — bulk temperature, wall temperature and heat flux, wall shear stress, hydraulic diameter, Re, Pr — with the definitions of `test/common/ares_sections.py` (the module itself for `Prt-correction`).

!!! note "Real-fluid tables and the analytic checks"
    The canonical turbulence references (NASA TMR) assume a calorically perfect gas. The flat plate runs one, with a constant viscosity (the gas of the MOSE case), as a real-fluid $(p,h)$ table on which the bilinear interpolation of ARES is exact or within $10^{-6}$, on the primitive variables with HLLC. The [HTD](htd.md) case instead uses the full real-fluid table, since the property variation *is* the physics under test.
