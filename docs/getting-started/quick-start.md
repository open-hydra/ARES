# Quick Start: Turbulent Flat Plate

This guide walks you through running the **turbulent flat plate** of the **NASA Turbulence Modeling Resource (TMR)**
with the Menter SST model, a canonical RANS verification whose skin friction is compared with the TMR codes. It
exercises the full ARES pipeline: a real-fluid table, a turbulent Navier–Stokes run, the wall boundary condition and
the wall output. The case is `test/flat-plate-turbulent-tmr`, which runs four models on three grids; here we run one
of its twelve runs, then the whole verification.

!!! note "Prerequisites"
    - ARES built and available at `bin/ARES` (see [Installation](installation.md)); with a build that links MPI, its
      runtime in the environment (Intel MPI: `source <oneAPI>/mpi/<version>/env/vars.sh`)
    - Python 3 (the case inputs); NumPy and Matplotlib for the verification

---

## Physics Overview

A uniform stream flows over a flat plate aligned with the flow, developing a zero-pressure-gradient **turbulent**
boundary layer. The verification quantity is the skin-friction coefficient $c_f(x)$, and its value at $x = 0.97$ m on
grids of increasing resolution, which the NASA TMR tabulates for each turbulence model.

**Parameters** (those of the TMR, as in the MOSE case of the same name):

| Parameter | Value | Notes |
|-----------|-------|-------|
| Freestream velocity | $u_\infty = 94.445$ m/s | $M = 0.2$ |
| Static pressure | $p_\infty = 10^{5}$ Pa | outlet and top boundary |
| Static temperature | $T_\infty = 555$ K | inlet (mass flux $\rho_\infty u_\infty$ and $T_\infty$) |
| Unit Reynolds number | $\mathrm{Re}/\mathrm{m} = 5\times10^{6}$ | the NASA TMR value |
| Working fluid | air, perfect gas, constant viscosity | $(p,h)$ table in `tables/` |
| Turbulence model | Menter SST (SST-2003m) | `turbulence = SST` |
| Grid | 137 × 97 nodes, TMR `flatplate_clust2_2levelsdown` | `MESH/` |

---

## Case Directory Structure

```
flat-plate-turbulent-tmr/
├── ARES.sh                 # Run script: test / testfast / solve <model> <grid> / kill
├── input-SST.ini           # input.ini of the SST runs (input-SA, input-Wilcox2006, input-SSGLRR for the others)
├── make_case.py            # Writes INPUT/ic.tec and INPUT/bc.txt of a run from the grid and the table
├── verify.py               # Grid convergence and criteria against the TMR codes
├── MESH/                   # The three TMR grids (35x25, 69x49, 137x97 nodes)
├── tables/                 # phase.txt, thermo.dat, transport.dat of ATLAS GPB (committed), make_tables.sh
├── reference/              # TMR data (tmr/) and the stored results of the full verification
└── RUN/<model>-<grid>/     # One folder per run (created by ARES.sh, not versioned)
    ├── input.ini
    ├── INPUT/              #   ic.tec, bc.txt and links to the tables
    ├── log.txt, err.txt    #   the screen output of ARES
    └── OUTPUT/             #   field, wall, residual-history
```

!!! info "Where do the INPUT files come from?"
    Most cases take the table, `ic.tec` and `bc.txt` from **ATLAS** (see the [User Guide](../user-guide/run-a-case.md)). The
    flat plate needs no ATLAS run: its perfect-gas table, written by ATLAS GPB, is committed in `tables/` (with
    `make_tables.sh`, which rebuilds it), and `make_case.py` writes the
    uniform initial field and the boundary records of each run (inlet `404`, outlet and top `406`, symmetry `300`
    ahead of the plate, adiabatic wall `301` on it) from the TMR grid.

---

## Solver Configuration

`input-SST.ini`, which `ARES.sh` copies into the run folder as its `input.ini`:

```ini
[ARES-Parameters]
iter-threshold = 300000           # Iterations of the run
newrun         = true             # Start from the initial condition
res-threshold  = 1e-300           # Every run makes all its iterations

[ARES-Physics]
equations  = navier-stokes        # Navier–Stokes ...
turbulence = SST                  # ... with the Menter SST k–ω model

[ARES-Turbulence]
omega-wall-bc  = practical        # omega = 800 nu/d^2 in the wall cells
Prt            = 0.9              # Turbulent Prandtl number
point-implicit = .true.           # Point-implicit factor on the stiff near-wall destruction of k, omega

[ARES-Numerics]
cfl                   = 0.8
vnn                   = 0.3        # Viscous (von Neumann) stability number
time-scheme           = RK3        # 3-stage Runge–Kutta, local time step
time-accurate         = false      # March to steady state
irs-beta              = 0.5        # Implicit residual smoothing ...
irs-variables         = flow       # ... of the mass, momentum and energy residuals
riemann-solver        = HLLC
flux-limiter          = vanleer    # van Leer slope limiter
space-reconstruction  = MUSCL      # 2nd-order reconstruction
integration-variables = prim       # Primitive update

[ARES-IO]
sol-overwrite = false              # Numbered solutions field<N>, wall<N> ...
sol-diter     = 20000              # ... every 20000 iterations
shell-diter   = 100                # Print the residual every 100 iterations
ini-diter     = 200
sol-variables = transport          # Also write mu, k, mu_t
```

The inlet carries the TMR free-stream turbulence as specific values, $k = 9\times10^{-9}a_\infty^2$ and
$\omega = 10^{-6}\rho_\infty a_\infty^2/\mu_\infty$, which ARES weights with the inlet density; the initial field holds
the density-weighted `rhoK` = $\rho k$ and `rhoOmega` = $\rho\omega$ that the solver transports. See
[Initial Conditions](../user-guide/initial-conditions.md#turbulence) and
[Boundary Conditions](../user-guide/boundaries/inlets-outlets.md).

---

## Running the Simulation

From the case directory, one run, SST on the 137 × 97 grid, with 4 OpenMP threads:

```bash
cd test/flat-plate-turbulent-tmr
./ARES.sh -p 4 solve SST 137x97          # foreground; add -b to run it in the background
```

The options go before the task. `ARES.sh solve`:

1. Copies the solver `bin/ARES` of the repository into `bin/` of the case when it differs from the copy there.
2. Sets `ulimit -s unlimited`, `KMP_STACKSIZE` and `OMP_NUM_THREADS`.
3. Rebuilds the run folder `RUN/SST-137x97`: `make_case.py` writes `INPUT/ic.tec` and `INPUT/bc.txt`, `INPUT/` links
   the tables, `input-SST.ini` becomes `input.ini`.
4. Launches the solver there, with its screen output in `RUN/SST-137x97/log.txt`, and prints one line at the end.

A shorter try: `./ARES.sh -i 20000 solve SST 35x25` (20 000 iterations on the coarsest grid, about two minutes).

---

## Understanding the Output

### Diagnostics on screen

Before iterating, ARES prints a summary of the case set-up (`RUN/SST-137x97/log.txt`), useful for verifying that the
input files were read correctly:

```
 Loading
 =========================================================================================
   Thermodynamics                 OK
   Transport                      OK
   Thermo inversion               OK
   Input file                     OK
   Initial conditions             OK
   Boundary conditions            OK
 =========================================================================================
 [WARNING] Quasi-2D case with symmetry (300) k faces: the z velocity is set to zero and not integrated.
 ...
 Real Fluid model
   Equations                      Navier-Stokes
   Viscous model                  Turbulent, SST
   Point-implicit                 ON (factor on the increment of the turbulence equations)
 ...
 Time
   Scheme                         Third-order Runge-Kutta
   Integration variables          Primitive
   Implicit residual smoothing    Beta set to 0.500000E+00, variables: flow
 Fluxes
   Riemann solver                 HLLC Batten
```

!!! tip "Loading checks"
    If any input is missing or malformed, ARES prints an error and exits, so a clean `Loading … OK` block is a good
    sign that the case is set up correctly. The warning says that the two planes of the 2-D mesh are symmetry planes.

During execution, ARES prints the iteration count and the **pressure residual** every `shell-diter` iterations:

```
ARES | Iter =      100 | Global iter =      100 | Pressure residual = 0.101334E+02
ARES | Iter =      200 | Global iter =      200 | Pressure residual = 0.624760E+01
```

### Output files

In `RUN/SST-137x97/OUTPUT/`:

| File | Content |
|------|---------|
| `field.tec`, `field<N>.tec` | 2-D field (`p`, `u`, `v`, `h`, `rhoK`, `rhoOmega`, `T`, `rho`, `mut` = $\mu_t$, …), final and every 20 000 iterations |
| `wall.tec`, `wall<N>.tec` | Wall quantities of face 3 (`tauX`, `y+`, `pw`, `Tw`, `qw`) |
| `residual-history.dat` | Residuals of every iteration (iteration, time, pressure residual, …) |

---

## Post-Run Verification

One run gives $c_f(x)$ on one grid; the verification takes the three grids of each model, their observed order and
grid limit, and compares them with CFL3D, FUN3D and TAU. Run them all (long: about 50 h of one core in all), in the
background, and check at the end:

```bash
./ARES.sh -b -p 4 -j 3 test     # 4 models x 3 grids, 3 runs at a time with 4 threads each, then verify.py
tail -f RUN/ARES.log            # one line at the end of each run, then tables, criteria, PASS/FAIL
```

With `-b` the task runs detached from the terminal: you can close it, or log out, and come back to `RUN/ARES.log`
(the output of `verify.py` is also in `RUN/verify.log`, its figures in `RUN/figures/`); `./ARES.sh kill` stops it.

`./ARES.sh -b -p 4 test SST` runs the three grids of SST only, and analyses them with the other models taken from
the stored results in `reference/`. Without running anything, `python3 -B verify.py --reference` prints the tables
and the criteria of the stored full form and writes its figures into `RUN/figures/`. See
[Turbulent Flat Plate](../vv/2D-flat-plate-turbulent.md) for the criteria and the short form (`testfast`).

---

## Next Steps

- **Try the other models:** `./ARES.sh -p 4 solve SA 137x97`, `Wilcox2006`, `SSGLRR`.
- **Explore real-fluid physics:** the [HTD case](../vv/htd.md) runs supercritical para-hydrogen with low-Mach
  preconditioning.
- **Study the theory:** see [Real-Fluid Thermodynamics](../theory/physics/thermo/index.md),
  [Low-Mach Preconditioning](../theory/numerics/time/preconditioning.md), and [Turbulence Modelling](../theory/physics/turbulence/index.md).

---

## References

- **NASA Turbulence Modeling Resource:** [https://tmbwg.github.io/turbmodels/flatplate.html](https://tmbwg.github.io/turbmodels/flatplate.html)
- **Menter SST:** Menter, F. R., Kuntz, M., Langtry, R. "Ten years of industrial experience with the SST turbulence model," *Turbulence, Heat and Mass Transfer 4* (2003).
- **Riemann solvers:** Toro, E. F. *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed., Springer, 2009.

---
