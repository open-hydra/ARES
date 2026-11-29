# Turbulent flat plate of the NASA TMR

Verification of SA, SST, Wilcox 2006 and SSG/LRR-ω against the NASA Turbulence Modeling Resource flat plate, on three
grids of the TMR family. It is the case of MOSE (`test/2D/viscous/flat-plate-turbulent-tmr` of MOSE), set up in the
same way: the same flow, gas, grids, boundaries, free-stream turbulence, initial field, models, time scheme, iterations
and acceptance criteria. Two things differ by choice: every model runs with the HLLC Riemann solver and the primitive
update (`integration-variables = prim`), where MOSE uses AUSM+, SLAU or HLLC on the conservative variables. The results
are discussed in the documentation, [Verification & Validation > Turbulent Flat Plate](../../docs/vv/2D-flat-plate-turbulent.md);
this file holds the setup of the runs, the acceptance procedure and how to run the case.

| Path | Content |
|------|---------|
| `ARES.sh` | the runs: `test` (full form), `testfast` (short form), `solve <model> <grid>`, `kill` |
| `make_case.py` | `INPUT/ic.tec` and `INPUT/bc.txt` of one run, from the grid and the table |
| `input-<model>.ini` | the `input.ini` of each model (`ARES.sh` sets the iterations of the form) |
| `verify.py` | the analysis: tables, criteria, figures (needs numpy; matplotlib for the figures) |
| `MESH/` | the three grids of the TMR (`flatplate_clust2_*.p2dfmt`) |
| `tables/` | the gas: `thermo.dat`, `transport.dat`, `phase.txt`, written by ATLAS GPB and committed, and the recipe that rebuilds them (`input.ini`, `custom.py`, `make_tables.sh`) |
| `reference/tmr/` | the TMR data: $c_f$ along the plate, $c_f(0.97)$ on the grids, velocity profiles |
| `reference/` | the stored results of the full form (`levels.json`, `wall-<model>-<grid>.tec`, `field-35x25-<model>.tec`, the SSG/LRR profile), written by `verify.py` into `RUN/reference/` and copied here |
| `RUN/` | the runs (not versioned) |

## Problem setup

A plate from $x = 0$ to $x = 2$ in a domain from $x = -0.333$ to $x = 2$ and from $y = 0$ to $y = 1$, at
$M = 0.2$ and $Re = 5\times10^6$ per unit length (the TMR). Here $T_\infty = 555$ K and $p_\infty = 10^5$ Pa,
with a constant viscosity of $1.1858686\times10^{-5}$ Pa·s, which gives $Re = 5.0\times10^6$ per metre.

| Boundary | TMR | MOSE | This case |
|---|---|---|---|
| Inflow, $x = -0.333$ | total pressure and temperature, $p_0/p_\infty = 1.02828$, $T_0/T_\infty = 1.008$, one quantity from the interior | `401` at the same $p_0$ and $T_0$, flow normal to the face | `404`: mass flux $g = \rho_\infty U_\infty = 59.2935$ kg/(m² s) and $T_\infty = 555$ K, flow normal to the face, the pressure from the interior |
| Outflow, $x = 2$ | static pressure $p_\infty$ | `406` at $p_\infty$ | `406` at $p_\infty$ (another implementation, below) |
| Top, $y = 1$ | far-field Riemann condition | `406` at $p_\infty$ | `406` at $p_\infty$; where gas would enter, the face acts as a slip wall |
| $y = 0$, $x < 0$ | symmetry | `300` | `300` |
| Plate, $0 \le x \le 2$ | adiabatic no-slip wall | `301`, $q = 0$ | `301`, $q = 0$ |
| $k$ faces (the two planes of the 2-D mesh) | – | `0` | `300`: ARES sets $w$ to zero and does not integrate it |

The free-stream turbulence is that of the TMR runs, as in MOSE: $\tilde\nu_\infty = 3\,\nu_\infty$ for SA,
$k_\infty = 9\times10^{-9}\,a_\infty^2$ and $\omega_\infty = 10^{-6}\,\rho_\infty a_\infty^2/\mu_\infty$ for SST and
Wilcox 2006, and for SSG/LRR-ω the isotropic stresses of the same $k_\infty$,
$R_{11} = R_{22} = R_{33} = 6\times10^{-9}\,a_\infty^2$, with $R_{12} = R_{13} = R_{23} = 0$ and the same
$\omega_\infty$ (the values of CFL3D). Here $\tilde\nu_\infty = 5.6667\times10^{-5}$ m² s⁻¹,
$k_\infty = 2.00699\times10^{-3}$ m² s⁻², $R_{ii} = 1.33799\times10^{-3}$ m² s⁻² and $\omega_\infty = 11\,806$ s⁻¹
(computed with $R = 287$ J/(kg·K) and $\gamma = 1.4$, the numbers of MOSE). The inlet takes them as specific values and
multiplies them by the density of its face. The wall value of $\omega$ is the practical one,
$\omega = 10 \cdot 6\nu/(\beta_1 d^2) = 800\,\nu/d^2$ with $d$ the distance of the centre of the wall cell
(`omega-wall-bc = practical`), the value of the original SST reference that the TMR gives, also for Wilcox 2006 and
SSG/LRR-ω. The initial field is uniform, that of the MOSE runs: $p = 99\,999.897$ Pa, $T = 555$ K,
$u = 94.4452$ m/s, with $\tilde\nu = 10^{-6}$ m² s⁻¹ (SA), or $k = 2.25\times10^{-3}$ m² s⁻² and $\omega = 6250$ s⁻¹
(SST, Wilcox 2006; SSG/LRR-ω the isotropic stresses of that $k$, $R_{ii} = 1.5\times10^{-3}$ m² s⁻², and no shear
stresses), density-weighted as ARES reads them.

**Gas.** Air as a calorically perfect gas with a constant viscosity, the gas of MOSE (`test/common/Air-viscous` of
MOSE): $c_p = 1004.5$ J/(kg·K), $R = R_u/28.970418 = 286.998$ J/(kg·K) ($\gamma = 1.400$), $\mu = 1.1858686\times10^{-5}$
Pa·s, $k = 0.016544514$ W/(m·K) ($\mathrm{Pr} = 0.72$); $\mathrm{Pr}_t = 0.9$ (`Prt`). ARES reads it as a real-fluid
table on a $(p, h)$ grid, `tables/`: 13 pressures from 0.7 to 1.3 bar and 401 temperatures from 450 to 650 K. The
bilinear interpolation of ARES is exact in $p$ for every column and in $h$ for $T$, $c_p$, $\mu$ and $k$, and within
$10^{-6}$ for $\rho$, $a$ and the derivatives. ATLAS GPB writes it, with `thermo = custom` and the `PerfectGas` class of
the ATLAS documentation in `tables/custom.py` (`tables/input.ini`). The tables are committed, as `Air-viscous` in MOSE,
so that the case runs without ATLAS and does not depend on its version; `tables/make_tables.sh` rebuilds them
(`source <ATLAS>/scripts/setvars.sh` first; on a machine without conda,
`ATLAS_PYTHON=<conda envs>/ct-env/bin/python ./make_tables.sh`).

**Differences from the TMR, with their effect** (those of MOSE, see the MOSE README for the measurements).

- *Top boundary.* An outflow at $p_\infty$ in place of the far-field condition. As an order of magnitude, $c_f$
  referred to $U_\infty$ scales about as $u_e^2$, so a difference of 0.13 % in the velocity outside the layer is worth
  about 0.3 % of $c_f$; the TMR notes that moving the top boundary down to $y = 0.48$ changed $c_f$ at $x = 0.97$ and
  the drag by less than 0.2 %.
- *Viscosity.* Constant, where the TMR uses Sutherland's law: with Sutherland's law MOSE measured with SA on the
  69 × 49 grid a $c_f(0.97)$ higher by 0.09 %.
- *Model variants.* The TMR data are SA, SST-Vm and Wilcox2006-klim-m; ARES runs, as MOSE,
    - SA without the $f_{t2}$ term (SA-noft2), which the TMR says gives essentially identical results for this case;
    - SST-2003m (`sst-production = incompressible`, `k-energy-coupling = false`: the strain rate in $\mu_t$ and in
      $P = \mu_t S^2$, the limiter $10\beta^*\rho\omega k$, the 2003 constants), where SST-Vm takes the vorticity,
      the limiter 20 on the production of $k$ alone and the constants of the original model;
    - Wilcox2006-klim-e (the exact production $\tau_{ij}\,\partial u_i/\partial x_j$), where the TMR codes approximate
      it with $2\mu_t S_{ij}S_{ij}$, which the TMR calls very accurate for this flow;
    - SSG/LRR-ω: the model of the TMR data, SSGLRR-RSM-w2012 (`turbulence = SSGLRR`).
- *Advection of the turbulence variables.* For SSG/LRR-ω CFL3D and TAU used first-order upwinding for the advection
  terms of the model; ARES reconstructs the turbulence variables with MUSCL, as the mean flow. This changes how $c_f$
  approaches its limit as the grid is refined, not the limit.

The margin $m$ of the criteria below is for these differences, as in MOSE.

**Differences from MOSE.**

- *Inflow.* ARES has no inlet at total pressure and temperature: the inlet `404` holds the mass flux and the static
  temperature of the free stream, with the pressure from the interior. In the steady state both give the free stream
  at $p \approx p_\infty$; a pressure at the inlet higher than $p_\infty$ by $\delta p$ gives there a velocity lower
  by $\delta p/p_\infty$ (relative) with `404` and by $\delta p/(\gamma M^2 p_\infty)$, 18 times as much, with `401`.
- *Fluxes and update.* HLLC and the primitive update for every model (MOSE: AUSM+ for SA, SLAU for SST and
  SSG/LRR-ω, HLLC for Wilcox 2006, conservative update). They change the path to the steady state and, through the
  numerical dissipation, $c_f$ on a given grid, not its grid limit.
- *Outlet and top boundary (`406`).* The same type and data, implemented differently: MOSE builds the face state from
  the outgoing Riemann invariant of the cell and the isentropic relation at $p_\infty$; ARES solves the HLLC Riemann
  problem between the state of the cell, reconstructed with MUSCL, and the state of the cell at $p_\infty$. The
  relaxation factor of the records is 1, which both take as the plain $p_\infty$.
- *Reconstruction and gas.* Both reconstruct primitive variables, but not the same ones: MOSE $\rho$, $u$, $v$, $w$, $p$,
  ARES $p$, $u$, $v$, $w$, $h$ (and the turbulence variables). MOSE evaluates the perfect gas in closed form, ARES
  interpolates its table (exact, or within $10^{-6}$).
- *Initial field.* MOSE holds the density that ATLAS ICB computed with $R = 287$ (0.6278084 kg/m³), ARES the temperature
  555 K with the $R$ of the gas (0.6278091 kg/m³): a difference of $10^{-6}$ in the start, not in the steady state.
- *Residual.* The residual of `residual-history.dat` is that of the pressure (MOSE: the density).
- *Not yet as in MOSE.* `reference/` holds no stored full form yet (MOSE: `levels.json`, the twelve wall outputs, the
  converged 35 × 25 fields), so the short form waits for it; the short form is not registered in CTest (MOSE:
  `FlatPlateTMR.<model>`, `FlatPlateTMR.Reference`, `FlatPlateTMRFull`). `ARES.sh` also has `-j`, `-b`, `-n`, `kill`
  and runs `verify.py` at the end of `test` and `testfast`, which `MOSE.sh` does not.

## Grids

Three grids of the TMR family `flatplate_clust2`, each every other node of the next finer one:
35 × 25, 69 × 49 and 137 × 97 nodes (816, 3264 and 13 056 cells), with 29, 57 and 113 nodes on the plate,
four, three and two levels below the finest grid of the TMR, 545 × 385. The 273 × 193 and 545 × 385
grids are not run. The 2-D mesh has two planes of nodes at $z = \mp 5\times10^{-4}$ m, as in MOSE.

## Numerical setup

| Parameter | SA | SST | Wilcox 2006 | SSG/LRR-ω |
|---|---|---|---|---|
| Riemann solver | HLLC | HLLC | HLLC | HLLC |
| Update | primitive | primitive | primitive | primitive |
| CFL / VNN | 0.8 / 0.3 | 0.8 / 0.3 | 1.0 / 1.0 | 0.8 / 0.3 |
| Time scheme | RK3, local time step (steady) | RK3, local time step (steady) | RK3, local time step (steady) | RK3, local time step (steady) |
| IRS $\beta$ (flow equations, `irs-variables = flow`) | 0.5 | 0.5 | 0.5 | 0.5 |
| Space reconstruction | MUSCL, van Leer | MUSCL, van Leer | MUSCL, van Leer | MUSCL, van Leer |
| Point-implicit factor of the turbulence equations | on | on | on | on |
| Iterations | 300 000 | 300 000 | 300 000 | 300 000 |

These are the values of MOSE but for the Riemann solver and the update. `res-threshold = 1e-300`: every run makes all
its iterations (MOSE never reached its default threshold). Each run writes a numbered solution every 20 000 iterations
(`sol-overwrite = false`).

## Criterion

As in MOSE. The quantities are $c_f = |\tau_x|/q_\infty$ with $q_\infty = \gamma p_\infty M^2/2$ = 2800 Pa at the face
centres of the plate; $c_f$ at $x = 0.970084071$ and $x = 1.90334$, by linear interpolation between the two nearest
face centres; and the drag coefficient $C_D = \sum c_f\,\Delta x / 2$ over the plate. The iterative error $e_{it}$ of a
quantity is the largest minus the smallest value over the last three numbered solutions and the final one.

On the three grids (1 the finest, 3 the coarsest, ratio 2), as in the TMR summary of the procedure of
Celik et al. (2008): $\varepsilon_{21} = f_2 - f_1$, $\varepsilon_{32} = f_3 - f_2$, the observed order
$p = \ln|\varepsilon_{32}/\varepsilon_{21}|/\ln 2$, the limit $f_{ext} = (2^p f_1 - f_2)/(2^p - 1)$,
$GCI = 1.25\,|\varepsilon_{21}/f_1|/(2^p - 1)$ and the uncertainty $U = GCI\,|f_1| + e_{it}$, with $e_{it}$ the largest
of the three grids. The formal order 2 and the factor 3 replace $p$ and 1.25 for oscillatory or diverging convergence,
for $p < 0.5$ or $p > 4$, or when a difference of the grids is below $10\,e_{it}$.

- **(d)** $e_{it} \le GCI\,|f_1|/10$, for $c_f(0.97)$, $c_f(1.90)$ and $C_D$;
- **(1)** on each grid, $|c_f(0.97) - (c_\mathrm{CFL3D} + c_2)/2| \le |c_\mathrm{CFL3D} - c_2|/2 + m\,c_f$,
  against CFL3D and the second code of the TMR data on the same grid, $c_2$: FUN3D, TAU for SSG/LRR-ω;
- **(2)** $|f_{ext} - c_\mathrm{CFL3D,\,545\times385}| \le U + m\,c_{f,1}$, for $c_f(0.97)$,

with $m$ = 0.5 % for SA and 1 % for SST, Wilcox 2006 and SSG/LRR-ω. The case passes when, for each model, (d) holds for
the three quantities, (1) holds on the 137 × 97 grid and (2) holds. (1) on the two coarser grids is given for
comparison and is not required. For SSG/LRR-ω `verify.py` also reports $u^+(y^+)$ in the column of cells nearest
$x = 0.97$ of the 137 × 97 grid against CFL3D (545 × 385) and the Reynolds stresses of that column.

## Running the case

The solver is `bin/ARES` of the repository (`./install.sh compile`), which `ARES.sh` copies into `bin/` of the case
when it differs. With a build that links MPI, its runtime must be in the environment (Intel MPI:
`source <oneAPI>/mpi/<version>/env/vars.sh`), also for a run of one process. The options go before the task.

- **Full form**: `./ARES.sh test` runs the twelve cases from the uniform field, each in its folder `RUN/<model>-<grid>`,
  and `./ARES.sh test <model> ...` the cases of the models named; `-p <threads>` gives each run its threads, `-j <n>`
  runs `n` of them at a time. At the end it runs `python3 -B verify.py` (`-n` skips it), which gives the tables, the
  criteria and the figures (`RUN/figures/`) and writes in `RUN/reference/` the files of `reference/`, from the runs of
  `RUN/` for the models run and from `reference/` for the others; its output is also in `RUN/verify.log`. One run:
  `./ARES.sh solve <model> <grid>` (then `python3 -B verify.py --full [model ...]` once the three grids of the models
  are in `RUN/`). At one thread (measured with four runs side by side on a loaded workstation) an iteration takes 5 to
  9 ms on the 35 × 25 grid, 17 to 29 ms on 69 × 49 and 95 to 115 ms on 137 × 97: 25 to 45 min, 1.5 to 2.5 h and 8 to
  10 h for 300 000 iterations, about 50 h of one core for the twelve runs (SSG/LRR-ω the slowest). The runs write about
  2 GB in `RUN/`, which git ignores.
- **Short form**: `./ARES.sh testfast [model ...]` restarts each model from its converged 35 × 25 solution
  (`reference/field-35x25-<model>.tec`) for 5000 iterations, and then `verify.py` checks that each restart did its
  iterations and that $c_f(0.97)$, $c_f(1.90)$ and $C_D$ stay within $\tau = 10^{-5}$ (relative) of the converged
  values, and computes again the tables and the criteria from the stored results of the full form. It guards the
  steady state of the 35 × 25 grid: a change of ARES that moves it starts the restart away from its own steady state.
  It needs `reference/` from a full form.
- **In the background**: `-b` runs the whole task, runs and `verify.py`, detached from the terminal (`setsid`, the
  hang-up signal ignored): it goes on when the terminal is closed or the user logs out, also over `ssh`, with the
  environment of the shell that launched it (load the MPI runtime first). Log in `RUN/ARES.log` (one line at the end of
  each run, then the output of `verify.py` and the exit status), PID in `RUN/.ID`; `./ARES.sh kill` stops the task and
  its runs. While it runs, another task in the same folder is refused.
- When a change of ARES moves the steady state, run the full form, copy `RUN/reference/` to `reference/`, and take the
  tables and the figures of the documentation page from the output of `verify.py`.

```bash
cd test/flat-plate-turbulent-tmr
source <oneAPI>/mpi/<version>/env/vars.sh   # for a build with Intel MPI
./ARES.sh -b -p 4 -j 3 test       # full form + verify.py, in the background (or: test SST, for one model)
tail -f RUN/ARES.log              # one line at the end of each run, then the output of verify.py
cp RUN/reference/* reference/     # store the full form
./ARES.sh -b testfast             # short form + verify.py
```
