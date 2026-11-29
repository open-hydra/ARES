# Turbulent Flat Plate (NASA TMR)

**Case:** `test/flat-plate-turbulent-tmr` (its `README.md` holds the full procedure)

The zero-pressure-gradient flat plate of the NASA Turbulence Modeling Resource (TMR) is the standard check of a
turbulence-model implementation: every code that implements a model correctly approaches the same skin friction as the
grid is refined. ARES runs it with four models, Spalart–Allmaras (SA), SST, Wilcox (2006) $k$-$\omega$ and the
SSG/LRR-$\omega$ Reynolds-stress model, on three grids of the TMR family, and compares the result and its grid limit
with the TMR codes: CFL3D and FUN3D, or CFL3D and TAU for SSG/LRR-$\omega$.

This is a verification of the implementation, not a validation against experiments. The case is that of MOSE
(`test/2D/viscous/flat-plate-turbulent-tmr`), set up in the same way: the same flow, gas, grids, boundaries, free-stream
turbulence, initial field, models, time scheme, iterations and acceptance criteria, with the HLLC Riemann solver and
the primitive update for every model.

**Reference**: NASA TMR, 2D Zero Pressure Gradient Flat Plate Verification Case:
[introduction](https://tmbwg.github.io/turbmodels/flatplate.html),
[grids](https://tmbwg.github.io/turbmodels/flatplate_grids.html), results with
[SA](https://tmbwg.github.io/turbmodels/flatplate_sa.html), [SST-Vm](https://tmbwg.github.io/turbmodels/flatplate_sst.html),
[Wilcox2006-klim-m](https://tmbwg.github.io/turbmodels/flatplate_w06.html) and
[SSGLRR-RSM-w2012](https://tmbwg.github.io/turbmodels/flatplate_ssglrrrsm.html).

---

## The case

A flat plate from $x = 0$ to $x = 2$ m in a domain from $x = -0.333$ to $x = 2$ and from $y = 0$ to $y = 1$, at
$M = 0.2$ and $\mathrm{Re} = 5\times10^6$ per metre, with an adiabatic wall and the free-stream turbulence of the TMR.

| Quantity | Value |
|----------|-------|
| Free stream | $T_\infty = 555$ K, $p_\infty = 10^5$ Pa, $U_\infty = 94.445$ m/s ($M = 0.2$) |
| Gas | calorically perfect air, $c_p = 1004.5$ J/(kg K), $R = 286.998$ J/(kg K), $\gamma = 1.400$ |
| Viscosity, conductivity | constant, $\mu = 1.1858686\times10^{-5}$ Pa s, $k = 0.016544514$ W/(m K) ($\mathrm{Pr} = 0.72$); $\mathrm{Pr}_t = 0.9$ |
| Free-stream turbulence | SA $\tilde\nu = 3\nu_\infty$; SST, Wilcox 2006 $k = 9\times10^{-9}a_\infty^2$, $\omega = 10^{-6}\rho_\infty a_\infty^2/\mu_\infty$; SSG/LRR $R_{ii} = 6\times10^{-9}a_\infty^2$, $R_{ij} = 0$ ($i \ne j$), the same $\omega$ |
| Wall value of $\omega$ | practical, $800\,\nu/d^2$ (`omega-wall-bc = practical`) |
| Initial field | uniform: $p = 99\,999.9$ Pa, $T = 555$ K, $u = 94.445$ m/s; $\tilde\nu = 10^{-6}$ m²/s, or $k = 2.25\times10^{-3}$ m²/s², $\omega = 6250$ s⁻¹ ($R_{ii} = \tfrac23 k$) |

The gas is the one of MOSE (`test/common/Air-viscous` there), as a real-fluid $(p,h)$ table that ARES interpolates
bilinearly: `tables/`, written by ATLAS GPB with `thermo = custom` and a perfect-gas class (`tables/custom.py`,
`tables/input.ini`) and committed, as in MOSE, so that the case runs without ATLAS; `tables/make_tables.sh` rebuilds
them. On its grid, 13 pressures from 0.7 to 1.3 bar and 401 temperatures
from 450 to 650 K, the interpolation is exact in $p$ and, in $h$, exact for $T$, $c_p$, $\mu$ and $k$ and within
$10^{-6}$ for $\rho$, $a$ and the derivatives.

| Boundary | TMR | ARES (`bc.txt`) |
|---|---|---|
| Inflow, $x = -0.333$ | total pressure and temperature, $p_0/p_\infty = 1.02828$, $T_0/T_\infty = 1.008$ | `404`: mass flux $\rho_\infty U_\infty = 59.2935$ kg/(m² s) and $T_\infty$, normal to the face, $p$ from the interior, the free-stream turbulence |
| Outflow, $x = 2$ | static pressure $p_\infty$ | `406` at $p_\infty$ |
| Top, $y = 1$ | far-field Riemann condition | `406` at $p_\infty$ (a slip wall where gas would enter) |
| $y = 0$, $x < 0$ | symmetry | `300` |
| Plate, $0 \le x \le 2$ | adiabatic no-slip wall | `301`, $q = 0$ |
| $k$ faces of the 2-D mesh | – | `300` ($w$ is not integrated) |

`make_case.py` writes `INPUT/ic.tec` and `INPUT/bc.txt` of each run from the grid and the table: the case needs no
ATLAS run.

### Grids

Three grids of the TMR family `flatplate_clust2`, each every other node of the next finer one: 35 × 25, 69 × 49 and
137 × 97 nodes (816, 3264 and 13 056 cells, 28, 56 and 112 cells on the plate), four, three and two levels below the
finest grid of the TMR, 545 × 385. The files are those of the TMR (`MESH/*.p2dfmt`).

### Numerics

| Parameter | SA | SST | Wilcox 2006 | SSG/LRR-$\omega$ |
|---|---|---|---|---|
| `riemann-solver`, `integration-variables` | HLLC, prim | HLLC, prim | HLLC, prim | HLLC, prim |
| `cfl` / `vnn` | 0.8 / 0.3 | 0.8 / 0.3 | 1.0 / 1.0 | 0.8 / 0.3 |
| `time-scheme` | RK3, local time step | RK3, local time step | RK3, local time step | RK3, local time step |
| `irs-beta` (`irs-variables = flow`) | 0.5 | 0.5 | 0.5 | 0.5 |
| Reconstruction | MUSCL, van Leer | MUSCL, van Leer | MUSCL, van Leer | MUSCL, van Leer |
| `point-implicit` | on | on | on | on |
| Iterations | 300 000 | 300 000 | 300 000 | 300 000 |

These are the values of the MOSE case, but for the Riemann solver and the update (MOSE: AUSM+ for SA, SLAU for SST and
SSG/LRR, HLLC for Wilcox 2006, on the conservative variables). Every run makes all its iterations
(`res-threshold = 1e-300`) and writes a numbered solution every 20 000 (`sol-overwrite = false`): the last three and
the final one give the iterative error.

### Differences from the TMR and from MOSE

A margin $m$ in the acceptance criteria accounts for the differences from the TMR setup, as in MOSE:

| Difference | Effect on $c_f$ |
|---|---|
| Top boundary: outflow at $p_\infty$ instead of a far-field condition | about 0.3 % (estimated by MOSE from the edge velocity; the TMR reports < 0.2 % for a similar change) |
| Constant viscosity instead of Sutherland's law | 0.09 % (measured by MOSE with SA on the 69 × 49 grid) |
| SA: without the $f_{t2}$ term (SA-noft2) | none for this case, according to the TMR |
| SST: SST-2003m instead of SST-Vm (strain rate instead of vorticity, other limiter and constants) | not measured; the TMR finds the variants nearly identical here |
| Wilcox 2006: exact production (klim-e) instead of $2\mu_t S_{ij}S_{ij}$ | below $3\times10^{-4}$ of the production (MOSE) |
| SSG/LRR-$\omega$: second-order advection of the turbulence variables, where CFL3D and TAU used first order | changes how $c_f$ approaches its limit, not the limit |

The margin is $m$ = 0.5 % for SA and 1 % for the other three models. The differences from MOSE are not covered by it:

| Difference from MOSE | |
|---|---|
| Inflow | ARES has no inlet at total pressure and temperature (`401`): `404` with the mass flux and the static temperature of the free stream (at $p = p_\infty$ both give the free stream) |
| Outlet and top (`406`) | same type and data, another implementation: MOSE takes the face state from the outgoing Riemann invariant and the isentropic relation at $p_\infty$, ARES solves the HLLC Riemann problem between the reconstructed cell state and the cell state at $p_\infty$ |
| $k$ faces | `300` (ARES does not integrate $w$) where MOSE has `0` |
| Riemann solver, update | HLLC and `prim` for every model (MOSE: AUSM+, SLAU, HLLC on the conservative variables) |
| Reconstructed variables | $p, u, v, w, h$ (MOSE: $\rho, u, v, w, p$) |
| Gas | the same perfect gas, interpolated in a table (exact, or within $10^{-6}$) where MOSE evaluates it in closed form |

The flux, the update and the reconstruction change $c_f$ on a given grid through the numerical dissipation, not its
grid limit; the boundaries change the flow outside the layer by a small amount, as the top boundary of the TMR
differences above.

---

## Acceptance criteria

The quantities are $c_f = |\tau_x|/q_\infty$ at the face centres of the plate, with $q_\infty = \gamma p_\infty M^2/2$
= 2800 Pa; $c_f$ at $x = 0.970084071$ and at $x = 1.90334$ (linear interpolation between the two nearest face
centres); the drag coefficient $C_D = \sum c_f\,\Delta x/2$ over the plate. The iterative error $e_{it}$ of a quantity
is its largest minus its smallest value over the last three numbered solutions and the final one.

From the three grids (1 the finest, ratio 2), as in the TMR summary of Celik et al. (2008): the observed order
$p = \ln|\varepsilon_{32}/\varepsilon_{21}|/\ln 2$ ($\varepsilon_{21} = f_2 - f_1$, $\varepsilon_{32} = f_3 - f_2$),
the limit $f_{ext} = (2^p f_1 - f_2)/(2^p - 1)$, the grid convergence index $GCI = 1.25\,|\varepsilon_{21}/f_1|/(2^p - 1)$
and the uncertainty $U = GCI\,|f_1| + e_{it}$. The formal order 2 and the factor 3 replace $p$ and 1.25 for
oscillatory or diverging convergence, for $p < 0.5$ or $p > 4$, or when a difference of the grids is below
$10\,e_{it}$. For each model:

- **(d) converged runs**: $e_{it} \le GCI\,|f_1|/10$, for $c_f(0.97)$, $c_f(1.90)$ and $C_D$;
- **(1) finest grid**: on the 137 × 97 grid, $c_f(0.97)$ inside the band of CFL3D and the second TMR code on the same
  grid, widened by $m\,c_f$: $|c_f - (c_\mathrm{CFL3D} + c_2)/2| \le |c_\mathrm{CFL3D} - c_2|/2 + m\,c_f$ (reported,
  not required, on the two coarser grids);
- **(2) grid limit**: $|f_{ext} - c_\mathrm{CFL3D,\,545\times385}| \le U + m\,c_{f,1}$, for $c_f(0.97)$.

For SSG/LRR-$\omega$ the analysis also reports $u^+(y^+)$ in the column of cells nearest $x = 0.97$ of the 137 × 97
grid against CFL3D on the 545 × 385 grid (RMS over $2 < y^+ < 1000$), and the Reynolds stresses of that column.

---

## Running and verifying

Everything runs from the case folder with `ARES.sh` (the options go before the task) and is checked with `verify.py`
(numpy; matplotlib for the figures), which `ARES.sh test` and `testfast` run at the end:

```bash
cd test/flat-plate-turbulent-tmr
source <oneAPI>/mpi/<version>/env/vars.sh   # the MPI runtime, for a build that links MPI
./ARES.sh -b -p 4 -j 3 test     # full form: 4 models x 3 grids, 300 000 iterations each, then verify.py
tail -f RUN/ARES.log            # one line at the end of each run, then the output of verify.py
cp RUN/reference/* reference/   # store the results of the full form
./ARES.sh -b testfast           # short form: restarts from the stored 35x25 solutions, then verify.py
```

With `-b` the whole task (the runs and `verify.py`) runs detached from the terminal, in a session of its own
(`setsid`, with the hang-up signal ignored): it goes on when the terminal is closed or the user logs out, also over
`ssh`, and stops only at its end, with `./ARES.sh kill`, or with the machine. The environment is that of the shell
that launches it (load the MPI runtime first). While it runs, a second `solve`, `test` or `testfast` in the same
folder is refused, since it would rebuild the run folders. The output of `verify.py` is also in `RUN/verify.log`, and
the exit status of the task is the last line of `RUN/ARES.log`.

| Task | Runs | Folder |
|------|------|--------|
| `test [model ...]` | the models named (all four by default) on the three grids, from the uniform field: the **full form** | `RUN/<model>-<grid>` |
| `solve <model> <grid>` | one run of the full form, e.g. `solve SST 137x97` | `RUN/<model>-<grid>` |
| `testfast [model ...]` | 5000 iterations from the converged 35 × 25 solution of the stored full form: the **short form** | `RUN/<model>-35x25-short` |
| `kill` | stops the task started with `-b` | |

| Option | Meaning |
|--------|---------|
| `-p <n>` | OpenMP threads of each run (default 1) |
| `-j <n>` | runs at a time (default 1: one after the other) |
| `-i <n>` | iterations of each run (default 300 000, a numbered solution every $n/15$; `testfast` 5000) |
| `-b` | the task in the background, detached from the terminal (it goes on after the terminal is closed or the user logs out): log in `RUN/ARES.log`, PID in `RUN/.ID` |
| `-n` | `test`, `testfast`: no `verify.py` at the end |

Each run folder holds its `input.ini` (from `input-<model>.ini`, with the iterations of the form), `INPUT/ic.tec` and
`INPUT/bc.txt` (from `make_case.py`), links to the tables of `tables/`, `log.txt`, `err.txt` and `OUTPUT/`
(`field<N>.tec`, `wall<N>.tec` every 20 000 iterations, the final `field.tec`, `wall.tec`, `residual-history.dat`).
`ARES.sh` copies the solver `bin/ARES` of the repository into `bin/` of the case when it differs. With a build that
links MPI, its runtime must be in the environment (Intel MPI: `source <oneAPI>/mpi/<version>/env/vars.sh`).

`verify.py` (run by hand, `python3 -B verify.py`, or by `ARES.sh` at the end of `test` and `testfast`) reads
`RUN/form.txt`, which `ARES.sh` writes, and analyses the form that was run:

- after `test`: the full form, from the runs of `RUN/` for the models run and from `reference/` for the others. It
  prints for each model and grid $c_f(0.97)$, $c_f(1.90)$, $C_D$ and $y^+_{max}$ with their iterative error, the
  observed order, limit, GCI and uncertainty of the three quantities, criteria (d), (1) and (2), the observed orders of
  the TMR codes on the same grids, the velocity outside the layer and the fall of the pressure residual; it writes the
  figures in `RUN/figures/` ($c_f(0.97)$ against the grid size with the limit, and $c_f(x)$ on the three grids, against
  the TMR codes; for SSG/LRR-$\omega$ also $u^+$ and the Reynolds stresses) and the files of `reference/` in
  `RUN/reference/`. `python3 -B verify.py --full [model ...]` does the same after runs made one by one with `solve`;
- after `testfast`: each restart must have made its iterations and kept $c_f(0.97)$, $c_f(1.90)$ and $C_D$ within
  $10^{-5}$ (relative) of the stored converged values; then the criteria are computed again from the stored full form
  (`python3 -B verify.py --reference` does this part alone).

It exits with 0 when the criteria hold, 1 otherwise. The short form guards the steady state of the 35 × 25 grid in a
few minutes: a change of ARES that moves that steady state moves the restart away from it. When a change moves it on
purpose, run the full form again and store `RUN/reference/` in `reference/`.

**Cost.** At one thread (measured with four runs side by side on a loaded workstation) an iteration takes 5 to 9 ms on the 35 × 25 grid, 17 to 29 ms on 69 × 49 and 95 to 115 ms on 137 × 97: 25 to 45 min, 1.5 to 2.5 h and 8 to 10 h for 300 000 iterations, about 50 h of one core for the twelve runs (SSG/LRR-ω the slowest). The runs write about 2 GB in `RUN/`, which git ignores.

---

## Results

!!! note "Not yet run with this setup"
    The full form has not been run yet with the setup above, so `reference/` holds only the TMR data
    (`reference/tmr/`) and `testfast` waits for it. The tables of the results, the grid limits and the figures of this
    page are those that `verify.py` prints and writes after the full form: copy the figures of `RUN/figures/` into
    `docs/vv/img/`.

---

## Limits

- Only three grids: the two finest grids of the TMR are not run.
- The effect of the wall spacing ($y^+$ study of the TMR) is not run.
- The SST and Wilcox 2006 variants differ from those of the TMR data, and their effect is not measured.
- The Reynolds stresses of SSG/LRR-$\omega$ are not compared with the TMR codes, which give them only as contour plots.
