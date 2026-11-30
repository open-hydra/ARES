# Convergence & Numerical Tuning

[Input Parameters](registry.md) lists *what* every `[ARES-Numerics]` and `[ARES-IO]` key is. This page is about *when to reach for them* — the practical levers that get a stubborn case to converge, and the ones that let you watch and steer a run while it is going.

---

## Steady state or time-accurate?

The single switch that changes the meaning of everything else is `time-accurate`.

| | `time-accurate = .false.` (default) | `time-accurate = .true.` |
|---|---|---|
| Time step | **local** — every cell marches at its own stability limit | **global** — every cell is overwritten with the domain-wide minimum |
| Physical time | set to $-1$ and never advanced (the output files carry minus the global iteration count as their time) | accumulated as $t \mathrel{+}= \Delta t_\text{global}$ |
| Use for | steady RANS, fastest route to a converged field | unsteady/URANS, anything where the transient is the answer |

Local time stepping is a convergence accelerator, not a physical integration: cells with small volumes take small steps and large cells take large ones, so the field reaches steady state in far fewer iterations. The price is that intermediate states are meaningless. In steady mode the shell line has no time column (`Iter`, `Global iter`, the pressure residual), and the output files carry minus the global iteration count as their time — **watch the residual, not the time**.

---

## The two stability numbers

`cfl` (required) and `vnn` set the convective and the diffusive rates of one additive rule for the local step ([theory](../theory/time-integration.md#local-time-step)):

$$
\frac{1}{\Delta t} =
\frac{1}{\mathrm{CFL}} \sum_d \bigl( |\mathbf u\cdot\nabla\xi_d| + a\,|\nabla\xi_d| \bigr)
+ \frac{D_{\max}}{\mathrm{VNN}} \sum_d |\nabla\xi_d|^2 ,
$$

with $|\nabla\xi_d|$ the inverse of the width of the cell across its faces of direction $d$ and $D_{\max}$ the largest diffusivity of the equations (in a gas the energy one, $(k_\ell + \mu_t c_p/\text{Pr}_t)/(\rho c_v)$). The directions and the two rates add up: a cell where both matter takes a step smaller than either limit alone.

With `integration-variables = prec` the convective wave speed in the first sum is itself replaced by its preconditioned counterpart, so the step no longer collapses as the Mach number falls.

On a wall-resolved viscous mesh the near-wall cells are thin, $|\nabla\xi|^2$ grows and **the VNN term dominates** — raising `cfl` alone then buys nothing. If the step seems pinned regardless of `cfl`, `vnn` is what is binding.

---

## Getting a run off the ground: `cfl-rise-threshold`

The most common failure is not a bad scheme, it is the first fifty iterations. A uniform initial field against a strong boundary condition — an imposed heat flux, a large pressure ratio, an impulsive inflow — produces a transient far more violent than the solution it converges to.

`cfl-rise-threshold = N` ramps the step linearly over the first `N` iterations:

```fortran
if ( domain%iter < rampa_iter ) dtcell = dtcell * domain%iter / rampa_iter
```

At iteration 1 the step is $1/N$ of nominal, at iteration `N` it is full. `0` (the default) disables it.

Note that it scales $\Delta t$ itself, so it ramps the convective **and** viscous limits together. Typical values are a few hundred to a few thousand iterations — enough to cover the initial transient, short enough not to waste the run. If a case diverges in the first handful of iterations and is stable afterwards, this is the first key to try, before lowering `cfl` permanently.

---

## Buying a larger CFL: implicit residual smoothing

`irs-beta = β > 0` smooths the residual before the update,

$$
R^\ast = R + \beta\,\nabla^2 R^\ast
$$

solved with Jacobi sweeps applied one direction at a time — in each direction

$$
R^\ast_i = \frac{R_i + \beta\,(R^\ast_{i-1} + R^\ast_{i+1})}{1 + 2\beta}
$$

Smoothing the residual widens the stability envelope of the explicit scheme, so IRS is how you run at a CFL the bare Runge–Kutta would not tolerate. `irs-beta = 0` makes it a no-op; the useful range is a few tenths, and `irs-beta = 0.5` damps the shortest wave the most (the two Jacobi sweeps give it the gain $(1+4\beta^2)/(1+2\beta)^2$, $1/2$ at $\beta = 0.5$; a larger $\beta$ damps it less). It costs a sweep per direction per stage, so it pays only if it lets you raise `cfl` by more than that overhead. See [Time Integration](../theory/time-integration.md) for the derivation.

---

## Low-Mach cases: preconditioning

When the Mach number is low the acoustic and convective scales separate and a density-based scheme stalls. `integration-variables = prec` switches the update to preconditioned variables; `preconditioning-Uref` sets the reference velocity (negative ⇒ local sound speed) and `preconditioning-eps-min` the lower cut-off (negative ⇒ 0.10).

It takes the preconditioned flux `riemann-solver = HLLC Prec` (the set-up stops on any other solver): with another flux the dissipation would still scale on the acoustic speed. Full treatment in [Low-Mach Preconditioning](../theory/preconditioning.md).

---

## Multigrid

`[ARES-Multigrid]` takes one `levelN-iter` per grid level, each becoming that level's iteration budget. Iterating on coarse levels first removes the low-frequency error cheaply; see [Time Integration](../theory/time-integration.md). The shell line names the grid level (`ARES Grid Level n | Iter = ...`) when the run starts on a coarse level with a `levelN-iter` above 0 on some coarse level; with every coarse `levelN-iter` at 0, each coarse level runs one iteration and the run goes on on the finest level, whose coarser levels serve the multigrid cycle: the shell line is then that of a single grid (`ARES | Iter = ...`).

### Multigrid cycle (FAS)

`cycle` in `[ARES-Multigrid]` makes the levels below the one being computed a multigrid cycle (Full Approximation Scheme, [theory](../theory/time-integration.md#multigrid-cycle-fas)), for steady runs. With `cycle = none`, the default, the coarse levels only give the starting solution of the finer ones (grid sequencing). The levels still run from the coarsest to the finest, so level 2 has its cycle on levels 3, 4, ... and level 1 on levels 2, 3, ...; the coarsest level has none.

```ini
[ARES-Multigrid]
levels = 4
level4-iter = 20000
level3-iter = 20000
level2-iter = 20000
cycle = w
```

The keys and their defaults are those of MOSE: `cycle` (`none`, `v`, `w`), `pre-iter` (2), `post-iter` (0), `coarse-iter` (1), `damp-restriction` (1.0), `damp-prolongation` (0.5), `cycle-start` (0), `cycle-turbulence` (`.false.`) and `cycle-turbulence-start` (0); their meaning is in the [Parameter Registry](registry.md#ares-multigrid) and in the [MOSE User Guide](https://open-hydra.github.io/MOSE/user/input/#multigrid-cycle-fas). Every key is read again with `input.ini` during the run. The arrays of the cycle are allocated at set-up: `cycle = none` switches it off during the run, but `v` or `w` written during a run started with `none` is an error of the reading (see `ini-error` [below](#steering-a-run-without-restarting-it-ini-diter)), as is every other value that the set-up refuses. The set-up stops the run with `time-accurate = true`, with `levels = 1`, with `pre-iter + post-iter` below 1, and with `cycle-turbulence = .true.` and SSG/LRR.

The settings that MOSE recommends ([guidelines](https://open-hydra.github.io/MOSE/vv/fas-cycles/#guidelines)) hold for ARES: start from the defaults, with no implicit residual smoothing (`irs-beta = 0`); with Spalart–Allmaras try `cycle-turbulence = .true.`; with the k–ω models keep it off. The gains measured on a real-fluid case, the supercritical hydrogen pipe, are in [Supercritical Heat Transfer](../vv/htd.md#multigrid-cycle).

---

## Trading accuracy for robustness in space

Two keys, both in `[ARES-Numerics]`, ordered here from most robust to most accurate:

- `space-reconstruction` — `first-order`/`none` is unconditionally the most forgiving; `MUSCL` is second order and what you want for the final answer.
- `flux-limiter` — only read when `space-reconstruction = MUSCL`: specify one without the other and it is ignored with a warning, while MUSCL without a limiter falls back to Van Leer, also with a warning. `minmod` is the most dissipative and most robust; `vanalbada`, `vanleer` and `MC` sit in the middle; `superbee` is the sharpest and the most likely to ring. `LIMO3` is third-order in smooth regions.
- `riemann-solver` — `Rusanov` is the most dissipative, `HLLE` and `PLLF` intermediate, `HLLC` the most accurate. `HLLC Rotated` helps on grid-aligned shocks (2-D meshes only).

A reliable recipe for a case that will not start: run first-order until the field is established, then switch to `MUSCL` with `minmod`, and only then sharpen the limiter. Details in [Spatial Discretization](../theory/numerics.md) and [Riemann Solvers](../theory/riemann-solvers.md).

---

## Watching a run: the `[ARES-IO]` keys

Convergence you cannot see is convergence you cannot diagnose.

- `res-diter` — how often the residual history is appended. Keep it at `1` while tuning; this is the curve that tells you whether you are converging, stalled, or diverging. The residual is the L2 norm (the square root of the sum over the cells, not a mean) of the change of each primitive variable in one iteration: a change per iteration, not a time derivative, so it grows with `cfl`. With `res-diter = N` the stop test of `res-threshold` and the shell line see it every N iterations only. Its unit, for `res-threshold`, is the pressure residual of the first iteration: with `cfl-rise-threshold = N` that first step is N times smaller than the nominal one, and so is the unit.
- `shell-diter` — console refresh. Large values on long batch runs, small while watching.
- `sol-diter` / `sol-dtime` — field output by iteration or by physical time. Both default to effectively never, so a run left alone writes only at the end.
- `sol-overwrite = false` — write **numbered snapshots** instead of overwriting. This is the key to use when a run diverges and you need to see *where* it went wrong: without it the only surviving field is the corrupted one.
- `sol-variables`, `wall-variables` — which variable groups end up in the output; `ic-format` / `sol-format` — ASCII or binary, Tecplot or VTK. ASCII is portable and slow, binary the opposite.
- `[ARES-Probes]` — point histories by index or coordinates, with their own `diter`/`dtime`. The cheapest way to watch a single location converge without dumping fields.

---

## Steering a run without restarting it: `ini-diter`

Every `ini-diter` iterations the solver re-reads `input.ini` and re-validates the whole registry. Any key that the solver consults **every iteration** therefore takes effect live, with no restart:

- `cfl`, `vnn` — start conservative, watch the residual, raise them once the transient has passed
- `sol-diter`, `res-diter`, `shell-diter`, `sol-overwrite` — start dumping snapshots the moment a run starts misbehaving

!!! warning "What hot-reload does *not* change"
    Keys consumed **once at setup** are copied into the running state and will not change mid-run even though the registry value updates: anything that binds the solver's structure — turbulence model, mesh, multigrid level count, reconstruction, Riemann solver —, `preconditioning-Uref` and `preconditioning-eps-min`, `irs-beta`, with it the switch of IRS, whose arrays are allocated at set-up, `time-accurate` and `k-energy-coupling` (a new value of these three during the run is ignored, with a warning). `iter-threshold` and `level<n>-iter` do take effect at the reading: they set the iteration limit of each level again. `sol-format`, `Prt-correction`, `point-implicit` and `sst-asymptotic` are read at run time too, so a change takes effect (without the checks of the set-up, but for one: `sst-asymptotic` acts with an SST model only): they are not meant to change during a run. A key removed or commented out keeps the value it had: give it its off value to switch it off ([Input File](input.md)).

Set `ini-diter` small enough to be responsive and large enough not to hammer the filesystem; the default is 10000. The file is re-validated on every reload: with `ini-error = warn`, the default, a reading with an error (a value out of its rule, a value that does not read as its type) is not taken, the run keeps the values it held and says so; with `ini-error = stop` the run stops.

---

## Quick triage

| Symptom | First thing to try |
|---|---|
| Diverges within the first iterations, from a uniform field | `cfl-rise-threshold` |
| Step pinned however high `cfl` goes | the VNN limit is binding — `vnn`, or the near-wall spacing |
| Stalls at low Mach, residual flat | `integration-variables = prec` + `HLLC Prec` |
| `prec` on a wall-resolved RANS boundary layer: residual stuck at a level, a few thousand iterations of period at fixed points | a limit cycle of the preconditioned update (seen on the turbulent flat plates at M = 0.2, where `prim` + `HLLC` converges instead) |
| RANS: the residual of $\omega$ (or $\tilde\nu$) flat from the first iterations, "Turbulence variables below zero after a stage" at the end | `point-implicit = .true.` in `[ARES-Turbulence]` |
| Residual oscillates without dropping | more dissipative `flux-limiter`, or `first-order` to re-establish |
| Stable but too slow | `irs-beta > 0` + higher `cfl`, or multigrid levels |
| Diverged and no usable output | `sol-overwrite = false`, rerun |
