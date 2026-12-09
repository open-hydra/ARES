# Configure

This page answers **"how do I switch X on?"**. Find your goal in the tables, copy the key, and follow the link for the rules that go with it.

Keys you leave out take their defaults. For exact allowed values, use the [Parameter Registry](../reference/registry.md). New to the file? Start with [Input file basics](../input-file.md).

!!! tip "How to read the tables"
    **Mid-run** says what happens when ARES re-reads `input.ini` during a run: **yes**: the new value is used; **no**: chosen at set-up and cannot change; **start**: used only at start-up. Logicals accept `true` or `false`.

## The five required keys

A case needs all five. They have no usable default.

| Key | Section | Values |
|---|---|---|
| `equations` | `[ARES-Physics]` | `euler`, `navier-stokes` |
| `time-scheme` | `[ARES-Numerics]` | `euler`, `RK2`, `RK3` |
| `cfl` | `[ARES-Numerics]` | number > 0 |
| `time-accurate` | `[ARES-Numerics]` | `true`, `false` |
| `space-reconstruction` | `[ARES-Numerics]` | `MUSCL`, `first-order`, `none` |

## Find your switch

### Run control

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Converge to a steady state | `time-accurate = false` | no | [Run control](run-control.md#steady-or-time-accurate) |
| Follow a transient | `time-accurate = true` | no | [Run control](run-control.md#steady-or-time-accurate) |
| Stop after N iterations | `iter-threshold = N` | yes | [Run control](run-control.md) |
| Stop at a physical time | `time-threshold = t` (seconds) | yes | [Run control](run-control.md) |
| Stop when converged (steady only) | `res-threshold = 1e-6` (drop relative to iteration 1; default `1e-10`) | yes | [Run control](run-control.md) |
| Continue a saved run | `newrun = false` | start | [Restart](../restart.md) |

### Physics

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Solve viscous flow | `equations = navier-stokes` | no | [Equations](equations.md) |
| Add a turbulence model | `turbulence = SA` (or `SST`, `Wilcox2006`, `SSGLRR`, …; default `none`); tune in `[ARES-Turbulence]` | no | [Turbulence](turbulence.md) |
| Model rough walls | `turbulence = SA-rough`, `ks` on the wall; `Prt-correction = true` for the heat transfer | no | [Turbulence](turbulence.md#rough-walls) |

### Numerics

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Change the time step | `cfl` (convective) and `vnn` (diffusive, default `0.3`) | yes | [Choosing the time step](../advanced/time-step.md) |
| Ramp the step up at the start | `cfl-rise-threshold = N` | yes | [Run control](run-control.md#getting-a-run-off-the-ground) |
| Pick the Riemann solver | `riemann-solver = HLLC` (default; also `Rusanov`, `PLLF`, `HLLE`, `HLLC Prec`, `HLLC Rotated`) | no | [Numerics](numerics.md#reconstruction-and-riemann-solver) |
| Go first-order | `space-reconstruction = first-order` | no | [Numerics](numerics.md#reconstruction-and-riemann-solver) |
| Change the limiter (MUSCL) | `flux-limiter = minmod` (also `vanleer`, `vanalbada`, `MC`, `superbee`, `LIMO3`) | no | [Numerics](numerics.md#reconstruction-and-riemann-solver) |
| Speed up steady convergence | `irs-beta > 0` (steady only; set at start-up) | no | [Residual smoothing](../advanced/residual-smoothing.md) |
| Precondition for low Mach | `integration-variables = prec` with `riemann-solver = HLLC Prec` | no | [Low-Mach preconditioning](../advanced/preconditioning.md) |

### Multigrid

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Start on coarse grids (grid sequencing) | `[ARES-Multigrid]` `levels = 3`, plus `level<n>-iter`; one boundary table per level | `levels`: no; `level<n>-iter`: yes | [Multigrid](../advanced/multigrid.md) |
| Add a V or W cycle (steady) | `cycle = v` or `w` in `[ARES-Multigrid]` | yes, but not switched on mid-run | [FAS cycle](../advanced/multigrid.md#fas-cycle) |

### Output

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Choose the solution format | `sol-format = tecplot ascii` (default), `tecplot binary`, `vtk ascii`, `vtk raw` | yes | [Output](output.md#formats) |
| Write the solution every N iterations | `sol-diter = N` | yes | [Output](output.md#when-ares-writes) |
| Write the solution every Δt (time-accurate) | `sol-dtime = Δt` | yes | [Output](output.md#when-ares-writes) |
| Keep numbered snapshots instead of overwriting | `sol-overwrite = false` | yes | [Output](output.md#when-ares-writes) |
| Choose what is written | `sol-variables`, `wall-variables` | no | [Output](output.md#variables) |
| Record a point over time | `[ARES-Probes]` `probe1 = name`, then a `[name]` section | no | [Probes](output.md#probes) |
| Print a timing report | `timer-diter = N` (default `0` = off) | yes | [Run a case](../run-a-case.md#reading-the-log) |

By default ARES writes the solution only when the run ends. For long jobs, set `sol-diter` or `sol-dtime` and `sol-overwrite = false` before launching: see [Restart a simulation](../restart.md#keep-intermediate-checkpoints).

### Reading the file

| I want to… | Set | Mid-run |
|---|---|---|
| Read the initial condition in another format | `ic-format = vtk raw` | start |
| Change how often `input.ini` is re-read | `ini-diter = N` (default `10000`) | yes |
| Stop instead of ignoring a bad re-read | `ini-error = stop` (default `warn`) | yes |
| Give each MPI rank its blocks | `decomposition-map = decomposition.map` | start |

A value outside its allowed range, or of the wrong type, stops ARES at start-up. See [Validation and runtime changes](input-validation.md).
