# Restart details and limits

## Time of a solution

| Run | Time written in the solution |
|---|---|
| Steady | Minus the global iteration count |
| Time-accurate | The physical time; in Tecplot, the zone of block *b* in strand *b* |

A restart reads a negative time as a steady solution. The time is `SOLUTIONTIME` in Tecplot and `TIME` (or `CYCLE`) in VTK.

A solution without a time (a VTK file without `TIME`, a Tecplot ASCII file without `SOLUTIONTIME`) cannot be restarted from: use it as an initial condition (`INPUT/ic.*`, `newrun = true`). A time or counter that is not finite stops the set-up too.

## Counters stored with every solution

The counters have the same names in every format: field data of the `.vts` files in VTK, data-set auxiliary data in Tecplot (`DATASETAUXDATA` records after the zones of a `.tec` file; a script that reads a `.tec` file token by token must skip them).

| Item | Content |
|------|---------|
| time | Physical time; in a steady run, minus the global iteration count |
| `CYCLE` | Global iteration count over all grid levels |
| `ARES_ITERATION` | Iteration of the grid level: CFL ramp, `sol-diter`, `res-diter` |
| `ARES_OUTPUT_NUMBER` | Number of the last numbered solution |
| `ARES_GRID_LEVEL` | Grid level being solved |
| `ARES_LAST_OUTPUT_TIME` | Time of the last time-based solution |
| `ARES_RES_REFERENCE` | Pressure residual of the first iteration of the level, the unit of `res-threshold` |

Text formats write 17 significant digits and binary formats store the bits, so every value comes back exactly.

## History files

ARES flushes every row of `residual-history.dat` and of the probe files when it writes it, so a run stopped early keeps every row it wrote. A restart from a solution with counters drops the rows of later iterations and later times, and any last row cut in the middle, then appends its own. Time-based probe rows go on from the first multiple of `dtime` that the restart has not reached.

## Limits

- **Solutions without counters** (written by versions before 1.0): the restart restores the field and the time or iteration count, and starts the other counters as a new run does. The CFL ramp starts again, numbered solutions start again from `field1`, a multigrid sequence starts again from the coarsest level, and `res-threshold` is measured from the first iteration of the restart, with a warning. To stop about where the uninterrupted run would, set `res-threshold` to $\varepsilon R_1/R_n$, with $R_1$ and $R_n$ the residuals at the first iteration and at the solution. With such a solution the history rows stay: remove those after the solution, and leave a newline at the end of the file.
- **Probe variables changed before the restart**: the restart counts the values of each probe row with its current `variables`, so it may keep or drop the wrong rows.
- **Multigrid**: a restart goes on on the finest level, without solving the coarser ones again. The coarse-level files (`field-level<L>`, `field-prolongated`) are not read.
- **`res-diter` above 1, steady runs**: the first iteration of a restart computes the residual, which the uninterrupted run computes only every `res-diter` iterations, so the two can stop at different iterations.
