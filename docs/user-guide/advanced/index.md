# Advanced setup

[Configure](../configure/index.md) tells you how to switch something on. This section helps you **choose**: which value, which scheme, which accelerator. Start from your situation.

| Your situation | What to consider | Page |
|---|---|---|
| Not sure which `cfl` and `vnn` to use | Suggested values per time scheme, the stability limits, and when positivity is guaranteed | [Choosing the time step](time-step.md) |
| A steady run converges slowly | Implicit residual smoothing; a multigrid cycle; coarse grids to build a starting solution | [Residual smoothing](residual-smoothing.md), [Multigrid](multigrid.md) |
| Low-Mach flow | Weiss–Smith preconditioning with `HLLC Prec` | [Low-Mach preconditioning](preconditioning.md) |
| A long job that must survive interruption | How often to write the solution, and which files a restart reads | [Restart a simulation](../restart.md) |
| How many ranks and threads | Block-to-rank assignment, hybrid MPI + OpenMP | [Parallel execution](../parallel.md) |

## The rule of thumb

Change **one setting at a time**, and keep a run with the defaults to compare against. Every page here gives the defaults, the hard limits that stop a run at set-up, and the values that are suggestions rather than guarantees.
