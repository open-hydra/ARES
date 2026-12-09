# User Guide

This guide follows the order in which you work: prepare a case, configure it, run it, restart it, and tune it. Each step has its own section in the sidebar.

| Step | What you do | Start here |
|---|---|---|
| **1. Prepare a case** | Get the fluid tables, mesh, initial flow field and boundary conditions into `INPUT/` | [The case directory](case-directory.md) |
| **2. Configure** | Write `input.ini`: models, numerics, output | [Configure](configure/index.md) |
| **3. Run** | Launch ARES, read its log, run in parallel | [Run a case](run-a-case.md) |
| **4. Restart** | Continue from a saved solution | [Restart a simulation](restart.md) |
| **5. Advanced setup** | Choose values and accelerators: time step, residual smoothing, preconditioning, multigrid | [Advanced setup](advanced/index.md) |
| **Reference** | Exact file formats and every parameter | [Parameter Registry](reference/registry.md) |

New to ARES? Start with [Getting Started](../getting-started/index.md), then follow the [Quick Start](../getting-started/quick-start.md).

## I want to…

| I want to… | Go to |
|---|---|
| Know what a case directory holds | [The case directory](case-directory.md) |
| Choose the fluid and its property tables | [Real-fluid tables](phase.md) |
| Prepare the starting flow field | [Initial conditions](initial-conditions.md) |
| Set up boundaries | [Boundary conditions](boundary-conditions.md), or by family in the sidebar |
| Switch on a model or option | [Configure](configure/index.md) |
| Understand an `input.ini` error | [Validation and runtime changes](configure/input-validation.md) |
| Run a prepared case | [Run a case](run-a-case.md) |
| Use MPI and OpenMP | [Parallel execution](parallel.md) |
| Find out why a run stopped or looks wrong | [Diagnostics and troubleshooting](diagnostics.md) |
| Continue a simulation from a saved solution | [Restart a simulation](restart.md) |
| Choose `cfl`, smoothing, preconditioning or a multigrid cycle | [Advanced setup](advanced/index.md) |

## Reference

Exact formats and values, for looking things up:

- [Parameter Registry](reference/registry.md): every key, its default and its allowed values.
- [Initial-condition file format](reference/initial-conditions.md)
- [Boundary-condition records](reference/boundary-conditions.md)
- [Fluid table files](reference/phase-format.md)
