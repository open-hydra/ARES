# Numerics

How the equations of [Physics](../physics/index.md) are discretised and advanced: a cell-centred finite-volume method on structured multi-block grids, with an explicit time march.

## From the equations to the solution

| Stage | What happens | Section |
|---|---|---|
| 1. Reconstruct | Each face gets a left and a right state from the cell values, MUSCL-limited | [Spatial Discretization](spatial/index.md) |
| 2. Flux | The convective flux of the face is the solution of a Riemann problem between the two states | [Riemann Solvers](riemann/index.md) |
| 3. Boundaries | Boundary faces take their state from the boundary type and the ghost cells | [Boundaries](boundaries/index.md) |
| 4. Advance | The residual of each cell advances the primitive state in time | [Time Integration](time/index.md) |

The viscous fluxes use the face gradients of [Spatial Discretization](spatial/gradients.md); the turbulence sources are advanced with the same stages.

## Sections

| Section | What it holds |
|---|---|
| [Spatial Discretization](spatial/index.md) | Finite volumes, mesh geometry, MUSCL reconstruction, flux limiters, face gradients, the wedge and the sector |
| [Riemann Solvers](riemann/index.md) | Six solvers in three families, and how to choose one |
| [Boundaries](boundaries/index.md) | Ghost cells at walls and extrapolation faces; faces between blocks |
| [Time Integration](time/index.md) | Runge–Kutta, the time step, preconditioning, residual smoothing, multigrid |

To switch these methods on, see [Configure: Numerics](../../user-guide/configure/numerics.md) and [Advanced Setup](../../user-guide/advanced/index.md).
