# Choosing the time step

Each cell takes the largest explicit step that keeps it stable, from one rule:

$$
\frac{1}{\Delta t} =
\frac{1}{\mathrm{CFL}} \sum_d \bigl( |\mathbf u\cdot\nabla\xi_d| + a\,|\nabla\xi_d| \bigr)
+ \frac{D_{\max}}{\mathrm{VNN}} \sum_d |\nabla\xi_d|^2 ,
$$

with $|\nabla\xi_d|$ the inverse of the width of the cell in direction $d$ and $D_{\max}$ the largest diffusivity of the equations.

- `cfl` sets the convective part, summed over the directions.
- `vnn` sets the diffusive part, for the **largest** diffusivity: in a gas the energy one, about $1.94\,\nu$ in air.
- The two **add up**: a cell where both matter gets a step smaller than either limit alone.
- With `prec`, the sound speed in the first sum is replaced by the much smaller preconditioned one.
- In time-accurate RANS runs the stiffness of the turbulence sources adds a term too, with no parameter.

The derivation is in [Time-Step Limits](../../theory/numerics/time/time-step.md).

## Limits and suggested values

| `time-scheme` | `cfl` ≤ | `vnn` ≤ | Suggested |
|---|---|---|---|
| `RK3` | 1.17 | 0.62 | `cfl = 0.8`, `vnn = 0.5` |
| `RK2` (Heun) | 1 | 0.5 | `cfl = 0.5` with moving shocks, up to 0.7 in smooth flow; `vnn = 0.4` |
| `euler` | 1, with `first-order` only (unstable with MUSCL) | 0.5 | |

- These are the linear (von Neumann) limits, and the `vnn` limits are sharp: a run a little beyond them blows up.
- With the limiter, positivity is guaranteed only up to `cfl = 0.5` and `vnn = 0.5`, with Heun and with RK3.
- With strong shocks keep `cfl` ≤ 0.8 for RK3.
- `cfl` is required; `vnn` defaults to 0.3.

The suggested values belong to the scheme, not to a case: a case that runs beyond them owes it to its mesh, and that threshold is not a limit to carry elsewhere.

## Which number is binding?

On a wall-resolved viscous mesh the near-wall cells are thin, $|\nabla\xi|^2$ grows and the **diffusive term dominates**: raising `cfl` then buys nothing. If the step seems pinned whatever `cfl` is, `vnn` is what binds. In a viscous time-accurate run, raise `vnn` within the table before `cfl`.

The `cfl` of a steady run is a parameter of the pseudo-time, not a Courant number of the physical time: do not carry it to a time-accurate run.

## Starting gently

`cfl-rise-threshold = N` ramps the step from $1/N$ of its value to the full value over the first N iterations. See [Run control](../configure/run-control.md#getting-a-run-off-the-ground).
