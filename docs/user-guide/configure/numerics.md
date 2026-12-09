# Numerics

`[ARES-Numerics]` chooses how the equations are discretised and advanced.

```ini
[ARES-Numerics]
time-accurate         = false
time-scheme           = RK3
cfl                   = 0.8
vnn                   = 0.5
integration-variables = prim
space-reconstruction  = MUSCL
flux-limiter          = vanleer
riemann-solver        = HLLC
```

## Time scheme and integration variables

| Key | Values | Meaning | Mid-run |
|---|---|---|---|
| `time-accurate` | `false`, `true` | Steady (local time step) or time-accurate (global step); see [Run control](run-control.md#steady-or-time-accurate) | no |
| `time-scheme` | `euler`, `RK2`, `RK3` | Forward Euler, Heun, three-stage SSP Runge–Kutta | no |
| `cfl`, `vnn` | > 0 | Convective and diffusive numbers of the time step | yes |
| `cfl-rise-threshold` | ≥ 0 | Ramp the step over the first N iterations | yes |
| `integration-variables` | `prim`, `prec` | Primitive update, or low-Mach preconditioned update | no |

How to choose `cfl` and `vnn` is in [Choosing the time step](../advanced/time-step.md); `prec` is in [Low-Mach preconditioning](../advanced/preconditioning.md).

## Reconstruction and Riemann solver

| Key | Values | Meaning | Mid-run |
|---|---|---|---|
| `space-reconstruction` | `MUSCL`, `first-order`, `none` | Second order, or donor cell | no |
| `flux-limiter` | `minmod`, `vanleer`, `vanalbada`, `MC` (or `mc`), `superbee`, `LIMO3` | Slope limiter of MUSCL | no |
| `riemann-solver` | `HLLC` (default), `Rusanov`, `PLLF`, `HLLE`, `HLLC Prec`, `HLLC Rotated` | Convective flux | no |
| `diffusive-metric` | `stencil` (default), `mean` | Face metric of the viscous fluxes | no |

- `flux-limiter` is read only with `MUSCL`. MUSCL without a limiter uses van Leer, with a warning; a limiter with `first-order` is ignored, with a warning.
- `HLLC Prec` goes with `prec`, and `prec` with `HLLC Prec`: any other pairing stops the set-up.
- `HLLC Rotated` runs on 2-D meshes only (plane or wedge).
- Keep `diffusive-metric = stencil`: it is exact for linear fields on any mesh. `mean` is faster but overstates the gradients where neighbouring cells differ in size by more than about 20 %.

### From robust to accurate

| Key | Most robust | Middle | Most accurate |
|---|---|---|---|
| `space-reconstruction` | `first-order` | | `MUSCL` |
| `flux-limiter` | `minmod` | `vanalbada`, `vanleer`, `MC` | `superbee` (sharpest, may ring); `LIMO3` third order in smooth regions |
| `riemann-solver` | `Rusanov` | `HLLE`, `PLLF` | `HLLC` |

A reliable recipe for a case that will not start: run first-order until the field is established, then switch to `MUSCL` with `minmod`, and only then sharpen the limiter. Use `HLLC Rotated` against the carbuncle on strong 2-D shocks.

The methods are described in [Spatial Discretization](../../theory/numerics/spatial/index.md) and [Riemann Solvers](../../theory/numerics/riemann/index.md).

## Accelerators

| Key | Meaning | Page |
|---|---|---|
| `irs-beta`, `irs-variables` | Implicit residual smoothing (steady runs) | [Residual smoothing](../advanced/residual-smoothing.md) |
| `preconditioning-Uref`, `preconditioning-eps-min` | Reference velocity and cut-off of the preconditioner | [Low-Mach preconditioning](../advanced/preconditioning.md) |
