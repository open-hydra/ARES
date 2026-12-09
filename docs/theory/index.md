# Theoretical Guide

What ARES solves, and how. The guide has two branches:

<div class="grid cards" markdown>

-   :material-math-integral:{ .lg .middle } __Physics__

    ---

    The model: the governing equations of a single real fluid and what closes them. Tabulated thermodynamics and transport, and turbulence.

    [:octicons-arrow-right-24: Physics](physics/index.md)

-   :material-grid:{ .lg .middle } __Numerics__

    ---

    The method: spatial discretization, Riemann solvers, boundaries, and time integration with its techniques (Runge–Kutta, preconditioning, residual smoothing, multigrid).

    [:octicons-arrow-right-24: Numerics](numerics/index.md)

</div>

## Start from a question

| I want to know… | Go to |
|---|---|
| Which equations ARES solves | [Governing Equations](physics/governing-equations/index.md) |
| How the fluid is described: equation of state, viscosity, conductivity | [Thermodynamics and Transport](physics/thermo/index.md) |
| What a turbulence model solves | [Turbulence Modelling](physics/turbulence/index.md) |
| How a face value and a face flux are computed | [Spatial Discretization](numerics/spatial/index.md), [Riemann Solvers](numerics/riemann/index.md) |
| What a boundary imposes | [Boundaries](numerics/boundaries/index.md) |
| How the solution is advanced in time | [Time Integration](numerics/time/index.md) |
| Why the time step is limited | [Time-Step Limits](numerics/time/time-step.md) |
| How the scheme stays accurate at low Mach number | [Low-Mach Preconditioning](numerics/time/preconditioning.md) |

## The solver in one table

| Stage | Method | Page |
|---|---|---|
| **Governing system** | Single-fluid Euler / Navier–Stokes | [Governing Equations](physics/governing-equations/index.md) |
| **Thermodynamics** | Real-fluid properties tabulated on a $(p, h)$ grid | [Thermodynamics](physics/thermo/index.md) |
| **Spatial discretization** | Cell-centred finite volumes, MUSCL-limited reconstruction | [Spatial Discretization](numerics/spatial/index.md) |
| **Interface fluxes** | Six Riemann solvers: Rusanov, PLLF, HLLE, HLLC, preconditioned and rotated HLLC | [Riemann Solvers](numerics/riemann/index.md) |
| **Boundaries** | Ghost cells at walls and extrapolation faces; one flux per face between blocks | [Boundaries](numerics/boundaries/index.md) |
| **Time marching** | SSP Runge–Kutta on the primitive variables, with preconditioning, residual smoothing, multigrid | [Time Integration](numerics/time/index.md) |
| **Turbulence closure** | SA, SST, Wilcox 2006 $k$–$\omega$, SSG/LRR-$\omega$ | [Turbulence Modelling](physics/turbulence/index.md) |

## How the pages are organised

Every topic has an **overview** page, then **detail** pages, one per technique or model. A page states the idea, the main equations and the values the solver uses. Pages that hold a long derivation or proof are marked *deep dive*: read the overview first, and go to a deep dive when you want to check or extend the argument.

For the input keys that switch these models on, see the [User Guide](../user-guide/index.md). For the tests that check them, see [Verification & Validation](../vv/index.md).
