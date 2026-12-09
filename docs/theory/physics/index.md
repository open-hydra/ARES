# Physics

The model that ARES solves: the conservation laws of a single real fluid, and what closes them.

## What each topic adds

| Topic | What it adds to the conservation laws |
|---|---|
| [Governing Equations](governing-equations/index.md) | The laws themselves: mass, momentum and energy, with their fluxes |
| [Thermodynamics and Transport](thermo/index.md) | The closure of the fluid: a tabulated equation of state, viscosity and conductivity |
| [Turbulence Modelling](turbulence/index.md) | The closure of the Reynolds-averaged equations: eddy viscosity or Reynolds stresses, with their own transport equations |

ARES has no species and no chemistry: the fluid is fixed by its table.

## Reading order

1. [The Full System](governing-equations/index.md) lists every equation and points to the rest.
2. [Thermodynamics and Transport](thermo/index.md) closes the fluid.
3. [Turbulence Modelling](turbulence/index.md), for RANS runs.

How these equations are discretised and advanced is in [Numerics](../numerics/index.md).
