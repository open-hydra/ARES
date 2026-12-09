# The Full System

ARES solves the compressible Navier–Stokes equations for a **single real fluid**, in conservative form, on structured multi-block grids. `equations` selects the inviscid (Euler) or the viscous (Navier–Stokes) form:

$$
\frac{\partial \mathbf{U}}{\partial t}
+ \nabla\!\cdot\!\mathbf{F}^{c}(\mathbf{U})
= \nabla\!\cdot\!\mathbf{F}^{v}(\mathbf{U})
+ \mathbf{S}
$$

with $\mathbf{U}$ the conservative variables, $\mathbf{F}^{c}$ the convective flux, $\mathbf{F}^{v}$ the viscous flux, and $\mathbf{S}$ the sources of the turbulence model.

ARES does **not** close the system with an analytic relation such as $p = \rho R T$. The state is closed by a **tabulated real-fluid equation of state** on a pressure–enthalpy grid ([Thermodynamics](../thermo/index.md)).

## The equations at a glance

| Equation | Variable | Sources | Page |
|---|---|---|---|
| Mass | $\rho$ | — | [Fluxes](fluxes.md) |
| Momentum | $\rho\mathbf u$ | — | [Fluxes](fluxes.md) |
| Energy | $\rho E_0$ | with `k-energy-coupling`, the exchange with $k$ | [Fluxes](fluxes.md), [Energy Coupling](../turbulence/energy-coupling.md) |
| Turbulence | $\rho\tilde\nu$; $\rho k, \rho\omega$; $\rho R_{ij}, \rho\omega$ | production, destruction, diffusion | [Turbulence Modelling](../turbulence/index.md) |

| Topic | Page |
|---|---|
| Which variables are stored and advanced | [State Variables](state-variables.md) |
| Convective and viscous fluxes | [Fluxes and Source Terms](fluxes.md) |
