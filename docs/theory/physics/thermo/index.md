# Thermodynamic Properties

ARES models the working fluid as a **real fluid**. The equation of state and the transport properties are tabulated on a structured **pressure–enthalpy $(p, h)$ grid**, built by ATLAS GPB and read through the FLINT library. The tables reproduce the real behaviour of the fluid (compressibility factor far from 1, variable specific heats, near-critical effects) over their range, at the cost of a bilinear lookup per cell.

How to request a table is in [Real-fluid tables](../../../user-guide/phase.md); the file layout is in [Fluid table files](../../../user-guide/reference/phase-format.md).

## The $(p, h)$ table

The state is the pair $(p, h)$. Every other quantity is stored on the $(p, h)$ grid and retrieved by **bilinear interpolation**:

| Quantity | Symbol |
|----------|:------:|
| Density | $\rho$ |
| Temperature | $T$ |
| Speed of sound | $a$ |
| Specific heat at constant pressure | $c_p = (\partial h/\partial T)_p$ |
| Density derivatives | $(\partial\rho/\partial p)_h$, $(\partial\rho/\partial h)_p$, $(\partial\rho/\partial T)_p$ |
| Viscosity, conductivity | $\mu_\ell$, $k_\ell$ ([Transport](transport.md)) |

The table must bracket every state of the flow: an initial or boundary value outside it stops the set-up; during the run a state up to one table cell below $p_\text{min}$ or $h_\text{min}$ is extrapolated from the first cell, and a state farther out stops the run.

## Where the table enters the solver

1. **Primitive to conservative.** From $(p, h)$, $\rho$ closes $\mathbf U = [\rho, \rho\mathbf u, \rho E_0]$ with $e = h - p/\rho$.
2. **No inversion at run time.** The time integration updates $(p, \mathbf u, h)$ directly, with $\rho$, $(\partial\rho/\partial p)_h$ and $(\partial\rho/\partial h)_p$ of the table ([Runge–Kutta](../../numerics/time/runge-kutta.md#state-update-per-stage)).
3. **Fluxes and time step.** The speed of sound, $c_p$ and the transport coefficients of the [Riemann solvers](../../numerics/riemann/index.md), the [viscous fluxes](../governing-equations/fluxes.md#viscous-flux), the [time step](../../numerics/time/time-step.md) and the [preconditioner](../../numerics/time/preconditioning.md) are all read at the local $(p, h)$.

The *Thermo inversion* line of the loading report is the inverse table $h(p, T)$, built from $T(p, h)$ at loading. It gives the enthalpy of a prescribed temperature: isothermal walls, inlets, and the ghost cells of walls.

The specific heat at constant volume, needed by the time step, is that of the real fluid: $c_v = c_p/\gamma$ with $\gamma = a^2\,(\partial\rho/\partial p)_T$ and

$$
\left(\frac{\partial\rho}{\partial p}\right)_T = \left(\frac{\partial\rho}{\partial p}\right)_h + \left(\frac{\partial\rho}{\partial h}\right)_p\left[\frac{1}{\rho} + \frac{T}{\rho^2}\left(\frac{\partial\rho}{\partial T}\right)_p\right].
$$

For a perfect gas it is $c_p - R$.

## Checks of the tables

FLINT checks every real-fluid table with the round trip $T(p, h(p, T))$ over its range, within 0.5 K. The para-hydrogen table of the [supercritical pipe](../../../vv/htd.md) ($800\times800$, 30–80 bar) was also checked on its own:

- its derivatives satisfy the thermodynamic identities to machine precision: $(\partial\rho/\partial T)_p = c_p(\partial\rho/\partial h)_p$, and the speed of sound from $(\partial\rho/\partial p)_h$ and $(\partial\rho/\partial h)_p$;
- its values match CoolProp within 0.03 % ($\rho$ 0.014 %, $T$ 0.0055 K, $c_p$ 0.030 %, $a$ 0.021 %), apart from the reference offsets of the enthalpy and the entropy, which the solution does not depend on.

!!! tip "Checks without real-fluid effects"
    ATLAS GPB can build a table of constant properties (`thermo = constant`) or of a calorically perfect gas (`thermo = custom`), to check a solution without property variation. On the perfect gas of the [turbulent flat plate](../../../vv/2D-flat-plate-turbulent.md) the interpolation is exact in $p$, and in $h$ exact for $T$, $c_p$, $\mu$, $k$ and within $10^{-6}$ for the other quantities.

## References

1. I. H. Bell, J. Wronski, S. Quoilin, V. Lemort, "Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp," *Ind. Eng. Chem. Res.* 53 (2014).
2. FLINT documentation, [https://MarcoGrossi92.github.io/FLINT/](https://MarcoGrossi92.github.io/FLINT/).
