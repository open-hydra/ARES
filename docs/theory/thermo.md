# Real-Fluid Thermodynamics

## Overview

ARES models the working fluid as a **real fluid**. The equation of state and the transport properties are supplied as **tabulated real-fluid data** on a structured **pressure–enthalpy $(p,h)$ grid**, generated and interpolated by the [FLINT](https://github.com/MarcoGrossi92/FLINT) library. This lets ARES reproduce the genuine real-fluid behaviour of a chosen working fluid (compressibility factor $\neq 1$, variable specific heats, near-critical effects) over the tabulated range, while keeping the per-cell property evaluation as cheap as a bilinear lookup.

The table is requested from a `[GPB-*]` block in `input.ini`:

```ini
[GPB-Phase1]
type  = real-fluid
name  = air
fluid = air
pmin  = 0.80e5    ; minimum pressure [Pa]
pmax  = 2.0e5     ; maximum pressure [Pa]
Tmin  = 280.0     ; minimum temperature [K]
Tmax  = 340.0     ; maximum temperature [K]
NP    = 200       ; pressure grid points
NH    = 200       ; enthalpy grid points
```

ATLAS GPB builds the data over $[p_\text{min},p_\text{max}]\times$ the enthalpy range corresponding to $[T_\text{min},T_\text{max}]$, sampling the fluid that `thermo` names (CoolProp by default, a Cantera cubic equation of state, a `custom.py` class or constant properties, see [Gas Properties](../user/gas-properties.md)) at $N_P \times N_H$ points and writing `thermo.dat` (thermodynamics) and `transport.dat`; ARES reads them through the FLINT library.

!!! warning "Stay inside the table"
    Properties are only valid inside the tabulated $(p,h)$ box. An initial condition or a boundary value outside it stops the set-up; during the run a state within one table cell below $p_\text{min}$ or $h_\text{min}$ is extrapolated from the first cell, and a state farther out, or at or beyond $p_\text{max}$ or $h_\text{max}$, stops the run ([Gas Properties](../user/gas-properties.md#table-range)). Choose the `[GPB]` range to comfortably bracket the expected flow states.

---

## The $(p,h)$ Table

The state variable is the pair $(p,h)$. Every other thermodynamic or transport quantity is stored as a 2-D array over the $(p,h)$ grid and retrieved by **bilinear interpolation**, denoted here `ph2vars(p,h,·)`:

| Quantity | Symbol | Table |
|----------|:------:|-------|
| Density | $\rho$ | `rho_tab` |
| Temperature | $T$ | `T_tab` |
| Speed of sound | $a$ | `sound_tab` |
| $\partial h/\partial T\big|_p$ ($=c_p$) | $c_p$ | `hT_tab` |
| Dynamic viscosity | $\mu_\ell$ | transport table |
| Thermal conductivity | $k_\ell$ | transport table |

For example the speed of sound used by the time-step routine is simply

$$
a = \texttt{ph2vars}(p,\,h,\,\texttt{sound\_tab}).
$$

!!! note "Specific heat lives in the enthalpy derivative"
    At constant pressure $c_p = \partial h/\partial T\big|_p$, so on a $(p,h)$ grid the specific heat is obtained from the temperature/enthalpy derivative table (`hT_tab`), **not** a separate `cp_tab`. This is a common pitfall when reading or post-processing the tables directly.

### Table orientation

`thermo.dat` and the transport table **must share the same $(p,h)$ orientation** (the same ordering of the pressure and enthalpy axes). A mismatch between the two is treated as an error during loading, not silently auto-detected — the two files are assumed consistent because they are produced together by ATLAS/FLINT.

---

## Using the Table in the Solver

The real-fluid EOS enters the solver at three points:

1. **Primitive → conservative.** Given $(p,h)$, density $\rho=\texttt{ph2vars}(p,h,\texttt{rho\_tab})$ closes the conservative vector $\mathbf U = [\rho,\rho\mathbf u,\rho E_0]$ with $e=h-p/\rho$.

2. **No conservative → primitive inversion.** The time integration updates $(p,\mathbf u,h)$ directly ([State update per stage](time-integration.md#state-update-per-stage)), with $\rho$, $\partial\rho/\partial p|_h$ and $\partial\rho/\partial h|_p$ of the table. The "Thermo inversion … OK" line in the loading report is the inverse table $h(p,T)$ (`pT2h`) that ARES builds from $T(p,h)$ at loading: it gives the enthalpy of a prescribed temperature (302 walls, 404 and 405 inlets) and of the ghost cells of the walls.

3. **Fluxes and time step.** The speed of sound, $c_p$, and the transport coefficients needed by the [Riemann solvers](riemann-solvers.md), the [viscous fluxes](governing-equations.md#viscous-fluxes), the [CFL/VNN time step](time-integration.md#stability-conditions), and the [preconditioner](preconditioning.md) are all read from the table at the local $(p,h)$.

---

## Transport Properties

For a single real fluid the molecular viscosity and conductivity are direct table look-ups:

$$
\mu_\ell = \mu_\ell(p,h), \qquad
k_\ell = k_\ell(p,h).
$$

The **effective** transport coefficients used in the viscous fluxes add the turbulent contributions from the active RANS model:

$$
\mu = \mu_\ell + \mu_t,
\qquad
\kappa = k_\ell + \frac{\mu_t\,c_p}{\mathrm{Pr}_t},
$$

with the turbulent Prandtl number $\mathrm{Pr}_t$ taken from `[ARES-Turbulence]` (default 0.90). An optional [wall-roughness Prandtl correction](turbulence.md) (`Prt-correction`) modifies $\mathrm{Pr}_t$ near rough walls.

---

## Validation of the Tables

FLINT checks a real-fluid table with the round trip $T(p, h(p,T))$ over its range (its test `src/test/thermo/test-thermo-real.f90`, within 0.5 K). The para-hydrogen table of the [HTD](../vv/htd.md) case (ATLAS GPB with CoolProp, $800\times800$, 30–80 bar) was also checked on its own: its derivatives satisfy the thermodynamic identities to machine precision ($\partial\rho/\partial T|_p = c_p\,\partial\rho/\partial h|_p$, the speed of sound from $\partial\rho/\partial p|_h$ and $\partial\rho/\partial h|_p$), and its values match CoolProp within 0.03% ($\rho$ 0.014%, $T$ 0.0055 K, $c_p$ 0.030%, $a$ 0.021%), but for the reference of the enthalpy and of the entropy, constant offsets that the solver does not use.

!!! tip "Constant-property checks"
    ATLAS GPB can build a table of constant properties (`thermo = constant` in `[GPB-Phase*]`, with $c_p$, $\rho$, $\mu$, $k$, $a$), to check a solution without real-fluid property variation. Its density is constant, so the primitive update cannot run on it: it needs `integration-variables = prec`. A calorically perfect gas, whose density follows $p/(RT)$, runs on the primitive variables: the turbulent flat plate (`test/flat-plate-turbulent-tmr`) takes one with a constant viscosity from ATLAS GPB, with `thermo = custom` and a perfect-gas class (`tables/custom.py`).

---

## References

1. Bell, I. H., Wronski, J., Quoilin, S., Lemort, V. "Pure and Pseudo-pure Fluid Thermophysical Property Evaluation and the Open-Source Thermophysical Property Library CoolProp." *Ind. Eng. Chem. Res.* 53 (2014).
2. Poinsot, T., Veynante, D. *Theoretical and Numerical Combustion*, 3rd ed., 2012.
3. FLINT documentation — [https://github.com/MarcoGrossi92/FLINT](https://github.com/MarcoGrossi92/FLINT).
