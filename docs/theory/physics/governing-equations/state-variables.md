# State Variables

ARES uses two sets of variables: a **primitive** set built on pressure and enthalpy, which it stores, reconstructs and advances, and a **conservative** set, whose fluxes it balances.

## Primitive variables

$$
\mathbf{P} = [\,p,\; u,\; v,\; w,\; h,\; \mathbf{q}_\text{rans}\,]
$$

| Component | Symbol | Description |
|:---------:|:------:|-------------|
| Pressure | $p$ | Static pressure |
| Velocity | $u, v, w$ | Cartesian components |
| Enthalpy | $h$ | Specific static enthalpy |
| RANS variables | $\mathbf{q}_\text{rans}$ | $\rho\tilde\nu$ (SA); $\rho k$, $\rho\omega$ ($k$–$\omega$); $\rho R_{ij}$, $\rho\omega$ (SSG/LRR) |

The pair $(p, h)$ is the thermodynamic state: every other property (density, temperature, speed of sound, specific heat) is interpolated from the table at $(p, h)$.

## Conservative variables

$$
\mathbf{U} = [\,\rho,\; \rho u,\; \rho v,\; \rho w,\; \rho E_0,\; \mathbf{q}_\text{rans}\,],
\qquad
E_0 = e + \tfrac{1}{2}\lvert\mathbf{u}\rvert^2,
\qquad
e = h - \frac{p}{\rho},
$$

with $\rho = \rho(p, h)$ from the table.

## From one set to the other

From $(p, h)$ the table gives $\rho$; momentum and total energy follow, and with them the fluxes of the conservative equations.

The state is **never** converted back from $\mathbf U$. Each Runge–Kutta stage updates $(p, \mathbf u, h)$ directly, mapping the residual of the conservative equations with the Jacobian $\partial\mathbf P/\partial\mathbf U$ of the stage state ([Runge–Kutta](../../numerics/time/runge-kutta.md#state-update-per-stage)). No table is inverted at run time.

!!! note "Why pressure-based primitives?"
    Carrying $p$ rather than $\rho$ maps the state directly onto the $(p, h)$ table, and it makes the [low-Mach preconditioned](../../numerics/time/preconditioning.md) update natural: the acoustic stiffness as $M \to 0$ is handled in pressure–velocity form.
