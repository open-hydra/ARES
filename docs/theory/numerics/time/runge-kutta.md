# Explicit Runge–Kutta

`time-scheme` chooses one of three explicit schemes, all in the Shu–Osher convex-combination form:

| `time-scheme` | Scheme | Order | Stages |
|---------------|--------|:-----:|:------:|
| `euler` | Forward Euler | 1 | 1 |
| `RK2` | SSP Runge–Kutta (Heun) | 2 | 2 |
| `RK3` | SSP Runge–Kutta (Shu–Osher) | 3 | 3 |

All three are SSP: each stage is a convex combination of forward-Euler steps, so the positivity and TVD properties of the spatial discretization carry over under the corresponding time-step limit [1, 2].

**Forward Euler**

$$
\mathbf U^{n+1} = \mathbf U^n + \Delta t\,\mathcal L(\mathbf U^n)
$$

**Heun**

$$
\begin{aligned}
\mathbf U^{(1)} &= \mathbf U^n + \Delta t\,\mathcal L(\mathbf U^n)\\
\mathbf U^{n+1} &= \tfrac12\mathbf U^n + \tfrac12\bigl(\mathbf U^{(1)} + \Delta t\,\mathcal L(\mathbf U^{(1)})\bigr)
\end{aligned}
$$

**RK3**

$$
\begin{aligned}
\mathbf U^{(1)} &= \mathbf U^n + \Delta t\,\mathcal L(\mathbf U^n)\\
\mathbf U^{(2)} &= \tfrac34\mathbf U^n + \tfrac14\bigl(\mathbf U^{(1)} + \Delta t\,\mathcal L(\mathbf U^{(1)})\bigr)\\
\mathbf U^{n+1} &= \tfrac13\mathbf U^n + \tfrac23\bigl(\mathbf U^{(2)} + \Delta t\,\mathcal L(\mathbf U^{(2)})\bigr)
\end{aligned}
$$

## One kernel for the three schemes

At stage $k$ the update is

$$
\mathbf U^{(k)} = \mathbf U^n + c_{s,k}\bigl(\mathbf U^{(k-1)} - \mathbf U^n + \mathbf R^\ast\bigr),
\qquad
\mathbf C =
\begin{pmatrix}
1 & 0 & 0 \\[2pt]
1 & \tfrac12 & 0 \\[2pt]
1 & \tfrac14 & \tfrac23
\end{pmatrix},
$$

with $\mathbf R^\ast$ the scaled residual of the stage, $s$ the order of the scheme (row) and $k$ the stage (column).

## State update per stage

At each stage ARES updates the primitive variables $\mathbf P = (p, u, v, w, h)$ and the density-weighted turbulence variables directly. No conservative state is formed and no table is inverted:

1. The residual of the conservative equations is mapped to the primitive variables with the Jacobian $\partial\mathbf P/\partial\mathbf U$ of the stage state, built from $\rho$, $(\partial\rho/\partial p)_h$ and $(\partial\rho/\partial h)_p$ of the table. With `prec`, $(\partial\rho/\partial p)_h$ is replaced by the preconditioned $\Theta = 1/U_r^2 - (\partial\rho/\partial h)_p/\rho$ ([Preconditioning](preconditioning.md)). The turbulence variables take their residual as it is.
2. It is scaled, $\mathbf R^\ast = -\mathbf R\,\Delta t / V$.
3. Optionally, it is [smoothed](residual-smoothing.md).
4. It is combined with the coefficients above.
5. The state is checked: a value that is not finite, a negative pressure, or a pressure or enthalpy outside the tables stops the run with the cell. The turbulence variables are brought to their floors.

The update is exact at steady state (a zero residual leaves the state unchanged), but it is not discretely conservative in time, since the Jacobian is that of the stage state.

## References

1. C.-W. Shu, S. Osher, "Efficient implementation of essentially non-oscillatory shock-capturing schemes," *J. Comput. Phys.* 77 (1988).
2. S. Gottlieb, C.-W. Shu, E. Tadmor, "Strong stability-preserving high-order time discretization methods," *SIAM Rev.* 43 (2001).
