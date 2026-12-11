# Low-Mach Preconditioning

## Why precondition?

ARES is a **density-based** solver: it marches the coupled mass–momentum–energy system with an explicit step bounded by the acoustic waves. This works at transonic and supersonic speeds, but degrades as the Mach number goes to zero, for two reasons:

1. **Stiffness.** The eigenvalues are $u_n$ and $u_n \pm a$. As $M \to 0$ the acoustic speeds dwarf the convective one, by $\sim 1/M$. The explicit step follows the fast waves, so the slow convective field needs $\mathcal O(1/M)$ steps to converge.
2. **Accuracy.** Upwind fluxes add dissipation proportional to the largest eigenvalue, $\sim a$. At low Mach number it swamps the physical pressure–velocity coupling: the pressure fluctuations are of order $M$ instead of $M^2$.

Preconditioning cures both by multiplying the time derivative by a matrix $\boldsymbol\Gamma$ that rescales the acoustic eigenvalues toward the convective scale:

$$
\boldsymbol\Gamma\,\frac{\partial \mathbf P}{\partial\tau}
+ \nabla\!\cdot\!\mathbf F^c(\mathbf P)
= \nabla\!\cdot\!\mathbf F^v(\mathbf P) + \mathbf S .
$$

ARES uses a Weiss–Smith / Choi–Merkle preconditioner [1, 2] in the pressure-based primitive variables $(p, \mathbf u, h)$, the natural set of this solver.

!!! note "Steady and time-accurate runs"
    In a steady run $\boldsymbol\Gamma$ multiplies a pseudo-time term that vanishes at convergence, so the steady solution does not change. In a time-accurate run the preconditioned update changes the acoustic waves of the transient, so ARES refuses it there.

## The reference velocity

The core of the method is the local reference velocity $U_r$, the scale to which the acoustic eigenvalues are brought. From the keys:

$$
U_\text{ref} =
\begin{cases}
\texttt{preconditioning-Uref} & \text{if } \ge 0\\
a & \text{if negative}
\end{cases}
\qquad
\varepsilon_\text{min} =
\begin{cases}
\texttt{preconditioning-eps-min} & \text{if } \ge 0\\
0.10 & \text{otherwise}
\end{cases}
$$

A local Mach number squared is clipped between $\varepsilon_\text{min}$ and 1:

$$
\varepsilon = \min\!\Bigl(1,\ \max\bigl(\varepsilon_\text{min},\ M_\text{loc}^2\bigr)\Bigr),
\qquad
M_\text{loc} = \frac{\lVert\mathbf u\rVert}{U_\text{ref}} .
$$

$U_r$ is the local speed, bounded into $[\varepsilon\,U_\text{ref},\ U_\text{ref}]$ and never above the local speed of sound:

$$
U_r = \min\bigl(a,\ \tilde U_r\bigr),\qquad
\tilde U_r =
\begin{cases}
\varepsilon\,U_\text{ref} & \lVert\mathbf u\rVert < \varepsilon\,U_\text{ref}\quad(\text{stagnation floor})\\[4pt]
\lVert\mathbf u\rVert & \varepsilon\,U_\text{ref} \le \lVert\mathbf u\rVert \le U_\text{ref}\\[4pt]
U_\text{ref} & \lVert\mathbf u\rVert > U_\text{ref}\quad(\text{transonic cap})
\end{cases}
$$

- **Stagnation floor.** Near stagnation points $U_r$ is held at $\varepsilon U_\text{ref}$, so the preconditioner does not become singular and some dissipation remains.
- **Convective band.** In the bulk of a low-Mach flow, $U_r$ follows the local velocity, matching the dissipation to the convective scale.
- **Transonic cap.** Once the speed reaches $U_\text{ref}$, $U_r$ is capped. With the default $U_\text{ref} = a$ the scheme returns smoothly to the standard one: **preconditioning switches itself off where it is not needed.** With a positive `preconditioning-Uref` below $a$ it stays active wherever $U_r = U_\text{ref} < a$.

The bound $U_r \le a$ matters only with a positive `preconditioning-Uref` above the local $a$: without it $\alpha$ below would turn negative. `preconditioning-Uref = 0` divides by zero.

## Eigenvalues and time step

The convective eigenvalue $u_n$ is unchanged; the acoustic pair becomes

$$
\lambda^\pm = u_n\,(1-\alpha)\ \pm\ \sqrt{\alpha^2 u_n^2 + U_r^2},
\qquad \alpha = \tfrac12\Bigl(1 - \frac{U_r^2}{a^2}\Bigr),
$$

with $a$ the speed of sound of the state (`preconditioning-Uref` sets only $U_\text{ref}$). The preconditioned signal speed $a' = \sqrt{\alpha^2 u_n^2 + U_r^2}$ replaces $a$ in:

- the **time step**: the much smaller $a'$ removes the $\mathcal O(1/M)$ slowdown;
- the **Riemann dissipation**: `HLLC Prec` uses the preconditioned wave speeds ([HLL Family](../riemann/hll.md#hllc-prec)).

The time step and the flux take the same $\alpha$ and $U_r$, so the step bounds the wave speeds of the flux. As $U_r \to a$, $\alpha \to 0$, $a' \to a$, and the standard scheme is recovered exactly.

In the update the preconditioned variables replace $(\partial\rho/\partial p)_h$ with $\Theta = 1/U_r^2 - (\partial\rho/\partial h)_p/\rho$ ([Runge–Kutta](runge-kutta.md#state-update-per-stage)).

How to choose the keys is in the [User Guide](../../../user-guide/advanced/preconditioning.md).

## References

1. J. M. Weiss, W. A. Smith, "Preconditioning applied to variable and constant density flows," *AIAA J.* 33 (1995).
2. Y.-H. Choi, C. L. Merkle, "The application of preconditioning in viscous flows," *J. Comput. Phys.* 105 (1993).
3. E. Turkel, "Preconditioned methods for solving the incompressible and low speed compressible equations," *J. Comput. Phys.* 72 (1987).
