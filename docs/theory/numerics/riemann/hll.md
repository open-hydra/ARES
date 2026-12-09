# HLL Family

## HLLE

The Harten–Lax–van Leer solver with the Einfeldt wave speeds models the face with two acoustic waves enclosing one averaged state:

$$
\mathbf F^{\text{HLL}} =
\begin{cases}
\mathbf F_L & S_L \ge 0\\[4pt]
\dfrac{S_R\,\mathbf F_L - S_L\,\mathbf F_R + S_L S_R(\mathbf U_R - \mathbf U_L)}{S_R - S_L} & S_L < 0 < S_R\\[10pt]
\mathbf F_R & S_R \le 0
\end{cases}
$$

with $S_L = \min(u_{n,L}-a_L,\ \tilde u-\tilde a)$ and $S_R = \max(u_{n,R}+a_R,\ \tilde u+\tilde a)$ from Roe averages. HLLE is positivity-preserving and entropy-satisfying, but without the contact wave it diffuses contacts and shear layers: a drawback for boundary layers.

## HLLC

HLLC restores the middle wave: a contact of speed $S^\ast$ between the two acoustic waves, with two intermediate states $\mathbf U_L^\ast, \mathbf U_R^\ast$:

$$
S^\ast = \frac{p_R - p_L + \rho_L u_{n,L}(S_L - u_{n,L}) - \rho_R u_{n,R}(S_R - u_{n,R})}
              {\rho_L(S_L - u_{n,L}) - \rho_R(S_R - u_{n,R})}
$$

$$
\mathbf F =
\begin{cases}
\mathbf F_L & 0 \le S_L\\
\mathbf F_L + S_L(\mathbf U_L^\ast - \mathbf U_L) & S_L \le 0 \le S^\ast\\
\mathbf F_R + S_R(\mathbf U_R^\ast - \mathbf U_R) & S^\ast \le 0 \le S_R\\
\mathbf F_R & 0 \ge S_R
\end{cases}
$$

ARES uses the intermediate states of Batten et al. HLLC resolves contacts and shear waves, which makes it the default for viscous flows. The log calls it *HLLC Batten*.

## HLLC Prec

At low Mach number the acoustic speeds $u_n \pm a$ dwarf the convective speed $u_n$, so a dissipation proportional to them swamps the physical fluxes. `HLLC Prec` builds its wave speeds from the preconditioned eigenvalues, with the reference velocity $U_r$ of the [preconditioner](../time/preconditioning.md):

$$
u_n' = u_n\,(1-\alpha),\qquad
a' = \sqrt{\alpha^2 u_n^2 + U_r^2},\qquad
\alpha = \tfrac12\Bigl(1 - \frac{U_r^2}{a^2}\Bigr),
$$

with the Roe averages of $u_n'$ and $a'$ in $S_L$ and $S_R$. The dissipation then scales with $U_r$, the convective scale, instead of $a$. It is the solver of `integration-variables = prec`: the set-up stops on `prec` with any other solver, and on `HLLC Prec` without `prec`.

## References

1. A. Harten, P. D. Lax, B. van Leer, "On upstream differencing and Godunov-type schemes for hyperbolic conservation laws," *SIAM Rev.* 25 (1983).
2. B. Einfeldt, "On Godunov-type methods for gas dynamics," *SIAM J. Numer. Anal.* 25 (1988).
3. E. F. Toro, M. Spruce, W. Speares, "Restoration of the contact surface in the HLL-Riemann solver," *Shock Waves* 4 (1994).
4. P. Batten, M. A. Leschziner, U. C. Goldberg, "Average-state Jacobians and implicit methods for compressible viscous and turbulent flows," *J. Comput. Phys.* 137 (1997).
5. E. Turkel, "Preconditioned methods for solving the incompressible and low speed compressible equations," *J. Comput. Phys.* 72 (1987).
