# Lax–Friedrichs

## Rusanov

The simplest and most dissipative flux: a central flux plus dissipation proportional to the largest signal speed,

$$
\mathbf F = \tfrac12\bigl(\mathbf F_L + \mathbf F_R\bigr)
          - \tfrac12\,|\lambda|_{\max}\,(\mathbf U_R - \mathbf U_L),
\qquad
|\lambda|_{\max} = \max\bigl(|u_n|_L + a_L,\ |u_n|_R + a_R\bigr),
$$

with $u_n = \mathbf u\cdot\hat{\mathbf n}$ and $a$ the speed of sound of the table. It is monotone and very robust, but smears contacts and shear layers.

## PLLF

The preconditioned local Lax–Friedrichs flux replaces the acoustic speed in the dissipation with the preconditioned eigenvalues ([HLLC Prec](hll.md#hllc-prec)), with its own reference velocity: the normal velocity of each state, bounded within $[10^{-5} a,\ a]$. It does not read the preconditioning keys and is used **without** `prec`: a Rusanov flux whose dissipation scales with the normal velocity.

## References

1. E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed., Springer, 2009.
2. E. Turkel, "Preconditioned methods for solving the incompressible and low speed compressible equations," *J. Comput. Phys.* 72 (1987).
