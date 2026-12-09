# Time-Step Limits

## Local time step

Each cell $i$ gets a local step that combines convection and diffusion in one additive rule ([1], §6 and §9.3; [2], eq. 26–28):

$$
\frac{1}{\Delta t_i} =
\frac{1}{\text{CFL}} \sum_{d=1}^{n_d} \Bigl( \bigl|\mathbf{v}\cdot\nabla\xi_d\bigr| + a\,\bigl|\nabla\xi_d\bigr| \Bigr)
\;+\; \frac{D_{\max}}{\text{VNN}} \sum_{d=1}^{n_d} \bigl|\nabla\xi_d\bigr|^2 ,
$$

with $\nabla\xi_d$ the row $d$ of the cell metric (its modulus is the inverse of the width of the cell in direction $d$), $n_d$ the number of directions with more than one cell, $a(p, h)$ the speed of sound of the table and $D_{\max}$ the largest diffusivity of the equations:

$$
D_{\max} = \max\!\left(
\frac{4}{3}\,\frac{\mu_\ell + \mu_t}{\rho},\;
\frac{k_\ell + \mu_t\,c_p/\text{Pr}_t}{\rho\,c_v},\;
\frac{\mu_\ell + \rho\tilde\nu}{\sigma\,\rho}
\right).
$$

- The conductivity acts on the internal energy $\rho c_v T$, so the energy diffusivity, $\gamma\nu/\text{Pr} \approx 1.94\,\nu$ in air, exceeds the momentum one. $c_v$ is that of the real fluid ([Thermodynamics](../../physics/thermo/index.md#where-the-table-enters-the-solver)).
- The last term enters with Spalart–Allmaras ($\sigma = 2/3$). The diffusivities of $k$ and $\omega$ stay below the momentum one.
- The eddy viscosity is that of the state of the cell at zero strain; with a rough model it includes the roughness of the nearest wall.
- Euler runs have no diffusive term.
- In 3-D, on cells whose three directions are skewed against each other, the diffusive rate is multiplied by a factor $F$ between 1 and $9/8$ ([Derivation](time-step-derivation.md#the-viscous-operator)).
- On a 2-D axisymmetric wedge, a term $s_h/(4\,\text{VNN})$ adds the hoop stress next to the axis ([Derivation](time-step-derivation.md#next-to-the-axis-of-a-wedge)).
- With preconditioning, $|\mathbf v\cdot\nabla\xi_d| + a|\nabla\xi_d|$ becomes the preconditioned eigenvalue $\bigl(u_n(1-\alpha) + c^\ast\bigr)|\nabla\xi_d|$, $c^\ast = \sqrt{\alpha^2u_n^2 + U_r^2}$ ([Preconditioning](preconditioning.md)).
- In time-accurate RANS runs, $1/\Delta t_i$ also gains a bound of the stiffness of the turbulence sources ([Source-Term Advance](../../physics/turbulence/source-term-advance.md#time-accurate-runs-explicit-sources)).

Without dimensional splitting the convective limits of the directions add up: an explicit scheme on square 2-D cells needs a condition of the type $\tau(|a_x|/\Delta x + |a_y|/\Delta y) \le C_0$, not the largest of the two terms ([1], §9.3).

## The limits

| Scheme | Real stability interval | CFL ≤, MUSCL, smooth flow | CFL ≤, first order | VNN ≤ | CFL and VNN ≤ for positivity with the limiter |
|---|---|---|---|---|---|
| Heun (`RK2`) | $[-2, 0]$ | 1 | 1 | 1/2 | 1/2 |
| `RK3` | $[-2.5127, 0]$ | 1.17 | 1.25 | 0.62 | 1/2 |
| `euler` | $[-2, 0]$ | unstable | 1 | 1/2 | 1/2 |

- The CFL and VNN columns are the von Neumann limits of the linearised MUSCL–upwind advection with central diffusion, proven in 1-D and carried to 2-D and 3-D for any split of the Courant number. They hold for the van Leer, van Albada and MC slopes, not for minmod and superbee. The proofs are in the [Derivation](time-step-derivation.md).
- They are the limits of the interior: an eigenvalue criterion can mislead for the non-normal operators that boundaries give ([1], §3.3).
- **Positivity.** In more than one dimension a second-order scheme is not TVD [3]. With the limiter, positivity (a maximum principle) is guaranteed only for CFL ≤ 1/2 and VNN ≤ 1/2, with Heun and RK3 ([1], §5.2, §6.2, §6.4); experiments there give positive results up to about 2/3 in 2-D.
- **Shocks.** The local step takes the wave speeds of the cell alone. Next to a shock captured on one face, the waves that the HLLC flux lets into the cell on the slow side take the speeds of the Roe state of the face, which exceed the cell's own: the Courant number of the face exceeds CFL there. With strong shocks keep CFL ≤ 0.8 for RK3.

The local step changes the path of a steady run, not the steady solution it converges to.

## Recommended values

For time-accurate runs with moving shocks and RANS models:

- RK3: `cfl = 0.8` and `vnn = 0.5`, 20 % below the limit 0.628;
- Heun: `cfl` from 0.5 to 0.7 and `vnn = 0.4`.

These are values of the scheme, not of a case. A case that runs stable beyond them owes it to its mesh (a non-uniform spacing around the cell that sets the step lowers the spectral radius of its diffusion), and its threshold is not a limit to carry elsewhere.

Because the diffusive rate takes the energy diffusivity and adds up the directions, a `vnn` tuned on a rule that took the momentum diffusivity and the largest direction alone gives a smaller step here (by $\gamma/\text{Pr}_t$, 1.56 for air, where the eddy viscosity sets it), and can be raised within the table.

## Global time step

In a time-accurate run all cells advance with the smallest local step, $\Delta t = \min_i \Delta t_i$.

`cfl-rise-threshold = N` scales the step by $\text{iter}/N$ over the first $N$ iterations.

## References

1. W. Hundsdorfer, *Numerical Solution of Advection–Diffusion–Reaction Equations*, lecture notes, Thomas Stieltjes Institute, CWI, Amsterdam, 2000.
2. A. Arnone, M.-S. Liou, L. A. Povinelli, "Multigrid time-accurate integration of Navier–Stokes equations," NASA TM-106373, 1993.
3. E. M. Constantinescu, A. Sandu, "Multirate timestepping methods for hyperbolic conservation laws," *J. Sci. Comput.* 33(3), 239–278, 2007 (citing Goodman and LeVeque, 1985).
