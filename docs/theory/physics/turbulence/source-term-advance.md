# Source-Term Advance

The turbulence sources are added to the residual and advanced with the same explicit Runge–Kutta stages as the mean flow. Their destruction is stiff near walls: for the $k$–$\omega$ models $\omega$ grows as $1/y^2$, and an explicit stage on $\dot q = -D(q)$ gives $q(1 - \Delta t\,D/q)$, negative for $\Delta t\,D/q > 1$. The destruction rate $D/q$ is at most $d = \partial D/\partial q$ ($d/2$ for $\tilde\nu$ and $\omega$, whose destruction is quadratic):

| Model | Equation | $d = \partial D/\partial q$ |
|-------|----------|------------------------------|
| SST, Wilcox | $k$ | $\beta^\ast\,\omega$ |
| SST, Wilcox | $\omega$ | $2\,\beta\,\omega$ |
| SA | $\tilde\nu$ | $2\,c_{w1}\,f_w\,\tilde\nu/y^2$ |
| SSG/LRR | $R_{ij}$ | $C_1\,C_\mu\,\omega + \tfrac12 C_1^\ast \max(P_{kk}, 0)/k$ |
| SSG/LRR | $\omega$ | $2\,(1 - F_{LSC})\,\beta_\omega\,\omega$ |

($f_w$ held fixed; for SSG/LRR the blended coefficients of the cell, $P_{kk}$ the trace of the production.)

Steady and time-accurate runs treat this stiffness in two different ways.

## Steady runs: point-implicit factor

With `point-implicit = true` the increment of each turbulence equation is divided by $1 + \Delta t\,d$, with the local time step of the cell:

$$
q^{n+1} = q^n + \frac{\Delta t}{1 + \Delta t\,d}\,\bigl( F(q^n) + S(q^n) \bigr),
$$

with $F$ the fluxes and $S = P - D$ the source, at every stage. For $\omega$ of SST, $d$ also takes the derivative of the cross-diffusion where it is positive.

This is the point-implicit form of Bussing and Murman, $D\,\Delta q = \Delta t\,(F + S)$ with $D = 1 - \Delta t\,\partial S/\partial q$ approximated by its destruction part, in its first-order form, «suitable for steady-state calculations» [1]. Like any approximation of the implicit operator of a delta form, it leaves the steady state where the residual vanishes [2]: the converged solution is that of $F + S = 0$, whatever the time step. The factor only lets steady runs keep the mean-flow CFL near walls.

The residuals of the turbulence variables printed during the run are scaled by the same factor, so near walls they are smaller than without it.

It is a physically weighted, automatic under-relaxation: close to 1 where the source is mild, small only where the destruction is stiff, and scaled with the local time step. A constant under-relaxation factor would slow convergence everywhere and need tuning per case and grid.

### Energy coupling

With [`k-energy-coupling`](energy-coupling.md) the mean-flow energy has the sink $-S_k$ of the $k$ equation, so the factor treats the two equations as one system:

$$
\Delta(\rho k) = \frac{\Delta t}{1 + \Delta t\,\beta^\ast\omega}\,\bigl(F_k + S_k\bigr),
\qquad
\Delta(\rho E_m) = \Delta t\,\bigl(F_E - S_k\bigr) + \Delta t\,\beta^\ast\omega\,\Delta(\rho k).
$$

The two increments add up to $\Delta t\,(F_E + F_k)$, the fluxes of $E_m + k$ alone, and the converged solution does not depend on the time step.

## Time-accurate runs: explicit sources

In time-accurate runs the factor is not applied, whatever `point-implicit` says. Since $(F + S)/(1 + \Delta t\,d) = (F + S)(1 - \Delta t\,d) + O(\Delta t^2)$, it would make the turbulence equations, and the mean flow through $\mu_t$, first-order in time. With the $k$–$\omega$ models the error would not even vanish under refinement: in the wall cells $\omega \approx 6\nu/(\beta_1 y^2)$ makes $\Delta t\,d$ independent of the mesh, of order ten at the usual `vnn`.

The sources stay explicit, and the local time step includes a bound $\hat d$ of their stiffness, from the state of the cell alone:

$$
\frac{1}{\Delta t_i} = \frac{1}{\Delta t_i^\text{cfl, vnn}} + \hat d_i ,
\qquad \hat d_i \ge d_i .
$$

| Model | $\hat d$ | $\hat d / d$ |
|-------|----------|--------------|
| SST | $\max(\beta^\ast, 2\max(\beta_1, \beta_2))\,\omega$ | 1.10 next to walls ($F_1 = 1$), 1 where $F_1 = 0$ |
| Wilcox 2006 | $\max(\beta^\ast, 2\beta_0)\,\omega$ | $1/f_\beta$: 1 in 2-D, at most $1/0.85$ |
| SA | $2\,c_{w1}\,(1 + c_{w3}^6)^{1/6}\,\tilde\nu/y^2$ | $2.005/f_w$: 1 where $r$ reaches its cap, about 2 in an equilibrium boundary layer |
| SSG/LRR | 0 | no bound was derived |

Then $\Delta t\,d \le \Delta t\,\hat d \le 1$: a forward-Euler stage cannot make $\tilde\nu$, $k$ or $\omega$ negative through their destruction, and neither can Heun and RK3, whose stages are convex combinations of forward-Euler stages [3, 4]. The quadratic destruction of $\tilde\nu$ and $\omega$ leaves them a margin of 2. Where the destruction is faster than the transport, as in the wall cells of fine meshes, above all with SST, the step is smaller than the convective and diffusive limits.

### What the bound does not cover

- Three sinks stay outside it: the cross-diffusion of SST where $\nabla k\cdot\nabla\omega < 0$; with `sst-production = compressible`, the dilatation part of the production where the flow expands; and the production of SA-R and SA-RC, which can be negative. Like the transport, they can make a stage negative.
- The bound holds on the state at the start of the step. The margin of 2 of $\tilde\nu$ and $\omega$ covers a rate that grows within the step up to twice the bound, and no more; $k$ keeps only the margin by which $\beta^\ast\omega$ lies below $\hat d$.
- An impulsive start of a $k$–$\omega$ model from a state far from the wall value of $\omega$ goes beyond that: the wall condition raises $\omega$ in the wall cells by orders of magnitude during the first step, and the explicit destruction overshoots. Start such runs with the CFL ramp `cfl-rise-threshold`.

## The count at the end of the run

At the end of a RANS run in which a stage made $\tilde\nu$, $k$ or $\omega$ negative before the realizability floor (with SSG/LRR, a normal stress or $\omega$), ARES prints:

```text
 Turbulence variables below zero after a stage (set to the floor): <n>
```

In a steady run the count covers the whole run, including the start and the fronts of $k$ that the fluxes push below zero where $k$ is about zero. It is a total, which convergence does not bring back to zero.

## References

1. H. C. Yee, J. L. Shinn, NASA TM-89415, 1986, eq. 3.1.
2. T. H. Pulliam, "Time accuracy and the use of implicit methods," AIAA Paper 93-3360, eq. 8.
3. W. Hundsdorfer, *Numerical Solution of Advection–Diffusion–Reaction Equations*, lecture notes, CWI, 2000, §6.2, Theorem 6.4.
4. C.-W. Shu, S. Osher, "Efficient implementation of essentially non-oscillatory shock-capturing schemes," *J. Comput. Phys.* 77 (1988); ICASE Report 87-33, Proposition 2.1.
