# Fluxes and Source Terms

## Convective flux

Through a face of unit normal $\hat{\mathbf{n}}$:

$$
\mathbf{F}^{c}\!\cdot\!\hat{\mathbf{n}} =
\begin{bmatrix}
  \rho\,(\mathbf{u}\!\cdot\!\hat{\mathbf{n}}) \\
  \rho\,u\,(\mathbf{u}\!\cdot\!\hat{\mathbf{n}}) + p\,\hat{n}_x \\
  \rho\,v\,(\mathbf{u}\!\cdot\!\hat{\mathbf{n}}) + p\,\hat{n}_y \\
  \rho\,w\,(\mathbf{u}\!\cdot\!\hat{\mathbf{n}}) + p\,\hat{n}_z \\
  \rho\,H_0\,(\mathbf{u}\!\cdot\!\hat{\mathbf{n}})
\end{bmatrix}
$$

with $H_0 = h + \tfrac12\lvert\mathbf{u}\rvert^2$ the total enthalpy. The numerical flux comes from a [Riemann solver](../../numerics/riemann/index.md) between the reconstructed left and right states.

## Viscous flux

### Stress tensor

Newtonian, with the Stokes hypothesis $\lambda = -\tfrac23\mu$:

$$
\tau_{ij} =
\mu\!\left(\frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i}\right)
- \frac{2}{3}\,\mu\,(\nabla\!\cdot\!\mathbf{u})\,\delta_{ij},
\qquad \mu = \mu_\ell + \mu_t .
$$

With the two-equation models and SSG/LRR, the isotropic part $-\tfrac23\rho k\,\delta_{ij}$ of the Reynolds stress is added only with `k-energy-coupling` ([Energy Coupling](../turbulence/energy-coupling.md)).

### Heat conduction

$$
\mathbf{q} = -\kappa\,\nabla T,
\qquad
\kappa = k_\ell + \frac{\mu_t\,c_p}{\mathrm{Pr}_t},
$$

with $k_\ell(p, h)$ and $c_p(p, h)$ from the table ([Transport](../thermo/transport.md)).

### Viscous flux vector

$$
\mathbf{F}^{v}\!\cdot\!\hat{\mathbf{n}} =
\begin{bmatrix}
  0 \\
  \boldsymbol{\tau}\!\cdot\!\hat{\mathbf{n}} \\
  (\boldsymbol{\tau}\!\cdot\!\mathbf{u})\!\cdot\!\hat{\mathbf{n}} + \kappa\,\nabla T\!\cdot\!\hat{\mathbf{n}}
\end{bmatrix}
$$

viscous work plus heat conduction in the energy equation. The gradients are taken at the faces ([Face Gradients](../../numerics/spatial/gradients.md)).

## Source terms

| Process | Variables | Page |
|---|---|---|
| Turbulence | $\tilde\nu$; $k, \omega$; $R_{ij}, \omega$ | [Turbulence Modelling](../turbulence/index.md) |
| Energy exchange with $k$ (optional) | $\rho E_0$ | [Energy Coupling](../turbulence/energy-coupling.md) |

There are no chemical sources: ARES solves a single fluid.
