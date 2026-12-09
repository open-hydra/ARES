# Turbulence Modelling

ARES provides Reynolds-averaged (RANS) closures, from a one-equation eddy-viscosity model to a seven-equation Reynolds-stress model. The model is chosen at run time with `turbulence` in `[ARES-Physics]`; its options are in `[ARES-Turbulence]` ([Configure: Turbulence](../../../user-guide/configure/turbulence.md)).

| `turbulence` | Type | Page |
|--------------|------|------|
| `SA` | 1 equation | [Spalart–Allmaras](spalart-allmaras.md) |
| `SA-R`, `SA-RC`, `SA-QCR2000`, `SA-rough`, `SA-rough-QCR2000`, `SAcomp` | 1 equation + corrections | [SA Variants](sa-variants.md) |
| `SST`, `SST-RC` | 2 equations, $k$–$\omega$ | [Menter SST](sst.md) |
| `Wilcox2006` | 2 equations, $k$–$\omega$ | [Wilcox 2006](wilcox-2006.md) |
| `SSGLRR`, `-SD`, `-w2019`, `-w2019-SD` | 7 equations, Reynolds stresses | [SSG/LRR-ω](ssg-lrr.md) |
| `none` | laminar | — |

The model names follow the NASA Turbulence Modeling Resource (TMR). The SA models of ARES have no $f_{t2}$ term: `SA`, `SA-R`, `SA-RC`, `SA-rough` and `SA-QCR2000` are, in TMR terms, SA-noft2, SA-noft2-R, SA-noft2-RC, SA-noft2-rough and SA-noft2-QCR2000.

## Boussinesq hypothesis

The eddy-viscosity models take the Reynolds stress proportional to the mean strain rate:

$$
\tau_{ij}^R = 2\,\mu_t\,S_{ij} - \tfrac23\,\rho\,k\,\delta_{ij},
\qquad
S_{ij} = \tfrac12\Bigl(\frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i}\Bigr).
$$

The isotropic term $-\tfrac23\rho k\,\delta_{ij}$ enters the mean-flow equations of the two-equation models only with `k-energy-coupling` ([Energy Coupling](energy-coupling.md)); SA has no $k$. SSG/LRR drops the hypothesis and transports the Reynolds stresses themselves.

## Common topics

| Topic | Page |
|---|---|
| $k$ in the total energy and in the stress tensor | [Energy Coupling](energy-coupling.md) |
| Wall values, ghost cells, gradients of the sources, wall distance | [Walls, Gradients, Distance](wall-quantities.md) |
| How the stiff sources are advanced, in steady and time-accurate runs | [Source-Term Advance](source-term-advance.md) |
| The turbulent Prandtl number and its rough-wall correction | [Viscosity and Conductivity](../thermo/transport.md) |

## References

1. NASA Langley Turbulence Modeling Resource, <https://tmbwg.github.io/turbmodels/>.
2. NASA Langley Turbulence Modeling Resource, "Implementing turbulence models into the compressible RANS equations," <https://tmbwg.github.io/turbmodels/implementrans.html>.
