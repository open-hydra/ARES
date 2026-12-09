# Spalart–Allmaras

`turbulence = SA`. One transport equation for a modified eddy viscosity $\tilde\nu$.

## Transport equation

$$
\frac{\partial(\rho\tilde\nu)}{\partial t} + \nabla\!\cdot\!(\rho\mathbf u\tilde\nu)
= \underbrace{c_{b1}\tilde S\rho\tilde\nu}_{\text{production}}
+ \underbrace{\frac{1}{\sigma}\bigl[\nabla\!\cdot\!((\mu+\rho\tilde\nu)\nabla\tilde\nu) + c_{b2}\rho|\nabla\tilde\nu|^2
  - (\nu+\tilde\nu)\,\nabla\rho\cdot\nabla\tilde\nu\bigr]}_{\text{diffusion}}
- \underbrace{c_{w1}f_w\rho\Bigl(\frac{\tilde\nu}{y}\Bigr)^2}_{\text{destruction}}
$$

This is the conservation form of the original equation, which has no density and holds for compressible flows too: $\rho$ times the original equation plus $\tilde\nu$ times the continuity equation [2]. Since

$$
\rho\,\nabla\cdot\bigl((\nu+\tilde\nu)\nabla\tilde\nu\bigr) = \nabla\cdot\bigl(\rho(\nu+\tilde\nu)\nabla\tilde\nu\bigr) - (\nu+\tilde\nu)\nabla\rho\cdot\nabla\tilde\nu,
$$

the last diffusion term is needed wherever density and $\tilde\nu$ vary together: boundary layers at high Mach number, shocks, heated walls. Without it, as in implementations that put the density inside the derivatives, the predictions of supersonic flows change (TMR, Note 4). The density gradient takes the same central differences as the gradient of $\tilde\nu$.

## Constants

| Constant | Value |
|:--------:|:-----:|
| $c_{b1}$ | 0.1355 |
| $c_{b2}$ | 0.622 |
| $\sigma$ | 2/3 |
| $\kappa$ | 0.41 |
| $c_{w1}$ | $c_{b1}/\kappa^2 + (1+c_{b2})/\sigma$ |
| $c_{w2}$ | 0.3 |
| $c_{w3}$ | 2.0 |
| $c_{v1}$ | 7.1 |

## Auxiliary functions

$$
\chi = \frac{\tilde\nu}{\nu},\qquad
f_{v1} = \frac{\chi^3}{\chi^3+c_{v1}^3},\qquad
f_{v2} = 1 - \frac{\chi}{1+\chi f_{v1}}
$$

Modified vorticity, with $\Omega$ the vorticity magnitude and $y$ the wall distance:

$$
\tilde S = \Omega + \frac{\tilde\nu}{\kappa^2 y^2}\,f_{v2}
$$

Destruction function:

$$
r = \frac{\tilde\nu}{\kappa^2 y^2\,\tilde S},\qquad
g = r + c_{w2}(r^6-r),\qquad
f_w = g\Bigl(\frac{1+c_{w3}^6}{g^6+c_{w3}^6}\Bigr)^{1/6}
$$

## Eddy viscosity

$$
\mu_t = \rho\,\tilde\nu\,f_{v1}(\chi)
$$

## Wall condition

$\tilde\nu_\text{wall} = 0$ on a smooth wall. The ghost cell behind the wall takes $2\tilde\nu_\text{wall} - \tilde\nu_\text{cell}$ ([Walls, Gradients, Distance](wall-quantities.md)). After every stage ARES keeps $\rho\tilde\nu \ge 10^{-10}$, the realizability floor, and counts the cell updates in which a stage made it negative.

Rough walls change the wall condition and $\chi$: see [SA Variants](sa-variants.md#rough-walls-sa-rough).

## References

1. P. R. Spalart, S. R. Allmaras, "A one-equation turbulence model for aerodynamic flows," AIAA-92-0439, 1992.
2. S. R. Allmaras, F. T. Johnson, P. R. Spalart, "Modifications and clarifications for the implementation of the Spalart–Allmaras turbulence model," ICCFD7-1902, 2012, eq. 9.
3. NASA Langley Turbulence Modeling Resource, "The Spalart–Allmaras turbulence model," <https://tmbwg.github.io/turbmodels/spalart.html>.
