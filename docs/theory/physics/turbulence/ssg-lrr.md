# SSG/LRR-ω

`turbulence = SSGLRR` and its variants. The SSG/LRR-$\omega$ model (TMR SSGLRR-RSM-w2012) transports the six Reynolds stresses $R_{ij}$ and $\omega$, seven equations, with no Boussinesq hypothesis:

$$
\frac{\partial(\rho R_{ij})}{\partial t} + \nabla\!\cdot\!(\rho\mathbf u R_{ij})
= P_{ij} + \Pi_{ij} - \tfrac23\beta^\ast\rho\omega k\,\delta_{ij} + D_{ij}
$$

production, pressure–strain redistribution, dissipation and diffusion. The pressure–strain model blends the Speziale–Sarkar–Gatski closure away from walls with the Launder–Reece–Rodi closure near them, with the $\omega$ length scale and an $F_1$-type blending as in SST. The coefficients ($C_1 = 1.8$, $C_2^\text{LRR} = 0.52$, … for LRR; $C_1 = 1.7$, $C_1^\ast = 0.9$, $C_2 = 1.05$, … for SSG) follow the TMR.

Reynolds-stress models capture stress anisotropy, secondary flows and strong streamline curvature that eddy-viscosity models miss, at the cost of seven transported fields and stiffer convergence.

## Variants

| `turbulence` | TMR name | Difference |
|-------|----------|------------|
| `SSGLRR` | SSGLRR-RSM-w2012 | Generalized gradient diffusion, $D\,\rho R_{kl}/(C_\mu\omega)\,\partial R_{ij}/\partial x_l$ |
| `SSGLRR-SD` | SSGLRR-RSM-w2012-SD | Simple diffusion, $(D/C_\mu)\,\mu_t\,\partial R_{ij}/\partial x_k$ |
| `SSGLRR-w2019` | SSGLRR-RSM-w2019 | w2012 + length-scale correction of the $\omega$ equation |
| `SSGLRR-w2019-SD` | SSGLRR-RSM-w2019-SD | w2012-SD + length-scale correction |

The w2019 length-scale correction (Eisfeld and Rumsey, 2020) multiplies the destruction $\beta_\omega\rho\omega^2$ by $1 - F^{(LSC)}$:

$$
F^{(LSC)} = \tfrac12\left\{1+\tanh\left[A(\chi-\chi_T)\right]\right\},\qquad
\chi = \max\left[\left(\frac{\mathcal L_t}{\ell_{log}}-1\right)\left(\frac{\mathcal L_t}{\ell_{log}}\right)^2,\,0\right],\qquad
\frac{\mathcal L_t}{\ell_{log}} = \frac{\sqrt{k}}{C_\mu^{1/4}\,\kappa\,\omega\,d}
$$

with $A = 31$, $\chi_T = 1$, $\kappa = 0.41$. It vanishes in the log layer and acts near stagnation and reattachment points, where it removes the non-physical "backbending" of the original model.

## Boundaries

- **Walls**: $R_{ij} = 0$, and $\omega$ follows `omega-wall-bc` (the default `practical` value is the TMR one; `asymptotic` is $80\,\nu/y^2$, with $\beta = 0.075$ as in SST).
- **Symmetry planes**, which must be $x$-, $y$- or $z$-planes: the shear stresses with one index normal to the plane vanish (e.g. $R_{12} = R_{13} = 0$ on an $x$-plane) and the other components have zero gradient.
- **Rotational periodicity** (type `200`): the faces turn the velocity but copy the Reynolds stresses unturned. On a 3-D sector that is wrong at the order of $\sin\delta$, so SSG/LRR stops at set-up there. On a thin 2-D wedge only the metric terms of the diffusion, of order $D\,(R_{rr} - R_{\theta\theta})/r^2$, are lost.

## In the mean-flow equations

The stress of the momentum and energy equations is the whole $-\rho R_{ij}$. With `k-energy-coupling` the mean-flow energy gives up half the trace of the sources of the normal stresses ([Energy Coupling](energy-coupling.md)).

## References

1. C. G. Speziale, S. Sarkar, T. B. Gatski, "Modelling the pressure–strain correlation of turbulence," *J. Fluid Mech.* 227 (1991).
2. B. Eisfeld, C. Rumsey, V. Togiti, "Verification and validation of a second-moment-closure model," *AIAA J.* 54(5), 1524–1541, 2016, doi:10.2514/1.J054718.
3. B. Eisfeld, C. Rumsey, "Length-scale correction for Reynolds-stress modeling," *AIAA J.* 58(4), 1518–1528, 2020, doi:10.2514/1.J058858.
4. NASA Langley Turbulence Modeling Resource, "SSG/LRR full Reynolds stress model," <https://tmbwg.github.io/turbmodels/rsm-ssglrr.html>.
