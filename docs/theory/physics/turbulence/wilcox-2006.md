# Wilcox 2006

`turbulence = Wilcox2006`. The 2006 revision of Wilcox's $k$–$\omega$ model [1, 2], with the exact production $P = \tau_{ij}\,\partial u_i/\partial x_j$ and the TMR limiter of the $k$ equation. In TMR naming this is Wilcox2006-klim, in its "e" form unless [`k-energy-coupling`](energy-coupling.md) is on [3].

## Constants

| Constant | Value |
|:--------:|:-----:|
| $\sigma_k$ | 0.6 |
| $\sigma_\omega$ | 0.5 |
| $\beta^\ast$ | 0.09 |
| $\beta_0$ | 0.0708 |
| $\gamma$ | 13/25 |
| $C_\text{lim}$ | 7/8 |
| $\sigma_d$ | 1/8 |

## Eddy viscosity with stress limiter

$$
\mu_t = \frac{\rho\,k}{\hat\omega},\qquad
\hat\omega = \max\!\left(\omega,\;C_\text{lim}\frac{\sqrt{2\bar S_{ij}\bar S_{ij}}}{\beta^\ast}\right)
$$

The limiter caps the eddy viscosity where $\omega$ is small relative to the deviatoric strain rate $\bar S_{ij}$.

## Destruction with the vortex-stretching correction

$$
\beta = \beta_0\,f_\beta,\qquad
X_\omega = \frac{|W_{ij}\,W_{jk}\,\hat S_{ki}|}{(\beta^\ast\omega)^3},\qquad
f_\beta = \frac{1 + 85\,X_\omega}{1 + 100\,X_\omega}
$$

with $\hat S_{ki} = S_{ki} - \tfrac12(\partial u_m/\partial x_m)\,\delta_{ki}$ [3]. The TMR page writes $\Omega_{ij}\Omega_{ij}\hat S_{ki}$, whose indices do not close; ARES takes $W_{ij}W_{jk}\hat S_{ki}$, the form of the Wilcox 1998 model on the same page and the only one for which $X_\omega$ is zero in 2-D, as the page states. In 2-D flows $f_\beta = 1$.

## Cross-diffusion

Included only where $\nabla k\cdot\nabla\omega > 0$:

$$
\text{CD} = \frac{\sigma_d\,\rho}{\omega}\,(\nabla k\!\cdot\!\nabla\omega).
$$

## Production limiter

More permissive than SST, and in the $k$ equation only, as in Wilcox2006-klim:

$$
P_k = \min\!\bigl(\tau_{ij}\,\partial u_i/\partial x_j,\;20\,\beta^\ast\rho\omega k\bigr).
$$

The $\omega$ production takes the unlimited $P$: $\gamma\,(\omega/k)\,P$.

## Wall conditions

$k_\text{wall} = 0$. With `omega-wall-bc = practical`, the default, $\omega$ takes Menter's condition of [SST](sst.md#wall-conditions), $800\,\nu/y^2$, as the TMR page advises for this model. With `asymptotic` it takes the near-wall limit of its own equation, $6\nu/(\beta_0 y^2) = 84.7\,\nu/y^2$.

## References

1. D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006.
2. D. C. Wilcox, "Formulation of the k-ω turbulence model revisited," *AIAA J.* 46(11), 2823–2838, 2008, doi:10.2514/1.36541.
3. NASA Langley Turbulence Modeling Resource, "The Wilcox k-omega turbulence model," <https://tmbwg.github.io/turbmodels/wilcox.html>, and "The Menter Shear Stress Transport turbulence model," <https://tmbwg.github.io/turbmodels/sst.html> (naming of Wilcox2006-klim).
