# Menter SST

`turbulence = SST` (or `SST-RC`). The Shear-Stress Transport model blends a $k$–$\omega$ formulation near walls with a $k$–$\varepsilon$-like behaviour in the free stream, through the function $F_1$.

ARES implements **SST-2003** (Menter, Kuntz and Langtry [2]; the original model is Menter 1994 [1]) as the NASA TMR specifies it [3]: eddy viscosity from the strain invariant $S$, production limiter $10\,\beta^\ast\rho\omega k$ in both equations, and the 2003 constants. Two options choose the rest, and together they span the TMR naming:

| `sst-production` | Production $P$ | `k-energy-coupling = false` (default) | `k-energy-coupling = true` |
|---|---|---|---|
| `incompressible` (default) | $\mu_t S^2$ | SST-2003m | SST-2003s |
| `compressible` | $\tau_{ij}\,\partial u_i/\partial x_j$ (exact) | SST-2003e | SST-2003 |

- Without the [energy coupling](energy-coupling.md), $-\tfrac23\rho k\,\delta_{ij}$ is left out of the momentum and energy equations ("m", "e").
- "m" and "s" approximate the production by $\mu_t S^2$, which TMR calls "typically considered a very good approximation, except perhaps for very high Mach number flows".

## Transport equations

$$
\frac{\partial(\rho k)}{\partial t} + \nabla\!\cdot\!(\rho\mathbf u k)
= P_k - \beta^\ast\rho\omega k + \nabla\!\cdot\!\bigl[(\mu+\sigma_k\mu_t)\nabla k\bigr]
$$

$$
\frac{\partial(\rho\omega)}{\partial t} + \nabla\!\cdot\!(\rho\mathbf u\omega)
= \gamma\frac{\rho P_k}{\mu_t} - \beta\rho\omega^2 + \nabla\!\cdot\!\bigl[(\mu+\sigma_\omega\mu_t)\nabla\omega\bigr]
+ \underbrace{2(1-F_1)\frac{\rho\,\sigma_{\omega2}}{\omega}\,\nabla k\!\cdot\!\nabla\omega}_{\text{cross-diffusion}}
$$

The cross-diffusion acts away from walls, where $F_1 \to 0$.

## Production

$$
P_k = \min\!\bigl(\mu_t S^2,\;10\,\beta^\ast\rho\omega k\bigr),\qquad S = \sqrt{2S_{ij}S_{ij}},
$$

which prevents unbounded growth of $k$ at stagnation points. The $\omega$ production $\gamma\rho P_k/\mu_t$ takes the limited $P_k$, as corrected on the TMR page [3].

### Compressible production

With `sst-production = compressible` ARES keeps the dilatation terms of $P = \tau_{ij}\,\partial u_i/\partial x_j$:

$$
P_k = \min\!\Bigl(\mu_t\bigl[S^2 - \tfrac23(\nabla\!\cdot\!\mathbf u)^2\bigr],\;10\,\beta^\ast\rho\,\omega\,k\Bigr)
      - \tfrac23\,\rho k\,\nabla\!\cdot\!\mathbf u,
$$

$$
P_\omega = \frac{\gamma\,\rho}{\mu_t}\,\min\!\Bigl(\mu_t\bigl[S^2 - \tfrac23(\nabla\!\cdot\!\mathbf u)^2\bigr],\;10\,\beta^\ast\rho\,\omega\,k\Bigr)
      - \tfrac23\,\gamma\,\rho\,\omega\,\nabla\!\cdot\!\mathbf u.
$$

As in OpenFOAM's `kOmegaSST` [5], the deviatoric part $2\mu_t S^d_{ij}S^d_{ij} \ge 0$ stays under the limiter and the dilatation terms are added outside it; TMR's SST-2003 limits the whole of $P$. In attached, nearly incompressible boundary layers the two forms coincide. Through a compression (shock feet, reattachment) the dilatation terms amplify $k$ more than $\omega$, so $\mu_t$ grows.

## SST-RC: rotation and curvature

`turbulence = SST-RC` uses the Spalart–Shur correction as adapted to SST by Smirnov and Menter [4] (TMR SST-RC on SST-2003). The production of both equations is multiplied, before the limiter, by

$$
f_{r1} = \max\!\bigl[\min(f_\text{rot},\,1.25),\,0\bigr], \qquad
f_\text{rot} = (1 + c_{r1})\,\frac{2\,r^\ast}{1 + r^\ast}
  \bigl[1 - c_{r3}\arctan(c_{r2}\,\tilde r)\bigr] - c_{r1},
$$

$$
r^\ast = \frac{S}{\Omega}, \qquad
\tilde r = \frac{2\,\Omega_{ik}\,S_{jk}}{\Omega\,D^3}\,\frac{DS_{ij}}{Dt}, \qquad
D^2 = \max(S^2,\;0.09\,\omega^2),
$$

with $c_{r1} = 1$, $c_{r2} = 2$, $c_{r3} = 1$ and $\Omega = \sqrt{2\Omega_{ij}\Omega_{ij}}$. In simple shear $r^\ast = 1$, $\tilde r = 0$, $f_{r1} = 1$: the model reduces to SST. Where only the vorticity vanishes, $f_{r1} = 1.25$, on a negligible production. $DS_{ij}/Dt$ is its steady convective part, as for [SA-RC](sa-variants.md#sa-rc-rotation-and-curvature).

## Eddy viscosity

$$
\mu_t = \frac{\rho\,k\,a_1}{\max(a_1\omega,\;S\,F_2)},\qquad a_1 = 0.31
$$

## Constants

Blended as $\phi = F_1\phi_1 + (1-F_1)\phi_2$:

| Constant | Set 1 | Set 2 |
|:--------:|:-----:|:-----:|
| $\sigma_k$ | 0.85 | 1.0 |
| $\sigma_\omega$ | 0.5 | 0.856 |
| $\beta$ | 0.075 | 0.0828 |
| $\gamma$ | 5/9 | 0.44 |

$\beta^\ast = 0.09$, $\kappa = 0.41$.

## Blending functions

$$
F_1 = \tanh\!\bigl(\arg_1^4\bigr),\qquad
\arg_1 = \min\!\left[\max\!\left(\frac{\sqrt{k}}{\beta^\ast\omega y},\;\frac{500\nu}{\omega y^2}\right),\;\frac{4\rho\sigma_{\omega2}k}{CD_{k\omega}\,y^2}\right]
$$

with $CD_{k\omega} = \max\!\bigl(2\rho\sigma_{\omega2}\,\omega^{-1}\nabla k\!\cdot\!\nabla\omega,\;10^{-10}\bigr)$, and

$$
F_2 = \tanh\!\bigl(\arg_2^2\bigr),\qquad
\arg_2 = \max\!\left(\frac{2\sqrt{k}}{\beta^\ast\omega y},\;\frac{500\nu}{\omega y^2}\right).
$$

At a wall face ($y = 0$) $F_2$ takes its limit 1; there $k = 0$ makes $\mu_t = 0$ anyway.

## Wall conditions

$k_\text{wall} = 0$. For $\omega$, `omega-wall-bc` chooses:

| `omega-wall-bc` | $\omega_\text{wall}$ | Note |
|---|---|---|
| `practical` (default) | $60\,\nu/(\beta_1 y^2) = 800\,\nu/y^2$ | Menter's condition, the wall condition of the references |
| `asymptotic` | $6\,\nu/(\beta_1 y^2) = 80\,\nu/y^2$, at the wall face | The $y \to 0$ limit of the $\omega$ equation; kept for comparison |

$y$ is the distance of the centre of the wall cell. TMR states that the asymptotic behaviour is not appropriate as the boundary value at a wall. Its consistent use is `sst-asymptotic = true` (SST only): it imposes $\omega = 6\nu/(\beta_1 d^2)$ on the first `sst-asymptotic-cells` cells off every viscous wall, which are then not advanced by the $\omega$ equation.

## References

1. F. R. Menter, "Two-equation eddy-viscosity turbulence models for engineering applications," *AIAA J.* 32(8), 1598–1605, 1994, doi:10.2514/3.12149.
2. F. R. Menter, M. Kuntz, R. Langtry, "Ten years of industrial experience with the SST turbulence model," *Turbulence, Heat and Mass Transfer 4*, 2003.
3. NASA Langley Turbulence Modeling Resource, "The Menter Shear Stress Transport turbulence model," <https://tmbwg.github.io/turbmodels/sst.html>.
4. P. E. Smirnov, F. R. Menter, "Sensitization of the SST turbulence model to rotation and curvature by applying the Spalart–Shur correction term," *J. Turbomach.* 131(4), 041010, 2009, doi:10.1115/1.3070573.
5. OpenFOAM Foundation, OpenFOAM-10, `kOmegaSST` model.
