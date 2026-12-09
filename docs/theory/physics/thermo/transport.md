# Viscosity and Conductivity

For a single real fluid the molecular viscosity and conductivity are direct lookups in the transport table:

$$
\mu_\ell = \mu_\ell(p, h), \qquad
k_\ell = k_\ell(p, h).
$$

The **effective** coefficients of the viscous fluxes add the turbulent part of the RANS model:

$$
\mu = \mu_\ell + \mu_t,
\qquad
\kappa = k_\ell + \frac{\mu_t\,c_p}{\mathrm{Pr}_t},
$$

with $\mathrm{Pr}_t$ from `Prt` in `[ARES-Turbulence]` (default 0.90).

## Rough walls: the turbulent-Prandtl correction

A rough wall raises the transfer of momentum, through the form drag of the roughness elements, more than the transfer of heat, which must still cross the viscous sublayer by conduction. A constant $\mathrm{Pr}_t$ ties the two together (the Reynolds analogy) and over-predicts the wall heat flux, increasingly with the relative roughness.

With `Prt-correction = true` and a rough Spalart–Allmaras model, ARES adds a roughness increment near the wall (Latini, Fiore and Nasuti, 2022):

$$
\mathrm{Pr}_t = \mathrm{Pr}_{ts} + \Delta\mathrm{Pr}_t,
\qquad
\Delta\mathrm{Pr}_t = \bigl(a\,\Delta U^{+2} + b\,\Delta U^+\bigr)\,e^{-y_n/h_s},
$$

with the roughness shift of the log law built from the SA variable and the wall distance,

$$
\Delta U^+ = \frac{1}{\kappa}\ln\!\left(1 + \frac{\tilde\nu\,h_s}{\kappa\,\nu\,n_k\,(y_n + 0.03\,h_s)}\right),
\qquad
n_k = e^{1.3325},
$$

and coefficients that depend on the molecular Prandtl number $\mathrm{Pr} = \mu_\ell c_p/k_\ell$:

$$
a = a_1\mathrm{Pr}^2 + a_2\mathrm{Pr} + a_3,
\qquad
b = b_1\mathrm{Pr}^2 + b_2\mathrm{Pr} + b_3.
$$

| Coefficient | Value | Coefficient | Value |
|:-----------:|:-----:|:-----------:|:-----:|
| $a_1$ | $-2.346\times10^{-4}$ | $b_1$ | $-2.303\times10^{-3}$ |
| $a_2$ | $\phantom{-}2.102\times10^{-3}$ | $b_2$ | $\phantom{-}5.588\times10^{-2}$ |
| $a_3$ | $\phantom{-}3.542\times10^{-3}$ | $b_3$ | $-3.043\times10^{-3}$ |

$\kappa = 0.41$, $\mathrm{Pr}_{ts}$ is `Prt`, and $h_s$ the sand-grain height. The factor $e^{-y_n/h_s}$ confines the increment to a few roughness heights from the wall, where it raises $\mathrm{Pr}_t$ and lowers the turbulent conductivity. On a smooth wall $\Delta U^+ \to 0$ and the correction vanishes.

### Where the increment is evaluated

| Face | SA variable | $y_n$ |
|---|---|---|
| Interior | interface value of $\tilde\nu$ | wall distance of the interface |
| Wall | wall value $\tilde\nu_w$ of the rough-wall condition | 0 |

The two agree: the rough-wall condition is the discrete form of $\tilde\nu = \kappa u_\tau (y + 0.03\,h_s)$, so $(\tilde\nu_w, 0)$ and $(\tilde\nu_c, y_c)$ give the same friction velocity and the same $\Delta U^+$. On the wall face the damping is $e^0 = 1$; the distance of the first cell there would under-predict the correction as the cell grows toward the roughness height.

!!! warning "Calibration range"
    The coefficients were fitted at $\mathrm{Pr} = 0.98$, $2.44$ and $6.033$, for fully rough walls ($h_s^+ > 68$) in circular ducts with near-constant properties. $a(\mathrm{Pr})$ changes sign at $\mathrm{Pr} = 10.41$: far outside the fitted range the increment can turn negative and drive $\mathrm{Pr}_t$ toward zero.

The correction is checked in the [V&V](../../../vv/prt-correction.md).

## References

1. B. Latini, M. Fiore, F. Nasuti, "Modeling liquid rocket engine coolant flow and heat transfer in high roughness channels," *Aerosp. Sci. Technol.* 126 (2022) 107672, doi:[10.1016/j.ast.2022.107672](https://doi.org/10.1016/j.ast.2022.107672).
