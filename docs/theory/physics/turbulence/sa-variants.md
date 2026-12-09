# SA Variants

Corrections layered on [Spalart–Allmaras](spalart-allmaras.md).

| `turbulence` | Adds |
|---|---|
| `SA-R` | Rotation correction |
| `SA-RC` | Rotation/curvature correction (Spalart–Shur) |
| `SA-QCR2000` | Quadratic constitutive relation |
| `SA-rough` | Sand-grain wall roughness |
| `SA-rough-QCR2000` | Roughness and QCR2000 |
| `SAcomp` | Compressibility correction: **stops at set-up** |

## SA-R: rotation

Adds $c_\text{rot}\,\min(0,\ \lVert S\rVert - \Omega)$ to the production, $c_\text{rot} = 2$, which sensitises the model to system rotation.

## SA-RC: rotation and curvature

The Spalart–Shur correction multiplies the production by a factor $f_{r1}(r^\ast, \tilde r)$, built from the strain-to-vorticity ratio $r^\ast = S/\Omega$ and from the material derivative of $S_{ij}$ (the formulas are on the [SST page](sst.md#sst-rc-rotation-and-curvature), which shares them). It is the choice for strongly curved and swirling flows. For SA-RC, $f_{r1}$ is not bounded and can be negative (TMR, SA-RC).

- ARES computes $2r^\ast/(1 + r^\ast)$ as $2S/(S + \Omega)$: where the vorticity vanishes it takes its limit, 2. Where strain and vorticity both vanish (a fluid at rest, a uniform flow), it takes the value of simple shear, 1, with $\tilde r = 0$: there the production is that of SA.
- $DS_{ij}/Dt$ keeps its convective part only, $\mathbf u\cdot\nabla S_{ij}$. Without the time term the correction holds for steady flows only («Without the time term, the model is not correct in a time-dependent flowfield», TMR): time-accurate runs with SA-RC or SST-RC print a warning.
- $\partial S_{ij}/\partial x_k$ takes central differences of the velocity gradients of the cell and of its neighbours. Across a face between blocks or of a periodic pair, the neighbour holds the gradient of the cell across, so the result does not depend on how the mesh is split into blocks or ranks. Across a face of rotational periodicity, it holds that gradient turned by the angle of the face. Behind the other boundaries the difference is one-sided.

## SA-QCR2000: quadratic constitutive relation

QCR2000 is an algebraic correction, not a transport model: it replaces the linear Boussinesq stress with a quadratic relation,

$$
\tau_{ij}^\text{QCR} = \tau_{ij}^\text{Boussinesq} - c_{nl1}\bigl(O_{ik}\tau_{jk} + O_{jk}\tau_{ik}\bigr),
\qquad
O_{ik} = \frac{2W_{ik}}{\sqrt{\dfrac{\partial u_m}{\partial x_n}\dfrac{\partial u_m}{\partial x_n}}},\quad c_{nl1} = 0.3,
$$

which brings back stress anisotropy. It is the model of choice for corner and secondary flows.

## Rough walls (SA-rough)

The Aupoix–Spalart ("Boeing") equivalent sand-grain extension. The wall distance is offset by a roughness length, and the viscosity ratio gains a roughness term:

$$
d = y + d_0,\qquad d_0 = 0.03\,k_s,\qquad
\chi = \frac{\tilde\nu}{\nu} + c_{R1}\frac{k_s}{d},\qquad c_{R1} = 0.5,
$$

with $d$ in place of $y$ in $\tilde S$, in $r$, in the destruction term and in the point-implicit factor.

**Wall condition.** $(\partial\tilde\nu/\partial n)_w = \tilde\nu_w/d_0$: $\tilde\nu$ grows linearly with the displaced distance across the first cell, so

$$
\tilde\nu_w = \tilde\nu_c\,\frac{d_0}{y_1 + d_0},\qquad \tilde\mu_w = \rho_w\,\tilde\nu_w ,
$$

with $y_1$ the wall distance of the cell centre and $\rho_w$ the density of the wall state. The wall flux, the wall eddy viscosity and the ghost cells take the same $\tilde\nu_w$. A wall face with $k_s = 0$ takes the smooth value 0.

**$f_{v2}$** is evaluated from the molecular ratio,

$$
f_{v2} = 1 - \frac{\tilde\nu}{\nu + \tilde\nu\,f_{v1}(\chi)},
$$

the same as the smooth form on a smooth wall; with roughness the two differ, because $\chi$ carries the extra term while the numerator must not.

### Where $\chi$ is evaluated

$\chi$ depends on the local wall distance, so each place takes its own:

| Location | $\tilde\nu$ | $y$ |
|---|---|---|
| Cell centre | cell value | $y_n$ of the cell |
| Interior or block face | interface value | mean of the two cells |
| **Wall face** | **wall value $\tilde\mu_w$** | **0** |

On a wall face the roughness term is the constant $c_{R1}/0.03 \simeq 16.67$, regular for $k_s > 0$. With $k_s = 0$ the term is left out.

!!! note "The eddy viscosity does not vanish at a rough wall"
    On a smooth wall $\tilde\nu_w = 0$, so $\mu_t = 0$. On a rough wall the extension leaves $\tilde\nu_w \neq 0$, and the finite wall eddy viscosity is what produces the shift $\Delta U^+$ of the log law. Evaluating $\chi$ with the distance of the first cell instead of $y = 0$ would under-predict it, more as the wall cell grows.

Roughness exists for the SA family only. Its effect on heat transfer is corrected by `Prt-correction`: see [Viscosity and Conductivity](../thermo/transport.md#rough-walls-the-turbulent-prandtl-correction).

## SAcomp: not available

The Paciorri–Sabetta compressibility correction scales the production with the turbulent-stress ratio. Its implementation mixes units: the factor depends on whether lengths are in metres or millimetres, and at high strain it cuts the production by 78 % whatever the Mach number. Until it is checked against its source, `turbulence = SAcomp` stops at set-up: use `SA` or another model.

## References

1. P. R. Spalart, M. L. Shur, "On the sensitization of turbulence models to rotation and curvature," *Aerosp. Sci. Technol.* 1 (1997).
2. S. R. Allmaras, F. T. Johnson, P. R. Spalart, "Modifications and clarifications for the implementation of the Spalart–Allmaras turbulence model," ICCFD7-1902, 2012 (QCR2000, SA-rough).
3. NASA Langley Turbulence Modeling Resource, "The Spalart–Allmaras turbulence model," <https://tmbwg.github.io/turbmodels/spalart.html>.
