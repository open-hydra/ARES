# Spatial Discretization

ARES uses a cell-centred finite-volume method on structured multi-block grids of hexahedra.

## Finite-volume framework

The integral conservation law over a cell $\Omega_i$ is

$$
\frac{\mathrm{d}}{\mathrm{d}t}\int_{\Omega_i}\!\mathbf{U}\,\mathrm{d}V
+ \oint_{\partial\Omega_i}\!\mathbf{F}^{c}\!\cdot\!\hat{\mathbf{n}}\,\mathrm{d}A
= \oint_{\partial\Omega_i}\!\mathbf{F}^{v}\!\cdot\!\hat{\mathbf{n}}\,\mathrm{d}A
+ \int_{\Omega_i}\!\mathbf{S}\,\mathrm{d}V .
$$

With midpoint quadrature it gives the semi-discrete update

$$
\frac{\mathrm{d}\mathbf{U}_i}{\mathrm{d}t}
= -\frac{1}{V_i}\sum_{f}\bigl(\mathbf{F}^{c}_f - \mathbf{F}^{v}_f\bigr)\,A_f
+ \mathbf{S}_i,
$$

summed over the six faces of the cell. At each face:

- **Convective flux**: the left and right primitive states are reconstructed, then a [Riemann solver](../riemann/index.md) returns the flux.
- **Viscous flux**: the velocity, temperature and turbulence gradients are computed at the face and mapped to Cartesian components with a face metric ([Face Gradients](gradients.md)).

## Pages

| Topic | Page |
|---|---|
| Cell volumes, face areas, the checks of the cells at set-up | [Mesh Geometry](geometry.md) |
| Second-order reconstruction | [MUSCL Reconstruction](muscl.md) |
| The slope limiters | [Flux Limiters](limiters.md) |
| Gradients of the viscous fluxes | [Face Gradients](gradients.md) |
| The axisymmetric wedge and the 3-D sector | [Wedge and Sector](wedge.md) |

## References

1. B. van Leer, "Towards the ultimate conservative difference scheme. V," *J. Comput. Phys.* 32 (1979).
2. M. Vinokur, "An analysis of finite-difference and finite-volume formulations of conservation laws," NASA CR-177416, 1986; *J. Comput. Phys.* 81 (1989).
