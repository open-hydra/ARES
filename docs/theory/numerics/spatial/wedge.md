# Wedge and Sector

Type `200` on the $k$ faces closes a mesh that turns about the $x$ axis: an axisymmetric **wedge** (one cell in $k$) or a 3-D **sector** (several). The flow beyond face 5 is the flow next to face 6 turned back by the angle $\delta$, and the flow beyond face 6 the flow next to face 5 turned forward.

With $g = +1$ on face 5 and $g = -1$ on face 6, the ghost cell takes the state of its source cell (on a wedge the cell itself, on a sector the cell next to the opposite face) with the velocity turned about $x$ by $\varphi = -g\,\delta$:

$$
v_g = v\cos\delta + g\,w\sin\delta, \qquad
w_g = -g\,v\sin\delta + w\cos\delta .
$$

$u$ and the scalars are copied. The angle and the type of the mesh come from the nodes ([The case directory](../../../user-guide/case-directory.md#mesh-type)).

## Axisymmetric wedge

A 2-D axisymmetric case is a wedge of the 3-D mesh: one cell in $k$, its two faces in the meridional planes $\theta = \mp\delta/2$. ARES integrates the 3-D equations on the wedge: there are **no axisymmetric source terms**. Every face flux follows from the state of the cell:

- **inviscid**: the pressure and the momentum of the cell state turned to the face. In the radial momentum the two faces give the $+p/r$ and the centrifugal terms of the axisymmetric equations;
- **viscous**: the flux of a face between the cell and its turned image, with the stencil of an interior face. Without swirl the traction of each face is the normal stress

$$
\tau_{\theta\theta} = 2\mu\,\frac{u_r}{r} + \lambda\,\nabla\!\cdot\mathbf{u},
\qquad \lambda = -\tfrac23\,\mu ,
$$

and the two faces together give the $-\tau_{\theta\theta}/r$ of the radial momentum [1, 2]; with swirl they also carry $\tau_{r\theta}$ and $\tau_{x\theta}$.

On a plane 2-D mesh, type `200` makes the image the cell itself, and the fluxes of the two faces cancel.

### Accuracy

- The azimuthal derivatives divide by the $k$ edge of the cell, a chord: a relative error of order $\delta^2$ that the mesh does not reduce ($2.5\times10^{-5}$ of the hoop stress for $\delta = 1°$). **Keep the wedge thin.**
- ARES places each value at the cell centre, the mean of the eight nodes, while the mean of a linear field over a cell is its value at the centroid [3]. Next to the axis the two differ (two thirds against one half of the height of the first cell), so in the first rows the radial gradient and the hoop term $u_r/r$ carry errors (1/9 and 1/3 in the first row) that refinement does not remove. In a 1-D model of the viscous radial momentum, the error then falls at first order in the first row and at second order in its volume-weighted mean.
- Next to the axis the hoop stress stiffens the explicit step; the local time step includes it ([Time-Step Limits](../time/time-step.md)).

### The axis

Put the axis nodes at a small radius, $10^{-6}$ of the radial size of the first cell, turned with the other nodes of their $k$ plane. A viscous run whose axis faces have zero area (axis nodes exactly at $r = 0$, or coinciding on the two $k$ planes) stops at set-up, with either metric: such faces have no normal, and the axis is not treated as a boundary of its own.

## 3-D sector

With more than one cell in $k$, faces 5 and 6 form one interior face of the whole annulus, computed once for the inviscid and the viscous flux. Beyond face 6 lies the cell next to face 5 turned forward by the sector angle, a turn $R$ about $x$: its metric is that of its cell turned, $MR^{\mathsf T}$. The cell next to face 6 takes the flux, the cell next to face 5 the same flux with its momentum turned back, $R^{\mathsf T}F$. Mass, energy, the turbulence variables, axial momentum and angular momentum about $x$ are conserved. A translated sector (faces 5 and 6 parallel) is the same with $R = I$.

With `diffusive-metric = stencil` the viscous face is exact for the linear fields the periodicity allows, $\mathbf{u}(R\mathbf{x}) = R\,\mathbf{u}(\mathbf{x})$. With `mean`, where the cells grow along the face by a ratio $q$, the tangential derivatives carry a relative error $(q-1)^2/(4q)$, and next to an axis with symmetry $(q-1)/4$, which refinement at a fixed ratio does not reduce.

## References

1. R. Vandenhoeck, A. Lani, "Implicit high-order flux reconstruction solver for high-speed compressible flows," arXiv:1811.08666, 2018, Appendix A.2.
2. N. N. Gibbons, K. A. Damm, P. A. Jacobs, R. J. Gollan, "Eilmer: an open-source multi-physics hypersonic flow solver," *Comput. Phys. Commun.* 282, 108551, 2023.
3. H. Jasak, *Error analysis and estimation for the finite volume method with applications to fluid flows*, PhD thesis, Imperial College, 1996, Eq. (3.1), (3.12).
