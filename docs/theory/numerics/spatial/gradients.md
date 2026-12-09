# Face Gradients

The viscous fluxes need the gradients of the velocity, of the temperature and of the turbulence variables at each face. ARES differences the **viscous variables** of the cells, computed once per stage after the ghost cells are filled: the velocity, the temperature $T(p, h)$ of the table and the turbulence variables per unit mass.

## The stencil

Each face takes a 10-point stencil:

- 2 points across the face, the two cells that share it: the normal difference;
- 8 points along it, four cells per tangential direction: each tangential difference is the mean of the central differences of the two cells.

With $D\phi = (D_a\phi, D_b\phi, D_c\phi)$ the difference across the face and the two tangential ones, the face gradient is

$$
\nabla\phi_f = M_f^{T} D\phi,
$$

with $M_f$ the face metric. `diffusive-metric` chooses it:

| `diffusive-metric` | Face metric | Property |
|---|---|---|
| `stencil` (default) | $M_f = (J_f^{T})^{-1}$, $J_f^{T} = [D_a\mathbf{x},\ D_b\mathbf{x},\ D_c\mathbf{x}]$ | Exact for a linear field on any mesh |
| `mean` | $M_f = \tfrac12(M_L + M_R)$ | Faster; biased on stretched meshes |

## Metric `stencil`

The columns of $J_f^{T}$ are the same differences of the cell centres that $D\phi$ takes of the field. For a linear field $\phi = \phi_0 + \mathbf{g}\cdot\mathbf{x}$ every difference is $D\phi = J_f\,\mathbf{g}$, so the face gradient is exactly $\mathbf{g}$, on skewed, stretched and non-smooth meshes and across folds at block faces. This is Vinokur's rule that "the two difference approximations must be the same" [1, p. 26], applied to the stencil of the viscous terms [1, Eq. (90)–(91)], as in the cross-derivative terms of CFL3D [7]. Its component along the centre-to-centre vector is the difference of the two cell values over their distance, as in the face-tangent and node-averaging schemes [2, 3]; on a 2-D mesh of parallelograms it is the diamond scheme with least-squares weights [4].

Exactness for linear fields does not certify accuracy on curved, highly stretched cells [5]. The tangential derivatives are taken at the mean of four cell centres, near but not in the plane of the face: on a wedge whose cells grow along $r$ by a ratio $q$, the axial viscous force of a stagnation-point flow converges at first order in the first rows next to the axis.

### Positions of the ghost cells

The ghost cells in the stencil take the position at which their value is right for a linear field:

| Face | Position of the ghost cell |
|---|---|
| Between blocks (`101`, `201`) | The centre of the cell across (plus the translation of a periodic pair) |
| Walls (`301`, `302`, `103`, `104`) and `400` | The position of the class of each quantity ([Ghost Cells](../boundaries/ghost-cells.md)): one metric per group of quantities |
| Zero-gradient (`0`, `404`–`406`) | The cell itself |
| Symmetry (`300`) | The mirror image of the cell (the cell itself on a face of zero area) |
| Wedge and sector (`200`) | The source cell turned by the angle, or translated by the period |
| Chimera (`102`) | $3\mathbf{x}_1 - 3\mathbf{x}_2 + \mathbf{x}_3$, an approximation (below) |

Behind a symmetry face, a periodic pair and a rotational periodic face, the gradient is exact for the linear fields that the condition allows ($\mathbf{g}\cdot\mathbf{n} = 0$ for a scalar at a symmetry plane, $\mathbf{u}(R\mathbf{x}) = R\mathbf{u}(\mathbf{x})$ across a turn, …). For a field that breaks the condition the error is proportional to the forbidden part; it stays on the faces next to the boundary and vanishes as the solution satisfies the condition.

### Degenerate faces

$M_f$ is computed once at set-up. Where a face or a cell is degenerate, the stencil differences can stop spanning the space: the run stops at set-up with the block, the cell and the face. A wall on faces of zero area, as on the axis of a 3-D polar mesh, stops too; give the axis the symmetry condition `300`, with which the polar line runs and the gradients next to it are exact for linear fields. With the axis nodes exactly at $r = 0$ the solution next to the axis is first order.

## Metric `mean`

In one dimension $M = 1/h$, so `mean` divides the difference across the face by the mean of $1/h$ instead of by the centre-to-centre distance. At a cell-size ratio $r$ it overstates the normal gradient, and the viscous and conductive fluxes, by

$$
\frac{(1+r)^2}{4r}:\qquad
+0.2\,\% \;(r=1.1),\quad +0.8\,\% \;(r=1.2),\quad +4.2\,\% \;(r=1.5),\quad +8.9\,\% \;(r=1.8).
$$

The bias does not decrease with refinement at a fixed ratio and stays in the converged solution. `mean` is adequate where neighbouring cells grow by about 1.2 or less; boundary-layer meshes often grow faster. The tangential derivatives carry the same factor where the mesh stretches along the face.

With `mean`, block faces take the inverse-mean metric $\bigl[\tfrac12(M_L^{-1} + M_R^{-1})\bigr]^{-1}$. Across a large jump in cell size at a block face (86:1 makes the gradient 22 times too steep), the explicit diffusion of the large cell can become unstable. Next to a symmetry plane that bounds a sector of a polar mesh, the viscous residual of `mean` does not converge.

## Wall faces

At a wall face (`301`, `302`) the gradient takes the difference between the cell and the wall value across the face [1, Eq. (153)]. With `stencil` it also takes the differences of the wall values along the wall, between neighbouring wall faces of the same block face and type, with the metric of the same differences of the positions. For a linear field whose wall values are its values at the face centres the wall gradient is then exact: the temperature of a `302` wall that varies along the wall, the velocity of a no-slip wall on cells of any shape. A face that keeps only the normal distance, as in [6] and OpenFOAM, has the error of `mean`.

With `mean`, and for quantities whose wall value is not known along the wall (the temperature of a `301` wall), the derivatives along the wall are zero: on a cell skewed by $\theta$ the normal gradient is wrong by $(\partial\phi_w/\partial s)\tan\theta$, which refinement does not reduce. The turbulence variables take no difference of their wall values along the wall, with either metric.

### Temperature of a heat-flux wall

The temperature of a `301` wall is estimated across the half cell with the metric of the wall gradient and the conductivity $k_l + k_t$:

$$
T_w = T_1 + \frac{q}{2(k_l + k_t)\,\nabla\xi\cdot\mathbf{n}},
$$

exact when adiabatic; the energy flux is the prescribed $q$ regardless. $k_t = \mu_t c_p/(\mathrm{Pr}_t + \Delta\mathrm{Pr}_t)$ is zero except with `SA-rough` on a wall with $k_s > 0$.

## Chimera faces

The ghost values of a chimera face (`102`) come from donor cells and weights computed by the tool that wrote `bc.txt`; the face metric assumes the linear ghost positions above, so where the tool builds its ghost cells otherwise the normal gradient is taken over a different distance.

The viscous flux of a chimera face is the mean of two fluxes, one with the tangential differences of the row of the cell, one with those of the row of the ghost cells. With a stress linear in the gradient this is the flux of the mean gradient, as on an interior face [1, Eq. (90)–(91)]. Beyond the edges of the block face the row of ghost cells is extrapolated linearly, so the difference there stays exact for a linear field. The ghost cells take the wall distance and the roughness of their receiver cell.

## References

1. M. Vinokur, "An analysis of finite-difference and finite-volume formulations of conservation laws," NASA CR-177416, 1986; *J. Comput. Phys.* 81 (1989).
2. B. Diskin, J. L. Thomas, E. J. Nielsen, H. Nishikawa, J. A. White, "Comparison of node-centered and cell-centered unstructured finite-volume discretizations: viscous fluxes," *AIAA J.* 48(7), 1326–1338, 2010, Sec. III.A.
3. H. Nishikawa, "Beyond interface gradient: a general principle for constructing diffusion schemes," AIAA Paper 2010-5093, App. C.
4. Y. Coudière, J.-P. Vila, P. Villedieu, "Convergence rate of a finite volume scheme for a two dimensional convection-diffusion problem," *ESAIM: M2AN* 33(3), 493–516, 1999.
5. D. J. Mavriplis, "Revisiting the least-squares procedure for gradient reconstruction on unstructured meshes," NASA/CR-2003-212683, p. 14.
6. H. Jasak, *Error analysis and estimation for the finite volume method with applications to fluid flows*, PhD thesis, Imperial College, 1996, Eq. (3.57)–(3.59).
7. S. L. Krist, R. T. Biedron, C. L. Rumsey, *CFL3D User's Manual (Version 5.0)*, NASA/TM-1998-208444, 1998 (cross-derivative terms of the viscous fluxes).
