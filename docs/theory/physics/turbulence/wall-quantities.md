# Walls, Gradients, Distance

What the turbulence models take from the walls: the ghost values of their variables, the gradients of their sources, and the wall distance.

## Wall ghost cells of the turbulence variables

Behind a viscous wall (`301`, `302`, and the walls `103`, `104` coupled to another solver) the ghost cell of each turbulence variable takes the value that puts the wall value on the face:

$$
Z_\text{ghost} = 2\,Z_\text{wall} - Z_\text{cell}, \qquad Z = \tilde\nu,\ k,\ \omega,\ R_{ij},
$$

for the specific variables $Z$ (the ghost value of $\rho Z$ is that times the density of the ghost cell). This is the rule of CFL3D: «the actual wall boundary conditions for the turbulence quantities (unlike the primitive variables) are applied at ghost cells» [1].

The ghost cells are filled once per stage, from the same wall state as the wall fluxes, with the other ghost values of the wall ([Ghost Cells](../../numerics/boundaries/ghost-cells.md)). The fluxes of the first interior faces and the source terms read the same values. The sources read them in the gradients of the wall cells: the $c_{b2}$ term of SA and its density term, $F_1$ and the cross-diffusion of SST, the cross-diffusion of Wilcox 2006. With $\tilde\nu = ay$ next to a wall the wall cell sees $\partial\tilde\nu/\partial y = a$; a ghost cell that copied the cell would give $a/2$.

The coupled walls `103` and `104`, whose viscous flux comes from the other solver, take the wall values of an adiabatic wall at the state of the cell, smooth or rough as the `ks` of their record.

## Cell gradients of the source terms

The sources take, in every cell, the central differences of the values along the three index directions, mapped to Cartesian components with a cell metric. With `diffusive-metric = stencil`, the metric is built from the same central differences of the cell centres,

$$
M_s = (J_c^{T})^{-1},\qquad J_c^{T}(:,d) = \tfrac12(\mathbf{x}_{c+e_d} - \mathbf{x}_{c-e_d}),
$$

so the gradient of a linear field is exact on stretched, skewed and non-smooth cells. On a mesh of equal parallelograms this is the reference gradient of [2] (Eq. 1), second order on smooth structured meshes. In a wall cell, for a field that is not linear, the reflected ghost value makes it first order, as the Green–Gauss gradient is in the boundary cells of [2] (Eq. 13).

The ghost cells sit where their value is right: at the positions of the face metric ([Face Gradients](../../numerics/spatial/gradients.md)); behind a wall at the position of each class of quantity; behind a zero-gradient face, at the cell itself (a one-sided difference). The metrics are computed once at set-up.

With `diffusive-metric = mean` the metric is that of the cell: next to a jump of cell size $r$ the central difference is then wrong by $(r-1)/4$, and next to a zero-gradient face the normal component is half the one-sided difference.

## Wall distance

The distance $y$ of the models (SA, the blending functions of SST, the wall value of $\omega$) is the **minimum distance from the cell centre to the wall surface**, as the NASA TMR requires [3]. It is not the distance to the nearest wall node or face centre, which differs wherever the grid lines are not normal to the wall. Next to a convex corner or at the end of a wall it is the distance to the corner or the end.

### Why not the nearest face centre

With grid lines at an angle $\theta$ to the wall normal, the centre of the first cell at height $d_1$ lies $d_1\tan\theta$ along the wall from the centre of its wall face, at a distance $d_1/\cos\theta$. The relative error, $1/\cos\theta - 1$, does not fall with refinement:

| $\theta$ | 10° | 20° | 30° | 45° |
|---|---|---|---|---|
| Error of the distance | 1.5 % | 6.4 % | 15.5 % | 41 % |
| Factor on the SA destruction ($\cos^2\theta$) | 0.97 | 0.88 | 0.75 | 0.50 |

It also enters the arguments of $F_1$ and $F_2$ and the wall value of $\omega$. That distance is exact only on meshes orthogonal to the wall.

`wall-distance = face-centre` restores the distance of versions before 1.1, to compare with their runs only: on a mesh skewed by 45° it is about 1.7 times the exact distance across the boundary layer, and a solution converged with it is not a steady state with the exact distance.

### How it is computed

- Each wall face is the bilinear surface through its four nodes, the face of the cells ([Mesh Geometry](../../numerics/spatial/geometry.md#cell-volume)). The distance is its minimum over the face, exact to the rounding of the size of the face. A plane face (every face of a 2-D mesh) uses the four triangles between its centre and its sides; a twisted face uses a certified minimum, since the triangles would be wrong by up to $(|\mathbf T|/16)/y$, $\mathbf T$ the twist of the face.
- On a 2-D axisymmetric wedge the distance is measured in the meridional plane $(x, r)$, to the wall curve: the distance to the surface of revolution, independent of the wedge angle. A wall on the faces of the wedge (faces 5–6) stops the run.
- Across periodic boundaries the wall goes on: the distance is the minimum over the periodic images of the wall too. The images are the integer combinations of the translations of the periodic pairs and, on a 3-D mesh with sectors, the turns by multiples of the sector angle, up to half a turn either way. Translations that differ by at most $10^{-2}$ of the thinnest cell across the periodic boundaries are the same; translations that do not form a lattice stop the run. Only the images that can hold the nearest wall are searched.
- With SA-rough each cell takes the roughness $k_s$ of the face that gives the minimum distance.
- The result does not depend on the number of threads or ranks.

## References

1. S. L. Krist, R. T. Biedron, C. L. Rumsey, *CFL3D User's Manual (Version 5.0)*, NASA/TM-1998-208444, 1998, appendix H, eq. H-186.
2. A. Syrakos, S. Varchanis, Y. Dimakopoulos, A. Goulas, J. Tsamopoulos, "A critical analysis of some popular methods for the discretisation of the gradient operator in finite volume methods," *Phys. Fluids* 29, 127103, 2017, doi:10.1063/1.4997682.
3. NASA Langley Turbulence Modeling Resource, "The Spalart–Allmaras turbulence model," <https://tmbwg.github.io/turbmodels/spalart.html>: minimum distance to the wall.
