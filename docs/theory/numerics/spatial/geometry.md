# Mesh Geometry

## Cell volume

A cell is the image of the unit cube by the trilinear map $\mathbf{x}(\xi,\eta,\zeta)$ of its eight nodes. Each face is the bilinear (doubly ruled) surface through its four nodes, the same for the two cells that share it. Its area vector, the one the fluxes take, is half the cross product of its diagonals [1, pp. 15–16].

The volume of the cell is the integral of the Jacobian of the map,

$$
V = \int_0^1\!\!\int_0^1\!\!\int_0^1 \det J\,\mathrm{d}\xi\,\mathrm{d}\eta\,\mathrm{d}\zeta
  = \frac{1}{6}\sum_{d=1}^{3}\bar{\mathbf{e}}_d\cdot\left(\mathbf{S}_d^{-}+\mathbf{S}_d^{+}\right),
$$

with $\bar{\mathbf{e}}_d$ the mean of the four edges of the cell along index $d$ and $\mathbf{S}_d^{\mp}$ the area vectors of the two faces across it. It is also $\frac13\sum_f\bar{\mathbf{x}}_f\cdot\mathbf{S}_f$ over the six outward faces, $\bar{\mathbf{x}}_f$ the mean of the nodes of the face: the divergence theorem for $\nabla\cdot\mathbf{x} = 3$.

Consequences:

- the discrete divergence of a field that grows as $\mathbf{x}$ is exact on every cell;
- since neighbours share their faces, the cell volumes sum to the volume enclosed by the boundary, with no overlap and no gap [1, p. 16];
- on cells with plane faces (2-D meshes, the wedge) it is the volume of the polyhedron.

A sum of tetrahedra, each face cut along a diagonal, would be right only for plane faces: two cells sharing a twisted face cut it along different diagonals, and each volume misses or counts twice $\mathbf{T}\cdot\mathbf{S}_f/12$, with $\mathbf{T} = \mathbf{x}_1 - \mathbf{x}_2 + \mathbf{x}_3 - \mathbf{x}_4$ the twist of the face.

The volume is computed from differences of the nodes, so its rounding is that of the size of the cell, not of its coordinates.

## Checks of the cells at set-up

Each of these stops the run at set-up with the block and the cell:

- **Degenerate cell**: a determinant zero to $10^{-12}$ of the product of the edge lengths.
- **Folded or inverted corner**: at each corner the Jacobian $J = \mathbf{e}_i\cdot(\mathbf{e}_j\times\mathbf{e}_k)$ of the three edges from it must have the sign of the block (that of its first cell) and exceed $10^{-12}\,|\mathbf{e}_i||\mathbf{e}_j||\mathbf{e}_k|$. A corner with an edge of zero length (nodes on an axis) is not checked.
- **Cell turned over inside** (3-D): a volume whose sign differs from that of the determinant at the centre.

On a plane 2-D mesh and on the wedge the Jacobian is affine in $(\xi, \eta)$, so the corners decide its sign in the whole cell; in 3-D the corners are a necessary condition only, which the volume test completes.

The checks run on every multigrid level too. Behind a face of zero area (an axis), the ghost cells are the reflection of the first cell and are not checked. The first layer of ghost cells behind a chimera face is checked (below). With MPI every rank stops together, with exit code 1.

## Metrics

Each cell stores its metric $M = A^{-T}$, where the rows of $A$ are the edge vectors $\partial\mathbf{x}/\partial\xi$, $\partial\mathbf{x}/\partial\eta$, $\partial\mathbf{x}/\partial\zeta$, each the mean of the four edges of the cell along that index. The edge lengths are the spacings $\Delta l$ of the MUSCL reconstruction. Row $d$ of $M$ is $\nabla\xi_d$, whose modulus is the inverse of the width of the cell across its faces of direction $d$.

### Metrics of the ghost cells

The ghost cells behind a boundary face take their metric from nodes extrapolated linearly along the index lines, $\mathbf{N}_{-g} = 2\mathbf{N}_{-g+1} - \mathbf{N}_{-g+2}$ (across a block face: the cell across; symmetry: the mirror image; the wedge: the turned cell; a direction of one cell: a copy).

- Both ghost layers keep the edge across the face of the first cell, so their size across the face never vanishes nor turns over, however stretched the mesh.
- The first is centred at $2\mathbf{x}_f - \mathbf{x}_1$, the position of the ghost values that put a wall value on the face.
- Their edges along the face are extrapolated too, and can turn a layer over where the index lines spread fast away from the face (on a plane 2-D mesh, when they grow 3 times or more in one cell).

Behind a chimera face the first layer enters the viscous flux, so it must keep the sign and, to $10^{-12}$, the size of the determinant of the first cell, or the set-up stops. Behind the other faces only the length across the face is read (in the MUSCL reconstruction), and only a layer of zero size stops the run.

## References

1. M. Vinokur, "An analysis of finite-difference and finite-volume formulations of conservation laws," NASA CR-177416, 1986: pp. 15–16, Eq. (60a); p. 16.
