# Geometric boundaries

Symmetry planes, axisymmetric wedges, extrapolation, block connections and periodic pairs. These carry no flow data, only `type`:

```ini
[symmetry]
type = symmetry      ; symmetry plane / inviscid slip wall

[wedge]
type = axisymmetric  ; the k faces (5, 6) of a wedge; the axis takes symmetry

[farfield]
type = extrapolation ; supersonic outflow / far field

[link]
type = connection    ; face shared by two blocks (normally found by ATLAS)
```

## Symmetry

`symmetry` (code `300`) mirrors the cell across the face: no flux of mass or energy, no shear. A `wall` section with no data is the same condition.

## Directions with one cell

In a 2-D case ($n_k = 1$) faces 5 and 6 are degenerate. Give them:

- `null` (code `0`): no flux through the face, ghost cells at the value of the cell. ATLAS BCB writes it for faces 3 to 6 of a 2-D plane mesh when the input does not name them.
- `symmetry` (`300`).
- `axisymmetric` (`200`) for a wedge.

With symmetry on all the $k$ faces of a plane case, ARES sets $w = 0$ and does not integrate the $z$ momentum. Two mirror planes one cell apart would otherwise give $w$ a fast mode, $dw/dt = -2aw/\Delta z$, that the explicit step cannot follow, and round-off in $w$ would grow until the run fails. In 1-D the same holds for $v$ with symmetry on all the $j$ faces.

!!! warning "Faces that are not planes normal to the axis"
    ARES drops the velocity across only when every such face is a plane normal to that axis. Otherwise (a layer between parallel planes inclined to $z$, a 1-D channel whose section varies) it integrates the velocity across, with a warning, and the fast mode limits the time step: a layer thinner than about `cfl`·Δx (Heun) or 0.8 `cfl`·Δx (RK3) makes the run fail.

    Give both faces of a thin direction the same type. Symmetry on one face and extrapolation on the other keeps half the mode, and cells thinner than about `cfl`·Δx/2 (Heun) or 0.4 `cfl`·Δx (RK3) fail.

## Wedge and sector

Type `axisymmetric` (code `200`) on faces 5 and 6 closes a mesh that turns about the $x$ axis.

- **One cell in $k$**: a 2-D axisymmetric wedge. The two faces lie at $\theta = \mp\delta/2$, and the ghost cell across each is the cell turned by $\mp\delta$. Keep the wedge thin: the azimuthal derivatives carry an error of order $\delta^2$.
- **Several cells in $k$**: a 3-D sector. Faces 5 and 6 form one interior face of the whole annulus, with its inviscid and viscous fluxes.

The rules:

- Type `200` joins the two $k$ faces of **one block**, so a block closed by it holds the whole wedge or sector in $k$. Cut a sector along $i$ or $j$, never along $k$; join the blocks of a ring with connections, not with `200`.
- Where the mesh reaches the axis, the axis lies on one of faces 1 to 4 and takes `symmetry`.
- Put the axis nodes at a small radius, $10^{-6}$ of the radial size of the first cell, turned with the other nodes of their $k$ plane. A viscous run whose axis faces have zero area stops at set-up.
- SSG/LRR on a 3-D sector stops at set-up: the Reynolds stresses are copied across the face, not turned.

The theory is in [Wedge and Sector](../../theory/numerics/spatial/wedge.md).

## Extrapolation

`extrapolation` (code `400`) takes the flux of the state of the boundary cell, whatever the direction of the gas. Where the gas moves into the domain, it enters with the state of that cell. So a `400` face keeps a uniform inflow going by itself: right for the inlet of a truncated domain whose outside state is that of its boundary cells, wrong for a free boundary through which the flow draws gas in. Where the outside state is known, use an [inlet](inlets-outlets.md).

The run reports where gas enters through `400` faces: see [Diagnostics](../diagnostics.md#inflow-through-extrapolation-faces).

## Connections and periodic pairs

`connection` faces are found by ATLAS from the mesh topology, so you rarely name them. A periodic pair carries its partner:

```ini
[periodic]
type   = periodic
blocks = 1 1         ; source / destination block
faces  = 3 4         ; source / destination face
```

A face shared by two blocks has one flux, computed once and given to both cells with opposite signs: it conserves mass, momentum and energy exactly, on any number of MPI ranks.

!!! warning "Requirements checked at set-up"
    - The two records of a connection must point at each other.
    - The block across must have at least two cells across the face, at every multigrid level. Blocks one cell thick across a connection are not supported.
