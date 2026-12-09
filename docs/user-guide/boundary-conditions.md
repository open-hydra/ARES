# Boundary conditions

You assign a boundary type to every block face with `[BCB-*]` blocks in `input.ini`. ATLAS BCB compiles them into `INPUT/bc.txt`, one record per boundary cell, which ARES reads. The record format and the numeric codes are in the [Reference](reference/boundary-conditions.md); you rarely need them except to read or hand-edit `bc.txt`.

## The `[BCB]` block

Each block maps its six faces to sections that you name:

```ini
[BCB-Block1]
phase = air        ; optional: restricts these faces to a named phase
face1 = inflow
face2 = outflow
face3 = symmetry
face4 = wall
face5 = none       ; degenerate in 2-D
face6 = none

[inflow]
type = inlet
g    = 80.6478     ; mass flux [kg/(m² s)]
T    = 300.0       ; static temperature [K]

[outflow]
type = outlet
p    = 1.0e5       ; back pressure [Pa]

[symmetry]
type = symmetry

[wall]
type = wall
q    = 0.0         ; heat flux [W/m²] (0 = adiabatic)
```

The right-hand side of `faceN =` is a section of your choice. Its `type` key selects the condition; the other keys give its data.

### Face numbering

For a block of $n_i \times n_j \times n_k$ cells:

| Face | Location | Varying indices |
|:----:|----------|-----------------|
| 1 | $i = 1$ | $j, k$ |
| 2 | $i = n_i$ | $j, k$ |
| 3 | $j = 1$ | $i, k$ |
| 4 | $j = n_j$ | $i, k$ |
| 5 | $k = 1$ | $i, j$ |
| 6 | $k = n_k$ | $i, j$ |

In 2-D ($n_k = 1$) faces 5 and 6 are degenerate: give them `null` or `symmetry` for a plane case, `axisymmetric` for a wedge. See [Geometric boundaries](boundaries/geometric.md#directions-with-one-cell).

## Boundary types

| `type` | Family | Meaning | Data keys | Page |
|--------|--------|---------|-----------|------|
| `symmetry` | geometric | Symmetry plane, inviscid slip wall | — | [Geometric](boundaries/geometric.md) |
| `axisymmetric` | geometric | $k$ faces of a wedge or sector | — | [Geometric](boundaries/geometric.md#wedge-and-sector) |
| `extrapolation` | geometric | Zeroth-order extrapolation (supersonic outflow, far field) | — | [Geometric](boundaries/geometric.md#extrapolation) |
| `null` | geometric | No flux through the face | — | [Geometric](boundaries/geometric.md#directions-with-one-cell) |
| `connection` | connectivity | Face shared by two blocks (normally found by ATLAS) | — | [Geometric](boundaries/geometric.md#connections-and-periodic-pairs) |
| `periodic` | connectivity | Periodic face pair | `blocks`, `faces` | [Geometric](boundaries/geometric.md#connections-and-periodic-pairs) |
| `wall` | wall | No-slip wall, adiabatic, heat flux or isothermal | `q` or `T`, `ks`, `eps` | [Viscous walls](boundaries/viscous-walls.md) |
| `inlet` | flow | Mass-flux or supersonic inflow | see its page | [Inlets & outlets](boundaries/inlets-outlets.md) |
| `outlet` | flow | Back pressure | `p`, `rf` | [Inlets & outlets](boundaries/inlets-outlets.md#outlet) |
| `manifold` | flow | Faces joined by a lumped plenum | see its page | [Manifold](boundaries/manifold.md) |

## Splitting a face into patches

One face can carry several conditions, split by coordinate or index range:

```ini
[plate]
direction = x          ; x, y, z, r, t, i, j, k
patch1    = symmetry   ; section applied on range1
range1    = -2. 0.     ; x in [-2, 0]: symmetry upstream of the leading edge
patch2    = adiabatic  ; section applied on range2
range2    = 0. 2.      ; x in [0, 2]: the plate

[adiabatic]
type = wall
q    = 0.0
```

This is the usual set-up of a flat plate.

## Data that varies along a face

Each boundary cell has its own record in `bc.txt`, so a value can vary along the face. Give a scalar key its `<key>-file` variant, a two-column table `coordinate value`, together with a `direction`:

```ini
[wall]
type      = wall
direction = x            ; the table is read along x
q-file    = wall_q.dat   ; heat flux q(x)
; T-file  = wall_T.dat   ; ... or a wall temperature T(x)
```

The same works for `ks-file`, `g-file`, `alpha-file` and the other scalars. `direction` takes `x, y, z, r, t`; with two directions the table is a 2-D field, interpolated bilinearly. For an index direction (`i, j, k`), add `file-direction` to name the axis the file is tabulated against.

## Multigrid

A multigrid run needs one boundary table per grid level. ATLAS writes the coarse-level tables next to the finest one. See [Multigrid](advanced/multigrid.md).
