# Boundaries

A boundary face takes its flux from the boundary type: a prescribed state (inlets, outlets), a mirror (symmetry), a turned copy (wedge, sector), or the state across a face shared by two blocks. The types and their data are in the [User Guide](../../../user-guide/boundary-conditions.md).

Two layers of **ghost cells** behind each boundary face give the reconstruction and the viscous stencil their values beyond the face.

| Topic | Page |
|---|---|
| Ghost cells of walls and extrapolation faces: the rules, their properties, their limits | [Ghost Cells](ghost-cells.md) |
| Faces shared by two blocks: one flux, conservation across ranks | [Faces Between Blocks](block-faces.md) |
| The rotational periodicity of a wedge or sector | [Wedge and Sector](../spatial/wedge.md) |

## Inlets and outlets

- The **mass-flux inlet** (`404`) builds its face state from the prescribed mass flux and static temperature, with the pressure of the boundary cell.
- The **supersonic inlet** (`405`) imposes Mach number, temperature and pressure, relaxed toward the cell with `rf`.
- The **outlet** (`406`) solves the HLLC Riemann problem between the reconstructed cell state and the cell state at the back pressure.

An inlet whose boundary cell has the gas moving outward, or at rest, and an outlet whose cell has the gas moving inward, act as slip walls for that evaluation.
