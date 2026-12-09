# The case directory

An ARES case is one directory. This page shows what goes in it, where each file comes from, and how ARES decides what kind of mesh you gave it.

All configuration comes from two places:

- `input.ini`, the INI file that defines the simulation. It holds the **ARES** sections (`[ARES-*]`) and the **ATLAS** pre-processing sections (`[GPB-*]`, `[ICB-*]`, `[BCB-*]`).
- `INPUT/`, a directory with the supporting data: the fluid tables, the initial condition and the boundary conditions.

!!! tip
    The files in `INPUT/` are normally built by **ATLAS**. ATLAS is not required to run ARES: the files can be written by hand or by your own scripts, as long as they follow the formats of the [Reference](reference/registry.md) pages.

## The workflow

A typical run has four steps:

1. **Setup**: the mesh, and the `[GPB-*]`, `[ICB-*]` and `[BCB-*]` blocks of `input.ini`.
2. **Preprocess**: ATLAS writes the fluid tables, the initial condition and the boundary conditions.
3. **Solve**: ARES advances the solution in time with an explicit scheme. See [Run a case](run-a-case.md).
4. **Postprocess**: ARES writes solution fields, wall data, probes and the residual history to `OUTPUT/`. See [Output and probes](configure/output.md).

## Layout

```text
my_case/
├── input.ini                 ← case configuration (ARES and ATLAS sections)
├── ARES.sh                   ← convenience run script
├── INPUT/
│   ├── phase.txt             ← fluid table descriptor
│   ├── thermo.dat            ← thermodynamic table on a (p, h) grid
│   ├── transport.dat         ← viscosity and conductivity (needed for Euler runs too)
│   ├── ic.*                  ← initial condition: mesh + flow field
│   ├── bc.txt                ← boundary condition of every block face
│   └── decomposition.map     ← block-to-rank assignment, read when decomposition-map names it
└── OUTPUT/                   ← created at runtime
    ├── field.*               ← solution fields (when sol-overwrite = true)
    ├── field1.*, field2.*    ← numbered snapshots (when sol-overwrite = false)
    ├── wall.*                ← wall quantities (viscous cases only)
    ├── diagnostic.*          ← last-stage increments and local time step (steady runs only)
    ├── residual-history.dat  ← residual norm vs. iteration
    └── <probe>.txt           ← time history at a probe
```

| Where | What | Page |
|---|---|---|
| `input.ini` | Models and numerical settings | [Configure](configure/index.md) |
| `INPUT/phase.txt`, `thermo.dat`, `transport.dat` | The fluid | [Real-fluid tables](phase.md) |
| `INPUT/ic.*` | Mesh coordinates and starting flow field | [Initial conditions](initial-conditions.md) |
| `INPUT/bc.txt` | Boundary condition of every block face | [Boundary conditions](boundary-conditions.md) |

ATLAS writes its files into `fromATLAStoSolver/`, never into `INPUT/`. `./ARES.sh solve` copies into `INPUT/` the files written there since the last copy, without the prefix of the phase (`MDM-thermo.dat` becomes `thermo.dat`). So `ATLAS GPB ICB BCB` followed by `./ARES.sh solve` prepares and runs a case.

!!! warning "No separate mesh file"
    ARES reads the grid from the initial-condition file: the `x`, `y`, `z` node coordinates of every block.

## Mesh type

ARES takes the type of the mesh from the nodes of every block, and prints it in the set-up summary as `Mesh type`.

| Mesh | How ARES recognises it |
|---|---|
| 3-D | a block has more than one cell in $k$ |
| 2-D | otherwise, a block has more than one cell in $j$ |
| 1-D | one cell in $j$ and in $k$ |
| 2-D axisymmetric wedge | in every block, the $k = 1$ node plane is the $k = 0$ plane turned about the $x$ axis by the same angle |
| 3-D sector | type `200` on faces 5 and 6, and the last $k$ node plane is the first one turned about $x$ (or translated) |

A 2-D mesh with plane blocks and wedge blocks together stops the run.

The test uses a tolerance of 1 % of the move of the nodes per cell in $k$. In practice:

- Write the coordinates with enough digits. In a wedge symmetric about $z = 0$, four significant digits are enough at any angle; three are not.
- A block that is close to both a turn and a translation, but matches neither to 1 %, stops the run. Write more digits, or make its $k$ planes parallel for a plane mesh.
- So does a 2-D block whose $k$ planes touch, cross, or are scaled radially about the axis.

The same 1 % rule decides the periodic images of the wall in the [wall distance](../theory/physics/turbulence/wall-quantities.md#wall-distance). The cells themselves are checked at set-up too ([Mesh geometry](../theory/numerics/spatial/geometry.md#checks-of-the-cells-at-set-up)).
