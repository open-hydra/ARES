# Initial-condition file format

ATLAS ICB writes the initial-condition file that ARES loads, `INPUT/ic.*`. It holds the **node coordinates** and the **cell-centred flow variables** of every block: ARES reads no other mesh file. How to describe the field in `input.ini` is in [Initial conditions](../initial-conditions.md).

## Formats

`ic-format` in `[ARES-IO]` must match the file:

| `ic-format` | File | Notes |
|---|---|---|
| `tecplot ascii` (default) | `INPUT/ic.tec` | Human-readable |
| `tecplot binary` | `INPUT/ic.szplt` | Compact; needs a build with TecIO |
| `vtk ascii`, `vtk raw` | `INPUT/ic.vtm` with its `.vts` block files | Block files listed relative to the `.vtm`; also read from `INPUT/vtk/` |

The variables and the zones are the same in every format, and the solution files use the same layout: a solution of ARES (for VTK, `field.vtm` with its `vtk/` folder) starts a new run when copied into `INPUT/` as `ic.*`.

## Variables

ARES uses a real-fluid primitive set built on pressure and enthalpy, **not** density:

| Variable | Symbol | Location | Units |
|----------|:------:|----------|-------|
| `x y z` | node coordinates | nodes | m |
| `p` | static pressure | cell centres | Pa |
| `u v w` | velocity | cell centres | m/s |
| `h` | specific static enthalpy | cell centres | J/kg |

A Tecplot ASCII header:

```text
 VARIABLES = "x" "y" "z" "p" "u" "v" "w" "h"
 ZONE T = B1-RF, I=129, J=65, K=2, DATAPACKING=BLOCK,
      VARLOCATION=([1-3]=NODAL,[4-8]=CELLCENTERED), SOLUTIONTIME=...
```

From $p$ and $h$ ARES takes the rest of the state (temperature, density, speed of sound) from the fluid table, with no inversion: the pair maps directly onto the $(p, h)$ grid.

Every value must be finite, and every cell inside the table: otherwise the set-up stops and names the cell.

## Turbulence variables

With a turbulence model the file also carries the transported variables, density-weighted:

| Model | Variables |
|---|---|
| Spalart–Allmaras (all variants) | `rhoNuTilde` = $\rho\tilde\nu$ |
| SST, Wilcox 2006 | `rhoK` = $\rho k$, `rhoOmega` = $\rho\omega$ |
| SSG/LRR | `ru'u' rv'v' rw'w' ru'v' ru'w' rv'w'` = $\rho R_{ij}$, `rhoOmega` |

These are the names that ATLAS ICB writes and that ARES writes back in its solutions, so an initial condition, a restart and a solution are interchangeable. A file whose turbulence variables carry other names is refused at start-up, which stops a specific field being read as a density-weighted one. The names of older files (`mi_t`, `mi_tilde`, `kappa` with `omega`) are still accepted.
