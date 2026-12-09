# Output and probes

`[ARES-IO]` decides what ARES writes and when; `[ARES-Probes]` adds point histories. Everything goes to `OUTPUT/`.

| File | Content |
|------|---------|
| `field.*` | Solution fields |
| `field1.*`, `field2.*`, … | Numbered snapshots, with `sol-overwrite = false` |
| `wall.*` | Wall quantities, viscous cases only |
| `diagnostic.*` | Steady runs: the last-stage increments of each variable and the local time step `dt` |
| `residual-history.dat` | Residual norms, iteration by iteration |
| `<probe>.txt` | Time history at a probe |

## Formats

`sol-format` (solution) and `ic-format` (initial condition) take the same values:

| Value | Format |
|-------|--------|
| `tecplot ascii` | Tecplot ASCII (`.tec`), default |
| `tecplot binary` | Tecplot binary (`.szplt`), needs a build with TecIO |
| `vtk ascii` | VTK ASCII (`.vts`) |
| `vtk raw` | VTK multi-block (`.vtm`) with its `.vts` block files in `OUTPUT/vtk/`, raw binary data |

ASCII is portable and slow, binary the opposite. A binary Tecplot format in a build without TecIO stops the set-up.

## When ARES writes

| Key | Default | Meaning |
|---|---|---|
| `sol-diter` | never | Solution every N iterations |
| `sol-dtime` | never | Solution every Δt of physical time |
| `sol-overwrite` | `true` | `false` writes numbered snapshots instead of overwriting `field.*` |
| `res-diter` | 1 | Residual history every N iterations |
| `shell-diter` | 1 | Console line every N iterations |
| `timer-diter` | 0 (off) | Wall-clock timing report every N iterations |

By default a run writes the solution only at the end. To see *where* a run went wrong, set `sol-overwrite = false` and an interval: without it the only surviving field is the corrupted one.

A write that fails (disk full, quota, permission) prints a warning and the run goes on.

## Variables

ARES always writes the primitive variables $p, u, v, w, h$, the turbulence variables, then $T$, $\rho$ and the speed of sound `sound`. `sol-variables` adds groups:

| Group | Adds |
|---|---|
| `thermo` (default) | $c_p$; with preconditioning, the reference velocity `Ur` |
| `transport` | Laminar viscosity `mil`, conductivity `kl`; with a turbulence model, the eddy viscosity `mut` |

`wall-variables` chooses the wall groups, `mech` and `thermal` (both by default): see [Wall output](../boundaries/viscous-walls.md#wall-output).

The turbulence variables are written density-weighted, with the names of the initial condition (`rhoNuTilde`, `rhoK`, `rhoOmega`, `ru'u'`, …), so a solution file can serve as an initial condition.

## Multigrid output

With `levels > 1` the files above belong to the finest level. While a coarse level $N$ runs, each solution output writes:

| File | Content |
|------|---------|
| `field-level<N>.*`, `wall-level<N>.*` | The solution of level $N$ on its own grid |
| `field-prolongated.*`, `wall-prolongated.*` | The level-$N$ solution prolongated to the finest grid |

`prolongated-diter` in `[ARES-Multigrid]` spaces the prolongated files (0, the default, writes them with every field write). The switch to the next finer level always writes them. If the run ends on a coarse level, the final files carry the level too and do not overwrite those of the finest one.

## Probes

```ini
[ARES-Probes]
probe1 = exit

[exit]
variables      = p T u
index-position = 1 50 33 1   ; block i j k
diter          = 100
```

| Key | Meaning |
|---|---|
| `variables` | `p u v w h T M`, and with a turbulence model `mi_tilde`, the first turbulence variable |
| `index-position` | Block, then $i, j, k$ of the cell |
| `position` | $x, y, z$: the cell whose centre is the nearest |
| `diter` | A row on the multiples of `diter` of the global iteration count |
| `dtime` | A row on the multiples of `dtime` |

Each probe writes `OUTPUT/<name>.txt`, named after its section (up to 16 characters). A new run replaces the file; a restart appends to it. An unknown variable, an index outside the mesh, or two probes with the same name stop the set-up.
