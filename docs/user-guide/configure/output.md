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
| `atomic-output` | `true` | How an output replaces the previous one: `true`, `nosync` or `false` ([files written whole](#files-written-whole)) |
| `res-diter` | 1 | Residual history every N iterations |
| `shell-diter` | 1 | Console line every N iterations |
| `timer-diter` | 0 (off) | Wall-clock timing report every N iterations |

By default a run writes the solution only at the end. To see *where* a run went wrong, set `sol-overwrite = false` and an interval: without it the only surviving field is the corrupted one.

A write that fails (disk full, quota, permission) prints a warning and the run goes on, up to three solutions in a row ([When the disk is full](#when-the-disk-is-full)).

## Files written whole

With `atomic-output = true`, the default, every field, wall and diagnostic output is written under a temporary name, `field.part.tec` for `field.tec`, forced to the disk and renamed over the previous file. A reader, a copy taken during the write, a run stopped during it (a time limit, `kill -9`), a full disk or a crash of the machine leave the previous complete file or the new complete one, never a file written in part. `nosync` writes and renames the file without forcing it to the disk first: a crash of the machine before the system has written the data may leave the new name on an empty or short file; it saves the sync, a wait for the disk at each output file, which is large on rotational disks and can be long on a network file system. `false` writes the files in place, as earlier versions of ARES did: no room for a second copy is needed, and a write that is interrupted leaves a broken file. A reading of `input.ini` during the run takes a new value.

A vtk output takes in turn two sets of block files, `vtk/fieldBlock1.vts`, ... and `vtk/fieldBlock1.b.vts`, ...: each output writes the set that `field.vtm` does not list, puts the new `field.vtm` in the place of the old one, and deletes the block files that only the old one listed. A viewer that holds the old `.vtm` open loses its block files: reload it. With `false` the set that `field.vtm` lists is written over.

An output that cannot be written leaves the previous file and prints `[WARNING] <file> was not written (status <n>): disk full, quota or permission?`, `<file>` the file the output writes (`OUTPUT/field.tec`, `OUTPUT/wall.vtm`, ...). A run stopped during a write leaves its temporary file, which no reader takes for an output: ARES deletes the temporary files of its outputs (the names `field*`, `wall*` and `diagnostic*` of `OUTPUT/`, after the phase prefix, with `.part` before their extension) at the start and at the normal end of every run.

### When the disk is full

- **A solution that cannot be written** is a warning and the run goes on: the solution is still in memory, and the next output may find space. The third solution output in a row that is not written stops the run with exit code 1, every MPI rank together. The solution files written at one iteration are one output; the walls and the diagnostic do not count, and the output at the end of a run stops nothing.
- **A row of `residual-history.dat` or a probe file that cannot be written** is lost with a warning, and the run goes on. The file keeps whole rows only. ARES prints how many rows were lost when it writes the next one, and at the end of the run.

With ORION 2.3.0 and gfortran, a text Tecplot or a vtk file cut by a full disk can pass for a whole one: it is then neither a warning nor counted. A run built with ifx stops when the file that takes its standard output is on the full disk.

A program that runs ARES, such as hydra, gives the value that a run takes when `[ARES-IO]` does not hold `atomic-output` (`ARES_atomic_default`, `true` when ARES runs alone).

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
