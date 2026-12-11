# Multigrid

Steady runs can be accelerated in two ways, which can be combined:

- **Grid sequencing**: run first on coarser grids, then prolongate the solution to the next finer one as a starting field.
- **FAS cycle**: while a level runs, use the coarser levels below it to remove the low-frequency error.

Both serve steady runs. Each coarse level halves the cells in every direction with more than one cell.

## Grid sequencing

```ini
[ARES-Multigrid]
levels      = 3
level3-iter = 20000     ; coarsest
level2-iter = 20000
level1-iter = 0         ; 0: run to iter-threshold
```

| Key | Default | Meaning | Mid-run |
|---|---|---|---|
| `levels` | 1 | Number of grid levels | no |
| `level<n>-iter` | 0 | Iterations of level $n$. Level 1 with 0 runs to `iter-threshold`; a coarse level with 0 runs one iteration, with a warning | yes |
| `prolongated-diter` | 0 | Least iterations between two prolongated outputs of a coarse level ([Output](../configure/output.md#multigrid-output)) | yes |

The run starts on the coarsest level and moves one way, from coarse to fine.

!!! warning "Requirements"
    - The cells of every block must divide by $2^{\text{levels}-1}$ in each direction with more than one cell, with at least two cells on the coarsest level. Otherwise the set-up stops and names the block and the direction.
    - One boundary table per level. ATLAS writes them when `MG-levels` of `[ATLAS-Parameters]` matches `levels`.

## FAS cycle

```ini
[ARES-Multigrid]
levels      = 4
level4-iter = 20000
level3-iter = 20000
level2-iter = 20000
cycle       = w
```

With `cycle = v` or `w`, the levels below the one being computed run a Full Approximation Scheme cycle. The levels still run from the coarsest to the finest: level 2 cycles on levels 3, 4…, level 1 on levels 2, 3…; the coarsest has no cycle.

| Key | Default | Meaning |
|---|---|---|
| `cycle` | `none` | `none` (grid sequencing only), `v`, `w` |
| `pre-iter`, `post-iter` | 2, 0 | Smoothing iterations of a level before and after its coarse-grid visit |
| `coarse-iter` | 1 | Iterations on the coarsest level of a cycle |
| `damp-restriction` | 1.0 | Factor of the restricted residual in the forcing term |
| `damp-prolongation` | 0.5 | Factor of the prolongated correction |
| `cycle-start` | 0 | Iteration of the running level from which the cycle acts |
| `cycle-turbulence` | `false` | Also solve the equations of a one- or two-equation RANS model on the coarse levels |
| `cycle-turbulence-start` | 0 | Iterations after `cycle-start` from which `cycle-turbulence` acts |

The keys and defaults are those of MOSE. Every key is re-read during the run, but `v` or `w` cannot switch on a run started with `none`: the arrays are allocated at set-up.

## Under the hydra coupling

With `[HYDRA-Multigrid] levels` above 1, ARES takes `level<n>-iter` and `prolongated-diter` from `[HYDRA-Multigrid]`,
and its own `cycle`, `pre-iter`, `post-iter`, `coarse-iter` and `cycle-start` are not read. The cycle is then
hydra-AF's (`[HYDRA-Multigrid] cycle = v` or `w`, with those keys): ARES's coarse levels are smoothed together with
FUSS's, the coupled walls set on every level from both solvers' state, through ARES's own transfers, forcing terms and
coarse-level settings. Four keys stay ARES's, in `[ARES-Multigrid]`: `damp-restriction`, `damp-prolongation`,
`cycle-turbulence` and `cycle-turbulence-start` (counted from hydra's `cycle-start`). See
[hydra's input guide](https://open-hydra.github.io/hydra/user/input/#hydra-multigrid).

With `[HYDRA-Multigrid] levels = 1` (or no section), ARES reads its own `[ARES-Multigrid]`, and its own cycle sees the
coupled walls on the finest level only: on the coarse levels they are adiabatic.

## Choosing the settings

The guidelines of MOSE hold for ARES:

- start from the defaults, with no residual smoothing (`irs-beta = 0`);
- with Spalart–Allmaras try `cycle-turbulence = true`; with the $k$–$\omega$ models keep it off.

On the supercritical hydrogen pipe, a W cycle on four levels reaches the same solution 2.3 times faster than one level, at equal cores: see the [V&V](../../vv/htd.md#multigrid-cycle).

!!! warning "Refused at set-up"
    `cycle` with `time-accurate = true`, with `levels = 1`, with `pre-iter + post-iter` below 1, and `cycle-turbulence = true` with SSG/LRR.

The method is described in [Multigrid](../../theory/numerics/time/multigrid/index.md).
