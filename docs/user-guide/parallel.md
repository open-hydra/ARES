# Parallel execution

| Mode | How it splits the work |
|------|------------------------|
| OpenMP | Threads share the cells of each block |
| MPI | Each block runs on one rank |
| Hybrid | MPI across blocks, OpenMP within them |

```bash
./ARES.sh -p 8 solve        # 8 OpenMP threads
./ARES.sh -m 4 solve        # 4 MPI ranks
./ARES.sh -m 2 -p 4 solve   # 2 ranks × 4 threads
```

The solution does not depend on how blocks are assigned to ranks: residuals are summed block by block in a fixed order, and a face between blocks has one flux whichever rank computes it.

## Block-to-rank assignment

Blocks are the unit of the MPI decomposition, so a run needs at least as many blocks as ranks; a rank with no block stays idle, with a warning. Split large blocks with the ATLAS mesh decomposer (MDB) to balance the load.

By default ARES walks the blocks in the order of the mesh and gives each one to the rank with the fewest cells so far.

To choose the assignment yourself, name a map file of `INPUT/` with `decomposition-map` in `[ARES-IO]`:

```ini
[ARES-IO]
decomposition-map = decomposition.map
```

ARES then reports the balance, the cells of the mesh divided by the ranks over the cells of the most loaded rank:

```text
  MPI partition: 12 blocks over 4 ranks, balance  94.1% of ideal
  MPI partition read from INPUT/decomposition.map
```

The map is the file that MDB writes. MDB assigns the largest block first, so its assignment can differ from the default one of ARES: naming its map unchanged gives the assignment MDB predicted. To run another, edit its `rank` column. The format is in the [Reference](reference/boundary-conditions.md#decomposition-map).

!!! warning "The map must fit the mesh and the run"
    The map must list every block once, in order, with the cells of the mesh, and ranks from 0 to the number of ranks minus 1. When the mesh has at least as many blocks as the run has ranks, the highest rank must be used: otherwise the map was made for another run. A map that does not fit, a missing file, or a value with a folder stops the set-up. In a multi-phase run ARES prefixes the phase, as for `bc.txt`.
