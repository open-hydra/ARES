# Multigrid

ARES accelerates steady runs on a hierarchy of grids, each coarse cell made of $2^d$ fine cells ($d$ the directions with more than one cell):

- **grid sequencing**: the run starts on the coarsest level, runs its `levelN-iter` iterations, prolongates its solution to the next finer level, and so on down to the finest, one way, from coarse to fine;
- **FAS cycle**: with `cycle = v` or `w`, the levels below the one being computed also run a multigrid cycle that removes the low-frequency error.

The finest level runs `level1-iter` iterations, or `iter-threshold` when it is 0; a coarse level whose `levelN-iter` is 0 runs one iteration, with a warning.

## Grid hierarchy

- In 2-D ($n_k = 1$) coarsening acts in $i$ and $j$ only.
- The cells of every block must divide by $2^{\text{levels}-1}$ in each direction with more than one cell, with at least two cells on the coarsest level (the ghost cells of the neighbouring blocks read two cells). Otherwise the set-up stops and names the block and the direction.
- Each level has its own boundary table, written by ATLAS.
- The [checks of the cells](../../spatial/geometry.md#checks-of-the-cells-at-set-up) run on every level.

| Topic | Page |
|---|---|
| Restriction and prolongation | [Transfer Operators](transfer.md) |
| The Full Approximation Scheme | [FAS Cycle](fas-cycle.md) |

## References

1. A. Jameson, "Solution of the Euler equations for two-dimensional transonic flow by a multigrid method," *Appl. Math. Comput.* 13 (1983).
