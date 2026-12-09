# Faces Between Blocks

A face shared by two blocks (connection `101`, periodic connection `201`) has **one flux**, computed once and given to both cells with opposite signs, as an interior face.

- Of the two boundary records of the face, the one of the cell on the low-index side (face 2, 4 or 6 against 1, 3 or 5) computes the inviscid and the viscous flux.
- When the two faces have the same parity, as where blocks meet with permuted index directions, the record with the smaller (block, face, $k$, $j$, $i$) computes it, so the result does not depend on the order of the records in `bc.txt`.

The face therefore conserves mass, momentum and energy exactly, whatever the Riemann solver and the preconditioning, on any number of MPI ranks; across ranks, the share of the other cell travels in one more message per Runge–Kutta stage.

The two records of a face must point at each other, and the block across must have at least two cells across the face at every multigrid level: otherwise the set-up stops.

## Equivalence with the unsplit mesh

The inviscid flux of a face between blocks is, bit for bit, that of the same face in the unsplit mesh, when the index directions of the two blocks agree and both blocks store the nodes of the common face with the same bits. This is an identity of the fluxes, not of the solution: a cell next to the cut adds the flux of the block face after those of its interior faces, so its sum is taken in another order, and the two solutions differ at round-off.
