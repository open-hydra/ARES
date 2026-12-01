# Boundary-condition records

ATLAS BCB writes `INPUT/bc.txt`, the face-by-face table that ARES reads. In normal use you write the `[BCB]` blocks ([Boundary conditions](../boundary-conditions.md)) and never touch this file; this page is for reading or hand-editing it.

## Format

Each boundary cell has an identifier line, then a data line when its type needs one:

```text
<block>  <i>  <j>  <k>  <face>  <type>
<data line, comma-separated, if the type needs it>
```

| Field | Meaning |
|-------|---------|
| `block` | Block index, from 1 |
| `i j k` | Cell indices of the boundary cell |
| `face` | Face index, 1 to 6 |
| `type` | Numeric code, below |

Every boundary cell is listed, face by face, block by block. Another order gives the same solution. Blank lines between records are skipped.

### Example: mass-flux inlet

```text
       1       1       1       1       1     404
    0.300000E+03,    0.806478E+02,         normal,         normal,    0.100000E+01,
```

Block 1, cell $(1,1,1)$, face 1, type `404`; then $T$, $g$, the two flow angles (`normal` = along the face normal) and the relaxation factor.

## Codes

| Code | `[BCB]` `type` | Meaning | Data line |
|:----:|----------------|---------|-----------|
| `0` | `null` | No flux; ghost cells take the value of the cell | — |
| `101` | `connection` | Face shared by two blocks | — |
| `102` | `chimera` | Overset interface: ghost cells from donor cells | `n1 n2`, then `n1+n2` lines `bD iD jD kD vol_frac` |
| `103` | — | Coupling with another Hydra solver: symmetry wall plus an external flux | `bS iS jS kS fS d11 d12 d21 d22 [ks]` |
| `104` | — | As `103`, on a non-conforming interface | `n1 n2 [ks]`, then `n1+n2` donor lines |
| `105`, `106` | — | Cut-overlap: not supported by this version, ARES stops at set-up with `[ERROR] ARES: boundary code 105/106 (cut-overlap) is not supported by this version` | as `102` |
| `200` | `axisymmetric` | Rotational periodicity of a wedge or sector (faces 5 and 6 of one block) | — |
| `201` | `periodic` | Periodic face pair | — |
| `300` | `symmetry`, or `wall` with no data | Symmetry plane, slip wall | — |
| `301` | `wall` with `q` | No-slip wall, heat flux positive into the fluid (0 = adiabatic) | `q, ks, eps` |
| `302` | `wall` with `T` | No-slip isothermal wall | `T, ks, eps` |
| `400` | `extrapolation` | Zeroth-order extrapolation | — |
| `404` | `inlet` with `g`, `T` | Subsonic inlet: mass flux and static temperature | `T, g, α, β, rel[, turb]` |
| `405` | `inlet` with `mach`, `T`, `p` | Supersonic inlet | `M, T, p, α, β, rel[, turb]` |
| `406` | `outlet` with `p` | Subsonic outlet: back pressure | `p, rel` |
| `501` | `manifold` | Face of a lumped plenum: role 1 the gas leaves, 2 it comes back | `gid, role, K, rel, mdot_ratio, p0_ratio, dh0` |

- `α`, `β`: the flow angles, `normal` for the face normal ([Inlets](../boundaries/inlets-outlets.md#flow-direction)).
- `rel`: the relaxation factor, required on the three lines and used by `405` only.
- `turb`: as many values as the model transports (1, 2 or 7), read by position as the **specific** `nuTilde`, `k`, `omega`, `Rij`.
- `ks` and `eps` default to 0. An empty value (two commas with nothing between) keeps the default.

## Checks

Each of these stops the set-up with the line of `bc.txt`, the record and the reason. On a coarse multigrid level, the message names the file of that level.

- A code that is not in the table; a block or face out of range; a cell outside its block or not next to the face it names; two records for the same cell and face.
- A line short of a value, an empty required value, a value that is not a number or not finite (the flow angles included).
- A temperature or pressure outside the fluid tables (`302` `T`; `404` `T`; `405` `p` and `T`; `406` `p` when not zero).
- `404`: `g` zero, or negative on face 1, 3 or 5. On face 2, 4 or 6 a negative value is taken as its magnitude.
- `101`, `201`: two records that do not point at each other; a block across with fewer than two cells, at any level.
- `200`: a record on faces 1 to 4, or without its partner on the other $k$ face of the same column.
- `501`: `gid` < 1, `role` not 1 or 2, `K` < 0, `rel` outside (0, 1], a ratio not positive, records of a group with different parameters, a group without outlet or inlet faces.

## Decomposition map

The file named by `decomposition-map` ([Parallel execution](../parallel.md#block-to-rank-assignment)) has the format of the map that ATLAS MDB writes. Lines starting with `#` are comments; then one line per block, blocks 1 to *nb* in order, with 13 integers:

```text
# new  parent   i0   i1    j0   j1    k0   k1      ni   nj   nk        cells  rank
     1     1     1    14     1    16     1     8    14   16    8         1792     0
```

ARES uses `new` (the block), `ni nj nk` and `cells`, which must match the mesh, and `rank`, from 0. The other columns must be integers but are not used: in a map written by hand for an unsplit mesh, `parent` is the block itself and `i0 … k1` its whole range. The first `#` line after the block lines ends them.
