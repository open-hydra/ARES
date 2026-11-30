"""Inputs of the multigrid cycle (FAS) tests (Python standard library only).

The coarse turbulent flat plate of ../turbulence-smoke (air at 1e5 Pa, 300 K, 70 m/s, 40 x 32 cells, the tables of
../turbulence-smoke/tables, its grid, initial boundary layer and free-stream turbulence), cut at its middle along x
into two blocks of 20 x 32 cells joined by a connection face (101): face 2 of block 1 is face 1 of block 2. On each
grid level the boundary conditions of the one-block plate:
  block 1  face 1 mass-flux inlet (404), face 2 connection to block 2, face 3 symmetry (300) ahead of the leading edge
           and adiabatic no-slip wall (301) from it, face 4 symmetry, faces 5 and 6 symmetry (planar);
  block 2  face 1 connection to block 1, face 2 outlet (406), face 3 wall, faces 4, 5 and 6 symmetry.
The leading edge is 8 cells from the inlet, so that a cell of each coarse level (2 and 4 fine cells along x) lies on
one side of it. With a cycle the connection face carries the correction of the coarse levels across the blocks, and
with two MPI ranks (one block each) across the ranks.

Usage (from a run directory holding INPUT/):
  python3 -B make_case.py case MODEL LEVELS   writes INPUT/ic.tec, INPUT/bc.txt and INPUT/bc<m>.txt, m = 2..LEVELS
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('smoke_case', os.path.join(HERE, '..', 'turbulence-smoke',
                                                                          'make_case.py'))
smoke = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(smoke)

NB1 = 20                            # cells of block 1 along x (block 2 has the others)


def blocks():
    """Node coordinates (xs, ys) of the two blocks on the finest level."""
    xs, ys = smoke.grid()
    return [(xs[:NB1 + 1], ys), (xs[NB1:], ys)]


def names(spec):
    return {1: ['rhoNuTilde'], 2: ['rhoK', 'rhoOmega'],
            7: ["ru'u'", "rv'v'", "rw'w'", "ru'v'", "ru'w'", "rv'w'", 'rhoOmega']}[len(spec)]


def write_ic(model):
    h, rho, _, mu = smoke.free_stream()
    spec = smoke.turbulence(model)
    nv = 8 + len(spec)
    with open('INPUT/ic.tec', 'w') as f:
        f.write(' VARIABLES = x y z p u v w h %s\n' % ' '.join(names(spec)))
        for b, (xs, ys) in enumerate(blocks(), start=1):
            ni, nj = len(xs) - 1, len(ys) - 1
            nc = ni * nj
            cells = []
            for j in range(nj):
                for i in range(ni):
                    u, nr, k = smoke.layer(0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1]))
                    cells.append((u, smoke.turbulence(model, nr * mu / rho, k, rho)))
            f.write(' ZONE  T = B%d-RF, I=%d, J=%d, K=2, DATAPACKING=BLOCK, '
                    'VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED), SOLUTIONTIME=0.0\n' % (b, ni + 1, nj + 1, nv))
            for col in ([x for _ in range(2) for _ in ys for x in xs],
                        [y for _ in range(2) for y in ys for _ in xs],
                        [z for z in (0.0, smoke.DZ) for _ in ys for _ in xs]):
                f.write(''.join(' %.16E\n' % v for v in col))
            f.write(' %.16E\n' % smoke.P * nc)
            f.write(''.join(' %.16E\n' % c[0] for c in cells))
            f.write(' %.16E\n' % 0.0 * (2 * nc))
            f.write(' %.16E\n' % h * nc)
            for m in range(len(spec)):
                f.write(''.join(' %.16E\n' % c[1][m] for c in cells))


def write_bc(model, level):
    """The boundary records of grid level `level` (1 the finest): every 2^(level-1)-th node of the finest grid."""
    _, rho, _, _ = smoke.free_stream()
    spec = smoke.turbulence(model)
    step = 2 ** (level - 1)
    (x1, ys), (x2, _) = blocks()
    x1, x2, ys = x1[::step], x2[::step], ys[::step]
    n1, n2, nj = len(x1) - 1, len(x2) - 1, len(ys) - 1
    rec = lambda b, i, j, face, t: ''.join('%8d' % v for v in (b, i, j, 1, face, t)) + '\n'
    link = lambda b, i, j, face: ''.join('%8d' % v for v in (b, i, j, 1, face, 1, 0, 0, 1)) + '\n'
    turb = ''.join(' %.10E,' % v for v in spec)
    out = []
    # Block 1
    for j in range(1, nj + 1):
        out += [rec(1, 1, j, 1, 404), '  %.10E, %.10E, normal, normal, 1.0,%s\n' % (smoke.T, rho * smoke.U, turb)]
    for j in range(1, nj + 1):
        out += [rec(1, n1, j, 2, 101), link(2, 1, j, 1)]
    for i in range(1, n1 + 1):
        if 0.5 * (x1[i - 1] + x1[i]) < 0.0:
            out.append(rec(1, i, 1, 3, 300))
        else:
            out += [rec(1, i, 1, 3, 301), '  0.0, 0.0, 0.0,\n']
    out += [rec(1, i, nj, 4, 300) for i in range(1, n1 + 1)]
    out += [rec(1, i, j, face, 300) for face in (5, 6) for j in range(1, nj + 1) for i in range(1, n1 + 1)]
    # Block 2
    for j in range(1, nj + 1):
        out += [rec(2, 1, j, 1, 101), link(1, n1, j, 2)]
    for j in range(1, nj + 1):
        out += [rec(2, n2, j, 2, 406), '  %.10E, 1.0,\n' % smoke.P]
    for i in range(1, n2 + 1):
        out += [rec(2, i, 1, 3, 301), '  0.0, 0.0, 0.0,\n']
    out += [rec(2, i, nj, 4, 300) for i in range(1, n2 + 1)]
    out += [rec(2, i, j, face, 300) for face in (5, 6) for j in range(1, nj + 1) for i in range(1, n2 + 1)]
    name = 'INPUT/bc.txt' if level == 1 else 'INPUT/bc%d.txt' % level
    with open(name, 'w') as f:
        f.write(''.join(out))


def main():
    if len(sys.argv) != 4 or sys.argv[1] != 'case':
        sys.exit(__doc__)
    model, levels = sys.argv[2], int(sys.argv[3])
    write_ic(model)
    for level in range(1, levels + 1):
        write_bc(model, level)


if __name__ == '__main__':
    main()
