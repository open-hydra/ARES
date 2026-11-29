#!/usr/bin/env python3
"""
Write INPUT/ic.tec and INPUT/bc.txt of one run of the turbulent flat plate of the NASA Turbulence Modeling Resource
(TMR), for one model and one grid of the TMR family: the case of MOSE (test/2D/viscous/flat-plate-turbulent-tmr),
in the variables and boundary types of ARES. Python standard library only.

Flow (TMR, 2D zero-pressure-gradient flat plate): M = 0.2, Re = 5 million per unit length, plate from x = 0 to x = 2,
inflow at x = -0.333, top boundary at y = 1. Here T_inf = 555 K and p_inf = 1e5 Pa, with the perfect gas of
tables/ (gamma = 1.4, constant viscosity 1.1858686e-5 Pa s, Pr = 0.72), which gives Re = 5.0e6 per metre.

Grids: MESH/flatplate_clust2_<n>levelsdown_<NI>x<NJ>.p2dfmt, the files of the TMR as published (one block, x and y of
the nodes); each coarser grid is every other node of the next finer one. The 2-D mesh has two planes of nodes, at
z = -5.00000023748726e-4 and +5.00000023748726e-4, as in MOSE.

Boundaries, one record per boundary cell face and its property line:
  face 1 (inflow, x = -0.333): type 404, mass flux g = rho_inf U_inf and static temperature T_inf, flow normal to the
         face, the pressure from the interior, and the free-stream turbulence of the TMR (specific values, which ARES
         multiplies by the density of the face): SA nu~ = 3 nu_inf; SST and Wilcox 2006 k = 9e-9 a_inf^2 and
         omega = 1e-6 rho_inf a_inf^2/mu_inf; SSGLRR the isotropic stresses R11 = R22 = R33 = 6e-9 a_inf^2 (the same
         k), R12 = R13 = R23 = 0 and the same omega (the values of CFL3D). MOSE takes there the total pressure and
         temperature of the TMR (type 401, p0/p_inf = 1.02828, T0/T_inf = 1.008), which ARES does not have: the 404
         face gives the same free stream at p = p_inf;
  face 2 (outflow, x = 2) and face 4 (top, y = 1): type 406 at p_inf, as in MOSE; where gas would enter, a 406 face
         acts as a slip wall;
  face 3 (y = 0): symmetry (type 300) for x < 0, adiabatic no-slip wall (type 301, q = 0) on the plate;
  faces 5 and 6: the two planes of the 2-D mesh, symmetry (type 300): ARES then does not integrate w (MOSE: type 0).
The free-stream turbulence uses rho_inf = p_inf/(R T_inf) and a_inf^2 = gamma R T_inf with R = 287 and gamma = 1.4,
and mu_inf to eight digits (1.1858686e-5 Pa s), the numbers of MOSE; g, the face state and the initial field take the
density and the speed of sound of the table.

Initial field: the uniform state of the MOSE runs, p = 99999.8972357490 Pa (the static pressure of p0 = 1.02828e5 Pa
at M = 0.2), T = 555 K (h from the table) and u = 94.4451633820311 m/s, with nu~ = 1e-6 m^2/s (SA) or
k = 2.25e-3 m^2/s^2 and omega = 6250 1/s (SST, Wilcox 2006; SSGLRR the isotropic stresses of that k,
R11 = R22 = R33 = 1.5e-3 m^2/s^2, and zero shear stresses), density-weighted as ARES reads them.

Usage: python3 make_case.py --model SA|SST|Wilcox2006|SSGLRR --grid 35x25|69x49|137x97 [--out DIR]
(DIR defaults to the current folder; DIR/INPUT/ic.tec and DIR/INPUT/bc.txt are written, replacing files of the same
name; the tables are those of tables/).
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'common'))
from ares_io import Table  # noqa: E402

MODELS = ('SA', 'SST', 'Wilcox2006', 'SSGLRR')
GRIDS = {'35x25': 4, '69x49': 3, '137x97': 2}   # levels below the finest grid of the TMR family (545x385)

T_INF, P_INF, MACH = 555.0, 1.0e5, 0.2           # free stream [K, Pa, -]
MU_INF = 1.1858686e-5                           # Pa s, the viscosity of the table to eight digits
R_GAS, GAMMA = 287.0, 1.4                       # of the free-stream turbulence, as in MOSE
K_IC, W_IC, NUT_IC = 2.25e-3, 6250.0, 1.0e-6    # k [m^2/s^2], omega [1/s], nu~ [m^2/s] of the initial field
P_IC, U_IC = 99999.8972357490, 94.4451633820311   # initial pressure [Pa] and velocity [m/s] (those of MOSE)
Z_PLANE = 5.00000023748726e-4                   # half thickness of the 2-D mesh [m]
TABLES = os.path.join(HERE, 'tables')


def tmr_turbulence(model):
    """Free-stream turbulence of the TMR, specific: [nu~] for SA, [k, omega] for SST and Wilcox 2006,
    [R11, R22, R33, R12, R13, R23, omega] for SSGLRR."""
    rho = P_INF / (R_GAS * T_INF)
    a2 = GAMMA * R_GAS * T_INF
    if model == 'SA':
        return [3.0 * MU_INF / rho]
    if model == 'SSGLRR':
        return [6.0e-9 * a2] * 3 + [0.0] * 3 + [1.0e-6 * rho * a2 / MU_INF]
    return [9.0e-9 * a2, 1.0e-6 * rho * a2 / MU_INF]


def read_p2dfmt(path):
    """Nodes of a one-block formatted 2-D Plot3D file: (ni, nj, x, y), x and y lists with i fastest."""
    tok = open(path).read().split()
    if int(tok[0]) != 1:
        raise SystemExit('%s: one block expected' % path)
    ni, nj = int(tok[1]), int(tok[2])
    v = [float(t) for t in tok[3:]]
    if len(v) != 2 * ni * nj:
        raise SystemExit('%s: %d values, expected %d' % (path, len(v), 2 * ni * nj))
    return ni, nj, v[:ni * nj], v[ni * nj:]


def write_ic(path, model, ni, nj, x, y, thermo):
    names = {'SA': ['rhoNuTilde'], 'SSGLRR': ["ru'u'", "rv'v'", "rw'w'", "ru'v'", "ru'w'", "rv'w'", 'rhoOmega']}.get(
        model, ['rhoK', 'rhoOmega'])
    h = thermo.h_of(P_IC, T_INF)
    rho = thermo('Density', P_IC, h)
    if model == 'SA':
        turb = [rho * NUT_IC]
    elif model == 'SSGLRR':
        turb = [rho * 2.0 / 3.0 * K_IC] * 3 + [0.0] * 3 + [rho * W_IC]
    else:
        turb = [rho * K_IC, rho * W_IC]
    nc = (ni - 1) * (nj - 1)
    nv = 8 + len(names)
    with open(path, 'w') as f:
        f.write(' VARIABLES = x y z p u v w h %s\n' % ' '.join(names))
        f.write(' ZONE  T = B1-RF, I=%d, J=%d, K=2, DATAPACKING=BLOCK, '
                'VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED), SOLUTIONTIME=0.0\n' % (ni, nj, nv))
        for c in (x, y):
            col = ''.join(' %.16E\n' % v for v in c)
            f.write(col + col)                   # the two planes k = 1, 2
        f.write((' %.16E\n' % -Z_PLANE) * (ni * nj) + (' %.16E\n' % Z_PLANE) * (ni * nj))
        for v in [P_IC, U_IC, 0.0, 0.0, h] + turb:
            f.write((' %.16E\n' % v) * nc)
    return h, rho


def write_bc(path, model, ni, nj, x, thermo):
    nic, njc = ni - 1, nj - 1
    rec = lambda i, j, face, t: ''.join('%8d' % v for v in (1, i, j, 1, face, t)) + '\n'
    h = thermo.h_of(P_INF, T_INF)
    g = thermo('Density', P_INF, h) * MACH * thermo('SoundSpeed', P_INF, h)
    inflow = '    %.17E, %.17E, normal, normal, %.17E,' % (T_INF, g, 1.0) + \
             ''.join(' %.17E,' % v for v in tmr_turbulence(model)) + '\n'
    outflow = '    %.17E, %.17E,\n' % (P_INF, 1.0)
    wall = '    0.0, 0.0, 0.0,\n'                    # 301: q = 0 (adiabatic), ks = 0, eps = 0
    out = []
    for j in range(1, njc + 1):
        out += [rec(1, j, 1, 404), inflow]
    for j in range(1, njc + 1):
        out += [rec(nic, j, 2, 406), outflow]
    for i in range(1, nic + 1):
        if 0.5 * (x[i - 1] + x[i]) < 0.0:          # face centre upstream of the plate (nodes of row j = 1)
            out.append(rec(i, 1, 3, 300))
        else:
            out += [rec(i, 1, 3, 301), wall]
    for i in range(1, nic + 1):
        out += [rec(i, njc, 4, 406), outflow]
    for face in (5, 6):
        for j in range(1, njc + 1):
            for i in range(1, nic + 1):
                out.append(rec(i, j, face, 300))
    with open(path, 'w') as f:
        f.write(''.join(out))
    return g


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--model', required=True, choices=MODELS)
    ap.add_argument('--grid', required=True, choices=list(GRIDS))
    ap.add_argument('--out', default='.')
    a = ap.parse_args()
    mesh = os.path.join(HERE, 'MESH', 'flatplate_clust2_%dlevelsdown_%s.p2dfmt' % (GRIDS[a.grid], a.grid))
    ni, nj, x, y = read_p2dfmt(mesh)
    if '%dx%d' % (ni, nj) != a.grid:
        raise SystemExit('%s: %d x %d nodes' % (mesh, ni, nj))
    thermo = Table(os.path.join(TABLES, 'thermo.dat'))
    os.makedirs(os.path.join(a.out, 'INPUT'), exist_ok=True)
    h, rho = write_ic(os.path.join(a.out, 'INPUT', 'ic.tec'), a.model, ni, nj, x, y, thermo)
    g = write_bc(os.path.join(a.out, 'INPUT', 'bc.txt'), a.model, ni, nj, x, thermo)
    print('make_case.py: %s on the %s grid: %s/INPUT/ic.tec (h %.6f J/kg, rho %.9f kg/m3) and bc.txt (g %.9f kg/(m2 s))'
          % (a.model, a.grid, a.out, h, rho, g))


if __name__ == '__main__':
    main()
