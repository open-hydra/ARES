# -*- coding: utf-8 -*-
"""
Section-averaged (1-D) quantities of a duct flow, computed from the ARES solution
files OUTPUT/field.tec and OUTPUT/wall.tec and from the (p, h) tables of INPUT/
(thermo.dat, transport.dat). numpy only.

The definitions are those of Extract1D.f90 (test/common), which writes the same
quantities into 1d.dat: the validation scripts use this module instead, so no
case needs the extract1d step.

One station per column of cells I of each block, at x = mid-point of the cell
edge on the line j = 1, k = 1:

  A      area of the left I-face of the cells of the column (normal towards
         increasing I, with the sign of the first face of the block)
  G      mass flux  sum(rho u.n dA) / A
  p      area-averaged pressure
  h0     mass-averaged total enthalpy
  h      bulk enthalpy:  h + 0.5 (G / rho(p, h))^2 = h0
  rho, T, cp, mu, k   from the tables at (p, h);  U = G / rho
  Dh     hydraulic diameter 4 A / P, with P = A_wall / ds and ds = Vol / A,
         i.e. Dh = 4 Vol / A_wall (Vol: volume of the column, A_wall: area of
         its wall faces, zones B<block>F<face> of wall.tec)
  Re     G Dh / mu,   Pr = mu cp / k
  tau    area-averaged |(tauX, tauY, tauZ)| over the wall faces of the column
  qw, Tw area-averaged over the wall faces
  hs     sand-grain roughness: area average on each wall face, the largest of
         the faces (0 if wall.tec has no 'hs')

Usage
-----
    import ares_sections as S
    d = S.sections("OUTPUT/field.tec", "OUTPUT/wall.tec", "INPUT")
    d["x"], d["Tw"], d["T"], ...       # numpy arrays, all the blocks in sequence
"""

import os
import re
import numpy as np


# --------------------------------------------------------------------------- #
# Tecplot readers
# --------------------------------------------------------------------------- #
def read_tecplot_block(path):
    """ASCII Tecplot output of ARES in DATAPACKING=BLOCK (field.tec, wall.tec):
       x, y, z at the nodes, the other variables at the cell centres. Both the
       older header (VARIABLES ="x" "y" ...) and the current one (VARIABLES =
       x y ...) are read; records after the data of a zone (DATASETAUXDATA ...)
       are ignored.

       Returns the list of zones: dicts with 'name', the coordinates with shape
       (K, J, I) and the cell variables with shape
       (max(K-1,1), max(J-1,1), max(I-1,1))."""
    with open(path) as f:
        text = f.read()
    names = re.search(r"VARIABLES\s*=\s*(.*)", text, re.IGNORECASE).group(1)
    names = names.replace('"', " ").replace(",", " ").split()
    heads = list(re.finditer(r"^\s*ZONE\b.*$", text, re.IGNORECASE | re.MULTILINE))

    zones = []
    for k, head in enumerate(heads):
        line = head.group(0)
        I, J, K = (int(re.search(rf"\b{c}\s*=\s*(\d+)", line).group(1)) for c in "IJK")
        node_shape = (K, J, I)
        cell_shape = (max(K - 1, 1), max(J - 1, 1), max(I - 1, 1))
        nn, nc = int(np.prod(node_shape)), int(np.prod(cell_shape))
        end = heads[k + 1].start() if k + 1 < len(heads) else len(text)
        tokens = text[head.end():end].split()
        ntot = 3 * nn + (len(names) - 3) * nc
        if len(tokens) < ntot:
            raise ValueError(f"{path}: zone '{line.strip()}' has {len(tokens)} values, {ntot} expected")
        vals = np.array(tokens[:ntot], dtype=np.float64)
        zone = {"name": re.search(r'\bT\s*=\s*"?([^",]+)', line).group(1).strip()}
        off = 0
        for iv, name in enumerate(names):
            n, shape = (nn, node_shape) if iv < 3 else (nc, cell_shape)
            zone[name] = vals[off:off + n].reshape(shape)
            off += n
        zones.append(zone)
    return zones


class Tables:
    """thermo.dat and transport.dat of INPUT/ (Tecplot BLOCK on a regular (p, h)
       grid, p fastest), interpolated bilinearly as Extract1D does: the cell of
       the grid is clamped to the table, the value is extrapolated outside it."""

    def __init__(self, folder):
        self.var = {}
        for base in ("thermo.dat", "transport.dat"):
            names, ni, nj, vals = self._read(os.path.join(folder, base))
            n = ni * nj
            for m, name in enumerate(names):
                if m * n + n <= vals.size:
                    self.var[name] = vals[m * n:(m + 1) * n].reshape(nj, ni).T     # (NP, NH)
            if base == "thermo.dat":
                self.ni, self.nj = ni, nj
                P, H = self.var["Pressure"], self.var["Enthalpy"]
                self.p0, self.dp = P[0, 0], P[1, 0] - P[0, 0]
                self.h0, self.dh = H[0, 0], H[0, 1] - H[0, 0]
            elif (ni, nj) != (self.ni, self.nj):
                raise ValueError(f"{folder}: transport.dat is {ni}x{nj}, thermo.dat {self.ni}x{self.nj}")

    @staticmethod
    def _read(path):
        with open(path) as f:
            lines = f.read().splitlines()
        names, ni, nj, start = None, None, None, None
        for n, line in enumerate(lines):
            s = line.strip()
            if s.upper().startswith("VARIABLES"):
                names = [t.strip().strip('"') for t in s.split("=", 1)[1].split(",")]
            elif s.upper().startswith("ZONE"):
                ni = int(re.search(r"\bI\s*=\s*(\d+)", s).group(1))
                nj = int(re.search(r"\bJ\s*=\s*(\d+)", s).group(1))
            elif s and (s[0].isdigit() or s[0] in "+-."):
                start = n
                break
        vals = np.array(" ".join(lines[start:]).split(), dtype=np.float64)
        return names, ni, nj, vals

    def __call__(self, name, p, h):
        """Variable 'name' ('Density', 'Temperature', 'Cp', 'Viscosity',
           'Conductivity', ...) at (p, h); p and h are arrays or scalars."""
        tab = self.var[name]
        p, h = np.asarray(p, dtype=np.float64), np.asarray(h, dtype=np.float64)
        i = np.clip(np.trunc((p - self.p0) / self.dp).astype(int), 0, self.ni - 2)
        j = np.clip(np.trunc((h - self.h0) / self.dh).astype(int), 0, self.nj - 2)
        u = p - self.p0 - i * self.dp
        v = h - self.h0 - j * self.dh
        A = tab[i, j]
        B = (tab[i + 1, j] - A) / self.dp
        C = (tab[i, j + 1] - A) / self.dh
        E = (A - tab[i + 1, j] - tab[i, j + 1] + tab[i + 1, j + 1]) / (self.dp * self.dh)
        return A + B * u + C * v + E * u * v

    def bulk_enthalpy(self, p, h0, G, h_guess):
        """h such that h + 0.5 (G / rho(p, h))^2 = h0 (fixed point: the kinetic
           energy is a small correction)."""
        h = np.array(h_guess, dtype=np.float64)
        for _ in range(200):
            h_new = h0 - 0.5 * (G / self("Density", p, h))**2
            done = np.all(np.abs(h_new - h) <= 1e-12 * np.maximum(np.abs(h_new), 1.0))
            h = h_new
            if done:
                break
        return h


# --------------------------------------------------------------------------- #
# geometry
# --------------------------------------------------------------------------- #
def _quad_area(P1, P2, P3, P4):
    """Area vector of the quadrilaterals P1-P2-P3-P4 (half the cross product of
       the diagonals)."""
    return 0.5 * np.cross(P3 - P1, P4 - P2)


def _tet_vol(a, b, c, d):
    return np.abs(np.einsum("...i,...i->...", b - a, np.cross(c - a, d - a))) / 6.0


def _hex_vol(P):
    """Volume of the cells of a block of nodes P (K, J, I, 3): the 5 tetrahedra
       of Extract1D."""
    a, b = P[:-1, :-1, :-1], P[:-1, :-1, 1:]
    c, d = P[:-1, 1:, 1:], P[:-1, 1:, :-1]
    e, f = P[1:, :-1, :-1], P[1:, :-1, 1:]
    g, h = P[1:, 1:, 1:], P[1:, 1:, :-1]
    return (_tet_vol(a, b, d, e) + _tet_vol(b, c, d, g) + _tet_vol(e, g, f, b)
            + _tet_vol(e, h, g, d) + _tet_vol(e, g, b, d))


def _wall_sums(w):
    """Sums over the wall faces of a wall.tec zone, per column of cells I:
       area, |tau| dA, qw dA, Tw dA, hs dA."""
    Q = np.stack([w["x"], w["y"], w["z"]], axis=-1)               # nodes (K, J, I, 3)
    if Q.shape[1] == 1:                                          # faces 3, 4: (K, I)
        Q = Q[:, 0]
        cell = lambda a: a[:, 0, :]
    else:                                                        # faces 5, 6: (J, I)
        Q = Q[0]
        cell = lambda a: a[0]
    dA = np.linalg.norm(_quad_area(Q[:-1, :-1], Q[:-1, 1:], Q[1:, 1:], Q[1:, :-1]), axis=-1)
    tau = np.sqrt(cell(w["tauX"])**2 + cell(w["tauY"])**2 + cell(w["tauZ"])**2)
    out = {"A": dA.sum(axis=0), "tau": (tau * dA).sum(axis=0)}
    for name in ("qw", "Tw", "hs"):
        out[name] = (cell(w[name]) * dA).sum(axis=0) if name in w else np.zeros(dA.shape[1])
    return out


# --------------------------------------------------------------------------- #
def sections(field_file, wall_file, input_folder):
    """The section-averaged quantities of every block of field.tec, one station
       per column of cells I, the blocks in sequence. Returns a dict of numpy
       arrays (keys in the module docstring, plus 'block', 'A', 'h0')."""
    tab = Tables(input_folder)
    field = read_tecplot_block(field_file)
    walls = {}
    for w in read_tecplot_block(wall_file):
        m = re.match(r"B(\d+)F(\d+)", w["name"])
        if m:
            walls.setdefault(int(m.group(1)), []).append(w)

    out = {}
    for ib, z in enumerate(field, start=1):
        P = np.stack([z["x"], z["y"], z["z"]], axis=-1)                    # (K, J, I, 3)
        # left I-face of each cell, normal towards increasing I (sign of the first face of the block)
        F1, F2, F3, F4 = P[:-1, :-1, :-1], P[:-1, 1:, :-1], P[1:, 1:, :-1], P[1:, :-1, :-1]
        S = _quad_area(F1, F2, F3, F4)
        c0 = 0.25 * (P[0, 0, 0] + P[0, 1, 0] + P[1, 1, 0] + P[1, 0, 0])
        c1 = 0.25 * (P[0, 0, 1] + P[0, 1, 1] + P[1, 1, 1] + P[1, 0, 1])
        S = S * np.sign(np.dot(S[0, 0, 0], c1 - c0))
        dA = np.linalg.norm(S, axis=-1)
        u, v, w = z["u"], z["v"], z["w"]
        mflux = z["rho"] * (u * S[..., 0] + v * S[..., 1] + w * S[..., 2])
        h0 = z["h"] + 0.5 * (u**2 + v**2 + w**2)

        A = dA.sum(axis=(0, 1))
        mdot = mflux.sum(axis=(0, 1))
        p_b = (z["p"] * dA).sum(axis=(0, 1)) / A
        h0_b = (mflux * h0).sum(axis=(0, 1)) / mdot
        G = mdot / A
        h_b = tab.bulk_enthalpy(p_b, h0_b, G, (z["h"] * dA).sum(axis=(0, 1)) / A)
        rho_b = tab("Density", p_b, h_b)
        cp_b, mu_b, k_b = tab("Cp", p_b, h_b), tab("Viscosity", p_b, h_b), tab("Conductivity", p_b, h_b)
        vol = _hex_vol(P).sum(axis=(0, 1))

        nx = A.size
        Aw, tau, qw, Tw, hs = (np.zeros(nx) for _ in range(5))
        for wz in walls.get(ib, []):
            s = _wall_sums(wz)
            if s["A"].size != nx:
                raise ValueError(f"{wall_file}: zone {wz['name']} has {s['A'].size} cells in I, block {ib} {nx}")
            Aw += s["A"]; tau += s["tau"]; qw += s["qw"]; Tw += s["Tw"]
            with np.errstate(invalid="ignore", divide="ignore"):
                hs = np.maximum(hs, np.where(s["A"] > 0, s["hs"] / s["A"], 0.0))
        with np.errstate(invalid="ignore", divide="ignore"):
            wall = Aw > 0
            Dh = np.where(wall, 4.0 * vol / Aw, 0.0)
            tau, qw, Tw = (np.where(wall, q / Aw, 0.0) for q in (tau, qw, Tw))

        block = {
            "block": np.full(nx, ib), "x": 0.5 * (z["x"][0, 0, :-1] + z["x"][0, 0, 1:]),
            "A": A, "Dh": Dh, "G": G, "p": p_b, "h0": h0_b, "h": h_b,
            "rho": rho_b, "T": tab("Temperature", p_b, h_b), "U": G / rho_b,
            "cp": cp_b, "mu": mu_b, "k": k_b,
            "Re": G * Dh / mu_b, "Pr": mu_b * cp_b / k_b,
            "tau": tau, "qw": qw, "Tw": Tw, "hs": hs,
        }
        for key, val in block.items():
            out.setdefault(key, []).append(val)
    return {key: np.concatenate(val) for key, val in out.items()}
