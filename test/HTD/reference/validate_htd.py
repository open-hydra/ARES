import os
import numpy as np
import matplotlib.pyplot as pl

# The figures of the V&V pages: SVG with text, grey on a transparent background, readable in both themes
GREY = '#8a8a8a'
pl.rcParams.update({'svg.fonttype': 'none', 'font.family': 'sans-serif',
                     'text.color': GREY, 'axes.labelcolor': GREY, 'axes.edgecolor': GREY,
                     'xtick.color': GREY, 'ytick.color': GREY, 'grid.color': GREY,
                     'savefig.transparent': True})
import re
import pandas as pd

# DATI NASA ----- TEST 24-1027 --------------
"""EXPERIMENTAL HEAT-TRANSFER RESULTS FOR CRYOGENIC
HYDROGEN FLOWING IN TUBES AT SUBCRITICAL AND
SUPERCRITICAL PRESSURES TO 800 POUNDS
PER SQUARE INCH ABSOLUTE"""


def save_figures(outdir=None):
    """Save every open matplotlib figure into <outdir> (default: this folder) as htd_<label>.svg, the names of the
       figures of docs/vv/htd.md."""
    outdir = outdir or os.path.dirname(os.path.abspath(__file__))
    os.makedirs(outdir, exist_ok=True)
    for num in pl.get_fignums():
        fig = pl.figure(num)
        name = fig.get_label() or f"fig{num}"
        path = os.path.join(outdir, "htd_" + name + ".svg")
        fig.savefig(path, bbox_inches="tight", metadata={"Date": None})
        print(f"  saved figure -> {path}")


def read_tecplot_dat(filepath: str, zone: str = None) -> pd.DataFrame:
    """
    Legge un file .dat in formato Tecplot ASCII e restituisce
    un DataFrame pandas con tutte le variabili come colonne.

    Parametri
    ----------
    filepath : str
        Percorso del file .dat da leggere.
    zone : str, optional
        Nome della zona da leggere (es. "B1" o "B2").
        Se None, legge e concatena tutte le zone.
    """
    with open(filepath, "r") as f:
        lines = f.readlines()

    var_names = []
    data_start = 0
    for i, line in enumerate(lines):
        if line.strip().lower().startswith("variables"):
            raw = re.sub(r"(?i)variables\s*=\s*", "", line.strip())
            var_names = [v.strip().strip('"') for v in raw.split(",")]
            data_start = i + 1
            break

    if not var_names:
        raise ValueError(f"Nessuna riga 'variables' trovata in: {filepath}")

    zones = {}
    current_zone = "__default__"
    for line in lines[data_start:]:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.lower().startswith("zone"):
            match = re.search(r'T\s*=\s*"([^"]+)"', stripped, re.IGNORECASE)
            current_zone = match.group(1) if match else stripped
            zones.setdefault(current_zone, [])
        elif stripped.lower().startswith(("title", "text", "geometry")):
            continue
        else:
            try:
                values = [float(v) for v in stripped.split()]
                if len(values) == len(var_names):
                    zones.setdefault(current_zone, []).append(values)
            except ValueError:
                continue

    if zone is not None:
        if zone not in zones:
            raise KeyError(f"Zona '{zone}' non trovata. Zone disponibili: {list(zones.keys())}")
        rows = zones[zone]
    else:
        rows = []
        for z_rows in zones.values():
            rows.extend(z_rows)

    return pd.DataFrame(rows, columns=var_names)


def read_tecplot_block(filepath: str):
    """
    Legge un'uscita Tecplot ASCII di ARES in DATAPACKING=BLOCK (field.tec):
    coordinate x, y, z ai nodi, tutte le altre variabili ai centri cella.

    Ritorna la lista delle zone: dict con 'name', le coordinate con shape (K, J, I) e
    le variabili di cella con shape (max(K-1,1), max(J-1,1), max(I-1,1)).
    """
    with open(filepath, "r") as f:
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
        nn, nc = np.prod(node_shape), np.prod(cell_shape)
        end = heads[k + 1].start() if k + 1 < len(heads) else len(text)
        tokens = text[head.end():end].split()
        ntot = 3 * nn + (len(names) - 3) * nc
        if len(tokens) < ntot:
            raise ValueError(f"{filepath}: zona '{line.strip()}' con {len(tokens)} valori, attesi {ntot}")
        # dopo i dati possono seguire record di Tecplot (DATASETAUXDATA ...): ignorati
        vals = np.array(tokens[:ntot], dtype=np.float64)
        zone = {"name": re.search(r'\bT\s*=\s*"?([^",]+)', line).group(1).strip()}
        off = 0
        for iv, name in enumerate(names):
            n, shape = (nn, node_shape) if iv < 3 else (nc, cell_shape)
            zone[name] = vals[off:off + n].reshape(shape)
            off += n
        zones.append(zone)
    return zones


def read_thermo_block(filepath: str):
    """
    Legge thermo.dat in formato Tecplot BLOCK (DATAPACKING=BLOCK).

    Layout: I-axis = pressione (varia piu' veloce), J-axis = entalpia (piu' lenta).
    Variabili nell'ordine: Pressure, Enthalpy, Density, Temperature, dRho/dT,
                           dRho/dh, Cp, Entropy, dRho/dp, SoundSpeed.

    Parametri
    ----------
    filepath : str
        Percorso del file thermo.dat.

    Ritorna
    -------
    pmin, dp, NP, hmin, dh, NH : float/int
        Estremi e passi della griglia (p,h); NP e NH sono il numero di nodi.
    Ttab : ndarray shape (NP, NH)
        Temperatura tabulata, Ttab[i,j] = T(p_i, h_j).
    Rtab : ndarray shape (NP, NH)
        Densita' tabulata, Rtab[i,j] = rho(p_i, h_j).
    """
    # Trova la riga ZONE e leggi I= (NP), J= (NH)
    n_header = 0
    NP = NH = 0
    with open(filepath, 'r') as f:
        for line in f:
            n_header += 1
            if re.search(r'\bZONE\b', line, re.IGNORECASE):
                m_i = re.search(r'\bI\s*=\s*(\d+)', line, re.IGNORECASE)
                m_j = re.search(r'\bJ\s*=\s*(\d+)', line, re.IGNORECASE)
                if m_i:
                    NP = int(m_i.group(1))
                if m_j:
                    NH = int(m_j.group(1))
                break

    if NP == 0 or NH == 0:
        raise ValueError(f"Impossibile leggere I= / J= dall'header ZONE di {filepath}")

    total = NP * NH

    # Legge i blocchi: Pressure(0), Enthalpy(1), Density(2), Temperature(3)
    # max_rows limita la lettura ai primi 4 blocchi (evita di caricare tutti i 10 blocchi)
    all_4 = np.loadtxt(filepath, skiprows=n_header, max_rows=4 * total, dtype=np.float64)

    p_block = all_4[0 * total : 1 * total]
    h_block = all_4[1 * total : 2 * total]
    R_block = all_4[2 * total : 3 * total]
    T_block = all_4[3 * total : 4 * total]

    pmin = p_block[0]
    dp   = p_block[1] - p_block[0]   # p varia piu' veloce (I-axis): p_block[1] = p(i=1,j=0)
    hmin = h_block[0]
    dh   = h_block[NP] - h_block[0]  # h cambia dopo NP valori: h_block[NP] = h(i=0,j=1)

    # Reshape: dati scritti j-esterno, i-interno → (NH, NP).T = (NP, NH)
    Ttab = T_block.reshape(NH, NP).T
    Rtab = R_block.reshape(NH, NP).T

    return pmin, dp, NP, hmin, dh, NH, Ttab, Rtab


def T_val(p, pmin, dp, h, hmin, dh, Ttab):
    """Interpolazione bilineare di una tabella (NP,NH) al punto (p, h): Ttab, Rtab, ..."""
    i = int((p - pmin) / dp)
    j = int((h - hmin) / dh)

    Vij   = Ttab[i,   j  ]
    Viij  = Ttab[i+1, j  ]
    Vijj  = Ttab[i,   j+1]
    Viijj = Ttab[i+1, j+1]

    A = Vij
    B = (Viij  - Vij) / dp
    C = (Vijj  - Vij) / dh
    E = (Vij + Viijj - Viij - Vijj) / (dp * dh)

    dist_p = p - pmin - i * dp
    dist_h = h - hmin - j * dh

    return A + B * dist_p + C * dist_h + E * dist_p * dist_h


def bulk_T(p_b, h0_b, G, pmin, dp, hmin, dh, Ttab, Rtab):
    """
    Temperatura di bulk T(p_b, h_b) dalla tabella, come in test/common/ares_sections.py:
    p_b media d'area di p, h0_b media di portata dell'entalpia totale, G = portata/area,
    h_b da h_b + 0.5*(G/rho(p_b,h_b))^2 = h0_b.
    """
    h_b = h0_b
    for _ in range(100):     # punto fisso: l'energia cinetica e' una piccola correzione
        h_new = h0_b - 0.5 * (G / T_val(p_b, pmin, dp, h_b, hmin, dh, Rtab))**2
        converged = abs(h_new - h_b) <= 1e-10 * abs(h_b)
        h_b = h_new
        if converged:
            break
    return T_val(p_b, pmin, dp, h_b, hmin, dh, Ttab)


def quad_area(P1, P2, P3, P4):
    """Vettore area dei quadrilateri P1-P2-P3-P4 (meta' del prodotto vettoriale delle diagonali)."""
    return 0.5 * np.cross(P3 - P1, P4 - P2)


def cell_centres(P):
    """Centri delle celle esaedriche di nodi P (K, J, I, 3): media degli 8 vertici."""
    K, J, I = P.shape[:3]
    return 0.125 * sum(P[k:K - 1 + k, j:J - 1 + j, i:I - 1 + i]
                       for k in (0, 1) for j in (0, 1) for i in (0, 1))


def ares_profiles(field, pmin, dp, hmin, dh, Ttab, Rtab):
    """
    Temperatura di parete e di bulk lungo il tubo dal solo field.tec di ARES (non wall.tec).

    Una stazione per colonna di celle I di ogni blocco, in x a meta' cella; la parete e' il bordo J
    massimo (r massimo, faccia 4), l'asse il bordo J minimo:
      Tb = bulk_T con p_b, h0_b, G sommati sulla faccia I (sinistra) delle celle della colonna,
           normale orientata verso i crescenti (le definizioni di ares_sections.py);
      Tw = T delle due celle di parete della colonna, estrapolata linearmente al centro della faccia
           di parete (media d'area sulle celle K).
    """
    xs, Tw, Tb = [], [], []
    for z in field:
        P = np.stack([z["x"], z["y"], z["z"]], axis=-1)                  # nodi (K, J, I, 3)
        corners = (P[:-1, :-1], P[:-1, 1:], P[1:, 1:], P[1:, :-1])       # facce I (K-1, J-1, I, 3)
        S = quad_area(*corners)
        C = 0.25 * sum(corners)
        S = S[:, :, :-1]                                                  # faccia sinistra di ogni cella
        S *= np.sign(np.sum(S * (C[:, :, 1:] - C[:, :, :-1]), axis=-1))[..., None]
        A = np.linalg.norm(S, axis=-1)
        mflux = z["rho"] * (z["u"] * S[..., 0] + z["v"] * S[..., 1] + z["w"] * S[..., 2])
        h0 = z["h"] + 0.5 * (z["u"]**2 + z["v"]**2 + z["w"]**2)
        area = A.sum(axis=(0, 1))
        mdot = mflux.sum(axis=(0, 1))
        p_b = (z["p"] * A).sum(axis=(0, 1)) / area
        h0_b = (mflux * h0).sum(axis=(0, 1)) / mdot
        G = mdot / area
        xs.append(0.5 * (z["x"][0, 0, :-1] + z["x"][0, 0, 1:]))
        Tb.append([bulk_T(p_b[i], h0_b[i], G[i], pmin, dp, hmin, dh, Ttab, Rtab)
                   for i in range(p_b.size)])

        Pw = P[:, -1]                                                     # nodi della parete (K, I, 3)
        wcorners = (Pw[:-1, :-1], Pw[:-1, 1:], Pw[1:, 1:], Pw[1:, :-1])  # facce di parete (K-1, I-1, 3)
        Fw = 0.25 * sum(wcorners)
        Aw = np.linalg.norm(quad_area(*wcorners), axis=-1)
        Cc = cell_centres(P[:, -3:])                                      # le 2 celle di parete (K-1, 2, I-1, 3)
        C1, C2 = Cc[:, 1], Cc[:, 0]                                        # cella di parete, seconda cella
        T1, T2 = z["T"][:, -1], z["T"][:, -2]
        Twk = T1 + (T1 - T2) * np.linalg.norm(Fw - C1, axis=-1) / np.linalg.norm(C1 - C2, axis=-1)
        Tw.append((Twk * Aw).sum(axis=0) / Aw.sum(axis=0))
    return np.concatenate(xs), np.concatenate(Tw), np.concatenate(Tb)


def trapz(f, r):
    """Integrale di f in r con la regola dei trapezi."""
    return 0.5 * np.sum((f[1:] + f[:-1]) * np.diff(r))


def su2_profiles(df, pmin, dp, hmin, dh, Ttab, Rtab):
    """
    Temperatura di parete e di bulk lungo il tubo dal campo nodale SU2 (su2_field.txt).

    Per ogni colonna di nodi a x costante (integrali in r dr, regola dei trapezi):
      Tw = T del nodo di parete (r massimo);
      Tb = bulk_T, con p_b, h0_b e G integrati sulla sezione.
    L'entalpia di su2_field.txt e' gia' nel riferimento delle tabelle ARES.
    """
    x = df["x[m]"].to_numpy()
    r = df["y[m]"].to_numpy()
    rho = df["rho[kg/m^3]"].to_numpy()
    u = df["u[m/s]"].to_numpy()
    v = df["v[m/s]"].to_numpy()
    p = df["p[Pa]"].to_numpy()
    T = df["T[K]"].to_numpy()
    h0 = df["h[J/kg]"].to_numpy() + 0.5 * (u**2 + v**2)

    xs, icol = np.unique(np.round(x, 9), return_inverse=True)
    Tw = np.empty(xs.size)
    Tb = np.empty(xs.size)
    for k in range(xs.size):
        idx = np.where(icol == k)[0]
        idx = idx[np.argsort(r[idx])]
        rr = r[idx]
        area = trapz(rr, rr)
        mdot = trapz(rho[idx] * u[idx] * rr, rr)
        p_b = trapz(p[idx] * rr, rr) / area
        h0_b = trapz(rho[idx] * u[idx] * h0[idx] * rr, rr) / mdot
        Tw[k] = T[idx[-1]]
        Tb[k] = bulk_T(p_b, h0_b, mdot / area, pmin, dp, hmin, dh, Ttab, Rtab)
    return xs, Tw, Tb


def summary(name, x, Tw, Tb):
    """Picco di Tw nel tratto riscaldato e scarti RMS dalle stazioni sperimentali."""
    i = np.argmax(np.where(x > 0.0, Tw, -np.inf))
    rms_w = np.sqrt(np.mean((np.interp(xm, x, Tw) - Tw_NASA)**2))
    rms_b = np.sqrt(np.mean((np.interp(xm, x, Tb) - Tb_NASA)**2))
    print(f"  {name:5s} Tw max = {Tw[i]:6.1f} K @ x = {x[i]:.4f} m   "
          f"RMS vs experiment: Tw {rms_w:5.1f} K, Tb {rms_b:5.2f} K")


# ----------------------------------------------------------------
# Legge tabelle termodinamiche dalla cartella INPUT (BLOCK format)
# ----------------------------------------------------------------
print("Lettura thermo.dat ...")
pmin, dp, NP, hmin, dh, NH, Ttab, Rtab = read_thermo_block('../INPUT/thermo.dat')
pmax = pmin + (NP - 1) * dp
hmax = hmin + (NH - 1) * dh
print(f"  p: {pmin:.4e} .. {pmax:.4e}  dp={dp:.4e}  NP={NP}")
print(f"  h: {hmin:.4e} .. {hmax:.4e}  dh={dh:.4e}  NH={NH}")

# ----------------------------------------------------------------
# Dati sperimentali NASA
# ----------------------------------------------------------------
x = np.array([2.00, 3.50, 5.00, 6.50, 7.25, 8.00, 8.75, 10.00, 11.50, 13.00, 14.50, 16.00])  # inches
xm = x * 0.0254  # metri

Tb_Rank = np.array([64.3, 69.2, 73.7, 77.9, 79.9, 81.8, 83.7, 87.0, 91.0, 95.2, 99.7, 104.6])
Tb_NASA = Tb_Rank * 5 / 9
Tw_Rank = np.array([495.0, 623.0, 684.0, 678.0, 646.0, 648.0, 589.0, 561.0, 522.0, 498.0, 473.0, 461.0])
Tw_NASA = Tw_Rank * 5 / 9


# ----------------------------------------------------------------
# Dati CFD (ARES), tutti da field.tec — B1 (ingresso) + B2 (tubo riscaldato)
# ----------------------------------------------------------------
print("Lettura field.tec ...")
x_CFD, Tw_CFD, Tb_CFD = ares_profiles(read_tecplot_block("../OUTPUT/field.tec"),
                                      pmin, dp, hmin, dh, Ttab, Rtab)

# ----------------------------------------------------------------
# Riferimento SU2 (campo nodale in su2_field.txt, accanto a questo script)
# ----------------------------------------------------------------
su2_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "su2_field.txt")
have_su2 = os.path.isfile(su2_file)
if have_su2:
    x_SU2, Tw_SU2, Tb_SU2 = su2_profiles(read_tecplot_dat(su2_file), pmin, dp, hmin, dh, Ttab, Rtab)
else:
    print(f"  {su2_file} non trovato: curve SU2 omesse")

summary("ARES", x_CFD, Tw_CFD, Tb_CFD)
if have_su2:
    summary("SU2", x_SU2, Tw_SU2, Tb_SU2)

# ----------------------------------------------------------------
# Plot: Temperatura Bulk
# ----------------------------------------------------------------
pl.figure("Tbulk")
pl.minorticks_on()
pl.plot(x_CFD, Tb_CFD, '-', color='tab:orange', label='ARES')
if have_su2:
    pl.plot(x_SU2, Tb_SU2, '--', color='tab:blue', label='SU2')
pl.plot(xm, Tb_NASA, 'o', label='Experimental', markerfacecolor='white', markeredgecolor='tab:red', markersize=8)
pl.grid(True, which='both', linestyle='-', alpha=0.3)
pl.xlim(0, 0.45)
pl.ylim(30, 60)
pl.xlabel('Tube Length [m]')
pl.ylabel('Bulk Temperature [K]')
pl.legend()

# ----------------------------------------------------------------
# Plot: Temperatura a Parete
# ----------------------------------------------------------------
pl.figure("Twall")
ax = pl.gca()
ax.set_box_aspect(1)
pl.minorticks_on()
pl.plot(x_CFD, Tw_CFD, '-', color='tab:orange', label='ARES')
if have_su2:
    pl.plot(x_SU2, Tw_SU2, '--', color='tab:blue', label='SU2')
pl.plot(xm, Tw_NASA, 'o', label='Experimental', markerfacecolor='white', markeredgecolor='tab:red', markersize=8)
pl.grid(True, which='both', linestyle='-', alpha=0.3)
pl.xlim(0, 0.45)
pl.ylim(50, 500)
pl.xlabel('Tube Length [m]')
pl.ylabel('Wall Temperature [K]')
pl.legend()


save_figures()
pl.show()
