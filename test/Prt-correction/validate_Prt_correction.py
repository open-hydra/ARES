#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
 Turbulent Prandtl correction model validation (Prt-correction)
================================================================================

Reference:
  B. Latini, M. Fiore, F. Nasuti,
  "Modeling liquid rocket engine coolant flow and heat transfer in high
   roughness channels", Aerospace Science and Technology 126 (2022) 107672.

Test case (axisymmetric, uniformly heated channel, high roughness) -- Prt-correction2:
  - Real fluid: water (Pr ~ 6.033)
  - Re (nominal, inlet) ~ 2.7356e4   [paper Sec.4.1; constant-property table]
  - hs/D = 0.08   (relative roughness, equivalent sand grain; 'hs' of wall.tec)
  - inlet pressure p ~ 18 bar, imposed wall heat flux q_w = 3 MW/m^2
  Corresponds to the calibration point of Fig. 9(a)/Fig.15 of the paper.

NOTE on the Reynolds number:
  The case runs on a constant-property table (ATLAS GPB, thermo = constant,
  [GPB-Phase1] of input.ini), so the local section Re stays close to its
  inlet value.  The reference
  correlations (Colebrook, Dipprey-Sabersky) are evaluated at a SINGLE
  Reynolds number: the value taken
  at the smallest x of the region used for the correlations, i.e. the start of
  the developed region (x >= 0.8 L).  All reference quantities are therefore
  single scalars (horizontal lines); the per-section f_D and Nu of the
  solution are what gets validated against them.  The Darcy friction factor of
  the reference is computed with Colebrook-White (Eq.9) only.

The model ("THRC", thermal high-roughness correction) introduces a local
turbulent Prandtl number Pr_t = Pr_ts + dPr_tr that GROWS approaching the
wall, reducing the turbulent conductivity k_t and hence the heat transfer,
breaking the Reynolds analogy typical of the "equivalent sand grain" approach.
Without correction the Nu is strongly overpredicted (factor that grows with
hs/D: ~2.2x at hs/D=0.04 up to >4x at hs/D=0.21, Fig.5 of the EUCASS paper);
with correction the Nu falls back in line with the experimental correlations
(Dipprey-Sabersky), i.e. Nu/Nu_theo ~ 1.

This script compares the ARES results (section-averaged data along x, computed
from OUTPUT/field.tec and OUTPUT/wall.tec with the INPUT/ tables by
test/common/ares_sections.py) with the theoretical correlations of the paper and with the
REFERENCE values digitized from the article figures, producing two
non-dimensional plots in the style of Fig. 5 / Fig. 9 of the paper:

  1) Non-dimensional friction factor  f_D / f_D,theo  vs  x/D   (Fig. 5 style)
        f_D,theo  -> Colebrook-White for rough pipes, Eq.(9)
        ( equivalent to  c_f / c_f,theo , since c_f = f_D/4 )

  2) Non-dimensional Nusselt number  Nu / Nu_theo    vs  x/D   (Fig. 9 style)
        Nu_theo   -> Dipprey-Sabersky, Eq.(11), via Stanton number
        Two reference guide-lines are drawn: Nu/Nu_theo = 1 (Dipprey-Sabersky,
        the target of the correction) and Nu/Nu_theo ~ 2.6, the level the
        UNcorrected SA reaches for this hs/D=0.08 case (interpolated from the
        paper Fig. 5 anchors, ~2.2x at hs/D=0.04 and >4x at hs/D=0.21).

The plots are shown on screen and also saved as PNG into reference/.
================================================================================
"""

import os
import re
import sys
import numpy as np
import matplotlib.pyplot as plt

# The figures of the V&V pages: SVG with text, grey on a transparent background, readable in both themes
GREY = '#8a8a8a'
plt.rcParams.update({'svg.fonttype': 'none', 'font.family': 'sans-serif',
                     'text.color': GREY, 'axes.labelcolor': GREY, 'axes.edgecolor': GREY,
                     'xtick.color': GREY, 'ytick.color': GREY, 'grid.color': GREY,
                     'savefig.transparent': True})

try:
    from scipy.optimize import brentq
    _HAVE_SCIPY = True
except ImportError:
    _HAVE_SCIPY = False

# ------------------------------------------------------------------------------
# Case parameters (read from input.ini where possible)
# ------------------------------------------------------------------------------
HERE     = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "common"))   # ../common
import ares_sections as S

F_FIELD  = os.path.join(HERE, "OUTPUT", "field.tec")
F_WALL   = os.path.join(HERE, "OUTPUT", "wall.tec")
INPUT    = os.path.join(HERE, "INPUT")
INI      = os.path.join(HERE, "input.ini")


def save_figures(outdir=None):
    """Save every open matplotlib figure into <outdir> (default: reference/) as prt_<label>.svg, the names of the
       figures of docs/vv/prt-correction.md."""
    outdir = outdir or os.path.join(HERE, "reference")
    os.makedirs(outdir, exist_ok=True)
    for num in plt.get_fignums():
        fig = plt.figure(num)
        name = fig.get_label() or f"fig{num}"
        path = os.path.join(outdir, "prt_" + name + ".svg")
        fig.savefig(path, bbox_inches="tight", metadata={"Date": None})
        print(f"  saved figure -> {path}")

KARMAN   = 0.41        # von Karman constant (not used directly here)
KF_DS    = 5.19        # k_f coefficient of the Dipprey-Sabersky correlation [8]
PR_TS    = 0.9         # smooth-wall turbulent Prandtl number (info)

# x/L at which the SINGLE reference Reynolds number is evaluated (also the start
# of the developed region used for the validation averages).  Change this knob
# to move the reference station along the channel and check how Re_ref varies.
# (paper design Reynolds, Sec.4.1, is ~2.7356e4; here Re_ref comes from the solution.)
X_REF_FRAC = 0.90

# ------------------------------------------------------------------------------
# REFERENCE values from the paper (digitized from the figures)
# Case: Pr = 6.033, hs/D = 0.08, Re_nominal = 2.7356e4
# ------------------------------------------------------------------------------
# Fully-developed Nu/Nu_theo: the reference is the Dipprey-Sabersky correlation
# itself (Eq.11), i.e. the corrected model should give Nu/Nu_theo ~ 1.
REF_NU_RATIO_EQ11     = 1.0    # theoretical reference Dipprey-Sabersky (Eq.11)
REF_NU_RATIO_CORR     = 1.0    # ARES paper, "SA - Pr_t correction" -> ~1
# Uncorrected SA (equivalent sand grain): the Reynolds analogy is kept, so Nu is
# strongly overpredicted.  Paper Fig. 5 gives ~2.2x at hs/D=0.04 and >4x at
# hs/D=0.21; the hs/D=0.08 panel is not reported, so this value is INTERPOLATED
# between those two anchors (it is a reference guide-line, not a digitized point).
REF_NU_RATIO_NOCORR   = 2.6    # SA without Pr_t correction (paper, interp. @ hs/D=0.08)
# Fig. 5(b) / Sec.4 text: developed f_D/f_D,theo (~5% below Colebrook at hs/D=0.08)
REF_FD_RATIO_EXTRAP    = 0.95  # extrapolated value (Richardson), ~5% shift


def read_ks_from_ini(path, default=1.60e-4):
    """Read the equivalent sand-grain height hs (= ks) from input.ini.
    The wall [qw] block contains the line 'ks = ...'."""
    if not os.path.isfile(path):
        return default
    for line in open(path):
        m = re.match(r"\s*ks\s*=\s*([0-9.eEdD+-]+)", line)
        if m:
            val = m.group(1).replace("d", "e").replace("D", "e")
            try:
                return float(val)
            except ValueError:
                pass
    return default


def roughness(d, ini_path):
    """Equivalent sand-grain roughness hs [m] along x.

    Preferred source: the 'hs' column of wall.tec (per wall cell, area-averaged
    on each station).  Falls back to parsing 'ks' from input.ini if it is
    absent or all-zero."""
    if np.any(d["hs"] > 0.0):
        return d["hs"].copy()
    hs = read_ks_from_ini(ini_path)
    print("   (hs missing/zero in wall.tec -> using ks=%.3e from input.ini)" % hs)
    return np.full_like(d["x"], hs)


# ------------------------------------------------------------------------------
# Theoretical correlations
# ------------------------------------------------------------------------------
def colebrook_white(Re, rough):
    """Darcy friction factor f_D from Colebrook-White, Eq.(9):
        1/sqrt(f) = -2 log10( hs/(3.71 D) + 2.51/(Re sqrt(f)) )
    'rough' = hs/D (relative roughness)."""
    def residual(f):
        return 1.0 / np.sqrt(f) + 2.0 * np.log10(rough / 3.71 + 2.51 / (Re * np.sqrt(f)))
    if _HAVE_SCIPY:
        return brentq(residual, 1e-5, 5.0, maxiter=200)
    # fallback: fixed-point iteration
    f = 0.05
    for _ in range(100):
        f = (1.0 / (-2.0 * np.log10(rough / 3.71 + 2.51 / (Re * np.sqrt(f))))) ** 2
    return f


def stanton_dipprey_sabersky(fD, Re, Pr, rough, kf=KF_DS):
    """Stanton number from the Dipprey-Sabersky correlation, Eq.(11):
        St = (f/8) / ( 1 + sqrt(f/8) * { kf [Re (hs/D) sqrt(f/8)]^0.2 Pr^0.44 - 8.48 } )
    Links the heat transfer to the measured friction (breaks the Reynolds analogy).
    """
    fr = fD / 8.0
    roughness_reynolds = Re * rough * np.sqrt(fr)
    bracket = kf * roughness_reynolds ** 0.2 * Pr ** 0.44 - 8.48
    return fr / (1.0 + np.sqrt(fr) * bracket)


# ------------------------------------------------------------------------------
# Main
# ------------------------------------------------------------------------------
def main():
    for f in (F_FIELD, F_WALL):
        if not os.path.isfile(f):
            raise SystemExit("File not found: %s\n(run the ARES solver first)" % f)

    d  = S.sections(F_FIELD, F_WALL, INPUT)

    # --- section quantities ---
    x    = d["x"]
    D    = d["Dh"]                    # hydraulic diameter (= pipe diameter, axisym.)
    rho  = d["rho"]
    U    = d["U"]                     # bulk velocity
    Tb   = d["T"]                     # bulk (static) temperature
    Tw   = d["Tw"]                    # wall temperature
    qw   = d["qw"]                    # wall heat flux
    kth  = d["k"]                     # thermal conductivity
    tau  = d["tau"]                   # wall shear stress
    Re   = d["Re"]                    # LOCAL section Reynolds number
    Pr   = d["Pr"]
    hs   = roughness(d, INI)          # sand-grain roughness hs [m] (from wall.tec)

    xD       = x / D                  # non-dimensional abscissa
    rough    = hs / D                 # relative roughness hs/D (per section)

    # ------------------------------------------------------------------
    # Single reference Reynolds number.
    # Taken at x/L = X_REF_FRAC (start of the developed region).  ALL reference
    # correlations are evaluated only at this Re -> single scalar reference
    # values.  The section quantities (f_D, Nu) stay per-section: they are what
    # gets validated.  Move X_REF_FRAC to change the reference station.
    # ------------------------------------------------------------------
    L     = x.max()                   # channel length (mesh starts at x ~ 0)
    xL    = x / L                     # axial fraction x/L
    i_ref = int(np.argmin(np.abs(xL - X_REF_FRAC)))   # station closest to X_REF_FRAC
    dev   = np.arange(len(x)) >= i_ref  # developed region: from the reference station on
    Re_ref    = Re[i_ref]
    Pr_ref    = Pr[i_ref]
    rough_ref = rough[i_ref]

    # ------------------------------------------------------------------
    # 1) Friction
    # ------------------------------------------------------------------
    # Numerical (validated, per section), from wall shear stress:
    #   f_D = 8 tau_w / (rho U^2)
    fD_wall = 8.0 * tau / (rho * U ** 2)
    # Reference (single value): Colebrook-White Eq.(9) at Re_ref
    fD_theo_ref = colebrook_white(Re_ref, rough_ref)

    cf_ratio = fD_wall / fD_theo_ref   # f_D/f_D,theo  (from tau_w)

    # ------------------------------------------------------------------
    # 2) Heat transfer
    # ------------------------------------------------------------------
    # Numerical (validated, per section): h = q_w/(T_w - T_b) Eq.(10), Nu = hD/k
    h     = qw / (Tw - Tb)
    Nu    = h * D / kth
    # Reference (single value): Dipprey-Sabersky Eq.(11) at Re_ref, using the
    # Colebrook-White friction factor (Eq.9) -- NOT the numerical wall friction.
    St_ref      = stanton_dipprey_sabersky(fD_theo_ref, Re_ref, Pr_ref, rough_ref)
    Nu_theo_ref = St_ref * Re_ref * Pr_ref

    nu_ratio = Nu / Nu_theo_ref

    # ------------------------------------------------------------------
    # Plots (shown on screen)
    # ------------------------------------------------------------------
    relabel = r"$Re_{ref}=%.2g$ @ $x/D=%.0f$" % (Re_ref, xD[i_ref])

    # Fig 1 -- non-dimensional friction (Fig. 5 style)
    fig1, ax = plt.subplots(figsize=(7, 5), num="cf")
    ax.plot(xD, cf_ratio, "b-", lw=1.8, label=r"ARES")
    ax.axhline(REF_FD_RATIO_EXTRAP, color="grey", ls="--", lw=1.4,
               label=r"Paper reference")
    ax.set_xlabel(r"$x/D$")
    ax.set_ylabel(r"$f_D\,/\,f_{D,\,theo}\;\;(\equiv c_f/c_{f,\,theo})$")
    ax.set_title(r"Non-dimensional friction ($h_s/D=%.2f$, %s)"
                 % (rough_ref, relabel))
    ax.set_ylim(0.0, 2.0)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best")
    fig1.tight_layout()

    # Fig 2 -- non-dimensional Nusselt (Fig. 9 style)
    fig2, ax = plt.subplots(figsize=(7, 5), num="Nu")
    ax.plot(xD, nu_ratio, "r-", lw=1.8, label=r"ARES ($SA$ - $Pr_t$ correction)")
    ax.axhline(REF_NU_RATIO_EQ11, color=GREY, ls=":", lw=1.4,
               label="reference")
    ax.axhline(REF_NU_RATIO_NOCORR, color="grey", ls="--", lw=1.4,
               label=r"$SA$, no correction")
    ax.set_xlabel(r"$x/D$")
    ax.set_ylabel(r"$Nu\,/\,Nu_{theo}$")
    ax.set_title(r"Non-dimensional Nusselt ($h_s/D=%.2f$, $Pr=%.2f$, %s)"
                 % (rough_ref, Pr_ref, relabel))
    ax.set_ylim(0.0, 5.0)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best")
    fig2.tight_layout()

    save_figures()
    plt.show()


if __name__ == "__main__":
    main()
