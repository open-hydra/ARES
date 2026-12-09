# Heat-transfer deterioration of supercritical para-hydrogen (HTD)

A heated pipe of NASA TN D-3095 (Hendricks et al.), run 24-1027: para-hydrogen at about 46 bar enters at 31.4 K, below
its critical temperature, and is heated across the pseudo-critical line, where the wall temperature peaks. RANS SA
against the measured wall and bulk temperatures and an SU2 solution of the same case. Results:
`docs/vv/htd.md`.

## Files

| Path | Content |
|------|---------|
| `input.ini` | ARES, GPB, ICB and BCB setup |
| `ARES.sh` | link to `../compressible-nozzle/ARES.sh` (`solve`, `kill`; the options before the task) |
| `MESH/mesh.tec` | the mesh: two blocks, an adiabatic entrance (30 cells along) and the heated pipe (100), 96 cells across, an axisymmetric wedge of 1 degree |
| `reference/validate_htd.py` | wall and bulk temperatures of ARES (from `OUTPUT/field.tec` and `INPUT/thermo.dat`) against the experiment, embedded in the script, and SU2; writes `reference/htd_Tbulk.svg`, `htd_Twall.svg` (not versioned; the figures of `docs/vv/htd.md`) |
| `reference/su2_field.txt` | the SU2 8.6 field of the case (SA with the convection of the SA variable in conservation form) |

## Setup notes

- **Table:** `[GPB-Phase1]`, CoolProp para-hydrogen, 30 to 80 bar, 25 to 800 K, 800 x 800 points: GPB takes more than
  10 minutes.
- **Boundaries:** inlet `404` (`g = 2741`, `T = 31.39`), outlet `406` at 46.11 bar, adiabatic wall on the entrance,
  `q = 4.766e6` W/m2 on the heated pipe, symmetry on the axis, type `200` on the k faces.
- **Mesh:** the axis nodes lie at 1e-6 of the radial size of the first cell, turned with their k plane (+-0.5
  degrees), so that the faces on the axis have an area (ARES stops on a wedge whose axis faces have none).
- **Numerics:** `prec` + `HLLC Prec` (`preconditioning-Uref = 600`), RK3, `cfl` and `vnn` 0.5, MUSCL van Leer,
  4,000,000 iterations.

## Run

```bash
cd test/HTD
cp MESH/mesh.tec .
ATLAS GPB ICB BCB                          # -> fromATLAStoSolver/
./ARES.sh -b -p 8 solve                    # copies the case data into INPUT/, runs in the background (logfile)
cd reference && python3 validate_htd.py    # needs numpy, matplotlib, pandas
```

The run of `input.ini` gives a peak of the wall temperature of 460.7 K at x = 0.098 m (RMS 41.5 K from the twelve
experimental stations), SU2 456.2 K at 0.096 m.
