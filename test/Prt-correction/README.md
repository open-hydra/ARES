# Turbulent-Prandtl correction for rough walls (Prt-correction)

A heated rough pipe of constant-property water, with `SA-rough` and the roughness correction of the turbulent Prandtl
number (`Prt-correction`) of Latini, Fiore and Nasuti (Aerosp. Sci. Technol. 126 (2022) 107672). The friction factor
and the Nusselt number of the developed flow are compared with the Colebrook-White and Dipprey-Sabersky correlations.
Results: `docs/vv/prt-correction.md`.

## Files

| Path | Content |
|------|---------|
| `input.ini` | ARES, GPB, ICB and BCB setup |
| `ARES.sh` | link to `../compressible-nozzle/ARES.sh` (`solve`, `kill`; the options before the task) |
| `MESH/mesh.tec` | the mesh: one block, 120 cells along (0.24 m), 28 across (radius 1 mm), an axisymmetric wedge of 1 degree |
| `validate_Prt_correction.py` | section-averaged profiles from `OUTPUT/field.tec`, `OUTPUT/wall.tec` and `INPUT/` (with `test/common/ares_sections.py`), f_D/f_D,theo and Nu/Nu_theo along the pipe; writes `reference/prt_cf.svg`, `prt_Nu.svg` (not versioned; the figures of `docs/vv/prt-correction.md`) |

## Setup notes

- **Table:** `[GPB-Phase1]` with `thermo = constant`: water with constant rho, cp, mu, k (Pr = 6.033, one of the Prandtl
  numbers of the calibration of the correction) and a = 1500 m/s, 100 x 301 points. Every property but T is constant
  and T is linear in h, so the interpolation is exact. The density is constant: the case runs with `prec` +
  `HLLC Prec` only.
- **Boundaries:** inlet `404` (`g = 12182.2`, `T = 320`), outlet `406` at 10 bar, wall `q = 3e6` W/m2 with
  `ks = 1.6e-4` m (h_s/D = 0.08), symmetry on the axis, type `200` on the k faces.
- **Mesh:** the axis nodes lie at 1e-6 of the radial size of the first cell, turned with their k plane (+-0.5
  degrees), so that the faces on the axis have an area.
- **Numerics:** RK2, `cfl` and `vnn` 0.2, MUSCL minmod, `preconditioning-Uref = 120`, 7,000,000 iterations;
  `res-diter = 100` keeps `residual-history.dat` small.

## Run

```bash
cd test/Prt-correction
cp MESH/mesh.tec .
ATLAS GPB ICB BCB                          # -> fromATLAStoSolver/
./ARES.sh -b -p 4 solve                    # copies the case data into INPUT/, runs in the background (logfile)
python3 validate_Prt_correction.py         # needs numpy, matplotlib
```

The run of `input.ini` gives, in the developed region (from x = 0.9 L), f_D/f_D,theo = 0.934 (the extrapolated CFD of
the paper 0.95) and Nu/Nu_theo = 0.969 (the uncorrected SA about 2.6).
