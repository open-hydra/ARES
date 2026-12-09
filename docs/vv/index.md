# Verification & Validation

This section shows that ARES solves its equations correctly (verification) and that those equations describe real flows (validation). Each page states what is checked, against which reference, and with what result.

- **Verification**: the equations are solved correctly. The skin friction of each turbulence model on the flat plate converges with the grid to the limit of the NASA TMR codes; the shock tube matches the exact real-fluid solution.
- **Validation**: the models reproduce measured data. The supercritical hydrogen pipe matches the measured bulk temperature and the location of the wall-temperature peak; the siloxane nozzle matches the measured pressure and Mach number.

## Real-fluid thermodynamics

Dense and supercritical fluids, where the ideal-gas law is far off.

| Case | What it verifies | Reference |
|---|---|---|
| [Real-Fluid Shock Tube](real-fluid-shock-tube.md) | Wave speeds and jump conditions in supercritical CO₂ | Exact Riemann solution of the reference equation of state |
| [Non-Ideal Supersonic Nozzle](nicfd-nozzle.md) | Transonic expansion of siloxane MDM near its dew line | Experiment (TROVA); SU2 |

## Low Mach number

| Case | What it verifies | Reference |
|---|---|---|
| [Low-Mach Cylinder](low-mach-cylinder.md) | Preconditioning in dense CO₂: a Mach-independent pressure field at Mach 0.01 and 0.001 | Potential flow |

## Wall-bounded and turbulent flows

| Case | What it verifies | Reference |
|---|---|---|
| [Turbulent Flat Plate of the NASA TMR](2D-flat-plate-turbulent.md) | SA, SST, Wilcox 2006 and SSG/LRR-ω on nested grids | CFL3D, FUN3D, TAU (NASA TMR) |
| [Supercritical Heat Transfer](htd.md) | Heat-transfer deterioration of para-hydrogen in a heated pipe; the multigrid cycle on a real-fluid case | Experiment (NASA TN D-3095); SU2 |
| [Turbulent Prandtl Correction](prt-correction.md) | Rough-wall friction and heat transfer with the Prandtl correction | Colebrook–White and Dipprey–Sabersky correlations |

## Running the cases

Each case lives in a folder under `test/`, whose `README.md` gives its set-up, how to run it and how to check it. The cases prepared by ATLAS take two commands from their folder:

```bash
ATLAS GPB ICB BCB          # fluid table, initial and boundary conditions
./ARES.sh -b -p 8 solve    # run in the background
```

then the verification script of the folder, which prints the error metrics and draws the figures of these pages. The turbulent flat plate needs no ATLAS run: `./ARES.sh -b -p 4 -j 3 test` runs and checks it.

The shock tube and the low-Mach cylinder also run as automatic tests on every pull request, together with short runs of every turbulence model ([Testing](../development/testing.md)).
