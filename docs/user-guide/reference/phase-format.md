# Fluid table files

ATLAS GPB writes three files from a `[GPB-*]` block ([Real-fluid tables](../phase.md)). ARES reads them at start-up through the FLINT library.

| File | Content |
|------|---------|
| `phase.txt` | Descriptor: the phase type and the fluid |
| `thermo.dat` | Equation of state on the $(p, h)$ grid |
| `transport.dat` | Viscosity and conductivity on the same grid |

`transport.dat` is required for Euler runs too.

## `phase.txt`

```text
real-fluid phase
Air
```

The first line declares the phase type; the second names the fluid.

## `thermo.dat`

A Tecplot ASCII ordered zone, `DATAPACKING=BLOCK`: $I$ points in pressure, $J$ in enthalpy, each variable a block of $I \times J$ values with the pressure varying fastest.

```text
TITLE = "Mass Thermodynamic Properties"
VARIABLES = "Pressure", "Enthalpy", "Density", "Temperature", "dRho/dT", "dRho/dh", "Cp", "Entropy", "dRho/dp", "SoundSpeed"
ZONE T=real-gas, I=13, J=401, K=1, DATAPACKING=BLOCK, VARLOCATION=([1-10]=NODAL)
```

| Variable | Symbol | Units |
|---|---|---|
| `Pressure` | $p$ | Pa |
| `Enthalpy` | $h$ | J/kg |
| `Density` | $\rho$ | kg/m³ |
| `Temperature` | $T$ | K |
| `dRho/dT` | $(\partial\rho/\partial T)_p$ | kg/(m³ K) |
| `dRho/dh` | $(\partial\rho/\partial h)_p$ | kg²/(m³ J) |
| `Cp` | $c_p$ | J/(kg K) |
| `Entropy` | $s$ | J/(kg K) |
| `dRho/dp` | $(\partial\rho/\partial p)_h$ | s²/m² |
| `SoundSpeed` | $a$ | m/s |

The enthalpy and the entropy are relative to a reference state of the backend (ATLAS GPB sets $h = 0$ at $T_\text{min}$, $p_\text{min}$); these constant offsets do not affect the solution.

## `transport.dat`

The same grid, with two variables:

```text
TITLE = "Transport Properties"
VARIABLES = "Pressure", "Enthalpy", "Viscosity", "Conductivity"
ZONE T=real-gas, I=13, J=401, K=1, DATAPACKING=BLOCK, VARLOCATION=([1-4]=NODAL)
```

| Variable | Symbol | Units |
|---|---|---|
| `Viscosity` | $\mu$ | Pa s |
| `Conductivity` | $k$ | W/(m K) |

!!! note "One grid for both"
    The two files must share the same $(p, h)$ grid and orientation. A mismatch is an error at loading. Regenerate both together.

## Multi-phase cases

In a case with several phases ATLAS prefixes each file with the name of its phase (`MDM-thermo.dat`); `ARES.sh solve` removes the prefix when it copies the files into `INPUT/`.
