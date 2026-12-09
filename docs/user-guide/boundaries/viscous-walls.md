# Viscous walls

`type = wall` is the no-slip wall. The keys you give select the thermal condition; roughness `ks` and emissivity `eps` are optional.

| Keys present | Wall condition | Code |
|--------------|----------------|:----:|
| `q` (`0` = adiabatic) | Prescribed heat flux, positive into the fluid | `301` |
| `T` | Isothermal | `302` |
| none | Inviscid slip wall (same as `symmetry`) | `300` |

```ini
[adiabatic]
type = wall
q    = 0.0           ; adiabatic

[heated]
type = wall
q    = 4.766e6       ; heat flux [W/m²]

[cold]
type = wall
T    = 300.0         ; isothermal [K]

[rough]
type = wall
q    = 0.0
ks   = 1.0e-4        ; equivalent sand-grain roughness [m]
```

## Roughness

`ks` is the equivalent sand-grain height. It acts only with a rough Spalart–Allmaras model (`SA-rough`, `SA-rough-QCR2000`), optionally with the turbulent-Prandtl correction `Prt-correction`. See [SA variants](../../theory/physics/turbulence/sa-variants.md#rough-walls-sa-rough).

## Wall temperature

- An isothermal wall uses its `T`.
- A heat-flux wall estimates its temperature from the cell and the heat flux across the half cell, with the laminar and turbulent conductivities. The energy flux is always the prescribed one.
- A wall temperature outside the fluid tables is brought within them, and counted at the end of the run.

## Wall output

`OUTPUT/wall.*` writes the same quantities on every face of every wall, oriented into the gas:

| Variable | Meaning |
|---|---|
| `y+` | $y^+$ of the wall cell (always written first) |
| `tauX tauY tauZ` | Traction of the gas on the wall, $\boldsymbol\tau\cdot\mathbf n$, $\mathbf n$ into the gas (group `mech`) |
| `pw` | Wall pressure (group `mech`) |
| `Tw`, `qw` | Wall temperature and heat flux, positive into the gas (group `thermal`) |
| `hs` | Sand-grain roughness of the wall cell, zero on smooth walls (always written last) |

A heat-flux wall writes its `q`; an isothermal wall writes the heat it conducts into the gas. The groups are chosen with `wall-variables`: see [Output](../configure/output.md#variables).
