# Initial conditions

The starting flow field is described by `[ICB-*]` blocks in `input.ini`. ATLAS ICB evaluates them on the mesh, with the fluid table, and writes the initial-condition file `ic.*`, which holds both the mesh and the field. The file format is in the [Reference](reference/initial-conditions.md); you can write it yourself if ATLAS is not available.

!!! info "No flow field in the `[ARES-*]` sections"
    The initial state is never written in the solver sections of `input.ini`: it lives in the `[ICB-*]` blocks.

## The `[ICB]` block

One `[ICB-Block<b>]` section per block:

```ini
[ICB-Block1]
phase    = air       ; optional: restricts the block to a named phase
p        = 1.0e5     ; static pressure [Pa]
T        = 555.0     ; static temperature [K]  (give T or h)
u        = 100.0     ; x-velocity [m/s]
rhoK     = 1.41e-3   ; rho*k      (two-equation models)
rhoOmega = 3924.0    ; rho*omega
```

`type` defaults to `homogeneous`, a uniform block. The other keys set the thermodynamic state, the velocity and the turbulence variables.

### Thermodynamic state

Give the pressure and **either** the enthalpy **or** the temperature:

- `p` + `h`: stored directly, the natural pair of the real-fluid table.
- `p` + `T`: the enthalpy comes from the inverse of the table at that temperature.

### Velocity

| Key(s) | Meaning |
|--------|---------|
| `u`, `v`, `w` | Cartesian components [m/s] |
| `vel` + `alpha`, `beta` | Speed with in-plane and out-of-plane angles [m/s, rad] |

### Turbulence

The transported variables of the model, with the names of the NASA [Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/) and a `rho` prefix. They are **density-weighted**, as ARES advances them:

| Key(s) | Model |
|--------|-------|
| `rhoNuTilde` | Spalart–Allmaras (all variants): $\rho\tilde\nu$, not the eddy viscosity |
| `rhoK`, `rhoOmega` | SST, Wilcox 2006: $\rho k$, $\rho\omega$ |
| `rhoRij`, `rhoOmega` | SSG/LRR: $\rho R_{ij}$ and $\rho\omega$ |

!!! info "Density-weighted here, specific at a boundary"
    The `[ICB-*]` keys are density-weighted because the $(p, h)$ table holds no density for ATLAS to multiply by. The [inlet keys](boundaries/inlets-outlets.md#turbulence-inflow) are the opposite: `nuTilde`, `k`, `omega`, `Rij` are specific, and ARES weights them with the density of the boundary state. ATLAS refuses the retired names `mit` and `kappa`; `mut` and `nut` name the eddy viscosity, an output, never an input.

## Field from a file

Any state key can be read from a table: give its `<key>-file` variant and a `<key>-direction` (`x`, `y`, `z`, `r`, `t`), and the values are interpolated as a 1-D profile along that coordinate. Without a direction the file is read as a 2-D or 3-D field. One field from a file makes the block *variable* (cell by cell) instead of homogeneous.

```ini
[ICB-Block1]
p           = 48.0e5
h-file      = inlet_profile.dat   ; enthalpy from a table ...
h-direction = y                   ; ... along y
u           = 100.0
```

## Zones in one block

A `direction` key splits a block into coordinate zones, each with its own section:

```ini
[ICB-Block1]
direction = x
zone1  = plenum
range1 = -0.1 0.0
zone2  = duct
range2 =  0.0 0.5

[plenum]
p = 48.0e5
T = 300.0
u = 0.0

[duct]
p = 46.0e5
T = 310.0
u = 100.0
```

## From an existing solution

To start from an earlier run, on the same or another mesh, give `old-solution`; ATLAS interpolates it onto the new mesh:

```ini
[ICB-Block1]
old-solution      = ../coarse/OUTPUT/field.tec
interpolation-law = index          ; outlaw | index | extrude
```

| `interpolation-law` | Mapping |
|---|---|
| `outlaw` | general, distance-weighted |
| `index` | index to index |
| `extrude` | 2-D to 3-D extrusion, with `theta` and `nz` |

`old-block-id` picks the source block (`0` = automatic). The result is an ordinary initial condition. To *continue* a run instead, see [Restart a simulation](restart.md).
