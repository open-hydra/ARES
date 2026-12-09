# Inlets and outlets

Inlet data is given in the laboratory frame. The keys you give select the inlet.

| Keys present | Inlet | Code |
|--------------|-------|:----:|
| `g` + `T` | Subsonic: mass flux and static temperature | `404` |
| `mach` + `T` + `p` | Supersonic: Mach number, static temperature and pressure | `405` |

```ini
[inflow]
type  = inlet
g     = 59.29        ; mass flux [kg/(m² s)]
T     = 555.0        ; static temperature [K]
k     = 2.25e-3      ; free-stream k      (two-equation models)
omega = 6250.0       ; free-stream omega
```

ARES has no inlet at total pressure and temperature.

## Flow direction

`alpha` and `beta` set the direction; without them the inflow is normal to the face. The two inlets read them differently:

| Inlet | `alpha`, `beta` |
|---|---|
| Mass flux (`404`) | Angles in the $x$–$y$ and $x$–$z$ planes: $V_y/V_x = \tan\alpha$, $V_z/V_x = \tan\beta$ |
| Supersonic (`405`) | Azimuth and elevation: direction $(\cos\alpha\cos\beta,\ \sin\alpha\cos\beta,\ \sin\beta)$ |

The two agree when one of the angles is zero.

The mass flux `g` is positive into the domain. Zero, or a negative value on face 1, 3 or 5, stops the set-up: an inlet only lets gas in, so give a face where gas leaves an outlet or extrapolation instead.

## Turbulence inflow

| Model | Keys |
|---|---|
| Spalart–Allmaras | `nuTilde` |
| SST, Wilcox 2006 | `k`, `omega` |
| SSG/LRR | `Rij`, `omega` |

!!! info "Boundary turbulence values are specific"
    `nuTilde` (m²/s), `k` (m²/s²), `omega` (1/s) and `Rij` (m²/s², the three normal stresses; the shear stresses are set to $10^{-8}$) are the **specific** quantities of the NASA [Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/). ARES multiplies them by the density of the boundary state. The [`[ICB-*]` keys](../initial-conditions.md#turbulence) are the opposite, already density-weighted; ATLAS refuses them in a boundary section, as it refuses the retired `mit` and `kappa`.

## Outlet

`type = outlet` (code `406`) prescribes a back pressure:

```ini
[outflow]
type = outlet
p    = 46.11e5       ; back pressure [Pa]
```

An outlet with `p = 0` reverts to extrapolation.

## Relaxation factor

`rf` (default 1) blends the boundary value with the cell. Only the supersonic inlet uses it: $M = \text{rf}\,M_\text{bc} + (1 - \text{rf})\,M_\text{cell}$, and the same for the pressure.

## When the gas flows the wrong way

For each flux evaluation:

- an inlet whose boundary cell has the gas not moving into the domain, or at rest, acts as a slip wall;
- an outlet whose boundary cell has the gas moving into the domain acts as a slip wall.

At the end of a run in which this happened, one line gives the number of evaluations of each kind.

!!! warning "Do not start an inlet at rest"
    The mass-flux inlet takes nothing from the cell velocity. A case started at rest, with the outlet at the initial pressure, never starts moving. Start such a case with a velocity into the domain at the inlet.
