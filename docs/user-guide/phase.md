# Real-fluid tables

ARES takes every thermodynamic and transport property of the fluid from a **table on a pressure–enthalpy grid**. You request the table with a `[GPB-*]` block in `input.ini`; ATLAS GPB samples the fluid and writes the tables; ARES reads them at start-up through the FLINT library.

For what the table holds and how the solver uses it, see [Thermodynamic Properties](../theory/physics/thermo/index.md). For the file layout, see [Fluid table files](reference/phase-format.md).

## The `[GPB]` block

```ini
[GPB-Phase1]
type   = real-fluid     ; the real-fluid phase
name   = air            ; optional label, prefixes the generated files
fluid  = air            ; the fluid, passed to the property backend
pmin   = 0.80e5         ; pressure range [Pa]
pmax   = 2.0e5
Tmin   = 280.0          ; temperature range [K]
Tmax   = 340.0
NP     = 200            ; pressure grid points
NH     = 200            ; enthalpy grid points
thermo = coolprop       ; property backend (optional)
```

| Key | Required | Meaning |
|-----|:--------:|---------|
| `type` | ✓ | `real-fluid` |
| `fluid` | ✓ | Fluid name for the backend (`air`, `parahydrogen`, …) |
| `pmin`, `pmax` | ✓ | Pressure range [Pa] |
| `Tmin`, `Tmax` | ✓ | Temperature range [K] |
| `name` | — | Phase label; prefixes the generated files |
| `NP`, `NH` | — | Grid points in pressure and enthalpy (default 200 each) |
| `thermo` | — | Property backend (default `coolprop`; `model` is its former name, still read with a warning) |

## Choosing the backend

| `thermo` | Properties from | Use |
|----------|-----------------|-----|
| `coolprop` (default) | CoolProp reference equation of state | Accurate properties of a pure fluid |
| `redlich-kwong` | Redlich–Kwong cubic equation of state (Cantera) | Cubic approximation |
| `peng-robinson` | Peng–Robinson cubic equation of state (Cantera) | Cubic approximation |
| `custom` | the `RealFluid` class of `custom.py`, in the case folder, that `fluid` names | A fluid of your own, such as a perfect gas or a fluid that CoolProp lacks transport for |
| `constant` | constant `cp`, `rho`, `mu`, `k` and `a` given in the block (`fluid` is a label) | A check without property variation |

!!! warning "Constant density needs preconditioning"
    A `constant` table has a density that does not depend on $p$ or $h$, so the primitive update cannot run on it: use `integration-variables = prec` with `HLLC Prec`. A calorically perfect gas (`custom`) has $\rho = p/(RT)$ and runs with either update.

## Choosing the range

ATLAS samples $[p_\text{min}, p_\text{max}]$ and the enthalpy band of $[T_\text{min}, T_\text{max}]$ (from the corners $(T_\text{min}, p_\text{min})$ and $(T_\text{max}, p_\text{max})$), so the table is stored directly in $(p, h)$.

!!! warning "Stay inside the table"
    Properties are valid only inside the tabulated box. Choose the range so that it brackets every state of the flow, transients included.

    - An initial condition with a cell outside the box, or a temperature or pressure of `bc.txt` outside it, stops the set-up and names the cell or the line.
    - During the run, a state up to one table cell below $p_\text{min}$ or $h_\text{min}$ is extrapolated from the first cell. A state farther out, or at or beyond $p_\text{max}$ or $h_\text{max}$, stops the run with the cell and its state.
    - Wall temperatures (heat-flux walls, walls coupled to a solid) and the ghost states of walls are brought within the tables instead, and counted at the end of the run.

## Choosing the resolution

`NP` and `NH` set the grid points in pressure and enthalpy. A finer grid lowers the interpolation error where the properties change steeply, as across the pseudo-critical line of a supercritical fluid, at the cost of a larger file. The default $200\times200$ suits most gases; the supercritical hydrogen case of the [V&V](../vv/htd.md) uses $800\times800$.

!!! note "Regenerate both tables together"
    `thermo.dat` and `transport.dat` share one $(p, h)$ grid. If you change the range or the resolution, regenerate both with ATLAS.
