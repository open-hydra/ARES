# Equations

`[ARES-Physics]` sets the flow regime.

```ini
[ARES-Physics]
equations  = navier-stokes   ; euler | navier-stokes
turbulence = SST             ; RANS model, default none
```

| `equations` | `turbulence` | Regime |
|---|---|---|
| `euler` | `none` | Inviscid |
| `navier-stokes` | `none` | Laminar |
| `navier-stokes` | a model | RANS |

`euler` takes no turbulence model: naming one stops the run at set-up. `schmidt` is accepted for compatibility with MOSE and unused: ARES solves a single fluid.

ARES solves a single real fluid: there are no species, no chemistry and no rotating frame. The fluid is defined entirely by its [tables](../phase.md).

| What | Page |
|---|---|
| The models of `turbulence` and their options | [Turbulence](turbulence.md) |
| The equations themselves | [Governing Equations](../../theory/physics/governing-equations/index.md) |
