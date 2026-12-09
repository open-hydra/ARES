# Residual smoothing

Implicit residual smoothing (IRS) smooths the residual before each update, which widens the stability range of the explicit scheme: it is how a steady run takes a `cfl` that the bare Runge–Kutta scheme would not tolerate.

```ini
[ARES-Numerics]
irs-beta      = 0.5     ; > 0 switches IRS on
irs-variables = all     ; all | flow
cfl           = 1.5
```

| Key | Default | Meaning | Mid-run |
|---|---|---|---|
| `irs-beta` | 0 | Smoothing coefficient; IRS is on when it is above 0 | no |
| `irs-variables` | `all` | `all`: every residual, the turbulence equations too; `flow`: mass, momentum and energy only | yes |

## Choosing the values

- `irs-beta = 0.5` damps the shortest wave the most; a larger value damps it less. The useful range is a few tenths.
- IRS costs a sweep per direction per stage: it pays only if it lets you raise `cfl` by more than that.
- `all` suits Spalart–Allmaras. With the $k$–$\omega$ models use `flow`: they can diverge with `all`.

## Limits

- **Steady runs only.** The smoothed residual is not the residual of the equations, so a run with IRS does not follow the transient. ARES refuses IRS at set-up with `time-accurate = true`.
- IRS changes the path to the steady state, not the steady state.
- `irs-beta` is read at set-up only, where the work arrays are allocated: a new value during the run is ignored, with a warning.
- With a multigrid cycle, start with `irs-beta = 0`.

The derivation is in [Residual Smoothing](../../theory/numerics/time/residual-smoothing.md).
