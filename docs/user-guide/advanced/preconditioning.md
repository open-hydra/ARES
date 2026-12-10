# Low-Mach preconditioning

As the Mach number falls, a density-based scheme loses both speed and accuracy: the acoustic waves set the time step, and the upwind dissipation, scaled on the sound speed, swamps the pressure field. Preconditioning rescales the acoustic waves to the flow speed, in the time step and in the flux.

```ini
[ARES-Numerics]
integration-variables   = prec
riemann-solver          = HLLC Prec
preconditioning-Uref    = -1.0     ; < 0: the local sound speed
preconditioning-eps-min = -1.0     ; < 0: 0.10
```

| Key | Default | Meaning |
|---|---|---|
| `integration-variables = prec` | `prim` | The preconditioned update and time step |
| `preconditioning-Uref` | −1 | Reference velocity $U_\text{ref}$; negative takes the local sound speed |
| `preconditioning-eps-min` | −1 | Lower cut-off of $(U_r/U_\text{ref})^2$; negative takes 0.10 |

All three are read at set-up only.

!!! warning "`prec` and `HLLC Prec` go together"
    `prec` takes `HLLC Prec`, and `HLLC Prec` takes `prec`: any other pairing stops the set-up. `PLLF` has its own low-Mach dissipation and is used without `prec`.

## Choosing the values

- **When**: internal flows at low Mach number, and any table of constant density (which cannot run with `prim`).
- **`preconditioning-Uref`**: leave it negative for general use. Give a positive global value when one velocity scale describes the whole domain: the supercritical hydrogen pipe of the V&V uses 600 m/s, the rough water pipe 120 m/s. A value of 0 divides by zero.
- **`preconditioning-eps-min`**: raise it above 0.10 if the solution is noisy near stagnation regions; lower it for accuracy at very low Mach. At Mach $M$, about $M/10$ makes runs at different Mach numbers the same problem in scaled variables, as in the [low-Mach cylinder](../../vv/low-mach-cylinder.md).

## When not to use it

**Steady runs only.** The preconditioner multiplies the pseudo-time term, so in a time-accurate run it changes the acoustic waves of the transient. ARES refuses `prec` at set-up with `time-accurate = true`, and in a time-accurate hydra coupling.

On a wall-resolved RANS boundary layer at moderate Mach number (the turbulent flat plate at Mach 0.2), the preconditioned update can settle into a limit cycle near the wall, while `prim` with `HLLC` converges. Use `prec` where the Mach number is really low.

The theory is in [Low-Mach Preconditioning](../../theory/numerics/time/preconditioning.md).
