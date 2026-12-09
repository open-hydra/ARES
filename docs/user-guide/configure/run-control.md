# Run control

`[ARES-Parameters]` decides how a run starts and when it stops; `time-accurate` in `[ARES-Numerics]` decides what kind of run it is.

```ini
[ARES-Parameters]
newrun         = true      ; false = restart from OUTPUT/
iter-threshold = 500000
res-threshold  = 1e-8      ; steady runs only
time-threshold = 1e30      ; time-accurate runs
```

| Key | Default | Meaning | Mid-run |
|---|---|---|---|
| `newrun` | `true` | Start from `INPUT/ic.*`; `false` continues from `OUTPUT/` ([Restart](../restart.md)) | start |
| `iter-threshold` | 10⁹ | Stop after this many iterations | yes |
| `res-threshold` | 1e-10 | Steady runs: stop when the pressure residual has fallen by this factor from the first iteration (of each grid level) | yes |
| `time-threshold` | 1e30 | Time-accurate runs: stop at this physical time [s] | yes |

## Steady or time-accurate?

`time-accurate` changes the meaning of everything else.

| | `time-accurate = false` | `time-accurate = true` |
|---|---|---|
| Time step | **local**: every cell marches at its own stability limit | **global**: every cell takes the smallest local step |
| Physical time | not advanced; output files carry minus the global iteration count as their time | accumulated, $t \mathrel{+}= \Delta t$ |
| Ends at | `res-threshold` or `iter-threshold` | `time-threshold` or `iter-threshold` (`res-threshold` does not end it) |
| Use for | steady RANS, the fastest route to a converged field | unsteady flows, where the transient is the answer |

Local time stepping is a convergence accelerator, not a physical integration: the intermediate states are meaningless. In a steady run, **watch the residual, not the time**. `time-accurate` is read at set-up only.

## The residual

ARES monitors the **pressure** residual: the L2 norm (square root of the sum over the cells, not a mean) of the change of $p$ in one iteration. It is a change per iteration, not a time derivative, so it grows with `cfl`.

- `res-threshold` is relative to the residual of the first iteration. With `cfl-rise-threshold = N` that first step is N times smaller than nominal, and so is the reference.
- With `res-diter = N` the residual, and the stop test, are evaluated every N iterations only.
- `Global iter` in the log counts across restarts; `Iter` counts within the current run.

## Getting a run off the ground

The most common failure is not a bad scheme but the first fifty iterations. A uniform initial field against a strong boundary condition (an imposed heat flux, a large pressure ratio, an impulsive inflow) gives a transient far more violent than the solution it converges to.

`cfl-rise-threshold = N` in `[ARES-Numerics]` ramps the time step linearly over the first N iterations: $1/N$ of nominal at iteration 1, full at iteration N. It scales $\Delta t$ itself, so the convective and the diffusive limits ramp together.

Typical values are a few hundred to a few thousand iterations. If a case diverges in the first iterations and is stable afterwards, try this first, before lowering `cfl` for the whole run.

!!! warning "k–ω models in time-accurate runs"
    With SST or Wilcox 2006, a time-accurate start far from the wall value of $\omega$ (100 times or more below it) needs the ramp: without it the first step can make $\omega$ negative.
