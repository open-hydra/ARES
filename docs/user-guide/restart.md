# Restart a simulation

A restart continues a run from a solution that ARES has already written: after an interruption, a queue time limit, or to run more iterations.

**You do not need a restart to run a case for the first time.** A new run uses `newrun = true`, the default.

## Restart or start fresh?

| What you want | Setting | Starting point |
|---|---|---|
| Start a new simulation | `newrun = true` | `INPUT/ic.*`; time and iterations start at zero |
| Continue a previous simulation | `newrun = false` | A solution in `OUTPUT/`; the run state saved with it is restored |
| Re-use an old field for a new simulation | `newrun = true` | Copy the old solution to `INPUT/ic.*` (with its `vtk/` folder for VTK) |

## How to resume

1. Keep the case directory and its `OUTPUT/`.
2. Set

    ```ini
    [ARES-Parameters]
    newrun = false
    ```

3. Launch ARES again from the same directory.

ARES reads `OUTPUT/field.*`, written at the end of a run, or else the highest-numbered `OUTPUT/field<N>.*`, in the `sol-format` format.

!!! warning "A run killed before its end"
    With `sol-overwrite = false`, `field.*` is written only at the end of a run. If an older `field.*` exists and a newer numbered solution after it too, ARES warns and names the newer file: copy it over `field.*` to restart from it.

## What a restart restores

Every solution stores the counters that decide what the run does next: the time, the global iteration count, the iteration of the grid level, the output numbering, the time of the last time-based output, the multigrid level and the reference residual of `res-threshold`.

A restart from a solution of the same kind of run (steady or time-accurate) goes on as the uninterrupted run would: the CFL ramp, the output cadence and numbering, the residual history, the probe rows and the multigrid level. Rows of `residual-history.dat` and of the probe files written after the solution are dropped before the restart appends its own.

A time-accurate restart from a steady solution starts a new transient at $t = 0$.

## Keep intermediate checkpoints

Before launching a long job, set an output interval and keep numbered snapshots:

```ini
[ARES-IO]
sol-diter     = 50000     ; steady runs
; sol-dtime   = 1.0e-3    ; time-accurate runs
sol-overwrite = false
```

Exceptions and limits (solutions of older versions, multigrid, `res-diter` above 1) are in [Restart details and limits](restart-details.md).
