# Run a case

## With `ARES.sh`

Each case folder holds the convenience script `ARES.sh`. Its options go before the task:

```bash
./ARES.sh compile          # build a local bin/ARES from the master build
./ARES.sh solve            # run in the foreground
./ARES.sh -p 4 solve       # 4 OpenMP threads
./ARES.sh -m 2 -p 4 solve  # 2 MPI processes × 4 OpenMP threads
./ARES.sh -b -p 4 solve    # in the background: output in logfile, PID in .ID
./ARES.sh kill             # stop a background run
```

Before the run, `solve`:

1. copies into `INPUT/` the files that ATLAS wrote into `fromATLAStoSolver/` since the last copy, without the phase prefix;
2. copies the solver `bin/ARES` of the repository into the `bin/` of the case when the two differ;
3. sets the environment and launches the binary.

## By hand

```bash
ulimit -s unlimited        # ARES uses a large stack
export KMP_STACKSIZE=100M  # stack per OpenMP thread (Intel)
export OMP_NUM_THREADS=4
./bin/ARES
```

!!! warning "Stack size"
    ARES allocates large automatic arrays. Without `ulimit -s unlimited` (and `KMP_STACKSIZE` with Intel OpenMP) the solver may crash with a segmentation fault on the first flux evaluation. `ARES.sh` does this for you.

With a build that links MPI, its runtime must be in the environment, also for a run of one process (Intel MPI: `source <oneAPI>/mpi/<version>/env/vars.sh`).

## Reading the log

ARES writes to the console, or to `logfile` with `-b`. The output has a banner, a **Loading** block, a **Set-up** summary, the **Physical model** and **Numerical scheme**, then one line per `shell-diter` iterations:

```text
 =========================================================================================
 Loading
 =========================================================================================
   Thermodynamics                 OK
   Transport                      OK
   Thermo inversion               OK
   Input file                     OK
   Initial conditions             OK
   Boundary conditions            OK
 =========================================================================================

 =========================================================================================
 Set-up
 =========================================================================================
 Domain
   Blocks                         1
   Cells                          13056
   Boundary faces                 26576
 ...
ARES | Iter =     1000 | Global iter =   501000 | Pressure residual = 0.264793E-04
ARES | Iter =     2000 | Global iter =   502000 | Pressure residual = 0.262362E-04
```

- A clean `Loading … OK` block means every input was read. *Thermo inversion* is the inverse table $h(p, T)$, built at loading to turn prescribed temperatures into enthalpies.
- `Iter` counts the iterations of this run; `Global iter` counts across restarts.
- The residual is that of the **pressure**: see [Run control](configure/run-control.md#the-residual).
- With a multigrid sequence the line names the grid level (`ARES Grid Level n | Iter = …`).
- `timer-diter = N` adds a wall-clock timing report every N iterations.

## How a run ends

| End | Exit code |
|---|---|
| A threshold is reached | 0 |
| An error at loading, at set-up, or in a re-read with `ini-error = stop` | 1 |
| The solution diverges | non-zero |

A divergence is caught on a value that is not finite, a negative pressure, or a pressure or enthalpy outside the fluid tables. ARES names the cell (`Integration failed at b, i, j, k`) and stops. With MPI, a divergence stops its own rank and the MPI launcher ends the run with a code of its own; errors that every rank finds, and set-up errors, stop all ranks together with code 1.

What to do when a run stops, or converges badly, is in [Diagnostics and troubleshooting](diagnostics.md).
