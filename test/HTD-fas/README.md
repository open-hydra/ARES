# Heat-transfer deterioration with the multigrid cycle (HTD-fas)

The case of `../HTD` with the multigrid cycle (FAS): a W cycle on four grid levels, against the run of `../HTD` on one
level. Results: `docs/vv/htd.md`, section "Multigrid cycle".

## Files

| Path | Content |
|------|---------|
| `input.ini` | the `input.ini` of `../HTD` with `[ARES-Multigrid]` (4 levels, 20,000 iterations on each coarse level, `cycle = w`), `MG-levels = 4` in `[ATLAS-Parameters]` and `iter-threshold = 100000000`, so that the run ends at `res-threshold` |
| `ARES.sh` | link to `../compressible-nozzle/ARES.sh` (`solve`, `kill`; the options before the task) |
| `MESH/mesh.tec` | the mesh of `../HTD` with 32 + 104 cells along the pipe instead of 30 + 100, so that both blocks halve three times; 96 cells across, the same radial distribution and axis |

## Run

```bash
cd test/HTD-fas
cp MESH/mesh.tec .
ATLAS GPB ICB BCB                          # -> fromATLAStoSolver/ (GPB takes more than 10 minutes)
./ARES.sh -b -p 8 solve                    # W cycle; logfile
```

The run on one level is the same input without `[ARES-Multigrid]`, in another folder. With 8 threads each on identical
cores, the one level ends at the pressure residual 2.34e-6 in 14.2 h, the W cycle reaches it in 6.2 h (and ends at
2.0e-8, since `res-threshold` is relative to the first iteration of each grid level); the two solutions differ by at
most 2e-5 K in the wall temperature.
