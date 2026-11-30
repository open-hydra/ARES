# Multigrid cycle (FAS)

CI tests `Multigrid.NoneInert`, `Multigrid.Start`, `Multigrid.Checks` and, with MPI, `MPIMultigrid`
(`docs/development/testing.md`): the keys of the FAS cycle, its start and that of the RANS equations in it, the
checks that stop a cycle that cannot work, and the cycle on two MPI ranks. The case is the coarse turbulent flat plate
of `../turbulence-smoke` (air, 40 x 32 cells) cut in two blocks of 20 x 32 cells joined by a connection face, on three
grid levels; every comparison is of every file of `OUTPUT/`, byte for byte. They check the implementation of the
cycle, not how fast it converges.

| Path | Content |
|------|---------|
| `run.sh inert \| start \| checks \| mpi` | the runs of each test in `runs/<mode>` and its checks |
| `make_case.py` | `ic.tec`, `bc.txt`, `bc2.txt` and `bc3.txt` of the two-block plate (the grid, initial boundary layer and tables of `../turbulence-smoke`) |

```bash
ARES_BIN=$PWD/../../bin/ARES ./run.sh start
ARES_BIN=$PWD/../../bin/ARES ARES_MPIEXEC=mpirun ./run.sh mpi
```
