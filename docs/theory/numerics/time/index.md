# Time Integration

ARES advances the semi-discrete equations with an explicit strong-stability-preserving (SSP) Runge–Kutta scheme, on the primitive variables. Steady runs march with a local time step and can be accelerated; time-accurate runs take the smallest local step everywhere.

| Topic | What it holds | Page |
|---|---|---|
| Runge–Kutta | The three schemes and the update of the primitive state | [Explicit Runge–Kutta](runge-kutta.md) |
| Time step | The additive CFL/VNN rule, the limits of each scheme | [Time-Step Limits](time-step.md) |
| Proofs | The stability limits and what supports them | [Derivation of the Limits](time-step-derivation.md) *(deep dive)* |
| Low Mach | Weiss–Smith preconditioning of the time derivative | [Low-Mach Preconditioning](preconditioning.md) |
| Smoothing | Implicit residual smoothing, steady runs | [Residual Smoothing](residual-smoothing.md) |
| Multigrid | Grid sequencing and the FAS cycle, steady runs | [Multigrid](multigrid/index.md) |

The turbulence sources are advanced with the same stages; their stiffness is treated as described in [Source-Term Advance](../../physics/turbulence/source-term-advance.md).
