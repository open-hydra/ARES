# Riemann Solvers

At every face the convective flux comes from an approximate solution of the Riemann problem between the reconstructed left and right states. `riemann-solver` chooses among six solvers. Given $(p, \mathbf u, h)_{L,R}$ and the face normal, each returns the flux of mass, momentum and energy, with the speed of sound of the real-fluid table.

| `riemann-solver` | Family | Low-Mach | Notes | Page |
|------------------|--------|:--------:|-------|------|
| `Rusanov` | Lax–Friedrichs | no | Most robust, most diffusive | [Lax–Friedrichs](lax-friedrichs.md) |
| `PLLF` | Lax–Friedrichs | own $U_r$ | Rusanov with a low-Mach dissipation; without `prec` | [Lax–Friedrichs](lax-friedrichs.md#pllf) |
| `HLLE` | HLL, two waves | no | Positivity-preserving; smears contacts | [HLL Family](hll.md#hlle) |
| `HLLC` | HLL, three waves | no | **Default**; resolves contacts and shear | [HLL Family](hll.md#hllc) |
| `HLLC Prec` | HLL, three waves | **yes** | HLLC with preconditioned wave speeds; with `prec` only | [HLL Family](hll.md#hllc-prec) |
| `HLLC Rotated` | hybrid | no | Carbuncle-resistant; 2-D meshes only | [Rotated HLLC](rotated-hllc.md) |

## Choosing a solver

| Flow | `riemann-solver` | Why |
|------|------------------|-----|
| General subsonic or transonic | `HLLC` | Accurate and robust |
| Low Mach, with `integration-variables = prec` | `HLLC Prec` | Dissipation scaled as $M \to 0$; the only solver taken with `prec` |
| Strong shocks on a blunt body, 2-D | `HLLC Rotated` | Resists the carbuncle |
| Start-up, bad cells, robustness over resolution | `Rusanov`, `HLLE` | Most diffusive, most stable |

1. **Start robust, then refine.** Begin a difficult case with `HLLE` or `Rusanov`, then switch to `HLLC` once the residual falls cleanly.
2. **Pair the preconditioned solver with the preconditioned update.** Any other pairing stops the set-up.
3. **Carbuncle.** If a bow shock develops odd–even decoupling on a 2-D mesh, move to `HLLC Rotated`.
4. **Fine meshes** benefit from `HLLC`, which does not smear boundary layers.
