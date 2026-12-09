# Turbulence

The model is chosen with `turbulence` in `[ARES-Physics]` (with `equations = navier-stokes`). Its options are in `[ARES-Turbulence]`; they are read for every run and used only when a model is active.

## Models

| `turbulence` | Type | Notes |
|---|---|---|
| `SA` | 1 equation | Spalart–Allmaras without $f_{t2}$ (SA-noft2 in the NASA TMR naming) |
| `SA-R`, `SA-RC` | 1 equation | + rotation, or rotation/curvature correction |
| `SA-QCR2000` | 1 equation | + quadratic constitutive relation (corner and secondary flows) |
| `SA-rough`, `SA-rough-QCR2000` | 1 equation | + sand-grain wall roughness |
| `SST`, `SST-RC` | 2 equations | Menter SST-2003, + rotation/curvature correction |
| `Wilcox2006` | 2 equations | Wilcox 2006 $k$–$\omega$ |
| `SSGLRR`, `SSGLRR-SD`, `SSGLRR-w2019`, `SSGLRR-w2019-SD` | 7 equations | SSG/LRR-$\omega$ Reynolds-stress model and its variants |
| `SAcomp` | — | Stops at set-up: the correction is not available |

The equations and constants of each model are in [Turbulence Modelling](../../theory/physics/turbulence/index.md).

## Options

```ini
[ARES-Turbulence]
Prt            = 0.90
point-implicit = .true.
```

| Key | Default | Meaning | Mid-run |
|---|---|---|---|
| `Prt`, `Sct` | 0.90 | Turbulent Prandtl and Schmidt numbers | yes |
| `point-implicit` | `false` | Steady runs: damp the stiff destruction terms near walls | yes |
| `omega-wall-bc` | `practical` | $\omega$ at the wall: Menter's `practical` value, or `asymptotic` (for comparison) | no |
| `wall-distance` | `exact` | Distance to the wall surface; `face-centre` reproduces runs of versions before 1.1 | no |
| `sst-production` | `incompressible` | SST production $\mu_t S^2$, or the exact `compressible` form | no |
| `k-energy-coupling` | `false` | SST, Wilcox 2006, SSG/LRR: $k$ in the total energy and in the stress tensor | no |
| `Prt-correction` | `false` | Turbulent-Prandtl correction on rough walls (with `SA-rough`) | yes |
| `sst-asymptotic` | `false` | SST only: impose the asymptotic $\omega$ in the first cells off the wall | yes |
| `sst-asymptotic-cells` | 1 | How many cells | yes |

## Point-implicit sources

The destruction terms of the turbulence equations are stiff near walls, where $\omega$ grows as $1/y^2$. In a steady run, `point-implicit = true` divides the increment of each turbulence equation by $1 + \Delta t\,d$, with $d$ the rate of its destruction. The converged solution does not change; the run keeps the mean-flow CFL near walls.

If the residual of $\omega$ (or $\tilde\nu$) is flat from the first iterations and the end of the run reports turbulence variables below zero, switch it on.

In time-accurate runs the factor is not applied, because it would make the solution first-order in time. The sources stay explicit and the local time step includes their stiffness instead; a `point-implicit = true` in `input.ini` gives a warning at start-up. See [Source-Term Advance](../../theory/physics/turbulence/source-term-advance.md).

## SST variants

`sst-production` and `k-energy-coupling` together span the SST variants of the NASA TMR:

| `sst-production` | `k-energy-coupling = false` | `k-energy-coupling = true` |
|---|---|---|
| `incompressible` | SST-2003m | SST-2003s |
| `compressible` | SST-2003e | SST-2003 |

They matter where compressibility, or $k$ against the kinetic energy of the mean flow, is not small. See [Menter SST](../../theory/physics/turbulence/sst.md) and [Energy Coupling](../../theory/physics/turbulence/energy-coupling.md).

## Rough walls

Give the wall a sand-grain height `ks` ([Viscous walls](../boundaries/viscous-walls.md#roughness)) and use `SA-rough` or `SA-rough-QCR2000`; the $k$–$\omega$ models have no rough variant. A rough wall raises the friction more than the heat transfer, so a constant `Prt` over-predicts the heat flux: `Prt-correction = true` adds a roughness increment to `Prt` near the wall. See [SA variants](../../theory/physics/turbulence/sa-variants.md#rough-walls-sa-rough) and the [V&V case](../../vv/prt-correction.md).

## Limits

- `SA-RC` and `SST-RC` hold for steady flows only: time-accurate runs with them print a warning.
- `SSGLRR` on a 3-D sector closed by type `200` stops at set-up.
- `cycle-turbulence = true` of the multigrid cycle is refused with SSG/LRR.
- At the end of a RANS run in which a stage made $\tilde\nu$, $k$ or $\omega$ negative, one line gives how many cell updates had such a stage: see [Diagnostics](../diagnostics.md).
