# Diagnostics and troubleshooting

## Quick triage

| Symptom | First thing to try |
|---|---|
| Diverges within the first iterations, from a uniform field | `cfl-rise-threshold` ([Run control](configure/run-control.md#getting-a-run-off-the-ground)) |
| Step pinned however high `cfl` goes | The diffusive limit is binding: `vnn`, or the near-wall spacing ([Time step](advanced/time-step.md)) |
| Stalls at low Mach, residual flat | `integration-variables = prec` with `HLLC Prec` ([Preconditioning](advanced/preconditioning.md)) |
| `prec` on a wall-resolved RANS boundary layer: residual stuck at a level, periodic | A limit cycle of the preconditioned update; use `prim` with `HLLC` |
| RANS: residual of $\omega$ or $\tilde\nu$ flat from the start, turbulence variables below zero at the end | `point-implicit = true` ([Turbulence](configure/turbulence.md#point-implicit-sources)) |
| Residual oscillates without dropping | A more dissipative `flux-limiter`, or `first-order` to re-establish the field |
| Stable but too slow | `irs-beta > 0` with a higher `cfl`, or a multigrid cycle |
| A case at rest never starts moving | Start with a velocity into the domain at the mass-flux inlet ([Inlets](boundaries/inlets-outlets.md#when-the-gas-flows-the-wrong-way)) |
| A state outside the fluid tables | Widen the `[GPB]` range ([Real-fluid tables](phase.md#choosing-the-range)) |
| Diverged and no usable output | `sol-overwrite = false` with an interval, and run again |

## Messages at the end of a run

Some events are counted during the run and reported once, at its end. A run in which none happened prints nothing.

| Line | Meaning | What to do |
|---|---|---|
| `Turbulence variables below zero after a stage (set to the floor): <n>` | Cell updates in which a stage made $\tilde\nu$, $k$ or $\omega$ negative before the floor | A few at the start are harmless. Many: `point-implicit` (steady) or the CFL ramp (time-accurate) |
| The flux evaluations in which an inlet or an outlet acted as a slip wall | The gas of a boundary cell moved the wrong way | Check the initial field and the back pressure |
| `Ghost cells of walls and 400 faces, fills with the extrapolation cut: …` | A ghost value was limited: a quantity changing by more than a factor two between the first two cells, a cell 1.5 times hotter than an isothermal wall, or a ghost state outside the tables | The gradients next to that face are first order there; refine the wall |
| The wall temperatures brought within the fluid tables | Heat-flux or coupled walls whose temperature left the tables | Widen the `[GPB]` range |

## Inflow through extrapolation faces

An extrapolation face (`400`) lets gas in with the state of its boundary cell. The run says when that happens:

- the first time gas enters through a face of a block (on each grid level): one line with the block, the face, the iteration and the largest $|w|/a$ among the entering faces, $w$ the velocity across the face and $a$ the speed of sound;
- one more line each time that value grows tenfold;
- at the end of the run, the number of flux evaluations with inflow and the largest $|w|/a$.

| $\lvert w\rvert/a$ | Usually |
|---|---|
| about $10^{-9}$ or less | Round-off only, as on the side faces of a 1-D case |
| $10^{-6}$ to $10^{-3}$ | Small motions: oscillations near a shock or a block junction, a weak cross flow |
| $10^{-2}$ and above | Gas really enters: the inlet of a truncated domain, or a free boundary that draws gas in |

If the outside state is known, an [inlet](boundaries/inlets-outlets.md) is the better condition.

## Stops at set-up

Most errors in the inputs stop the set-up with a message that names the file, the line, the block or the cell. The rules are on the pages of each input:

| Input | Page |
|---|---|
| `input.ini` | [Validation and runtime changes](configure/input-validation.md) |
| `bc.txt` | [Boundary-condition records](reference/boundary-conditions.md#checks) |
| The mesh | [The case directory](case-directory.md#mesh-type), [Mesh geometry](../theory/numerics/spatial/geometry.md#checks-of-the-cells-at-set-up) |
| The fluid tables | [Real-fluid tables](phase.md#choosing-the-range) |
