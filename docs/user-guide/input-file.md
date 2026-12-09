# Input file basics

ARES is configured with one INI file, `input.ini`, in the case directory. ATLAS reads the same file: it takes the pre-processing sections and writes the data of `INPUT/`, while ARES takes the solver sections.

## Structure

```ini
[SECTION-NAME]
parameter = value
```

A minimal set of solver sections:

```ini
[ARES-Parameters]
iter-threshold = 700000

[ARES-Physics]
equations  = navier-stokes
turbulence = SST

[ARES-Numerics]
cfl                   = 0.6
time-accurate         = false
time-scheme           = RK3
integration-variables = prim
space-reconstruction  = MUSCL
flux-limiter          = vanleer
riemann-solver        = HLLC
```

**Rules in one minute.**

- Section and key names are case-sensitive. Copy the spelling from the [Parameter Registry](reference/registry.md).
- A key you leave out takes its default, silently. The required keys (column *Required* of the registry) have no usable default.
- Full-line comments start with `!`, `;` or `#`, also when the line holds `=` or a bracket. After a value only `;` starts a comment (`cfl = 0.9 ; CFL number`): a `#` or `!` after a value is part of the value.
- A key that ARES does not know, in an `[ARES-*]` or probe section, is warned about and ignored.
- A wrong value stops the run at the start. See [Validation and runtime changes](configure/input-validation.md).

## Solver sections

| Section | Controls | Page |
|---------|----------|------|
| `[ARES-Parameters]` | When the run starts and stops | [Run control](configure/run-control.md) |
| `[ARES-Physics]` | Equations and turbulence model | [Equations](configure/equations.md) |
| `[ARES-Turbulence]` | Turbulence-model options | [Turbulence](configure/turbulence.md) |
| `[ARES-Numerics]` | Time scheme, time step, reconstruction, Riemann solver, smoothing, preconditioning | [Numerics](configure/numerics.md) |
| `[ARES-Multigrid]` | Grid sequencing and FAS cycles | [Multigrid](advanced/multigrid.md) |
| `[ARES-IO]` | Solution files, output frequency, re-reading the file | [Output and probes](configure/output.md) |
| `[ARES-Probes]` | Point probes for time histories | [Output and probes](configure/output.md#probes) |

## Pre-processing sections (ATLAS)

These define the case. ATLAS reads them, with the mesh `mesh.tec` of the case folder, and writes the data of `INPUT/`. Their full description is in the [ATLAS documentation](https://open-hydra.github.io/ATLAS/).

| Section | Role | Page |
|---------|------|------|
| `[GPB-*]` | The fluid table | [Real-fluid tables](phase.md) |
| `[ICB-*]` | The initial flow field of each block | [Initial conditions](initial-conditions.md) |
| `[BCB-*]` | The boundary type of each block face | [Boundary conditions](boundary-conditions.md) |

## Input files of earlier versions

Some keys of ARES 0.x are no longer read. ARES stops at set-up when it finds them, and says where each one went:

| Earlier key | Now |
|-------------|-----|
| `[ARES-Parameters]` `simulation-type = euler` | `[ARES-Physics]` `equations = euler` |
| `[ARES-Parameters]` `simulation-type = laminar` | `[ARES-Physics]` `equations = navier-stokes` |
| `simulation-type = turbulent` + `[ARES-RANS]` `turbulence-model = <model>` | `[ARES-Physics]` `equations = navier-stokes`, `turbulence = <model>` |
| `[ARES-RANS]` `Sc` | `[ARES-Physics]` `schmidt` |
| `[ARES-RANS]` `Prt`, `Sct`, `point-implicit`, `Prt-correction`, `sst-asymptotic`, `sst-asymptotic-cells` | `[ARES-Turbulence]`, same names |
| `[ARES-IO]` `ini-format` | `[ARES-IO]` `ic-format` |

`time-scheme` is required: an input without it stops at set-up.
