# Validation and runtime changes

ARES checks `input.ini` at start-up and re-reads it during the run. This page says what stops a run, and which changes take effect while it is running.

## At start-up

Each of these stops the run with a message and exit code 1 (with MPI, every rank stops):

- `input.ini` cannot be opened, is empty, or cannot be parsed (no section, a malformed line).
- A required key is missing, or a key is written with no value.
- A value does not read as the type of its parameter:
    - a real must be a finite number: not a word, `NaN`, `0,5`, or `1e999`;
    - an integer has no decimal point and no exponent: not `2.0` or `1e3`;
    - a logical starts with `T` or `F`, after an optional period: not `yes` or `1`;
    - a list holds no more values than its parameter.
- A value is outside the rule of its parameter (column *Allowed* of the [Parameter Registry](../reference/registry.md)): a bound such as `> 0`, an interval such as `in (0, 1]`, a list of names.
- An earlier key that is no longer read ([Input file basics](../input-file.md#input-files-of-earlier-versions)).

Two cases only warn, with the line, and the run goes on:

- a line `key = value` whose key the INI reader does not give in its section (the parameter keeps its default);
- a key of an `[ARES-*]` or probe section that ARES does not have, such as `turbulance = SA`.

The `[HYDRA-*]` sections of a coupled input and the sections of the other solvers are not checked.

## During the run

Every `ini-diter` iterations (10000 by default) ARES re-reads `input.ini` and checks it again. With MPI, rank 0 reads it and passes its text to every rank, so all ranks take the same values.

### What a re-read changes

Only the keys that the solver reads at every step take the new value:

| Takes effect | Keys |
|---|---|
| Yes | `cfl`, `vnn`, `cfl-rise-threshold`, `Prt`, `Sct`, `irs-variables`, the thresholds of `[ARES-Parameters]`, every output interval (`…-diter`, `…-dtime`), `sol-overwrite`, `level<n>-iter`, `prolongated-diter`, the keys of the FAS cycle |
| Yes, but not meant to change | `sol-format`, `Prt-correction`, `point-implicit`, `sst-asymptotic` |
| No, with a warning | `time-accurate`, `k-energy-coupling`, `irs-beta` |
| No | `equations`, `turbulence`, `space-reconstruction`, `flux-limiter`, `riemann-solver`, `time-scheme`, `preconditioning-Uref`, `preconditioning-eps-min`, `levels` |

A key removed or commented out keeps the value it had. To switch something off during the run, give the key its off value.

A typical use: start with conservative `cfl` and `vnn`, watch the residual, raise them once the transient has passed; or start writing numbered snapshots as soon as a run misbehaves.

### Errors of a re-read

`ini-error` in `[ARES-IO]` decides what an error does (a file that cannot be read, a value of the wrong type, out of its rule, not finite):

| `ini-error` | Effect |
|---|---|
| `warn` (default) | The whole reading is discarded. ARES warns with the iteration, the key and its value, and goes on with every value it had before. |
| `stop` | The run stops with the message and exit code 1, as at start-up. |

At start-up every error stops the run, whatever `ini-error` says.
