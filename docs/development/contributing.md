# Contributing

Thank you for your interest in contributing to ARES. This page describes the development workflow, coding conventions, and the patterns for extending the solver.

---

## Development Workflow

```mermaid
gitGraph
    commit id: "main"
    branch feature/my-change
    checkout feature/my-change
    commit id: "implement"
    commit id: "test"
    checkout main
    merge feature/my-change id: "merge"
```

1. **Branch** — create a feature branch from `develop` (or `main`).
2. **Implement** — make focused commits.
3. **Test** — run the relevant case(s) and their `validate_*.py` (see [Testing](testing.md)).
4. **Push & PR** — open a pull request.
5. **Review** — address feedback; a maintainer merges when ready.

---

## Setting Up a Development Environment

```bash
# 1. Clone with submodules
git clone --recurse-submodules https://github.com/open-hydra/ARES.git
cd ARES

# 2. First build (writes CMakePresets.json)
./install.sh build --compilers=gnu --use-openmp

# 3. Iterative recompilation thereafter
./install.sh compile
```

!!! tip "CMakePresets.json"
    After the first `install.sh build`, subsequent builds only need `./install.sh compile` (or `cmake --build build`), reusing the recorded compiler paths and library locations.

---

## Coding Conventions

### Fortran style

| Rule | Detail |
|------|--------|
| **Kinds** | `iso_fortran_env`: `I4 => int32`, `R8 => real64` |
| **Implicit typing** | Always `implicit none` |
| **Intent** | Declare `intent(in/out/inout)` on every dummy argument |
| **Modules** | One module per file; public module name `ARES_<Name>` |
| **Privacy** | `private` by default; expose with explicit `public ::` |
| **Naming** | `Lib_*` computational routines · `Mod_*` types + pointers · `Wrap_*` driver wrappers · `obj_*` global singletons · `Register_*` registry population |

### Registry-driven input

Every `[ARES-*]` parameter is declared once via `reg%add(section, name, target, default, description, allowed, required)` in a `Register_*` routine (`src/lib/config/`). This single declaration:

- binds the value into its `obj_*` config singleton,
- validates it at run time,
- and is picked up by `DocGen` to (re)generate the [parameter registry](../user-guide/reference/registry.md): build and run `DocGen` (it writes `input-parameters.md`), copy its tables over those of the registry page, and keep the notes written by hand between them.

**Add new parameters through the registry — never read raw INI keys ad hoc.** This keeps the documentation and validation in sync with the code.

---

## Adding a New Riemann Solver

```mermaid
flowchart TD
    A["1. Implement riemann_New<br/>in numerics/fluxes/riemann/"] --> B["2. Match the Riemann<br/>procedure-pointer interface"]
    B --> C["3. Add a case in<br/>Assign_Riemann_Solver (Mod_Riemann)"]
    C --> D["4. Register the keyword<br/>in Register_Numerics"]
    D --> E["5. Add / extend a test case"]
    E --> F["6. Document in<br/>theory/riemann-solvers.md"]

    style A fill:#004d40,stroke:#80cbc4,color:#e0f2f1
    style F fill:#1b5e20,stroke:#a5d6a7,color:#fff
```

The interface (see `riemann_if` in `Mod_Riemann`) receives the left/right primitive states and the face normal and returns the five flux components:

```fortran
subroutine riemann_New(pl,ul,vl,wl,hl, pr,ur,vr,wr,hr, nx,ny,nz, &
                       F_r,F_u,F_v,F_w,F_E)
```

Add the keyword to `Assign_Riemann_Solver`'s `select case (obj_riemann%description)` and to the allowed-values list in `Register_Numerics` so it appears in the registry and is validated.

---

## Adding a New Turbulence Model

```mermaid
flowchart TD
    A["1. Implement Lib_MyModel.f90<br/>in physics/turbulence/"] --> B["2. Provide Eddy_Viscosity,<br/>Diffusive_Flux, Stress_Vector,<br/>Set_Wall_Values"]
    B --> C["3. Bind the pointers<br/>in Mod_RANS"]
    C --> D["4. Add the keyword<br/>in Register_Physics + Assign_Setup"]
    D --> E["5. Validate on a flat plate"]
    E --> F["6. Document in<br/>theory/turbulence.md"]

    style A fill:#4a148c,stroke:#ce93d8,color:#f3e5f5
    style F fill:#1b5e20,stroke:#a5d6a7,color:#fff
```

A model binds these procedure pointers in `Mod_RANS`:

| Pointer | Purpose |
|---------|---------|
| `Eddy_Viscosity` | Compute $\mu_t$ |
| `RANS_Diffusive_Flux` | Turbulent diffusion of the model variables |
| `Stress_Vector` | Viscous + Reynolds stress on a face |
| `RANS_Set_Wall_Values` | Wall boundary conditions |

Add the model name to the `turbulence` allowed list in `Register_Physics` so it is validated and documented.

---

## Layer Boundaries

Keep the dependencies of the folders as they are (see [Code Structure](structure.md#library-architecture)):

- **base/** is a leaf: it uses no other folder.
- **driver/** orchestrates: it alone reads `input.ini` (`Read_Ini`, the registry) and calls `Assign_Setup` of **config/**; no folder calls the wrappers of driver (`Mod_Multigrid` takes only `Allocate_Block` of `Mod_Allocate_Data`).
- The other folders read the configuration through the objects of `config/Config_Types_m` (`obj_*`), never through the readers of `input.ini`.
- **numerics/** and **physics/** call each other through the procedure pointers of `Mod_RANS` and the metric routines of `numerics/space`: a new model plugs into those pointers, not into the flux routines.

---

## Commit Messages

Use the imperative mood:

```
Add rotated-HLLC carbuncle fix for blunt-body cases

Blend HLLE in the velocity-difference direction with HLLC in the
orthogonal direction. Validated on the supercritical HTD case.
```

---

## Pull Request Checklist

Before submitting a PR, please verify:

- [ ] Code builds cleanly (`./install.sh build --compilers=gnu`) with no new warnings
- [ ] Every new procedure has `implicit none` and explicit argument `intent`s
- [ ] New input keys are added through the `Register_*` registry (not parsed ad hoc), so `DocGen` and the [parameter registry](../user-guide/reference/registry.md) stay in sync
- [ ] Layer boundaries are respected (see [above](#layer-boundaries))
- [ ] At least one `test/` case still validates (`./ARES.sh solve` + its `validate_*.py`); new functionality ships with a case where practical
- [ ] Documentation updated if user-facing behaviour changed
- [ ] Commit messages follow the convention above
