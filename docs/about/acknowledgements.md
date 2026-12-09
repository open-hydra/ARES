# Acknowledgements

To cite ARES, use the authors and the version given in [`CITATION.cff`](https://github.com/open-hydra/ARES/blob/main/CITATION.cff) at the repository root.

## Built On

ARES stands on several open-source libraries:

| Library | Role |
|---------|------|
| [FLINT](https://github.com/MarcoGrossi92/FLINT) | Real-fluid thermodynamic & transport tables |
| [ORION](https://github.com/MarcoGrossi92/ORION) | Multi-format structured-grid I/O |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | ODE integrators, required by FLINT |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI configuration parser |

- **FLINT** reads and interpolates the tabulated $(p,h)$ real-fluid equation of state and transport properties that make ARES a real-fluid solver; ATLAS GPB writes the tables, from CoolProp or the other sources of [Real-fluid tables](../user-guide/phase.md).
- **ORION** handles all structured-grid input and output across the Tecplot (ASCII / binary via TecIO) and VTK formats.
- **FiNeR** parses the `input.ini` configuration that drives both ARES and the registry-based parameter documentation.

It is also indebted to the wider CFD community whose methods it implements — the authors of the Riemann solvers, turbulence closures, and preconditioning techniques cited throughout the [Theory Guide](../theory/index.md).

---

## Documentation Tools

This documentation is built with:

- **[Zensical](https://zensical.org/)** — static-site generator, reading the MkDocs configuration.
- **[Material for MkDocs](https://squidfunk.github.io/mkdocs-material/)** — theme and UI components.
- **MathJax** (via `pymdownx.arithmatex`) for the equations and **Mermaid** (via `pymdownx.superfences`) for the diagrams.

---

## License Compliance

ARES is distributed under the [GNU General Public License v3.0](license.md). The bundled dependencies carry licenses compatible with redistribution under GPL-3.0 (FLINT, ORION, FiNeR are open-source; TecIO is optional and only linked when explicitly enabled). When redistributing ARES or derivative works, the GPL-3.0 source-disclosure and share-alike terms apply.
