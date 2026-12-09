---
title: Overview
---

# Overview

ARES (**A** **R**eal-fluid **E**quations **S**olver) is an open-source compressible-flow solver for the Euler and Navier–Stokes equations on multi-block structured grids, written in modern Fortran. It is built specifically for **real-fluid** flows — thermodynamic and transport properties are evaluated from tabulated real-fluid data — and it includes low-Mach preconditioning so that the same density-based scheme remains accurate from nearly incompressible to hypersonic regimes.

---

## Hydra CFD Suite

ARES is the **real-fluid compressible-flow solver** of the **Hydra** CFD ecosystem — an integrated suite of tools for multi-physics simulation of complex systems.

| Component | Role | Status |
|-----------|------|--------|
| [**ATLAS**](https://github.com/open-hydra/ATLAS) | Pre-processor: mesh generation, initial & boundary conditions, real-fluid thermodynamic tables | Separate package |
| **ARES** | Solver: compressible Euler / Navier–Stokes for real fluids | This package |
| [**MOSE**](https://github.com/open-hydra/MOSE) | Solver: compressible Euler / Navier–Stokes for ideal gases with finite-rate chemistry | Separate package |
| [**FUSS**](https://github.com/open-hydra/FUSS) | Solid heat-conduction solver | Separate package |
| [**GROOT**](https://github.com/open-hydra/GROOT) | Radiative-transfer solver | Separate package |

!!! info "ARES and ATLAS"
    The data ARES consumes (mesh, initial conditions, boundary conditions, real-fluid property tables) is **produced by ATLAS**. In the Hydra workflow, a single `input.ini` drives both: ATLAS reads its own `[GPB-*]`, `[ICB-*]` and `[BCB-*]` sections, with the mesh, to generate the case data in `INPUT/`, and ARES reads its `[ARES-*]` sections to solve. See the [User Guide](user-guide/run-a-case.md) for the file formats if you prepare the input manually.

---

## ARES Capabilities

ARES solves the compressible Navier–Stokes equations in conservative form:

$$
\frac{\partial \mathbf{U}}{\partial t}
+ \nabla\!\cdot\!\mathbf{F}^{c}(\mathbf{U})
= \nabla\!\cdot\!\mathbf{F}^{v}(\mathbf{U})
+ \mathbf{S}
$$

where $\mathbf{U}$ is the conservative-variable vector, $\mathbf{F}^c$ the convective fluxes, $\mathbf{F}^v$ the viscous fluxes, and $\mathbf{S}$ the source terms (turbulence). Both the inviscid limit (Euler equations) and the full viscous form (Navier–Stokes) are supported. The simulation regime is selected in `[ARES-Physics]`: `equations` = `euler` or `navier-stokes`, and `turbulence` = the RANS model (`none` for a laminar run).

---

## Physical Models

### Real-fluid thermodynamics

ARES evaluates thermodynamic and transport properties from **tabulated real-fluid data**, written by ATLAS GPB and read through the [FLINT](https://github.com/MarcoGrossi92/FLINT) library. Properties are stored on a structured **pressure–enthalpy $(p,h)$ grid** and retrieved by bilinear interpolation, so the equation of state is defined entirely by the tabulated real-fluid data: it reproduces the genuine real-fluid behaviour of the chosen fluid over the tabulated range.

| Property | Model |
|----------|-------|
| Equation of state | Tabulated real-fluid $(p,h)$ tables (FLINT) |
| Density, temperature, speed of sound | Interpolated from the $(p,h)$ table |
| Specific heat, enthalpy | Interpolated from the $(p,h)$ table |
| Dynamic viscosity $\mu(p,h)$ | Interpolated from the transport table |
| Thermal conductivity $\lambda(p,h)$ | Interpolated from the transport table |
| Back-end | The tables of ATLAS GPB: CoolProp, a Cantera cubic equation of state, a `custom.py` fluid or constant properties |

See [Real-Fluid Thermodynamics](theory/physics/thermo/index.md) for details.

### Turbulence

All turbulence models are RANS eddy-viscosity (or Reynolds-stress) closures selected at run time by `turbulence` in `[ARES-Physics]`, with their options in `[ARES-Turbulence]`. The Boussinesq hypothesis links the Reynolds-stress tensor to the mean strain rate via the turbulent viscosity $\mu_t$; the SSG-LRR model instead transports the Reynolds stresses directly.

| Model | Type | Key feature |
|-------|------|-------------|
| Spalart–Allmaras (SA) | 1-equation | Baseline; R / RC rotation–curvature corrections |
| SA-QCR2000 | 1-eq + algebraic | Quadratic Constitutive Relation for stress anisotropy |
| SA-rough | 1-equation | Sand-grain wall-roughness extension |
| SAcomp | 1-equation | Compressibility correction |
| Menter SST | 2-equation | $k$–$\omega$ / $k$–$\varepsilon$ blending; robust in adverse pressure gradients |
| Wilcox $k$–$\omega$ 2006 | 2-equation | Updated cross-diffusion; improved freestream behaviour |
| SSG-LRR | Reynolds-stress (7-eq) | Speziale–Sarkar–Gatski / Launder–Reece–Rodi |

### Low-Mach preconditioning

Density-based schemes lose accuracy and stall in convergence as $M \to 0$, because the disparity between the acoustic and convective wave speeds makes the system stiff. ARES applies a **Weiss–Smith-type preconditioner** to the time derivative, rescaling the acoustic eigenvalues toward the convective speed. It is activated by setting `integration-variables = prec` in `[ARES-Numerics]`, which also enables the preconditioned Riemann solvers (`PLLF`, `HLLC Prec`).

See [Low-Mach Preconditioning](theory/numerics/time/preconditioning.md).

---

## Numerical Methods

### Spatial discretisation

| | Details |
|-|---------|
| Framework | Cell-centred finite volume on structured multi-block hexahedral grids |
| Reconstruction | MUSCL — first- and second-order accurate |
| Flux limiters | van Leer · van Albada · minmod · MC · superbee · LIMO3 |
| Riemann solvers | Rusanov · PLLF · HLLE · HLLC · HLLC Prec · HLLC Rotated |
| Diffusive fluxes | Face-metric tensor mapping with a wide gradient stencil |

### Time integration

| | Details |
|-|---------|
| Explicit | Multi-stage SSP Runge–Kutta (Euler / RK2 / RK3) |
| Convergence acceleration | Implicit Residual Smoothing (IRS), geometric multigrid |
| Low-Mach | Weiss–Smith preconditioning of the pseudo-time derivative |

### Parallel computing

| Mode | Details |
|------|---------|
| Shared memory | OpenMP thread-level parallelism within a block |
| Distributed memory | MPI domain decomposition across blocks |
| Hybrid | OpenMP + MPI combined runs on HPC clusters |

---

## Code Dependencies

### Required libraries

| Library | Role | Source |
|---------|------|--------|
| [FLINT](https://github.com/MarcoGrossi92/FLINT) | Real-fluid thermodynamic & transport tables | Release 2.1 or a later 2.x, fetched by the configure |
| [ORION](https://github.com/MarcoGrossi92/ORION) | Multi-format I/O — Tecplot, VTK, Plot3D | Release 2.1 or a later 2.x, fetched by the configure |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | ODE solvers, required by FLINT | Release 1.1 or a later 1.x, fetched by the configure |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI configuration file parser | Submodule `lib/FiNeR`, v2.3.0 |

### Optional libraries

| Library | Role |
|---------|------|
| OpenMP | Shared-memory thread parallelism |
| MPI | Distributed-memory parallelism |
| TecIO | Binary Tecplot output |

### Build toolchain

| Tool | Minimum version |
|------|----------------|
| CMake | 3.23 |
| Fortran compiler | GNU gfortran 11+ or Intel ifx/ifort |
| C / C++ compiler | GCC or ICC (for optional C/C++ bindings) |
| Python | 3.9+ (for verification scripts) |

---

## Documentation Guide

| Section | What you'll find |
|---------|-----------------|
| [**Getting Started**](getting-started/index.md) | Installation, prerequisites, and first run |
| [**User Guide**](user-guide/index.md) | Running simulations, configuring input files, boundary conditions, output |
| [**Input File Reference**](user-guide/input-file.md) | `input.ini` structure, all sections, auto-generated parameter registry |
| [**Theory Guide**](theory/index.md) | Governing equations, numerical methods, preconditioning, turbulence, real-fluid thermodynamics |
| [**Verification & Validation**](vv/index.md) | Worked examples validated against exact or reference solutions |
| [**Developer Guide**](development/index.md) | Repository architecture, testing framework, contribution guidelines |
| [**About**](about/index.md) | License, acknowledgements, and contributors |

---

## License

ARES is free and open-source software released under the **[GNU General Public License v3.0](about/license.md)** (GPL-3.0).

- ✅ **Use freely** — for any purpose, including commercial
- ✅ **Modify** — change the source code as needed
- ✅ **Distribute** — share original or modified versions
- ✅ **Patent grant** — contributors grant patent rights
- ⚠️ **Share-alike** — derivative works must use GPL-3.0
- ⚠️ **Disclose source** — source code must be provided when distributing

Full license text: [`LICENSE`](about/license.md)
