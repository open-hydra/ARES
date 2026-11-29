# Installation

This document describes how to obtain and build **ARES**. The instructions describe the current `install.sh` script, the CMake configuration, and the Git submodule layout.

!!! note
    ARES has a dual nature: it is both a library and an executable. The build produces both the static library `libARESL.a` (CMake target `ARESL`) and the main executable `bin/ARES`. If you only want to use ARES as a library, you can link against `libARESL.a` without caring about the executable.

## Prerequisites

Before building ARES make sure your system provides the following tools and compilers:

- **CMake** – 3.23 or newer.
- **Fortran compiler** – either the GNU toolchain (`gfortran`) or Intel/oneAPI (`ifort`/`ifx`).
- **C / C++ compiler** – required only for optional components (TecIO, Cantera).
- **OpenMP / MPI** – needed for optional parallelization support.

**ifx 2024.1 and IPO.** ifx 2024.1 (tested: 2024.1.0, build 20240308) compiles a loop of the ghost metrics wrongly at `-O2` and `-O3` without interprocedural optimization: a minimal program in standard Fortran gives wrong values at `-O2` and `-O3`, also at the default level with no `-O` option, and the right ones at `-O0`, `-O1` and with `-ipo`. `BC_Extrapolate_Metrics` of ARES has that loop: ARES built so can stop at set-up on a negative volume, or run with wrong ghost metrics. CMake therefore refuses ifx 2024.1 at `-O2` or above without IPO, with a message: a RELEASE build with `-DUSE_IPO=OFF` (`--no-ipo`), or whose toolchain cannot do IPO, and the TESTING build. The RELEASE build with IPO (the default) and the DEBUG build (`-O0`) are accepted. Other versions of ifx have not been tested. The check runs only when ARES is built on its own: a project that embeds ARES (Hydra) sets its own flags.

### ORION, OSLO and FLINT

ARES requires these three libraries by a range of releases, as FLINT and ATLAS do (`cmake/SemVerDeps.cmake`). The configure checks the release out in `lib/`.

| Path | Repository | Releases | Purpose |
|------|------------|----------|---------|
| `lib/ORION` | `github.com/MarcoGrossi92/ORION` | 2.1 or a later 2.x | I/O routines (Tecplot, VTK, Plot3D, …) |
| `lib/OSLO` | `github.com/MarcoGrossi92/OSLO` | 1.1 or a later 1.x | ODE solvers, required by FLINT |
| `lib/FLINT` | `github.com/MarcoGrossi92/FLINT` | 2.1 or a later 2.x | Real-fluid thermodynamic & transport tables |

The first configure needs the network: it lists the tags of each library (`git ls-remote`, https) and clones the newest release that satisfies the range. `deps.lock`, in the source root and not tracked, keeps the releases selected: the next configures use them without the network (`-DFETCHCONTENT_FULLY_DISCONNECTED=ON` works then). `-DSEMVER_UPDATE=ALL` (`./install.sh build --update-deps`) selects the newest releases again; `-DFETCHCONTENT_SOURCE_DIR_<NAME>=<path>` (`--include-orion|flint|oslo=<path>`) builds a local checkout instead; a local checkout outside the range stops the configure (`-DARES_PIN_CHECK=WARNING` builds it on purpose). When a project embeds ARES (Hydra), that project chooses the releases, and ARES checks them against its ranges. See [Versioning](../development/versioning.md).

### FiNeR

FiNeR is a Git submodule, pinned at one release.

| Path | Repository | Release | Purpose |
|------|------------|---------|---------|
| `lib/FiNeR` | `github.com/szaghi/FiNeR` | v2.3.0 | INI file parser |

The configure stops when `lib/FiNeR` is at another commit than the one ARES records. FiNeR's own libraries (PENF, FACE, FLAP, BeFoR64 and StringiFor) are not tracked by ARES: the configure clones them into `lib/FiNeR/src/third_party/`, as FiNeR's author does (`-DARES_FINER_DEPS=FREE`, the default: the default branch of each). If an upstream change breaks ARES, `-DARES_FINER_DEPS=BACKUP` checks out the releases ARES is tested with. `-DFETCHCONTENT_SOURCE_DIR_FINER=<path>` (`--include-finer=<path>`) builds an external FiNeR clone instead; it must be v2.3.0 and have its libraries in place.

## Build methods

First clone the repository with submodules:

```bash
git clone --recurse-submodules https://github.com/open-hydra/ARES.git
cd ARES
```

!!! note "An existing clone"
    After pulling new commits into an existing clone, run `git submodule sync && git submodule update --init`: CMake initializes a submodule that is missing, but does not update one that is checked out at an older commit. If `lib/FiNeR` is not at the commit ARES records, CMake stops and gives this command. FiNeR moved from `lib/third_party/FiNeR` to `lib/FiNeR`: the sync is what makes git know the new path, and the folder `lib/third_party` can be deleted.

    `lib/ORION` and `lib/FLINT` were submodules before they were taken by release: git leaves the two folders in place after that pull. The configure moves each one to its release when it is a detached checkout without changes, and otherwise stops and names the folder.

To install ARES you may either use the bundled install script or invoke CMake manually. The script is the preferred route for most users.

### Build with `install.sh` (recommended)

The script exposes three commands: `build`, `compile`, and `update`. It also maintains a `CMakePresets.json` file that records the configuration used for the most recent `build` invocation.

```bash
./install.sh [GLOBAL_OPTIONS] COMMAND [COMMAND_OPTIONS]
```

**Global options**

* `-h`, `--help` – show the help message and exit.
* `-v`, `--verbose` – enable verbose logging.

**`build` command** — performs a clean configure + build cycle.

```bash
# minimal GNU build with OpenMP enabled
./install.sh build --compilers=gnu --use-openmp

# Intel compilers with MPI and TecIO
./install.sh build --compilers=intel --use-openmp --use-mpi --use-tecio
```

Options accepted by `build`:

* `--compilers=<gnu|intel>` – select the compiler family.
* `--use-openmp` – enable OpenMP parallelization.
* `--use-mpi` – enable MPI parallelization.
* `--use-tecio` – enable TecIO support (requires a C++ compiler).
* `--use-sundials` – build and link the bundled SUNDIALS library (requires a C compiler).
* `--use-cantera` – build and link Cantera (requires a C++ compiler).
* `--no-ipo` – disable interprocedural (link-time) optimization in the RELEASE build.
* `--include-orion=PATH` – build a local ORION checkout instead of a release (`-DFETCHCONTENT_SOURCE_DIR_ORION`).
* `--include-flint=PATH` – same for FLINT.
* `--include-oslo=PATH` – same for OSLO.
* `--include-finer=PATH` – build an external FiNeR clone instead of the submodule `lib/FiNeR` (`-DFETCHCONTENT_SOURCE_DIR_FINER`).
* `--update-deps` – select again the newest releases of ORION, OSLO and FLINT (`-DSEMVER_UPDATE=ALL`, this build only).

After a successful build, a `CMakePresets.json` file is written in the source root so that subsequent compilations can reuse the configuration.

!!! note "Interprocedural optimization (IPO)"
    `USE_IPO` (on by default) adds `-ipo` to the RELEASE build of the Intel compilers. The flag is probed with a link step, since `-ipo` objects hold IR, not machine code; the link line gets `-ipo` too, and the static libraries are built with the `llvm-ar` / `llvm-ranlib` of oneAPI: in `<bin>/compiler` from oneAPI 2024 on, in `<bin>/../bin-llvm` up to oneAPI 2023, `<bin>` being the directory of `ifx` with its symbolic links resolved. `-DIPO_AR=... -DIPO_RANLIB=...` give the tools of any other layout. If the probe or the lookup fails, the build falls back to a plain RELEASE with a warning: `-ipo` leaves the compile and the link flags, and every other RELEASE flag stays. GNU's `-flto` is not offered. A build directory configured before keeps the flags it cached then: configure a new one (`./install.sh build` does).

**`compile` command** — re-runs CMake using the previously generated preset and rebuilds without clearing the build directory. Useful during development when only the source has changed.

```bash
./install.sh compile
```

**`update` command** — synchronises the Git submodule `lib/FiNeR`. By default it checks out the commit ARES records; `--remote` fetches the latest commit of its remote branch, which the configure then refuses, as FiNeR is pinned.

```bash
./install.sh update            # sync to recorded commit
./install.sh update --remote   # update to newest remote commit
```

### Build with CMake

If you prefer fine-grained control, perform the configuration yourself. This is essentially what `install.sh` does under the hood.

```bash
mkdir build && cd build
cmake .. \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_Fortran_COMPILER=gfortran \  # or ifx
    -DUSE_OPENMP=ON \                    # or OFF
    -DUSE_MPI=OFF \
    -DFETCHCONTENT_SOURCE_DIR_ORION=/path/to/ORION \  # optional
    -DFETCHCONTENT_SOURCE_DIR_FLINT=/path/to/FLINT \  # optional
    -DFETCHCONTENT_SOURCE_DIR_OSLO=/path/to/OSLO \    # optional
    -DFETCHCONTENT_SOURCE_DIR_FINER=/path/to/FiNeR    # optional
cmake --build . --parallel
```

The build files are placed in `build/`: the static library is `build/src/lib/libARESL.a` and the Fortran modules are in `build/modules/`. The executables `ARES` and `DocGen` are written to `bin/` of the source tree, whatever the build folder.

## CMake presets

The `CMakePresets.json` produced by the install script records the cache variables used during configuration. You can then build later with:

```bash
cmake --preset default
cmake --build build
```

or with the `compile` command of the install script.

## Optional components

### MPI

`-DUSE_MPI=ON` (`--use-mpi`) builds ARES with MPI through the Fortran wrapper of the MPI library that CMake finds (`mpif90`, `mpiifx`). With GNU Fortran 10 or later the build compiles `Mod_MPI.f90` with `-fallow-argument-mismatch`: it calls the same MPI routine with buffers of different types and ranks.

**gfortran with Intel MPI.** The `mpif90` of Intel MPI 2021.12 puts on the include path the `mpi` module built for ifx, which gfortran cannot read ("Reading module .../include/mpi/mpi.mod ... Unexpected EOF"). Give CMake the modules built for gfortran:

```bash
cmake .. -DCMAKE_Fortran_COMPILER=gfortran -DUSE_MPI=ON \
    "-DMPI_Fortran_COMPILER_INCLUDE_DIRS=$I_MPI_ROOT/include/mpi/gfortran/11.1.0;$I_MPI_ROOT/include"
```

The recipe was tested with gfortran 13.2.1: where `gfortran` is an older version, name the newer compiler, for example
`-DCMAKE_Fortran_COMPILER=gfortran-13`.

### TecIO

ARES can be built with support for TecIO, the library for writing Tecplot binary files (shipped with ORION). If enabled, ARES can read and write output in Tecplot binary (`.szplt`) format, which is useful for large datasets. Enabling TecIO requires a working C++ compiler.

## Library linking (advanced)

ARES has no install step: an external program uses the library where the build leaves it, `build/src/lib/libARESL.a`
with the modules of `build/modules/`, and links the libraries it needs as well (ORION, OSLO, FiNeR; OpenMP and MPI when
ARES was built with them). The simple route is CMake: add ARES as a sub-directory and link the target `ARESL::ARESL`,
which brings those dependencies along — the top-level `CMakeLists.txt` is written so that ARES can be embedded into a
larger build (this is how the **Hydra** coupled solver consumes it).

## Next steps

* **[Quick Start Tutorial](quick-start.md)** – build, run, and verify your first case.

---
