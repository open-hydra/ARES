# Shared validation tooling

Python helpers of the test cases. They read the files ARES writes (`OUTPUT/field.tec`, `OUTPUT/wall.tec`) and the
tables of ATLAS GPB (`INPUT/` or `tables/`); none of them needs ARES to be built.

| File | Content | Used by |
|------|---------|---------|
| `ares_io.py` | Python standard library only: the (p,h) table of ATLAS GPB (`thermo.dat`, `transport.dat`), interpolated bilinearly as ARES does, and the ASCII Tecplot solution of ARES | the `make_case.py` of the CI cases (`real-fluid-shock-tube`, `low-mach-cylinder`, `manifold`, `turbulence-smoke`) and of `flat-plate-turbulent-tmr`; `real-fluid-shock-tube/reference/plot_vv.py` |
| `ares_sections.py` | numpy: the section-averaged (1-D) quantities of a duct, one station per column of cells: bulk state from the tables (area-averaged pressure, mass-averaged total enthalpy), hydraulic diameter, Re, Pr, and the wall shear stress, heat flux, temperature and roughness averaged on the wall faces, from `field.tec`, `wall.tec` and `INPUT/` | `Prt-correction/validate_Prt_correction.py`; `HTD/reference/validate_htd.py` takes its bulk temperature with the same definitions |

The scripts add this folder to their path themselves (`sys.path`), so they run from their case folder.
