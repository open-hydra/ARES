# Supercritical Heat Transfer (HTD)

**Case:** `test/HTD`

This case simulates **heat-transfer deterioration (HTD)** of **supercritical para-hydrogen** flowing through a heated pipe — the flagship real-fluid validation in the suite. Near the pseudo-critical point the properties of hydrogen vary so steeply with enthalpy that the wall heat transfer can *deteriorate*, producing a localised spike in wall temperature. Reproducing that spike requires the full real-fluid equation of state, which is exactly what ARES provides.

---

## Why this case matters

HTD is a stringent test because it stacks the distinguishing ARES features:

| Feature | Activated by |
|---------|--------------|
| Real-fluid EOS over a wide range | `[GPB] fluid = parahydrogen`, $p\in[30,80]$ bar, $T\in[25,800]$ K, $800\times800$ table |
| Low-Mach preconditioning | `integration-variables = prec`, `riemann-solver = HLLC Prec`, `preconditioning-Uref = 600` |
| Wall heating | a heated-wall boundary (`q = 4.766` MW/m²) on the downstream block |
| Multi-block, axisymmetric | `type = 2Daxi`, two blocks joined by a `connection` |

---

## Physical background — supercritical heat transfer

### The pseudo-critical point

Above the thermodynamic critical point ($p>p_c$, $T>T_c$) a fluid is a single phase, but it still passes through a sharp — yet continuous — transition between a *liquid-like* and a *gas-like* state. At a given supercritical pressure this transition is centred on the **pseudo-critical temperature** $T_{pc}(p)$, defined as the temperature at which the isobaric specific heat peaks:

$$
c_p\bigl(p,\,T_{pc}\bigr) = \max_T c_p(p,T),
\qquad
c_p = \left.\frac{\partial h}{\partial T}\right|_p .
$$

For **para-hydrogen** the critical point is $p_c \approx 1.286$ MPa ($\approx 12.86$ bar) and $T_c \approx 32.94$ K. This case runs at $p \approx 46$ bar, i.e. a reduced pressure $p_r = p/p_c \approx 3.6$ — firmly supercritical. Across $T_{pc}$ the density falls by roughly an order of magnitude while $c_p$, the conductivity $k$ and the viscosity $\mu$ all vary steeply. This is precisely the property variation the real-fluid $(p,h)$ table (see [Real-Fluid Thermodynamics](../theory/thermo.md)) is built to capture, and a Newton-inverted ideal-gas EOS cannot.

### Bulk enthalpy and temperature along the tube

For a tube of diameter $D$ with a uniform wall heat flux $q_w$ and mass flux $G = \dot m / A = \rho U$, a one-dimensional energy balance, $\dot m\, dh_b = q_w\,(\pi D\, dx)$, gives the **bulk (mixed-mean) enthalpy**:

$$
\frac{dh_b}{dx} = \frac{q_w\,\pi D}{\dot m} = \frac{4\,q_w}{G\,D},
\qquad
h_b(x) = h_{in} + \frac{4\,q_w}{G\,D}\,x .
$$

The bulk temperature $T_b(x)$ then follows by inverting the real-fluid table at the local $(p,\,h_b)$. While $h_b$ traverses the pseudo-critical enthalpy $h_{pc}=h(p,T_{pc})$, the large $c_p$ holds $T_b$ nearly flat — this is the gentle bulk-temperature curve in the validation plot.

### Heat-transfer coefficient and deterioration

The wall heat flux is tied to the wall-to-bulk temperature difference through the local heat-transfer coefficient $h_c$ and Nusselt number:

$$
q_w = h_c\,(T_w - T_b),
\qquad
Nu = \frac{h_c\,D}{k_b}.
$$

**Heat-transfer deterioration (HTD)** is a localized *collapse* of $h_c$ — equivalently, at fixed $q_w$, a *spike* in the wall temperature $T_w$ — that appears when the near-wall fluid is heated past $T_{pc}$ while the bulk is still liquid-like. The near-wall density drop thickens the thermal layer, accelerates the flow, and distorts the turbulent shear through the strong property gradients, suppressing the near-wall turbulent mixing. The onset is controlled chiefly by the **heat-flux-to-mass-flux ratio** $q_w/G$: above a threshold the wall temperature overshoots. Reproducing the $T_w(x)$ peak therefore stresses the full coupling of the real-fluid EOS, the turbulence model, and the [low-Mach preconditioned](../theory/preconditioning.md) scheme at once.

---

## Configuration

```ini
[ARES-Physics]
equations  = navier-stokes
turbulence = SA

[ARES-Numerics]
cfl                     = 0.5
vnn                     = 0.5
time-scheme             = RK3
integration-variables   = prec
riemann-solver          = HLLC Prec
preconditioning-Uref    = 600.0
preconditioning-eps-min = 0.1

[ARES-Turbulence]
Prt = 0.9

[GPB-Phase1]
type  = real-fluid
fluid = parahydrogen
pmin  = 30.0e5    ; minimum pressure [Pa]
pmax  = 80.0e5    ; maximum pressure [Pa]
Tmin  = 25.0e0    ; minimum temperature [K]
Tmax  = 800.0e0   ; maximum temperature [K]
NP    = 800       ; pressure grid points
NH    = 800       ; enthalpy grid points
```

The geometry is a two-block axisymmetric pipe: an **adiabatic entrance** block develops the flow, and a **heated** block applies the wall heat flux. The mesh, `MESH/mesh.tec` (30 + 100 cells along the pipe, 96 across, a wedge of 1 degree), has its axis nodes at a small radius, $10^{-6}$ of the radial size of the first cell, turned with the other nodes of their $k$ plane ($\mp 0.5^\circ$): the faces on the axis have an area, as ARES requires of a viscous run on a wedge ([Spatial Discretization](../theory/numerics.md#axisymmetric-wedge)). The cryogenic supercritical inflow and the high back pressure are:

```ini
[inflow]
type = inlet
g    = 2741.0      ; mass flux [kg/m²s]
T    = 31.39       ; inlet temperature [K]  (cryogenic)

[outflow]
type = outlet
p    = 46.11d5     ; back pressure [Pa]  (above the H₂ critical pressure ≈ 12.8 bar)
```

!!! note "Supercritical pressure"
    At ~46 bar the hydrogen is at supercritical pressure; it enters at ~31.4 K, below its critical temperature (32.9 K), as a compressed liquid, and is heated across the pseudo-critical line into a single supercritical phase, whose density and specific heat change by an order of magnitude across the heated section. This is the regime the real-fluid table is built for.

---

## Reference data and verification

The verification script is `reference/validate_htd.py`. The experimental reference is **NASA TN D-3095** (Hendricks, Graham, Hsu & Friedman, *Experimental heat-transfer results for cryogenic hydrogen flowing in tubes at subcritical and supercritical pressures to 800 psia*), **run 24-1027** — measured **bulk temperature** and **wall temperature** at twelve axial stations along the heated tube, embedded directly in the script. The data are reported in Rankine and inches and converted to SI inside the script ($T[\mathrm{K}] = \tfrac59\,T[^{\circ}\mathrm{R}]$, $x[\mathrm{m}] = 0.0254\,x[\mathrm{in}]$).

The script reads:

| Input | Content |
|-------|---------|
| `OUTPUT/field.tec` | The 2-D solution: bulk and wall temperature of each axial station (column of cells) |
| `INPUT/thermo.dat` | The $(p,h)$ table, from which the bulk temperatures of ARES and SU2 are taken |
| `reference/su2_field.txt` | SU2 reference field (nodal $x, r, \rho, u, v, p, T, h, \tilde\nu$, Tecplot ASCII); optional — without it the SU2 curves are left out |

The script takes both profiles of ARES from `field.tec` alone (not `wall.tec`): the bulk temperature with the definitions of the section-averaged quantities of `test/common/ares_sections.py`, the wall temperature by extrapolating linearly to the wall face the temperature of the two wall cells of each column, which matches the $T_w$ of `wall.tec` to 0.05 K:

```bash
cd test/HTD
./ARES.sh -b -p 8 solve                                          # long run; iter-threshold = 4,000,000
cd reference && python3 validate_htd.py                          # overlays ARES and SU2 on the NASA data
```

The script plots the bulk- and wall-temperature distributions along the tube against the experimental points; the HTD wall-temperature peak in the heated section is the feature under test. It also prints, for ARES and SU2, the peak of $T_w$ and the RMS differences of $T_w$ and $T_b$ from the twelve experimental stations.

### SU2 reference

`reference/su2_field.txt` is a solution of the same case computed with SU2 8.6 and CoolProp: RANS SA (SA-noft2, with the convection of $\tilde\nu$ in conservation form, below), $Pr_t=0.9$, HLLC with MUSCL reconstruction (van Albada limiter, `VAN_ALBADA_EDGE`), implicit Euler, CoolProp HEOS equation of state and transport, on the ARES mesh converted to nodes, with the same back pressure and wall heat flux and a Riemann inflow at the density and velocity of the ARES inlet ($\rho=64.371$ kg/m³, $V=42.581$ m/s). It was started from the ARES solution and converged to $\mathrm{rms}[\rho] = 10^{-8.74}$; in the last iterations the peak of $T_w$ moved by 0.002 K every 100 iterations. SU2 stores conservative variables; $p$, $T$ and $h$ were obtained from $(\rho, e)$ with CoolProp, and $h$ is written in the reference of the GPB tables ($h=0$ at `Tmin`, `pmin` of `[GPB-Phase1]`), so it can be used with `INPUT/thermo.dat`.

The SU2 of this solution is patched. SU2 8.6 solves SA in non-conservative form: the convection of $\tilde\nu$ takes the volume flux $\mathbf{u}\cdot\mathbf{n}$ through the faces, so the discrete convection is $\mathbf{u}\cdot\nabla\tilde\nu + \tilde\nu\,\nabla\cdot\mathbf{u}$. In the heated flow at low Mach number $\nabla\cdot\mathbf{u} = -\mathbf{u}\cdot\nabla\rho/\rho > 0$ near the wall, and the extra term is a sink of $\tilde\nu$ there: less turbulence in the buffer layer, a hotter wall (peak of $T_w$ 477.3 K without the patch). The patch subtracts $\tilde\nu\,\nabla\cdot\mathbf{u}$, computed with the face velocities of the SA convection, so the convection is $\mathbf{u}\cdot\nabla\tilde\nu$ and SU2 solves the standard SA equation, the one ARES solves in conservation form for $\rho\tilde\nu$ (see the [SA transport equation](../theory/turbulence.md#transport-equation)).

From the field the script takes $T_w$ as the temperature of the wall node of each axial column, and the bulk temperature with the same definition as for ARES: area-averaged pressure $p_b$, mass-averaged total enthalpy $h_{0,b}$, $h_b + \tfrac12 (G/\rho(p_b,h_b))^2 = h_{0,b}$, $T_b = T(p_b,h_b)$ from the table. (The mass-averaged temperature would be about 1.1 K higher at the outlet.)

---

## Results

`validate_htd.py` overlays the ARES profiles (black line) and the SU2 field (blue dashed line) on the NASA TN D-3095 measurements (red circles) and writes the figures into `test/HTD/reference/` (not versioned; those of this page are in `docs/vv/img/`).

### Bulk temperature

![Bulk temperature along the tube: ARES and SU2 vs NASA experiment](img/htd_Tbulk.png){ width="600" }

*`Tbulk.png`.* Mixed-mean (bulk) temperature along the heated tube. It rises smoothly from the cryogenic inlet (~31 K) as the wall heat flux adds enthalpy, following $h_b(x)=h_{in}+\tfrac{4q_w}{GD}x$ (then inverted on the real-fluid table). The agreement with the twelve experimental stations is essentially exact — a direct check that the $(p,h)$ table and the energy balance are consistent.

### Wall temperature — the HTD peak

![Wall temperature along the tube showing the heat-transfer-deterioration peak](img/htd_Twall.png){ width="600" }

*`Twall.png`.* Wall temperature along the tube. The sharp **peak** of the experiment ($T_w\approx380$ K at $x\approx0.127$ m) is the **heat-transfer deterioration**: where the near-wall fluid crosses the pseudo-critical line the local heat-transfer coefficient collapses and, at fixed wall heat flux, $T_w$ overshoots before recovering downstream. It can only be captured with the full real-fluid EOS.

| | Peak of $T_w$ | RMS of $T_w$ − experiment | RMS of $T_b$ − experiment |
|---|---|---|---|
| ARES | 460.7 K at $x=0.098$ m | 41.5 K | 0.24 K |
| SU2 | 456.2 K at $x=0.096$ m | 39.6 K | 0.24 K |

SU2 lies on ARES along the whole heated section: beyond the first heated face of ARES its wall temperature differs by at most 5.2 K (RMS 1.9 K, 1.5 K lower on average), the bulk temperature by at most 0.18 K. At the first face ($x=0.0023$ m) the difference is 23 K: there the SU2 curve is interpolated between the node at $x=0$, where the heating starts, and the next one. Two codes with different discretizations, thermodynamics (table and CoolProp) and convergence (explicit with preconditioning, implicit without) giving the same peak say that its 80 K over-prediction comes from the SA model, not from the numerics of ARES.

!!! note "Figure"
    The ARES curve of the figures comes from a run of `input.ini` (`cfl = 0.5`, `diffusive-metric = stencil`, the
    default, 4,000,000 iterations); the repository holds no ARES field of the case, and `validate_htd.py` reads that of
    a run, in `OUTPUT/`. Before ARES took the standard form of the Spalart–Allmaras equation of the NASA TMR (the term
    $-(\nu+\tilde\nu)\,\nabla\rho\cdot\nabla\tilde\nu/\sigma$ of the [SA diffusion](../theory/turbulence.md#transport-equation))
    the peak was about 410 K near $x\approx0.1$ m (RMS difference 16.7 K). With the standard form it rises by about
    45 K: the standard SA over-predicts the peak of this case.

---

## Multigrid cycle

**Case:** `test/HTD-fas`

The multigrid cycle (FAS, [Time Integration](../theory/time-integration.md#multigrid-cycle-fas)) on this case, against
a run on one level, as the case of `test/HTD` runs. The cycle is that of MOSE, whose V&V has its ideal-gas cases and the
guidelines ([MOSE, FAS cycles](https://open-hydra.github.io/MOSE/vv/fas-cycles/#guidelines)); this is the real-fluid
case: the $(p,h)$ table of para-hydrogen, low-Mach preconditioning and SA.

`test/HTD-fas/input.ini` is the `input.ini` of `test/HTD` with a W cycle on four grid levels, 20,000 iterations on each
coarse level before the cycle, the other keys of `[ARES-Multigrid]` at their defaults ([Convergence &
Tuning](../user/convergence.md#multigrid-cycle-fas)):

```ini
[ARES-Multigrid]
levels = 4
level4-iter = 20000
level3-iter = 20000
level2-iter = 20000
cycle = w

[ATLAS-Parameters]
MG-levels = 4
```

Four levels need cell counts that halve three times: the mesh of `test/HTD-fas` has 32 + 104 cells along the pipe
instead of 30 + 100, the same 96 cells across, with the same radial distribution and axis. The run on one level is the
same input without `[ARES-Multigrid]`. Both runs end at the default `res-threshold` ($10^{-10}$), with `iter-threshold`
above the iterations they need.

The two runs ran at the same time on the same machine, 8 OpenMP threads each on identical cores, and the wall time was
read every 60 s from their `logfile`.

![Pressure residual against wall time, and wall temperature along the tube: one level and W cycle on four levels](img/htd_fas.png){ width="800" }

*Left, pressure residual against wall time: the W curve begins on the coarse levels; its fine level starts from the
prolongated solution. Right, wall temperature along the heated tube at the end of the two runs, from `wall.tec`.*

| Pressure residual | One level | W cycle | One level / W |
|---|---|---|---|
| $10^{-1}$ | 4.97 h | 1.55 h | 3.2 |
| $10^{-2}$ | 7.03 h | 2.53 h | 2.8 |
| $10^{-3}$ | 9.05 h | 3.53 h | 2.6 |
| $10^{-4}$ | 11.02 h | 4.53 h | 2.4 |
| $10^{-5}$ | 13.00 h | 5.57 h | 2.3 |
| $2.34\times10^{-6}$, end of the one level | 14.22 h | 6.18 h | **2.30** |

- The one level ends at $2.34\times10^{-6}$ after 6,170,694 iterations. The W cycle reaches that residual after
  1,029,500 fine iterations (and 60,000 on the coarse levels), each about 2.5 times as long as one of the one level: a
  decade takes about 2.0 h on one level, 1.0 h with the cycle.
- The W cycle ends at $2.0\times10^{-8}$, after 8.17 h: `res-threshold` is relative to the first iteration of each grid
  level, and the first fine iteration of the cycle, on the prolongated solution, has a residual about 100 times smaller
  than the first of the one level.
- After the end of the W cycle the one level ran about 5% faster (fewer runs on the machine): the ratio is, if
  anything, an underestimate.

The two runs end at the same solution: the wall temperature of the heated pipe ($T_w$ from 139 K to 461 K) differs by at
most $2\times10^{-5}$ K, and every variable of `field.tec` by at most $9\times10^{-8}$ of its maximum (except $w$, below
$10^{-16}$ m/s in both).

---

## What this validates

- The **real-fluid $(p,h)$ tables** under steep property variation near the pseudo-critical line.
- The **low-Mach preconditioned** scheme on a genuine internal flow.
- The wall-heating boundary condition, and the location of the **wall-temperature peak** of heat-transfer deterioration (its height is over-predicted by the standard SA, above).
- Agreement with an independent code (SU2) on the same mesh and SA equation: wall temperature within 5.2 K, bulk temperature within 0.18 K.
- The multigrid cycle on a real-fluid, preconditioned case: the same solution as one level, 2.3 times faster at equal cores.

!!! warning "Long run"
    HTD is a deep-convergence case (`iter-threshold = 4,000,000`, `cfl = 0.5`). Run it in the background and monitor `logfile`.

---

## References

1. R. C. Hendricks, R. W. Graham, Y. Y. Hsu, R. Friedman, *Experimental heat-transfer results for cryogenic hydrogen flowing in tubes at subcritical and supercritical pressures to 800 pounds per square inch absolute*, **NASA TN D-3095**, NASA Lewis Research Center, 1966 — [NTRS 19660011645](https://ntrs.nasa.gov/citations/19660011645). *(experimental reference, run 24-1027)*
2. J. D. Jackson, "Fluid flow and convective heat transfer to fluids at supercritical pressure," *Nucl. Eng. Des.* 264 (2013) 24–40 — DOI: [10.1016/j.nucengdes.2012.09.040](https://doi.org/10.1016/j.nucengdes.2012.09.040). *(heat-transfer deterioration review)*
3. I. H. Bell, J. Wronski, S. Quoilin, V. Lemort, "Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp," *Ind. Eng. Chem. Res.* 53 (2014) — DOI: [10.1021/ie4033999](https://doi.org/10.1021/ie4033999). *(reference para-hydrogen properties)*
