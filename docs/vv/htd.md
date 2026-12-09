# Supercritical Heat Transfer

Heat-transfer deterioration (HTD) of **supercritical para-hydrogen** flowing through a heated pipe, the main real-fluid validation of ARES. Near the pseudo-critical point the properties of hydrogen vary so steeply with enthalpy that the wall heat transfer can *deteriorate*, producing a local peak in wall temperature. Reproducing it takes the full real-fluid equation of state.

| Feature | How the case uses it |
|---------|----------------------|
| Real-fluid properties over a wide range | Para-hydrogen from CoolProp, $p$ from 30 to 80 bar, $T$ from 25 to 800 K, an $800\times800$ table |
| Low-Mach preconditioning | `prec` with `HLLC Prec`, $U_\text{ref} = 600$ m/s |
| Wall heating | A heat flux of 4.766 MW/m² on the downstream block |
| Multi-block, axisymmetric | Two blocks on a 1° wedge, joined by a connection |

---

## Physical background

### The pseudo-critical point

Above the critical point ($p > p_c$, $T > T_c$) a fluid is a single phase, but it still passes through a sharp, continuous transition between a liquid-like and a gas-like state. At a given pressure the transition is centred on the **pseudo-critical temperature** $T_{pc}(p)$, where the specific heat peaks:

$$
c_p\bigl(p,\,T_{pc}\bigr) = \max_T c_p(p,T),
\qquad
c_p = \left.\frac{\partial h}{\partial T}\right|_p .
$$

For para-hydrogen $p_c \approx 12.86$ bar and $T_c \approx 32.94$ K. This case runs at about 46 bar, a reduced pressure of 3.6. Across $T_{pc}$ the density falls by about an order of magnitude, while $c_p$, the conductivity and the viscosity all vary steeply.

### Bulk enthalpy and temperature

For a pipe of diameter $D$ with a uniform wall heat flux $q_w$ and mass flux $G$, an energy balance gives the **bulk enthalpy**:

$$
h_b(x) = h_{in} + \frac{4\,q_w}{G\,D}\,x .
$$

The bulk temperature $T_b(x)$ follows from the table at $(p, h_b)$. While $h_b$ crosses the pseudo-critical enthalpy, the large $c_p$ holds $T_b$ nearly flat.

### Heat-transfer deterioration

The wall heat flux is tied to the wall-to-bulk temperature difference by the heat-transfer coefficient, $q_w = h_c\,(T_w - T_b)$. **HTD** is a local collapse of $h_c$, and so, at fixed $q_w$, a peak of the wall temperature. It appears when the near-wall fluid is heated past $T_{pc}$ while the bulk is still liquid-like: the drop of density near the wall thickens the thermal layer, accelerates the flow and suppresses the turbulent mixing. Its onset is controlled mainly by the ratio $q_w/G$. Reproducing the peak tests the real-fluid tables, the turbulence model and the preconditioned scheme together.

---

## Configuration

- Two-block axisymmetric pipe: an adiabatic entrance block develops the flow, a heated block applies the wall heat flux. 30 + 100 cells along the pipe, 96 across, a wedge of 1°.
- RANS with Spalart–Allmaras, $\mathrm{Pr}_t = 0.9$.
- RK3, `cfl` and `vnn` 0.5, preconditioned update with `HLLC Prec`, $U_\text{ref} = 600$ m/s, $\varepsilon_\text{min} = 0.1$.
- Inlet: mass flux 2741 kg/(m² s) at 31.39 K. Outlet: 46.11 bar.
- 4 000 000 iterations.

At 46 bar the hydrogen is at supercritical pressure. It enters at 31.4 K, below its critical temperature, as a compressed liquid, and is heated across the pseudo-critical line into a single supercritical phase: its density and specific heat change by an order of magnitude across the heated section.

## References for the comparison

**Experiment.** NASA TN D-3095 (Hendricks, Graham, Hsu and Friedman), run 24-1027: bulk and wall temperature at twelve stations along the heated tube.

**SU2.** The same case computed with SU2 8.6 and CoolProp, on the ARES mesh: RANS SA, $\mathrm{Pr}_t = 0.9$, HLLC with MUSCL (van Albada), implicit Euler, the CoolProp equation of state and transport, the same back pressure and heat flux, and a Riemann inflow at the density and velocity of the ARES inlet. It was converged to a density residual of $10^{-8.74}$.

SU2 8.6 solves SA in non-conservative form: the convection of $\tilde\nu$ takes the volume flux through the faces, which adds $\tilde\nu\,\nabla\cdot\mathbf u$. In this heated low-Mach flow $\nabla\cdot\mathbf u > 0$ near the wall, so the extra term is a sink of $\tilde\nu$ there: less turbulence and a hotter wall (a peak of 477.3 K). The SU2 run subtracts that term, so that it solves the standard SA equation, the one ARES solves in conservation form ([Spalart–Allmaras](../theory/physics/turbulence/spalart-allmaras.md)).

Both codes take the bulk temperature with the same definitions: area-averaged pressure, mass-averaged total enthalpy, and $T_b$ from the table.

---

## Results

<figure>
  <img src="../img/htd_Tbulk.png" alt="Bulk temperature along the tube: ARES and SU2 against the NASA experiment" width="600">
  <figcaption>Bulk temperature along the heated tube. It rises from the cryogenic inlet as the wall adds enthalpy, and matches the twelve experimental stations: the (p, h) table and the energy balance are consistent.</figcaption>
</figure>

<figure>
  <img src="../img/htd_Twall.png" alt="Wall temperature along the tube with the heat-transfer-deterioration peak" width="600">
  <figcaption>Wall temperature along the tube. The peak of the experiment, about 380 K at x ≈ 0.127 m, is the heat-transfer deterioration: where the near-wall fluid crosses the pseudo-critical line the heat-transfer coefficient collapses and the wall overshoots before recovering downstream.</figcaption>
</figure>

| | Peak of $T_w$ | RMS of $T_w$ − experiment | RMS of $T_b$ − experiment |
|---|---|---|---|
| ARES | 460.7 K at $x = 0.098$ m | 41.5 K | 0.24 K |
| SU2 | 456.2 K at $x = 0.096$ m | 39.6 K | 0.24 K |

SU2 lies on ARES along the whole heated section: beyond the first heated face its wall temperature differs by at most 5.2 K (RMS 1.9 K), the bulk temperature by at most 0.18 K. At the first face the difference is 23 K, where the SU2 curve is interpolated between the node at the start of the heating and the next one.

Two codes with different discretizations, thermodynamics (table against CoolProp) and convergence (explicit with preconditioning, implicit without) give the same peak. Its over-prediction of about 80 K therefore comes from the SA model, not from the numerics of ARES: the standard SA equation over-predicts the peak of this case.

---

## Multigrid cycle

The [FAS cycle](../theory/numerics/time/multigrid/fas-cycle.md) on this case, against a run on one level. The cycle is that of MOSE, whose V&V has the ideal-gas cases and the [guidelines](https://open-hydra.github.io/MOSE/vv/fas-cycles/#guidelines); this is the real-fluid case, with the para-hydrogen table, low-Mach preconditioning and SA.

The input is that of the case above with a W cycle on four grid levels, 20 000 iterations on each coarse level before the cycle, and the other multigrid keys at their defaults:

```ini
[ARES-Multigrid]
levels      = 4
level4-iter = 20000
level3-iter = 20000
level2-iter = 20000
cycle       = w
```

Four levels need cell counts that halve three times, so the mesh has 32 + 104 cells along the pipe instead of 30 + 100, with the same 96 cells across and the same radial distribution. The run on one level is the same input without the multigrid section. Both runs end at the default `res-threshold`, $10^{-10}$. They ran at the same time on the same machine, 8 OpenMP threads each on identical cores.

<figure>
  <img src="../img/htd_fas.png" alt="Pressure residual against wall time, and wall temperature along the tube: one level and W cycle on four levels" width="800">
  <figcaption>Left: pressure residual against wall time; the W curve begins on the coarse levels, and its fine level starts from the prolongated solution. Right: wall temperature along the heated tube at the end of the two runs.</figcaption>
</figure>

| Pressure residual | One level | W cycle | One level / W |
|---|---|---|---|
| $10^{-1}$ | 4.97 h | 1.55 h | 3.2 |
| $10^{-2}$ | 7.03 h | 2.53 h | 2.8 |
| $10^{-3}$ | 9.05 h | 3.53 h | 2.6 |
| $10^{-4}$ | 11.02 h | 4.53 h | 2.4 |
| $10^{-5}$ | 13.00 h | 5.57 h | 2.3 |
| $2.34\times10^{-6}$, end of the one level | 14.22 h | 6.18 h | **2.30** |

- The one level ends at $2.34\times10^{-6}$ after 6 170 694 iterations. The W cycle reaches that residual after 1 029 500 fine iterations (and 60 000 on the coarse levels), each about 2.5 times as long: a decade takes about 2.0 h on one level, 1.0 h with the cycle.
- The W cycle ends at $2.0\times10^{-8}$, after 8.17 h: `res-threshold` is relative to the first iteration of each grid level, and the first fine iteration of the cycle, on the prolongated solution, has a residual about 100 times smaller than the first of the one level.
- After the end of the W cycle the one level ran about 5 % faster (fewer runs on the machine): the ratio is, if anything, an underestimate.

The two runs end at the same solution: the wall temperature ($T_w$ from 139 K to 461 K) differs by at most $2\times10^{-5}$ K, and every variable by at most $9\times10^{-8}$ of its maximum.

---

## What this validates

- The **real-fluid $(p, h)$ tables** under steep property variation near the pseudo-critical line.
- The **low-Mach preconditioned** scheme on an internal flow.
- The heated-wall boundary and the **location** of the wall-temperature peak of heat-transfer deterioration (its height is over-predicted by the standard SA).
- Agreement with an independent code on the same mesh and SA equation: wall temperature within 5.2 K, bulk temperature within 0.18 K.
- The multigrid cycle on a real-fluid, preconditioned case: the same solution as one level, 2.3 times faster at equal cores.

---

## References

1. R. C. Hendricks, R. W. Graham, Y. Y. Hsu, R. Friedman, *Experimental heat-transfer results for cryogenic hydrogen flowing in tubes at subcritical and supercritical pressures to 800 pounds per square inch absolute*, NASA TN D-3095, 1966, [NTRS 19660011645](https://ntrs.nasa.gov/citations/19660011645).
2. J. D. Jackson, "Fluid flow and convective heat transfer to fluids at supercritical pressure," *Nucl. Eng. Des.* 264 (2013) 24–40, doi:[10.1016/j.nucengdes.2012.09.040](https://doi.org/10.1016/j.nucengdes.2012.09.040).
3. I. H. Bell, J. Wronski, S. Quoilin, V. Lemort, "Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp," *Ind. Eng. Chem. Res.* 53 (2014), doi:[10.1021/ie4033999](https://doi.org/10.1021/ie4033999).
