# Turbulent Flat Plate of the NASA TMR

The zero-pressure-gradient flat plate of the NASA Turbulence Modeling Resource (TMR) is the standard check of a turbulence-model implementation: every code that implements a model correctly approaches the same skin friction as the grid is refined. ARES runs it with four models, Spalart–Allmaras (SA), SST, Wilcox (2006) $k$-$\omega$ and the SSG/LRR-$\omega$ Reynolds-stress model, on three grids of the TMR family, and compares the result and its grid limit with the TMR codes: CFL3D and FUN3D, or CFL3D and TAU for SSG/LRR-$\omega$.

This is a verification of the implementation, not a validation against experiments. The case is set up as the same case of [MOSE](https://open-hydra.github.io/MOSE/vv/2D-flat-plate-turbulent-tmr/): the same flow, gas, grids, boundaries, free-stream turbulence, initial field, models, time scheme, iterations and acceptance criteria, with the HLLC Riemann solver and the primitive update for every model.

**Reference**: NASA TMR, 2D Zero Pressure Gradient Flat Plate Verification Case:
[introduction](https://tmbwg.github.io/turbmodels/flatplate.html),
[grids](https://tmbwg.github.io/turbmodels/flatplate_grids.html), results with
[SA](https://tmbwg.github.io/turbmodels/flatplate_sa.html), [SST-Vm](https://tmbwg.github.io/turbmodels/flatplate_sst.html),
[Wilcox2006-klim-m](https://tmbwg.github.io/turbmodels/flatplate_w06.html) and
[SSGLRR-RSM-w2012](https://tmbwg.github.io/turbmodels/flatplate_ssglrrrsm.html).

## Summary

| Model | Grid limit of $c_f(0.97)$ against CFL3D on its finest grid | Observed order | Verdict |
|---|---|---|---|
| SA | +0.45 % | 1.85 | **Agrees**: near second order, GCI 0.43 %; the limit lies above CFL3D by a little more than its uncertainty, within the margin of the set-up |
| SST | +0.29 % | 1.31 | Agrees, but the grids are not fine enough to be conclusive |
| Wilcox 2006 | +0.53 % | 1.43 | Agrees, but the grids are not fine enough to be conclusive |
| SSG/LRR-$\omega$ | +0.42 % | 1.33 | Agrees, but the grids are not fine enough to be conclusive |

The four models meet every acceptance criterion. On the finest grid ARES lies within the band of the two TMR codes, widened by the margin of the set-up, for all four. The TMR codes themselves converge slowly on these grids with SST, Wilcox 2006 and SSG/LRR-$\omega$ (observed orders 0.56 to 2.06), so a low observed order is a property of the grids. The skin friction of ARES lies about 0.35 % above that of MOSE on the same grids, for every model: the flow outside the boundary layer is faster in ARES ([below](#against-mose)).

---

## The case

A flat plate from $x = 0$ to $x = 2$ m in a domain from $x = -0.333$ to $x = 2$ and from $y = 0$ to $y = 1$, at $M = 0.2$ and $\mathrm{Re} = 5\times10^6$ per metre, with an adiabatic wall and the free-stream turbulence of the TMR.

| Quantity | Value |
|----------|-------|
| Free stream | $T_\infty = 555$ K, $p_\infty = 10^5$ Pa, $U_\infty = 94.445$ m/s ($M = 0.2$) |
| Gas | calorically perfect air, $c_p = 1004.5$ J/(kg K), $R = 286.998$ J/(kg K), $\gamma = 1.400$ |
| Viscosity, conductivity | constant, $\mu = 1.1858686\times10^{-5}$ Pa s, $k = 0.016544514$ W/(m K) ($\mathrm{Pr} = 0.72$); $\mathrm{Pr}_t = 0.9$ |
| Free-stream turbulence | SA $\tilde\nu = 3\nu_\infty$; SST, Wilcox 2006 $k = 9\times10^{-9}a_\infty^2$, $\omega = 10^{-6}\rho_\infty a_\infty^2/\mu_\infty$; SSG/LRR $R_{ii} = 6\times10^{-9}a_\infty^2$, $R_{ij} = 0$ ($i \ne j$), the same $\omega$ |
| Wall value of $\omega$ | practical, $800\,\nu/d^2$ |
| Initial field | uniform: $p = 99\,999.9$ Pa, $T = 555$ K, $u = 94.445$ m/s; $\tilde\nu = 10^{-6}$ m²/s, or $k = 2.25\times10^{-3}$ m²/s², $\omega = 6250$ s⁻¹ ($R_{ii} = \tfrac23 k$) |

The gas is the one of MOSE, as a real-fluid $(p, h)$ table that ARES interpolates bilinearly: ATLAS GPB writes it with `thermo = custom` and a perfect-gas class. On its grid, 13 pressures from 0.7 to 1.3 bar and 401 temperatures from 450 to 650 K, the interpolation is exact in $p$ and, in $h$, exact for $T$, $c_p$, $\mu$ and $k$ and within $10^{-6}$ for $\rho$, $a$ and the derivatives.

| Boundary | TMR | ARES |
|---|---|---|
| Inflow, $x = -0.333$ | total pressure and temperature, $p_0/p_\infty = 1.02828$, $T_0/T_\infty = 1.008$ | mass-flux inlet: $\rho_\infty U_\infty = 59.2935$ kg/(m² s) and $T_\infty$, normal to the face, with the free-stream turbulence |
| Outflow, $x = 2$ | static pressure $p_\infty$ | outlet at $p_\infty$ |
| Top, $y = 1$ | far-field Riemann condition | outlet at $p_\infty$ (a slip wall where gas would enter) |
| $y = 0$, $x < 0$ | symmetry | symmetry |
| Plate, $0 \le x \le 2$ | adiabatic no-slip wall | adiabatic wall |
| $k$ faces of the 2-D mesh | – | symmetry ($w$ is not integrated) |

### Grids

Three grids of the TMR family `flatplate_clust2`, each every other node of the next finer one: 35 × 25, 69 × 49 and 137 × 97 nodes (816, 3264 and 13 056 cells; 28, 56 and 112 cells on the plate), four, three and two levels below the finest grid of the TMR, 545 × 385.

### Numerics

| Parameter | SA | SST | Wilcox 2006 | SSG/LRR-$\omega$ |
|---|---|---|---|---|
| Riemann solver, update | HLLC, prim | HLLC, prim | HLLC, prim | HLLC, prim |
| `cfl` / `vnn` | 0.8 / 0.3 | 0.8 / 0.3 | 1.0 / 1.0 | 0.8 / 0.3 |
| Time scheme | RK3, local time step | RK3, local time step | RK3, local time step | RK3, local time step |
| Residual smoothing | `irs-beta = 0.5`, flow equations | same | same | same |
| Reconstruction | MUSCL, van Leer | MUSCL, van Leer | MUSCL, van Leer | MUSCL, van Leer |
| Point-implicit sources | on | on | on | on |
| Iterations | 300 000 | 300 000 | 300 000 | 300 000 |

These are the values of the MOSE case, except for the Riemann solver and the update (MOSE: AUSM+ for SA, SLAU for SST and SSG/LRR, HLLC for Wilcox 2006, on the conservative variables). Every run makes all its iterations and writes a solution every 20 000: the last three and the final one give the iterative error.

### Differences from the TMR and from MOSE

A margin $m$ in the acceptance criteria accounts for the differences from the TMR set-up, as in MOSE:

| Difference | Effect on $c_f$ |
|---|---|
| Top boundary: outflow at $p_\infty$ instead of a far-field condition | about 0.3 % (estimated by MOSE from the edge velocity; the TMR reports < 0.2 % for a similar change) |
| Constant viscosity instead of Sutherland's law | 0.09 % (measured by MOSE with SA on the 69 × 49 grid) |
| SA: without the $f_{t2}$ term (SA-noft2) | none for this case, according to the TMR |
| SST: SST-2003m instead of SST-Vm | not measured; the TMR finds the variants nearly identical here |
| Wilcox 2006: exact production (klim-e) instead of $2\mu_t S_{ij}S_{ij}$ | below $3\times10^{-4}$ of the production (MOSE) |
| SSG/LRR-$\omega$: second-order advection of the turbulence variables, where CFL3D and TAU used first order | changes how $c_f$ approaches its limit, not the limit |

The margin is $m$ = 0.5 % for SA and 1 % for the other three models. The differences from MOSE are not covered by it:

| Difference from MOSE | |
|---|---|
| Inflow | ARES has no inlet at total pressure and temperature: a mass-flux inlet with the mass flux and static temperature of the free stream (at $p = p_\infty$ both give the free stream) |
| Outlet and top | same type and data, another implementation: MOSE takes the face state from the outgoing Riemann invariant and the isentropic relation at $p_\infty$; ARES solves the HLLC Riemann problem between the reconstructed cell state and the cell state at $p_\infty$ |
| $k$ faces | symmetry, where MOSE has the null type |
| Riemann solver, update | HLLC and the primitive update for every model |
| Reconstructed variables | $p, u, v, w, h$ (MOSE: $\rho, u, v, w, p$) |
| Gas | the same perfect gas, interpolated in a table (exact, or within $10^{-6}$) where MOSE evaluates it in closed form |

The flux, the update and the reconstruction change $c_f$ on a given grid through the numerical dissipation, not its grid limit; the boundaries change the flow outside the layer by a small amount.

---

## Acceptance criteria

The quantities are $c_f = |\tau_x|/q_\infty$ at the face centres of the plate, with $q_\infty = \gamma p_\infty M^2/2$ = 2800 Pa; $c_f$ at $x = 0.970084071$ and at $x = 1.90334$ (linear interpolation between the two nearest face centres); the drag coefficient $C_D = \sum c_f\,\Delta x/2$ over the plate. The iterative error $e_{it}$ of a quantity is its largest minus its smallest value over the last three numbered solutions and the final one.

From the three grids (1 the finest, ratio 2), as in the TMR summary of Celik et al. (2008): the observed order $p = \ln|\varepsilon_{32}/\varepsilon_{21}|/\ln 2$ ($\varepsilon_{21} = f_2 - f_1$, $\varepsilon_{32} = f_3 - f_2$), the limit $f_{ext} = (2^p f_1 - f_2)/(2^p - 1)$, the grid convergence index $GCI = 1.25\,|\varepsilon_{21}/f_1|/(2^p - 1)$ and the uncertainty $U = GCI\,|f_1| + e_{it}$. The formal order 2 and the factor 3 replace $p$ and 1.25 for oscillatory or diverging convergence, for $p < 0.5$ or $p > 4$, or when a difference of the grids is below $10\,e_{it}$. For each model:

- **(d) converged runs**: $e_{it} \le GCI\,|f_1|/10$, for $c_f(0.97)$, $c_f(1.90)$ and $C_D$;
- **(1) finest grid**: on the 137 × 97 grid, $c_f(0.97)$ inside the band of CFL3D and the second TMR code on the same grid, widened by $m\,c_f$: $|c_f - (c_\mathrm{CFL3D} + c_2)/2| \le |c_\mathrm{CFL3D} - c_2|/2 + m\,c_f$ (reported, not required, on the two coarser grids);
- **(2) grid limit**: $|f_{ext} - c_\mathrm{CFL3D,\,545\times385}| \le U + m\,c_{f,1}$, for $c_f(0.97)$.

For SSG/LRR-$\omega$ the analysis also reports $u^+(y^+)$ in the column of cells nearest $x = 0.97$ of the 137 × 97 grid against CFL3D on the 545 × 385 grid (RMS over $2 < y^+ < 1000$), and the Reynolds stresses of that column.

The case also has a short form: 5000 iterations restarted from the stored converged solutions of the coarsest grid, which must keep $c_f(0.97)$, $c_f(1.90)$ and $C_D$ within $10^{-5}$ of their values. It guards the steady state in a few minutes. The full form takes about 50 core-hours.

---

## Results

300 000 iterations of each run, from the uniform field.

### Skin friction on each grid

$c_f(0.97) \times 10^3$. The last columns compare the distance of ARES from the mean of the two TMR codes with the half-width of their band widened by $m\,c_f$ (criterion (1)).

| Model | Grid | ARES | CFL3D | FUN3D / TAU | Distance vs half-width | Inside |
|---|---|---|---|---|---|---|
| SA | 35 × 25 | 2.59601 | 2.79569 | 2.66738 | 0.1355 vs 0.0771 | no |
| | 69 × 49 | 2.68400 | 2.72835 | 2.69498 | 0.0277 vs 0.0301 | yes |
| | **137 × 97** | 2.70841 | 2.71115 | 2.70215 | 0.0018 vs 0.0180 | **yes** |
| SST | 35 × 25 | 2.37686 | 2.55183 | 2.51562 | 0.1569 vs 0.0419 | no |
| | 69 × 49 | 2.56860 | 2.62625 | 2.60951 | 0.0493 vs 0.0341 | no |
| | **137 × 97** | 2.64606 | 2.66477 | 2.65845 | 0.0156 vs 0.0296 | **yes** |
| Wilcox 2006 | 35 × 25 | 2.43007 | 2.56221 | 2.56755 | 0.1348 vs 0.0270 | no |
| | 69 × 49 | 2.61853 | 2.65134 | 2.66962 | 0.0420 vs 0.0353 | no |
| | **137 × 97** | 2.68837 | 2.69148 | 2.69406 | 0.0044 vs 0.0282 | **yes** |
| SSG/LRR-$\omega$ | 35 × 25 | 2.45635 | 2.62550 | 2.55474 (TAU) | 0.1338 vs 0.0599 | no |
| | 69 × 49 | 2.60357 | 2.65419 | 2.63056 (TAU) | 0.0388 vs 0.0379 | no |
| | **137 × 97** | 2.66221 | 2.67370 | 2.66745 (TAU) | 0.0084 vs 0.0298 | **yes** |

Only the finest grid is required to pass. On the coarser grids the TMR codes also disagree with each other, by 4.7 % with SA on the 35 × 25 grid.

### Grid limit

$c_f(0.97) \times 10^3$:

| | SA | SST | Wilcox 2006 | SSG/LRR-$\omega$ |
|---|---|---|---|---|
| Observed order $p$ | 1.85 | 1.31 | 1.43 | 1.33 |
| Limit | 2.71777 | 2.69855 | 2.72950 | 2.70105 |
| GCI | 0.43 % | 2.48 % | 1.91 % | 1.82 % |
| Uncertainty $U$ | 0.0118 | 0.0656 | 0.0514 | 0.0486 |
| CFL3D, 545 × 385 | 2.70562 | 2.69085 | 2.71511 | 2.68987 |
| FUN3D / TAU, 545 × 385 | 2.70541 | 2.69055 | 2.71770 | 2.69044 (TAU) |
| Limit − CFL3D | +0.449 % | +0.286 % | +0.530 % | +0.416 % |
| Used fraction of the allowed band $U + m\,c_{f,1}$ | 0.48 | 0.08 | 0.18 | 0.15 |

On the same three grids the observed orders of the TMR codes are:

| | SA | SST-Vm | Wilcox2006-klim-m | SSGLRR-RSM-w2012 |
|---|---|---|---|---|
| CFL3D | 1.97 | 0.95 | 1.15 | 0.56 |
| FUN3D / TAU | 1.94 | 0.94 | 2.06 | 1.04 (TAU) |

$c_f(1.90)$ and the drag coefficient also converge monotonically, with orders from 1.07 to 2.02. All runs are iteratively converged (criterion (d)): the largest iterative error of $c_f(0.97)$, $c_f(1.90)$ and $C_D$ is $5.1\times10^{-5}$ of the value (SA, 137 × 97, $c_f(1.90)$). The first cell lies at $y^+ \le 1.40$ on the 35 × 25 grid, $\le 0.74$ on 69 × 49 and $\le 0.42$ on 137 × 97.

### Against MOSE

| | SA | SST | Wilcox 2006 | SSG/LRR-$\omega$ |
|---|---|---|---|---|
| $c_f(0.97) \times 10^3$, 137 × 97: ARES / MOSE | 2.70841 / 2.69807 | 2.64606 / 2.63669 | 2.68837 / 2.67867 | 2.66221 / 2.65319 |
| ARES − MOSE | +0.38 % | +0.36 % | +0.36 % | +0.34 % |
| Limit: ARES / MOSE | 2.71777 / 2.70806 | 2.69855 / 2.69170 | 2.72950 / 2.71960 | 2.70105 / 2.68894 |
| Observed order: ARES / MOSE | 1.85 / 1.81 | 1.31 / 1.26 | 1.43 / 1.43 | 1.33 / 1.38 |

The difference is the same for the four models, which points to the mean flow rather than to the models. Outside the boundary layer ($y = 0.1$, $x = 0.97$, 137 × 97 grid) ARES has $u/U_\infty$ = 1.0017 to 1.0018, MOSE 0.99984 to 0.99987 and CFL3D on the 545 × 385 grid 0.99852. With $c_f$ referred to $U_\infty$ scaling about as $u_e^2$, the 0.19 % of $u_e$ between ARES and MOSE is worth about 0.37 % of $c_f$ (an estimate, not a measurement). The flow outside the layer is set by the boundaries, where the two codes differ: the inlet, and the implementation of the outlet on the outflow and the top.

### Figures

Left: $c_f(0.97)$ against the grid size $h = N^{-1/2}$ ($N$ the number of cells), ARES on its three grids with the limit and its uncertainty, and the TMR codes on their five grids. Right: $c_f$ along the plate, ARES on its three grids and the TMR codes on the 545 × 385 grid.

<figure>
  --8<-- "docs/vv/img/flat-plate-tmr-sa.svg"
  <figcaption>Spalart–Allmaras.</figcaption>
</figure>

<figure>
  --8<-- "docs/vv/img/flat-plate-tmr-sst.svg"
  <figcaption>SST (TMR data: SST-Vm).</figcaption>
</figure>

<figure>
  --8<-- "docs/vv/img/flat-plate-tmr-wilcox2006.svg"
  <figcaption>Wilcox 2006 (TMR data: Wilcox2006-klim-m).</figcaption>
</figure>

<figure>
  --8<-- "docs/vv/img/flat-plate-tmr-ssglrr.svg"
  <figcaption>SSG/LRR-ω (TMR data: SSGLRR-RSM-w2012, CFL3D and TAU).</figcaption>
</figure>

### SSG/LRR-ω: velocity profile and Reynolds stresses

<figure>
  --8<-- "docs/vv/img/flat-plate-tmr-ssglrr-profile.svg"
  <figcaption>SSG/LRR-ω on the 137 × 97 grid at x = 0.951 (the cell column nearest x = 0.97; first cell at y⁺ = 0.18). Left: u⁺ against CFL3D on the 545 × 385 grid. Right: the Reynolds stresses in wall units.</figcaption>
</figure>

- The velocity profile $u^+$ differs from CFL3D by 1.2 % RMS over $2 < y^+ < 1000$ (48 cells).
- In the log layer ($50 < y^+ < 300$, 14 cells) the normal stresses are $\overline{u'u'} : \overline{v'v'} : \overline{w'w'} = 0.908 : 0.437 : 0.656$ of $k$. An eddy-viscosity model would give 2/3 to each: the anisotropy is what a Reynolds-stress model adds.
- The shear stress is $-\overline{u'v'}/k = 0.305$, close to the value 0.31 of Bradshaw's relation that SST uses for its constant $a_1$. MOSE gives the same four ratios.

The TMR gives the Reynolds stresses of CFL3D and TAU only as contour plots, so they are not compared.

---

## Conclusions

- **SA agrees with the TMR codes.** The observed order is 1.85, close to the formal 2, and the GCI is 0.43 %. The limit lies 0.45 % above CFL3D, a little more than its uncertainty $U$ (0.43 %): criterion (2) holds within the margin of the differences from the TMR set-up (the band is used to 0.48).
- **SST, Wilcox 2006 and SSG/LRR-$\omega$ agree with the TMR codes, but not conclusively.** Both criteria pass, but the observed orders (1.31 to 1.43) and GCIs (1.8 to 2.5 %) show that the three grids are not in the asymptotic range for these models. The criterion passes because the uncertainty is large, not because the limit is precise. The TMR codes behave the same way on these grids.
- **On the finest grid** ARES lies inside the band of the two TMR codes widened by $m\,c_f$ for every model, and with SA inside the band itself (0.0018 against a half-width of 0.0045).
- **The limits lie 0.29 to 0.53 % above CFL3D for every model**, and ARES lies about 0.35 % above MOSE on every grid: the flow outside the boundary layer, 0.19 % faster than in MOSE, is worth about that much (an estimate, not a measurement).

## Limits

- Only three grids: the two finest grids of the TMR are not run.
- The effect of the wall spacing ($y^+$ study of the TMR) is not run.
- The SST and Wilcox 2006 variants differ from those of the TMR data, and their effect is not measured.
- The Reynolds stresses of SSG/LRR-$\omega$ are not compared with the TMR codes, which give them only as contour plots.
- The effect of the boundaries on the flow outside the layer, and through it on $c_f$, is estimated, not measured.
- On the 35 × 25 grid the pressure residual stops falling 3.4 (SSG/LRR-ω) to 6.1 orders below its largest value and oscillates there, but $c_f$ no longer changes (iterative error at most $1.5\times10^{-7}$ of the value). On the two finer grids it falls by 7.1 to 10.2 orders.
