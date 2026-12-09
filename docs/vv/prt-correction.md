# Turbulent Prandtl Correction

A rough wall raises the transfer of momentum, through the form drag of the roughness elements, more than the transfer of heat, which must still cross the viscous sublayer by conduction. A constant turbulent Prandtl number therefore over-predicts the heat flux on rough walls. This case checks the rough-wall Prandtl correction of ARES ([Viscosity and Conductivity](../theory/physics/thermo/transport.md#rough-walls-the-turbulent-prandtl-correction)) on a heated, rough, axisymmetric pipe, against the rough-pipe correlations used by its authors (Latini, Fiore and Nasuti, 2022).

## Background

RANS closes the turbulent heat flux with a turbulent Prandtl number $\mathrm{Pr}_t$:

$$
-\rho\,\overline{u_j' T'} = \frac{\mu_t\,c_p}{\mathrm{Pr}_t}\,\frac{\partial T}{\partial x_j}.
$$

A constant $\mathrm{Pr}_t \approx 0.9$ ties heat transfer to momentum transfer: the Reynolds analogy. The equivalent sand-grain approach of `SA-rough` represents a rough wall as a downward shift $\Delta U^+(h_s^+)$ of the log law, with $h_s$ the sand-grain height. It reproduces the friction, but since roughness enhances momentum more than heat, it over-predicts the heat transfer, increasingly with $h_s/D$. The correction adds a roughness increment to $\mathrm{Pr}_t$ within a few roughness heights of the wall.

## Configuration

- Axisymmetric pipe on a 1° wedge, 120 × 28 cells.
- RANS with `SA-rough` and `Prt-correction = true`, $\mathrm{Pr}_t = 0.9$.
- Heated rough wall: heat flux 3 MW/m², sand-grain height 0.16 mm ($h_s/D = 0.08$).
- Water at **constant properties**: $\rho = 1002.4$ kg/m³, $c_p = 4148.3$ J/(kg K), $\mu = 8.9064\times10^{-4}$ Pa s, $\mathrm{Pr} = 6.033$, $a = 1500$ m/s. $\mathrm{Pr} = 6.033$ is one of the Prandtl numbers at which the correction was calibrated.
- Inlet: mass flux 12 182 kg/(m² s) (about 12 m/s) at 320 K. Outlet: 10 bar.
- RK2 at `cfl` and `vnn` 0.2, MUSCL with minmod, preconditioned update with `HLLC Prec` (the density is constant), $U_\text{ref} = 120$ m/s.
- 7 000 000 iterations.

Holding the properties constant removes real-fluid effects from the comparison, so the only thing tested is the correction itself. Every property but $T$ is constant and $T$ is linear in $h$, so the table interpolation is exact.

## Reference correlations

**Friction.** The Darcy friction factor from the wall shear stress, against **Colebrook–White** for rough pipes:

$$
f_D = \frac{8\,\tau_w}{\rho\,U^2},
\qquad
\frac{1}{\sqrt{f_D}} = -2\log_{10}\!\left(\frac{h_s/D}{3.71} + \frac{2.51}{Re\,\sqrt{f_D}}\right).
$$

**Heat transfer.** The Nusselt number from the wall heat flux, $Nu = q_w D/\bigl(k\,(T_w - T_b)\bigr)$, against **Dipprey–Sabersky**, which links heat transfer to friction and so breaks the Reynolds analogy:

$$
St = \frac{f_D/8}{1 + \sqrt{f_D/8}\,\Bigl[k_f\bigl(Re\,(h_s/D)\sqrt{f_D/8}\bigr)^{0.2}\mathrm{Pr}^{0.44} - 8.48\Bigr]},
\qquad
Nu_{theo} = St\,Re\,\mathrm{Pr},
\qquad k_f = 5.19 .
$$

With the correction active, $Nu/Nu_{theo} \approx 1$. Without it the heat transfer is over-predicted by a factor that grows with the relative roughness: about 2.6 for this $h_s/D = 0.08$, interpolated from the reference paper.

Both references are taken at the Reynolds number of the station at $x = 0.9\,L$ ($x/D = 108$, $Re = 2.74\times10^4$), the start of the developed region, where the values below are averaged. From $x/D \approx 40$ on, the two ratios no longer change (within $5\times10^{-4}$).

## Results

### Friction

<figure>
  <img src="../img/prt_cf.png" alt="Non-dimensional friction factor along the pipe" width="640">
  <figcaption>Friction factor relative to Colebrook–White along the pipe. The dashed line at about 0.95 is the extrapolated CFD value of the reference paper.</figcaption>
</figure>

After the entrance region ARES settles at $f_D/f_{D,theo} = 0.934$: 1.7 % below the CFD of the reference paper and 6.6 % below Colebrook–White. `SA-rough` reproduces the rough-wall friction, the half of the problem where the sand-grain approach already works.

### Heat transfer

<figure>
  <img src="../img/prt_Nu.png" alt="Non-dimensional Nusselt number along the pipe, with and without correction" width="640">
  <figcaption>Nusselt number relative to Dipprey–Sabersky along the pipe (target: 1). The dashed line marks the level of the uncorrected SA for this roughness, about 2.6.</figcaption>
</figure>

With the correction ARES settles at $Nu/Nu_{theo} = 0.969$, 3 % below the Dipprey–Sabersky target. Without it the heat transfer would be over-predicted by a factor of about 2.6: the drop from that level to the target is the effect of the model.

## What this validates

- The turbulent-Prandtl correction and its coupling to the effective conductivity.
- The roughness shift of `SA-rough` through the sand-grain height.
- The heated-wall boundary on an axisymmetric geometry.

The correction acts only with a rough model (`SA-rough` here) and a non-zero `ks`; on a smooth wall it reduces to the constant $\mathrm{Pr}_t$.

---

## References

1. B. Latini, M. Fiore, F. Nasuti, "Modeling liquid rocket engine coolant flow and heat transfer in high roughness channels," *Aerosp. Sci. Technol.* 126 (2022) 107672, doi:[10.1016/j.ast.2022.107672](https://doi.org/10.1016/j.ast.2022.107672).
2. R. B. Dipprey, R. H. Sabersky, "Heat and momentum transfer in smooth and rough tubes at various Prandtl numbers," *Int. J. Heat Mass Transfer* 6 (1963) 329–353, doi:[10.1016/0017-9310(63)90097-8](https://doi.org/10.1016/0017-9310(63)90097-8).
3. C. F. Colebrook, "Turbulent flow in pipes, with particular reference to the transition region between the smooth and rough pipe laws," *J. Inst. Civ. Eng.* 11 (1939) 133–156, doi:[10.1680/ijoti.1939.13150](https://doi.org/10.1680/ijoti.1939.13150).
4. J. Nikuradse, *Laws of flow in rough pipes*, NACA TM 1292, 1950.
