# Manifold

`type = manifold` (code `501`) joins faces through a lumped plenum. The gas that leaves the domain through the `outlet` faces of the section comes back through its `inlet` faces. There can be any number of each, on any blocks and MPI ranks, matching or not cell by cell: the turn-around between the two channels of a counter-flow element, or a header that feeds several channels.

```ini
[turn]
type   = manifold
outlet = 1:2        ; block:face where the gas leaves (comma-separated list)
inlet  = 2:2        ; block:face where it comes back
K      = 1.0        ; loss on the dynamic pressure of the outlet faces (default 0)
```

One section per manifold. The roles are fixed by the section, not by the direction of the flow.

## What the plenum does

At every stage ARES gathers, over the outlet cells whose gas leaves, the mass flow $\dot m$ and, weighted by it, the total enthalpy, the dynamic pressure $q$ and the turbulence variables. Over the inlet cells it gathers the area, the static pressure and their dynamic pressure. Then:

- **Inlet faces** take a uniform mass flux $g = \texttt{mdot-ratio}\,\dot m / A_\text{in}$ along the face normal, the total enthalpy $h_{0,\text{out}} - \texttt{dh0}$ and the mean turbulence. The static state follows from the pressure of the cell through the fluid tables.
- **Outlet faces** take the static pressure $p_{0,\text{out}} - q_\text{out}$, where $p_{0,\text{out}} = p_{0,\text{in}}/\texttt{p0-ratio} + K\,q_\text{out}$.

| Key | Default | Meaning |
|---|---|---|
| `K` | 0 | Loss coefficient on the outlet dynamic pressure; `1` loses it all, as a jet into a plenum at rest |
| `mdot-ratio` | 1 | Mass-flow ratio (one element simulated out of N, a bleed) |
| `p0-ratio` | 1 | Total-pressure ratio (a turbine) |
| `dh0` | 0 | Specific work taken out [J/kg] |
| `rf` | 1 | Relaxation of the outlet pressure toward that of the cell |

With the defaults the plenum is loss-free and perfectly mixed: mass, total enthalpy and total pressure cross it exactly. With `mdot-ratio` ≠ 1 or `dh0` ≠ 0 the link is a mass or energy sink by construction.

## Special cases

- An outlet face whose cell has the gas moving inward is a slip wall for that evaluation.
- While nothing leaves (a case started at rest), the inlet faces are slip walls and the outlet faces take the mean static pressure of the inlet side.
- Unlike the inlet `404`, a manifold inlet face takes its mass flux whatever the direction of the gas in its cell.
- Each multigrid level gathers its own faces.

## Log

One line per manifold and grid level, every `shell-diter` iterations:

```text
manifold <id>, grid level <l>, iteration <n>: mdot out/in, h0 out/in, p0 out/in, taken out
```

with the mass flows, total enthalpies and total pressures of the two sides, and the power $\dot m\,\texttt{dh0}$.
