# Ghost Cells

Behind a viscous wall (`301`, `302`, and the coupled walls `103`, `104`) and an extrapolation face (`400`), the two layers of ghost cells are filled once per stage, before the fluxes. The viscous fluxes, the MUSCL reconstruction and the turbulence sources read the same values.

## The rules

The quantities extrapolated are those whose differences the viscous fluxes and the sources take: the temperature $T$, the velocity $\mathbf u$, the turbulence variables per unit mass, and the pressure $p$. The ghost state follows from them through the tables: $h = h(p, T)$, $\rho = \rho(p, h)$.

With $q_1$, $q_2$ the values in the wall cell and in the next one:

| Class | Quantities | First ghost cell | Position of its value |
|---|---|---|---|
| Wall value | Velocity at walls (zero); turbulence variables at walls ($k$, $R_{ij}$, smooth-wall $\tilde\nu$: zero; $\omega$, rough-wall $\tilde\nu$: the wall value of the model) | $2q_w - q_1$ | $2\mathbf{x}_f - \mathbf{x}_1$ |
| Wall temperature | $T$ at `302` | $\max(2T_w - T_1,\ T_w/2)$ | $2\mathbf{x}_f - \mathbf{x}_1$ |
| Extrapolated | $p$; $T$ at `103`, `104`, `301`, `400`; velocity and turbulence at `400` | $q_1 + \psi(q_1 - q_2)$ | $\mathbf{x}_1 + s(\mathbf{x}_1 - \mathbf{x}_2)$ |

- $\mathbf{x}_f$ is the centre of the face, $\mathbf{x}_1$, $\mathbf{x}_2$ those of the cells.
- $s = 2\Delta l_1/(\Delta l_1 + \Delta l_2)$, the ratio of the distances of the MUSCL reconstruction at the first interior face; 1 on uniform cells.
- $\psi \le s$ is the largest value that keeps $p$, $T$ and each turbulence variable within $[q_1/2,\ 2q_1]$; the velocity is not limited.
- The wall values of the turbulence variables are those of the wall fluxes, from the same wall state.
- With one cell across the face the extrapolated quantities are copied. In an inviscid run every quantity is extrapolated.
- The second layer takes $2q_w - q_2$, $\max(2T_w - T_2,\ T_w/2)$ and $q_1 + 2\psi_2(q_1 - q_2)$; no flux reads it.
- The pressure and temperature of each layer are then kept within the fluid tables.

## Properties

- **Positivity.** The ghost state has $p > 0$ and $T > 0$ and lies in the tables. The extrapolation amplifies $q_1$ by at most $1 + s$. A quadratic extrapolation, $3q_1 - 3q_2 + q_3$, would amplify by 3 and 6 on the two layers and could leave the tables.
- **Wall value.** Without the floor, the value interpolated at the face centre, $(G_1 + q_1)/2$, is the wall value for any profile. The floor $T_w/2$ acts only where the first cell is more than 1.5 times hotter than a cooled wall; there the wall flux still takes $T_w$.
- **Linear fields.** The rules are affine combinations whose coefficients sum to one, so for a linear field the ghost value is the field at the position of the table. With these positions in the face metrics (`stencil`), the face gradients next to walls and `400` faces are exact for those fields, whatever the density; so is the MUSCL reconstruction at the first interior face along a straight grid line.
- **One set of ghost cells.** The wall flux routines write no ghost values, and the sources take the positions of the table.

Where a limit acts, the ghost value is no longer the value of the field at its position, and the gradients next to the face are first order there. At the end of a run in which a limit acted, one line reports how often:

```text
 Ghost cells of walls and 400 faces, fills with the extrapolation cut: <n>, with the 302 temperature at T_w/2: <m>, brought within the fluid tables: <t>
```

## Limits

- The coupled walls `103` and `104` take the wall values of the turbulence variables of an adiabatic wall at the state of the cell. This is exact for $k$, $R_{ij}$ and $\tilde\nu$ on a smooth wall; on a rough wall $\tilde\nu$ takes the rough-wall value, as the wall flux of the other solver does. The wall value of $\omega$ differs from that at the state of the coupled surface by the ratio of the kinematic viscosities at the two temperatures: of order one, and it enters only the sources and the limited reconstruction of the first face.
- The temperature of a `301` wall is extrapolated, exact for every linear field, rather than set from the heat flux.
