# MUSCL Reconstruction

`space-reconstruction` chooses first or second order. Second order comes from a piecewise-linear MUSCL reconstruction of the primitive variables $(p, u, v, w, h, \dots)$ on the four-point stencil $\{i{-}1, i, i{+}1, i{+}2\}$ of each face.

1. **Slopes** from consecutive cell values and the physical spacings:

    $$
    s_0 = \frac{P_i - P_{i-1}}{\Delta l_0},\quad
    s_1 = \frac{P_{i+1} - P_i}{\Delta l_1},\quad
    s_2 = \frac{P_{i+2} - P_{i+1}}{\Delta l_2}.
    $$

2. **Limited slopes**:

    $$
    \bar{s}_L = \phi(s_1, s_0),\qquad
    \bar{s}_R = \phi(s_1, s_2),
    $$

    with $\phi$ the [limiter](limiters.md). Its first argument is the slope next to the face, the second the slope on the far side of the cell that extrapolates, so that the right state mirrors the left one. The symmetric limiters give the same slopes with the arguments swapped; LIMO3 does not, and needs this order for its third order. The one-sided reconstructions of the symmetry, inlet and outlet faces take the same order.

3. **Face values**:

    $$
    P_L = P_i + \bar{s}_L\,\delta l_L,\qquad
    P_R = P_{i+1} - \bar{s}_R\,\delta l_R,
    $$

    with $\delta l_L, \delta l_R$ the distances from the cell centres to the face.

| `space-reconstruction` | Meaning |
|------------------------|---------|
| `first-order` | Donor cell: every slope zero. Most robust, most diffusive |
| `MUSCL` | Second order with the chosen limiter |
| `none` | No reconstruction |

With `MUSCL` and no `flux-limiter`, van Leer is used, with a warning; a limiter given with `first-order` is ignored, with a warning.

Reconstructing $(p, h)$ rather than conservative variables keeps the face states on the $(p, h)$ grid of the fluid table.
