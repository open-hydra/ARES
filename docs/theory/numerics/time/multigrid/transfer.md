# Transfer Operators

## Restriction (fine to coarse)

At set-up the field of every coarse level is the volume average of the primitive variables of its fine cells:

$$
\mathbf P_\text{coarse} = \frac{\sum_{\text{fine}\in\text{coarse}} \mathbf P_\text{fine}\,V_\text{fine}}{\sum_{\text{fine}\in\text{coarse}} V_\text{fine}}
$$

(8 cells in 3-D, 4 in 2-D). It divides by the sum of the fine volumes, not by the coarse volume, which differs on curved grid lines: a uniform field stays uniform.

## Prolongation (coarse to fine)

When a level has run its iterations, its solution (not a correction) goes to the next finer level by trilinear (3-D) or bilinear (2-D) interpolation between cell centres. Each fine cell takes a weighted contribution of its parent coarse cell and of the neighbours toward its own corner of the parent.

**3-D.** The parent, three face neighbours, three edge neighbours and one corner neighbour:

$$
a_1 = \tfrac{27}{64},\quad
a_2 = \tfrac{9}{64},\quad
a_3 = \tfrac{3}{64},\quad
a_4 = \tfrac{1}{64},
\qquad a_1 + 3a_2 + 3a_3 + a_4 = 1 .
$$

**2-D.** The parent, two face neighbours and one corner neighbour:

$$
a_1 = \tfrac{9}{16},\quad
a_2 = \tfrac{3}{16},\quad
a_3 = \tfrac{1}{16},
\qquad a_1 + 2a_2 + a_3 = 1 .
$$

The weights sum to one, so a uniform field stays uniform. The FAS cycle prolongates its corrections with the same weights.
