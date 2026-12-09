# Flux Limiters

The limiter $\phi(a, b)$ of the [MUSCL reconstruction](muscl.md) is chosen with `flux-limiter`. All are written with the slope ratio $r = b/a$.

| `flux-limiter` | Character |
|----------------|-----------|
| `minmod` | Most diffusive TVD limiter; strictly monotone |
| `vanleer` | Smooth; a good balance of dissipation and accuracy |
| `vanalbada` | Smooth; less dissipative than van Leer near extrema |
| `MC` (or `mc`) | Monotonized central; steepest gradients inside the TVD region |
| `superbee` | Sharpest TVD limiter |
| `LIMO3` | Third order in smooth regions, non-oscillatory (Čada–Torrilhon) |
| `none` | With `MUSCL`, van Leer, with a warning |

## Formulas

**Minmod**

$$
\phi(a,b)=\begin{cases}\operatorname{sign}(a)\min(|a|,|b|) & ab>0\\ 0 & \text{otherwise}\end{cases}
$$

**Van Leer**

$$
\phi(a,b)=\frac{r+|r|}{1+|r|}\,a
$$

**Van Albada**

$$
\phi(a,b)=\begin{cases}\dfrac{r^2+r}{1+r^2}\,a & ab>0\\ 0 & \text{otherwise}\end{cases}
$$

(without the second case the formula would give a slope for $r < 0$, outside the TVD region).

**MC**

$$
\phi(a,b)=\max\!\bigl(0,\min(2r,\tfrac12(1+r),2)\bigr)\,a
$$

**Superbee**

$$
\phi(a,b)=\max\!\bigl(0,\min(2r,1),\min(r,2)\bigr)\,a
$$

## The TVD region

In Sweby's $(r, \phi)$ diagram every second-order TVD limiter lies between the minmod and the superbee envelopes and passes through $\phi(1) = 1$:

$$
0 \le \phi(r) \le \min(2r,\,2),\qquad \phi(r)=0\ \text{for } r\le 0 .
$$

| Limiter | Dissipation | Smoothness | Position |
|---------|:-----------:|:----------:|----------|
| minmod | High | $C^0$ | lower envelope |
| van Leer | Medium | smooth for $r > 0$, $C^0$ at $r = 0$ | middle |
| van Albada | Medium-low | smooth for $r > 0$, $C^0$ at $r = 0$ | middle |
| MC | Low | $C^0$ | monotonized-central edge |
| superbee | Lowest | $C^0$ | upper envelope |
| LIMO3 | Low (third order where smooth) | piecewise | leaves the second-order TVD region |

A limiter near minmod is the most dissipative; one near superbee is the sharpest but can steepen smooth extrema. LIMO3 leaves the second-order TVD region in smooth flow to recover third order, and does not vanish for $r \le 0$.

## References

1. P. K. Sweby, "High resolution schemes using flux limiters for hyperbolic conservation laws," *SIAM J. Numer. Anal.* 21 (1984).
2. M. Čada, M. Torrilhon, "Compact third-order limiter functions for finite volume methods," *J. Comput. Phys.* 228 (2009).
