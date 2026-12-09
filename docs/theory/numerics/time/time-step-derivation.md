# Derivation of the Limits

*Deep dive.* The proofs and the evidence behind the limits of [Time-Step Limits](time-step.md). References are those of that page.

## The additive rule for forward Euler

For forward Euler the additive form follows, with the diffusive rates added, from the positivity condition (6.1) of [1]: with first-order upwind convection and central diffusion on a Cartesian mesh the diagonal entry of a row is $-\sum_d \bigl(|a_d|/h_d + 2D/h_d^2\bigr)$ and the others are not negative, so

$$
\tau \sum_d \Bigl(\frac{|a_d|}{h_d} + \frac{2D}{h_d^2}\Bigr) \le 1 ,
$$

the rule with CFL = 1 and VNN = 1/2.

## The convective limits of Heun and RK3

The van Leer slope (van Albada and MC linearise the same way) linearised in smooth flow is the mean of the two one-sided slopes (Fromm's scheme), with symbol

$$
g(\theta) = \tfrac12\bigl[(1-\cos\theta)^2 + i\sin\theta(3-\cos\theta)\bigr],\qquad z = -\nu g .
$$

Minmod and superbee take the smaller or the larger of the two slopes and have no linearisation where they are equal: the constants do not hold for them.

- **Heun** is stable if and only if $\nu \le 1$: with $c = \cos\theta$, $a = 5 - c^2$, $b = 1 - c$,
  $|R(z)|^2 - 1 = \tfrac{\nu}{16}(1-c)^2[\nu(\nu a - 2b)^2 + 4\nu b^2 - 16]$, increasing in $\nu$ and equal to $\tfrac{\nu}{16}(1-c)^4(1+c)(c-3) \le 0$ at $\nu = 1$.
- **RK3** is stable if and only if $\nu \le \nu^\ast = 1.1757678815978$, a root of a polynomial of degree 24 (a cylindrical decomposition in exact arithmetic); with the first-order flux, if and only if $\nu \le 1.2563726633$, half its real stability interval $2.5127453$.
- **Diffusion** gives VNN ≤ 1/2 for Heun and 0.6282 for RK3 (the table rounds them down).

**From 1-D to 2-D and 3-D.** The curve of $-g$ bounds a convex set $K$ (along it $x'y'' - y'x'' = -\tfrac12(1-\cos\theta)(\cos^2\theta + \cos\theta + 4) \le 0$), so a sum over directions is a point of $\nu K$, inside the stability region by the maximum principle: the 1-D limits hold for any split of the Courant number, with no need for a convex stability region.

**Convection and diffusion together.** The additive rule is stable for Heun with CFL = 1 and VNN = 1/2, exactly at every Péclet number (the checkerboard mode reaches $z = -2$). For RK3 the stability region is not convex; the convex hull of $1.17K$ and $[-2.48, 0]$ (and of $1.1757K$ and $[-2.512, 0]$) is shown inside it with a certificate in exact rational arithmetic.

## The viscous operator

On a uniform mesh of equal cells (parallelograms in 2-D, parallelepipeds in 3-D), with frozen coefficients and no boundaries, the viscous operator has a real symmetric Fourier symbol. With the face gradient of ARES, a mode $e^{i\boldsymbol\theta\cdot\mathbf c}$ gives $\rho\,\dot{\hat{\mathbf u}} = -S\hat{\mathbf u}$ with

$$
S = \mu\,\mathrm{tr}(B)\,I + (\mu+\lambda)B,\qquad B = G\Theta G^T,
$$

the columns of $G$ the rows $\nabla\xi_d$ of the metric, $\Theta_{dd} = 4\sin^2(\theta_d/2)$, $\Theta_{de} = \sin\theta_d\sin\theta_e$. A scalar of diffusivity $D$ has the symbol $D\,\mathrm{tr}(\Theta\Gamma)$, $\Gamma_{de} = \nabla\xi_d\cdot\nabla\xi_e$. Since $\Theta = \mathbf c\mathbf c^T + \mathrm{diag}\bigl((1-\cos\theta_d)^2\bigr)$, $c_d = \sin\theta_d$, is positive semidefinite, the eigenvalues are real and not positive, the operator is normal, and the eigenvalue criterion is von Neumann's ([1], §2.4, §3.3).

- **2-D.** $\Theta \le 4I$: for any skew and aspect ratio the spectral radius is exactly $4D\sum_d|\nabla\xi_d|^2$ for a scalar and $4\nu\bigl(\sum_d|\nabla\xi_d|^2 + \lambda_{\max}(\Gamma)/3\bigr) \le \tfrac{16}{3}\nu\sum_d|\nabla\xi_d|^2$ for the momentum. The rate $4D_{\max}\sum_d|\nabla\xi_d|^2$ bounds it, with equality for the scalar of largest diffusivity.
- **3-D.** The sharp constant is $9/2$. With $a$, $b$, $c$ the cosines of the angles between the three $\nabla\xi_d$, the rate bounds the spectral radius if and only if $a^2 + b^2 + c^2 + 2abc \le 1$: true for orthogonal cells, for cells with one direction orthogonal to the other two, and for a rhombohedron up to the edge angle $\arccos(-1/3) = 109.47°$. Elsewhere the radius exceeds it by a factor below $9/8$, and the local step multiplies the rate by
  $$F = \frac{2 + m + 1/m}{4},$$
  where $m + 1 \in (2, 3)$ is the largest eigenvalue of the matrix of the cosines ($m$ the largest root of $m^3 - (a^2+b^2+c^2)\,m - 2abc = 0$): a proven bound, exact on rhombohedra (1.04 at 115°, 1.11 at 119.5°).

The real stability intervals of Heun, $[-2, 0]$, and RK3, $[-2.5127, 0]$, then give VNN = 1/2 and 0.62.

## Next to the axis of a wedge

On the 2-D axisymmetric wedge the stress of the wedge faces adds to the rows of $u_r$ and $u_\theta$ terms that grow as $1/r^2$ next to the axis: in the row of $u_r$ the diagonal $-\tfrac43\nu_e/r^2$ and couplings to the neighbours, in the row of $u_\theta$ the diagonal $-\nu_e/r^2$, with $\nu_e = (\mu_\ell + \mu_t)/\rho$. The diffusive rate takes the increase of the row sum they give,

$$
s_h = \nu_e \max\!\left( \frac{4/3}{r^2} + \frac{2}{3r}\sum_d \bigl(|\nabla\xi_d\cdot\mathbf{e}_x| + |\nabla\xi_d\cdot\mathbf{e}_r|\bigr),\;
\frac{1}{r^2} + \frac{1}{r}\sum_d |\nabla\xi_d\cdot\mathbf{e}_r| \right),
\qquad
\frac{1}{\Delta t_i} \mathrel{+}= \frac{s_h}{4\,\text{VNN}} .
$$

Next to the axis of square cells $s_h = 8\,\nu/\Delta r^2$; far from it $s_h$ vanishes as $1/r$. It applies on every 2-D mesh with a wedge angle, with either sign of the angle, whatever the type of the $k$ faces (with null $k$ faces, which carry no such stress, it only makes the step smaller than needed).

**What supports it.**

- For the **scalars** (energy, turbulence) the operator next to the axis stays self-adjoint in the inner product weighted by the cell volumes, and its row sums are within the rate of each cell: the limits of the table hold for them on every row.
- For the **momentum** no proof covers the cells next to the axis: the operator is not self-adjoint in any inner product with cell weights. The support is evidence. On the discrete operator for cells with $dx/dr$ from 0.01 to 128 and wedges of 0.25° to 5°, its symmetric part is negative semidefinite, its eigenvalues are real to $6\cdot10^{-4}$, and the largest stable VNN with the local step is 0.500 to 0.577 with Heun and 0.628 to 0.725 with RK3. On a diffusion-dominated 1° wedge of 32 × 32 cells, the largest stable VNN over 2000 local steps is about 0.5 with Heun and 0.63 to 0.65 with RK3.

## Positivity with the limiter

The van Leer slope is the flux limiter $\psi(\theta) = \theta/(1+\theta)$, which satisfies $0 \le \psi \le 1$ and $0 \le \psi/\theta \le \mu$ with $\mu = 1$. With Heun and RK3 (SSP coefficient 1), positivity of the scalar advection of each direction holds for $(1+\mu)\nu \le 1$, that is $\sum_d \nu_d \le 1/2$; central diffusion is positive for VNN ≤ 1/2; with the additive rule both hold for CFL ≤ 1/2 and VNN ≤ 1/2 ([1], §5.2, §6.2, §6.4).
