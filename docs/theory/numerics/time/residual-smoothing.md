# Residual Smoothing

Implicit residual smoothing (IRS) raises the stability limit of the explicit scheme by smoothing the residual with a Laplacian operator before the update. In each direction the smoothed residual satisfies

$$
\mathbf R^\ast_i = \frac{\mathbf R_i + \varepsilon(\mathbf R^\ast_{i-1} + \mathbf R^\ast_{i+1})}{1 + 2\varepsilon},
$$

$\varepsilon$ = `irs-beta`, approximated with two Jacobi sweeps from $\mathbf R^\ast = \mathbf R$, one direction at a time.

On the shortest wave ($\mathbf R_{i\pm1} = -\mathbf R_i$) the two sweeps give the gain

$$
g = \frac{1 + 4\varepsilon^2}{(1 + 2\varepsilon)^2},
$$

smallest, $1/2$, at $\varepsilon = 1/2$: `irs-beta = 0.5` damps that wave the most, and a larger value damps it less.

## Steady runs only

The smoothed residual is not the residual of the space discretization, so a run with IRS does not follow the transient of the discretized equations. The change does not vanish as $\Delta t \to 0$: in each direction the smoothing turns the semi-discrete system into

$$
(I - \varepsilon\,\delta^2)\,\frac{d\mathbf{U}}{dt} = -\frac{\mathbf{R}}{V},
$$

which slows a Fourier mode of wavenumber $k$ by $1 + 4\varepsilon\sin^2(k\Delta x/2)$: a change of order $\varepsilon(k\Delta x)^2$ for resolved waves, of order one at discontinuities. ARES therefore refuses IRS at set-up with `time-accurate = true`.

IRS changes the path to the steady state, not the steady state: a zero residual stays zero.

## Smoothed residuals

`irs-variables = all`, the default, smooths every residual, the turbulence equations included. `flow` smooths those of mass, momentum and energy only; the turbulence equations then advance with the same local step, unsmoothed, and above their explicit limit they become the unstable part. `all` is meant for Spalart–Allmaras; the $k$–$\omega$ models can diverge with it.

## References

1. A. Jameson, W. Schmidt, E. Turkel, "Numerical solution of the Euler equations by finite volume methods using Runge–Kutta time-stepping schemes," AIAA-81-1259, 1981.
