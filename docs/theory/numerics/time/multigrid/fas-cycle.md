# FAS Cycle

With `cycle = none`, the default, each level solves its own discrete equations and the coarse levels only provide the starting field of the finer ones: there is no V or W cycle and no forcing term.

With `cycle = v` or `w`, the levels below the one being computed run a cycle of the Full Approximation Scheme, in the form Jameson gave it for the Euler equations [1]. It is the cycle of MOSE, with the same keys and defaults; its steps and the choice of its defaults are described in the [MOSE documentation](https://open-hydra.github.io/MOSE/theory/numerics/time/multigrid/fas-cycle/).

## The cycle

From iteration `cycle-start` of the level being computed, $h$, after the first `pre-iter` iterations of every group of `pre-iter + post-iter`:

1. Its residual and its state are restricted to the next coarser level $H$, whose forcing term

    $$
    \mathbf P_H = d_r \sum_{\text{fine}\,\in\,\text{coarse}} \left(\mathbf R_h + \mathbf P_h\right) - \mathbf R_H\!\left(\mathbf U_H^{(0)}\right)
    $$

    ($d_r$ = `damp-restriction`, $\mathbf P_h = 0$ on the level being computed) is added to the residual of every stage of that level.
2. Level $H$ takes `pre-iter` steps (`coarse-iter` on the coarsest level); the coarser levels follow in the same way, once with `v` and twice with `w`; then `post-iter` steps.
3. The change of its state, interpolated with the weights of the [prolongation](transfer.md#prolongation-coarse-to-fine) and multiplied by $d_p$ = `damp-prolongation`, is added to level $h$.

When the level being computed has converged its residual is zero, and so is the correction: the cycle changes the path to the steady state, not the steady state.

## What is specific to ARES

- The forcing term is built on the residual of the conservation equations (cell integrals, so those of the fine cells are summed), before the update maps it to the primitive or preconditioned variables. The coarse levels therefore go through the update of the run, `prim` or `prec`.
- The restricted state, the correction and its prolongation are in the primitive variables $(p, u, v, w, h)$ and the turbulence variables: the $(p, h)$ tables give the thermodynamic state with no inversion.
- On the coarse levels the reconstruction is first order, and the local step takes `cfl` and `vnn` times the fraction of `cfl-rise-threshold` that the level being computed has reached.
- The turbulence equations keep their restricted values on the coarse levels. With `cycle-turbulence = true` the equations of a one- or two-equation model are solved there too, from `cycle-turbulence-start` iterations after `cycle-start`, and a fine cell takes the correction of its turbulence variables halved until they stay positive.
- A coarse-level stage, or the correction of a fine cell, whose state is not physical (not finite, pressure not positive, outside the fluid tables) is halved, down to $2^{-10}$, then dropped, instead of stopping the run. The end of the run prints how many were.
- The iteration count, the residual and the outputs are those of the level being computed, whose iteration time includes the cycle.

The cycle serves steady runs. The set-up stops with `time-accurate = true`, with `levels = 1`, with `pre-iter + post-iter` below 1, and with `cycle-turbulence = true` and SSG/LRR.

The keys are in the [User Guide](../../../../user-guide/advanced/multigrid.md#fas-cycle); the gain on a real-fluid case is in the [V&V](../../../../vv/htd.md#multigrid-cycle).

## References

1. A. Jameson, "Solution of the Euler equations for two-dimensional transonic flow by a multigrid method," *Appl. Math. Comput.* 13 (1983).
