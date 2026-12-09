# Energy Coupling

`k-energy-coupling` in `[ARES-Turbulence]`, for SST, Wilcox 2006 and SSG/LRR. Read at set-up only.

The compressible RANS equations [1] carry the turbulent kinetic energy in two places:

- the total energy, $E = e + \tfrac12 u_iu_i + k$;
- the Boussinesq stress, $\tau_{ij} = 2\mu_t\bigl(S_{ij} - \tfrac13\nabla\!\cdot\!\mathbf u\,\delta_{ij}\bigr) - \tfrac23\rho k\,\delta_{ij}$.

By default ARES drops both, as the TMR "m" and "e" variants do: its energy is that of the mean flow, $E_m = e + \tfrac12 u_iu_i$, and $-\tfrac23\rho k$ is not in the stress.

With `k-energy-coupling = true` ARES keeps both:

- the stress of the momentum and energy equations includes $-\tfrac23\rho k\,\delta_{ij}$, so it also enters the work term $\nabla\!\cdot\!(\boldsymbol\tau\cdot\mathbf u)$;
- the mean-flow energy gives up what the turbulence receives:

$$
\frac{\partial(\rho E_m)}{\partial t} + \dots = \dots - \bigl(P_k - \beta^\ast\rho\,\omega\,k\bigr).
$$

The sink is the source of the $k$ equation, so $E_m + k$ is conserved. This is the total-energy form of TMR [1] and Wilcox [2], written for $E_m$: subtracting the $k$ equation from the equation of $E = E_m + k$ leaves exactly this sink, and the diffusion of $k$ cancels between the two. The thermodynamic state follows from the mean-flow energy in either case: $k$ is not part of the internal energy.

For SSG/LRR the stress is the whole $-\rho R_{ij}$ in any case, and the sink is half the trace of the sources of the normal stresses, $\tfrac12(S_{11} + S_{22} + S_{33}) = P_k - \rho\varepsilon$ (the pressure–strain term has no trace), as MOSE does.

In steady runs with `point-implicit`, the factor treats the energy and the $k$ equation as one system, so the converged solution does not depend on the time step ([Source-Term Advance](source-term-advance.md#energy-coupling)).

TMR notes that the $k$ terms are sometimes dropped "for non-supersonic speed flows". They matter where $k$ is not small against the kinetic energy of the mean flow.

## References

1. NASA Langley Turbulence Modeling Resource, "Implementing turbulence models into the compressible RANS equations," <https://tmbwg.github.io/turbmodels/implementrans.html>.
2. D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006.
