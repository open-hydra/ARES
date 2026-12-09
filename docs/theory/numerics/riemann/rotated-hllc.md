# Rotated HLLC

Strong grid-aligned shocks can trigger the *carbuncle* instability with single-direction upwind solvers. The rotated solver of Nishikawa and Kitamura solves the Riemann problem in two local directions:

- one aligned with the velocity-difference vector, where it uses the diffusive **HLLE** flux to damp the instability;
- one orthogonal to it, where it uses the sharp **HLLC** flux.

Blending the two gives a flux that resists the carbuncle at shocks and stays accurate elsewhere: useful for blunt-body and hypersonic cases.

!!! warning "2-D meshes only"
    The second direction is built in the $x$–$y$ plane, and the $z$ flux is set to zero on faces with $n_z = 0$. The solver holds on plane and wedge meshes only; the set-up stops when `HLLC Rotated` is chosen on a 3-D mesh.

## References

1. H. Nishikawa, K. Kitamura, "Very simple, carbuncle-free, boundary-layer-resolving, rotated-hybrid Riemann solvers," *J. Comput. Phys.* 227 (2008).
