# Study S03: Curved Embeddings, Minimal Meeks Strips, and Calugareanu-White Linking

## Question and Hypothesis

We quantify intrinsic vs extrinsic metric departure on 3D curved Mobius bands (`TwistedBand`, `CurvedMobius`, Wunderlich rectifying developables, and Meeks minimal Mobius embeddings) and verify Gauss-Bonnet, Cartan structure equations, Bonnet conjugate isometry, and the topological Calugareanu-White relation $Lk = Tw + Wr$.

## Methodology

1. Compute Gauss curvature $K$, mean curvature $H$, Willmore energy $\int H^2\, dA$, and boundary geodesic curvature $\kappa_g$ in [extrinsic_flows.rs](../../crates/crosscap-geometry/src/extrinsic_flows.rs) and [developable_unfold.rs](../../crates/crosscap-geometry/src/developable_unfold.rs).
2. Test Cartan torsion-free connection equations and Jacobi geodesic ray deviation across curved bands in [spin_connection.rs](../../crates/crosscap-geometry/src/spin_connection.rs) and [ray_caustics.rs](../../crates/crosscap-geometry/src/ray_caustics.rs).
3. Measure closed Gauss linking numbers across $k \in \{0, 1, 2, 3, 5\}$ half-twist strips in [mobius_knot_invariants.rs](../../crates/crosscap-geometry/src/mobius_knot_invariants.rs).

## Findings

- **Curved Metric Departure vs Flat Spectrum**: Ruled 3D `TwistedBand` embeddings incur negative Gauss curvature $K < 0$ and quadratic area excess scaling as $O((W/R)^2)$, modifying pullback Laplace-Beltrami eigenvalues relative to the intrinsic flat quotient unless radius $R \to \infty$ (`curved_shell_stiffness.rs`, `elastic_membrane.rs`).
- **Meeks Minimal Mobius & Bonnet Family**: Explicit harmonic Weierstrass construction in [minimal_mobius.rs](../../crates/crosscap-geometry/src/minimal_mobius.rs) achieves vanishing mean curvature $H = 0$ and exact antipodal identification $X(-1/\bar{z}) = X(z)$, while the catenoid-helicoid Bonnet family preserves $g_{\alpha\beta}$ isometrically across $\theta \in [0, \pi]$.
- **Calugareanu-White Linking**: Double-period single boundaries of $k$-half-twist odd Mobius strips yield integer signed linking $Lk = -k = Tw + Wr$ (matching left-handed coordinate sign to $< 0.02$ quadrature error), while even-twist annuli close in $1L$ with $Lk = -k/2$.
