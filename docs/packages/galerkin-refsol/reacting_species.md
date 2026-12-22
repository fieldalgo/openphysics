# refsol.reacting_species — closed forms for diluted species with reactions

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/reacting_species.md)

[galerkin-refsol overview](overview.md)

Closed-form references for grading a transport-of-diluted-species solver with reactions. No engine imports.
Every input is a keyword-only SI number under a registry name. `first_order_rate_constant` is the rate
constant k of a first-order reaction, in 1/s, and its rate is k c per unit volume. The one-dimensional
references take `advection_velocity = (u, 0)`, along x.

## Functions

| function | result |
|---|---|
| `danckwerts_reactor(length, advection_velocity, diffusion_coefficient, first_order_rate_constant, reference_concentration)` | `DanckwertsReactor`: `concentration(points)`, `exit_ratio` c(L)/c_in, `peclet_number` uL/D, `damkohler_number` kL/u |
| `thiele_slab(thickness, diffusion_coefficient, first_order_rate_constant, prescribed_concentration)` | `ThieleSlab`: `concentration(points)`, `thiele_modulus` φ, `effectiveness_factor` tanh φ / φ |
| `thiele_cylinder(radius, diffusion_coefficient, first_order_rate_constant, prescribed_concentration)` | `ThieleCylinder`: `concentration(points)` on the disk cross-section, `effectiveness_factor` 2 I₁(φ) / (φ I₀(φ)) |
| `linear_network_slab(length, diffusion_coefficient=(D_i), first_order_rate_constant=(k_ij), prescribed_concentration=(c_i))` | `LinearNetworkSlab`: `concentration(points)`, one row per species |
| `fisher_kpp_front_speed(diffusion_coefficient, first_order_rate_constant, time)` | √(Dk) [2 − 3/(2kt) + 3√π/(2(kt)^{3/2})], in m/s |
| `fisher_kpp_front_position(diffusion_coefficient, first_order_rate_constant, time)` | √(D/k) [2kt − (3/2) ln(kt) − 3√π (kt)^{−1/2}], in m, up to a constant; `time` may be an array |
| `taylor_aris_dispersion(gap, diffusion_coefficient, advection_velocity=(U_mean, 0))` | D (1 + Pe²/210), with Pe = U_mean · gap / D |
| `rotating_gaussian(angular_velocity, diffusion_coefficient, length, position, reference_concentration)` | `RotatingGaussian`: `concentration(points, time=)` and `centre(time=)` |
| `outflow_layer(points, length, advection_velocity, diffusion_coefficient, prescribed_concentration=(c_0, c_L))` | the steady profile of u c′ = D c″ |

## Derivations and sources

- **Danckwerts reactor** (Danckwerts 1953; Levenspiel, *Chemical Reaction Engineering*, 3rd ed., ch. 13).
  - The equation is D c″ − u c′ − k c = 0, with u c_in = u c(0) − D c′(0) and c′(L) = 0.
  - Solution: c = a e^{m₁(x−L)} + b e^{m₂x}, with m₁,₂ = u(1 ± q)/(2D), q = √(1 + 4 Da/Pe), Pe = uL/D and
    Da = kL/u. Writing the growing term from x = L keeps a large Pe from overflowing.
  - Exit ratio: 4q e^{Pe/2} / ((1+q)² e^{qPe/2} − (1−q)² e^{−qPe/2}).
- **Thiele** (Thiele 1939; Aris 1975).
  - φ = thickness·√(k/D) for the slab and radius·√(k/D) for the cylinder.
  - Profiles: cosh(φx/L)/cosh φ in the slab, and I₀(φr/R)/I₀(φ) in the cylinder, each times the surface
    concentration.
- **Linear networks.**
  - Each D_i c_i″ = Σ_j (k_ij c_i − k_ji c_j), where k_ij converts species i into species j.
  - Solution: one cosh(√λ (L − x)) mode per positive eigenvalue λ of diag(1/D) K, plus a constant for a zero
    eigenvalue.
  - The closed form needs real, nonnegative eigenvalues and independent eigenvectors. A cycle such as
    A → B → C → A with equal rates (complex eigenvalues) and a defective matrix (A → B → C with
    k₁/D_A = k₂/D_B) are refused.
- **Fisher–KPP** (Fisher 1937; Kolmogorov, Petrovsky and Piskunov 1937; Bramson 1983; Ebert and van
  Saarloos 2000).
  - The pulled front of c_t = D c_xx + k c(1 − c/c_ref) moves at 2√(Dk). Bramson's correction is
    −(3/2)√(D/k)/t, and Ebert and van Saarloos give the next term, +(3√π/2)√(D/k)/(k^{1/2} t^{3/2}).
  - The position is the speed's time integral. A least-squares slope of it over the output times of a
    measured front is the reference for that front's measured speed.
  - The expansion is asymptotic, valid for k t ≫ 1.
- **Taylor–Aris** (Taylor 1953; Aris 1956; Wooding 1960). The cell problem of plane Poiseuille flow gives
  D_eff − D = U²h²/D ∫₀¹ F² dη, with F(η) = 3η² − 2η³ − η, and ∫₀¹ F² dη = 1/210 exactly.
- **Rotating Gaussian.**
  - c = c₀ s₀²/(s₀² + 2Dt) exp(−|x − X(t)|² / (2(s₀² + 2Dt))), with the centre X(t) rotated by ωt.
  - It is exact for c_t + u·∇c = D Δc with u = ω(−y, x).
- **Outflow layer.**
  - c = c₀ + (c_L − c₀)(e^{Pe x/L} − 1)/(e^{Pe} − 1).
  - It is evaluated as (e^{Pe(x/L−1)} − e^{−Pe}) / (1 − e^{−Pe}), which does not overflow.

## Large parameters

Every profile and factor is evaluated without overflow at large Pe, φ or √λ L:
- the Danckwerts exit ratio as 4q e^{(1−q)Pe/2} / ((1+q)² − (1−q)² e^{−qPe});
- the slab and network modes with their growing exponential factored out;
- the cylinder with the exponentially scaled Bessel functions `i0e` and `i1e`.

`first_order_rate_constant` may be 0 in `linear_network_slab`, where 0 means "no such reaction". The other
functions need it positive.

## Checks

`tests/refsol/test_reacting_species.py`:
- The Danckwerts, Thiele, network and outflow-layer profiles match SciPy's `solve_bvp` (tol 1e-10, on the
  dimensionless problems) to ≤ 1e-10. The effectiveness factors match `quad` of the `solve_bvp` profile.
- The cases include Pe = 200 and 400 and a three-species network.
- The cylinder uses `solve_bvp`'s singular-term form, which starts at r = 0.
- The rotating Gaussian's PDE residual simplifies to zero in SymPy, and its values match the SymPy formula
  near the moving centre to ≤ 1e-10 relative.
- Taylor–Aris's 1/210 is the exact integral of its cell problem.
- The Fisher–KPP speed is checked against its published three terms, and the position against the speed by
  differencing. Neither is compared with a numerical front.
- Strings for any quantity raise `TypeError`, and a velocity not along x is refused.
