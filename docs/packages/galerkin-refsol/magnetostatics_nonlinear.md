# refsol.magnetostatics_nonlinear — closed-form nonlinear B-H magnetostatics

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/magnetostatics_nonlinear.md)

[galerkin-refsol overview](overview.md) · [refsol.magnetostatics](magnetostatics.md)

References for 2D magnetostatics with a single-valued, isotropic nonlinear B-H curve, in geometries where
Ampère's law fixes H independently of the material, so B, A, the energy, the coenergy and the flux linkage
have closed forms. Derived without the galerkin solver they grade.

## The Froehlich curve

`B = mu0 H + H/(alpha + beta |H|)` with `alpha = 1/(mu0 (mu_i - 1))` and `beta = 1/B_s`
(`initial_relative_permeability` mu_i > 1, `saturation_flux_density` B_s > 0). The initial slope is
`mu0 mu_i`; the slope tends to mu0 and `B - mu0 H` tends to B_s. With `x = beta |H|/alpha`:

- `H(B)`: the root `H >= 0` of `mu0 beta H^2 + (mu0 alpha + 1 - beta B) H - alpha B = 0`, taken in its
  cancellation-free form.
- Coenergy density `w'(H) = integral_0^H B dH = mu0 H^2/2 + (alpha/beta^2)(x - ln(1+x))`.
- Energy density `w(B) = integral_0^B H dB = B H - w'(H)`.
- `integral_0^H w' dH = mu0 H^3/6 + (alpha^2/beta^3)(x^2/2 - (1+x) ln(1+x) + x)`.
- `integral_0^H t B(t) dt = mu0 H^3/3 + (alpha^2/beta^3)(x^2/2 - x + ln(1+x))`.

For `x < 0.1` the brackets are summed as their power series, so `B_s -> infinity` (linear `mu_i`) and
`mu_i -> 1` (vacuum) are reached without cancellation. `froehlich_curve` returns H, w, w' and the secant and
differential relative permeabilities at given B.

## Cases

| functions | case | H from Ampère | closed forms |
|---|---|---|---|
| `slab_fields`, `slab_integrals` | N1 layers `position = (p0, p1, p2)`: linear p0..p1, Froehlich p1..p2, uniform `J_z`, `A(p0) = 0`, natural elsewhere | `H_y = -J (p2 - x)` | `A(x) = sign(J)[w'(U) - w'(u)]/|J|` per layer (`u = |J|(p2 - x)`), since `A' = sign(J) F(u)` and `du = -|J| dx`; W', integral B.H and Lambda from the integrals above |
| `coax_fields`, `coax_integrals` | N2 inner conductor `r < a` (linear) with uniform J, Froehlich ring `a < r < b`, `A(b) = 0` | `H_phi = I/(2 pi r)` | with `u = |I|/(2 pi r)`: `A = (I/2 pi)[(mu0 + 1/alpha) ln(b/r) - (ln(1+x_r) - ln(1+x_b))/alpha]`; ring integral B.H `= |I| A(a)`; ring W' `= (I^2/2 pi)[((mu0 + 1/alpha)/2) ln(b/a) + (g(x_b) - g(x_a) - (ln(1+x_a) - ln(1+x_b))/2)/alpha]`, `g = (x - ln(1+x))/(2x^2)`; Lambda = core-average A `= A(a) + mu_c I/(8 pi)` |
| `solenoid_fields`, `solenoid_integrals` | N3 long thick-wound solenoid (winding a..b, uniform J_phi) with a Froehlich core | `H_core = J (b - a)` | `B_core = F(H_core)`; winding as the linear X2; W, W' per section of height `length`; one-turn `Lambda = Phi_core + (2 pi mu0 J/d) M` |

The `*_integrals` functions return energy W, coenergy W' (`W + W' = integral B.H`) and flux linkage
`Lambda = (1/I) integral J A`: planar per metre of depth (J/m, Wb/m; Lambda is the conductor-average `A_z`),
axisymmetric for the stated region (J, Wb; `I = J (b - a) height`). `dW'/dI = Lambda`.

## Self-checks

`tests/refsol/test_magnetostatics_nonlinear.py`:
- **Curve:** H(B) inverts the curve written out separately in the test; w and w' equal `scipy.integrate` quadrature (1e-10);
  `w + w' = BH`; secant and differential permeabilities; initial and asymptotic slopes, `B - mu0 H -> B_s`; odd symmetry;
  the series and closed branches meet at x = 0.1.
- **Fields:** the PDE (`B = curl A` by fourth-order differences), the boundary conditions, and continuity of A and
  tangential H at interfaces.
- **Integrals:** W, W', integral B.H and Lambda by quadrature (1e-9 to 1e-10) at low and deep saturation (N1 at
  `0.5 B_s` and `2 B_s`; N2 and N3 from near-linear to beyond `2 B_s`); `dW'/dI = Lambda` by central differences with
  `h = 1e-4 I` (1e-6).
- **Linear limits:** `mu_i -> 1` and `B_s -> infinity` agree with `refsol.magnetostatics` P3, P1 and X2 (1e-6).
- **Refusals.**

## Limits

Single-valued, isotropic, no hysteresis, magnets or temperature dependence. Only geometries where Ampère fixes H;
a tabulated B-H curve is not provided (the closed forms need the Froehlich integrals).
