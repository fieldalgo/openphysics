# refsol.magnetostatics — closed-form 2D magnetostatics

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/magnetostatics.md)

[galerkin-refsol overview](overview.md)

Closed-form references for linear 2D magnetostatics, derived without the galerkin solver they
grade. Planar problems solve `-div((1/mu) grad A_z) = J_z` per metre of depth with
`B = (dA/dy, -dA/dx)`; axisymmetric problems solve `curl((1/mu) curl(A_phi e_phi)) = J_phi e_phi`
over the full revolution with `B = (-dA/dz, (1/r) d(r A)/dr)` and `A_phi(0, z) = 0`. `mu = mu_0 mu_r`
uses `scipy.constants.mu_0`; `relative_permeability` is real and > 0 (a complex value raises
`ValueError`). Inputs are SI under registry names, keyword-only after `points` ((x, y) planar,
(r, z) axisymmetric); a `str` raises `TypeError`. Each `*_fields` function returns a
`MagnetostaticFields` with `magnetic_vector_potential` (Wb/m), `magnetic_flux_density` (T) and
`magnetic_field` (A/m) as (x, y) or (r, z) pairs, `current_density` (A/m^2) and
`relative_permeability`. Energies are J/m of depth (planar) and J over the stated region (axisymmetric).

## Cases

| ID | functions | definition |
|---|---|---|
| P1 | `coax_fields`, `coax_inductance_per_depth`, `coax_energy_per_depth` | coax radii (a, b), uniform `J = I/(pi a^2)` in `r < a`, `A = 0` at `r = b`, `relative_permeability = (core, dielectric)` |
| P2 | `thick_coax_fields`, `thick_coax_inductance_per_depth`, `thick_coax_energy_per_depth` | radii (a, b, c), `+I` in `r < a`, `-I` uniform in `b < r < c`, natural boundary at `r = c`, gauge `A(c) = 0` |
| P3 | `layered_slab_fields`, `layered_slab_energy_per_depth` | layers `x_0 < ... < x_n` with one `mu_r` each and uniform `J_z` (one or per layer), `A = 0` at `x_0`, natural elsewhere; energy for a slab of height `length` |
| P4 | `sine_fields`, `sine_energy_per_depth` | unit square, `A = sin(pi x) sin(pi y)`, `A = 0` on the boundary |
| X1 | `uniform_patch_fields`, `uniform_patch_energy` | `A_phi = B0 r / 2`, `B = (0, B0)`, `J = 0`; energy in `r <= R`, `length = (R, Z)` |
| X2 | `solenoid_fields`, `solenoid_energy`, `solenoid_inductance` | infinitely long solenoid, winding radii (a, b) with uniform `J_phi`, core `r < a` of `mu_r`, vacuum elsewhere; energy and one-turn inductance of a section of height `length` |
| X3 | `axisymmetric_sine_fields`, `axisymmetric_sine_energy` | `[0, 1] x [0, 1]` m, `A_phi = r (1 - r) sin(pi z)`, `A = 0` on the boundary and axis |

## Derivations

- **P1.** Ampère on circles: `H_phi = I r/(2 pi a^2)` for `r < a`, `I/(2 pi r)` for `a < r < b`.
  `B_phi = -dA/dr` with `A(b) = 0` gives `A = mu_d I/(2 pi) ln(b/r)` in the dielectric and
  `A = mu_d I/(2 pi) ln(b/a) + mu_c I/(4 pi)(1 - r^2/a^2)` in the core. Then
  `W' = 1/2 integral(A J) = I^2/2 * mu0/(2 pi) [mu_c/4 + mu_d ln(b/a)]`, the pre-registered `L'`.
- **P2.** The outer conductor carries `-I (r^2 - b^2)/(c^2 - b^2)` inside radius r, so
  `H_phi = I (c^2 - r^2)/(2 pi r (c^2 - b^2))` there and 0 at `r = c` (the natural boundary holds because
  the net current is zero). Integrating `-mu H_phi` inwards from the gauge `A(c) = 0` gives
  `A = mu I/(2 pi (c^2-b^2)) [c^2 ln(c/r) - (c^2-r^2)/2]` in `b < r < c`, then the P1 forms shifted by
  `A(b)`. The module returns the pre-registered `L'` formula; the tests rederive it from the field energy.
- **P3.** The field is 1D: `H_y' = J`, `H_y(x_n) = 0` (natural), so `H_y = -integral_x^{x_n} J ds`
  (`|H_y| = J (x_n - x)` for uniform J, the pre-registered `H = J(2 - x)` in mm with its sign written out),
  `A' = -mu H_y`, `A(x_0) = 0`: piecewise quadratic, `A` and `H_y` continuous at interfaces. The energy
  per layer is `mu_i/2 integral H_y^2 dx` with `H_y` linear.
- **P4.** `J = -(1/mu) Laplacian A = 2 pi^2 A / mu`, `W' = pi^2/(4 mu)`.
- **X1.** `(1/r) d(r B0 r/2)/dr = B0`; the operator of `A = B0 r/2` is `A'' + A'/r - A/r^2 = 0`, so `J = 0`.
  `W = B0^2/(2 mu) pi R^2 Z`. This field is driven by boundary values, so `W != 1/2 integral(A J) = 0`.
- **X2.** Ampère on a rectangle with one side outside: `H_z(r) = integral_r^b J ds` (0 outside, uniform in the core),
  so `B_z = mu_r mu0 J (b-a)`, `mu0 J (b - r)`, 0. `r A = integral_0^r B_z s ds` (`A = 0` on the axis).
  `W/height = pi a^2 mu_r mu0 J^2 d^2/2 + pi mu0 J^2 (b d^3/3 - d^4/4)` with `d = b - a`; with
  `I = J d height`, `L = 2W/I^2 = pi mu0/height [mu_r a^2 + 2(b d/3 - d^2/4)]`.
- **X3.** With `f = r(1-r)`, `f'' + f'/r - f/r^2 = -3`, so `J_phi = (3 + pi^2 r(1-r)) sin(pi z)/mu`;
  `B = (-pi r(1-r) cos(pi z), (2 - 3r) sin(pi z))`; `W = pi/(2 mu) (1/4 + pi^2/60)`, equal to `1/2 integral(A J)`.

## Self-checks

`tests/refsol/test_magnetostatics.py`: the PDE and `B = curl A` by fourth-order central differences of
the returned `A`; `A` and tangential `H` continuous across every material interface; each case's boundary
conditions; the stored energy by independent `scipy.integrate` quadrature of `B.H/2` and of `1/2 A J`
(equal except X1, whose field is boundary-driven); the P1 and P2 inductances and the X2 one-turn
inductance rederived as `2W/I^2`; the pre-registered P3 and X2 field formulas; refusals of text,
non-positive or complex `mu_r`, bad radii and points outside a domain.

## Limits

Linear, real, piecewise-constant `mu_r`; no nonlinear B-H, magnets, eddy currents or complex permeability.
P4 and X3 are fixed to the unit domain. P2's potential is defined up to the gauge `A(c) = 0`; compare
energies, `B` or potential differences with a solver that fixes another gauge.
