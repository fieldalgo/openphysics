# refsol.axisymmetric_tm0 — closed-form axisymmetric TM0 references

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/axisymmetric_tm0.md)

[galerkin-refsol overview](overview.md)

Closed-form and semi-analytical references for frequency-domain fields with `H_phi`, `E_r`, `E_z`
and no `phi` dependence: coaxial TEM lines, a coaxial step, a radial parallel-plate line and spherical
TM multipoles. Derived independently of the galerkin solver they grade.

**Convention.** Public complex values follow `exp(-i omega t)` and are written directly in it (nothing
is converted): `curl E = i omega mu H`, `curl H = -i omega eps E`, a forward wave is `exp(i gamma z)`
with `gamma = omega sqrt(mu eps)` and `Im gamma >= 0` in a passive medium (`Im eps_r >= 0`,
`Im mu_r >= 0`; a loss tangent enters as `eps_r (1 + i tan d)`). An inductor's impedance is
`-i omega L`, a capacitor's admittance `-i omega C`. Inputs are SI under registry names; `terms`, `l`
and `kind` are structural; a `str` raises `TypeError`.

## Functions

| function | case | result |
|---|---|---|
| `coax_cascade` | T1 coax line, T2 sections in series (radii `position = (a, b)`, one `length` and medium per section) | `CoaxCascade`: `scattering_parameter` (2 x 2), per-section `characteristic_impedance` and `propagation_constant`, `reference_impedance` |
| `tm0_cutoff_wavenumbers` | TM0n cutoffs of a coax | roots of `J0(x a) Y0(x b) - Y0(x a) J0(x b)` (rad/m) |
| `coax_step` | T3 step of the outer radius `b1 -> b2` at fixed a, PEC step face | `CoaxStep`: TEM `scattering_parameter` on each side's Z0, by TM0n mode matching with `terms` modes; optional port planes `length = (L1, L2)` |
| `coax_step_capacitance` | T3 static limit | shunt capacitance (F) by a separate Laplace mode matching |
| `radial_line` | T4 plates `thickness` d apart, `position = (r1, R)`, `kind` "matched" or "short" | `RadialLine`: `input_impedance`, `wave_impedance` (the port mode impedance), S11 |
| `radial_outgoing_fields` | T4 outgoing radial wave | `E_z = H0^(1)(kr)`, `H_phi = -(i/eta) H1^(1)(kr)` |
| `tm_multipole_fields`, `tm_multipole_radiated_power`, `tm_multipole_wave_impedance` | T6 TM_l0 multipole, half space over a PEC plane for odd l | fields at (r, z), power (full or half), spherical DtN |

## Derivations

- **TEM line.** `V(z) = V+ exp(i gamma z) + V- exp(-i gamma z)`, `I = (V+ e^{i gamma z} - V- e^{-i gamma z})/Z0`,
  `Z0 = sqrt(mu/eps) ln(b/a)/(2 pi)`. Eliminating `V+-` between the two ends gives the ABCD matrix
  `[[cos t, -i Z0 sin t], [-i sin t/Z0, cos t]]`, `t = gamma L`. Sections multiply. S uses pseudo-waves
  `V +- Z_ref I` on each end section's Z0 (or a real reference): a matched section has `S11 = 0` and
  `S21 = exp(i gamma L)`. At low frequency a shorted section is `-i omega mu ln(b/a)/(2 pi) L` and an open one
  `-i omega 2 pi eps/ln(b/a) L`.
- **TM0n modes.** `E_z ~ R_n(r) = J0(kc r) Y0(kc a) - Y0(kc r) J0(kc a)`, zero on both conductors when `kc`
  is a root of the cross product. The transverse profile is `E_r, H_phi ~ C1(kc r) = J1(kc r) Y0(kc a) - Y1(kc r) J0(kc a)`
  (TEM: `1/r`); the profiles are orthogonal with weight r. `beta_n = sqrt(k^2 - kc^2)`, evanescent with
  `beta = i |..|`, wave admittance `omega eps / beta`.
- **Step.** At the step plane, `E_r` is continuous on the aperture `a < r < b_narrow` and zero on the step face;
  `H_phi` is continuous on the aperture. Projecting the E condition on the wide side's profiles over its whole
  cross-section and the H condition on the narrow side's profiles over the aperture gives
  `(D + M) r = (D - M) e0` with `D = diag(N1 Y1)`, `M = P^T diag(Y2/N2) P`. The overlaps P and norms N are
  closed (Lommel) forms, e.g. `integral_a^b1 r C1(alpha r) D1(beta r) dr = b1 beta C1(alpha b1) D0(beta b1)/(alpha^2 - beta^2)`.
  The wide side keeps `ceil(terms (b_wide - a)/(b_narrow - a))` modes (the edge-condition ratio). The TEM entries,
  power-normalized by `sqrt(Y N)`, form S. With TEM only it reduces to `(Z2 - Z1)/(Z2 + Z1)`.
- **Static step capacitance.** Each side's potential is its TEM potential `ln(b/r)/ln(b/a)` plus
  `sum c_n R_n(r) exp(-kc_n |z|)`; the potential matches on the wide side's cross-section (zero on the step face),
  its z-derivative on the aperture. The integrals use `(r R')' = -kc^2 r R`. C is the excess charge on the inner
  conductor, `-2 pi a eps sum c_n R_n'(a)/kc_n`. This is a different basis and formulation from the dynamic
  matching; both meet in the low-frequency limit.
- **Radial line.** From `curl E = i omega mu H`, `H_phi = (i/(omega mu)) dE_z/dr`; the outgoing wave
  `E_z = H0^(1)(kr)` gives `H_phi = -(i/eta) H1^(1)(kr)` and the exact DtN `E_z/H_phi = i eta H0^(1)(kr)/H1^(1)(kr)`.
  With `V = -E_z d`, `I = 2 pi r H_phi` (outward power `1/2 Re(V I*)`), the matched input impedance is
  `-i eta d H0^(1)(kr1)/(2 pi r1 H1^(1)(kr1))`; a PEC short at R uses `J0(kr)Y0(kR) - Y0(kr)J0(kR)` and becomes
  `-i omega mu d ln(R/r1)/(2 pi)` at low frequency.
- **Multipoles.** `H_phi = h_l^(1)(k rho) P_l^1(cos theta)` (Condon-Shortley). With `(1/sin) d/dtheta (sin P_l^1) = -l(l+1) P_l`,
  `E_rho = -(i/(omega eps)) l(l+1) P_l h_l/rho` and `E_theta = -(i/(omega eps rho)) (h_l + k rho h_l') P_l^1`.
  `P_l(0) = 0` for odd l, so `E_rho = 0` on z = 0. Radiated power `pi eta/k^2 * 2 l(l+1)/(2l+1)` (half in a half space);
  DtN `E_theta/H_phi = -(i/(omega eps rho))(1 + k rho h_l'/h_l)`.

## Self-checks

`tests/refsol/test_axisymmetric_tm0.py`:
- **T1:** S21 equals `exp(i gamma L)` for vacuum, lossy dielectric and `mu_r = 2`, and the low-frequency L and C hold.
- **T2:** the cascade matches an independent Fabry-Perot form, and reciprocity and unitarity hold.
- **T3, modes:** the cutoffs are roots and none is skipped. The Lommel overlaps, norms and orthogonality match quadrature to 1e-10.
- **T3, step:** S is unitary and reciprocal (1e-12), swapping the ports transposes it, and a tiny step gives the TEM limit.
  S converges to `|dS| <= 1e-6` in the number of modes. The dynamic shunt C has an O(k^2) frequency dependence, and the
  static C converges to it from above (2e-5 at 800 modes).
- **T4:** the fields satisfy Maxwell's equations by finite differences, the DtN holds, and the outward power `2/(k eta)`
  per metre of height is independent of r. The short matches a separate Hankel construction, and the low-frequency
  inductance holds.
- **T6:** the fields satisfy both curl equations by finite differences, odd l has a PEC plane, and the power flux through
  spheres of any radius equals the closed form. The spherical DtN holds and tends to eta.
- **Refusals.**

## Limits

`coax_step` and the multipoles need lossless real material; `coax_cascade` and `radial_line` accept passive
complex media. Pseudo-wave S on a complex reference is not power-normalized. A shorted radial line reflects fully only on a real
reference. No phi-dependent modes, no discrete return vias.
