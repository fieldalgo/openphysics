# refsol.acoustics — closed-form time-harmonic linear acoustics

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/acoustics.md)

[galerkin-refsol overview](overview.md)

References for grading time-harmonic acoustic solvers and for diagnosing their errors. The cases are:

- the modes of a rigid box;
- a tube with a velocity source at one end and an impedance at the other;
- a pulsating sphere, in free space and inside a truncated spherical shell;
- the dispersion of P1 and P2 elements on a uniform 1D mesh.

They were derived independently of the solver.

**Convention.** Time factor exp(−iωt), so `grad p = i omega rho v` and, on a boundary, `dp/dn = i omega rho v_n`.
`k = omega/c` with `omega = 2 pi frequency`. The fluid is lossless: `speed_of_sound` c and `mass_density` rho are
real and positive. `acoustic_pressure` and `particle_velocity` are complex amplitudes.

**Source.** `outward_normal_velocity` is the normal velocity of the vibrating boundary, positive along the outward
normal of the fluid domain (the registry's sign: positive leaves the fluid). The formulas below use
`v0 = −outward_normal_velocity`, the velocity into the fluid: +x at the driven end x = 0 of the tube, +r on the
sphere r = a. A sphere that expands therefore has a negative `outward_normal_velocity`.

**Impedance.** `specific_acoustic_impedance` Z = p/v_n on the far boundary, with n pointing out of the fluid (+x at
x = L, +r at r = b). It is complex with Re Z ≥ 0 (passive). The returned `specific_acoustic_impedance` at the source
follows the same registry form, p/`outward_normal_velocity` = −p/v0. The usual input impedance of the tube and
radiation impedance of the sphere, p/v0 with real part ≥ 0, are its negative.

## Functions

The first argument is `points`; every other argument is keyword-only and SI.

| function | case | result |
|---|---|---|
| `rigid_box_modes` | box `length = (Lx, Ly, Lz)`, rigid walls; every mode up to `frequency_limit` | `RigidBoxModes`: `resonant_frequency` (ascending), `mode_index` (l, m, n) |
| `tube` | 0 ≤ x ≤ `length`; v0 at x = 0, Z at x = L; points are x | `TubeFields`: `acoustic_pressure`, `particle_velocity` (along x), `reflection_coefficient` at x = L, `specific_acoustic_impedance` p/`outward_normal_velocity` at x = 0 (minus the input impedance) |
| `pulsating_sphere` | `radius` a in free space; points (N, 3) with r ≥ a | `SphereFields`: `acoustic_pressure`, `particle_velocity` (N, 3), `specific_acoustic_impedance` p/`outward_normal_velocity` at r = a (minus the radiation impedance) |
| `spherical_shell` | `radius = (a, b)`, v0 on r = a, Z on r = b | `SphereFields`, with p/`outward_normal_velocity` at r = a |
| `discrete_dispersion` | `element_order` 1 or 2, `element_size` h, `frequency`, `speed_of_sound`, `length` L | `DiscreteDispersion`: `acoustic_wavenumber` k, `discrete_wavenumber` k_h, `relative_phase_error` (k_h − k)/k, `accumulated_phase_error` abs(k_h − k) L |
| `leading_phase_error` | the same arguments | `DiscreteDispersion` with the leading-term prediction (k_h is NaN) |

## Solutions

- **Rigid box.** `p = cos(l pi x/Lx) cos(m pi y/Ly) cos(n pi z/Lz)`, with
  `f = (c/2) sqrt((l/Lx)^2 + (m/Ly)^2 + (n/Lz)^2)`.
  - The constant mode (0, 0, 0) is included.
  - Modes are sorted by frequency, then by (l, m, n). A degenerate frequency appears once per index triple.
  - More than 100000 modes are refused.
- **Tube.** `p = A e^(ikx) + B e^(−ikx)` and `v_x = (A e^(ikx) − B e^(−ikx))/(rho c)`.
  - Reflection coefficient: `R = (Z − rho c)/(Z + rho c)`.
  - Amplitude: `A = rho c v0/(1 − R e^(2ikL))`.
  - Input impedance: `rho c (Z − i rho c tan kL)/(rho c − i Z tan kL)`.
  - A tube driven at one of its own resonances is refused.
- **Pulsating sphere.** `p = A e^(ikr)/r`, with `A = i omega rho a^2 v0 e^(−ika)/(ika − 1)`.
  - Radiation impedance: `rho c ika/(ika − 1)`.
- **Spherical shell.** `p = (A e^(ikr) + B e^(−ikr))/r`, with A and B from the two boundary conditions (a 2 × 2
  system).
  - Z = rho c is the plane-wave truncation. It differs from the free field; the difference from
    `pulsating_sphere` is the truncation error.
  - With Z equal to the free-field impedance at r = b, `rho c ikb/(ikb − 1)`, B = 0 and the free field is
    recovered.
- **Dispersion.** Bloch analysis of `K − k^2 M` on a uniform mesh, with consistent mass and the interior node of P2
  condensed. With x = kh:
  - P1: `cos(k_h h) = (1 − x^2/3)/(1 + x^2/6)`.
  - P2: `cos(k_h h) = (1200 − 520 x^2 + 15 x^4)/(1200 + 80 x^2 + 5 x^4)`.
  - Only the first Bloch band is covered: x < 2√3 for P1 and x < √10 for P2. Larger x is refused.
  - The phase error is evaluated without cancellation.
- **Leading term.** `(k_h − k)/k ≈ −C_p (kh)^(2p)`, with `C_p = (1/2) [p!/(2p)!]^2/(2p + 1)`: C_1 = 1/24 and
  C_2 = 1/1440 (Ainsworth 2004).
  - The phase drift over a length L is `C_p kL (kh)^(2p)`. It has the form of the Ihlenburg–Babuška pollution
    term, but it is an estimate, not a bound with constants.
  - It is a report-only prediction, not a pass/fail criterion for a solver.

## Self-checks

`tests/refsol/test_acoustics.py`. The bounds were fixed before the results.

- **Governing equations.** The test writes every field again in mpmath (50 digits), solves its constants again from
  the boundary conditions, and differences it with fourth-order central stencils (h = 1e-5 of the length scale).
  - The sphere is differenced with the Cartesian 3D Laplacian.
  - The Helmholtz residual and the momentum balance are at most 1e-12 of the largest term. Measured: at most
    1.4e-15.
  - refsol's double values match the mpmath fields within 1e-13.
- **Boundary conditions.** Within 1e-13.
- **Independent recomputations,** within 1e-13:
  - box frequencies against a separate brute-force enumeration, including count and multiplicity;
  - the Rayleigh quotient of each mode equals k^2;
  - the reflection coefficient and input impedance taken from the fields;
  - intensity conserved along the lossless tube, and |R| ≤ 1;
  - the shell with the free-field impedance reproducing the free field.
- **Dispersion.**
  - The discrete wavenumber and phase error against the Bloch eigenvalue of the assembled 3-node cell (mpmath),
    within 1e-13.
  - The leading-term ratio within 1e-3 of 1 at kh = 1e-2, shrinking by a factor 3.5–4.5 when kh halves.
    Measured: ratio − 1 = 1.1e-5 (P1) and 5.2e-6 (P2), factor 4.0.
- **Refusals:**
  - non-positive speed of sound, density, frequency, lengths, radii or element size;
  - inner radius not below outer radius;
  - an active impedance (Re Z < 0);
  - points outside the domain;
  - a driven resonance;
  - an unknown element order, or kh beyond the first Bloch band;
  - too many box modes;
  - non-finite numbers, booleans and text.

## Limits

Linear, lossless, without mean flow. Not covered: viscous and thermal losses, nonlinearity and PML.

The dispersion is the 1D, uniform-mesh result. On 3D tetrahedral meshes the phase error depends on direction and on
the mesh, so it is not covered here. Diagnosing a 3D solver from these predictions will later need a table that
compares the 1D prediction with the measured 3D error.
