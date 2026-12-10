# refsol.permanent_magnet_3d — closed-form 3D permanent-magnet fields, forces and torques

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/permanent_magnet_3d.md)

[galerkin-refsol overview](overview.md)

References for grading 3D magnetostatic solvers with permanent magnets: uniformly magnetized spheres alone, in a
uniform applied field, in pairs, above an infinitely permeable plane and inside a spherical flux wall. They were
derived independently of any solver.

**Magnet model.** Inside a magnet `B = mu0 mu_rec H + B_r`, with the `remanent_flux_density` B_r uniform in any
direction and the `recoil_relative_permeability` mu_rec > 0. Outside, `B = mu0 H`. There are no currents, and
mu0 = `scipy.constants.mu_0`. A dipole m at c has the field `B = mu0 (3 (m.u) u - m)/(4 pi |x - c|^3)`, with
`u = (x - c)/|x - c|`.

## Functions

The first argument, where there is one, is `points` (N, 3). Every other argument is keyword-only and SI.

| function | case | result |
|---|---|---|
| `sphere` | `radius` a, `position` c, B_r, mu_rec; optional uniform applied `magnetic_flux_density` B0 | `SphereMagnet`: `magnetic_flux_density`, `magnetic_field`, `magnetic_moment` |
| `sphere_energy` | the isolated sphere (B0 = 0) | the energy W (J) |
| `sphere_in_flux_wall` | `radius = (a, R)`: the magnet centred in a spherical wall with B.n = 0 at r = R | `FluxWallSphere`: B, H (points with \|x − c\| ≤ R), `magnetic_energy` |
| `two_spheres` | `radius`, `position` (2, 3), `remanent_flux_density` (2, 3); mu_rec = 1; optional `moment_origin` | `TwoSpheres`: `force` and `moment` on each sphere, `magnetic_moment` |
| `two_spheres_fields` | the same magnets | `MagnetFields`: superposed B and H everywhere |
| `sphere_above_iron` | a sphere with mu_rec = 1 at height `position[2]` > a above the mu = ∞ half-space z < 0 | `SphereAboveIron`: B and H for z ≥ 0, `force`, `moment` about the centre, `magnetic_moment` |
| `sphere_in_uniform_field` | a sphere in a uniform B0 | `UniformFieldTorque`: `force` (zero), `moment`, `magnetic_moment` |
| `cuboid` | an axis-aligned block: `box_size` (full edges a, b, c), `position` (centre), B_r; mu_rec = 1 | `CuboidMagnet`: `magnetic_flux_density`, `magnetic_field`, `magnetic_moment` (M V) |
| `two_cuboids` | two blocks: `box_size`, `position`, `remanent_flux_density` (2, 3); mu_rec = 1 | `TwoCuboids`: `force` on each block, `torque` on each block about its centre, `magnetic_moment` |
| `two_cuboids_fields` | the same blocks | `MagnetFields`: superposed B and H |
| `cylinder` | a cylinder on the z axis: `radius`, `length` (full length), `position` (centre), B_r along z; mu_rec = 1 | `CylinderMagnet`: `magnetic_flux_density`, `magnetic_field`, `magnetic_moment` (M V) |

## Solutions

- **Sphere in a uniform field.**
  - Inside: `H_in = (3 H0 − B_r/mu0)/(mu_rec + 2)`, uniform, with H0 = B0/mu0; `B_in = mu0 mu_rec H_in + B_r`.
  - Outside: B0 plus the dipole field of `m = 4 pi a^3 (H0 − H_in)`.
  - With B0 = 0, `m = 4 pi a^3 B_r/(mu0 (2 + mu_rec))`.
  - The Coulomb-gauge potential is `B_in × (x − c)/2` inside and `B0 × (x − c)/2 + mu0 m × (x − c)/(4 pi |x − c|^3)`
    outside. It is continuous at r = a and has zero divergence. It is package-private (`_vector_potential`): the
    registry's `magnetic_vector_potential` is the planar scalar A_z, so the 3D vector has no registry name yet.
- **Energy.** `W = 1/2 ∫ nu |B − B_r|^2 dV` over all space:
  `W = 1/2 mu0 mu_rec |H_in|^2 (4 pi a^3/3) + mu0 |m|^2/(12 pi a^3)`.
  The co-energy `∫ (∫_0^H B dH') dV` of an isolated magnet is −W, because ∫ B·H dV = 0 without currents. The
  registry's `magnetic_coenergy` is non-negative, so the co-energy is package-private.
- **Flux wall.** Between a and R the scalar potential is `phi = (C r + D/r^2) cos(theta)`, with theta measured from
  B_r:
  - `C = 2 D/R^3` and `D = |B_r|/(mu0 (2/a^3 − 2/R^3 + mu_rec (2/R^3 + 1/a^3)))`;
  - `H_in = −D (2/R^3 + 1/a^3)` along B_r;
  - `W = 1/2 mu0 mu_rec H_in^2 (4 pi a^3/3) + (2 pi mu0/3)(C^2 (R^3 − a^3) + 2 D^2 (1/a^3 − 1/R^3))`.

  As R → ∞ this becomes the free sphere. For a box with flux walls, the difference between the free sphere and this
  case at R = the box's equal-volume radius estimates the size of the wall effect. That is an estimate, not an
  exact result.
- **Two spheres (mu_rec = 1).** Each sphere's field outside it is exactly its dipole field, and that field is harmonic
  inside the other sphere. By the mean-value property, the force and torque on sphere 2 are exactly
  `F2 = grad(m2.B1)(c2)` and `tau2 = m2 × B1(c2)` about c2:
  `F2 = 3 mu0/(4 pi d^4) [(m1.u) m2 + (m2.u) m1 + (m1.m2) u − 5 (m1.u)(m2.u) u]`, with `u = (c2 − c1)/d`.
- **Above an infinitely permeable plane (mu_rec = 1).** The image dipole is `(−m_x, −m_y, m_z)` at `(c_x, c_y, −h)`.
  `F = grad(m.B_img)(c)` and `tau = m × B_img(c)`; for m along z, `F_z = −3 mu0 m^2/(2 pi (2h)^4)`.
- **Uniform field torque.** `tau = m × B0`. The induced part of m is parallel to B0 and adds no torque, and the net
  force is zero.

mu_rec ≠ 1 is refused for two spheres and above the plane. There each magnet is magnetized again by the other or by
its image, an infinite series that refsol does not truncate.

## Blocks

An axis-aligned block with uniform magnetization M = B_r/mu0 (mu_rec = 1) carries the face charge sigma = M.n on its
faces. Inside a block H = B/mu0 − M. The closed forms were derived for this module, and each antiderivative was checked
by symbolic differentiation before use.

- **Field.** Take a face normal to axis k at z, spanning the axes (p, q). With `a = x_p − p'`, `b = x_q − q'`,
  `c = x_k − z` and `R = |(a, b, c)|`:
  - `H_p = −sigma/(4 pi) S[ln(b + R)]`
  - `H_q = −sigma/(4 pi) S[ln(a + R)]`
  - `H_k = sigma/(4 pi) S[atan(a b/(c R))]`

  S sums over the face's four corners, with sign +1 at each lower bound and −1 at each upper bound.
- **Interaction.** Two faces have the energy `U = mu0 sigma1 sigma2/(4 pi) ∫∫ 1/|x − x'|`. This is a signed 16-corner sum
  of the difference coordinates:
  - parallel faces: `Psi_par = a (b^2 − c^2)/2 ln(a + R) + b (a^2 − c^2)/2 ln(b + R) − a b c atan(a b/(c R))
    + (2 c^2 − a^2 − b^2) R/6`, with `d2/da2 d2/db2 Psi_par = 1/R`;
  - perpendicular faces: `Psi_perp(s1, b, s2)` with `d/ds1 d/ds2 d2/db2 Psi_perp = 1/R` (formula in the module text).

  The force on block 2 is `−grad U` in block 2's position, from closed-form derivatives of Psi. One of those
  derivatives is Nagy's prism kernel.
- **Torque.** The moment of the force density over a face of block 2 follows by parts from one
  more antiderivative of Psi along each axis the face spans (`d Psi^{+j}/dj = Psi`; three are new, the other two follow
  by symmetry; formulas in the module text):
  `∫∫ (x_j − c_j) f_k dS = w Σ s [−(x_j − c_j) dPsi/dk + dPsi^{+j}/dk]`, `w = mu0 sigma1 sigma2/(4 pi)`.
  This identity needs the exact derivatives, which carry rational terms; they were generated by computer algebra
  and checked against numerical derivatives at 50 digits (2.1e-50). A corner coordinate that is exactly 0 is
  evaluated at 1e-40 of the longest side (the functions are continuous there), and these sums run at 120 digits.
  The torque on block 1 follows from `tau1 + tau2 = 0` about a common point, since face charges interact by
  central forces. Each torque is about the block's own centre.
- **Precision.** Each corner term is of size about d³ ln d, while their sum is many orders smaller, so in double
  precision the sum loses about (d/L)³ of its digits. The corner sums are therefore evaluated in mpmath at 32 digits,
  and only the results are returned as doubles. mpmath is an optional dependency, imported lazily
  as in `refsol.bent_slab`. A field point costs about 1.5 ms.
- **Refused:** mu_rec ≠ 1, since the magnetization of a block is then not uniform and has no closed form; blocks that
  touch or overlap; points within 1e-12 of the longest side from a surface.

## Cylinders

A cylinder of radius a and length 2h on the z axis, uniformly magnetized along its axis (M = B_r/mu0, mu_rec = 1),
carries the surface current M on its side. Integrating the loop field over the side gives (N. Derby and S. Olbert,
Am. J. Phys. 78, 229 (2010)), with `z± = z ± h`, `q± = sqrt(z±² + (a + rho)²)`,
`kc± = sqrt(z±² + (a − rho)²)/q±` and `gamma = (a − rho)/(a + rho)`:

- `B_rho = (B_r/pi) [a/q+ C(kc+, 1, 1, −1) − a/q− C(kc−, 1, 1, −1)]`
- `B_z = (B_r/pi) a/(a + rho) [z+/q+ C(kc+, gamma², 1, gamma) − z−/q− C(kc−, gamma², 1, gamma)]`

C is Bulirsch's generalized complete elliptic integral, evaluated by his iteration, which does not cancel near the
axis. Inside the magnet H = B/mu0 − M. In double precision the result was up to 3.4e-13 off its 50-digit value on
a separate diagnostic set, so it is evaluated in mpmath at 32 digits (identical to 50 digits there). Refused:
mu_rec ≠ 1, remanence not along the axis (transverse magnetization is out of scope), points within 1e-12 of the
longest dimension from the surface or the edge circles.

## Self-checks

`tests/refsol/test_permanent_magnet_3d.py` rewrites every formula in mpmath (50 digits) from the text above. The
gates were fixed before the results. Measured values:

| check | measured | gate |
|---|---|---|
| double values against the mpmath rewrite (B, H, A at 150 points, flux wall at 50) | 1.2e-15 | 1e-13 |
| J1: div B, curl H outside, curl A − B and div A by fourth-order differences (h = 1e-10 m), relative to the local field over r | ≤ 1.8e-30 | 1e-12 |
| J2: B.n and H × n continuous at r = a; B.n = 0 on the flux wall | 1.7e-50 | 1e-12 |
| J3: force as the position derivative of the co-energy, torque as its derivative in the rotation angle (20 arrangements each: two spheres, above the plane, uniform field) | 2.7e-15 | 1e-10 |
| J4: force and torque from the Maxwell stress on a sphere around the magnet (48 × 96 Gauss–Legendre × trapezoid points) | 5.3e-13 | 1e-10 |
| J5: W and the co-energy −W against the volume integral of the rewrite's fields (free sphere for mu_rec = 1, 1.05 and 3.5; flux wall) | 5.8e-16 | 1e-12 |
| J6: mu_rec = 1 gives the rigid sphere; a far flux wall (R = 1e4 m) gives the free sphere; B_r and B0 superpose | 2.7e-16 | 1e-12 |

The same file tests the refusals: text quantities, non-finite or non-positive radius and mu_rec, overlapping
spheres, a sphere touching the plane, mu_rec ≠ 1 for two spheres or above the plane, points below the plane or
outside the wall.

### Block checks

`tests/refsol/test_permanent_magnet_3d_cuboid.py` rewrites the face-charge formulas in mpmath (50 digits). The gates
were fixed before the results. A first implementation that summed the corners in double precision missed K1 and
K5(a)(b) (1.07e-11, 1.9e-12 and 2.2e-12 against 1e-13), and its K3 was undecidable under its quadrature rule. That
record stands. In the revised implementation, the mpmath rewrite first confirmed that the formulas themselves are symmetric
(Newton 2.1e-47, mirror 2.5e-47). The corner sums then moved to 32-digit mpmath, with the gates unchanged.

| check | measured | gate |
|---|---|---|
| K1: double against the rewrite, 200 points 0.05 L or more from the surface and within 10 L | 1.9e-16 | 1e-13 |
| K2: div B, curl H (200 points); B.n and H × n continuous at 100 face points 0.05 L or more from edges | 1.2e-30, 8.8e-31; 2.2e-29 | 1e-12 |
| K3: field against the face-charge Coulomb integral by mpmath quadrature at 20 and 30 digits, 50 points | 50 pass, 0 undecidable; identical doubles | 1e-12 |
| K4: 1 : 0.6 : 0.3 block against the dipole at 10, 20, 40 L | orders 2.00, 2.00 (cube, reported: 4.00, 4.00) | ≥ 1.9 |
| K5(a), (b): Newton's third law, mirror symmetry (20 arrangements, each axis pair of magnetization twice) | 0.0, 0.0 | 1e-13 |
| K5(c): force against the co-energy's position derivative (mpmath, fourth order, h = 1e-8 L) | 9.1e-17 | 1e-10 |
| K5(d): force against the quadrature of sigma2 mu0 H1 over block 2's faces (24 panels vs 48: 1.3e-13) | 9.9e-14 | 1e-10 |
| K5(e): far force against dipole-dipole at 10, 20, 40 L | orders 2.02, 2.00 | ≥ 1.9 |
| 32 against 50 digits (report): K1 fields, K5 forces | identical doubles | — |
| K6(a): torque about either block's centre against the quadrature of (r − o) × sigma2 mu0 H1 over block 2's faces (K5(d)'s rule; 24 panels vs 48: 2.1e-13) | 1.3e-13; 40 pass, 0 undecidable | 1e-10 |
| K6(b): reference-point shift, tau(c2) = tau(c1) + (c1 − c2) × F | 8.8e-17 | 1e-13 |
| K6(c): block 1's torque from tau1 + tau2 = 0 against the closed form with the blocks swapped | 7.9e-17 | 1e-13 |

K6 passed on its first run.

### Cylinder checks

`tests/refsol/test_permanent_magnet_3d_cylinder.py`, gates fixed before the results, on point sets fixed by hash:
three cylinders (a = 5 mm, h = 1, 5, 20 mm), outside and inside points, the axis, small rho (1e-3 to 1e-12 a) and
points 1e-2 to 1e-6 L from the edge circles. Before the gates, three injected errors (a sign in the gamma term, the
prefactor × 1.001, a changed K/E mix) each broke the axis or small-rho check.

| check | measured | gate |
|---|---|---|
| M1: axis against `B_z = (B_r/2)[(z + h)/sqrt((z + h)² + a²) − (z − h)/sqrt((z − h)² + a²)]`; B_x, B_y; H_z | 9.5e-17; 0.0; 1.5e-15 | 1e-13 |
| M2: rho ≤ 1e-3 a against the axis series to rho² (B_z) and rho³ (B_rho) | B_z 5.7e-13, B_rho 1.9e-12: missed (reported) | 1e-13, 1e-12 |
| M3b: against the face-charge Coulomb integral over the end discs at 50 new points, by stored mpmath quadrature (16 × 16 panels at 50 digits); the reference is checked first (error estimates ≤ 1e-13, an independent tanh-sinh quadrature within 1e-14) | 50 decidable; 3.0e-16 | 1e-12 |
| M4: div B, curl H at outside and inside points; B.n continuous at face points | 7.2e-29, 1.6e-28; 2.1e-29 | 1e-12 |
| M4: H × n continuous at face points | 36.2: missed (reported) | 1e-12 |
| M5: far field against the dipole at 10, 20, 40 L | orders 2.0000–2.0001 (length/diameter √3/2, reported: 4.00) | ≥ 1.9 |
| M6: against the test's own 50-digit transcription in Carlson integrals, all point sets (edge points down to 1e-6 L: 1.5e-16) | 4.6e-15 | 1e-13 |
| M8: against stored magpylib 6.3.0 values at 569 judged points (outside, inside, axis), compared blind; gate 10 × the two round-off floors | B 5.2e-13, H 5.2e-13 (small rho 3.2e-13, edge 9.0e-12, reported) | 2.0e-12 |

The two misses are kept as they were registered. M2 missed only at rho = 1e-3 a, where the first series term the
check leaves out is of the same size (5.0e-13); at rho ≤ 1e-4 a the differences are about 1e-16. The H × n miss
comes from the test: its side points, built in double precision, lie about 7e-21 m off the surface while the two
sides are evaluated 1e-32 m apart; the jump of B_z across the side, evaluated exactly on it at 50 digits, is
B_r to 10 digits.

One registered retry of these two checks ran on two new point sets that no code had evaluated before
(`tests/refsol/test_permanent_magnet_3d_cylinder_retry.py`; a = 3 mm, h = 0.6, 4, 15 mm and a = 4.5 mm,
h = 2, 9, 27 mm), with the gates unchanged:

| check (retry) | measured | gate |
|---|---|---|
| M2′: axis series one order further (B_z to rho⁴, B_rho to rho⁵); mid-plane B_rho | B_z 9.4e-17, B_rho 3.8e-16; 0.0 | 1e-13, 1e-12; 1e-18 B_r |
| M4′: H × n with the side points formed exactly on the surface at 50 digits | 2.3e-29 | 1e-12 |

## Limits

- Nonlinear B-H and non-uniform magnetization are out of scope.
- Rotated blocks, blocks with mu_rec ≠ 1, transversely magnetized cylinders and forces between cylinders are out
  of scope.
- Two spheres and the sphere above the plane require mu_rec = 1.
- The box-wall effect is an estimate from the spherical wall, reported only.
- The 2D magnet references on another branch (`refsol.magnetostatics_magnets`) share the sphere formulas. Once both
  are in, a test will compare the overlapping closed forms.
