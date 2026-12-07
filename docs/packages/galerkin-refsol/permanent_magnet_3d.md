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

## Limits

- Nonlinear B-H and non-uniform magnetization are out of scope.
- Cylindrical and rectangular magnets are out of scope. A rectangular block's closed form (Akoun–Yonnet forces) is a
  candidate for a separate piece.
- Two spheres and the sphere above the plane require mu_rec = 1.
- The box-wall effect is an estimate from the spherical wall, reported only.
- The 2D magnet references on another branch (`refsol.magnetostatics_magnets`) share the sphere formulas. Once both
  are in, a test will compare the overlapping closed forms.
