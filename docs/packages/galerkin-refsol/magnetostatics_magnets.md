# refsol.magnetostatics_magnets — closed-form magnetostatic forces and torques

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/magnetostatics_magnets.md)

[galerkin-refsol overview](overview.md) · [refsol.magnetostatics](magnetostatics.md)

References for grading magnetostatic forces and torques: line currents with images, permanent magnets with a
linear recoil line, and magnets above an infinitely permeable plane. Derived independently of the solver; only
the case geometries were agreed.

**Magnet model.** `B = mu0 mu_rec H + B_r` inside a magnet (`remanent_flux_density` B_r fixed in direction,
`recoil_relative_permeability` mu_rec) and `B = mu0 H` outside. The energy is `W = 1/2 integral nu |B - B_r|^2`.
Planar results are per metre of depth.

## Functions

| function | case | result |
|---|---|---|
| `wire_fields`, `wire_forces` | round conductors of uniform current (`position` (S,2), `current` (S,)) inside a circle with A = 0; `radius = (r0, R)` | A_z, B; force per metre on each conductor |
| `wire_near_cylinder_fields`, `wire_near_cylinder_force` | a line current outside a cylinder of `radius` a and `relative_permeability` mu_r | A_z, B; force per metre |
| `magnet_cylinder_fields`, `magnet_cylinder_response`, `magnet_cylinder_energy` | magnet cylinder, B_r in the plane, optional uniform applied `magnetic_flux_density` B0 | fields; dipole moment per metre and torque per metre (`moment_per_depth`); energy within R |
| `magnet_cylinder_above_iron_fields`, `magnet_cylinder_above_iron_force` | rigid (mu_rec = 1) magnet cylinder at height `position` h above the mu = infinity plane y = 0 | fields for y >= 0; force per metre |
| `magnet_sphere_fields`, `magnet_sphere_energy`, `magnet_sphere_above_iron_force` | magnet sphere, B_r along z; above the plane z = 0 (mu_rec = 1) | fields at (r, z); energy within R; F_z |

## Derivations

- **Line currents.** `A = -(mu0 I/2 pi) ln|r - q|`. A current I′ at q exerts `-(mu0 I I'/2 pi)(p - q)/|p - q|^2`
  per metre on a current I at p. A round conductor of uniform current feels exactly `I z × B_ext(centre)`,
  because the external field is harmonic on the disc (mean-value property).
- **Flux-wall circle (A = 0 on r = R).** A current I at p has the image −I at `p* = R^2 p/|p|^2` plus the
  constant `(mu0 I/2 pi) ln(|p|/R)`.
- **Permeable cylinder.** Outside, the images are `kappa I` at `p* = a^2 p/|p|^2` and `−kappa I` at the centre,
  with `kappa = (mu_r − 1)/(mu_r + 1)`. Inside, the field is that of `(1 + kappa) I` at p. Continuity of A holds
  because `|r − p*| = (a/|p|)|r − p|` on r = a. Continuity of H_t holds because
  `d ln|r − p|/dr + d ln|r − p*|/dr = 1/a` on r = a.
- **Magnet cylinder.**
  - Inside, `H = -grad phi` with φ linear, so H is uniform; outside, φ is a uniform field plus the 2D dipole
    `phi = (m·r^)/(2 pi r)`.
  - Continuity of φ and of `B_n` at r = a gives `H_in = (2 mu0 H0 − B_r)/(mu0 (1 + mu_rec))`,
    `m = 2 pi a^2 (H0 − H_in)` per metre, and outside `B = B0 + mu0 (2 (m·r^) r^ − m)/(2 pi r^2)`.
  - The torque per metre is `(m × B0)_z`; the induced isotropic part adds none.
- **Magnet sphere.** The same with the 3D dipole: `H_in = −B_r/(mu0 (2 + mu_rec))` and
  `m = 4 pi a^3 B_r/(mu0 (2 + mu_rec))`.
- **Infinitely permeable plane.** The plane needs `H_t = 0`, so the image of a dipole is `(−m_x, m_y)`
  (2D; for the sphere, the same m z) at the mirror point.
  - For a rigid magnet the force is `grad(m·B_img)` at its centre (mean value). This gives
    `F_y = −mu0 m^2/(pi (2h)^3)` per metre for B_r along y, and `F_z = −3 mu0 m^2/(2 pi (2h)^4)` for the sphere.
  - In the half-space the energy is `W(h) = const − 1/2 m·B_img`. The two self terms of the mirror system make
    the constant; the cross term is half that of the full mirror pair.
  - For mu_rec ≠ 1 the image re-magnetizes the magnet (an infinite series), so those calls raise `ValueError`:
    refsol keeps only exact results.
- **Energy within R.** Outside the magnet the field is the cos θ mode `phi = (−C rho + D rho^(1−n)) cos theta`
  (n = 2 or 3), matched at a. The boundary `kind` at R is one of:
  - `"open"` (C = 0, the free-space field cut at R);
  - `"flux_wall"` (A = 0, so B_n = 0 at R);
  - `"natural"` (H_t = 0 at R).

## Self-checks

`tests/refsol/test_magnetostatics_magnets.py`. The bounds were fixed before the results.
- **Forces and torques, two paths each:**
  - Vacuum Maxwell stress on two different contours (or spheres) agrees with the closed forms within 1e-8.
    Measured 4e-16 to 2e-15, against an estimated roundoff of 1e-15 to 1e-14.
  - Virtual work by fourth-order differences of the coenergy at fixed current, or of the energy at fixed B_r,
    agrees within 1e-6.
  - The half-space energy's h-dependence is confirmed by integrating the cross term
    `integral_{y > 0} mu0 H_self·H_img` directly (1e-8).
- **Fields:** `B = curl A`, `div B = 0` and `curl H = J` hold by finite differences (1e-6–1e-7). A, B_n and H_t
  are continuous at the magnet, conductor and cylinder surfaces; A = 0 on the flux wall and `H_t = 0` on the iron.
- **Energies:** they match `scipy.integrate` of `1/2 nu |B − B_r|^2` (1e-9). Each boundary kind satisfies its
  condition, and all kinds tend to "open" as R → infinity.
- **Limits:** mu_r → 1 gives no force; mu_r → infinity gives the full image; a far wire falls off as 1/d^3;
  B_r → 0 gives no field.
- **Refusals,** including mu_rec ≠ 1 above the iron.

## Limits

Linear recoil, rigid direction of B_r, isotropic mu. Infinitely permeable plane, ideal flux wall. Conductors of
uniform current (no proximity effect).
