# Driven 3D time-harmonic electric field

[한국어](../../locales/ko/pages/packages/galerkin/maxwell3d.md)

`galerkin.maxwell3d` solves for the complex electric field amplitude E (V/m) on
lowest-order Nédélec (Whitney) edge elements of a linear tetrahedral `Mesh3D`:

∇×∇×E − k0² ε_r E = 0,  k0 = ω/c.

Complex amplitudes follow galerkin's public convention exp(−iωt). μ_r = 1, and n is
the outward normal.

## API

- `solve_time_harmonic_electric_field_3d(mesh, *, frequency, relative_permittivity,
  port_faces, driven_port, absorbing_faces=None)` drives a unit TE10 wave into
  `driven_port`. It returns `TimeHarmonicElectricField3DResult` with three fields:
  - `electric_field_line_integral` (V): one value per edge of `EdgeSpace3D(mesh)`,
    along the edge from its lower to its higher node id;
  - `electric_field` (V/m): the field at the tetrahedron centroids;
  - `scattering_parameter`: the column S_qd of the driven port.
- `scattering_matrix_3d(mesh, *, frequency, relative_permittivity, port_faces,
  absorbing_faces=None)` returns the (P, P) matrix S[q, d]. It factorizes once and
  drives each port in turn.

`frequency` is in Hz. `relative_permittivity` is a real or complex number with
Im ≥ 0 (passive under exp(−iωt)), or a `{region name: value}` map.

| Face tag in | Condition |
|---|---|
| `port_faces` | TE10 port: n×∇×E = −iβ E_t + 2iβ E_inc,t |
| `absorbing_faces` | first-order Silver–Müller: n×∇×E = −ik0 E_t |
| any other exterior face | perfect electric conductor, E_t = 0 |

A port must be a planar rectangle perpendicular to a coordinate axis, with sides
a > b. Its mode is e10 = sin(π(ξ − ξ0)/a) ŝ, where ξ runs along the long side from its
lower edge ξ0 and ŝ is the unit vector of the short side. Then β = sqrt(k0² − (π/a)²).
E_inc = e10 at the driven port and zero at the others.

The scattering parameters project the tangential field on each port plane onto e10:

P_q = ∫ E_t·e10 dS / (ab/2),  S_qd = P_q − δ_qd.

The incident amplitude is 1, and the phase reference is each port plane.

The following inputs are refused:

- a frequency outside a port's single-mode band π/a < k0 < min(2π/a, π/b);
- no port;
- a non-planar, non-rectangular or square port;
- material other than vacuum touching a port or absorbing face;
- Im ε_r < 0;
- a tag given two conditions;
- text where a number is expected.

A lossless system that is singular to rounding is refused with "singular Maxwell
system", using the same LU pivot test as `acoustics3d`.

## Discretization

The weak form is bilinear and complex symmetric:

∫ ∇×E·∇×F − k0² ε_r E·F dV − ik0 ∫_absorbing E_t·F_t dS − iβ ∫_ports E_t·F_t dS
= −2iβ ∫_driven E_inc·F_t dS.

- **Volume matrices:** the closed-form curl-curl and mass matrices of `edge3d`, with
  complex ε_r assembled as its real and imaginary parts.
- **Face matrices:** the exact tangential Whitney face mass.
- **Port load and projections:** these integrals contain sin(πξ/a), so they use the
  7-point degree-5 triangle rule.
- **Solve:** SuperLU, direct.

Every admitted problem has a port with k0 > π/a. The low-frequency limit, where the
gradient null space of curl-curl makes the system singular, is therefore never
reached, and no gauge stabilization is used. Nédélec elements have no nonzero spurious
modes.

## Validation

The criteria (a)–(f) were registered before the code. The registration includes a
hand derivation of the boundary terms and of the reflection of the absorbing
condition.

- **Guide:** a = 0.02 m, b = 0.01 m, L = 0.04 m.
- **Meshes:** `box_mesh(a, b, L, 2m, m, 4m)` with m = 3, 6, 12. The cross-section is
  refined together with the axis.
- **Judged orders:** "last order" is the single ratio m = 6 → 12. The ratio 3 → 6 is
  reported only, because m = 3 was flagged as possibly pre-asymptotic.
- **Exact solutions:** E = ŷ sin(πx/a) g(z), with g and g′ continuous at material
  planes. The absorbing end reflects with R = (β − k0)/(β + k0).
- **Hash:** an order-free canonical mesh hash, the same as in `acoustics3d`, lets an
  independent tool rebuild the meshes.

`tests/galerkin/test_maxwell3d.py` asserts every criterion; all are met.

| Criterion | Threshold (last order, m = 6 → 12) | Result (orders 3 → 6, 6 → 12) |
|---|---|---|
| (a) empty guide, E L2 / curl norm | 1 ± 0.2 | met: 1.00, 1.00 / 1.00, 1.00 |
| (a) S21 relative error | 2 ± 0.3 | met: 1.99, 1.98 (1.8e-3 at m = 12) |
| (a) \|S11\| | ≥ 1.7 | met: 2.00, 2.00 (1.3e-3 at m = 12) |
| (b) dielectric section ε_r = 2.0, S11 / S21 relative error | 2 ± 0.3 | met: 2.05, 2.01 / 2.11, 2.01 |
| (b) ε_r = 2.0, E L2 | 1 ± 0.2 | met: 1.03, 1.01 |
| (b) ε_r = 2.0 + 0.1i, S11 / S21 relative error | 2 ± 0.3 | met: 2.04, 2.01 / 2.10, 2.01 |
| (b) ε_r = 2.0 + 0.1i, E L2 | 1 ± 0.2 | met: 1.02, 1.01 |
| (c) shorted guide with lossy slab, absolute S11 error at f_r(1 − 0.02), f_r, f_r(1 + 0.02) | 2 ± 0.3 | met: 1.98, 1.97, 1.97 (last) |
| (d) absorbing end, S11 relative error at 9, 10, 12 GHz | 2 ± 0.3 | met: 2.02, 1.99, 2.00 (last) |
| reciprocity \|S12 − S21\|/\|S21\|, every level | ≤ 1e-10 | met: at most 2.9e-14 |
| (e) refusals, (f) canonical hashes | as listed | met |

Reported:

- **Energy, empty guide:** |1 − |S11|² − |S21|²| is 4.5e-2, 1.1e-2 and 2.9e-3. It
  decreases at order 2. It is not an identity of the discretization, because the
  discrete port field is not pure TE10.
- **Energy, lossy section:** 1 − |S11|² − |S21|² minus the absorbed power
  ω ε0 ε″ ∫|E_h|² dV / (2 P_inc), relative to the absorbed power, is 2.2e-1, 5.9e-2 and
  1.5e-2 (orders 1.92, 1.98).
- **Resonance:** f_r = 8.029141 GHz from the closed form, where |S11| = 0.32452. The
  computed |S11_h(f_r)| is 0.31917, 0.32243 and 0.32394.
- **Absorbing-end reflection:** R = (β − k0)/(β + k0) is −0.2873, −0.2034 and −0.1230 at
  9, 10 and 12 GHz.

## Limits

- Lowest-order edge elements only. Second-order Nédélec elements are not provided.
- μ_r = 1 only. No magnetic materials.
- Ports carry the TE10 mode of rectangular guides only. The field direction is
  inferred from the geometry, and there is no explicit polarization input.
- The port condition is first order. Higher modes reaching a port are absorbed with
  the TE10 β, so ports must be far enough from discontinuities for those modes to have
  decayed.
- The absorbing condition is first order: no PML.
- Material constants are constant per tetrahedron.
- The direct solve limits the problem size.
