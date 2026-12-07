# refsol.piezoelectric — closed-form linear piezoelectric statics

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/piezoelectric.md)

[galerkin-refsol overview](overview.md)

References for grading linear piezoelectric solvers. The cases are a laterally clamped thickness-mode plate, a
uniform plane-strain patch and a manufactured plane-strain solution. The thickness-mode resonance is returned as a
report-only value. They were derived independently of the solver.

**Constitutive law (e-form).** `sigma = c^E S − e^T E`, `D = e S + epsilon^S E`.

- S is the Voigt strain with engineering shear (gamma = 2 eps_ij), in the order xx, yy, zz, yz, xz, xy of the
  material axes. The poling axis is material axis 3.
- Inputs: `elasticity_tensor` c^E (6 × 6, Pa), `piezoelectric_stress_coefficient` e (3 × 6, C/m^2) and
  `relative_permittivity` epsilon^S/epsilon_0 (3 × 3).
- `strain_charge_to_e_form` converts the datasheet form (`elastic_compliance` s^E, `piezoelectric_strain_coefficient`
  d, `relative_permittivity` epsilon^T/epsilon_0): `c^E = (s^E)^−1`, `e = d c^E`, `epsilon^S = epsilon^T − d c^E d^T`.

**Electrode charge.** `surface_charge_density = −D·n`, with n the outward normal of the piezoelectric. It is
positive when the electrode carries positive charge.

## Functions

Every argument after `points` is keyword-only and SI.

| function | case | result |
|---|---|---|
| `strain_charge_to_e_form` | datasheet constants | `PiezoelectricMaterial` |
| `thickness_mode` | plate of `thickness` t poled along z, u = 0 and phi = 0 at z = 0; `kind` "open" or "short" with `traction`, or "voltage" with `electric_potential`; points are z | `ThicknessModeFields`: `displacement`, `electric_potential`, `strain`, `stress`, `electric_field`, `electric_flux_density`, top `surface_charge_density`, `electromechanical_coupling_squared` |
| `thickness_mode_resonance` | free faces, `thickness`, `mass_density` | `ThicknessModeResonance`: `antiresonant_frequency`, `resonant_frequency`, `electromechanical_coupling_squared` (report only) |
| `uniform_plane_strain` | `displacement_gradient` G and `electric_field` E | `PlaneStrainFields`: `displacement`, `electric_potential`, `strain`, `stress` (3 × 3), `electric_field`, `electric_flux_density`, `body_force_density`, `free_charge_density` |
| `uniform_plane_strain_boundary` | points on the edges of the box `lower_corner_position`, `upper_corner_position` | `PlaneStrainBoundary`: `traction` sigma·n and `surface_charge_density` −D·n |
| `manufactured_plane_strain` | rectangle [0, Lx] × [0, Ly], `length = (Lx, Ly)` | `PlaneStrainFields` with the body force and free charge that make the fields exact |
| `manufactured_plane_strain_boundary` | points on its edges | `PlaneStrainBoundary` |

The boundary functions refuse corners.

**Material data.** `PZT_5H` and `PZT_4` hold the strain-charge constants from eFunda's piezoelectric material pages
(read 2026-12-07; a secondary compilation that names no original source; three significant digits).
`PZT_DENSITY` is 7500 kg/m^3. Use `strain_charge_to_e_form(**PZT_5H)` for the e-form.

## Solutions

- **Thickness mode.** The plate is laterally clamped (S1 = S2 = 0). With no body force and no free charge,
  sigma_3 and D_3 are constant, so every field is uniform.
  - "open": D_3 = 0 and top traction T (tension positive). `S = T/c33^D` with `c33^D = c33^E + e33^2/eps33^S`,
    `E = −(e33/eps33^S) S`, top potential `−E t`.
  - "short": top potential 0. `S = T/c33^E`, `D_3 = e33 S`, top charge `−D_3`.
  - "voltage": top potential V and no traction. `E = −V/t`, `S = (e33/c33^E) E`,
    `D_3 = (e33^2/c33^E + eps33^S) E`, top charge `−D_3`.
  - Coupling: `k_t^2 = e33^2/(c33^D eps33^S) = 1 − c33^E/c33^D`. Under the same traction, the work `T u(t)/2` at
    short circuit exceeds the open-circuit work by the fraction k_t^2. The other common figure,
    `k^2/(1 − k^2)`, is not returned.
- **Resonance (report only).** Antiresonance `f_a = sqrt(c33^D/rho)/(2 t)`. Resonance f_r is the root in
  (0, f_a) of `k_t^2 = (pi f_r/(2 f_a)) tan(pi (f_a − f_r)/(2 f_a))`.
  - PZT-5H, t = 1 mm: f_a = 2.309304 MHz, f_r = 2.029491 MHz, k_t^2 = 0.265963.
  - PZT-4, t = 1 mm: f_a = 2.266713 MHz, f_r = 2.009075 MHz, k_t^2 = 0.251248.
- **Plane strain.** The plane (x, y) is the material plane (1, 3), with y along the poling. The out-of-plane axis z
  is material axis 2, with S2 = 0 and E2 = 0.
  - The fields follow from the full 3D e-form with those two constraints.
  - The in-plane stress and D use c11, c13, c33, c55, e15, e31, e33, eps11^S and eps33^S only.
  - `sigma_zz = c12 S1 + c13 S3 − e31 E3` is returned in the stress tensor.
- **Uniform patch.** `u = G x`, `phi = −E·x`. Equilibrium and Gauss's law hold with no body force and no free
  charge.
- **Manufactured.** With `a = pi/Lx` and `b = pi/Ly`:
  - `u_x = U0 sin(a x + 0.3) cos(b y + 0.2)` and `u_y = U0 cos(a x + 0.5) sin(b y + 0.1)`;
  - `phi = PHI0 sin(a x + 0.4) cos(b y + 0.7)`, with U0 = 1e-9 m and PHI0 = 10 V;
  - the body force `f = −div sigma` and free charge `rho_f = div D` are returned in closed form.

## Self-checks

`tests/refsol/test_piezoelectric.py`, run for PZT-5H and PZT-4. The bounds were fixed before the results.

- **Governing equations.** The test writes the fields again in mpmath (50 digits) and differences them with
  fourth-order central stencils (h = 1e-3 of the length scale).
  - Uniform cases (thickness mode and patch): residuals at most 1e-12 of the largest term.
  - Manufactured case: body force and free charge recomputed within 1e-10 of the largest term. Measured: at most
    5.6e-12 and 5.1e-12.
  - The constitutive law substituted back within 1e-13.
- **Boundary values.** Boundary conditions, edge tractions and charges within 1e-13.
- **Coupling.** k_t^2 three ways (from the constants, from c^E/c^D and from the work difference), the strain-charge
  round trip and positive definiteness, all within 1e-13.
- **Reduction.** The plane-strain fields against the full 3D law with S2 = E2 = 0, within 1e-13.
- **Resonance.** Report only; its root against mpmath within 1e-13.
- **Refusals:**
  - matrices of the wrong shape, not symmetric or not positive definite;
  - an unknown `kind`, or a load missing or given for the wrong `kind`;
  - non-positive thickness, density or lengths;
  - an inverted box, points outside the domain, and corners in the boundary functions;
  - non-finite numbers, booleans and text.

## Limits

Linear, static, lossless. Poling along material axis 3 and, in plane strain, in the plane along y. Not covered:
poling tilted in the plane, poling out of the plane, dynamic 2D problems and nonlinearity. The resonance is a
report-only value for a free plate, not a grading reference.
