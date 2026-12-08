# refsol.elasticity3d — closed-form 3D linear elasticity

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/elasticity3d.md)

[galerkin-refsol overview](overview.md)

References for grading 3D linear isotropic elasticity solvers. The cases are a thick spherical shell and a thick
cylinder under pressure (Lamé), Kelvin's point force in an infinite body and Boussinesq's normal point load on a
half-space. They were derived independently of the solver.

**Law.** mu = E/(2(1 + nu)), lambda = E nu/((1 + nu)(1 − 2 nu)), K = E/(3(1 − 2 nu)).
`sigma = lambda tr(eps) I + 2 mu eps`, with tension positive and no body force. `gauge_pressure = (p_inner, p_outer)`
pushes into the body: sigma n = −p n on each face.

## Functions

The first argument is `points` (N, 3); every other argument is keyword-only and SI.

| function | case | result |
|---|---|---|
| `spherical_shell` | a ≤ r ≤ b (`radius = (a, b)`), centred at the origin, `gauge_pressure` | `ElasticField3D`: `displacement`, `displacement_gradient` ([i, j] = ∂u_i/∂x_j), `strain`, `stress` |
| `thick_cylinder` | a ≤ ρ ≤ b about the z axis, `gauge_pressure`, `ends` ("plane strain", "open", "closed") | `CylinderField3D`: the same and `axial_strain` |
| `kelvin_point_force` | `force` F at `position` x0 in an infinite body | `ElasticField3D` |
| `boussinesq_point_load` | half-space z ≥ 0, normal load P = `force` > 0 at the origin pressing along +z | `ElasticField3D` |

## Solutions

- **Spherical shell.** `u = (A + B/r^3) x`, with `A = (p_i a^3 − p_o b^3)/(3 K (b^3 − a^3))` and
  `B = (p_i − p_o) a^3 b^3/(4 mu (b^3 − a^3))`.
  - Stresses: `sigma_rr = 3 K A − 4 mu B/r^3` and `sigma_tt = 3 K A + 2 mu B/r^3`.
- **Thick cylinder.** `C1 = (p_i a^2 − p_o b^2)/(b^2 − a^2)`, `C2 = (p_i − p_o) a^2 b^2/(b^2 − a^2)`.
  - In-plane stresses: `sigma_rr = C1 − C2/rho^2` and `sigma_tt = C1 + C2/rho^2`.
  - The axial condition sets the rest:

    | `ends` | sigma_zz | eps_zz | u_r |
    |---|---|---|---|
    | "plane strain" | 2 nu C1 | 0 | ((1 + nu)/E)[(1 − 2 nu) C1 rho + C2/rho] |
    | "open" | 0 | −2 nu C1/E | [(1 − nu) C1 rho + (1 + nu) C2/rho]/E |
    | "closed" (the wall carries π a² p_i − π b² p_o) | C1 | (1 − 2 nu) C1/E | [(1 − 2 nu) C1 rho + (1 + nu) C2/rho]/E |

  - In every case `u_z = eps_zz z`.
- **Kelvin.** With r = x − x0: `u_i = [(3 − 4 nu) delta_ij + r_i r_j/r^2] F_j/(16 pi mu (1 − nu) |r|)`.
  - On a domain that does not contain x0, this is an exact smooth solution: use it as Dirichlet data everywhere.
- **Boussinesq.** With rho = √(x² + y²) and R = √(rho² + z²):
  - `u_x = (P/(4 pi mu))[x z/R^3 − (1 − 2 nu) x/(R(R + z))]`, and u_y likewise;
  - `u_z = (P/(4 pi mu))[z^2/R^3 + 2(1 − nu)/R]`;
  - classical stresses: `sigma_zz = −3 P z^3/(2 pi R^5)` and `sigma_rz = −3 P rho z^2/(2 pi R^5)`;
  - surface deflection: `(1 − nu^2) P/(pi E rho)`.

All stresses come from Hooke's law applied to the analytic displacement gradient.

**Sources.** Equation numbers have not been checked against the originals, so only book, edition and section title
are cited:
- S. P. Timoshenko and J. N. Goodier, *Theory of Elasticity*, 3rd ed. (1970): hollow sphere, thick-walled cylinder;
- M. H. Sadd, *Elasticity*, 3rd ed. (2014);
- A. E. H. Love, *A Treatise on the Mathematical Theory of Elasticity*, 4th ed. (1927): Kelvin's problem;
- J. R. Barber, *Elasticity*, 3rd ed. (2010);
- K. L. Johnson, *Contact Mechanics* (1985), ch. 3.

## Self-checks

`tests/refsol/test_elasticity3d_reference.py`. The bounds were fixed before the results.

- **Navier equation.** The fields are written again in mpmath (50 digits) and differenced with fourth-order stencils
  (h = 1e-5 of the length scale).
  - The residual of div sigma = 0 is at most 1e-12 of the largest term.
  - The returned gradient, strain and stress match the differenced displacement and Hooke's law within 1e-12.
  - refsol's double values match the mpmath fields within 1e-13.
- **Boundary tractions.**
  - Shell and cylinder: sigma n = −p n within 1e-13.
  - Boussinesq: the surface is traction free away from the load.
- **Resultants.**
  - Kelvin: the traction over spheres of radius 1 and 1e-3 sums to −F within 1e-12 (40 × 80-point rule).
  - Boussinesq: the traction over hemispheres sums to (0, 0, −P) within 1e-12.
  - Closed cylinder: the axial force matches π a² p_i − π b² p_o.
  - Boussinesq hemisphere, 40- against 60-point rule within 1e-15 P. This took two changes after the results, each
    bringing the code to the registered "50-digit quadrature":
    1. Double-precision field values on a double-precision rule: 2.06e-15 P (radius 1) and 2.16e-15 P (radius
       1e-3), failing. This is the rounding of the double field values: moving the points by one ulp changes the
       sum by 3.7e-16 P and 5.5e-16 P.
    2. After the results: 50-digit field values on the double-precision rule: 1.227e-15 P, with
       |sum + P e_z| = 1.686e-15 P, still failing. The double-precision nodes and weights set this floor.
    3. After the results: 50-digit field values on a 50-digit rule, as registered. The Legendre roots come from
       mp.findroot started at numpy's double roots, which is deterministic. This gives 1.4e-47 P and 1.2e-46 P,
       passing.
    - Limit: summing double-precision field values on this rule carries about 2e-15 P of rounding.
- **Cross-checks.**
  - The cylinder in "plane strain" matches `refsol.elasticity_multilayer`'s single-layer Lamé cylinder within 1e-13.
  - Boussinesq: the surface deflection and the classical sigma_zz and sigma_rz match within 1e-13.
  - Reports: thin-sphere hoop stress (ratio 0.9995 at a/t = 1000); Kelvin stays finite near nu = 1/2.
- **Refusals:**
  - E ≤ 0, or nu outside (−1, 1/2);
  - inner radius not below outer radius, or points outside the wall;
  - an unknown `ends`;
  - points at the load, or below the half-space;
  - non-finite numbers, booleans and text.

## Limits

Small strain, isotropic, static, and no body force. Thermal loads are covered by `refsol.thermoelasticity`.
