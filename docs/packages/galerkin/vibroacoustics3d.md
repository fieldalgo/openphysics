# Time-harmonic 3D vibro-acoustics

[한국어](../../locales/ko/pages/packages/galerkin/vibroacoustics3d.md)

`galerkin.vibroacoustics3d` couples a linear elastic solid to a linear acoustic fluid on one
conforming tetrahedral mesh and solves for the complex displacement u (m) and pressure p (Pa)
together. Complex amplitudes follow galerkin's public convention exp(−iωt).

The regions named in `solid_region_names` are solid and every other region is fluid. u lives on
the nodes of solid tetrahedra and p on the nodes of fluid tetrahedra; a node on the interface
carries both. The interface Γ is every face shared by a solid and a fluid tetrahedron, and n_f is
its unit normal leaving the fluid.

## Equations

Solid (the operator of [`structural_harmonic3d`](structural_harmonic3d.md),
Rayleigh damping α (1/s), β (s)):

[K_s(1 − iωβ) − (ω² + iωα) M_s] u − S p = f_s

Fluid (the operator of [3D acoustics](acoustics3d.md)):

−ω² Sᵀ u + [K_f − ω² M_f − iω B_Z] p = iω L_v

with the interface coupling S₍(a,d),b₎ = ∫_Γ N_a (n_f)_d N_b dS. The fluid pressure loads the
solid with the traction p n_f, and the interface drives the fluid through ∂p/∂n_f = ω²ρ u·n_f,
from ρ ∂²u/∂t² = −∇p. The block system is not symmetric. It is scaled by the uncancelled
diagonal |K| + ω²|M| of each unknown, and a power of two near ω is moved from the pressure rows to
the pressure unknowns, which balances the two coupling blocks S and ω²Sᵀ. It is solved directly
with SuperLU. The residual is measured in the scaled rows.

## API

`solve_vibroacoustic_3d(mesh, *, frequency, solid_region_names, mass_density, youngs_modulus,
poisson_ratio, speed_of_sound, prescribed_displacement=None, body_force_density=None,
traction=None, mass_proportional_damping_coefficient=None,
stiffness_proportional_damping_coefficient=None, prescribed_acoustic_pressure=None,
outward_normal_velocity=None, specific_acoustic_impedance=None)` returns a
`Vibroacoustic3DResult`:

| Field | Shape | Unit |
|---|---|---|
| `frequency` | (F,) | Hz |
| `displacement` | (F, N, 3), zero on nodes without a solid tetrahedron | m |
| `acoustic_pressure` | (F, N), zero on nodes without a fluid tetrahedron | Pa |
| `relative_residual` | (F,) | 1 |

N counts the nodes of the mesh's space: the vertices of a `Mesh3D` (P1 for u and p), or the
vertices and edge midpoints of a `QuadraticMesh3D` (P2 for both, straight-sided).

- `frequency`: a positive number or a 1D array of positive values (Hz). The matrices are
  assembled once for all of them.
- `mass_density` (kg/m³): a scalar or `{region: value}` over every region.
  `youngs_modulus` (Pa) and `poisson_ratio`: over the solid regions.
  `speed_of_sound` (m/s): over the fluid regions. A map must name exactly that medium's regions.
- Structural conditions, on solid nodes and face tags: `prescribed_displacement`
  `{(node, component): 0}`, a constant complex `body_force_density` (N/m³) on the solid
  tetrahedra, `traction` `{tag: complex Cartesian vector}` (Pa). An untagged solid face is
  traction-free. A solid without supports is allowed, since the fluid and inertia hold it.
- Acoustic conditions, on fluid face tags, as in [3D acoustics](acoustics3d.md):
  `prescribed_acoustic_pressure` (Pa), `outward_normal_velocity` (m/s),
  `specific_acoustic_impedance` (Pa s/m, nonzero). An untagged fluid face is rigid.
- Every face tag that carries a condition must lie entirely on tetrahedra of one medium:
  structural conditions on solid faces, acoustic conditions on fluid faces.

`solve_vibroacoustic_modes_3d(mesh, *, solid_region_names, mass_density, youngs_modulus,
poisson_ratio, speed_of_sound, prescribed_displacement=None, prescribed_acoustic_pressure=None,
mode_count=1)` returns the `mode_count` lowest undamped coupled eigenfrequencies of

K x = ω² M x, K = [[K_s, −S], [0, K_f]], M = [[M_s, 0], [Sᵀ, M_f]],

as a `VibroacousticModes3DResult`: `frequency` (M,) Hz ascending, the real right eigenvectors
`displacement` (N, 3, M) and `acoustic_pressure` (N, M), each mode scaled so its largest |p| is
1 Pa (or its largest |u| is 1 m when it has no pressure), and `relative_residual` (M,), the
residual ‖Kx − ω²Mx‖ relative to the uncancelled magnitudes ‖|K||x|‖ + ω²‖|M||x|‖. The pencil is
not symmetric; it is balanced by the mass diagonal and the same shift of a power of two, divided by
its largest K/M and solved by shift-invert Arnoldi just below zero. `prescribed_acoustic_pressure` takes zeros only. A fluid enclosed by rigid walls and the solid
has a 0 Hz mode: a constant pressure with its static deflection.

Refused with `ValueError`: an unknown or repeated name in `solid_region_names`; no solid or no
fluid tetrahedra; no shared face between them; a tag on the wrong medium or on both; a nonzero
prescribed displacement or one on a node without a solid tetrahedron; a frequency ≤ 0; a
numerically singular system, such as an undamped resonance ("singular vibro-acoustic system").
The singularity test combines a LU pivot at rounding level and, for a lossless system, the
inverse one-norm estimate of `structural_harmonic3d`. When 64 eps times that estimate reaches 1e-4, the
system is solved again at a frequency 1e-6 (relative) higher with every entry moved by 4 eps, and it is
refused ("too close to singular") when the displacement or the pressure changes by more than 1e-3.
This also applies near 0 Hz, where an enclosed fluid or a free solid resonates. A relative residual
above 1e-8 is refused.

## Validation

Criteria V1–V6 (forced response) and M1–M3 (coupled modes) were registered before the coupled solve was written. The registration fixes
the materials, meshes, frequencies and thresholds. Aluminium (E = 70 GPa, ν = 0.33,
ρ = 2700 kg/m³), polymer (3 GPa, 0.35, 1200 kg/m³) and water (1000 kg/m³, 1500 m/s) are used.
Errors are relative max norms over vertices. Single-thread run times on Linux are below 8 s per
test file.

| Criterion | Reference | Threshold | Result |
|---|---|---|---|
| V1 aluminium rod (0.5 m) + water column (1 m) in a 0.1 m square box, one cell across, lateral rollers, traction 1 Pa at x = 0, 2000 Hz, anechoic (Z = ρc) or rigid end; nx = 48, 96 | 1D closed form (below) | P1: e(96) ≤ 2e-2 | met: e_u / e_p 1.83e-3 / 1.69e-2 anechoic, 2.09e-3 / 1.52e-2 rigid |
| V1, P1 | | order (48 → 96) ≥ 1.8 | **not met**: 1.04 / 1.26 anechoic, 1.29 / 1.15 rigid |
| V1, P2 | | e(96) ≤ 1e-4, order ≥ 2.7 | **not met**: e_p 1.46e-4 and 1.40e-4; orders 2.09 / 2.14, 1.90 / 2.12 |
| V1r (registered 2026-12-22 after V1): the V1 case at 1000 Hz, refined in every direction: n × n cells across, 15n along; P2 n = 1, 2, 4 | 1D closed form | P2: e(4) ≤ 1e-3, last order ≥ 2.7 | met: largest e 1.9e-5; orders (u / p) 2.80 / 2.95 anechoic, 3.43 / 2.87 rigid |
| V1r, P1 n = 2, 4, 8 | | e(8) ≤ 2e-2 | met: largest e 1.4e-3 |
| V1r, P1 | | last order ≥ 1.8 | **registered, not met**: 1.71 / 1.77 anechoic, 1.87 / 1.77 rigid |
| V2 polymer shell 0.1 < r < 0.2 m in a water shell to 0.5 m, octant with symmetry planes, inner surface free, p = 1 Pa outside, 3400 Hz; (n, m) = (2s, 4s) | radial closed form (below) | P1: order (s 2 → 4) ≥ 1.7, e(4) ≤ 5e-2, tangential ≤ 5e-2 | met: orders 2.12 / 2.12, e_u 4.15e-2, tangential 1.16e-2; **not met**: e_p 5.85e-2 |
| V2, P2 | | order (2 → 4) ≥ 1.7; errors below P1's at s = 4; tangential ≤ 5e-2 | met: u order 2.17, 2.76e-3 < 4.15e-2 and 5.59e-3 < 5.85e-2, tangential 1.93e-3; **not met**: p order 1.53 |
| V3 independent assembly: sheared box, two solids, two fluids, non-axis-aligned interface, Rayleigh damping, complex loads, impedance, velocity and pressure faces, 900 and 2300 Hz | scikit-fem 12.0.2 (BSD-3), its own bases and facet normals | ≤ 1e-9, P1 and P2 | met: ≤ 1.9e-12 |
| V4 power balance: supplied (traction, body force, moving face) = absorbed (impedance) + Rayleigh dissipation | discrete identity | relative ≤ 1e-9 on V3 (real Z) and V1(a), P1 and P2 | met. With the sign of the fluid row's coupling flipped the imbalance is 2.0 (the check discriminates) |
| V5 limits: a fluid of 1e-9 kg/m³; a fully held solid | `solve_structural_harmonic_3d`; `solve_acoustic_pressure_3d` | ≤ 1e-6; ≤ 1e-9 | met: 1.2e-14; 3.9e-15 |
| V6 refusals, including the undamped coupled resonance of the V1(b) system at a discrete eigenfrequency | — | `ValueError` | met |
| M1 coupled modes, V1 box, rod clamped at x = 0, rigid column end; nx = 24, 48, 96 | roots of M k_P cos(k_P L_s) k sin(k L_f) + cos(k L_f) ω²ρ sin(k_P L_s): 741.558286, 1480.100982, 2206.456604, 2852.147429, 3226.041647 Hz | P1: max error (nx 96) ≤ 5e-3, order (48 → 96) ≥ 1.8; P2: ≤ 1e-4, order (24 → 48) ≥ 3.5 | met: P1 8.1e-4, order 2.01; P2 3.7e-7, order 4.06 |
| M2 coupled modes on the V3 geometry, rigid-walled, solid supported, lowest six | dense eigensolve of a scikit-fem pencil (balanced) | relative ≤ 1e-8 | met for the five nonzero modes: ≤ 3.3e-11 (P1, P2). The first mode is at 0 Hz; how to compare it was not registered, and after the first run both values are required below 1e-6 of the largest (post hoc interpretation) |
| M3 residual of every returned pair (M1, M2) | — | ≤ 1e-8 | met |

**V1 reference.** With M = λ + 2μ, k_P = ω/√(M/ρ_s) and k = ω/c, the rod has
u = A cos k_P x + B sin k_P x and the column p = C e^{ik(x−L_s)} + D e^{−ik(x−L_s)}, with
M u′(0) = −1 Pa, M u′(L_s) = −p(L_s), p′(L_s) = ω²ρ u(L_s) and p′ = 0 (rigid) or D = 0
(anechoic) at the end. Lateral rollers on every solid node make the 3D answer exactly 1D.

**V2 reference.** For a spherically symmetric displacement u = u_r(r) e_r, Navier's equation
reduces to d/dr[(1/r²) d(r² u_r)/dr] + k_P² u_r = 0, solved by the spherical Bessel functions
u_r = A j₁(k_P r) + B y₁(k_P r), with σ_rr = M u_r′ + 2λ u_r/r (the radial vibrations of an
elastic sphere; for example K. F. Graff, *Wave Motion in Elastic Solids*, 1975, radial motion of a sphere). The
radial pressure field of the Helmholtz equation is p = C j₀(kr) + D y₀(kr). The four
conditions are σ_rr(0.1) = 0, σ_rr(0.2) = −p(0.2), p′(0.2) = ω²ρ u_r(0.2) and p(0.5) = 1 Pa.
The answer is radial because the geometry, loads and supports are spherically symmetric; the
octant's symmetry planes are rollers for the solid and rigid walls for the fluid. At 3400 Hz
the answer lies between resonances near 2800 Hz and 4350 Hz (max |p| = 1.79 Pa). The
rigid-wall answer differs from it by 153 % in max norm, so the coupling, not the fluid alone,
is tested.

**Unmet criteria.** The registered criteria are unchanged. They are measured and reported in
the tests, not asserted:

- V1's orders. After the results, `solve_acoustic_pressure_3d` alone on the same
  one-cell-across box showed the same first-order rate (3.99e-2, 1.68e-2, 7.75e-3 at
  nx = 32, 64, 128). This is the cross-section error that [3D acoustics](acoustics3d.md)
  already diagnosed for its own tube, so the coupling is not the cause. **Post hoc**, with
  n cells across and 15n along (P1 n = 2, 4, 8; P2 n = 1, 2, 4), the last orders are
  1.70 / 1.87 (anechoic) and 1.89 / 1.84 (rigid) for P1, and 2.96 / 2.96 and 3.45 / 2.90 for
  P2. This does not turn V1 into a pass.
- V1r's P1 orders. V1r stands beside V1 and does not replace it. Refining the cross-section restores the
  P2 orders. The P1 orders are 1.71 to 1.87 (V1 at 2000 Hz: 1.04 to 1.29), and three of the four stay below 1.8, as expected
  before the run for the anechoic end; whether they reach 2 on finer meshes was not measured.
- V2's P1 pressure error (5.85e-2 against 5e-2) and P2 pressure order (1.53). The straight
  facets bound both elements' order on the curved interface.
- The P2 s = 4 solve of V2 takes 6.4 minutes on one thread, so it runs only with
  `OPENPHYSICS_VIBROACOUSTICS3D_FULL=1`, the tier the registration named. By default P2 runs the
  s = 1 → 2 pair with the same thresholds (orders 2.67 / 2.10).

**Size of the part (post hoc, 2026-12-23).** The same problems in the same materials, 2⁻³⁰ to 2¹⁰ times as large
(about 1 nm to 1 km), must agree within 1e-9: they do, for the forced response of V1(b) and for the modes of M1.
Before this check the coupling blocks differed by a factor ω². The forced solve refused every problem tried of about
30 µm and below, and some of 1 mm, as a resonance; the modes returned displacements that were off by 4e-4 at 1 µm.
At the size of the tests, the change moved the forced responses by at most 1.8e-10.

| Change of the answers at the tests' size | Threshold | Result |
|---|---|---|
| forced responses | relative ≤ 1e-9 | met: 1.8e-10 |
| nonzero modes | relative ≤ 1e-9 | **registered, not met**: 2.6e-9. The cause is the error of the earlier answers: against eigenpairs polished with 40 digits they were off by up to 3.1e-9, the present ones by 5.4e-12 |

**Near a resonance (post hoc, 2026-12-23).** V6's rod was solved on the same discrete system with 50 digits (mpmath).
The frequency V6 uses is 8.8e-11 (relative) from the resonance at 2286.6137047899983 Hz. It is refused, as before.
- With 24 and 48 cells, every answer accepted between 1e-15 and 1e-3 from the resonance is right within 1.6e-7
  (1.6e-6 before). Answers are refused from about 1e-9 on (3e-8 before).
- Balanced but without the second solve, answers within 5e-13 of the resonance would have been accepted with errors up
  to 2.1e-3. That is why the second solve was added.
- **Changed behavior near 0 Hz.** The earlier code returned displacements wrong by 120 % for the 1.5 m rod at 1e-4 Hz.
  That is now refused. So is the rod without supports at 0.01 Hz, whose answer was right within 1.9e-4: a refusal is
  preferred to a possibly wrong answer. At 0.02 Hz it is solved (right within 5.3e-5). The message names both causes,
  a resonance or a motion without stiffness near 0 Hz, and what to do: change or raise the frequency, hold the solid,
  or give a fluid face a pressure or an impedance. The displacement of this rod does not grow as F/(ω²m) towards 0 Hz,
  because the enclosed fluid holds it: it stays at 4.5e-10 m for 1 Pa.
- The check starts at 64 eps ‖A⁻¹‖₁ = 1e-4. Just below that, at 3e-4 Hz, the displacement is still off by 6.5e-2 and is
  returned, as before; at 0.01 Hz the error is 3.0e-5 (24 cells) and 5.1e-4 (96 cells).

Tests: `tests/galerkin/test_vibroacoustics3d_rod.py` (V1, V4 on V1(a) and its sign check, V6),
`test_vibroacoustics3d_sphere.py` (V2), `test_crosscheck_skfem_vibroacoustics3d.py` (V3, V4),
`test_vibroacoustics3d_limits.py` (V5), `test_vibroacoustics3d_modes.py` (M1–M3); meshes and closed forms in
`tests/galerkin/vibroacoustics3d_cases.py`.

## Limits

The interface must be conforming: both media share the interface nodes. The geometry is
straight-sided. There is no perfectly matched layer around a vibrating body, no mean flow, no
prestress, and no shell or plate structure. A traction must be constant per tag.
