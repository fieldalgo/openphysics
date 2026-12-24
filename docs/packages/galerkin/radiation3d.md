# Radiated fields in 3D: far field, radiated power and the field at a distance

[한국어](../../locales/ko/pages/packages/galerkin/radiation3d.md)

`galerkin.radiation3d` turns a 3D time-harmonic Whitney field into what radiates from it:

- the far-field pattern E_θ, E_φ;
- the radiated power and the directivity;
- the free-space electric field at a given distance, for example at 3 m.

It takes the field as the edge line integrals of `EdgeSpace3D(mesh)`. These are the
`electric_field_line_integral` of [`galerkin.maxwell3d`](maxwell3d.md) and of the
edge-current drive below. Amplitudes follow galerkin's public convention exp(−iωt),
μ_r = 1, SI units. The absorbing boundaries of `maxwell3d` are not changed.

## API

- `far_field_pattern_3d(mesh, field, *, frequency, enclosed, relative_permittivity=1.0,
  directions, polar_points=32)` returns `FarFieldPattern3DResult` with these fields:
  - `directions`: the unit vectors you passed, (N, 3);
  - `far_field` (V): F = lim r e^(−ik0 r) E, (N, 3) Cartesian, with its phase referred to
    the coordinate origin;
  - `far_field_theta`, `far_field_phi` (V): the components of F on θ̂ and φ̂ of each
    direction. θ is measured from +z and φ from +x; on the z axis φ = 0;
  - `radiated_power` (W): the integral of |F|²/(2η0) over the sphere. It uses
    `polar_points` Gauss–Legendre nodes in cos θ and 2·`polar_points` uniform nodes in φ;
  - `directivity`: 4π|F|²/(2η0 P_rad) in each direction.

  The radiation intensity is U = |F|²/(2η0) in W/sr.
- `radiated_electric_field_3d(mesh, field, *, frequency, enclosed,
  relative_permittivity=1.0, points)` returns `RadiatedElectricField3DResult`, with
  `points` (m) and `electric_field` (N, 3) in V/m. This is the field that the sources
  inside S radiate into unbounded vacuum, from the full dyadic Green's function, not the
  far-field approximation. Reflections from the mesh's truncation are not part of it.
- `solve_edge_current_3d(mesh, *, frequency, relative_permittivity, current,
  absorbing_faces=None)` returns `EdgeCurrentField3DResult`, with
  `electric_field_line_integral` (V), `electric_field` (V/m) at the centroids and
  `input_power` (W). It is a drive for validating and using the radiated-field functions,
  **not a general source model**. Each entry of `current` (A) is a uniform filament along
  one mesh edge, from the lower to the higher node id. `current` has shape (num_edges,),
  or (num_edges, K) to drive K columns with one factorization.
  - The operator is that of `maxwell3d` without ports, on Whitney edges. Absorbing faces
    carry the first-order Silver–Müller condition; other exterior faces are perfect
    conductors.
  - The load is iωμ0 I_e, since ∫_f W_e·dl = δ_ef.
  - `input_power` = −½ Re Σ_e x_e conj(I_e).
  - A current on a conductor edge is refused.

Arguments:

- `field` is the (num_edges,) line-integral array, or a result that has
  `electric_field_line_integral` of that shape.
- `frequency` must be the solve's frequency.
- `enclosed` is a boolean (num_tets,) mask or a list of region names. It marks the
  tetrahedra inside the equivalence surface S, which is the set of faces between enclosed
  and other tetrahedra. Every source and scatterer must be enclosed.
- `relative_permittivity` is given as to the solve. The tetrahedra outside S that touch it
  must be vacuum.

The following inputs are refused:

- an empty S, or every tetrahedron enclosed;
- a node of S on the exterior boundary. Enclosed tetrahedra may touch it inside S, for
  example a scatterer's conductor faces;
- a tetrahedron that is outside S, touches it, and is not vacuum;
- a field of the wrong length, or one that is not finite;
- directions that are not unit vectors;
- points inside the box of the enclosed tetrahedra grown by the longest edge of the outer
  layer;
- text or booleans where numbers are expected.

**Whitney fields only.** The criteria below were run with Whitney (element order 1)
fields. The line integrals of an `element_order=2` result have the same length, so they
cannot be told apart and are not refused. Their accuracy here is not validated: the
consistent flux below uses the Whitney equations.

Limitations:

- The space outside S is free space. A ground plane (images) or a medium outside S is not
  modeled.
- There is no conductor loss in `maxwell3d`. Losses come from complex permittivity only.

## Method

On S, with outward normal n, the equivalent currents are J = n×H and M = −n×E, where
H = ∇×E/(iωμ0). Outside S they radiate

- E_p(r) = ∫_S (n×H)·[iωμ0 𝔾(r, r′) p] + (n×E)·[p × ∇_r G(r − r′)] dS′,
  with G = e^(ikR)/(4πR) and 𝔾 = (I + ∇∇/k²) G;
- the far field F = (ik/4π)[η0 A_⊥ + r̂ × B], with A = ∫_S (n×H) e^(−ik r̂·r′) dS′ and
  B = ∫_S (n×E) e^(−ik r̂·r′) dS′.

Every output is therefore a sum of surface functionals ∫_S (n×H)·w dS and
∫_S (n×E)·v dS with smooth w and v. Each is evaluated as a volume integral over the outer
layer L, the non-enclosed tetrahedra that contain an edge of S. It uses the discrete
extension F = Σ_{e⊂S} c_e W_e with c_e = ∫_e w·dl. The coefficients are in closed form for
the plane-wave kernels and use 8-point Gauss–Legendre for the Green kernels.

- ∫_S (n×∇×E)·F dS = ∫_L (∇×E·∇×F − k0² E·F) dV. This is the consistent flux: it uses the
  discrete equations of the edges of S, so no one-sided curl trace is taken.
- ∫_S (n×E)·F dS = −∫_L (∇×E·F − E·∇×F) dV.

The element integrals are exact. The functional error is O(h²).

For impressed currents inside S, the reflection from the absorbing boundary is a
source-free field in the domain. Its equivalent currents radiate nothing outside S, so the
far field does not depend on the boundary distance, but the input power does.

## Validation

The criteria were registered before the code was measured. Name and API amendments, the
dropped intensity field and the place of the S-boundary refusal were also fixed before
measuring.

One error was corrected before any comparison was judged: a derivation error in the
sign of the consistent-flux identity. The first runs used −∫_L(…), so the J part entered
with the wrong sign; Green's identity gives +∫_L(…). Fixing it is a correction of the
derivation, not a tuning of the method. The runs before the fix, at n = 6 and 12, gave
the following (see the results table for the values after the fix):

| | D: e | D: P_rad error | D: directivity error | L: e | L: P_rad error | L: directivity error |
|---|---|---|---|---|---|---|
| before the fix, n = 6 | 1.23 | 0.549 | 7.27e-2 | 1.12 | 0.538 | 5.71e-2 |
| before the fix, n = 12 | 1.22 | 0.557 | 7.48e-2 | 1.11 | 0.546 | 5.36e-2 |
| after the fix, n = 6 | 8.30e-3 | 5.59e-3 | 5.0e-5 | 1.51e-2 | 1.93e-2 | 1.46e-3 |
| after the fix, n = 12 | 2.15e-3 | 1.70e-3 | 2.0e-4 | 3.89e-3 | 5.00e-3 | 3.4e-4 |

**Cases.** The wavelength is 1 m, at f = c0/1 m.

- **D:** a uniform 1 A filament on the z axis from z = −0.1 m to 0.1 m (0.2λ).
- **L:** a uniform 1 A square loop of side 0.2 m in z = 0.
- **Meshes:** Kuhn boxes [−L/2, L/2]³, all six faces absorbing.
  - Convergence: L = 0.6 m with n = 6, 12, 18 cells per side (h = λ/10, λ/20, λ/30;
    1 854, 13 428 and 43 794 edges).
  - Distance: 0.1 m cells with L = 0.6, 0.8, 1.4 and 1.8 m.
- **Surfaces:** S_A has centroid max-norm < 0.2 m. S_B has centroid radius < 0.26 m, a
  staircase sphere.

**References.**

- The exact far field of uniform-current segments, (iωμ0/4π)(N − (N·r̂)r̂), with a sinc
  factor per segment.
- The exact power, by a 200 × 400 rule of that closed form: 15.3743 W for D and 22.4183 W
  for L. The small-size formulas 80π²(l/λ)² and 320π⁴(A/λ²)² give 15.79 W and 24.94 W.
- The finite-distance field: the textbook dipole field (with its 1/r, 1/r² and 1/r³ terms),
  integrated along the segment with 200-point Gauss–Legendre.

The pattern error e is the relative L2 norm of the complex vector F − F_exact. It is taken
over the 16 × 32 Gauss–Legendre (cos θ) × uniform (φ) grid.

`tests/galerkin/test_radiation3d.py` asserts every criterion as registered.

| Id | Criterion | Gate | Result |
|---|---|---|---|
| A1 | edge-current matrix vs the maxwell3d terms (curl-curl, mass, Silver–Müller), n = 6 and 12 | same pattern, ≤ 1e-14 | met |
| A2 | zero current gives an exactly zero field; doubled current gives a doubled field | exact; ≤ 1e-13 | met |
| A3 | `input_power` > 0, every D/L run | > 0 | met |
| C1 | D: e at n = 18; order 12 → 18 | ≤ 1.0e-2; ≥ 1.6 | met: 9.64e-4; 1.98 |
| C2 | D: P_rad relative error at n = 18; order 12 → 18 | ≤ 1.0e-2; ≥ 1.6 | met: 7.83e-4; 1.91 |
| C3 | D: directivity at (90°, 0), n = 18 | ≤ 1.0e-2 | met: 1.08e-4 |
| C4 | L: e at n = 18; order 12 → 18 | ≤ 2.0e-2; ≥ 1.6 | met: 1.74e-3; 1.98 |
| C5 | L: P_rad relative error at n = 18 | ≤ 2.0e-2 | met: 2.24e-3 |
| S1 | S_A vs S_B at n = 18, pattern / P_rad (D; L) | ≤ 5.0e-3 each | met: 1.39e-3 / 9.6e-4; 1.44e-3 / 1.0e-3 |
| N1 | D, n = 18: E at 1 m and 3 m in (θ, φ) = (90°, 0), (45°, 30°), (20°, 200°) | ≤ 1.0e-2 | met: at most 3.36e-3 |
| N2 | D, n = 18: r e^(−ikr) E(1000 m) vs F, same directions | ≤ 1.0e-3 | met: at most 8.91e-4 |
| E1 | \|P_in − P_loss − P_abc\| / P_in, every run (bookkeeping identity) | ≤ 1e-9 | met: at most 1.9e-14 |
| E2 | D with ε_r = 2 + 0.5i in a shell, L = 1.8 m: \|P_in − P_loss − P_rad\| / (P_in − P_loss) | ≤ 5.0e-2 | met: 2.28e-2 |
| B1 | D, g(L) = \|P_in − P_rad\|/P_rad: max(g(1.4), g(1.8)) ≤ 0.5 max(g(0.6), g(0.8)) | as stated | **B1 registered, not met (2026-12-18)**: 0.0435 > 0.0370; printed, not asserted |
| B2 | D: far field at L = 0.6 vs 1.8 m | ≤ 1.0e-2 | met: 2.38e-3 |
| R | refusals; a mesh with a conductor hole inside S is accepted (amended before measuring) | as listed | met |

Reported:

- **Orders 6 → 12:** D, e 1.95 and P_rad 1.72; L, e 1.95 and P_rad 1.95.
- **S1 at n = 12:** D 2.47e-3 / 9.8e-4; L 2.56e-3 / 1.33e-3.
- **N2:** the gap equals that of the exact field at 1000 m (8.90e-4 at most). It is the
  physical 1/(kr) remainder, not an error of the method.
- **B1 registered, not met (2026-12-18):** max(g(1.4), g(1.8)) = 0.0435 >
  0.5·max(g(0.6), g(0.8)) = 0.0370, with g = 0.0307, 0.0741, 0.0435 and 0.0243 at L = 0.6,
  0.8, 1.4 and 1.8 m. The test prints the registered inequality and does not assert it; the
  verdict is recorded as not met, not relaxed. It asserts the four measured g values instead,
  as a post hoc pin of the measured values, not the B1 gate (relative tolerance 1e-6, six
  orders above the rounding differences between BLAS kernels).
  - g follows the phase of the first-order boundary reflection at the source, not a
    monotone decay. Its envelope falls but it oscillates, so the registered 2:1 form was
    not met.
  - P_in differs from the exact power by 2.5 %, 8.0 %, 3.8 % and 1.8 %.
  - The far-field pattern error stays at 8.3e-3–9.5e-3 for every L. As expected, the far
    field does not depend on the boundary distance (B2).
- **E2 powers:** P_in 23.48 W, P_loss 11.09 W, P_abc 12.39 W, P_rad 12.10 W.
- **Cost:** at n = 18 (43 794 edges), the factorization took 23 s and the process peaked
  at 1.8 GB. One far-field pattern with its power grid took 25–50 s.

### Causes of the B1 miss (study after the results)

A study after the results tested the stated cause with rules fixed before the runs
(`studies/radiation3d_unmet_causes.py b1`). Both BLAS kernels give the same numbers. The cause is confirmed:
g is the reflection of the first-order condition, whose phase at the source turns with the round trip kL.

- g does not fall with h, so it belongs to the first-order condition, not to the mesh. g at the finest mesh
  is 0.887 of its value at 0.1 m for L = 0.6 m (n = 6, 12, 18) and 1.348 of it for L = 0.8 m (n = 8, 16, 24).
  The rule asked for at least 0.5; at most 0.35 would have pointed to the mesh.
- At 0.1 m cells, the signed (P_in − P_rad)/P_rad for L = 0.6, 0.8, …, 2.0 m is +3.07e-2, −7.41e-2,
  −4.18e-3, +5.39e-2, +4.35e-2, +2.42e-2, +2.43e-2 and +2.91e-2.
  - An oscillation with the phase kL fixed, c0 + (a cos kL + b sin kL)/L², fits these values with
    R² = 0.941. Its residuals are +4.1e-3, −1.0e-2, +3.0e-3, −6.8e-4, −1.5e-2, −4.3e-3, +1.4e-2 and +9.3e-3.
    With 1/L in place of 1/L², R² is 0.762.
  - A monotone c0 + c1/L gives R² = 0.130.
  - The rule asked for at least 0.9 for the oscillation and at most 0.5 for the monotone fit.
- Next action: a boundary-distance criterion for the first-order condition samples L over at least one
  wavelength and bounds the envelope; the reflection itself is measured with the layer (P1).

### Case M: a perfectly conducting sphere

The gates M1–M3 were registered with the rest. The S-boundary refusal was moved to S
itself before any case-M value existed: the sphere is a hole in the mesh, so its
conductor faces are exterior faces inside S.

- **Scatterer:** a sphere of radius a = 1/(2π) m (ka = 1) in the incident field
  x̂ e^(ik0 z) V/m.
- **Mesh:** Gmsh (the pinned wheel) meshes the ball of radius R_out minus the ball a.
  The size is a/5 within 0.05 m of the sphere and rises linearly to 0.1 m at 0.25 m.
  The outer sphere is absorbing and the inner sphere a perfect conductor.
- **Unknown:** the scattered field. On the sphere's edges x_e = −∫_e E_inc·dl, in closed
  form. The operator is the edge-current solve's.
- **S:** the tetrahedra with centroid radius < 0.3 m.
- **Reference:** the Mie series of `tests/galerkin/mie_pec_series.py` (SciPy, n ≤ 20). It
  is checked against stored miepython 3.4.0 (MIT) values: the amplitudes S1, S2 at 18
  angles and Q_sca agree to 1e-10 (M4, `test_reference_mie_pec.py`). σ_sca is
  2η0 P_rad for an incident field of 1 V/m.

`tests/galerkin/test_radiation3d_mie.py` asserts M1–M3.

| Id | Criterion | Gate | Result |
|---|---|---|---|
| M1 | pattern error e vs Mie, R_out = 0.9 m | ≤ 1.0e-1 | met: 3.46e-2 |
| M2 | \|σ_sca − σ_Mie\| / σ_Mie, R_out = 0.9 m | ≤ 1.0e-1 | met: 3.20e-2 |
| M3 | e(0.9) ≤ 0.8 e(0.5) | as stated | met: 3.46e-2 ≤ 5.79e-2 |
| M4 | the test series vs stored miepython | ≤ 1e-10 | met |

Reported:

| R_out (m) | sphere / far size (m) | tetrahedra | edges | e | σ error | σ_ext / σ_sca |
|---|---|---|---|---|---|---|
| 0.5 | a/5 / 0.1 | 10 791 | 13 686 | 7.24e-2 | 1.30e-1 | 0.909 |
| 0.7 | a/5 / 0.1 | 14 786 | 18 907 | 7.29e-2 | 8.65e-2 | 1.045 |
| 0.9 | a/5 / 0.1 | 22 273 | 28 339 | 3.46e-2 | 3.20e-2 | 1.027 |
| 0.7 | a/4 / 0.125 | 7 967 | 10 366 | 1.15e-1 | 1.61e-1 | 1.039 |
| 0.7 | a/6 / 0.083 | 25 120 | 31 651 | 5.64e-2 | 5.48e-2 | 1.048 |

- Observation, not a gate: e is not monotone over 0.5 > 0.7 > 0.9 m (7.24e-2, 7.29e-2,
  3.46e-2); it does not fall from 0.5 to 0.7 m. The scatterer's response to the boundary
  reflection oscillates with R_out, as B1 does for the dipole.
- σ_ext is from the optical theorem, (4π/k) Im(x̂·F(ẑ)). It is a consistency check: σ_ext
  = σ_sca for a lossless sphere.
- The mesh hashes are order-free (as in `maxwell3d`) and printed by the test. Their first
  16 hex digits are 57400899020e3d80, af4fbced453a3447, 3d3bb0b5b339f353, 405c4ecb08b3ae96
  and 9d924d8413663492, in table order.
- **Cost:** M1–M2 took 287 s, M3 108 s and the reported refinement 403 s (one process,
  meshes cached between tests).

## Perfectly matched layer

`solve_edge_current_3d(..., pml=PMLBox(...))` uses the Cartesian layer of
[`maxwell3d`](maxwell3d.md#perfectly-matched-layer) on Whitney edges. The equivalence surface S and its
outer layer of tetrahedra must lie in the layer's inner box; `far_field_pattern_3d` and
`radiated_electric_field_3d` are unchanged and do not check this. Adding the layer left the results of
`pml=None` bit-identical; since the factorization of 2026-12-23 they agree within the registered 1e-10
on well-conditioned problems. In a box of about 1/1000 of a wavelength they differ by 2.6e-9, and by more than 1e-6 at lower
frequencies, where both are inaccurate by as much.

**Validation** (registered before the layer was written). Case D in the inner box [−L/2, L/2]³ with a
layer of d = 0.3 m on six sides, σ_max = 3c ln(10⁶)/(2d) (continuous normal-incidence reflection 1e-6),
outer faces perfect conductors, 0.1 m cells unless stated; g = |P_in − P_rad|/P_rad with P_rad from the
far field on S_A, as above. The baseline is the first-order condition above (g = 0.0307 and 0.0741 at
L = 0.6 and 0.8 m). `tests/galerkin/test_radiation3d_pml.py` and `test_radiation3d_pml_mie.py` assert
the met rows and print the others.

| Id | Criterion | Gate | Result |
|---|---|---|---|
| P1 | g at L = 0.6, 0.8, 1.0 m | ≤ 0.0122 each; ≤ half the first-order g at 0.6, 0.8 | met: 9.98e-3, 1.16e-2, 7.07e-3 |
| P2 | spread (max − min)/mean of P_in over L = 0.6, 0.8, 1.0 m | ≤ 5e-3 | **P2 registered, not met (2026-12-19)**: 2.17e-2 |
| P3 | L = 0.6 m, 0.05 m cells (102 024 edges): P_in error vs 15.3743 W; g | ≤ 5e-3; ≤ half of g at 0.1 m | met: 1.07e-3; 6.52e-4 (9.98e-3 at 0.1 m) |
| P4 | far-field error e, L = 0.6 m; vs the first-order far field | ≤ 1.0e-2; ≤ 5e-3 | met: 9.18e-3 (first-order 8.31e-3); 2.10e-3 |
| P5 | \|P_in − P_layer\|/P_in, P_layer from the layer's quadratic form | ≤ 1e-9 | met: at most 3e-14 |
| M1p | case M in a box with inner half side h = 0.45 m and the layer: e | ≤ 3.46e-2 | **M1p registered, not met (2026-12-19)**: 7.72e-2 |
| M2p | σ_sca error, h = 0.45 m | ≤ 3.20e-2 | **M2p registered, not met**: 1.43e-1 |
| M3p | h = 0.6 m: e; σ_sca error | ≤ 3.46e-2; ≤ 3.20e-2 | **M3p registered, not met**: 6.75e-2; 5.64e-2 |

Reported:

- P_in at L = 0.6, 0.8, 1.0 m is 15.4406, 15.1082 and 15.3916 W (errors 0.43 %, 1.7 % and 0.11 %;
  first-order 2.5 % and 8.0 % at 0.6 and 0.8 m). The tests pin these values post hoc, not the P2 gate.
- Layer strength, L = 0.6 m: g = 3.9e-3, 8.8e-3, 1.0e-2 and 1.1e-2 for normal-incidence targets
  1e-2, 1e-4, 1e-6 and 1e-10.
- Post hoc, not registered: the P_in spread stays 1.8–2.8 % for targets 1e-2 to 1e-4, and is 1.5e-2
  and 6.5e-3 for d = 0.5 and 0.7 m, while the P_in error grows to 2.5 %. At 0.1 m cells P_in carries
  the discretization error of the source itself, so it is a weak measure of the layer's reflection;
  at 0.05 m cells the P_in error is 1.07e-3 (P3).
- Case M: the far fields of h = 0.45 and 0.6 m differ by 6.0e-2, so the layer of three 0.1 m cells
  still reflects at this mesh; the first-order sphere at R_out = 0.9 m gave 3.46e-2. Meshes 25 627 and
  38 442 tetrahedra; order-free hashes 0b20149494c48b96 and 1cb74629ee9c1f6a (first 16 hex digits).
- Injected defect: corners taking only the largest stretching fails P1 (g up to 5.3e-2) and P2.
- **Cost:** with SuperLU's symmetric mode, 2 s for the 1.2 m box at 0.1 m cells (partial pivoting:
  19 s and 3.7 times the fill), with partial pivoting as the fallback on a zero pivot or a failed check, as in
  [Driven 3D time-harmonic electric field](maxwell3d.md); P1–P5 at 0.1 m cells about 90 s; P3 201 s; case M 26 s.

**Causes of the P2 and M1p–M3p misses (study after the results).** Rules were fixed before the runs
(`studies/radiation3d_unmet_causes.py p2` and `m`). Both BLAS kernels give the same numbers.

- **P2: not established.** The source's own discretization is ruled out as the cause of the spread.
  - The tetrahedra with centroid max-norm below 0.35 m are the same 1 764 in the three boxes, so the source's
    discretization cannot differ between them. The sentence above about the source's discretization error
    holds for the P_in error, not for the spread.
  - The two remaining readings were not separated. As the layer's target falls from 1e-2 to 1e-6, the spread
    goes 2.81e-2, 1.82e-2 and 2.17e-2. Its ratio, 0.772, lies between the rule's 0.5 (the continuous layer
    reflects) and 0.8 (a discretization effect).
  - At 0.05 m cells, the L = 1.0 m box needed more than the 12 GB set beforehand and was stopped. The
    L = 0.6 and 0.8 m boxes give P_in = 15.3579 and 15.2932 W (peaks 5.4 and 11.5 GB), 4.2e-3 apart; at
    0.1 m cells the same pair is 2.2e-2 apart.
  - Next action: the spread at 0.05 m cells over L = 0.6, 0.8 and 1.0 m, which needs more than 12 GB with
    the direct solve.
- **M1p–M3p: not established; both the layer and the sphere mesh contribute.**
  - Thickening the layer from 0.3 to 0.7 m at the same cells lowers e to 0.586 (h = 0.45 m) and 0.682
    (h = 0.6 m) of its value. For d = 0.3, 0.5 and 0.7 m, e is 7.72e-2, 5.10e-2 and 4.53e-2 at h = 0.45 m,
    and 6.75e-2, 4.83e-2 and 4.60e-2 at h = 0.6 m.
  - The far fields of the two boxes then agree to 2.8e-3 (1.0e-2 at d = 0.5 m, 6.0e-2 at d = 0.3 m), so the
    thicker layer removes the dependence on the box.
  - Refining the sphere region at d = 0.3 m lowers e to 0.838 of its value: 7.72e-2, 6.92e-2 and 6.47e-2 for
    sizes a/5, a/6 and a/7 near the sphere, with 0.1 m far from it.
  - That ratio lies between the rule's bounds: 0.85–1.15 would have meant the layer alone, and at most 0.8
    the mesh alone.
  - At d = 0.7 m, e (4.5e-2 and 4.6e-2) and the σ_sca errors (6.4e-2 and 6.3e-2) remain above the gates.
    The gates copy the best first-order point (3.46e-2 at R_out = 0.9 m), which lies on an oscillating
    sequence.
  - Next action: a layer of 0.7 m with a finer sphere mesh, judged against a gate set from the sphere mesh's
    own convergence, not from one first-order point.

## Limits

- **Give a perfectly matched layer at least 6 cells through its thickness, and compare two box sizes.** With fewer, expect 5 to 15 % in a
  scattering cross-section or an input power. The sphere of case M (h = 0.45 m, 0.1 m cells) has a σ_sca error of 14 %, 8.8 %, 7.8 %, 6.8 %
  and 6.4 % with layers 3, 4, 5, 6 and 7 cells thick; part of the last values is probably the sphere's own mesh, so 6 cells alone do
  not promise 5 %. A dipole's input power in a 0.4 m box differs from its value with 8 cells by 7.6 %, 1.6 % and 0.8 % with 3, 5 and 6 cells
  in the same 0.3 m layer. In 0.6 and 0.8 m boxes its far field changed by less than 0.1 % from 3 to 8 cells: a good far field says nothing about the input power.
- `AbsorbingLayerWarning` (in `galerkin.maxwell3d`) names the side and the count when a layer has fewer than about 6 cells; the result is not
  changed. A graded layer counts by its largest cells: six cells of which the outermost takes half the layer count as 2. On a
  Gmsh mesh the count is in cells of the size asked for (measured on layers of 3 to 7 cells). A side whose tetrahedra cross the face of the inner box is not judged: align the mesh with it.
- Whitney fields only, one frequency per solve, vacuum outside the equivalence surface.
