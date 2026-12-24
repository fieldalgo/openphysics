# Axisymmetric eddy currents and coil impedance

**English** | [한국어](../../locales/ko/pages/packages/galerkin/eddy_current_axisymmetric.md)

New here? Start with the guided example: [First induction heating calculation: a rod in a coil](induction_heating_tutorial.md).

`galerkin.eddy_current_axisymmetric` solves time-harmonic eddy currents in a body of
revolution (the magnetoquasistatic diffusion equation for the hoop vector potential
`A_phi(r, z)`) on conforming P1 triangles of the meridian plane, in SI units, over the full
revolution, and returns the impedance of coaxial coils over conducting plates, cylinders and
rings: eddy-current testing probes, induction heating coils, shielding.

```text
curl((1/mu) curl(A_phi e_phi)) + i omega sigma A_phi e_phi = J_s e_phi
```

`mu = mu0 mu_r`, `B = (B_r, B_z) = (-dA/dz, dA/dr + A/r)`. The conducting bodies are solid
bodies of revolution without a cut, so their hoop electric field is `E_phi = -i omega A_phi`:
they carry induced currents only (no net current, no applied voltage). The sources are
**stranded coils**: named regions with `N` turns whose current `I` is spread uniformly over the
cross-section `S` (`J_s = N I / S`), with no eddy currents of their own. The weak form, the
exact integration of the `A/r` terms and `A_phi = 0` on the axis are those of
[axisymmetric magnetostatics](magnetostatics.md), whose assembly this module reuses.
Displacement current is absent; `mu_r` and `sigma` are real, linear and constant per region.

```python
from galerkin.eddy_current_axisymmetric import coil_impedance_matrix, solve_axisymmetric_eddy_current
```

Public complex values follow `exp(-i omega t)`: the coil impedance is `Z = R - i omega L`. The
solve computes in `exp(+i omega t)` and converts once through `galerkin._conventions`. `R` (Ohm,
the eddy-current loss) and `L` (H) are also returned as real matrices.

## Inputs

| Argument | Meaning |
|---|---|
| `frequency` | `f >= 0` in Hz; a number or 1-D array for `coil_impedance_matrix`, one number for `solve_axisymmetric_eddy_current`. At 0 Hz `R = 0` and `L` is the magnetostatic inductance. |
| `electrical_conductivity` | A region table `{region: sigma in S/m}` with every region: `> 0` in the conducting bodies, `0` in air and in the coils. |
| `coils` | `{name: (selection, turns)}`: a region name, a list of region names or 1-D element ids, and the number of turns `N > 0`. Coils must not share elements. |
| `relative_permeability` | `mu_r > 0`, real: a scalar or a region table (default 1). |
| `prescribed_magnetic_vector_potential` | Flux walls `{tag: 0.0}` on tags of `mesh.boundary_edges` or `mesh.boundary`. Every other exterior edge is natural (zero tangential `H`). Every part of the mesh must touch the axis or a wall. |
| `current` | `solve_axisymmetric_eddy_current`: `{coil: phasor in A}`; a coil not named carries 0 A. |
| `current_density` | `solve_axisymmetric_eddy_current`: an optional impressed hoop current density (A/m², `exp(-i omega t)`, real or complex): a scalar, a region table or a callback `(r, z) -> J` sampled at the edge midpoints. |
| `applied_magnetic_flux_density` | `solve_axisymmetric_eddy_current`: an optional uniform applied field `(0, B_z)` in T, carried by the walls; see [Uniform applied field](#uniform-applied-field). |

The coil voltage is the induced one, `V_k = i omega int_k (N_k / S_k) A_phi 2 pi r dS` per unit
current: the winding wire's own resistance is not modelled (add it to `R`).

## Results

`coil_impedance_matrix` returns a frozen `CoilImpedanceMatrix`: `coils` (names in matrix
order), `frequency` `(F,)` Hz, `impedance` `(F, n, n)` complex Ohm (`Z = R - i omega L`, entry
`(i, j)` the voltage of coil `i` for 1 A in coil `j`), `resistance` and `inductance` `(F, n, n)`
real, Ohm and H.

`solve_axisymmetric_eddy_current` returns a frozen `AxisymmetricEddyCurrentResult`: `mesh`,
`frequency`, nodal `magnetic_vector_potential` (Wb/m, 0 on the axis), element
`magnetic_flux_density` `(B_r, B_z)` (T), element-mean hoop `current_density` (A/m²: the coils'
`N I / S`, the impressed density and the induced `-i omega sigma A`), `current` `{coil: A}`,
`joule_power` (W, the time-averaged induced loss `1/2 int sigma |omega A|^2 dV`), `magnetic_energy`
(J, time-averaged `1/4 int (1/mu) |curl A|^2 dV`), `relative_permeability` and
`electrical_conductivity` per element, and `joule_power_density` (W/m³), the element volume mean of
`1/2 sigma |omega A|^2`, whose volume integral is `joule_power`; it heats the body in
[induction heating](induction_heating.md). Totals are over the full revolution (no `_per_depth` names).

## Formulation

With the axisymmetric reluctivity stiffness `K` of galerkin.magnetostatics, the conductivity
mass `M = int sigma phi_i phi_j 2 pi r` (exact cubic moments) and the coil loads
`F[:, k] = int (N_k / S_k) chi_k phi_i 2 pi r` (exact for P1), the discrete problem is
`(K + i omega M) A = F I` with `A = 0` on the axis and the walls, and the impedance is
`Z = i omega F^T (K + i omega M)^-1 F` (`exp(+i omega t)`): complex symmetric. The loss
`omega^2 A^H M A / 2` and energy `A^H K A / 4` equal `Re(I^H Z I)/2` and `I^H L I / 4` exactly in
the discrete problem.

The matrix is symmetric, `K` positive definite and `M` positive semidefinite. Since 2026-12-24 it is factored in a symmetric
minimum-degree ordering with diagonal pivots, which stores about a third of the entries of the default ordering, and
the solution is refined once with a residual in extended precision where the platform has it (x86 Linux and Intel Macs; not
Windows or Apple silicon). In 600 cases from 0 to 100 MHz with relative permeability up to 1e4 the error of the solve fell from
at most `6.8e-14` to `1.1e-16`; it was not measured where extended precision is missing. A zero pivot, or a solution whose
componentwise backward error `max |A x - b| / (|A| |x| + |b|)` is above `1e-12`, goes back to SciPy's default ordering
with partial pivoting.

## Accuracy

The solver does not certify accuracy. Resolve the skin depth `delta = sqrt(2 / (omega mu sigma))`
of every conducting body (in the validation: element size normal to a surface `<= delta/2`
within `3 delta` of it on the coarsest mesh) and refine. A truncated exterior (flux walls at a
finite box) is part of the model: the coil-over-plate validation below needed a box 40 times the
coil radius before the plate's inductance change stopped moving.

## Uniform applied field

`solve_axisymmetric_eddy_current(..., applied_magnetic_flux_density=(0.0, B_z))` puts the conducting bodies in a uniform axial field, with or
without coil currents (`coils={}`, `current={}` when there is none):

```python
result = solve_axisymmetric_eddy_current(mesh, frequency=50.0, electrical_conductivity={"ball": 5.8e7, "air": 0.0},
                                         coils={}, current={}, prescribed_magnetic_vector_potential={"far": 0.0},
                                         applied_magnetic_flux_density=(0.0, 0.1))
result.joule_power   # W
```

The components are `(B_r, B_z)`, peak phasors in T, real or complex, and `B_r` must be 0. They are the field that would be in the whole mesh if it were vacuum
without currents; the fields and the energy of the result are totals, applied field included.

- Every flux wall holds `A_phi = B_z r / 2` instead of 0. The walls are the far boundary: on the exterior of the mesh, touching no
  conducting region and no magnetic material (`|mu_r - 1| > 1e-4`), or the result would follow the wall. A perfectly conducting wall cannot be combined with an applied field.
- An exterior edge that is neither a wall nor on the axis has zero tangential `H`, so it must lie on a plane `z = constant`; others are refused.
- The wall holds the body's reaction field at 0. For a compact body of radius `a`, magnetic parts included, in air up to the wall the error is about `(a/R)^3`: 1.7 %, 0.21 % and
  0.027 % of the loss of a copper sphere at `delta/a = 0.3` and `R/a` = 4, 8 and 16. For a long cylinder between natural planes it is about `(a/R)^2`.

The potential is linear in `r`, so the elements hold it exactly. The formulation is that of the [planar solver](eddy_current.md#uniform-applied-field).

## Refusals

`ValueError` (`TypeError` for text): a negative, nonfinite or complex frequency; a scalar
conductivity; `sigma < 0`, `sigma != 0` in a coil; `mu_r <= 0` or complex; turns `<= 0`; coils
sharing elements; no coil (impedance); nonzero prescribed potential, unknown tags, a wall only on
the axis, a part of the mesh touching neither the axis nor a wall; JAX/PyTorch values.

With an applied field, also: a value that is not two finite numbers; a missing wall; a wall inside the mesh or touching a conducting region or magnetic material; a natural edge that
is not normal to the field; `B_r != 0`.

## Validation

Cases and criteria were registered before results (pre-registration of 2026-12-07 for the
axisymmetric eddy-current piece). Tests: `tests/galerkin/test_eddy_current_axisymmetric_solver.py`
(meshes and references in `tests/galerkin/eddy_current_axisymmetric_cases.py`),
`test_eddy_current_axisymmetric_result_surface.py`,
`test_crosscheck_skfem_eddy_current_axisymmetric.py`. Each level halves every mesh size.

X-E1, a cylinder of radius `a = 1 mm` (`sigma = 5.8e7 S/m`) in the axial field of a long winding
(`b = 2`, `c = 2.2 mm`, 1 turn per `h = 0.5 mm`, natural boundaries: infinite length, no field
outside), closed form derived in the cases file and checked by finite differences: criteria finest
`<= 2e-3`, order `>= 1.8`, Richardson `<= 2e-4` for `R` and `L`.

| `mu_r`, `delta/a` | `R` finest, order, Richardson | `L` finest, order, Richardson |
|---|---|---|
| 1, 3 | `7.49e-07`, 2.01, `7.0e-09` | `3.19e-06`, 2.00, `6.0e-09` |
| 1, 1 | `1.11e-05`, 2.00, `3.5e-08` | `2.32e-06`, 2.00, `1.7e-09` |
| 1, 0.3 | `7.25e-05`, 2.01, `4.0e-07` | `6.57e-06`, 2.00, `4.5e-09` |
| 1, 0.1 | `5.95e-05`, 2.00, `2.1e-07` | `4.65e-06`, 2.00, `3.9e-09` |
| 100, 3 | `1.60e-03`, 1.99, `7.7e-06` | `7.69e-04`, 2.00, `2.6e-06` |
| 100, 1 | `1.47e-03`, 2.00, `6.5e-06` | `6.64e-04`, 2.00, `1.9e-06` |
| 100, 0.3 | `1.33e-04`, 2.00, `5.4e-07` | `5.16e-05`, 2.00, `2.0e-07` |
| 100, 0.1 | `4.87e-05`, 2.01, `3.5e-07` | `3.05e-05`, 2.00, `3.1e-08` |

X-E3, the manufactured `A = r(1 - r) sin(pi z)` on the unit square with its source, `sigma = 1`:
criteria energy finest `<= 2e-3`, order `>= 1.8`, Richardson `<= 2e-4`; L2 order `>= 1.8`; H1 `>= 0.9`.

| `omega mu0 sigma` | energy finest, order, Richardson | L2 order | H1 order |
|---|---|---|---|
| 1 | `4.43e-4`, 2.00, `2.3e-7` | 2.00 | 1.00 |
| 100 | `3.54e-4`, 2.00, `7.2e-7` | 2.00 | 1.00 |

X-E2(i), a coil (`r` 2–4 mm, `z` 0.5–2.5 mm, 100 turns) over a nonmagnetic plate (`sigma = 3.5e7`,
1 mm thick, or a half-space): `R` and the inductance change `Delta L = L(plate) - L(air)` against the
Dodd–Deeds integral. **Source grade: secondary transcription** — the original (Dodd and Deeds 1968,
ORNL-TM-1987 Eqn 115) was not read; the formula is taken as transcribed in LLNL-TR-830542 (Lehman
et al. 2021, OSTI 1838597, Eqs. 1, 6, 8) and used as a criterion because it agrees with a
reflection coefficient derived independently in the cases file to 1.2e-16 (integrated `Delta Z`;
the threshold, 1e-10, was fixed before results). Criteria: finest `R`, `Delta L` within `5e-3`;
doubling the box changes them by `<= 1e-3`. Flux walls at a 160 mm box, checked against 320 mm.

| plate, `delta/c` | `R` error | `Delta L` error | box 320 mm: change in `R`, `Delta L` |
|---|---|---|---|
| 1 mm, 3 | `2.36e-4` | `6.20e-4` | `7.5e-7`, `2.8e-4` |
| 1 mm, 1 | `1.52e-4` | `7.28e-5` | `1.7e-8`, `3.3e-5` |
| 1 mm, 0.3 | `3.01e-4` | `7.28e-5` | `1.1e-8`, `2.3e-5` |
| half-space, 3 | `7.64e-4` | `4.18e-5` | `2.2e-7`, `1.2e-4` |
| half-space, 1 | `4.18e-4` | `2.35e-5` | `2.2e-8`, `3.4e-5` |
| half-space, 0.3 | `2.71e-4` | `1.09e-4` | `1.1e-8`, `2.3e-5` |

| Check | Criterion | Measured |
|---|---|---|
| loss and energy vs impedance forms; two coils: `Z` symmetric, `R`, `L` eigenvalues | `1e-10`, `1e-12`, `>= 0` | pass (0 Hz, 3 kHz, 30 kHz) |
| X-E4: 0 Hz `L` vs `galerkin.magnetostatics.inductance_matrix` × `N^2`, same mesh | `<= 1e-10` | pass (cylinder with `mu_r = 100`, coil over plate) |
| X-E5: scikit-fem P1 axisymmetric forms, same mesh (`A/r` by quadrature) | `<= 1e-10` | `1.4e-12` (`9.2e-11` with a single order-19 rule, `1.9e-13` with 8 × 8 subtriangles) |

**Post hoc choices** (made after the results; criteria unchanged): X-E1 uses five levels — with four, the `mu_r = 100`
cylinder at `delta/a` = 3 and 1 missed the finest bound in `R` and `L` (table below). X-E2 uses a 160 mm box — the first, 40 mm, failed the truncation check (`Delta L` moved by
`1.5e-3` to `2e-2` on doubling; at `delta/c = 3` its error was `2.2e-2`). The scikit-fem reference
integrates on 4 × 4 subtriangles; with the single order-19 rule it already passed (`9.2e-11`), so this is a
post-result improvement of the reference only.

**Registered, not met** (measured and reported, not asserted; the post hoc gates above pass and are
the ones the tests assert). X-E1 on the registered four levels, `mu_r = 100` at `delta/a` = 3 and 1:
registered, not met: `R` 6.39e-3 and 5.88e-3 > 2e-3, `L` 3.07e-3 and 2.65e-3 > 2e-3:

| `mu_r`, `delta/a` | `R` finest, order, Richardson | `L` finest, order, Richardson |
|---|---|---|
| 100, 3 | `6.39e-3` (> 2e-3), 1.98, `1.3e-4` | `3.07e-3` (> 2e-3), 1.99, `4.2e-5` |
| 100, 1 | `5.88e-3` (> 2e-3), 1.98, `1.1e-4` | `2.65e-3` (> 2e-3), 1.99, `3.0e-5` |

(the other X-E1 cases pass on four levels too.) X-E2 with the registered-design 40 mm box: registered,
not met: the `Delta L` change on doubling to 80 mm is 1.46e-3 to 1.97e-2 > 1e-3, and the `Delta L` error
at `delta/c = 3` is 2.22e-2 (1 mm plate) and 8.20e-3 (half-space) > 5e-3. Finest level,
`Delta L` (`R` passes: errors `<= 8.4e-4`, box change `<= 5.8e-4`):

| plate, `delta/c` | `Delta L` error | change on doubling to 80 mm |
|---|---|---|
| 1 mm, 3 | `2.22e-2` (> 5e-3) | `1.97e-2` (> 1e-3) |
| 1 mm, 1 | `2.47e-3` | `2.14e-3` (> 1e-3) |
| 1 mm, 0.3 | `1.71e-3` | `1.46e-3` (> 1e-3) |
| half-space, 3 | `8.20e-3` (> 5e-3) | `7.29e-3` (> 1e-3) |
| half-space, 1 | `2.49e-3` | `2.19e-3` (> 1e-3) |
| half-space, 0.3 | `1.75e-3` | `1.46e-3` (> 1e-3) |


Report only: X-E2(ii), the same coil over a `mu_r = 100` plate (no source formula with
permeability was available):

| plate, `delta/c` (`delta` with `mu_r = 100`) | `R`: galerkin vs refsol (relative) | `Delta L`: galerkin vs refsol (relative) |
|---|---|---|
| 1 mm, 3 | `3.0590e-06` vs `3.0631e-06` (-1.3e-03) | `1.4612e-05` vs `1.4610e-05` (+1.6e-04) |
| 1 mm, 1 | `2.3847e-04` vs `2.3857e-04` (-4.2e-04) | `1.4523e-05` vs `1.4522e-05` (+5.5e-05) |
| 1 mm, 0.3 | `1.1222e-02` vs `1.1219e-02` (+2.9e-04) | `1.2662e-05` vs `1.2662e-05` (+2.7e-06) |

(160 mm box, level 3; refsol.eddy_current_axisymmetric includes permeability. Not judged.)

### Applied field

Registered on 2026-12-22 together with the [planar cases](eddy_current.md#applied-field), with the same criteria and the same reservation: most
were chosen after a prototype had been measured. Closed forms of the truncated domain (sphere and shell 0.8 to 1 mm: wall sphere at 4a; infinite cylinder: wall at 3a);
finest relative error, last order, Richardson error:

| Case | `mu_r`, `delta/a` | loss | energy change |
|---|---|---|---|
| sphere | 1, 3 | `-2.49e-4`, 2.00, `8.1e-8` | `-2.28e-3`, 1.98, `3.7e-5` |
| sphere | 1, 1 | `-1.72e-4`, 2.00, `4.1e-7` | `-1.35e-3`, 2.00, `3.6e-6` |
| sphere | 1, 0.3 | `3.38e-4`, 2.01, `2.9e-6` | `-9.30e-5`, 2.01, `7.0e-7` |
| sphere | 1, 0.1 | `3.70e-4`, 2.01, `2.1e-6` | `-8.89e-8`, 2.54, `5.3e-8` |
| sphere | 50, 1 | `-4.11e-3`, 1.98, `9.1e-5` | `-2.08e-3`, 1.98, `3.9e-5` |
| sphere | 50, 0.3 | `-8.70e-4`, 2.00, `3.3e-6` | `-5.21e-4`, 2.00, `2.2e-6` |
| sphere | 50, 0 Hz | no loss | `-2.08e-3`, 1.98, `3.9e-5` |
| spherical shell | 1, 1 | `-2.45e-4`, 2.00, `1.1e-7` | `-5.21e-4`, 2.00, `5.1e-7` |
| spherical shell | 1, 0.3 | `6.47e-5`, 2.00, `1.1e-7` | `-2.07e-4`, 2.00, `8.4e-8` |
| infinite cylinder | 1, 3 | `6.06e-7`, 2.01, `3.6e-9` | `-2.78e-4`, 2.01, `2.1e-6` |
| infinite cylinder | 1, 1 | `4.48e-5`, 2.01, `2.8e-7` | `-2.37e-4`, 2.01, `1.9e-6` |
| infinite cylinder | 1, 0.3 | `2.98e-4`, 2.01, `2.9e-6` | `6.33e-5`, 2.00, `6.2e-8` |
| infinite cylinder | 1, 0.1 | `2.59e-4`, 2.01, `1.6e-6` | `3.03e-5`, 2.00, `4.4e-8` |
| infinite cylinder | 50, 0.3 | `1.43e-4`, 2.00, `6.3e-7` | `-2.95e-5`, 1.96, `1.0e-6` |

| Check | Criterion | Measured |
|---|---|---|
| F1, F17 vacuum: `B` equals the applied complex field | `<= 1e-11`, `<= 1e-12` | `4.4e-15` |
| F7 order of the wall's effect in `R`, sphere, `R/a` 4, 8, 16 | 3 ± 0.15 | 3.02, 3.02 |
| F13 scikit-fem P1 forms, same mesh, sphere (`A/r` by quadrature) | `<= 1e-10` | `2.1e-12` |
| F15 half sphere on a natural plane, twice its loss against the whole | `<= 1e-3` | pass |
| F16 coil current and field superpose (not measured before the registration) | `<= 1e-11` | `5.8e-15` |

## Limits

- P1, NumPy only; no JAX/PyTorch derivatives; linear media.
- Bodies of revolution without a cut carry induced currents only: voltage-driven rings, axial
  currents (`H_phi` problems) and net-current massive conductors are outside the scope.
- Stranded coils only; the winding's own resistance, proximity losses inside the winding and the
  turn-to-turn capacitance are not modelled.
- Magnetoquasistatic: no displacement current or radiation. The truncated exterior is part of the
  model.
