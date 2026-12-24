# 2D eddy currents and series impedance

**English** | [한국어](../../locales/ko/pages/packages/galerkin/eddy_current.md)

`galerkin.eddy_current` solves planar time-harmonic eddy currents (the magnetoquasistatic
diffusion equation) on conforming P1 triangles, in SI units, per metre of depth, and
returns the series impedance per metre of long parallel conductors at each frequency:
the skin and proximity effects of a transmission line's metal.

```text
-div((1/mu) grad A_z) + i omega sigma A_z = sigma E_k      in conductor k
-div((1/mu) grad A_z)                     = 0               outside the conductors
I_k = int_k sigma (E_k - i omega A_z) dS                    prescribed for every conductor
```

`A_z` is the out-of-plane vector potential (Wb/m), `B = (dA/dy, -dA/dx)`, `mu = mu0 mu_r`
with `mu0 = scipy.constants.mu_0`, and `E_k` is one unknown constant per conductor: the
longitudinal electric field, which is the voltage drop per metre of that conductor. The
current density is `J_z = sigma (E_k - i omega A_z)`. Displacement current and radiation
are absent (`sigma >> omega eps`); `mu_r` and `sigma` are real, linear and constant on
each region.

```python
from galerkin.eddy_current import impedance_matrix, solve_eddy_current
```

## Phase convention

Public complex values follow `exp(-i omega t)`, as the rest of galerkin: the impedance is
`Z' = R' - i omega L'` (an inductive line has `Im Z' < 0`), and current phasors are read and
returned in that convention. The solve computes in `exp(+i omega t)` and converts once on
entry and once on exit through `galerkin._conventions`. `R'` (Ohm/m) and `L'` (H/m) are
returned as real matrices too and do not depend on the convention. Phasors are peak
values: the time-averaged loss is `Re(I^H Z' I) / 2`.

## Inputs

| Argument | Meaning |
|---|---|
| `frequency` | `f >= 0` in Hz: one number (`solve_eddy_current`) or a number or 1-D array (`impedance_matrix`). `0` is the direct-current limit: uniform current, the direct-current `R'` and the magnetostatic `L'`. |
| `electrical_conductivity` | `sigma` in S/m: a scalar `> 0` for every conductor, or a region table with every region (`> 0` in the conductors, exactly `0` elsewhere: a conducting region must belong to a conductor). |
| `conductors` | `{name: selection}` in matrix order: a region name, a list of region names or a 1-D array of element ids, as in `galerkin.magnetostatics`. Conductors must not share elements or nodes (touching conductors are one conductor). |
| `relative_permeability` | `mu_r`: a positive real scalar or an exact region table (default 1). |
| `prescribed_magnetic_vector_potential` | Flux walls `{tag: 0.0}` on tags of `mesh.boundary_edges` or `mesh.boundary`: `A_z = 0`, the surface of a perfectly conducting return. Every connected part of the mesh needs one. Other values are refused. |
| `ground` | Instead of walls: the name of the conductor that carries the return current. Every exterior boundary is then natural (zero tangential `H`) and the mesh must be connected. |
| `current` | `solve_eddy_current` only: `{conductor: phasor in A}`; a signal not named carries 0 A. With a return conductor its current may be omitted; if given it must equal minus the sum of the others. |
| `applied_magnetic_flux_density` | `solve_eddy_current` only: a uniform applied field `(B_x, B_y)` in T, carried by the walls; see [Uniform applied field](#uniform-applied-field). |

Exactly one return path is given: walls (every conductor is then a signal) or a return
conductor (the others are the signals, and their loop impedances are taken against it).

## Results

`impedance_matrix` returns a frozen `ImpedanceMatrix`:

| Field | Shape | Unit / meaning |
|---|---|---|
| `conductors` | tuple | signal names in matrix order |
| `frequency` | `(F,)` | Hz |
| `impedance_per_length` | `(F, n, n)` | `Z' = R' - i omega L'`, Ohm/m: entry `(i, j)` is the voltage drop per metre of signal `i` for 1 A in signal `j` |
| `resistance_per_length` | `(F, n, n)` | `R'`, Ohm/m |
| `inductance_per_length` | `(F, n, n)` | `L'`, H/m (at 0 Hz equal to `galerkin.magnetostatics.inductance_matrix` on the same mesh) |

`solve_eddy_current` returns a frozen `EddyCurrentResult` for given currents at one frequency:

| Field | Shape | Unit / meaning |
|---|---|---|
| `mesh`, `frequency` | | read-only copy of the input; Hz |
| `magnetic_vector_potential` | `(N,)` | nodal `A_z`, Wb/m |
| `magnetic_flux_density` | `(M, 2)` | element `B = (dA/dy, -dA/dx)`, T |
| `current_density` | `(M,)` | element mean of `J_z`, A/m² (0 outside the conductors) |
| `electric_field` | dict | `{conductor: E_z}`, V/m: the voltage drop per metre (the return conductor's is the reference, 0) |
| `current` | dict | `{conductor: A}`, the net current recovered from the field |
| `joule_power_per_depth` | float | time-averaged loss `1/2 int |J|^2 / sigma`, W/m |
| `magnetic_energy_per_depth` | float | time-averaged magnetic energy `1/4 int (1/mu) |grad A|^2`, J/m |
| `relative_permeability`, `electrical_conductivity` | `(M,)` | per element |

Complex fields are in `exp(-i omega t)`; `.units` maps each quantity field to its SI unit.

## Formulation

With the stiffness `K = int nu grad phi_i . grad phi_j`, the conductor mass
`M = int sigma phi_i phi_j`, the conductor loads `Q[:, k] = int_k sigma phi_i` and the
conductances `D = diag(sigma S_k)`, the discrete problem (`exp(+i omega t)`) is

```text
(K + i omega M) A = Q E,        D E - i omega Q^T A = I.
```

Eliminating `A` gives the admittance `Y = D - i omega Q^T (K + i omega M)^-1 Q` and `E = Y^-1 I`,
so the impedance is `Z = Y^-1`: complex symmetric (reciprocal) because `K` and `M` are. With a
return conductor and only natural boundaries, `Y` has the constant field `E_k = c` in its null
space (a constant shift of `A`), and the return conductor's `E` is 0. That constant is `R I / (i omega)`: it has no field, but at a low
frequency it is so large that its rounding would hide the field. So one node of the return conductor is held at 0 in the solve, `B`, `J`, the
loss, the energy and the impedance are taken from that solution, and the constant is added only to the returned `A` and `E`. `L'` is
`Re(A_k^H K A_l)` there, not `Im Z / omega`. At 0 Hz `E_k = I_k / (sigma S_k)` and
`A` solves the magnetostatic problem of uniform current (with one gauge node in the return
conductor when there are no walls). Its sparse factor is made once per call and used for the impedance and for
both parts of the field, with the same answers bit for bit as factoring each time; it is released before any
frequency above 0 Hz is factored.

The loss is integrated from the local field `E_k - i omega A` with the consistent P1 mass
form, and the energy element by element from `|grad A|^2`, which a constant in `A` does not disturb; both equal the impedance forms
`Re(I^H Z I)/2` and `I^H L I / 4` exactly in the discrete problem, which is checked.
`B` and the element-mean `J` are post-processed per element.

## Accuracy and mesh resolution

The solver does not certify accuracy. The current is confined to a skin depth
`delta = sqrt(2 / (omega mu sigma))` below each conducting surface, so the mesh must resolve
it: in the validation below the element size normal to a surface is at most `delta/2`
within `3 delta` of it on the coarsest mesh, and each refinement halves every size. Under
that condition the observed order of `R'` and `L'` is 2.0. Refine and compare.

## Quadratic (P2) elements

`impedance_matrix(..., element_order=2, curved_edges=None)` and `solve_eddy_current(...,
element_order=2, curved_edges=None)` use quadratic triangles: the P2 space of
`galerkin.magnetostatics` (vertex and edge-midpoint degrees of freedom), with `curved_edges`
`{tag: (center, radius)}` turning the edges of circular boundaries or interfaces into
isoparametric quadratic arcs. The stiffness, the conductor mass `i omega sigma`, the conductor
column `sigma E_k` and the current row are all integrated with one rule (the 6x6 Gauss-Duffy
product rule) through the same element map, so the current constraint and the conductance use
the curved conductor area, not the polygon's. `A` is returned at the mesh nodes, `B` at the
element centroid and `J` as the element mean. The default stays P1.

## Uniform applied field

`solve_eddy_current(..., applied_magnetic_flux_density=(B_x, B_y))` puts the conductors in a uniform in-plane field,
for example a bar in the field of a distant winding or the loss of a lamination in an alternating flux:

```python
result = solve_eddy_current(mesh, frequency=50.0, electrical_conductivity={"bar": 5.8e7, "air": 0.0},
                            conductors={"bar": "bar"}, current={},
                            prescribed_magnetic_vector_potential={"far": 0.0},
                            applied_magnetic_flux_density=(0.0, 0.1))
result.joule_power_per_depth   # W/m
```

The two components are peak phasors in T, real or complex (`(1, 1j)` is a rotating field). They are the field that would be in
the whole mesh if it were vacuum without currents. The fields and the energy of the result are totals, applied field included.

- **Flux walls carry the field.** Every wall tag holds `A_z = B_x y - B_y x` instead of 0. The walls are the far boundary: they must
  lie on the exterior of the mesh and touch no conductor and no magnetic material (`|mu_r - 1| > 1e-4`, conducting or not): the
  potential is that of the field in vacuum, and iron that reaches the wall makes the result follow the wall. A perfectly conducting wall (`A_z = 0`) cannot be combined with an applied
  field, and neither can a return conductor (`ground`).
- **Natural edges are symmetry planes.** They have zero tangential `H`, so each must be normal to the applied field; others are refused.
- **Distance of the wall.** The wall holds the body's reaction field at 0, an error of about `(a/R)^2` for a body of half-width `a`, conductors and
  magnetic parts together, that is surrounded by air up to a wall at `R`. For the loss of a copper cylinder at `delta/a = 0.3` it is 9.3 %, 2.2 % and 0.55 % at `R/a` = 4, 8 and 16.
  Move the wall and compare, as with any truncated exterior.
- **Currents act together with the field.** A conductor not named in `current` carries no net current.
- **Conductors joined at their ends are different.** No net current per conductor means long conductors isolated from each other. If two are
  joined at their ends, the field drives a circulating current that this solver does not find by itself. If it is known, give it in
  `current` (`+I`, `-I`). Otherwise, for short end connections without impedance, solve with the field alone and take
  `I = -(E_1 - E_2) / (Z_11 + Z_22 - Z_12 - Z_21)` from the two `electric_field` values and `impedance_matrix` with the same walls; with
  that current both conductors have the same `electric_field` (checked, F20). The loss can change a lot: by a factor 2.2 in that check.
- **`electric_field` depends on the origin.** Shifting the coordinates adds a constant to `A_z` and `i omega` times it to every `E_k`. `B`, `J`,
  the currents, the loss, the energy and the difference of two `E_k` do not change.

With `S = K + i omega M`, free nodes f and wall nodes w, the applied potential `A_w` adds one right-hand side:
`S_ff A_f = Q_f E - S_fw A_w` with the current constraint above. The potential is linear in the coordinates, so P1 and P2 triangles, curved
ones included, hold it exactly. The loss equals `Re(I^H E)/2 + omega Im(A_w^H r_w)/2` with the wall reaction `r = S A - Q E` in the
discrete problem.

## Refusals

Each raises a `ValueError` (a `str` for a quantity raises `TypeError`): a negative,
nonfinite or complex frequency; `sigma <= 0` in a conductor or `!= 0` outside; `mu_r <= 0`,
complex or an element array; overlapping or touching conductors, unknown regions; no
return path, both walls and a return conductor, a nonzero prescribed potential, an
unknown tag, a part of the mesh without a wall; a return conductor with no other
conductor; a current naming an unknown conductor or an unbalanced return current. JAX
and PyTorch values are refused (`TypeError`).

With an applied field, also: a value that is not two finite numbers; a missing wall; a wall inside the mesh or touching a conductor or magnetic material; a natural edge that
is not normal to the field; `ground`.

## Validation

The cases and criteria were registered before any code (pre-registration of the
2D eddy-current piece, 2026-12-07). Tests in `tests/galerkin/test_eddy_current_solver.py` (reference values from the independent
`refsol.eddy_current`; meshes in `tests/galerkin/eddy_current_cases.py`), `test_eddy_current_result_surface.py` and
`test_crosscheck_skfem_eddy_current.py`. `sigma = 5.8e7 S/m`; four levels, each halving every
mesh size; columns: finest relative error, last observed order and Richardson error, for
`R'` then `L'`.

| Case | delta / size | `R'` finest, order, Richardson | `L'` finest, order, Richardson |
|---|---|---|---|
| E1 wire, `mu_r = 1` | `delta/a` 10 | `4.02e-04`, 2.00, `4.5e-07` | `3.18e-04`, 2.00, `2.1e-08` |
| E1 wire, `mu_r = 1` | `delta/a` 3 | `4.01e-04`, 2.00, `4.6e-07` | `3.18e-04`, 2.00, `2.1e-08` |
| E1 wire, `mu_r = 1` | `delta/a` 1 | `3.86e-04`, 2.00, `6.8e-07` | `3.16e-04`, 2.00, `7.8e-09` |
| E1 wire, `mu_r = 1` | `delta/a` 0.3 | `3.44e-04`, 2.01, `2.3e-06` | `2.02e-04`, 2.00, `5.5e-08` |
| E1 wire, `mu_r = 1` | `delta/a` 0.1 | `3.25e-04`, 2.00, `6.6e-07` | `2.41e-04`, 2.00, `1.0e-07` |
| E1 wire, `mu_r = 50` | `delta/a` 1 | `3.86e-04`, 2.00, `8.1e-07` | `2.50e-04`, 2.01, `2.9e-06` |
| E1 wire, `mu_r = 50` | `delta/a` 0.3 | `3.46e-04`, 2.01, `4.4e-06` | `4.02e-05`, 2.03, `9.6e-07` |
| E2 coax, return conductor | `delta/a` 3 | `4.02e-04`, 2.00, `4.5e-07` | `2.38e-04`, 2.00, `2.9e-07` |
| E2 coax, return conductor | `delta/a` 1 | `3.88e-04`, 2.00, `6.1e-07` | `2.36e-04`, 2.00, `3.1e-07` |
| E2 coax, return conductor | `delta/a` 0.3 | `2.91e-04`, 2.01, `1.9e-06` | `1.85e-04`, 2.00, `8.8e-08` |
| E2 coax, return conductor | `delta/a` 0.1 | `3.23e-04`, 2.00, `4.3e-07` | `2.10e-04`, 2.00, `7.0e-09` |
| E3 slab | `delta/t` 3 | `2.76e-09`, 2.73, `2.4e-09` | `8.14e-05`, 2.00, `1.1e-07` |
| E3 slab | `delta/t` 1 | `4.07e-06`, 2.05, `1.8e-07` | `7.57e-05`, 2.00, `1.0e-07` |
| E3 slab | `delta/t` 0.3 | `2.54e-04`, 2.01, `2.8e-06` | `5.76e-05`, 2.00, `1.4e-07` |
| E3 slab | `delta/t` 0.1 | `2.23e-04`, 2.01, `1.4e-06` | `2.01e-05`, 2.00, `2.3e-08` |
| E3 slab | `delta/t` 0.03 | `2.18e-04`, 2.00, `3.0e-07` | `6.36e-06`, 2.00, `4.4e-09` |

Criteria: finest `<= 2e-3`, order `>= 1.8`, Richardson `<= 2e-4` for each (E1–E3); and, every
setup (one wire, the coax with a return conductor, two strips at 1 kHz-range skin depth
and at 0 Hz):

| Check | Criterion | Measured |
|---|---|---|
| loss `1/2 int |J|^2/sigma` vs `Re(I^H Z I)/2`; energy `1/4 int nu |grad A|^2` vs `I^H L I/4` | `<= 1e-10` | pass |
| return conductor, 300 random two-conductor and 60 four-conductor problems, `omega mu sigma w^2` from 1e-9 to 1e6: energy, `L'`, `R'`, loss, `B`, `A`, `E` against a 300-bit solution of the same equations | `<= 1e-6` | `9.2e-10` |
| reciprocity `max|Z - Z^T| / max|Z|` | `<= 1e-12` | pass |
| eigenvalues of `R'` `>= -1e-12 max|Z|`, of `L'` `>= 0`; recovered currents | `<= 1e-12` | pass |
| E4 0 Hz `R' = 1/(sigma S)` (polygon area `S`) | `<= 1e-12` | pass |
| E4 0 Hz `L'` vs `mu0/(8 pi) + mu0 ln(b/a)/(2 pi)` | criterion 1 | `3.18e-4`, order 2.00, Richardson `2.1e-8` |
| E4 0 Hz `L'` vs `galerkin.magnetostatics.inductance_matrix`, same mesh | `<= 1e-10` | `4e-15` (wire), `8e-15` (two strips) |
| E4 `delta/a = 1e3` vs 0 Hz, same mesh | `<= 1e-6` | pass |
| E5 slope `d ln R'/d ln f`, `delta/a` 0.1 → 0.05, vs closed form | `<= 5e-3` | `0.48178` vs `0.48167` (difference `1.1e-4`) |
| scikit-fem P1 forms and assembly, same mesh (two strips) | `<= 1e-10` | pass |

Report only (not independent): `sipi.conductor_diffusion`, which holds the same
formulation inside SIPI, gives the same loop impedance of the two strips on the same mesh
to `5.7e-16` (`delta = 0.3 mm`) and `5.4e-16` (`delta = 0.1 mm`).

The cases: E1 a round wire of radius `a = 1 mm` inside an ideal coaxial return `A = 0` at
`b = 3 mm` (closed form `k J0(ka) / (2 pi a sigma J1(ka)) + i omega mu0 ln(b/a) / (2 pi)` in
`exp(+i omega t)`, `k^2 = -i omega mu sigma`), (i) `mu_r = 1`, (ii) a `mu_r = 50` wire; E2 a
coax `a = 1, b = 3, c = 3.5 mm` with skin effect in both conductors, the outer one as the
return conductor and a natural boundary at `r = c`; E3 a bar `t = 1 mm` thick and
`w = 0.5 mm` wide behind a `g = 0.5 mm` gap to a flux wall,
`Z = gamma coth(gamma t) / (sigma w) + i omega mu0 g / w`, `gamma = sqrt(i omega mu0 sigma)`,
down to the semi-infinite regime `delta/t = 0.03`, whose current density also follows
`cosh(gamma (t - x))`.

The pre-registered comparison with an independent tool on cases without a closed form
(rectangular strips 1.0 × 0.2 mm in a 10 mm box: one strip at three skin depths, and the
2×2 matrix of two strips) is research evidence run outside this repository: scikit-fem
quadratic triangles on their own graded grid against galerkin's P1 series, with the
extrapolated values compared.

### Applied field

Cases and criteria (F0–F20) were registered before the code, on 2026-12-22; most were chosen after a prototype had been measured, so they are
not blind. F14, F16, F17 and F20 had not been measured beforehand. Tests: `tests/galerkin/test_eddy_current_applied_field.py`
(closed forms and meshes in `applied_field_cases.py`) and `test_crosscheck_skfem_applied_field.py`. `sigma = 5.8e7 S/m`, body size 1 mm, 1 T,
levels 0–3. The closed forms are those of the truncated domain (cylinder: wall circle at 4a; lamination: walls 3 thicknesses away,
natural ends). Finest relative error, last order and Richardson error of the loss, then of the energy change caused by the conductor:

| Case | `mu_r`, `delta/a` | loss | energy change |
|---|---|---|---|
| cylinder, transverse field | 1, 3 | `-7.98e-4`, 2.00, `1.1e-6` | `-2.91e-3`, 1.99, `2.5e-5` |
| cylinder | 1, 1 | `-5.01e-4`, 2.00, `1.2e-6` | `-2.13e-3`, 2.00, `5.7e-6` |
| cylinder | 1, 0.3 | `9.41e-4`, 2.00, `3.9e-6` | `5.36e-5`, 1.99, `6.9e-7` |
| cylinder | 1, 0.1 | `9.92e-4`, 2.00, `2.7e-6` | `2.06e-4`, 2.00, `5.1e-8` |
| cylinder | 50, 1 | `-2.66e-3`, 1.99, `2.7e-5` | `-1.35e-3`, 1.99, `1.0e-5` |
| cylinder | 50, 0.3 | `-1.26e-3`, 1.99, `6.4e-6` | `-9.01e-4`, 2.00, `3.4e-6` |
| cylinder | 50, 0 Hz | no loss | `-1.35e-3`, 1.99, `1.0e-5` |
| lamination | 1, 3 | `5.79e-7`, 2.00, `2.3e-9` | `-7.92e-4`, 2.01, `4.6e-6` |
| lamination | 1, 1 | `4.55e-5`, 2.00, `1.9e-7` | `-7.46e-4`, 2.01, `4.6e-6` |
| lamination | 1, 0.3 | `4.43e-4`, 2.01, `3.3e-6` | `1.83e-4`, 2.00, `4.8e-7` |
| lamination | 1, 0.1 | `2.36e-4`, 2.01, `1.5e-6` | `2.82e-5`, 2.00, `4.2e-8` |
| lamination | 50, 0.3 | `4.68e-4`, 2.01, `2.8e-6` | `5.05e-5`, 2.02, `1.1e-6` |

Criteria: loss `<= 2e-3` and energy change `<= 4e-3` with `mu_r = 1`, both `<= 6e-3` with `mu_r = 50`; order `>= 1.9`; Richardson `<= 2e-4`.

| Check | Criterion | Measured |
|---|---|---|
| F0 fifteen existing calls (both eddy-current solvers and both 2D transient solvers), before against after | identical bytes | identical |
| F1 vacuum: `B` equals the applied field, P1; P2 | `<= 1e-11` | `1.9e-13`; `1.3e-12` |
| F6 P2 with curved edges, cylinder loss, level 2, `delta/a` 1 and 0.3; order | `<= 5e-5`; `>= 3.5` | `1.1e-6`, `7.6e-6`; 3.9, 4.0 |
| F7 order of the wall's effect in `R`, cylinder, `R/a` 4, 8, 16 (solver's Richardson values against the unbounded closed form) | 2 ± 0.15 | 2.07, 2.02 |
| F8 power identity | `<= 1e-10` | `9.7e-14` |
| F9 currents and field superpose; net currents | `<= 1e-11` | `3.1e-15`; `1.8e-14` |
| F10 a rotating field loses the sum of its components, two bars without a mirror plane (cross loss `-1.96e-2`) | `<= 1e-12` | `2.2e-16` |
| F11 shifted coordinates: `B`, `J`, loss | `<= 1e-10` | `2.7e-13` |
| F12 wire with 2 A and 1 mT: the two losses add | `<= 2e-3` | `8.9e-4` |
| F13 scikit-fem P1 forms, one monolithic system, same mesh, two bars | `<= 1e-10` | `5.4e-14` |
| F14 scikit-fem P2 on its own meshes against the P1 Richardson loss, two bars (run outside this repository) | `<= 1e-3` | `1.9e-5` |
| F18 five injected errors, each caught at ten times its bound or more | all | all |
| F20 joined conductors: equal `electric_field` with the circulating current | `<= 1e-9` | `2.8e-16` |

F17 on P2 triangles: registered, not met. The vacuum field differs from the given complex vector by 1.3e-12 > 1e-12, the rounding of the direct
solve. P1 (`1.9e-13`) and the axisymmetric solver (`4.4e-15`) meet it.

F7 as first registered compared closed forms only; it was corrected after the first run with the criterion unchanged.

## Limits

- P1 or P2 (`element_order=2`), NumPy, planar only: no axisymmetric eddy currents, no 3D, no
  JAX/PyTorch derivatives.
- P2 reaches its order only where curved boundaries and interfaces are given as `curved_edges`. For a
  round wire (a = 1 mm in a wall at 3 mm, a/delta = 2, 2 to 16 cells across the conductor radius), Z'
  converges at about order 4 (3.7 to 4.1 measured) with isoparametric edges (relative errors 1.1e-3 to
  2.3e-7 in R', k = 1 to 8) and at about order 2 on the straight polygon (2.0 to 2.5 measured; 5.3e-3
  to 6.7e-5), the order of P1 (1.8 to 2.0; 4.1e-2 to 7.4e-4).
- The current-density profile converges at order 3 (2.8 to 2.9 measured on a slab at d/delta = 4, 6,
  8), one below Z'. The conductor column must be integrated exactly: with a one-point rule there the
  R' error on that slab is 3.1e-1 to 4.3e-2 (nx = 4 to 32) instead of 3.0e-3 to 4.8e-7.
- Linear media: real `mu_r` and `sigma` per region; no nonlinear B-H, no complex
  permeability, no permanent magnets.
- Magnetoquasistatic: no displacement current, no radiation, no dielectric; the line's
  capacitance and conductance come from a separate electrostatic solve.
- Conductors are driven by their net currents and a uniform applied field (`solve_eddy_current` only; no imposed source current
  density, no non-uniform applied field); touching conductors must be merged into one.
- The finite exterior (walls or a closed natural boundary) is part of the model: refine
  the domain as well as the mesh when the return path is an approximation of open space.
