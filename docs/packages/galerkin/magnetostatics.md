# 2D magnetostatics

**English** | [한국어](../../locales/ko/pages/packages/galerkin/magnetostatics.md)

`galerkin.magnetostatics` solves linear 2D magnetostatics on conforming P1 triangles,
in SI units, in two coordinate systems:

| `coordinate_system` | Unknown | Equation | Source | Totals |
|---|---|---|---|---|
| `"cartesian"` (default) | `A_z(x, y)` | `-div((1/mu) grad A_z) = J_z` | `J_z` through the cross-section | per metre of depth: energy J/m, inductance H/m |
| `"axisymmetric"` | `A_phi(r, z)` | `curl((1/mu) curl(A_phi e_phi)) = J_phi e_phi` | hoop current `J_phi` | the full revolution: energy J, inductance H |

`mu = mu0 mu_r` with `mu0 = scipy.constants.mu_0`; `mu_r` is real, positive and constant
on each region. Planar `B = (dA/dy, -dA/dx)`; axisymmetric `B = (-dA/dz, dA/dr + A/r)`;
`H = B / mu`.

```python
from galerkin.magnetostatics import inductance_matrix, solve_magnetostatics
```

## Inputs

| Argument | Meaning |
|---|---|
| `relative_permeability` | `mu_r`: a positive real scalar or an exact region-name table (`{name: mu_r}` for every `mesh.region_names`). Complex values, element arrays and values `<= 0` are refused. |
| `conductors` | `{name: (selection, current)}`: a region name, a list of region names or a 1-D array of element ids, and the total current `I` in A through its cross-section, spread uniformly (`J = I / S`, `S` the area of its elements). Conductors must not share elements. Axisymmetric `I` is one turn; multiply an inductance by `N^2` for `N` turns. |
| `current_density` | An additional out-of-plane `J` in A/m²: scalar, region table (regions left out carry none), or a callback `(x, y) -> J` (`(r, z)` axisymmetric) sampled at the edge midpoints. |
| `prescribed_magnetic_vector_potential` | `{tag: A}` in Wb/m for tags of `mesh.boundary_edges` (or node tags of `mesh.boundary`): a constant or a callback `(x, y) -> A` at the tag's nodes. A constant `A` is a flux wall (normal `B = 0`, a perfect conductor). |
| `reference_magnetic_vector_potential` | `{node: A}`, planar only: the gauge of a connected component that has no prescribed node. |
| `coordinate_system` | `"cartesian"` or `"axisymmetric"` (mesh coordinates `(r, z)`, `r >= 0`). |

Every exterior edge that is not prescribed is **natural**: tangential `H = 0`, a
magnetic wall (an infinitely permeable boundary, or a symmetry plane that field lines
cross at right angles).

## Results

`solve_magnetostatics` returns a frozen `MagnetostaticsResult` (planar) or
`AxisymmetricMagnetostaticsResult`; `.units` maps each quantity field to its SI unit.

| Field | Shape | Unit / meaning |
|---|---|---|
| `mesh` | `Mesh` | read-only copy of the input |
| `magnetic_vector_potential` | `(N,)` | `A_z` or `A_phi`, Wb/m (0 on the axis) |
| `magnetic_flux_density` | `(M, 2)` | `B` per element, T: `(x, y)` or `(r, z)`; axisymmetric `B_z` uses `A/r` at the centroid |
| `magnetic_field` | `(M, 2)` | `H = B / (mu0 mu_r)`, A/m |
| `relative_permeability` | `(M,)` | 1 |
| `current_density` | `(M,)` | element `J`, A/m² (conductors plus `current_density`; a callback's centroid value) |
| `magnetic_energy_per_depth` / `magnetic_energy` | float | `A^T K A / 2`: J/m planar, J axisymmetric |
| `conductor_element_ids` | dict | `{name: sorted element ids}` |
| `current` | dict | `{name: A}` |

A planar result has no `magnetic_energy` and an axisymmetric one no
`magnetic_energy_per_depth`; asking for the wrong one raises `AttributeError` that names
the right one.

`inductance_matrix(mesh, *, relative_permeability, conductors,
prescribed_magnetic_vector_potential=None, coordinate_system="cartesian")` returns the
inductance matrix as a NumPy array, H/m per metre of depth (registry name
`inductance_per_depth`) or H axisymmetric (`inductance`). `conductors` maps names to
selections (no currents) in matrix order. Column `j` is the solve with 1 A uniform in
conductor `j`. Two routes are computed:

```text
flux linkage   L_ij = int J_i A_j dV           (dV = dA planar, 2 pi r dA axisymmetric)
energy         L_ij = A_i^T K A_j               (W = I^T L I / 2)
```

They must agree to `1e-10` of the largest entry (`ValueError` otherwise); the flux-linkage
matrix is then symmetrised and returned. `prescribed_magnetic_vector_potential` takes flux
walls only (`0`); a nonzero value is an external field, not an inductance, and is refused.

## Formulation

The axisymmetric unknown is `A_phi` itself. The flux function `psi = r A_phi` would be
the other choice, but with P1 `psi` the energy density `|grad psi|^2 / r` is not
integrable on a triangle with an edge on the axis, so that choice is not used. The weak
form is

```text
int nu (dA/dz dv/dz + (dA/dr + A/r)(dv/dr + v/r)) 2 pi r dr dz = int J v 2 pi r dr dz,   nu = 1/(mu0 mu_r)
```

and its element matrix has three parts:

- `int r grad phi_i . grad phi_j`: exact with the centroid radius (gradients constant, `r` linear);
- `int (dphi_i/dr phi_j + phi_i dphi_j/dr)`: exact, `A/3` times the radial gradients;
- `int phi_i phi_j / r`: on a triangle with one vertex on the axis, exactly in closed form
  (a Duffy map from that vertex cancels `1/r`; the remaining `int psi_a psi_b / rho(t) dt`
  is evaluated by a series or a stable recurrence); with an edge on the axis, exactly
  (`phi_k = r / r_k`); elsewhere exactly along rays from the smallest-radius vertex and
  by a 24-point Gauss rule across them. Against adaptive quadrature the term agrees to
  `1e-13` relative on slender, near-axis and axis triangles (test).

`A_phi = 0` is enforced on every node with `r = 0` (the field is regular on the axis); the
entries of `int phi_i phi_j / r` that would involve an axis node, which diverge, are not
needed. The planar operator is the usual P1 Laplacian with `nu`. The load of an element
constant `J` is exact (`J A / 3` planar, `2 pi J A (r_1 + r_2 + r_3 + r_i) / 12`
axisymmetric); a callback is sampled at the three edge midpoints, exact for quadratic
integrands. The linear solve is a SuperLU factorisation of the free block with a normalised residual check (`1e-10`). Around an
axis, in `inductance_matrix` and in the linear solve that starts a nonlinear one, the block, symmetric positive definite, is factored in a
symmetric ordering without pivoting, with one step of iterative refinement. That ordering, in use since 2026-12, moves the potential by
rounding: 621 random axisymmetric problems (both element orders, stretched cells, permeability ratios up to 1e12) were solved in both, and
none was refused. In the 48 whose potential changed by more than 1e-11 the new one was the nearer to an accurately refined solution in 29
and more than twice as far off in 7 (at most 2.4e-8); the largest error fell from 4.5e-3 to 2.8e-4 (a ratio of 1.3e9). A planar solve and
the tangents of a nonlinear material keep SciPy's default ordering: with the symmetric one, two planar tests held to 1e-12 and 1e-7 failed.

In a plane a constant of `A` has no field, and next to a material of much higher permeability the
differences of `A` that give the small `B` can be smaller than the rounding of `A`. Each component is
therefore solved for `A` less its held value nearest zero. After the linear solve (P1 and P2) the
residual is taken from the potential differences. Where it is above `1e-10` of the terms it adds up, or
the permeabilities of the mesh span more than 1e8, the solve is corrected until the residual, summed element by
element, is rounding: the correction stays an array of its own, and `B`, the energy and the force come from the
differences of both. Against the same discrete problem in 80-bit arithmetic, over 3,200 random problems with
permeability ratios up to 1e12 and layers down to 1e-6 of a cell, `B` in each material is within 8.3e-6 of the
largest `B` there (within 1e-8 for ratios up to 1e6), except for 13 problems that are refused. Before, 143 of
them were wrong by more than 1 % without a message. Of 2,663 problems with permeabilities near 1 beside 1e11 or 1e12
and several thin layers each, 91 are refused and the others are within 2.8e-4 of a reference in 60 digits, where the
material has a field at all; 350 were wrong before.

- Registered, not met: no answer that was right moves by more than 1e-9. Of the 3,057 that were right to 1 %, 770 moved
  more.
- Registered, not met: no answer ends farther from the reference than before. 9 of the 3,057 did, the largest from
  8.2e-7 to 4.5e-6, all at ratios above 7e6.
- Registered, not met: no answer that was right is refused. None of the 3,200 is, but 1 of the 2,663 is, at a ratio of
  1e11.

The 770 were themselves farther than 1e-9 from the reference; the 2,267 that were right to 1e-9 moved by less than
1e-9. Most of the 9 are driven by currents whose last digit already moves the field that much.

## Refusals

Each raises a `ValueError` (a `str` for a quantity raises `TypeError`):

- `prescribed_magnetic_vector_potential` on a tag that lies only on the axis `r = 0`
  (axisymmetric; the axis is already held at 0), or a nonzero prescribed value at an axis node;
- a planar connected component with only natural boundaries and no, or more than one,
  `reference_magnetic_vector_potential` node; or with a nonzero net current
  (`|sum f| > 1e-12 sum |f|`: the current has no return path);
- an axisymmetric component that neither touches the axis nor has a prescribed node
  (`A_phi = c / r` is then free); `reference_magnetic_vector_potential` in an axisymmetric solve;
- `relative_permeability <= 0`, complex, nonfinite, boolean or an element array; a region
  table that does not match `mesh.region_names` exactly;
- a planar linear solve whose residual stays above `1e-14` after the corrections: the permeabilities, with
  the thinness of the elements beside them, are further apart than double precision resolves (the message
  gives their ratio);
- conductors that share an element, name unknown regions or have no elements;
- in `inductance_matrix`: a planar component with only natural boundaries (one
  conductor's current has no return path; use `solve_magnetostatics` with a go-and-return
  pair and `L = 2 W / I^2`), or a nonzero prescribed potential.

## Validation

The cases and criteria were registered before any code. Tests in
`tests/galerkin/test_magnetostatics_solver.py`; meshes halve their size at each step.

| Case | Criterion | Measured |
|---|---|---|
| X1 axisymmetric uniform `B` patch, `A = B0 r / 2` on the boundary, distorted 8×8 mesh | node `A` and element `B` exact to `1e-10` | `3e-16` (A), `3e-15` (B) |
| P4 planar manufactured `A = sin(pi x) sin(pi y)`, 8…64 | finest energy error `<= 2e-3`, last orders `>= 1.8` (energy, L2) and `>= 0.9` (H1), Richardson `<= 2e-4` | energy `5.35e-4`, orders 2.00/2.00; L2 2.00/2.00; H1 1.00/1.00; Richardson `3.4e-7` |
| X3 axisymmetric manufactured `A = r(1-r) sin(pi z)`, 8…64 | as P4 (L2 and H1 with `2 pi r dA`) | energy `4.44e-4`, orders 2.00/2.00; L2 2.00/2.00; H1 1.00/1.00; Richardson `2.2e-7` |
| two planar wires over a `mu_r = 1000` plate; two coaxial loops | the two routes agree `<= 1e-10`, symmetry `<= 1e-12`, eigenvalues `>= 0`; `I^T L I / 2` equals the solve's energy | pass |
| refusals | named `ValueError` / `TypeError` | pass |
| P1 coax `L'`, `mu_r` 1 / core 50, disk meshes k = 1…8 | criterion 2 (and 4 for the core 50) | `2.78e-4` / `6.57e-4`; energy orders 1.98/1.99, 1.97/1.99; L2 1.98/2.00 both; H1 0.99/1.00, 0.98/0.99; Richardson `1.6e-6`, `6.1e-6` |
| P2 thick-wall coax, natural outer boundary and one gauge | criterion 2 | `4.36e-4`; orders 1.99/2.00; L2 1.99/2.00; H1 0.99/1.00; Richardson `1.6e-6` |
| P3 layered slab, `mu_r` 1 / 100 | criteria 2, 4 | `1.93e-4`; orders 2.01/2.00; L2 2.01/2.00; H1 1.00/1.00; Richardson `5.5e-7` |
| X2 long solenoid, core `mu_r = 1` (k = 1…8) and `1000` (k = 4…32) | criteria 2, 4 | `1.67e-4` / `1.83e-3`; orders 2.02/2.01, 1.97/1.99; L2 2.03/2.02, 1.97/1.99; H1 1.01/1.00, 1.84/1.62; Richardson `1.4e-6`, `1.4e-5` |

The analytic cases P1–P3 and X2 (coaxial lines, a layered slab with `mu_r = 100`, a long
solenoid with a `mu_r = 1` or `1000` core) are compared with `refsol.magnetostatics`, the
independent reference solutions, in `tests/galerkin/test_magnetostatics_refsol.py` (below). With
a `mu_r = 1000` core the solenoid reaches the asymptotic range late (orders 1.0, 1.6, 1.9,
2.0 from 1/2 mm radial cells): the outside field `A = Phi / (2 pi r)` must be represented
to a relative accuracy that the core permeability multiplies, so that case uses finer meshes.

## Quadratic (P2) elements

`solve_magnetostatics(..., element_order=2, curved_edges=None)` and `inductance_matrix(..., element_order=2)`
solve with quadratic Lagrange elements on straight-sided triangles, for linear media only (with
`magnetic_material` it is refused). The space, its dof numbering (the nodes, then one dof per edge) and
the isoparametric `curved_edges` are those of [P2 electrostatics](electrostatics_p2.md). The result keeps
its shape: `A` at the nodes, `B` and `H` at the element centroids, and the energy and flux linkage from
every dof. Prescribed edge tags also hold their edges' midpoint dofs. In axisymmetry the axis dofs (the
axis nodes and the midpoints of axis edges) are held at 0.

The axisymmetric P2 operator adds `2 pi int (dphi_i/dr phi_j + phi_i dphi_j/dr)` (exact by the 6x6 product
rule) and `2 pi int phi_i phi_j / r`. On a triangle with an edge on the axis the second is a polynomial
(each free basis function carries `lambda_k = r/r_k`). On a triangle with one axis vertex it is exact
after a Duffy map from that vertex. Elsewhere it is exact along rays and uses 24-point Gauss across them;
against nested adaptive quadrature it agrees to `1e-13` of the block's largest entry. Curved axisymmetric
triangles use a 12 x 12 Gauss product rule and may not touch the axis.

### P2 validation

Pre-registered before the results. Tests:
`tests/galerkin/test_magnetostatics_p2.py`. The table gives the finest relative energy error, the last two
orders (energy, L2, H1) and the order-4 Richardson error.

| Case | Measured |
|---|---|
| Q1 axisymmetric uniform-`B` patch, distorted mesh | `A` and `B` exact to `1e-15` |
| Q2 layered slab (piecewise quadratic `A`) | dofs and energy exact to `1e-14` |
| Q3 planar manufactured, 4…32 cells | `8.3e-7`; 3.97/3.99, 2.98/2.99, 1.99/2.00; `3.9e-9` |
| Q4 axisymmetric manufactured, 4…32 cells | `6.4e-7`; 3.98/3.99, 2.97/2.99, 1.99/2.00; `2.6e-9` |
| Q5 solenoid, core `mu_r` 1 / 1000 | `1.4e-9` / `3.0e-6`; energy about 3.97/3.99, L2 2.96–3.97, H1 at least 1.98 |
| Q6 coax, circular interface as a polygon (reported) | P2 `3.7e-5` against P1 `2.8e-4` (`mu_r` 1, order 2.0, geometry-limited); `8.2e-7` against `6.6e-4` (core 50) |
| inductance routes, P2, planar and axisymmetric | agree to `1e-10`; symmetric to `1e-12`; eigenvalues `>= 0` |

## Permanent magnets and magnetic force

`solve_magnetostatics(..., permanent_magnet={region: (remanent_flux_density, recoil_relative_permeability)})`
gives regions linear magnets, `B = mu0 mu_rec H + B_r`, with a constant `B_r` in T: `(x, y)` planar, or
`(r, z)` axisymmetric. A magnet that touches the axis must have `B_r` along z. Magnet regions take no
`relative_permeability`, and a magnet together with `magnetic_material` is refused. The weak form gains
the load `int nu B_r . curl v dV`, exact for P1 and P2. With magnets the reported energy is
`1/2 int nu |B - B_r|^2 dV` and `H = nu (B - B_r)`.

`magnetic_force(result, *, body, thickness, moment_origin=None)` returns the force on `body` (region
names) as the shell (virtual-work) integral of the Maxwell stress, `F = -int T . grad g dV` with
`T = nu0 (B (x) B - |B|^2 I / 2)`. Here g is 1 on the body and `max(0, 1 - d/thickness)` at a distance
`d` from it. The shell, where g varies, must be current-free vacuum (no magnet, no
`magnetic_material`, `mu_r = 1`) and may not reach the outer boundary. A planar result
(`MagneticForceResult`) holds `force_per_depth` (N/m) and `moment_per_depth`, the z moment about
`moment_origin` (N m/m). The moment is the virtual work of the rotation the mesh makes (nodal rotations
`g_n z x (x_n - x0)`, linear on each element), so it is the exact derivative of the discrete energy;
the continuous form `-int (x x T grad g)_z` differs from it by O(h). An axisymmetric result
(`AxisymmetricMagneticForceResult`) holds `force` (N): the axial force, with the radial component 0
and no moment. The result's own method `result.magnetic_force(body=..., thickness=..., moment_origin=None)`
gives the same; a `copy.copy` of a result keeps it, while `copy.deepcopy` and `pickle` refuse a result
(`TypeError`: it holds the factored solve).

### Force validation

Pre-registered before the results. The criteria are: finest relative error
at most `2e-3`, last two orders at least 1.8, Richardson within `2e-4`; two shells (`thickness` and
twice it) agreeing to `1e-3`, their difference falling at order at least 1.5; virtual work equal to the
shell force to `1e-6`. Tests: `tests/galerkin/test_magnetostatics_force.py`.

Several things were decided after results ("post hoc"):

- The pre-registered shell was a ring count of mesh edges. It missed the order or finest-error
  criterion for F1, T1, A1 and A2, because a ring shell thins with the mesh. The shell is now a
  physical `thickness`.
- The first planar moment used the continuous form, which is off by O(h); it was replaced by the
  discrete virtual work.
- The finite-difference step is `1e-4` of the body size instead of `1e-6`. The pre-registered
  round-off estimate assumed an energy of order `F L`, but the magnets' own energy is about `3e5`
  times larger.
- The level counts of F1, T1, A1 and A2 were chosen after the first runs.

| Case | Measured (finest error; last two orders; Richardson) |
|---|---|
| F1 wire pair in a flux-wall cylinder, force on wire 1 (images) | `4.6e-5` / `3.9e-5` (0.4 / 0.8 mm shells); 1.99/2.00; `1.7e-7`; shells agree to `6.9e-6` |
| F2 magnetized cylinder, `mu_rec` 1 / 1.05, energy | `5.4e-4` / `5.3e-4`; 1.97/1.99; `4.4e-6`; force `<= 1e-12` of `pi a B_r^2/(8 mu0)` |
| T1 torque in a uniform field | `6.1e-4` / `4.1e-4` (1 / 2 mm); 2.00/2.00; `5.8e-7`; shells `2.1e-4` |
| F3 magnet over a `mu = inf` plane (natural boundary, image) | `4.2e-5`; 2.00/2.00; `4.6e-8`; shells `2.0e-7` (difference at the meshes' noise: order clause not met, reported) |
| A1 magnetized sphere, energy | `5.0e-4`; 1.99/2.00; `1.6e-6` |
| A2 sphere over a `mu = inf` plane, axial force | `2.7e-4` / `2.0e-4`; 2.00/2.00; `9.6e-8`; shells `7.1e-5` |
| magnet load against its surface current `nu0 B_r x n` (P1, P2) | `<= 1e-10` |
| virtual work against the shell force (wires; magnet in a nonuniform field: force and moment) | `<= 1e-6` |
| P2 torque on the cylinder (reported) | `1.2e-3` against P1 `3.9e-2` on the same mesh |

## Nonlinear B-H materials

`solve_magnetostatics(..., magnetic_material={region: curve}, iteration_limit=50)` gives the named
regions a single-valued, isotropic B-H curve instead of a `relative_permeability`:

- `FrohlichBH(*, initial_relative_permeability, saturation_flux_density)`:
  `B = mu0 H + H / (a + b H)` with `a = 1/(mu0 (mu_i - 1))` and `b = 1/B_s`. The initial slope is
  `mu0 mu_i`, the slope tends to `mu0`, and `H(B)` is a closed-form root (smooth, increasing).
- `BHCurve(*, magnetic_flux_density, magnetic_field)`: a table, strictly increasing from `(0, 0)`,
  at least 3 points, interpolated by monotone PCHIP and continued beyond the last point with the
  slope `mu0`. The last segment's `dB/dH` must be at least `mu0`.

The discrete energy is `1/2 A^T K0 A + sum_e V_e [w(B_e) - nu0_e |B_e|^2 / 2] - f.A`, with
`w(B) = int_0^B H dB'`. Here `K0` is the exact linear operator with each curve's initial reluctivity
`nu0 = dH/dB(0)`, `B_e` the element's centroid flux density and `V_e` its volume (area, or
`2 pi r_c` area). A planar P1 element has a constant `B`, so this is the exact energy there. In
axisymmetry only the correction is a one-point rule. A linear curve reproduces the linear solver
exactly. Newton's method minimises this energy with the tangent
`nu I + (dH/dB - nu) b b^T` (`b = B/|B|`) and an Armijo line search, starting from the linear solve
with `nu0`. It stops at the first iterate whose free residual (over the load scale) and Newton
correction (over the largest `|A|`, in a plane less the held value nearest zero) are both at most `1e-10`. The quadratic energy is summed element
by element from the gradients: on strongly stretched cells the assembled form `A^T K A` loses
digits.

When the iterates are spent, `MagnetostaticsConvergenceError` has `reason`, `history` (the
iterates) and `last_magnetic_vector_potential`. Results add:

- `magnetic_coenergy(_per_depth)`, `int int_0^H B dH'`;
- `flux_linkage(_per_depth)`, `{name: Wb or Wb/m}`, `int J_unit A`;
- `secant_inductance(_per_depth)`, flux linkage over current;
- `history` (`MagnetostaticsIteration` or `AxisymmetricMagnetostaticsIteration`: `iteration_count`,
  `relative_residual`, `relative_update`, `line_search_fraction`, the energy);
- in nonlinear regions, `relative_permeability` holds the secant `B/(mu0 H)`.

`incremental_inductance_matrix(mesh, *, relative_permeability, magnetic_material, conductors={name:
(selection, current)}, ...)` returns `dLambda_i/dI_j = f_i^T T^-1 f_j` at the operating point
(`T` the Newton tangent), in H/m or H. With linear materials it equals `inductance_matrix`.

### Nonlinear validation

The cases and criteria were registered before the results. Tests: `tests/galerkin/test_magnetostatics_nonlinear_solver.py`. All cases use
`FrohlichBH(mu_i = 1000, B_s = 1.6 T)`, at two levels where Ampère's law fixes `H`: deep (max |B| about
`2 B_s`) and light (about `0.5 B_s`). The table gives the finest relative error, the last two orders
(energy, L2, H1), the Richardson error, and the Newton iterates per mesh.

| Case | Measured |
|---|---|
| N1 slab, deep / light | `2.2e-5` / `1.5e-5`; 2.00, 2.01, 1.00; Richardson `5e-8`; 10 / 8–9 iterates |
| N2 coax with iron annulus, energy and `Lambda'`, deep / light | `2.7e-4`, `1.6e-4` / `8.1e-5`, `1.0e-4`; about 2.0, 2.0, 1.0; 4 / 7–9 iterates |
| N3 solenoid with iron core, energy and `Lambda`, deep / light | `1.4e-4`, `7.1e-5` / `1.1e-6`, `1.8e-3`; orders `>= 2.0` (energy, L2), `>= 1.0` (H1); 4 / 6–9 iterates |
| N4 planar manufactured, max |B| about `1.5 B_s`, 32…256 | `4.5e-5`; 2.05/2.00, 2.00, 1.00; Richardson `6e-8`; 13–14 iterates |
| N5 axisymmetric manufactured, 8…64 | `2.4e-5`; `>= 2.98`, 2.00, 1.00; Richardson `3e-5`; 10–12 iterates |
| N6 linear table against the linear solver | `<= 1e-12`, one iterate |
| energy identities (two wires over an iron plate; the N3 solenoid) | `W + W' = int B.H` to `5e-15`; `dW'/dI = Lambda` to `8e-11`; incremental `L` against `dLambda/dI` to `4e-10`, symmetric, eigenvalues `>= 0` |
| 200-point table against `FrohlichBH` (N3) | core `B` `8e-11` |

`tests/galerkin/test_magnetostatics_nonlinear_refsol.py` judges the energies, coenergies and flux linkages of
N1–N3 against `refsol.magnetostatics_nonlinear`, the independently derived closed forms, with the same
criterion. At the light level the N3 energy error crosses zero near 1e-6 (an observed order means nothing
there), and the coenergy `I Lambda - W` is judged from one level finer.

Two meshes were chosen after the first runs; the criteria themselves are unchanged:

- **N1 grading.** At the deep level the slab's iron `H` falls to 0 at the natural boundary. `B`
  therefore rises from 0 to about `B_s` within about 1 um of that boundary. On uniform meshes this
  layer held the H1 order near 0.4, so N1 grades its iron cells towards that boundary.
- **N4 starting level.** The manufactured `J` peaks where `|B|` crosses the knee. From 8 to 64 cells
  the energy orders are 1.2, 4.3 and 1.2, so N4 starts at 32 cells.

## Flux beside a large permeability

**An axisymmetric mesh of linear elements can give far too low an inductance around iron, and says so with `AxisymmetricFluxWarning`.** In the air
around a core that carries the flux Φ, `A_phi = Phi/(2 pi r)` has no field. Its linear interpolant has one, and its energy grows as
`mu_r (h/r)²` against that of the core. A long solenoid with a core of radius 5 mm and elements of 0.5 mm loses 2 % of its inductance at
`mu_r = 100`, 18 % at 1000 and 47 % at 4000. Planar solves are not affected. Rods with open ends lost less: 30 random ones, up to 20 radii long and `mu_r` to 1e5, were at most 4.7 % off.

The warning names the estimated share of the field energy that the mesh makes up, the region where most of it lies, and how many times smaller the elements there must be. Its attributes are `share`,
`region` and `refinement`. `element_order=2` needs no such mesh: on the coarsest mesh of this page's test the error falls from 58 to 0.6 %.
The estimate compares two energies of the same nodal values: that of the element, and that of `r A_phi` interpolated linearly in (r², z), which holds a uniform field and a tube of flux
exactly. It warns above a share of 2 %. The share is close to the error of L where one shape of the field dominates, 0.9 to 1.0 of it in the long solenoids. In general it is a guide only: an
independent review found it between 0.22 and 1.10 of the true error. No value of the solve changes.

It covers `solve_magnetostatics`, `inductance_matrix`, `incremental_inductance_matrix`, and the axisymmetric solves of
[eddy currents](eddy_current_axisymmetric.md) at a frequency and [in time](transient_eddy_current.md). It does not see a skin depth thinner than the elements.

Registered before the code, except the bound of 2 %, which was chosen on 80 other random models:

| Check | Criterion | Measured | Verdict |
|---|---|---|---|
| W1, 200 random solenoids with a rod, `mu_r` 1 to 1e6, 2 to 8 elements across the smallest part | every error of L above 5 % warns | 80 of 80 | met |
| W2, the same | no warning where the error is below 1 % | 0 of 94 | met |
| W3, 131 random coil impedances whose skin depth is at least 3 elements | errors of R or L above 5 % warn; at most 2 % false | 20 of 20; 0 of 101 | met |
| W4, 30 random open rods in a box, some with an iron shell, against the mesh halved twice | every difference above 5 % warns; none below 1 % | none was above 5 %, so the first half was not tested; 0 of 23 | met |
| W5, 30 in time, a sine at 40 steps per period, `mu_r` to 1e4 | as W3 | 5 of 5; 0 of 7 | met |
| W6, solved again with elements as many times smaller as it says, 43 cases of W1 | error at most 5 % | 43 of 43 | met |
| W7, values and time | bit-identical; at most 5 % longer | the solve is not touched; 3 % | met |
| W9, faults: the share left out; one permeability for all regions | caught | both | met |

## Limits

- P1 triangles, and P2 for linear media; NumPy only (no JAX/PyTorch derivatives). Interior circular
  interfaces stay polygonal. Media are linear or carry
  single-valued, isotropic B-H curves. There is no complex permeability, hysteresis, anisotropy,
  permanent magnet, temperature dependence, eddy current or displacement current.
- Out-of-plane `A_z` or hoop `A_phi` only: an axial or radial current in an
  axisymmetric body (the `H_phi` problem, such as a via's inductance) is not this
  problem and is outside the scope.
- Curved boundaries are polygons of the mesh; conductors are uniform DC current
  distributions over their elements (one turn each).
