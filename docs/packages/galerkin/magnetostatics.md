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
integrands. The solve is a SuperLU factorisation of the free block with a normalised
residual check (`1e-10`).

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
- conductors that share an element, name unknown regions or have no elements;
- in `inductance_matrix`: a planar component with only natural boundaries (one
  conductor's current has no return path; use `solve_magnetostatics` with a go-and-return
  pair and `L = 2 W / I^2`), or a nonzero prescribed potential.

## Validation

The cases and criteria were registered before any code (openphysics-lab
`notes/magnetostatics-2026-12-07/README.md`, lab commit `e75605e`). Tests in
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

## Limits

- P1 triangles only, NumPy only (no JAX/PyTorch derivatives), linear media only: no
  complex permeability, nonlinear B-H curve, permanent magnet, eddy current or
  displacement current.
- Out-of-plane `A_z` or hoop `A_phi` only: an axial or radial current in an
  axisymmetric body (the `H_phi` problem, such as a via's inductance) is not this
  problem and is outside the scope.
- Curved boundaries are polygons of the mesh; conductors are uniform DC current
  distributions over their elements (one turn each).
