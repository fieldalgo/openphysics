# Axisymmetric electrostatics

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatics_axisymmetric.md)

`solve_electrostatics(..., coordinate_system="axisymmetric")` and
`capacitance_matrix(..., coordinate_system="axisymmetric")` solve the
[2D electrostatic problem](electrostatics.md) on a meridian mesh in (r, z) metres,
for a body of revolution. They integrate the full revolution with the measure
`2 pi r dr dz`, so charges are in C, energy in J and capacitance in F rather than
per metre of depth. Everything else follows the planar contract: argument names,
conductor node sets, the ground, gauges, complex permittivity in `exp(-i omega t)`,
the JAX and PyTorch inputs, and the checks.

```python
from galerkin import AxisymmetricElectrostaticsResult, capacitance_matrix, solve_electrostatics
```

## Formulation

```text
-(1/r) d/dr(r eps0 eps_r dV/dr) - d/dz(eps0 eps_r dV/dz) = rho,   E = -grad V,   D = eps0 eps_r E
int eps0 eps_r grad V . grad phi_i 2 pi r dA = int rho phi_i 2 pi r dA
```

- **Stiffness.** P1 gradients are constant on a triangle and `r` is linear, so the
  element integral is exactly `eps0 eps_r (grad phi_j . grad phi_i) A 2 pi r_c`,
  with the centroid radius `r_c`. This is the same measure the axisymmetric heat
  solvers use (`galerkin.core.measure.ScalarMeasure`). No quadrature error and no
  `1/r` evaluation are involved.
- **Axis.** The symmetry axis `r = 0` is not a physical boundary and takes no
  condition: the `2 pi r` weight vanishes there, and the weak form gives the
  regularity `dV/dr = 0` naturally. Nodes may lie on the axis, and so may a
  conductor that also has nodes with `r > 0` (a solid via, a sphere, a disk
  electrode that covers the axis). A conductor, or the ground, whose nodes all lie
  on the axis is rejected: a line on the axis has no surface in the revolution, so
  its capacitance tends to zero as the mesh is refined.
- **Outer boundary.** It is the same choice as in the plane, made per edge by the
  node sets. Nodes in `ground` (or in a conductor) are Dirichlet, for example a
  grounded enclosure or a far boundary taken as ground. Every exterior edge not on
  a conductor is insulated (`D.n = 0`, natural), for example a mirror plane or a
  truncation where the field is tangential. A third choice, `open_boundary`, ends
  the mesh on a sphere and treats the exterior exactly (`V -> 0` at infinity); see
  [open space](electrostatics_open_boundary.md).
- **Free charge.** `free_charge_density` (C/m³) is constant per triangle (scalar,
  region table, or a callback evaluated at the centroids that receives `(r, z)`).
  Its load `int rho phi_i 2 pi r dA = 2 pi rho A (r_1 + r_2 + r_3 + r_i) / 12` is
  exact for that constant.
- Coordinates must have `r >= 0` (`ValueError` otherwise).
  `coordinate_system` takes `"cartesian"` (the default, which is unchanged) or
  `"axisymmetric"`.

## Results

`solve_electrostatics` returns an `AxisymmetricElectrostaticsResult`, a frozen
dataclass. Its fields are those of `ElectrostaticsResult` without `_per_depth`:

| Field | Shape | Unit / meaning |
|---|---|---|
| `mesh` | `Mesh` | copied input |
| `electric_potential` | `(N,)` | V |
| `electric_field`, `electric_flux_density` | `(M,2)` | V/m, C/m²; `(r, z)` components per triangle |
| `relative_permittivity` | `(M,)` | expanded `eps_r` |
| `stored_energy` | scalar | J, `V^T K V / 2` over the revolution |
| `applied_charge`, `reaction_charge`, `residual_charge` | `(N,)` | C, as the planar `_per_depth` arrays |
| `conductor_node_ids` | dict | name → sorted node ids |
| `charge` | dict | name → C, the reaction summed per conductor |
| `free_charge` | scalar | C |

`.units` maps each quantity field to its SI unit, and `result.coordinate_system`
is `"axisymmetric"`. Asking for a `_per_depth` name raises `AttributeError` that
names the total.

`capacitance_matrix(..., coordinate_system="axisymmetric")` returns the Maxwell
matrix in F, in the conductors' dictionary order. As in the plane, entry `(i, j)`
is the charge on conductor `i` with conductor `j` at 1 V and the others grounded
(the **charge route**). The **energy route** `V_i^T K V_j` must agree with it to
`1e-10` of the largest entry, otherwise `ValueError`. The charge matrix is then
symmetrised and returned; for a real permittivity it is symmetric positive
definite. A single solve gives both routes too: `charge[name] / U` and
`2 stored_energy / U²` for one conductor at `U` volts against ground.

## Example: a via barrel in a grounded clearance

```python
import numpy as np
from galerkin import capacitance_matrix, rectangle_mesh

a, b, length = 0.15e-3, 0.45e-3, 1.6e-3                      # barrel radius, clearance radius, height (m)
mesh = rectangle_mesh(1.0, length, 32, 32)
mesh.nodes[:, 0] = a + (b - a) * mesh.nodes[:, 0]           # (r, z)
C = capacitance_matrix(mesh, relative_permittivity=4.4,
                       conductors={"barrel": mesh.boundary["left"]},
                       ground=mesh.boundary["right"], coordinate_system="axisymmetric")
print(C[0, 0])   # 3.5654e-13 F; the coaxial closed form 2 pi eps0 4.4 length / ln(b/a) = 3.5650e-13 F
```

A real via model meshes pads, antipads and planes as regions, with conductor node
sets on their surfaces, and may include nodes on the axis.

## Validation

```sh
python -m pytest -q tests/galerkin/test_electrostatics_axisymmetric.py
```

The references are closed forms written in the test, independent of the engine.
The gates were set from the `O(h^2)` error model of P1 before the numbers below
were read. Measured on Linux, Python 3.13.18, NumPy 2.5.4, SciPy 1.18.1:

| Case | Gate | Measured |
|---|---|---|
| Coax `a = 1`, `b = 3 mm`, `L = 2 mm`, `eps_r = 4`, n_r = 4, 8, 16, 32 (n_z = 2): `C` vs `2 pi eps L / ln(b/a)` | order > 1.9, finest error < 2e-4 | 8.11e-3, 2.09e-3, 5.25e-4, 1.32e-4 (order 1.96 to 1.99) |
| Coax potential vs `U ln(b/r) / ln(b/a)`, n = 8, 16, 32 (r and z), max nodal error / U | order > 1.95, finest < 1e-4 | 8.03e-4, 2.04e-4, 5.15e-5 |
| Layered coax `eps_r = 2.2 / 9.6` with a floating thin shell at r = 1.8 mm (a node line): the 2×2 matrix vs the series closed form | finest max error < 1e-3 of the largest entry, order > 1.9, symmetric, positive definite | 3.82e-4, 9.57e-5; eigenvalues 1.68e-13 and 1.29e-12 F |
| Concentric spheres `a = 1`, `b = 2 m`, `eps_r = 3`, on a half annulus whose `theta = 0, pi` edges lie on the axis, n_rho = 4, 8, 16 (n_theta = 4 n_rho): `C` vs `4 pi eps a b / (b - a)` | order > 1.9, finest < 1e-3; charge and energy C agree to 1e-9; charges balance to 1e-10 | 1.196e-2, 3.03e-3, 7.59e-4; charge vs energy 2.0e-15 |
| Disk electrode covering the axis, `R = 2`, `d = 0.5 mm`, insulated rim: `eps pi R^2 / d` (linear field, exact for P1) | 1e-12 | 0.0 |
| Uniform free charge in the coax: `free_charge` vs `rho pi (b^2 - a^2) L`; charge balance | 1e-12; 1e-10 | 2.2e-16 |
| JAX permittivity: `dC/d eps_r = C / eps_r` | 1e-12 | passes |

The test file also checks the result surface (registry names and units, the
`_per_depth` message, the frozen result) and that the Cartesian default is
unchanged. It checks the refusals: an unknown `coordinate_system`, `r < 0`, a text
quantity, and a conductor or ground lying only on the axis.

## Limitations

- P1 triangles only. Curved surfaces such as spheres are polygonal in (r, z), which
  adds `O(h^2)` geometric error.
- Without `open_boundary`, a truncated outer boundary is grounded or insulated:
  check the capacitance against the truncation distance, or use
  [`open_boundary`](electrostatics_open_boundary.md).
- Fields are constant per triangle. Edge and corner singularities, such as pad
  rims, converge more slowly in the field than the capacitance does.
- Azimuthally varying (non-axisymmetric) fields are not represented.
