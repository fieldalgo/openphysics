# Frictionless contact of planar elastic bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/contact2d.md)

`galerkin.contact2d.solve_frictionless_contact_2d` solves small-strain contact
without friction between planar P1 elastic bodies, or between an elastic body and
a rigid polyline. The meshes of the bodies need not match. Results are the
displacement, strain and stress of each body, the contact pressure along each
contact boundary, the contact width, the contact force, the support reactions and
the history of the active set.

```python
from galerkin.contact2d import (ContactPair2D, ElasticBody2D, RigidSurface2D,
                                solve_frictionless_contact_2d)

block = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=0.3,
                      prescribed_displacement={(node, 0): 0.0, ...})
punch = RigidSurface2D(nodes, prescribed_displacement=(0.0, -1e-4))   # polyline (M, 2) in m
result = solve_frictionless_contact_2d([block], [ContactPair2D((0, "top"), punch)], plane="strain")
result.contact[0].contact_pressure      # Pa at the slave nodes, compressive positive
result.contact[0].contact_width         # m
result.contact[0].contact_force_per_depth   # N/m, the force on the slave body
```

## Inputs

- `ElasticBody2D(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement,
  body_force_density=None, traction=None)`: one `galerkin.mesh.Mesh` and the data
  `galerkin.elasticity.solve_elasticity` takes, with the same names, units and
  rules (scalars or region tables in Pa; `(node, component)` to metres; N/m³;
  `{boundary_edges tag: (2,) Pa or callable}`).
- `RigidSurface2D(nodes, *, prescribed_displacement=None)`: a rigid polyline through
  `nodes` (M, 2) in m, moved by a translation (2,) in m. A straight line is two
  nodes; the orientation of the polyline does not matter.
- `ContactPair2D(slave, master)`: `slave` is `(body index, boundary_edges tag)`;
  `master` is another `(body index, tag)` or a `RigidSurface2D`.
- `plane`: `"strain"` or `"stress"`.

## Method

- The pairs are found once, in the reference configuration, and the
  non-penetration condition is linearised along the outward normal of each
  straight slave edge (small displacement and small sliding).
- **Mortar segment-to-segment.** Each slave edge is cut where the master edges,
  projected along its normal, begin and end (Puso and Laursen). Where several
  master edges project onto the same piece, the one with the smallest gap is used.
  On each piece the master position is affine in the slave coordinate, so the
  weighted gaps `g_j = ∫ φ_j g ds` and the coupling matrix are integrated exactly
  with three Gauss points.
- **Standard P1 multipliers** `λ_j` on the slave boundary nodes give the contact
  pressure `p_h = Σ λ_j φ_j`. The discrete conditions are `λ_j ≥ 0`, `g_j ≥ 0` and
  `λ_j g_j = 0`. Slave nodes whose support meets no master projection carry no
  multiplier.
- **Active set (a semismooth Newton method).** The method starts from the nodes
  whose weighted gap is not positive before deformation. It then repeats
  `A ← {j : λ_j − c g_j > 0}` with `c = E_max / (shortest slave edge)` until the set
  repeats. The stiffness of the free degrees of freedom is factored once; each
  iteration solves a small dense Schur system on the active multipliers.
  `ContactConvergenceError` (with the history) is raised after 50 iterations or
  when an earlier set comes back.
- At the end, active multipliers are positive with zero weighted gap (to
  rounding), and inactive multipliers are exactly zero with a non-negative gap. The
  mortar forces on the two sides are equal and opposite wherever the slave side
  is covered.

## Results

`FrictionlessContact2DResult` holds tuples in body order:

- `displacement` (N, 2) m;
- `strain` and `stress` per triangle (`[xx, yy, xy]`, engineering shear; Pa);
- `applied_force_per_depth`, `reaction_force_per_depth` and
  `contact_force_per_depth` (N, 2) N/m. These sum to zero over each body.

It also has `contact`, one `ContactSurface2DResult` per pair, and:

- `active_set_history`: per iteration, the active slave nodes of each pair,
  starting with the initial set;
- `iterations`;
- `complementarity_residual` (Pa m).

`ContactSurface2DResult` has these fields:

- `nodes` and `coordinates` of the slave multiplier nodes;
- `contact_pressure` (Pa);
- `weighted_gap` (m²) and `gap` (m, the weighted gap divided by `∫ φ_j`);
- `active`;
- `contact_force_per_depth` (2,) N/m on the slave body;
- `contact_width` (m, the paired slave length on edges where `p_h > 0`).

## Limits

- **A body held only through contact is refused.** Each body must be held against
  all rigid motions by its own `prescribed_displacement`. Otherwise a ValueError
  names the body. Load such a body by a prescribed displacement, for example the
  top of a punch.
- Not supported: friction, large deformation or large sliding (the pairing is not
  updated), self contact, dynamics, 3D, axisymmetry, P2 elements, and JAX or
  PyTorch values.
- The weighted gaps are enforced at the multiplier nodes, so between nodes the
  pointwise gap can be slightly negative. A coarse mesh can also average away a
  shallow indentation smaller than the variation of the gap over one slave edge.
- A slave node at the end of the paired region is a multiplier node only if its
  support overlaps a master projection.

## Validation

Every criterion below was fixed before any engine value existed. The numbers are on Linux, Python 3.12, NumPy 2.5.4 and
SciPy 1.18.1.

**P, patch tests (exact up to rounding; criterion 1e-9 relative).** A uniform
uniaxial compression `σ_yy = −1 MPa` is a linear field that P1 elements hold
exactly. Standard P1 mortar reproduces a constant pressure when the slave side is
fully covered. The exact field is prescribed on the outer top and bottom edges.

| Case | Displacement | Stress | Multipliers | Iterations |
|---|---|---|---|---|
| P1 nonmatching blocks (7×3 / 5×4), one material | 9.5e-16 | 4.5e-15 | 5.6e-15 | 1 |
| P2 two materials (E 1 / 3 GPa, ν 0.3 / 0.2), sliding, slave and master swapped | 9.7e-16 | 8.7e-15 | 5.5e-15 | 1 |
| P3 P2 rotated by 30° | 5.3e-14 | 1.3e-13 | 5.2e-13 | 2 |
| P4 block under a rigid line | 2.0e-15 | 2.1e-15 | 6.1e-15 | 1 |

All four are also below the earlier 1e-10. Every slave node ends active in every
case.

**H, exact Hertz solution and mesh convergence.** Plane-strain Hertz theory is a
half-plane with the linearised vertical gap `x²/(2R) + c`. A flat elastic block
under a rigid parabola has exactly this gap. Its exact solution is therefore the
Hertz half-plane field (Westergaard form), which is prescribed on the sides and
bottom, so the finite block adds no truncation error.

The case: E 1 GPa, ν 0.3, R 50 mm, a 1 mm and block [−4a, 4a] × [−4a, 0]. The
rigid parabola is a polyline of 20,001 nodes. Meshes of 16·2^k × 8·2^k cells give
4 to 64 elements across the contact (k 0 to 4).

Near the contact edges the exact solution behaves like `u ~ r^{3/2}` and
`p ~ r^{1/2}`. The theoretical orders are therefore 1 for the displacement H1
error, 1 for the pressure L2 error (the best P1 approximation of a square-root end
point) and 1.5 for the displacement L2 error. That last bound is the H1 order plus
1/2, because duality does not give 2 for a variational inequality. The registered
minimums are 0.85, 0.85 and 1.35.

| k | H1 error | L2 error (m) | pressure L2 error | p_max error | force error | iterations |
|---|---|---|---|---|---|---|
| 0 | 6.71e-6 | 1.49e-9 | 7.40e4 | 12.9 % | 5.5 % | 5 |
| 1 | 3.55e-6 | 4.91e-10 | 3.21e4 | 3.4 % | 1.6 % | 8 |
| 2 | 1.82e-6 | 1.40e-10 | 1.51e4 | 0.73 % | 0.44 % | 8 |
| 3 | 9.16e-7 | 3.71e-11 | 7.39e3 | 0.17 % | 0.11 % | 13 |
| 4 | 4.60e-7 | 9.55e-12 | 3.67e3 | 0.042 % | 0.029 % | 14 |

The observed orders over the last two pairs are:

- H1: 0.987 and 0.994;
- L2: 1.912 and 1.957;
- pressure L2: 1.029 and 1.009.

All meet the registered minimums. The contact width is within 1.5 h of 2a at
every level, as registered. It is in fact exact to rounding, because these meshes
put a node at ±a. At k = 4 the peak pressure is within 1 % and the force within
0.5 %, as registered.

Starting from an empty active set instead (k = 2) gives the same solution in 6
iterations instead of 8.

**E, two elastic bodies, the problem of scikit-fem's ex04.** A cylinder piece
(R = 1, bottom on the circle) is pressed 3 mm into a block (E 1000, ν 0.3). This
engine uses P1 triangles on the same sinh-graded grid lines, at levels k 2 to 5.
The reference is scikit-fem's own Quad2 Nitsche solution of ex04 at its finest
level (repository commit be3e8121, not a PyPI release), stored before this engine
existed. Its contact force is 0.727475 N/m.

| k | Contact force (N/m) | Difference | Iterations |
|---|---|---|---|
| 2 | 0.735095 | 1.0 % | 6 |
| 3 | 0.729274 | 0.25 % | 9 |
| 4 | 0.727909 | 0.060 % | 14 |
| 5 | 0.727611 | 0.019 % | 20 |

The criterion was 0.3 % at k = 5. The Hertz half-width from that force,
`sqrt(4PR/(πE*))`, is 0.04106 against a computed half-width of 0.04134. That
comparison is reported only, because the geometry is finite.

**S, scikit-fem, same meshes and discretisation (blind).** Two generators produced
the stored scikit-fem values before this engine existed: one by the engine's
author and one written separately from the written case definition alone. Both use:

- scikit-fem's P1 stiffness;
- its Puso–Laursen segmentation (`skfem.supermeshing.mortar_quadrature`);
- the scalar P1 trace of the slave mesh as the multipliers;
- the written active-set rule.

The two agree bit for bit. Agreement with this engine:

| Case | Displacement | Multipliers | Force | Active set |
|---|---|---|---|---|
| ex04 k = 1 | 6.6e-12 | 3.2e-10 | 6.2e-13 | same |
| ex04 k = 2 | 7.0e-11 | 6.6e-9 | 5.1e-12 | same |
| patch P2 | 1.3e-11 | 1.7e-10 | 9.9e-13 | same |

The criterion was 1e-8 for each and the same active set. The k = 2 multipliers
come within a factor 1.5 of it. The test `test_crosscheck_skfem_contact2d.py` checks
ex04 k = 1 and the patch against the stored record
`reference_values/scikit-fem/contact2d_mortar.json`.

Limit of S: the method and the active-set rule are the same written formulas on
both sides. The independence comes from scikit-fem's segmentation, bases,
quadrature and stiffness.

**C, in every run above.**

- The active set settled within 50 iterations without cycling.
- Multipliers were non-negative, and the inactive ones exactly zero.
- The smallest nodal gap was at least −2.4e-16 of the largest displacement.
- `|λ g|` was at most 4.9e-16 of `max λ · max |u|`.
- Each body balanced to 1.3e-11 of the contact force.
- The two mortar sides balanced to 7.6e-16.

`tests/galerkin/test_contact2d.py` runs the patch tests P1 to P4, a partial
contact under a rigid circle (complementarity, equilibrium, the contact width
growing with the indentation), the refusals and the convergence error.
