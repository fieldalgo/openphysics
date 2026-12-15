# Frictionless contact of tetrahedral elastic bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/contact3d.md)

`galerkin.contact3d.solve_frictionless_contact_3d` solves small-strain contact
without friction between P1 tetrahedral elastic bodies, or between an elastic body
and a rigid triangulated surface. The meshes of the bodies need not match. It is the
3D counterpart of [contact2d](contact2d.md) and has the same shape. Results are the
displacement, strain and stress of each body, the contact pressure on each contact
surface, the contact area, the contact force, the support reactions and the history
of the active set.

```python
from galerkin.contact3d import (ContactPair3D, ElasticBody3D, RigidSurface3D,
                                solve_frictionless_contact_3d)

block = ElasticBody3D(mesh3d, youngs_modulus=1e9, poisson_ratio=0.3,
                      prescribed_displacement={(node, 2): 0.0, ...})
punch = RigidSurface3D(nodes, triangles, prescribed_displacement=(0.0, 0.0, -1e-4))
result = solve_frictionless_contact_3d([block], [ContactPair3D((0, "z1"), punch)])
result.contact[0].contact_pressure      # Pa at the slave nodes, compressive positive
result.contact[0].contact_area          # m^2
result.contact[0].contact_force         # N, the force on the slave body
```

## Inputs

- `ElasticBody3D(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement,
  body_force_density=None, traction=None)`: one `galerkin.mesh3d.Mesh3D` (P1
  tetrahedra) and the data `galerkin.elasticity3d.solve_elasticity_3d` takes, with
  the same names, units and rules (scalars or region tables in Pa;
  `(node, component)` to metres; N/m³; `{tagged_faces tag: (3,) Pa or callable}`).
- `RigidSurface3D(nodes, triangles, *, prescribed_displacement=None)`: a rigid
  surface of `triangles` (F, 3) over `nodes` (M, 3) in m, moved by a translation
  (3,) in m. Wind every triangle so that its normal points out of the rigid body,
  toward the elastic body it touches; only triangles facing the slave are used. A
  plane is two triangles.
- `ContactPair3D(slave, master)`: `slave` is `(body index, tagged_faces tag)`;
  `master` is another `(body index, tag)` or a `RigidSurface3D`.
- `linear_solver`: `"direct"` (the default: the free stiffness is factored once with
  SuperLU) or `"amg"` (conjugate gradients to a relative residual of 1e-12,
  preconditioned by one PyAMG smoothed-aggregation V-cycle with the rigid-body modes;
  the optional dependency `pip install "galerkin[amg]"`, `AMGUnavailableError`
  without it). `"amg"` needs no factorization, but runs one conjugate-gradient solve
  per active multiplier.

## Method

- The pairs are found once, in the reference configuration, and the
  non-penetration condition is linearised along the outward normal of each flat
  slave triangle (small displacement and small sliding).
- **Mortar segment-to-segment.** Every master triangle that faces a slave triangle
  (master normal · slave normal < 0) is projected along the slave normal onto the
  slave triangle's plane and clipped against it (convex polygons). On each clipped
  polygon the master position is affine in the slave plane coordinates, so the
  weighted gaps `g_j = ∫ φ_j g dA` and the coupling matrix are integrated exactly by
  a degree-2 rule on the polygon's fan triangles.
- **Standard P1 multipliers** `λ_j` on the slave surface nodes give the contact
  pressure `p_h = Σ λ_j φ_j`. The discrete conditions are `λ_j ≥ 0`, `g_j ≥ 0` and
  `λ_j g_j = 0`. Slave nodes whose support meets no master projection carry no
  multiplier.
- **Active set (a semismooth Newton method)**, as in 2D. The method starts from the
  nodes whose weighted gap is not positive before deformation, then repeats
  `A ← {j : λ_j − c g_j > 0}` with `c = E_max / (shortest slave triangle edge)` until
  the set repeats. Each iteration solves a small dense Schur system on the active
  multipliers; each newly active multiplier costs one stiffness solve.
  `ContactConvergenceError` (the class of contact2d, with the history) is raised
  after 50 iterations or when an earlier set comes back.
- At the end, active multipliers are positive with zero weighted gap (to
  rounding), and inactive multipliers are exactly zero with a non-negative gap. The
  mortar forces on the two sides are equal and opposite wherever the slave side is
  covered.

## Results

`FrictionlessContact3DResult` holds tuples in body order:

- `displacement` (N, 3) m;
- `strain` and `stress` per tetrahedron (T, 3, 3), stress in Pa;
- `applied_force`, `reaction_force` and `contact_force` (N, 3) N. These sum to zero
  over each body.

It also has `contact`, one `ContactSurface3DResult` per pair, and:

- `active_set_history`: per iteration, the active slave nodes of each pair,
  starting with the initial set;
- `iterations`, `linear_solver`;
- `complementarity_residual` (N m).

`ContactSurface3DResult` has these fields:

- `nodes` and `coordinates` of the slave multiplier nodes;
- `contact_pressure` (Pa);
- `weighted_gap` (m³) and `gap` (m, the weighted gap divided by `∫ φ_j`);
- `active`;
- `contact_force` (3,) N on the slave body;
- `contact_area` (m², the paired slave area where `p_h > 0`). Each paired piece is
  cut at the zero line of `p_h`. Because inactive multipliers are exactly zero,
  `p_h > 0` on every slave triangle with an active corner, so the area is the
  paired area of those triangles; it overestimates the true area by about one ring
  of triangles. For a circular patch, `sqrt(A/π)` is the contact radius.

## Limits

- **A body held only through contact is refused.** Each body must be held against
  all six rigid motions by its own `prescribed_displacement`. Otherwise a ValueError
  names the body. Load such a body by a prescribed displacement, for example the
  top of a punch.
- **Overlapping master projections are refused.** When the projections of several
  master triangles overlap on one slave triangle, as for a folded or doubled master
  surface, the 2D rule (the master with the smallest gap) would need non-convex
  polygon differences in 3D. The solve raises a ValueError when the clipped areas
  on a slave triangle add up to more than the triangle. A partial overlap whose
  areas do not add up to more than the triangle is not detected and is counted
  twice. Graph-like masters (a convex punch, a plane, a nonmatching flat or curved
  face) never overlap.
- Not supported: friction, large deformation or large sliding (the pairing is not
  updated), self contact, dynamics, P2 elements (`QuadraticMesh3D`), bonded or
  spring interfaces, and JAX or PyTorch values.
- The weighted gaps are enforced at the multiplier nodes, so between nodes the
  pointwise gap can be slightly negative. A mesh whose slave triangles are larger
  than the contact patch resolves it with one or a few nodes.
- With `linear_solver="direct"` the memory of the factorization grows fast in 3D:
  about 1.8 GB for 45,000 free unknowns on the machine of the validation below.
- **The peak contact pressure converges slowly** (post hoc measurement, not a
  registered criterion). On the Hertz case H of the validation below, run after its
  result with `linear_solver="amg"` on the same engine, the error of the largest
  multiplier was 6.7 % at N = 24, 5.8 % at N = 30 and 5.0 % at N = 36, observed
  orders 0.66, 0.71 and 0.75, while the force error was 0.38 % and 0.25 % and the
  δ error 0.05 % and 0.04 % at N = 30 and 36. The active set settled in 12 and 15
  iterations, more than the 10 of the registered levels; the convergence checks
  (settled set, nonnegative multipliers, complementarity, equilibrium) held. One
  thread took 1,169 s and 1.4 GB at N = 30, and 3,937 s and 3.1 GB at N = 36.
  Extrapolating, 3 % would need about N = 60 to 72; at N = 72 the stored Schur
  columns alone would take about 15 GB. Judge accuracy by the force, the approach
  or the pressure L2 error, and refine locally if the peak value itself matters.

## Validation

Every criterion below was fixed before any engine value existed. The numbers are on
Linux, Python 3.12, NumPy 2.5.4 and SciPy 1.18.1.

**P, patch tests (exact up to rounding; criterion 1e-9 relative).** A uniform
uniaxial compression `σ_zz = −1 MPa` is a linear field that P1 elements hold
exactly. Standard P1 mortar reproduces a constant pressure when the slave side is
fully covered. The exact field is prescribed on the outer top and bottom faces.

| Case | Displacement | Stress | Multipliers | Iterations |
|---|---|---|---|---|
| Q1 nonmatching boxes (5×4×3 / 3×5×2 cells), one material | 1.2e-15 | 3.0e-15 | 9.3e-15 | 1 |
| Q2 two materials (E 1 / 3 GPa, ν 0.3 / 0.2), sliding, slave and master swapped | 1.8e-15 | 1.1e-14 | 1.3e-14 | 1 |
| Q3 Q2 rotated by R_z(30°) R_y(20°) R_x(40°) | 1.5e-13 | 5.0e-13 | 1.9e-12 | 3 |
| Q4 box under a rigid plane | 2.2e-15 | 5.6e-15 | 3.5e-14 | 1 |

All four are also below 1e-10. Every slave node ends active in every case.

**H, exact Hertz solution and mesh convergence.** Hertz theory is a half-space with
the linearised vertical gap `r²/(2R) − δ`. A flat elastic block under a rigid
paraboloid has exactly this gap, so its exact solution is the Hertz half-space
field. That field is written in closed form from the Boussinesq potentials of the
Hertz pressure (the exterior potential of a flattened spheroid). Before any engine
value, it was checked against a numerical integration of the Boussinesq point-load
solution (1.9e-14 of δ) and against Huber's closed form on the axis (6e-16 of p0).
It is prescribed on the outer faces, so the finite block adds no truncation error.

The case: E 1 GPa, ν 0.3, R 50 mm, a 1 mm, so p0 = 2aE*/(πR), P = 2πa²p0/3 and
δ = a²/R. The block is the quarter [0, 1.6a]² × [−1.6a, 0], with symmetry on x = 0
and y = 0, meshed by N³ Kuhn cells, N = 6, 9, 12, 18, 24 (h = a/3.75 to a/15). The
rigid paraboloid is a triangulated grid of spacing 0.97 h/8, offset from the block's
grid; its interpolated gap is within 1.6e-5 δ at N = 24.

Near the contact circle the exact solution behaves like `u ~ ρ^{3/2}` and
`p ~ ρ^{1/2}`. The theoretical orders are therefore 1 for the displacement H1
error, 1 for the pressure L2 error and 1.5 for the displacement L2 error (the H1
order plus 1/2, because duality does not give 2 for a variational inequality). The
registered minimums over the last two pairs are 0.85, 0.85 and 1.35.

| N | H1 error | L2 error (m) | pressure L2 error | p_max error | force error | δ error | iterations |
|---|---|---|---|---|---|---|---|
| 6 | 1.10e-7 | 8.47e-12 | 2.48e3 | 34.6 % | 7.9 % | 1.5 % | 4 |
| 9 | 7.59e-8 | 4.38e-12 | 1.85e3 | 17.6 % | 3.5 % | 0.57 % | 6 |
| 12 | 5.76e-8 | 2.72e-12 | 1.28e3 | 10.6 % | 2.1 % | 0.33 % | 6 |
| 18 | 3.89e-8 | 1.31e-12 | 8.95e2 | 8.2 % | 0.91 % | 0.14 % | 9 |
| 24 | 2.93e-8 | 7.86e-13 | 6.16e2 | 6.7 % | 0.57 % | 0.08 % | 10 |

The observed orders (consecutive pairs) are:

- H1: 0.905, 0.961, 0.967, 0.986;
- L2: 1.623, 1.659, 1.808, 1.767;
- pressure L2: 0.718, 1.301, 0.872, 1.303.

All meet the registered minimums over the last two pairs. The pressure order
alternates because the refinement ratios alternate (1.5, 1.33). The contact radius
`sqrt(4A/π)` is within 0.35 h of a at every level (registered: 2 h). At N = 24 the
force (0.57 %, registered 2 %) and the approach δ (0.08 %, registered 1 %) meet
their criteria; **the peak pressure does not: 6.7 % against the registered 3 %
(registered, not met)**. The peak multiplier converges slowly from above (34.6 %,
17.6 %, 10.6 %, 8.2 %, 6.7 %); no remedy was tried after the result.

**S, scikit-fem, same meshes and discretisation (blind).** A separate author wrote
the generator of the stored values from the written case definition only, before
this engine existed. It uses scikit-fem 12.0.2's P1 tetrahedral stiffness (PyPI
wheel, BSD-3-Clause), its own 3D mortar projection, clipping and integration, and
the written active-set rule. Agreement with this engine:

| Case | Displacement | Multipliers | Force | Active set |
|---|---|---|---|---|
| Q2 two-material patch | 2.1e-14 | 3.0e-13 | 2.7e-15 | same |
| H6 Hertz quarter block | 1.8e-15 | 3.6e-14 | 4.6e-15 | same |
| H9 Hertz quarter block | 4.9e-15 | 1.7e-13 | 1.8e-14 | same |
| L curved elastic master (paraboloidal bottom 0.1 ((x−½)² + (y−½)²)) | 2.3e-15 | 8.6e-15 | 4.9e-16 | same |

The criterion was 1e-8 for each and the same active set. The lens curvature of case
L was set from 0.5 to 0.1 per metre before any engine value, because at 0.5 only one
slave node was in contact. The test `test_crosscheck_skfem_contact3d.py` checks Q2,
H6 and L against the stored record `reference_values/scikit-fem/contact3d_mortar.json`.

Limit of S: the method and the active-set rule are the same written formulas on
both sides. The independence comes from the author, the code, scikit-fem's
stiffness and the separate clipping.

**A, the iterative path.** At N = 12, `linear_solver="amg"` agrees with the direct
solve within 4.3e-13 (displacement) and 1.5e-11 (multipliers) with the same active
set; the criterion was 1e-7.

**C, in every run above.**

- The active set settled within 50 iterations (at most 10) without cycling.
- Multipliers were non-negative, and the inactive ones exactly zero.
- The smallest nodal gap was at least −4.0e-14 of the largest displacement, and
  `|λ g|` at most 3.7e-14 of `max λ · max |u|` (both at rounding on the direct path,
  the largest values on the AMG path).
- Each body balanced to 8.7e-14 of its forces, and the two mortar sides of elastic
  pairs to 3.7e-16.

`tests/galerkin/test_contact3d.py` runs the patch tests Q1 to Q4, a partial contact
under a rigid spherical cap (complementarity, equilibrium, the contact area growing
with the indentation), the AMG path against the direct one, the refusals and the
convergence error.
