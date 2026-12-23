# Reissner–Mindlin plates

**English** | [한국어](../../locales/ko/pages/packages/galerkin/mindlin_plate.md)

`galerkin.mindlin_plate.solve_mindlin_plate` bends a flat, isotropic, single-layer
plate meshed by its mid-surface (a `galerkin.Mesh` of triangles, metres). It is
static and linear, and it does not lock: the same element serves thick plates
and plates whose thickness is a thousandth of their span, where a 3D solid
model needs many elements through the thickness and becomes badly conditioned.

```python
from galerkin.mesh import rectangle_mesh
from galerkin.mindlin_plate import solve_mindlin_plate

mesh = rectangle_mesh(0.3, 0.2, 60, 40)
result = solve_mindlin_plate(mesh, youngs_modulus=70e9, poisson_ratio=0.22, thickness=0.7e-3,
                             gauge_pressure=1.0e3,
                             supports={"left": "clamped", "right": "simply_supported"})
result.deflection.min()            # m, along +z (pressure on the top face pushes towards -z)
```

## Inputs

| Keyword | Meaning |
|---|---|
| `youngs_modulus`, `poisson_ratio`, `thickness` | Pa, −1 < ν < 0.5, m; scalars or `{region name: value}` (constant per triangle) |
| `shear_correction_factor` | k in the shear stiffness k G t; default 5/6 |
| `gauge_pressure` | Pa on the top face (outward normal +z): positive pushes the plate towards −z, so the load per area along +z is q = −p. A scalar, `{region name: value}` or `callable(points (Q, 2)) -> (Q,)` (seven-point degree-5 rule) |
| `force` | `{vertex index: N}`, point forces along +z |
| `supports` | `{boundary_edges tag: kind}`, kinds below; unlisted edges are free |
| `prescribed` | `{tag: (deflection(points) -> (n,), rotation(points) -> (n, 2))}`: every node of those edges takes the given w (m) and β |

Support kinds (a node on edges of several kinds takes the strongest, in this order):

- `"clamped"`: w = 0 and β = 0.
- `"simply_supported"` (hard): w = 0 and β · τ = 0, τ the tangent of the edge. At a
  vertex the tangent is the mean of its two edges' tangents; where those turn by more
  than 30°, or where two tags meet at an angle, the vertex is a corner and β = 0
  there. When `mesh.boundary_curves` records the circle an edge tag lies on (meshine
  records it for `Circle` loops), the circle's tangent at each node is used instead.
- `"simply_supported_soft"`: w = 0 only.

Supports that leave a rigid motion free (w = c, or w = x with β = (1, 0), or w = y
with β = (0, 1), on any connected part) raise `ValueError`. A `str` for a quantity
raises `TypeError`, and so do JAX or PyTorch values: this solver has no derivatives.

## Results

`MindlinPlateResult` (`.units` maps each field to its unit):

| Field | Shape | Meaning |
|---|---|---|
| `deflection` | (N,) | w at the vertices, m |
| `rotation` | (N + E, 2) | β at the vertices, then at the midpoints of `edges` |
| `edges` | (E, 2) | vertex pairs of the mesh edges, in the order of `rotation`'s midpoint rows |
| `curvature` | (T, 3) | [κ_xx, κ_yy, κ_xy] = sym ∇β, 1/m |
| `moment_per_width` | (T, 3) | [M_xx, M_yy, M_xy] = −D[(1 − ν)κ + ν tr(κ) I], N m/m |
| `shear_force_per_width` | (T, 2) | [Q_x, Q_y] = k G t γ, N/m |
| `transverse_shear_strain` | (T, 2) | γ = (γ_xz, γ_yz), the reduced ∇w − β |
| `applied_force`, `reaction_force` | (N,) | vertical nodal forces, N; the reaction is nonzero only where w is held |
| `strain_energy` | scalar | J |
| `rounding_error_estimate` | scalar | what rounding still leaves, as a part of the deflection and rotation ([rounding](#solving-and-rounding)) |

Element values are averages over the triangle; curvature and the reduced shear
strain are linear on a triangle, so these are the centroid values.

Sign conventions: the in-plane displacement through the thickness is u_a = −z β_a,
so β → ∇w for thin plates. The rotations about the axes are θ_x = β_y and θ_y = −β_x.
M_xx = −D(w_xx + ν w_yy) in the Kirchhoff limit; D = E t³/(12(1 − ν²)), G = E/(2(1 + ν)).

## Method

Durán–Liberman type triangle: β is P2 (vertices and edge midpoints), w is P1, and
the transverse shear strain enters the energy only through its projection onto the
lowest-order Nédélec (first kind) space. The projection is fixed by the tangential
moment of every edge, ∫_e (β − ∇w) · τ ds, which P2 β (Simpson's rule) and P1 w give
exactly. Because the gradients of P1 functions lie in that space, the Kirchhoff
constraint can be met exactly by the discrete fields: thin plates do not lock and no
shear stabilization parameter is needed. The bending energy
½∫D[(1 − ν)κ:κ + ν(tr κ)²] and the shear energy ½∫k G t |γ_h|² are integrated exactly
(15 unknowns per triangle). A hard simple support at a node with tangent τ is
imposed by rotating that node's β into (n, τ) components and holding the τ one.

### Solving, and rounding

The matrix is factorized in a symmetric order after its diagonal is scaled to one, and with pivoting when those factors cannot be
trusted. The answer is then corrected until it settles. Since 2026-12-23 each correction starts from the forces of the strains
(displacements → curvature and shear strain → moments and shear forces → nodal forces) and not from the stored matrix. The
curvature and shear strain of a thin plate are small differences of large deflections and rotations, and the entries of the
matrix are rounded before those differences are formed. Correcting against the matrix therefore settled on an answer that was
off by about 1e-16 (span/thickness)² times a factor of the mesh. Through the strains the motion that strains nothing cancels
first, and plain double precision is enough.

| Square plate | t/a | Error of the deflection before | Now |
|---|---|---|---|
| Clamped at one edge, 1 µm, 32 × 32 cells | 5e-7 | 13 %, no warning | 2e-12 |
| The same, 16 × 16 cells | 3e-7 | 12 %, no warning | 3e-12 |
| Simply supported [0/90], 1 m, 16 × 16 cells | 1e-7 | 9 %, no warning | 2e-12 |
| Clamped at one edge, 1.7 m, 32 × 32 cells | 1e-6 | refused | 6e-12 |

The error is that of rounding alone, against the same equations solved with 80-bit residuals. `rounding_error_estimate` is the
size of the last correction relative to the deflection and rotation, about what rounding still leaves; it says nothing about
the mesh. When the last correction is above 1e-4 the solve is refused. Just before that, far below t/a = 1e-6, the corrections
shrink slowly and the error can be several times the estimate (seen: 2.1e-4 for an estimate of 4.3e-5 at 2.8e-8).

Time and memory of a clamped square plate with 20,808 triangles, one thread:

| | Before 2026-12-23 | Now |
|---|---|---|
| `solve_mindlin_plate` | 14 s, 0.91 GB | 9 s, 0.96 GB |
| `solve_laminated_plate`, [0/90] | 80 s, 3.4 GB | 13 s, 2.3 GB |

## Validation

The criteria were fixed before results; "registered, not met" marks a criterion that
was measured and is reported, not asserted, and stays as registered. "Post hoc" marks
a change made after a first result. E = 1 MPa, ν = 0.3, k = 5/6, p = 1 Pa, P = 1 N,
unit span. Errors: e_w = ‖w_h − w‖_L2/‖w‖_L2, e_β = |β_h − β|_H1/|β|_H1, e_M and e_Q
relative L2 errors, all on a seven-point degree-5 rule; orders from n = 32 → 64 on
`rectangle_mesh(1, 1, n, n)` and from meshine size 0.1 → 0.05 on the disk.
Exact fields: `refsol.mindlin_plate`. Tests: `tests/galerkin/test_mindlin_plate*.py`
(full tables with `OPENPHYSICS_MINDLIN_PLATE_FULL=1`), `tests/refsol/test_mindlin_plate_reference.py`.

| Case | Reference | Result |
|---|---|---|
| Pure-bending patch (quadratic w, β = ∇w, all edges prescribed), a disturbed 4 × 4 mesh and a meshine mesh, t = 0.1 and 1e-3 | exact | w, β within 2.3e-11, M within 1.8e-10 (bounds 1e-10, 1e-9); Q within 4.5e-13 of max M at t = 0.1. **Registered, not met: Q 5.6e-9 and 2.0e-9 of max M at t = 1e-3 (bound 1e-9).** The first run, before iterative refinement was added, also had M at 1.07e-9. Later, with OpenBLAS's Haswell kernels the working-precision refinement left β 1.10e-10 and M 1.4e-9 on the disturbed mesh at t = 1e-3 (2.3e-11 and 1.8e-10 with SkylakeX); the compensated residual gives β 1.0e-11, M 8.8e-11 and Q 2.9e-9 on every kernel (meshine mesh 1.4e-11, 1.3e-10, 3.0e-9) |
| Unsupported stiffness, one and two triangles, 2 × 2, 4 × 4 and a meshine mesh, t = 0.1 and 0.01 | three rigid modes | exactly 3 eigenvalues below 1e-9 of the largest, spanning the rigid modes within 7.7e-10 rad; the next is at least 3.1e-7 of the largest |
| Hard simply supported square, uniform p, t/a = 1e-1, 1e-2, 1e-3, 1e-4, n = 8 … 64 | exact Mindlin field w_K + M_K/(kGt) (Lévy series) | orders e_w 2.00, e_β 0.99, e_M 1.00 at every t; e_Q order 1.00 at t ≥ 1e-2 (0.89 at t ≤ 1e-3, reported); at n = 64 e_w = 3.2e-4 to 3.3e-4 and e_β = 4.8e-2 for every t (ratios 1.01 and 1.0002: no locking); Kirchhoff limit t = 1e-3, centre 3.4e-4 from Navier. Reaction balance ≤ 4.6e-11 for t ≥ 1e-3; **registered, not met: 6.8e-9 at t = 1e-4 (bound 1e-10)** |
| Circular plate, uniform p, clamped, hard and soft simple support, t/R = 1e-1, 1e-2, 1e-3, meshine disks | closed forms | e_w order 1.83 (clamped) and 2.10 (both supports); centre error 2.5e-3 and 1.8e-4 (bounds 1.7 and 5e-3). **Post hoc:** the first run used the averaged chord tangent for the hard support everywhere; at t = 1e-3 it gave a centre error of 8.5e-3 and an erratic sequence (6.4e-2 on the size-0.1 mesh, whose inserted boundary vertices put that tangent up to 1.2e-2 rad off the circle). The recorded circle's tangent is now used; the row above is the rerun |
| Central point force, hard simply supported square, t/a = 1e-3 | Navier (Kirchhoff); Mindlin differs by 4.2e-6 at (a/4, a/4) | at (a/4, a/4) 8.2e-4 at n = 64, order 2.00; ∫w dA within 3.4e-4. Reaction balance 8.1e-12 at n = 64 (bound 1e-10); 2.9e-10 when first judged, measured again 2026-12-24 with the Haswell and SkylakeX kernels. At the load point w grows with refinement (log singular in Mindlin theory; reported only) |
| Thin plate (t/a = 1e-3, n = 64) against scikit-fem 12.0.2's Morley (Kirchhoff) element, ex02's supports (left clamped, right and top simply supported, bottom free) and all sides clamped, values stored before this solver existed | nine points, Richardson-extrapolated | largest difference 9.4e-4 and 2.7e-3 of the largest value (bound 5e-3); the bottom row next to the free edge 9.4e-4 and 2.1e-3 |

## Limits

- Shear forces keep fewer digits than deflections, rotations and moments: the shear strain is a near-cancellation of β and ∇w.
  Seen: rounding errors of 2e-8, 2e-6, 2e-4 and 2e-2 of the largest shear force at t/a = 1e-4, 1e-5, 1e-6 and 1e-7. The
  `rounding_error_estimate` does not cover them.
- Plates too thin for double precision are refused. Where that begins depends on the supports, the mesh and the length: every
  case checked was solved down to t/a = 1e-6. Of plates clamped at one edge half were solved at 1e-7 and none at 1e-8.
- The shear force converges at order 1 for t/a ≥ 1e-2 and at about 0.9 for thinner
  plates on these meshes.
- Hard simple support on a curved edge without `boundary_curves` uses the chord
  tangents; for thin plates on unevenly split boundaries that partly clamps the edge
  (the circular row above, first run). Prefer meshes that record the curve, or soft
  simple support, which does not depend on the tangent.
- Static, linear, isotropic, one layer: no laminates (ABD), thermal loads, membrane
  action, elastic foundations, edge moments or line loads, curved
  elements or plate–solid coupling. [Natural frequencies](plate_shell_modes.md) and
  [linear buckling](plate_shell_buckling.md) use the same element.
