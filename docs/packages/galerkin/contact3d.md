# Frictionless contact of tetrahedral elastic bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/contact3d.md)

`galerkin.contact3d.solve_frictionless_contact_3d` solves small-strain contact
without friction between P1 tetrahedral elastic bodies, or between an elastic body
and a rigid triangulated surface. The meshes of the bodies need not match. It is the
3D counterpart of [contact2d](contact2d.md) and has the same shape. Results are the
displacement, strain and stress of each body, the contact pressure on each contact
surface, the contact area, the contact force, the support reactions and the history
of the active set.

Contact whose bodies slide over many elements is solved by
`solve_large_sliding_contact_3d` and `solve_large_sliding_frictional_contact_3d`
([Large sliding](#large-sliding)).

```python
import numpy as np
from galerkin.contact3d import (ContactPair3D, ElasticBody3D, RigidSurface3D,
                                solve_frictionless_contact_3d)
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh

mesh3d = box_mesh(0.01, 0.01, 0.01, 8, 8, 8)
held = {(int(node), axis): 0.0 for tag, axis in (("z0", 2), ("x0", 0), ("y0", 1)) for node in mesh3d.boundary[tag]}
block = ElasticBody3D(mesh3d, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=held)
# a sphere of radius 50 mm over the corner x = y = 0
patch = rectangle_mesh(0.02, 0.02, 16, 16)
x, y = patch.nodes.T - 0.005
nodes = np.column_stack([x, y, 0.01 + (x**2 + y**2) / (2 * 0.05)])
triangles = patch.triangles[:, ::-1]                                    # the normals point down, out of the sphere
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
- `contact_force` (3,) N on the slave body from this pair alone;
- `contact_area` (m², the paired slave area where `p_h > 0`). Each paired piece is
  cut at the zero line of `p_h`. Because inactive multipliers are exactly zero,
  `p_h > 0` on every slave triangle with an active corner, so the area is the
  paired area of those triangles; it overestimates the true area by about one ring
  of triangles. For a circular patch, `sqrt(A/π)` is the contact radius.

## Limits

- **Parts that nothing holds are refused before the solve.** Every separate part, and every part that meets the rest only
  along a line or at a point, must be held by its supports; the `ValueError` gives the number of free motions. The rule
  is that of the [linear solve](elasticity3d.md). Contact and friction do not count as supports,
  not even where they would stop such a part: contact holds along the normal while it presses, friction until it slips. Earlier
  releases returned displacements of 2.8e7 m for a 1 mm body hanging on one node.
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
- Not supported: friction in this function (see [Coulomb friction](#coulomb-friction)),
  large deformation, large sliding (the pairing is not updated here; see
  [Large sliding](#large-sliding)), self contact,
  dynamics, P2 elements (`QuadraticMesh3D`), bonded or spring interfaces, and JAX or
  PyTorch values.
- The weighted gaps are enforced at the multiplier nodes, so between nodes the
  pointwise gap can be slightly negative. A mesh whose slave triangles are larger
  than the contact patch resolves it with one or a few nodes.
- **A contact patch smaller than the slave triangles can be missed altogether**, and the force is then exactly 0. A rigid sphere of
  R = 50 mm pressed 5 µm into a 4 mm block off a node gives 0 N at an element size of 2 mm, against 3.66 N of Hertz. A pair without an
  active node whose surfaces overlap between the nodes is therefore checked:
  - `MissedContactError` (a ValueError) when the load made the overlap: it is at least half of the approach there, and the approach at least half of it
    (and it is deeper than the facets of a hollow surface, below).
  - `MissedContactWarning` otherwise, with the overlap and the approach: an overlap drawn into the geometry, or one small against the approach.
  - With friction a pair is refused only when no load step finds contact; otherwise the warning names the steps.

  Refine **both** surfaces until several slave nodes lie inside the patch. - **The facets of a hollow surface can be deeper than a clearance.** A facet of length h cuts about h²/8R into a hole of radius R. A shaft of
  R = 10 mm in a hole with 20 µm clearance, shifted by 10 µm, does not touch, but overlaps the facets of a hole of 53 edges. An overlap no deeper than these facets is
  never refused: a warning names their depth and says that a force of 0 may be right. Refining only the shaft then presses it against the chords: 794, 17,441
  and 23,896 N at 96, 192 and 384 edges. `CoarseContactWarning` says that the whole force may be the mesh's error when the overlap without contact
  is no deeper than the facets. Refine both surfaces, to facets well below the clearance. With as many facets on both, node on node, the warning can come although the force is right (4 % off for a pin with 24 facets).
- **Part of a contact can be missed too**, for example a second bump of the same rigid surface that comes down between the nodes. A `MissedContactWarning` says so when the
  surfaces of a pair with a force still overlap by at least a third of the largest overlap that the pair would have without contact. On cylinders and
  spheres of R = 50 mm the forces with more left than that were from 78 % too low to 30 % too high; resolved contact left less than 5 %. A second bump
  that comes in less than a third as deep as the first is not reported.
- **Surfaces that do not face each other never touch.** A pair whose slave surface nowhere faces the master along its normal, because a rigid surface is wound the
  wrong way round or lies beside the body, gives a force of 0 and a `MissedContactWarning`.
- **A patch of one or a few nodes carries a force that can be far off either way.** The same sphere at 1 mm gave 0.45 and 0.89 N on a box mesh, by the facets of the sphere,
  and 4.61 N on a Gmsh mesh. A `CoarseContactWarning` says so, unless one of the warnings above has, when the patch is fewer than 3 slave nodes across: none of its nodes has only
  active neighbours on the slave surface (a symmetry plane is no edge of the patch, and gaps of one node are bridged), and such patches carry more than half of the force.
  It also says so when the patch that carries most of the force has fewer than 3 elements from its middle to its edge.
  On a quarter model of the sphere, element size over contact radius 1, 0.5, 0.33 and 0.25 gave 1.53, 1.33, 1.21 and 1.19 of the Hertz force.
- **The largest pressure needs more elements than the force.** A `ContactPressureWarning` says that the contact itself is stiff enough and its largest
  pressure is not right: 3 to 6 elements from the middle of the patch to its edge (the largest pressure was 1.2 to 1.6 times Hertz's; at Poisson's ratios of 0.45 and 0.49 up to 2.4 times, with a force up to 16 % too high), or a largest
  pressure more than 12 % above the average around its node, when neighbouring nodes alternate near a Poisson's ratio of 0.5.
  **The elements below the surface count too**: a surface of 8 to 24 elements over bodies one element deep, to a depth of half the contact
  width, gave pressures 1.1 to 1.5 times Hertz's, and less than one element up to 3 times. Fewer than 2 elements to that depth raise
  `ContactPressureWarning` and less than 1 `CoarseContactWarning`, so refine both bodies to a depth of half the contact width, not only
  their surfaces. The count takes the coarser of the two surfaces when the master is elastic. Neither count sees bending or other deformation elsewhere in the bodies, which can put the force further off.
  Flat contact in which every slave node is active is never reported. No warning does not mean a converged force: compare two meshes.
- **Rounding in a slender body is neither corrected nor reported.** `solve_elasticity_3d` does both
  ([rounding in slender bodies](elasticity3d.md#rounding-in-slender-bodies)); the contact solves do not. Cantilevers of 40 cells
  under their own weight, the contact open, differed from it by up to 7.6e-6 of the deflection at a length/thickness of
  1000 and 1.4e-2 at 50,000 (Poisson ratio 0.49; 4.7e-7 and 1.1e-3 at 0.3; two OpenBLAS kernels).
- **The nodal pressure along a contact edge is not a pressure.** The multiplier of a
  slave node whose support is crossed by the edge of the contact along one line
  carries the force of a thin strip: in one independent check it was 3.5e9 Pa at
  E 1 GPa where the force over the contact area was 1e7 Pa. Use the contact force and
  area there.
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

## Coulomb friction

`galerkin.contact3d.solve_frictional_contact_3d` adds Coulomb friction (one friction
coefficient for sticking and sliding) to the same discretisation. It solves a load
path: `steps` is a sequence of `ContactLoadStep3D(bodies=[...], contact_pairs=[...])`.
Every step must use the same meshes, materials, prescribed DOFs, pairs and rigid
surface nodes and triangles. Prescribed displacements, loads and rigid translations
may change from step to step. Slip is measured from the previous step's converged
state (from zero before the first step), so the result depends on the path.

```python
from galerkin.contact3d import ContactLoadStep3D, solve_frictional_contact_3d

steps = [ContactLoadStep3D(bodies=[block_pressed], contact_pairs=[pair]),
         ContactLoadStep3D(bodies=[block_sheared], contact_pairs=[pair])]
result = solve_frictional_contact_3d(steps, friction_coefficient=0.3)  # or one value per pair
last = result.steps[-1].contact[0]
last.tangential_traction    # (n, 3) Pa, tangent to last.normal
last.slip                   # (n, 3) m, accumulated
last.state                  # 0 open, 1 stick, 2 slip
```

`linear_solver` is `"direct"` or `"amg"`, as without friction.

**Method.**

- The tangential multiplier `λ_T,j` of each slave node has two components in a nodal
  tangent basis `(t1, t2)`. The basis is orthogonal to the nodal normal `n_j`, which is
  the normalised sum of the normals of the paired slave faces at the node, each weighted
  by its paired `∫ φ_j`. The friction traction on the slave is `Σ λ_T,j φ_j`.
- The weighted slip of the slave relative to the master in a step is
  `Δs_j = ∫ φ_j Δ(u_s − u_m)·t_α,j dA`. It uses the same pieces and the same exact
  integration as the normal gap. A rigid master's translation enters it.
- The Coulomb condition is applied per node: `|λ_T| ≤ μ λ_N`. A node that sticks
  does not slip (`Δs = 0`). A node that slips has `λ_T = −μ λ_N Δs/|Δs|`, so friction
  opposes the slip.
- Each step is solved by a semismooth Newton method in the style of Hüeber, Stadler
  and Wohlmuth:
  - `A = {λ_N − c g > 0}`;
  - stick `= A ∩ {|λ_T − c Δs| < μ(λ_N − c g)}`;
  - the rest of `A` slips. The slip direction `d = t/|t|`, `t = λ_T − c Δs`, is
    linearised.

  Here `c = E_p / (shortest slave edge · largest ∫ φ_j)` at the nodes of pair p, with
  `E_p` the smaller of its two bodies' largest moduli (the slave body's for a rigid
  master; before 2026-12-24 the stiffest body's for every pair, below); the division by
  an area makes `c g` and `c Δs` tractions, because the gaps and slips are weighted (m³).
  Each iteration solves one dense nonsymmetric system on the active multipliers over
  the factored stiffness (or AMG-CG). Its rows are equilibrated, and the two rows of a
  slipping node are written along and across `d`. A backtracking line search on the
  norm of the complementarity residual damps the step. When no step down to 2⁻⁸
  reduces it, the full step is taken. A step ends when the sets repeat and the
  residual of the complementarity functions is at most 1e-12 of the largest
  multiplier. `ContactConvergenceError` (the class of contact2d, with the active,
  stick and slip sets of each iteration) is raised after 50 iterations.
- The first step starts from the nodes that touch before deformation, all sticking.
  Later steps start from the previous step's sets and multipliers.
- `solve_frictionless_contact_3d` is unchanged. Its results are bit-identical to
  those before friction was added: every result array of 14 frictionless cases hashes
  the same, with the default, Haswell and SkylakeX OpenBLAS kernels. With
  `friction_coefficient=0` the frictional solve gives the frictionless solution to
  1e-12.

**Results.** `FrictionalContact3DResult` holds:

- `steps`: one `FrictionalContactStep3DResult` per load step, with the fields of
  `FrictionlessContact3DResult`; its `active_set_history` holds the (active, stick,
  slip) slave nodes of each iteration;
- `friction_coefficient` per pair;
- `linear_solver`.

Each pair's `FrictionalContactSurface3DResult` adds these fields to the
frictionless ones:

- `normal` (n, 3), the nodal unit normal;
- `tangential_traction` (n, 3) Pa;
- `weighted_slip_increment` (n, 3) m³, `slip_increment` and `slip` (n, 3) m;
- `state`;
- `stick_area` (m²), the sum of `∫ φ_j` over the sticking nodes. For a circular
  stick zone, `sqrt(A/π)` is its radius (`sqrt(2A/π)` on a half model).

**Limits.**

- Coulomb is enforced per node with standard multipliers (a weak form of the
  pointwise law).
- One coefficient covers sticking and sliding; friction does not depend on velocity.
- Small sliding only; the pairing is fixed in the reference configuration.
- A body held only through contact is refused, as without friction.
- The nodal tangent basis is orthogonal to the nodal normal. On a curved slave
  surface it is not exactly tangent to each face. This was not validated: every
  validated slave surface is flat.
- **The Newton iteration is not globally convergent.** In post hoc runs (not
  registered cases), the Cattaneo–Mindlin case below was given an upper mesh that
  matches the lower one (M = N = 12 and 18). Its first step did not settle within 50
  iterations: at N = 12 the stick set jumped between about 35 and 70 nodes.
  `ContactConvergenceError` is raised in such a case; the history in it shows the
  sets.
- **Nonmatching meshes carry a spurious friction traction.** It appears even where
  the exact traction is zero, it is carried along the load path, and it makes the
  stick zone smaller than in theory (see the validation).

### Validation of friction

All criteria were fixed before any engine value of these cases existed. The numbers
are from Linux, Python 3.12, NumPy 2.5.4 and SciPy 1.18.1, with one OpenBLAS
thread. The tests and the bit-identity check give the same verdicts with
`OPENBLAS_CORETYPE=Haswell` and `SkylakeX`. The Cattaneo–Mindlin values at N = 6
and 9 agree between the kernels to 1.2e-12, with the same sets.

Five post hoc changes were made to the method after the first engine runs and before
the results below. The pre-registered text fixed none of them:

- the dense system is row-equilibrated;
- the two rows of a slipping node are written along and across `d`;
- a step ends on the complementarity residual (1e-12) instead of the multiplier
  update (1e-10), which stalled at a rounding floor near 1e-8 for a node that
  slips by almost nothing;
- the complementarity constant is divided by the largest `∫ φ_j` (the registered
  `c` was the frictionless `E_max / shortest edge`), because with it the sets of the
  Cattaneo–Mindlin case cycled;
- a backtracking line search, without which the oblique slip of B4 oscillated.

**B, exact uniform states (criterion 1e-9).** A block (6×5×3 cells, E 1 GPa, ν 0.3,
μ 0.3) is pressed onto a rigid plane by its top face (D_n = 5e-5 m) and sheared. The
exact lateral tractions are applied on its sides. Its state is uniform and exact. It
sticks while `|D_t| < μ(λ+2G)D_n/G = 5.25e-5 m`, which is the threshold Q = μN.

- B1: at 0.99 of the threshold every node sticks with Q/μN = 0.99. At 1.01 every
  node slips with Q/μN = 1 and slip 0.01 · 5.25e-5 m.
- B2: the path press → 0.9 (stick) → 1.5 (slip) → (1.5, 1.0) (slip at 45° to the
  axis) → 0 ends in stick. The residual slip (0.7929, 0.2929) · 5.25e-5 m and the
  residual traction `G s/H` remain.
- B3: B2 driven by translating the rigid plane gives the same slips and states.
- B4: two nonmatching elastic boxes (two materials) along the same kind of path,
  also rotated by R_z(30°) R_y(20°) R_x(40°).
- B5: with μ = 0 the frictional solve gives the frictionless solution (rigid cap).

All of B1 to B5 hold within 1e-9 (B5 within 1e-12). This includes displacement,
λ_N, the λ_T vectors, slip and the states. The largest error in B1 to B3 is 7.7e-14.

**CM, Cattaneo–Mindlin partial slip and Mindlin–Deresiewicz unloading (exact fields,
mesh convergence).**

- Setup:
  - Two identical bodies (E 1 GPa, **ν = 0**, μ 0.3). The relative curvature is
    1/R = 1 m⁻¹, on the upper body; the contact radius is a = 1 mm.
  - With identical materials the normal and tangential responses do not couple.
    With ν = 0 a tangential traction moves the surface only along itself, so the
    Cattaneo–Mindlin solution, with slip parallel to the load everywhere, is exact in
    3D.
  - The half model y ≥ 0 uses a lower block [−1.6a, 1.6a] × [0, 1.6a] × [−1.6a, 0]
    with (2N, N, N) cells, which is the slave. The upper block has (2M, M, M) cells,
    is nonmatching (M = 5, 7, 9, 14 for N = 6, 9, 12, 18), and has its bottom bent to
    `r²/(2R)`.
- Exact fields:
  - The exact half-space fields are prescribed on the outer faces. They are the
    Hertz field and the field of superposed Hertz-shaped tangential tractions,
    integrated from the Boussinesq and Cerruti point-load solutions by Gauss
    quadrature.
  - The upper body adds the closed-form tangential approach, so a correct Q checks
    the closed-form compliance.
  - Before any engine value, the kernels were checked against Navier's equations
    (≤ 9.3e-7), the free surface (≤ 5.3e-7) and their resultants (≤ 4.2e-12). The
    quadrature was checked against adaptive integration (≤ 7.5e-15). The closed-form
    surface displacements were checked against polar integration (≤ 4.6e-16), and the
    two closed forms of the approach against each other (≤ 2.5e-15).
- Steps:
  1. Hertz;
  2. Q/μP = 0.25 (stick radius c = 0.9086a);
  3. Q/μP = 0.5 (c = 0.7937a);
  4. back to 0.25 (the zone that does not slip in this step, 0.9565a);
  5. back to 0 (0.9086a; the residual traction and approach remain).

| Criterion | Registered | Result |
|---|---|---|
| CM1 stick radius `sqrt(2A/π)` | within 1.5 h at N ≥ 9, steps 2–5 | **registered, not met**: 1.56 h at N = 18, step 4; all others ≤ 1.36 h |
| CM2 forces at N = 18 | P within 2 % (steps 1–5); Q within 3 % (steps 2–4); step 5 \|Q\| ≤ 3 % of μP | **registered, not met**: Q 3.03 % at step 2 (1.52 % and 2.31 % at steps 3, 4); P ≤ 0.74 %; step 5 0.35 % |
| CM3 L2 orders (least squares, N = 6–18) | pressure ≥ 0.85 (steps 1, 3); tangential traction ≥ 0.7 (steps 2–5) | **registered, not met**: pressure 1.08 and 1.08; traction 0.47, 0.85, 0.65, 0.41 |
| CM4 locked-in traction after unloading | stick set non-empty, largest stick \|λ_T\| ≥ 0.01 μp0 at step 5 | met: 131 sticking nodes at N = 18, largest 95 × 0.01 μp0 |

The stick zone is always smaller than in theory, by 0.7 to 1.6 h. In step 1, where
the exact traction is zero, the stuck nodes already carry a friction traction of up to
0.6 μp0 at N = 18, and its L2 error falls only at order 0.62. The same happens on
nonmatching meshes in 2D (see [contact2d](contact2d.md#validation-of-friction)). The
tangential traction error of the later steps stays near this step-1 error (17.5 at
N = 18 against 18.8 to 27.2 Pa·m in steps 2–5).

**A, the iterative path.** `linear_solver="amg"` agrees with the direct solve, with
the same sets; the criterion was 1e-7:

- on B2, within 9.9e-13 (displacement) and 3.9e-12 (λ_T);
- on CM at N = 9, within 2.8e-10.

**C, in every step of every run above:**

- Each step ended within 26 iterations.
- Normal multipliers were non-negative, with exactly zero on open nodes.
- `|λ_T| ≤ μ λ_N` held to 3.3e-12, and slipping nodes were on the bound to 3.3e-12.
- Stick slip was at most 9.6e-17 of the largest displacement.
- Dissipation was non-negative to rounding.
- Each body balanced to 7.7e-14.

**E, error injections.** Five deliberate errors were each caught by
`test_contact3d_friction.py`: a flipped friction sign, μ dropped from the bound, slip
measured from zero at every step, the second tangent direction dropped, and the rigid
translation left out of the slip. A one-ulp change of the frictionless quadrature
weight changed 133 of the 228 hashes of the bit-identity check.

A stored-value comparison with an independent tool was not done for friction.

`tests/galerkin/test_contact3d_friction.py` checks:

- B1 to B5;
- Coulomb admissibility and dissipation on a rigid cap sheared along a path;
- the AMG path;
- the refusals and the convergence error.

## Large sliding

`solve_large_sliding_contact_3d(steps)` (frictionless) and
`solve_large_sliding_frictional_contact_3d(steps, *, friction_coefficient)` (Coulomb)
solve contact in which the bodies slide over many elements. Both handle a deformable
slave against a rigid triangulated master (a plane, a sphere or a cap) or against
another deformable body. Pairing, normals, gaps, mortar integrals and slip are
evaluated in the current configuration x = X + u and linearised completely, so each
load step is one semismooth Newton iteration on the displacement and the multipliers.
The bulk stays small-strain linear elasticity on the reference mesh. That is exact for
large rigid translations: a rigid master translated along a path, or an elastic body
whose prescribed displacement includes a large translation.

```python
from galerkin.contact3d import (ContactLoadStep3D, ContactPair3D, RigidSurface3D,
                                solve_large_sliding_frictional_contact_3d)

steps = [ContactLoadStep3D([block], [ContactPair3D(
             (0, "z1"), RigidSurface3D(cap_nodes, cap_triangles,
                                       prescribed_displacement=(s, 0.0, -depth)))])
         for s in path]                                    # the cap slides over the block
result = solve_large_sliding_frictional_contact_3d(steps, friction_coefficient=0.3)
last = result.steps[-1]
last.contact[0].tangential_traction                      # Pa, on the slave nodes
last.residual_history                                    # the scaled residual of each Newton iterate
```

### Inputs and results

- `steps`: `ContactLoadStep3D` load steps, as for `solve_frictional_contact_3d`. Every
  step has the same meshes, materials, prescribed DOFs, pair structure and rigid
  nodes and triangles. Prescribed displacements, loads and rigid translations
  change. Otherwise a ValueError names the step.
- `friction_coefficient`: a scalar ≥ 0 or one value per pair (frictional function).
- `linear_solver`: `"direct"` only; `"amg"` is refused with a ValueError.
- Returns `LargeSlidingContact3DResult(steps, linear_solver)` or
  `LargeSlidingFrictionalContact3DResult(steps, friction_coefficient, linear_solver)`.
  Each step has the fields of `FrictionlessContact3DResult` (frictionless) or of
  `FrictionalContactStep3DResult` (frictional), at the final current geometry. The
  contact `coordinates` are the slave nodes' reference positions; add the
  displacement for the current ones. Only nodes whose mortar weight ∫φ_j dA exceeds
  1e-12 of the largest are listed (`WEIGHT_FLOOR`).
- The Newton history of each step: `residual_history` (the scaled residual of each
  iterate, starting at the predictor), `step_lengths` (the line-search step of each
  iteration), `topology_changes` (whether the clip topology changed in each
  iteration), `residual_floor` (the round-off floor of the final residual),
  `stopped_at_floor` and `frozen_topology_steps` (see the method).
- The frictional slip increment is the objective mortar slip of the step:
  ĝ_T,j = τ_jᵀ [Σ_k D_jk Δx_k − Σ_l M_jl Δy_l], with the current mortar matrices D and
  M, the current nodal tangents τ_j and the displacement increments Δ since the
  previous step's converged state (since the reference configuration for the first
  step). A common translation of both bodies gives no slip.

### Method

- **Geometry in the current configuration.** Each slave triangle (current normal
  n_f) is paired with the master triangles that face it. Each is projected along n_f
  and clipped against the slave triangle, as in the small-sliding solver. Every vertex
  of the clipped polygon is labelled as a slave corner, a projected master corner or
  the intersection of a slave edge with a master edge. With these labels fixed, the
  weighted gaps g̃_j = ∫ φ_j g dA, the mortar matrices D and M, the nodal weights and
  the slip are smooth functions of the corner positions. They are continuous across
  changes of the labels; only their derivatives change there.
- **Exact derivatives.** These functions are evaluated on value, gradient and Hessian
  "jets" over the local degrees of freedom of each face pair (9 slave, plus 9 master
  for an elastic master). That is the chain rule carried out exactly; no finite
  differences are used in the solver. Nodal normals are area-weighted averages of
  the face normals. Each node's tangent axes come from the coordinate axis least
  aligned with its normal at the start of the step, held fixed within the step.
- **Newton step.** The residual is R_u = K u − f − B_Nᵀ λ_N − B_T^fᵀ λ_T, with
  B_N = ∂g̃/∂u. The friction force is B_T^f λ_T = λ_T τ·(D δx − M δy): the traction
  does work on the material points. The complementarity functions are those of
  `solve_frictional_contact_3d`. The tangent contains the geometric stiffness
  Σ λ_N ∇²g̃, the derivative of the friction force through D, M and τ, and the full
  derivative of the slip in the Coulomb rows. The system is not symmetric.
- **Linear algebra.** K_ff is factored once (SuperLU). Each Newton step is solved from
  a dense system on the contact degrees of freedom and the multipliers, with cached
  columns of K_ff⁻¹ restricted to the contact surfaces. Two passes of iterative
  refinement against the sparse system follow. This is the same step as factoring
  the whole bordered system (to round-off), at a fraction of the cost and memory.
- **Line search and stop rule.** Backtracking on the residual norm, as in the
  small-sliding solver. Near the floor, a failed search is repeated with the clip
  topology of the iterate held fixed, before the full-step fallback. A step stops
  when its sets repeat and the scaled residual is at most 1e-12 (`NEWTON_TOLERANCE`).
  It may also stop at the round-off floor of the iterate (`residual_floor`), when the
  floor is at most 1e-9 and the last update is at most 1e-9 of the deformation and
  multiplier scales (`FLOOR_LIMIT`). A step with no contact stops once its (empty)
  sets repeat: the contact-free predictor solves it. After 50 iterations a
  `ContactConvergenceError` is raised.
- **Translation-exact data.** The iterate of a step is held as a predictor plus an
  increment. The predictor is the previous state plus the change of the
  contact-free solution, with each body's mean translation carried exactly. K u and
  the contact positions are formed relative to each body's mean, and the slip from
  displacement increments. A body moved far therefore keeps the precision of its
  deformation.
- **Tie rule.** As in the 2D large-sliding solver, an active node whose trial
  tangential value lies within `LARGE_TIE_TOLERANCE` = 1e-9 of the Coulomb bound keeps
  its stick or slip state.

### Limits of large sliding

- **Small strain, no large rotations.** The bulk is linear elasticity on the reference
  mesh, which is not invariant under rotation. A rigid surface only translates, so
  rolling is not modelled. Use the functions for bodies that translate far but strain
  and rotate little. The traction error of up to |ε_t,master − ε_t,slave| of the 2D
  large-sliding solver applies here too.
- **Very different stiffness within a body.** Each pair's complementarity constant
  follows the smaller of its two bodies' largest moduli, so a stiff body whose contact
  face is a layer 1e4 times softer is scaled by the stiff modulus and may not settle
  (with friction no row settled; below). Model such a layer as its own body.
- **Faceted surfaces.** The contact surfaces are the triangulations themselves, with
  no smoothing. A rigid sphere is as accurate as its facets: facets of h/4 give a gap
  error of about (h/4)²/(8R).
- **Cost.** The clipping and the jets run in Python. On the machine of the validation,
  on one thread, the k = 1 Hertz path below (32,175 DOFs, 41 steps) took 32 minutes,
  92 % of it in the geometry, and the k = 2 path (157,194 DOFs) 3.1 hours, 82 % in the
  geometry, 15 % in the linear algebra; its factorization of K_ff held 3.0e8 entries
  (3.6 GB) and the run peaked at 10.6 GB. The two-body paths at k = 2 (157,422 free
  DOFs) took about an hour each and peaked at 10.4 GB. Not supported: self contact,
  dynamics, AMG, dual multipliers, P2 elements, and JAX or PyTorch values.
- **Solutions on a topology boundary converge linearly.** When the solution lies
  exactly on a change of the clip topology, for example a slave boundary edge exactly
  on a master edge, Newton converges linearly and the topology can alternate between
  zero-area pieces. The step then stops on the residual (above).
- **The large-sliding solvers check the slave surface too**, both the frictionless and
  the frictional one. They do not take the check of the small-sliding solvers above;
  after a solve they look at the final positions. A master triangle that lies inside the
  slave body, at the vertices of its overlap with a slave face away from every active
  node, deeper than `PENETRATION_FRACTION` = 1e-3 of the face size raises
  `MissedContactWarning`; so does a master edge or face without a vertex inside (a rigid
  ridge 0.02 deep between two node lines, with its vertices 25 m outside the block, on
  4 to 16 cells), and an overlap that crosses the slave face however deep (ridges 1.5 and
  2.5 deep on faces of 1.25). A master triangle that lies wholly deeper than one face is
  not looked at. When the pair carries no force at any step, the solve is refused with
  `MissedContactError` (a ValueError), as in the small-sliding solvers; each warning and
  error begins with the pair and the step (`contact pair 0, step 3: …`), one per pair.
  Patches of active slave nodes no more than one node wide (none of
  their nodes has all its slave-surface neighbours active) that carry more than
  `THIN_SHARE` = 50 % of the pair's force raise `CoarseContactWarning`, with that share.
  A rigid sphere (R 50, pressed 0.02, contact radius a = 1) on a block 10 × 10 × 5 gave
  no force, and is refused, at all five positions with slave faces of 2.5a and 3.3a,
  `CoarseContactWarning` at every position from 1a to 1.67a but one (no force, refused),
  and at three of five with 0.5a (1.33 times the half-space
  Hertz force, the block being 5a thick), as the small-sliding check does. A rigid
  cylinder (R 10, 0.02 deep) with its axis over a node line gives 9 active nodes in one
  line and `CoarseContactWarning` on 8 to 32 cells across, where its force was 27 % to
  45 % too low in the small-sliding solver.
- **Fragments beside a resolved patch.** Under a flat punch whose edges do not lie on
  mesh lines, the partly covered slave faces at its edge leave small open regions and
  fragments inside the punch (patches of 1 to 13 nodes beside one of 78). They are
  reported only when the thin patches carry more than half of the force.
- **A rigid surface wound the wrong way round** faces away from the slave and is never
  paired: the force is 0 and the large-sliding solvers do not say so (a plane 0.02
  inside a block). Wind the triangles with their normals toward the elastic body.
- **Coinciding mesh lines.** Two blocks whose mesh lines coincide on the contact face
  (4 × 4 × 2 on 8 × 8 × 2 cells, pressed 1 mm) put the solution on such a boundary: the
  active set repeats while the clip topology changes in every iteration, and the residual
  falls only to 9e-11 before it returns to 1.4e-8. A step that reaches the iteration cap
  is solved again from its start: once the topology has changed in `TOPOLOGY_CYCLE` = 3
  consecutive iterations with the same sets at a residual of at most
  `TOPOLOGY_FREEZE_RESIDUAL` = 1e-6, it is fixed for the rest of the step, and the
  solution is accepted only when its residual on the topology clipped again at it is at
  most `TOPOLOGY_CHECK_FACTOR` = 1e5 times the tolerance (1.0e4 on those blocks);
  otherwise ContactConvergenceError says to offset one body by a small fraction of an
  element. The blocks then settle in 17 iterations, within 2.5e-9 of the same blocks
  offset by 1e-9 m, and the step's `fixed_topology` is true (`frozen_topology_steps`
  counts only the line-search repeats on a fixed topology near the floor). A step that settled
  before is not changed (the fix only follows the cap).
- **A turned body is strained spuriously.** The large-sliding solvers are linear in the
  strain. A wheel sector (R 1 m, half angle 0.6 rad, 0.2 m thick, E 1 MPa, ν 0.3,
  30 × 2 × 6 cells) pressed 10 mm on a rigid plane and rolled frictionlessly by its held
  top has a normal force 3.7 % too large at 0.025 rad, 31 % at 0.1, 124 % at 0.2 and
  450 % at 0.4 rad; 1 % is reached at 0.008 rad (0.019 rad on 60 × 2 × 12 cells). A
  body whose mean rotation exceeds `ROTATION_LIMIT` = 0.005 rad, or whose elements turn
  by more than `ELEMENT_ROTATION_LIMIT` = 0.03 rad (the volume-weighted 95th percentile),
  raises `ContactRotationWarning`. The second limit is for bending, where the mean stays
  near 0: a strip 1 × 0.1 × 0.05 m clamped at both ends and pressed at mid-span by a
  rigid cylinder by one and two thicknesses turns its elements by 0.146 and 0.286 rad
  (mean 1.4e-4 and 2.5e-4) and keeps F/w at 3.57e5 N/m, where the membrane force of a
  clamped beam makes the stiffness 1.70 and 3.68 times the linear one (an independent
  check). The wheel pressed without rolling already turns its elements by 0.0225 rad, so
  bending below the limit is not reported: by the same beam, about 3 % at a fifth of a
  thickness (an estimate). The small-sliding solvers do not check rotation: that wheel
  turned by 0.1 rad in one step gives 2080 N against 1669 N. With friction 0.3 the tangential force of that wheel does
  not settle: T/N is −0.018 after pressing, −0.075 at 0.06 rad and −0.115 at 0.1 rad,
  still growing. The tangential force of rolling in 3D is not usable.

### Validation of large sliding

Every criterion below was fixed before any engine value for it existed. The numbers
are from Linux, Python 3.12, NumPy 2.5.4 and SciPy 1.18.1, with
OPENBLAS_NUM_THREADS=1. h is the slave element size.

Changes to the registered method were made after development runs of the patch
tests and before any criterion was judged. No threshold was changed:

- the friction force is the work of the traction on the material points,
  τ·(D δx − M δy), not the derivative of the slip increment, which gave spurious
  normal forces after a long slide (1.31e6 Pa against the exact 2.69e5 Pa);
- a step may stop at the round-off floor of its residual (above), and the clip
  topology need not repeat, because a solution on a topology boundary can alternate
  between zero-area pieces;
- near the floor a failed line search is repeated with the clip topology held fixed;
- one factorization of K_ff and the Schur solve replace a factorization of the
  bordered system per iteration, which would not fit the memory of the validation
  machine at k = 2. A test compares the two solves on a frictional elastic-elastic
  step and a rigid-cap path;
- a step without contact stops once its sets repeat;
- the tie rule and the translation-exact predictor and slip, found on the
  objectivity case O before it was judged.

**Cases.**

- **P_r (rigid plane).** A block 1 × 1 × 0.5 (6 × 5 × 3 Kuhn cells, E 1 GPa, ν 0.3)
  on a rigid plane of 9 × 7 triangles rotated by 17° about z, so that triangle edges
  cross the block at every step. The block's top carries the exact uniform field
  and its sides the uniform state's tractions. The top is translated by |T| = 0 …
  3.29 along 30° in 13 steps; frictionless, and with μ = 0.3 (pressed, sheared beyond
  the slip threshold, then translated in full slip).
- **P_d (two elastic blocks).** A slave block 1 × 1 × 0.5 (5 × 7 × 3 cells,
  E 3 GPa, ν 0.2) slides over a master block [0, 4] × [0, 3] × [−0.5, 0] (16 × 12 × 2
  cells, E 1 GPa, ν 0.3) in a confined uniform state, along a 13-step path through
  four translations aligned with the master's cells and nine between them. The
  uncovered master cells carry the uniform traction at the aligned translations.
- **G (pairing changes).** A rigid 3 × 3 triangle grid, rotated by 17° and tilted by
  5°, translated over a 4 × 4 slave patch along a line through a slave corner and
  along a slave edge, sampled at N = 500 … 4000 points.
- **H (rigid sphere).** A rigid triangulated sphere (R 50 mm, a = 1 mm, facets
  ≤ h/4) slides from s = −2a to 2a along 30° in 41 steps over a block
  [−6a, 6a] × [−5a, 5a] × [−5a, 0] (E 1 GPa, ν 0.3), uniform h = a/2, a/4, a/8
  (k = 0, 1, 2) near the contact and graded outward. The exact Hertz half-space
  field, by Gauss quadrature of the Boussinesq and Cerruti solutions, is prescribed
  on the sides and bottom at each s.
- **S (elastic sphere, full slip).** An elastic body with a spherical bottom slides
  over the H block, both E 1 GPa, ν 0.3, μ = 0.3. With identical materials the
  normal and tangential problems decouple exactly (Johnson, *Contact Mechanics*,
  §7.1–7.2): q = μp with the Hertz p. The half-space fields of p and q are
  prescribed on both bodies.
- **T (Mindlin partial slip).** The S bodies, translated apart by 2.3a without
  contact, pressed to the Hertz load and then sheared to Q/μP = 0.25, 0.5 and 0.75;
  the Cattaneo–Mindlin stick radius and traction are the reference. T0 is the same
  without the translation.
- **Z (constant cross section).** The 2D large-sliding cases as 3D bodies one cell
  thick, against `solve_large_sliding_contact_2d` and
  `solve_large_sliding_frictional_contact_2d` on the same section.
- **L (small-sliding limit).** The rigid sphere of the small-sliding tests and a
  sheared cap path, against `solve_frictionless_contact_3d` and
  `solve_frictional_contact_3d`, with the problem scaled by σ = 1, 0.1, 0.01.
- **O (objectivity).** One extra step translating both bodies by three block widths,
  from a partly stuck state and from a state in full slip.

Before any engine value, the half-space references were checked: Navier's
equations, the free surface, the force resultants, the quadrature against adaptive
integration, the Hertz surface displacement and the Mindlin tangential displacement,
all within their registered bounds (the largest error about 1e-14).

| Criterion | Registered | Result |
|---|---|---|
| B0 the existing contact3d solves (510 hashed fields) | bit-identical to the base, each OpenBLAS kernel | met: default, Haswell and SkylakeX |
| Q0 jets of g̃, D, M, w and the slip (200 random face pairs, half near a topology change) | smallest relative error ≤ 1e-8 (gradient), ≤ 1e-6 (Hessian); slope ≥ 1.8 | met: ≤ 3.1e-9 and ≤ 1.3e-9; slope ≥ 1.91 |
| Q0 jets of the nodal normals and tangents (a curved patch) | as above | met: 8.9e-11 and 6.1e-11; slope 2.00 |
| Q1 Newton matrix against central differences of the residual (sets frozen), 5 directions | ≤ 1e-7 at the best ε; slope ≥ 1.8 where the error is above 1e3 × its floor | met at 9 states: 2.6e-11 to 6.6e-9; slope 2.00 to 2.03 (T and S), not measurable elsewhere |
| Q2 after the last set or topology change, with full steps | at the tolerance in ≤ 5 iterations; observed order ≥ 1.8 | **registered, not met**: 1.14 (S, k = 0) and 1.78 (S, k = 1), both in the approach step, and 1.60 (P_r rotated, frictional, the step into slip), each the first triple after the last change from a residual of 3e-4 to 0.4; all other measured orders 2.1 to 5.4; at most 4 iterations after the last change |
| G1 consecutive samples of g̃, D, M, w | the largest difference falls ≥ 1.9× per doubling of N; ≤ 10 × (largest derivative) × step | met: 2.00, 2.00, 2.00; 0.10 of the bound |
| G2 derivatives away from the topology changes | consecutive derivatives within 1e-6 | **registered, not met**: 2.4e-2 at N = 500 to 3.1e-3 at N = 4000, falling as 1/N, the same at the changes |
| G2 topology changes found | equal to those predicted from the geometry | **registered, not met**: every predicted change found (71 at N = 500, 80 at N ≥ 1000), with 221, 409, 915 and 1365 more at N = 500 to 4000 |
| P_r1 displacement, pressure, traction and slip | 1e-9 at every step, path and single step | met: ≤ 8.5e-12 |
| P_r2 rotated by (30°, 20°, 40°) | 1e-9 | met: ≤ 1.7e-11 |
| P_r3 dissipation over forward and back slip | μN × slip length to 1e-9 | met: 5.4e-14 |
| P_d1 frictionless path, at the aligned translations | 1e-9 | met: 3.5e-11 |
| P_d1 full slip, single step to each aligned translation | 1e-9 | met: 3.2e-11 |
| P_d1 full slip along the 13-step path | 1e-9 | **registered, not met**: 1.94e-5 |
| P_d2 every slave node active; contact forces equal and opposite | 1e-12 | met: 1.9e-16 |
| P_d3 rotated by (30°, 20°, 40°) | as P_d1, P_d2 | met: path 2.4e-10, single steps 1.1e-10 |
| H1 force at k = 2 | \|P_h/P − 1\| ≤ 3 % at every step; falling from k = 0 to 2 | met: ≤ 2.59 %; falling at the four registered positions |
| H2 tangential force at k = 2 | \|F_t\| ≤ 2e-3 P | met: ≤ 8.7e-5 P |
| H3 pressure centroid, k ≥ 1 | \|c_h − s\| ≤ 0.25 h | met: ≤ 0.034 h |
| H4 pressure L2 order, k = 0..2 | ≥ 0.8 at every step | met: ≥ 0.832 |
| H5 translation invariance at k = 2 | ≤ 1 % | met: 0.58 % |
| H6 path against single step, k = 0, 1 | 1e-8 | met: ≤ 5.3e-13, same nodes |
| S1 force at k = 2 | \|P_h/P − 1\| ≤ 3 %; falling with k | met: ≤ 1.95 %; falling |
| S2 force ratio | \|Q_h/P_h − μ\| ≤ 1e-9 at every judged step | **registered, not met**: 4.3e-4 at k = 0, 1, 2. The total forces along fixed axes mix in the tangential component of the pressure on the deformed surface (as in 2D). For reference only, the ratio of the friction traction alone is within 2.9e-6, and every slipping node is on the Coulomb bound to 5.7e-14 |
| S3 pressure centroid, k ≥ 1 | ≤ 0.25 h | met: ≤ 0.034 h |
| S4 every active node slips; traction against the relative velocity | within 1e-9 rad | **registered, not met** at k = 1 only: 4.0e-9 rad at one step (all others ≤ 5e-11); met at k = 0 (1.2e-12) and k = 2 (3.7e-11) |
| S5 translation invariance at k = 2 | ≤ 1 % | met: 0.38 % |
| S6 pressure L2 order | ≥ 0.8 | **registered, not met**: 0.761 (0.754 without friction) |
| T1 stick radius √(A_stick/π) | \|c_h − c\| ≤ 0.5 h at k = 1, 2 | **registered, not met**: 0.53–0.81 h (k = 1), 0.58–1.05 h (k = 2), the computed stick zone smaller than in theory; post hoc, the radius between the outermost stuck and the innermost slipping node is within 0.01–0.46 h (k = 1) and 0.02–0.21 h (k = 2) of c: the area of the stuck nodes' weights undercounts the stick zone (see below) |
| T2 tangential force at k = 2 | \|Q_h/μP_h − Q/μP\| ≤ 0.03 | met: ≤ 0.0103 |
| T3 tangential traction L2 order | ≥ 0.8 | **registered, not met**: 0.365–0.794 |
| T4 both placements | both meet T1–T3; c_h within 0.5 h | **registered, not met** (T1, T3); c_h within 0.13 h (k = 2) and 0.22 h (k = 1): met |
| Z1 force per depth against 2D at k = 3 | ≤ 0.5 % | met: 0.01 % |
| Z1 centroid against 2D | ≤ 0.25 h | met: ≤ 0.002 h (k = 3) |
| Z1 order of the 3D–2D difference, k = 0..3 | ≥ 0.85 | met: 2.18 |
| Z1 force against plane-strain Hertz at k = 3 | ≤ 1 % | met: 0.46 % |
| Z2 force ratio | Q/P = μ to 1e-9 | **registered, not met**: 7.7e-4, the same in the 2D solver (7.7e-4): the contact surface is tilted in the current configuration |
| Z2 pressure centroid | within 0.25 h of −(8/3)γa at k ≥ 1; negative at k = 3 | met: ≤ 0.152 h; −0.082 a |
| Z2 force against 2D at k = 3 | ≤ 0.5 % | met: 0.01 % |
| M1 contact forces of the two bodies | sum ≤ 1e-12 of Σ\|f\| | met: ≤ 7.1e-16 |
| M2 contact moment, frictionless | ≤ 1e-12 of \|F\| L | met: ≤ 1.6e-16 |
| M with friction (reported) | — | 8.3e-9, 1.2e-9, 2.4e-10 at k = 0, 1, 2: it equals the couple Σ_j G_j × t_j of the friction traction over the vector weighted gap G_j = ∫ φ_j (x − y) dA to 1.3e-16 (k = 0, 1) |
| M3 each body balances | 1e-9 | met (C) |
| X1 iterations on the H and S paths, k = 1, 2 | ≤ 25 | met: at most 13 |
| X2 force change between consecutive steps | ≤ 1 % (k = 1), 0.5 % (k = 2) | met: 0.68 %, 0.20 % |
| X3 active set | one edge-connected patch of slave faces | met: one patch at every step (H, S and SF at k = 1, 2; the faces with an active node) |
| C every step of every run | as registered | met, except one step: **registered, not met**: dissipation −1.04e-15 against ≥ −1e-15 relative (S, k = 2, the approach step) |
| L0 sets at σ = 1, 0.1, 0.01, both solvers | the same | met |
| L1 difference to the small-sliding solve | ≤ 10 · max\|u\|/h | met: 1.4e-2, 1.4e-3, 1.4e-4 (bounds 0.98, 0.098, 0.0098) frictionless; 8.1e-2, 8.3e-3, 8.6e-4 (bounds 0.97, 0.097, 0.0097) frictional |
| L2 fall per decade of σ | ≥ 5× | met: 9.7 and 10.0; 9.7 and 9.7 |
| O slip after a common translation | ≤ 1e-12 · max\|u\| · max w | met: ≤ 1.7e-16 |
| O stick set and iterations | unchanged; ≤ 2 Newton iterations | met: 1 (end of T, partly stuck), 2 (P_d, full slip) |
| O tractions | unchanged to 1e-10 | **registered, not met**: P_d tangential 1.29e-10 (pressure 3.1e-11); end of T 6.8e-13 |
| K new tests, B0, H and S at k = 0, 1 under Haswell and SkylakeX | same verdicts; within 1e-9, same sets | met: the same verdicts (all tests pass under both); H and S at k = 0, 1 within 3.3e-11 (Haswell) and identical (SkylakeX), the same sets |
| E1–E9 injected errors | each fails ≥ 1 test | met: all nine |
| X0 a published 3D large-sliding benchmark | not planned (finite strain) | not done |

**The cause of the P_d path result.** At the nine translations between the aligned
ones the uncovered master cells carry the uniform traction only where a cell is
uncovered as a whole, so those states are not uniform. Each later step starts from
that history, and its slip direction, hence its traction direction, keeps it. The
frictionless path, the single steps and a path through the aligned translations
only (post hoc, not registered) are exact to 3.1e-11. Post hoc, with the traction of
the partly covered cells applied pointwise, the error falls with the master mesh:
3.4e-6 (16 × 12 cells), 2.2e-6 (32 × 24) and 5.5e-7 (64 × 48).

**The cause of G2.** The registered path runs a master vertex exactly along a slave
edge line. Round-off then decides whether zero-area pieces exist, so the code finds
many more topology intervals than the geometry predicts. The values and their
derivatives are continuous there: the derivative differences scale with the step,
and at the changes they differ no more than elsewhere. Post hoc, with the path moved
1e-3 off that line, the changes found are exactly the predicted ones.

**The cause of the O tractions.** The P_d step before the translation stopped at its
round-off floor (2.3e-11): its positions are held to the last bit of a 0.9 m slide.
The translated step converges slightly further.

**The cause of S4 at k = 1** (post hoc, a re-solve with output per node). The node at
4.0e-9 rad has just entered contact: its λ_N is 1.13e-4 of the largest. The stop rule
is relative to the largest multiplier, so the converged residual (3.0e-13) becomes a
direction error of about 3.0e-13 / 1.13e-4 = 2.7e-9 rad at that node. Nodes with a
large multiplier are within 1.4e-12 rad.

**The cause of T1** (post hoc, re-solves with output per node). The registered measure
√(A_stick/π) adds the weights ∫ φ_j dA of the stuck nodes, so the ring of nodes on the
stick–slip boundary, which slip, takes away about half an element from the radius.
Measured instead as the midpoint between the outermost stuck node and the innermost
slipping node, the stick radius is within 0.45–0.76 h of c at k = 0, 0.01–0.46 h at
k = 1 and 0.02–0.21 h at k = 2, in both placements. The computed stick zone itself
agrees with Cattaneo–Mindlin to within the mesh; the registered measure does not
show it.

### Complementarity constant per contact pair (2026-12-24)

The large-sliding solvers and `solve_frictional_contact_3d` scaled every node's
complementarity function by one constant taken from the stiffest body's Young's modulus.
With one body 1e4 times stiffer than the other the line search cycled and no step
settled. Since 2026-12-24 each node takes the constant of its pair, from the smaller of
the pair's two bodies' largest moduli (the slave body's for a rigid master); the
shortest slave edge and the largest weight are still those of all pairs, and the
round-off floors use the largest constant. `solve_frictionless_contact_3d` keeps its
single constant: it settled at every ratio from 1 to 1e6 (2 iterations). Measured post
hoc before the change: at a ratio of 1e4 the merit stayed near 5.0 for 50 iterations;
the small-sliding frictional solver failed above 1e3.

Criteria registered before the change (2026-12-24, the review's changes folded in).
Two blocks 0.5 mm apart, the upper one (the slave, 1 GPa) pressed 0.6 mm and slid
2 mm, h 3 mm. Tests: `tests/simcase/test_mechanics_contact3d_pair_scale.py`.

| | Check | Criterion | Measured |
|---|---|---|---|
| N1 | ratios 1, 1e2 and 1e6, the softer body as slave and as master; the two large-sliding solvers and the small-sliding frictional solver | every case settles | met, 18 of 18 |
| N1b | softer slave: the normal force against the same slave on a rigid plane | at 1e6 at most 1e-4 and below 1e2 | met: 6.0e-3 and 6.1e-7 (μ 0.3: 6.3e-3 and 6.3e-7) |
| N1b | softer master: \|F(1e6) − F(1e5)\| / F(1e6) | at most 1e-4 | **registered, not met**: the soft master's own E changes ten times between the two ratios and the force with it (9.9997 times). Post hoc, the force over the soft master's E: 3.1e-5 (μ 0.3: 3.3e-5), which a test asserts against 1e-4 |
| N2 | three stacked blocks: a steel block on a steel base and a block 1e4 times softer on the steel block, μ 0.3, both solvers | settles | met: 8 and 9 iterations (the old constant: no row settles, both solvers) |
| N2 | fault injection: the softest body's E for every pair | fails | it does not (recorded): the same forces within 1e-14 in 19 and 15 iterations |
| N3 | a steel plate with a pad 1e4 times softer as its contact face against a steel block | measured | frictionless 50 iterations, μ 0.3 no row settles: a body's largest modulus does not see the pad (a limitation) |
| C3 | equal moduli in every body, or one elastic body | bit-identical | met: 21 earlier documents and the two-body documents (T1, T2, T3) |
| C4 | other moduli: answers within the solver tolerance; iterations | as stated | met: within 2.1e-12 (gaps 3.2e-18 m). Iterations fell except T3b's ratio 10 with μ 0.3 (7 to 10) |

The first N2 document put both pairs on one master face, which the mesh contract
refuses (a face carries one contact tag); the stacked form replaced it before any
solve. Post hoc tests assert the injected run's forces and its larger iteration count,
and that the old constant does not settle the three blocks. A review of the registration asked whether the one
round-off floor (from the largest constant) can accept a soft pair early: a steel pair and a pair 1e4 times softer side
by side give the soft pair's forces and gaps alone within 8.1e-16 and 4.5e-19 m (μ 0.3: 6.5e-16, 4.2e-19 m); both
stop at the Newton tolerance, so the floor's own stop is not exercised there. The two-dimensional
solvers keep the stiffest body's constant; they were not checked at high ratios.
