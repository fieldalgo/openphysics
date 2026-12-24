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
  large deformation or large sliding (the pairing is not updated), self contact,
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

  Here `c = E_max / (shortest slave edge · largest ∫ φ_j)`; the division by an area
  makes `c g` and `c Δs` tractions, because the gaps and slips are weighted (m³).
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
