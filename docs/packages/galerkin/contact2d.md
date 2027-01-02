# Frictionless contact of planar elastic bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/contact2d.md)

New here? Start with the guided example: [First contact calculation: a roller on a block](contact2d_tutorial.md).

`galerkin.contact2d.solve_frictionless_contact_2d` solves small-strain contact
without friction between planar P1 elastic bodies, or between an elastic body and
a rigid polyline. The meshes of the bodies need not match. Results are the
displacement, strain and stress of each body, the contact pressure along each
contact boundary, the contact width, the contact force, the support reactions and
the history of the active set.

```python
import numpy as np
from galerkin.contact2d import (ContactPair2D, ElasticBody2D, RigidSurface2D,
                                solve_frictionless_contact_2d)
from galerkin.mesh import rectangle_mesh

mesh = rectangle_mesh(0.02, 0.01, 40, 20)
held = {(int(node), 1): 0.0 for node in mesh.boundary["bottom"]}      # (node, component): m
held.update({(int(node), 0): 0.0 for node in mesh.boundary["left"]})
block = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=held)
x = np.linspace(0.03, -0.01, 81)                                      # right to left: the solid side faces the block
nodes = np.column_stack([x, 0.01 + x**2 / (2 * 0.05)])                # a cylinder of radius 50 mm over the corner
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
  `A ← {j : λ_j − c g_j > 0}` with
  `c_p = E_p / (shortest slave edge × longest contact boundary)` until the set
  repeats. E_p is the smaller of the largest Young's moduli of the pair's slave and master
  bodies, or the slave body's for a rigid master; the two lengths are taken over all
  pairs (see [Complementarity constant per contact pair](#complementarity-constant-per-contact-pair-2026-12-25)). The weighted gap is in m², so this c makes the sets visited independent of
  the unit of length. The stiffness of the free degrees of freedom is factored once; each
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
- `contact_force_per_depth` (2,) N/m on the slave body from this pair alone;
- `contact_width` (m, the paired slave length on edges where `p_h > 0`).

## Limits

- **A body held only through contact is refused.** Each body must be held against
  all rigid motions by its own `prescribed_displacement`. Otherwise a ValueError
  names the body. Load such a body by a prescribed displacement, for example the
  top of a punch.
- **A master behind the slave is refused.** When a paired master piece lies behind
  the slave in the reference configuration (before a rigid surface's prescribed
  displacement) deeper than half the slave body's thickness along its inward normal,
  for example a floor under the bottom of a block whose top is the slave, the projection along the slave's outward
  normal pairs it through the body and the solve gave a large tensile force. The
  small-sliding functions (`solve_frictionless_contact_2d`,
  `solve_frictional_contact_2d`) raise a ValueError naming the pair and the slave
  edge. The large-sliding functions pair in the current configuration and do not
  check this. A press fit (bodies that overlap in the reference configuration) stays
  far below the limit, whatever the mesh.
- Not supported in this function: friction (see [Coulomb friction](#coulomb-friction)),
  large deformation, and large sliding (the pairing is not updated; see
  [Large sliding](#large-sliding)). Not supported at all: self contact, dynamics, 3D, axisymmetry, P2 elements, and JAX or
  PyTorch values.
- The weighted gaps are enforced at the multiplier nodes, so between nodes the
  pointwise gap can be slightly negative. A coarse mesh can also average away a
  shallow indentation smaller than the variation of the gap over one slave edge.
- **All four solvers of this page check the patch after the solve**, by the rules of
  [3D contact](contact3d.md#limits). `MissedContactError` when a pair carries no force at any step although the load presses its surfaces
  into each other between the nodes, `MissedContactWarning` for other overlaps without a force, for a third or more of the overlap without contact that is left beside a force and for surfaces that do not face each other, `CoarseContactWarning` when the patch is fewer
  than 3 slave nodes across or the force may come from the flat facets of a hole. A rigid cylinder of R = 50 mm pressed 5 µm into a 4 mm block midway between two nodes gave 0 N/m at an element size of 2 mm (now refused), 1005 at
  1 mm and 3302 at 0.5 mm (2 nodes each, now reported), 2907 at 0.1 mm and 2884 at 0.05 mm.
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

## Coulomb friction

`galerkin.contact2d.solve_frictional_contact_2d` adds Coulomb friction (one friction
coefficient for sticking and sliding) to the same discretisation. It solves a load
path: `steps` is a sequence of
`ContactLoadStep2D(bodies=[...], contact_pairs=[...])`. Every step must use the same
meshes, materials, prescribed DOFs, pairs and rigid polyline nodes. Prescribed
displacements, loads and rigid translations may change from step to step. The
result depends on the path, because slip is measured from the previous step's
converged state (from zero before the first step).

```python
from galerkin.contact2d import ContactLoadStep2D, solve_frictional_contact_2d

steps = [ContactLoadStep2D(bodies=[block_pressed], contact_pairs=[pair]),
         ContactLoadStep2D(bodies=[block_sheared], contact_pairs=[pair])]
result = solve_frictional_contact_2d(steps, plane="strain", friction_coefficient=0.3)  # or one value per pair
last = result.steps[-1].contact[0]
last.tangential_traction    # Pa along each slave edge's tangent
last.slip                   # m, accumulated
last.state                  # 0 open, 1 stick, 2 slip
```

**Method.**

- The tangential multipliers `λ_T,j` sit on the same slave nodes as the normal
  ones. The tangential traction on the slave is `Σ λ_T,j φ_j` along each slave
  edge's tangent `τ = (n_y, −n_x)`, where `n` is the outward normal. `tangent`
  gives the node average of `τ`.
- The weighted slip of the slave relative to the master in a step is
  `Δs_j = ∫ φ_j Δ(u_s − u_m)·τ ds`. It uses the same pieces and the same exact
  integration as the normal gap.
- The Coulomb condition is applied per node: `|λ_T| ≤ μ λ_N`. A node that sticks
  does not slip (`Δs = 0`); a node that slips has `λ_T = −μ λ_N sign(Δs)`, so
  friction opposes the slip.
- In each step the active, stick and slip sets are updated by the two-dimensional
  semismooth Newton method of Hüeber, Stadler and Wohlmuth (2008):
  - `A = {λ_N − c g > 0}`;
  - stick `= {|λ_T − c Δs| < μ(λ_N − c g)}`;
  - the rest of `A` slips in the direction `sign(c Δs − λ_T)`.

  For given sets the system is linear (a dense, nonsymmetric Schur system on the
  multipliers over the factored stiffness). A step ends when the sets and slip
  directions repeat. `ContactConvergenceError` is raised after 50 iterations or
  when an earlier state comes back.
- The first step starts from the nodes that touch before deformation, all
  sticking; later steps start from the previous step's state.
- `solve_frictionless_contact_2d` is unchanged. Its results are bit-identical to
  those before friction was added (checked by hashing every result array of the
  validation cases above). With `friction_coefficient=0` the frictional solve gives
  the frictionless solution to 1e-15.

**Results.** `FrictionalContact2DResult` holds:

- `steps`: one `FrictionalContactStep2DResult` per load step, with the fields of
  `FrictionlessContact2DResult`;
- `friction_coefficient` per pair;
- `plane`.

Each pair's `FrictionalContactSurface2DResult` adds these fields to the
frictionless ones:

- `tangential_traction` (Pa);
- `weighted_slip_increment` (m²);
- `slip_increment` and `slip` (m);
- `state`;
- `stick_width` (m).

**Limits.**

- Coulomb is enforced per node with standard multipliers (a weak form of the
  pointwise law).
- One coefficient covers sticking and sliding; friction does not depend on
  velocity.
- Small sliding only, and the pairing is fixed in the reference configuration.
- No 3D.
- A body held only through contact is refused, as without friction.

### Validation of friction

All criteria were fixed before any engine value of these cases existed. Two
scikit-fem generators stored their values first, one of them written separately
from the case definitions. The numbers are from Linux, Python 3.12, NumPy 2.5.4 and
SciPy 1.18.1. The 1e-12-level checks give the same verdicts with OpenBLAS
`OPENBLAS_CORETYPE=Haswell` and `SkylakeX`.

**Inclined rigid line (exact, 1e-9).** The top edge of a block (6×3 cells) is moved
vertically by 0.1 mm onto a rigid line inclined by θ. The exact uniform stress is
applied on its sides. Material: E 1 GPa, ν 0.3, plane strain, μ 0.2.

The state is uniform and exact. The block sticks while `G tan θ ≤ μ(λ + 2G)`,
that is `tan θ* = 0.7` (θ* = 34.99°). Above that it slips uniformly by
`s = D_t − sign(D_t) μ(λ+2G)|D_n|/G`.

The textbook threshold `tan θ = μ` belongs to a block held only by gravity and
contact. This first stage refuses such a body, so the test uses the
displacement-driven block, whose threshold above is exact.

| θ | Expected | Displacement | Stress | λ_N | λ_T | Slip | Force ratio |
|---|---|---|---|---|---|---|---|
| 33° | all stick | 7.4e-13 | 1.5e-12 | 3.9e-12 | 1.2e-12 | — | 0.1855 |
| 37° | all slip | 5.8e-13 | 1.4e-12 | 4.0e-12 | 8.0e-13 | 4.5e-12 | μ to 1.4e-16 |

**Cattaneo–Mindlin partial slip and Mindlin–Deresiewicz unloading (exact
half-plane fields, mesh convergence).** Two identical bodies (E 1 GPa, ν 0.3) are
used, so normal and tangential responses do not couple. The relative curvature is
1/R = 0.1 1/m, the contact half-width a = 1 mm and μ = 0.3.

The exact half-plane fields, superposed elliptic normal and shear loads, are
prescribed on the outer edges. The upper body gets a rigid translation so that its
centre stays stuck and touching. The lower block (16·2^k × 8·2^k cells) is the
slave. The upper block (12·2^k × 6·2^k cells, nonmatching) has its bottom bent to
the parabola `x²/(2R)`; it departs from the half-plane by at most 8e-4 a.

The load steps are:

1. Hertz contact;
2. tangential load Q/μP = 0.25 (stick half-width c = 0.866a);
3. Q/μP = 0.5 (c = 0.707a);
4. back to Q/μP = 0.25 (the zone that does not slip during unloading,
   c' = 0.935a).

The theoretical order is 1 for the L2 errors of the pressure and the tangential
traction, whose end points behave like square roots.

| Criterion | Registered | Result |
|---|---|---|
| Stick half-width | within 1.5 h at k ≥ 1, steps 2–4 | **registered, not met**: 1.63 h at k = 4, step 3; all others ≤ 1.31 h |
| Tangential traction L2 order, last two pairs | ≥ 0.85, steps 2–4 | **registered, not met**: step 2 0.794 / 0.235, step 3 1.277 / 0.394, step 4 1.221 / 0.724 |
| Pressure L2 order, step 3 | ≥ 0.85 | 0.943 / 0.974 |
| k = 4 tangential force Q; normal force P | Q within 1 % (steps 2–4); P within 0.5 % (steps 1–4) | Q at most 0.46 %; P at most 0.026 % |

The tangential traction error at k = 4 is 13.9, 11.2 and 18.8 Pa·m^½ in steps 2–4.
It stalls near the step-1 error of 12.2. Two facts about this were found after the
results (post hoc):

- **Step 1 is already wrong.** The exact traction there is zero, but on these
  nonmatching meshes the stuck nodes carry a spurious friction traction. It
  converges at order 0.98 and is carried along the load path.
- **Matching meshes shrink the error.** With the upper mesh matching the lower one,
  the stick half-width error at k = 4, step 3 falls from 1.63 h to 0.63 h.

The stick zone always comes out slightly smaller than in theory.

**scikit-fem, same meshes and discretisation (blind).** The incline at 37° and
the Cattaneo–Mindlin path at k = 1 (four steps) match within:

- displacement 7.0e-13;
- λ_N 3.6e-12;
- λ_T 7.2e-13.

The active and stick sets are the same at every step. The criterion was 1e-8. The
test `test_crosscheck_skfem_contact2d_friction.py` reads the stored record
`reference_values/scikit-fem/contact2d_friction_mortar.json`. Limit: the method
and the set rule are the same written formulas on both sides.

**In every step of every run above:**

- Each step ended within 11 iterations by a repeated state.
- Normal multipliers were non-negative, with exactly zero on open nodes.
- `|λ_T| ≤ μ λ_N` held at every node.
- Slipping nodes were exactly on the bound.
- Stick slip was at most 7.8e-17 of the largest displacement.
- Dissipation was non-negative, to 3.0e-17.
- Each body balanced to 3.3e-12 and each pair to 3.3e-16.

`tests/galerkin/test_contact2d_friction.py` checks:

- the incline (exact stick and slip, the full-slip ratio);
- the μ = 0 path;
- Coulomb admissibility, dissipation and gross slip on a block sheared step by step;
- path dependence;
- the refusals and the convergence error.

**Size of the problem (2026-12-23).** The registered check scales every length of the sheared-block problems by a
power of two in the same material, from 2⁻³⁰ to 2¹³ (about 1e-9 to 8192 times). The displacement over the size, the
tractions and the states must be bit-identical; they are. Before this check c was `E_max / (shortest slave edge)`,
which has the wrong unit for a weighted gap in m². Blocks 32 times as large or more then stopped with "active, stick
and slip sets cycle". The same change was checked on the public calls of all 2D contact tests: at their own size, the
59 results are bit-identical to those before it.

## Dual multipliers for friction

`solve_frictional_contact_2d(..., multipliers="dual")` replaces the standard P1
multipliers by dual (biorthogonal) ones. On each slave edge with linear shape
functions N₁ and N₂ the test functions are ψ₁ = 2N₁ − N₂ and ψ₂ = 2N₂ − N₁. Then
`∫ ψ_a N_b ds = δ_ab ∫ N_b ds`, so the slave mass matrix is diagonal, and the
nodal normal and Coulomb conditions are the consistent nodal form of the
continuous ones (Wohlmuth; Hüeber and Wohlmuth; Hüeber, Stadler and Wohlmuth).
Because ψ₁ + ψ₂ = 1, a constant pressure is still reproduced exactly.

On a slave edge that the master covers only in part, the test functions are built
on the covered part instead: ψ = A N with A = D M⁻¹, D = diag(∫_cov N_a ds) and
M = ∫_cov N Nᵀ ds, so that `∫_cov ψ_a N_b ds = δ_ab ∫_cov N_b ds` (Popp, Gee and
Wall; Wohlmuth). On a fully covered edge this is the formula above. With the
whole-edge functions on a partly covered edge, the far node's weight is
1.5 s² − s < 0 for a covered share s < 2/3: an open gap then counted as closed, and
a cylinder whose polyline ended inside a slave edge gave several times the force,
with extra active nodes.

Everything else is unchanged:

- the pieces and their exact integration;
- the set rule, `c`, the start state and the stopping and errors;
- the result fields (nodal multipliers, gaps and slips divided by `∫ N_j`).

The default is `multipliers="standard"`, and its results are bit-identical to
those before this option existed. `FrictionalContact2DResult.multipliers` records
the choice. For frictionless contact with dual multipliers, pass
`friction_coefficient=0`.

**Limits.**

- The dual basis is not modified at the ends of a contact boundary, at corner
  points or at nodes with prescribed displacements. There ψ keeps the element
  formula above.
- The nodal multipliers are the results. Between nodes, the dual sum Σ λ_j ψ_j can
  be negative even when every λ_j is positive. The error measures below use the P1
  interpolant of the nodal multipliers.

### Validation of the dual multipliers

All criteria below were fixed before any engine value of the dual option existed.
The scikit-fem values were stored first. The numbers are from Linux, Python 3.12,
NumPy 2.5.4 and SciPy 1.18.1. The 1e-12-level checks give the same verdicts with
OpenBLAS Haswell and SkylakeX.

| Check | Registered | Result |
|---|---|---|
| Default unchanged | hashes of every result array equal before and after (6 frictional and 9 frictionless cases) | met |
| Patch tests P1–P4 (nonmatching, two materials, rotated, rigid line), μ = 0 | 1e-9 | met; largest 2.2e-13 |
| Exact Hertz, rigid parabola, k = 0..4 | as the frictionless H: orders ≥ 0.85 / 1.35 / 0.85, width ≤ 3 h, k = 4 p_max 1 %, force 0.5 % | met: H1 0.987 / 0.994, L2 1.928 / 1.965, pressure 1.004 / 0.999; width 2 h; p_max 0.028 %, force 0.022 % |
| Inclined rigid line, 33° stick and 37° slip | 1e-9; full-slip ratio 1e-10 | met; largest 1.7e-12; ratio μ to 1.4e-16 |
| M1 stick half-width (Cattaneo–Mindlin, nonmatching) | ≤ 1.5 h, k ≥ 1, steps 2–4 | **met** (the standard multipliers reached 1.63 h): largest 0.93 h |
| M2 tangential traction L2 order, last two pairs | ≥ 0.85, steps 2–4 | **registered, not met**: step 2 1.005 / 0.619, step 3 0.633 / 1.233, step 4 1.134 / 1.110 |
| M3 pressure order (step 3) | ≥ 0.85 | met: 0.905 / 1.013 |
| M4 k = 4 forces | Q 1 %, P 0.5 % | met: Q ≤ 0.40 %, P ≤ 0.016 % |
| scikit-fem, same meshes and discretisation (incline 37°, Cattaneo–Mindlin k = 1, patch) | 1e-8, same sets | met: displacement ≤ 7.7e-13, multipliers ≤ 1.9e-12, same sets and iteration counts |
| Every step: termination, complementarity, Coulomb, dissipation, equilibrium | as for the standard multipliers | met: ≤ 8 iterations; stick slip ≤ 4.1e-17 max\|u\|, dissipation ≤ 2.0e-17, balance ≤ 3.3e-12 |

The following were recorded, not judged; each expectation was written before the
results.

- **Spurious traction at Q = 0.** On the nonmatching meshes, the step-1 friction
  traction at k = 4 is 3.64 Pa·m^½ with dual multipliers, against 12.2 with the
  standard ones. It converges at order 0.97–0.99. That meets the written
  expectation of being smaller, but not of an order of at least 1.
- **Matching-mesh control.** The stick half-widths on nonmatching meshes with
  dual multipliers equal those on matching meshes at k = 2–4, except at k = 3,
  step 3, where they differ by half an element (0.5 h). The written expectation
  was a difference of at most 0.5 h; that one case sits exactly at the limit,
  0.5 h + 4e-16 in floating point. On matching meshes, the traction error falls from 6.0
  (standard) to 1.9 (dual) in step 1 at k = 4.
- **Iterations.** At most 8, against at most 11 with the standard multipliers.
- **Stick zone.** It is still slightly smaller than theory, by 0.020a to 0.029a at
  k = 4, against 0.029a to 0.051a with the standard multipliers.

The traction order criterion M2 remains not met in steps 2 and 3. The stick–slip
boundary falls between nodes and moves by a node from one level to the next,
which makes the observed orders uneven, although the k = 4 errors are 2.1 to 2.6
times smaller than with the standard multipliers. Tests:
`tests/galerkin/test_contact2d_friction_dual.py` (default unchanged, exact patch,
exact incline) and `test_crosscheck_skfem_contact2d_friction_dual.py`.

### Traction order on aligned meshes (M2′)

Why M2 failed was examined after the results. The traction error sits next to the
stick–slip boundary ±c. Even the P1 interpolant of the **exact** traction on the
registered uniform meshes, with no solver involved, has two-level orders that
jump between 0.12 and 1.70. The reason is that ±c, where the traction has a
square-root end, falls at a different fraction of an element on each level.
(±a is always a node, which is why the Hertz orders are clean.)

A new check, M2′, keeps M2's problem, multipliers, error measure and threshold
(≥ 0.85 over the last two pairs, steps 2–4). It changes only the slave mesh lines
along the surface. The coarse lines are the uniform 16-cell lines plus ±a and
every ±c of the load path (0.707a, 0.866a, 0.935a); lines closer than h/4 to these
are dropped. The coarse lines are then bisected k times, so the mesh is nested
and self-similar around each singular point. On this mesh the interpolation
orders are 0.95–1.006 at every level.

| Check (dual multipliers, aligned nested slave mesh) | Registered | Result |
|---|---|---|
| M2′ tangential traction L2 order, last two pairs | ≥ 0.85, steps 2–4 | **met**: step 2 0.906 / 0.994, step 3 1.113 / 0.881, step 4 0.999 / 0.969 |
| M3′ pressure L2 order, step 3 | ≥ 0.85 | **registered, not met**: 0.805 / 0.960 |
| M4′ k = 4 forces | Q 1 %, P 0.5 % | met: Q ≤ 0.38 %, P ≤ 0.024 % |
| Every step: termination, complementarity, Coulomb, dissipation, equilibrium | as before | met (at most 30 iterations) |

**Limit.** An aligned mesh needs the analytical ±c in advance. M2′ is the
method's order separated from where the singular points fall. On general meshes
the order (M2) is not met.

Recorded, not judged (expectations written before the results):

- **Standard multipliers on the same meshes.** At k = 1 the set iteration cycles
  in step 1 (a `ContactConvergenceError`). Over k = 2→3→4 the traction orders are
  0.773 / 0.974, 0.897 / 0.983 and 0.775 / 1.003. Expected: lower than dual, some
  below 0.85; as expected.
- **Stick half-width.** It is within 0.83 h at k ≥ 3, but 1.19 h at k = 2, step 4.
  Expected: ≤ 1 h; not met at k = 2.
- **Discrete over interpolation error.** The ratio is 5–13 at k ≥ 1. Expected:
  1.0–1.6; not met. The interpolation error on the aligned mesh is much smaller
  than on the uniform one, while the discrete error, set by where the discrete
  stick boundary lands, is not.

## Large sliding

`solve_large_sliding_contact_2d(steps, *, plane)` solves frictionless contact in
which the bodies slide over many elements. The pairing, the normals, the gaps and
the mortar integrals are evaluated in the current configuration x = X + u and
updated as the bodies move. The bulk stays small-strain linear elasticity on the
reference mesh. That is exact for large rigid translations, which produce no
strain: a rigid master translated along a path, or an elastic body whose
prescribed displacement includes a large translation.

```python
from galerkin.contact2d import ContactLoadStep2D, solve_large_sliding_contact_2d

steps = [ContactLoadStep2D(bodies=[block], contact_pairs=[ContactPair2D(
             (0, "top"), RigidSurface2D(curve, prescribed_displacement=(s, -depth)))])
         for s in path]                                   # the cylinder slides along the top
result = solve_large_sliding_contact_2d(steps, plane="strain")
result.steps[-1].contact[0].contact_pressure             # Pa, per current slave length
result.steps[-1].geometry_iterations                     # fixed-point passes of that step
```

### Inputs and results

- `steps`: `ContactLoadStep2D` load steps, as for `solve_frictional_contact_2d`.
  Every step has the same meshes, materials, prescribed DOFs and pair structure;
  prescribed displacements, loads and rigid translations change. Otherwise a
  ValueError names the step. A rigid master is at its nodes plus its
  `prescribed_displacement` in each step.
- `plane`: `"strain"` or `"stress"`.
- Returns `LargeSlidingContact2DResult(steps, plane)`. Each step is a
  `LargeSlidingContactStep2DResult` with the fields of
  `FrictionlessContact2DResult` (except `plane`) plus `geometry_iterations` and
  `geometry_change` (the last relative change, dimensionless). The contact
  coordinates, gaps, multipliers and forces are those of the final current
  configuration. The multiplier is a pressure per current slave length.

### Method

Within each step, a fixed-point (Picard) iteration on the geometry:

1. The current positions are x_k = X + u_k. The first step starts from the
   contact-free solution; each later step starts from the previous step's u, with
   the new prescribed values.
2. The mortar pieces of the small-sliding solver (projection along the slave edge
   normal, clipping, the smallest-gap master piece where several overlap) and the
   coupling B_k are computed at x_k for slave and master.
3. The gap is linearised: g(u) = g_k + B_k (u − u_k), with g_k the weighted gap at x_k.
4. The frictionless active-set solve of the small-sliding solver (same c, initial
   set and 50-iteration cap) gives u_{k+1}.
5. The step stops when max|u_{k+1} − u_k| ≤ 1e-10 · max|u_{k+1}|
   (`GEOMETRY_TOLERANCE`). After 50 solves (`GEOMETRY_ITERATIONS`) a
   `ContactConvergenceError` is raised.

The geometry is then rebuilt once at the converged u, and the gaps and forces are
reported from it. The stiffness is factored once for all steps. Frictionless
contact is path-independent: the path only provides the starting geometry. The
fixed point converges linearly, not quadratically; there is no consistent Newton
linearisation of the geometry.

### Limits of large sliding

- **Small strain, no large rotations.** Linear elasticity is not invariant under
  rotation. Use the function for bodies that translate far but strain and rotate
  little; for large strains and rotations see [finite strain](#finite-strain).
- **Overlapping master pieces.** Where the projections of several master segments
  overlap on one slave edge (a folded or doubled master), the piece with the
  smallest gap magnitude is used. The [finite-strain solvers](#finite-strain) refuse
  such a master instead.
- **The bulk and the contact measure lengths differently.** The bulk is
  linearised on the reference mesh, so the exact small-strain solution transmits
  the same traction per reference length on both sides of the interface. The
  pairing in the current configuration transmits the same force per current
  length. When the two surfaces stretch by different amounts, the two differ by
  the relative stretch (1 + ε_master)/(1 + ε_slave). The relative error of the
  transmitted traction is therefore up to |ε_t,master − ε_t,slave|, the difference
  of the two surfaces' tangential strains, which is of the order of the strains
  themselves. For the two materials of the patch test below that is 3.1e-4
  (measured: multipliers 2.6e-4, displacement 3.5e-5), and the patch is not
  reproduced to 1e-9 (P1, registered, not met). With equal surface strains the
  patch is exact.
- Frictionless; for Coulomb friction see [friction with large sliding](#friction-with-large-sliding).
  Not supported: self contact,
  dynamics, 3D, axisymmetry, P2 elements, and JAX or PyTorch values.
- Each geometry pass evaluates the mortar pieces in Python: a rigid master with
  20,000 nodes against 512 slave edges takes several seconds per pass.

### Validation of large sliding

Every criterion below was fixed before any engine value for it existed. The
numbers are on Linux, Python 3.12, NumPy 2.5.4 and SciPy 1.18.1, with
OPENBLAS_NUM_THREADS=1. h is the slave element size.

**Cases.**

- **P (patch).** Two nonmatching blocks under uniform compression σ_yy = −1 MPa,
  plane strain. The lower block, [0, 3] × [0, 0.5] with 21 × 3 cells (E 1 GPa,
  ν 0.3), is the master. The upper block, [0, 1] × [0.5, 1] with 5 × 4 cells
  (E 3 GPa, ν 0.2), is the slave and is translated by T = 0, 0.37, 1.0, 1.29, 2.0
  (at 2.0 every upper node is on a lower node). Each T is solved along the path
  and as a single step, also with the whole case rotated by 30°. The uncovered
  part of the lower top carries the exact consistent nodal loads of −1 MPa, with
  the covered interval taken in the current configuration, so the uniform field
  is an equilibrium solution.
- **H (sliding cylinder).** A rigid parabola y = x²/(2R) (R 50 mm, 20,001 nodes
  over ±5a) slides over a block [−8a, 8a] × [−4a, 0] (E 1 GPa, ν 0.3,
  plane strain, a = 1 mm). The block has (32·2^k) × (8·2^k) cells, k = 0..4
  (h = a/2 … a/32). The path is s = −2a … 2a in 41 steps of a/10. At each s the
  exact Hertz half-plane field centred at s is prescribed on the sides and bottom.
  The depth is the exact surface displacement at the centre. The references are
  plane-strain Hertz contact (Johnson, *Contact Mechanics*, 1985, §4.2) and the
  half-plane field from Gauss quadrature of the Flamant line-load solution over
  p(x) (Johnson §2.2). Before any engine value, the reference itself was checked:
  Navier residual 4.2e-7 and free-surface traction 4.2e-7 (registered 1e-6), force
  resultant 1.6e-11 (1e-9), quadrature against adaptive integration ≤ 2.1e-15
  (1e-9), surface curvature −1/R to 2.4e-10 (1e-6).
- **M (two elastic bodies).** An upper body with a curved bottom
  y = 0.5 + 0.1 (x − x_c)² (6 × 4 cells, E 2 GPa, ν 0.25) is pressed 2 mm into the
  lower block of P and translated by T = 0 … 2.0 in 11 steps.
- **L (small-sliding limit).** H at k = 2 with s = 0, and P with T = 0, against
  `solve_frictionless_contact_2d` on the same input, with the whole problem scaled
  by σ = 1, 0.1 and 0.01 (in H the parabola's height too, R → R/σ, so the contact
  keeps its width).

| Criterion | Registered | Result |
|---|---|---|
| B0 the 13 existing contact2d solves (348 hashed fields) | bit-identical to the base, each OpenBLAS kernel | met: default, Haswell and SkylakeX |
| P1 displacement, stress and multipliers exact | 1e-9 at every T, path and single step, 0° and 30° | **registered, not met**: displacement 3.5e-5, stress 2.7e-4, multipliers 2.6e-4 (against P/(1 + ε_xx,slave)) |
| P2 every slave node active; contact forces equal and opposite | 1e-12 | met: all active, 2.6e-16 |
| H1 force at k = 4 | \|P_h/P − 1\| ≤ 0.5 % at every step | met: 0.372–0.378 % |
| H2 horizontal force at k = 4 | \|F_x\| ≤ 1e-3 P | met: ≤ 2.4e-7 P |
| H3 pressure centroid, k ≥ 1 | \|c_h − s\| ≤ 0.25 h | met: ≤ 0.024 h |
| H4 pressure L2 order, least squares over k = 0..4 | ≥ 0.85 at every step | met: 0.939–0.981 |
| H5 translation invariance at k = 4 | (max P_h − min P_h)/P ≤ 0.2 % | met: 0.0056 % |
| H6 path against single step, k = 0..2, s = −2a, −0.3a, 0, 1.7a, 2a | 1e-8 | met: ≤ 1.2e-11, same active sets |
| L0 active set at σ = 1, 0.1, 0.01, both solvers | the same | met (H and P) |
| L1 relative difference to the small-sliding solve | ≤ 10 · max\|u\|/h | met: H 2.6e-2, 2.6e-3, 2.6e-4 (bounds 5.9, 0.59, 0.059); P 2.6e-3, 2.6e-4, 2.6e-5 (bounds 0.059, 0.0059, 0.00059) |
| L2 fall per decade of σ | ≥ 5× | met: H 9.9, 10.0; P 10.0, 10.0 |
| M1 contact forces of the two bodies | sum ≤ 1e-12 of Σ\|f\| | met: ≤ 2.0e-16 |
| M2 contact moment about the origin, current configuration | ≤ 1e-12 of \|F\|·L | met: ≤ 1.8e-16 |
| M3 each body balances | 1e-9 | met: ≤ 5.5e-12 |
| X1 geometry iterations on the H path, k = 2 and 3 | ≤ 20 | met: at most 5 |
| X2 force change between consecutive steps | ≤ 0.5 % (k = 2), 0.2 % (k = 3) | met: 0.038 %, 0.0093 % |
| X3 active set | one connected run of slave nodes | met at every step |
| C every step of every run: settles, λ ≥ 0 with zeros off the set, gap ≥ −1e-12·max\|u\|, \|λg\| ≤ 1e-12·max λ·max\|u\|, geometry change ≤ 1e-10, bodies balance to 1e-9 | as stated | met: min gap −9.3e-15, \|λg\| 1.1e-14, change ≤ 9.1e-11, balance ≤ 1.6e-12 (H) |
| K new tests, B0 and H at k = 0..2 under the Haswell and SkylakeX kernels | same verdicts; H within 1e-9, same active sets | met: same verdicts; H within 8.3e-14 (Haswell) and identical (SkylakeX), same active sets |
| X0 stored values of another solver | optional | not done |

The force error falls from 5.6 % (k = 0) to 0.75 % (k = 2), 0.45 % (k = 3) and
0.38 % (k = 4), always above the Hertz force. The last pair shrinks it only by
0.07 points, so it approaches an offset of roughly 0.35 %, while the pressure L2
error keeps falling at order 0.94–0.98.

**The offset is finite contact geometry (post hoc).** After review, the decision rule
was written before the runs: H at k = 2 and 3, single steps at s = 0 and 0.73a,
with R = 25, 50 and 100 mm at fixed a (a/R = 4, 2 and 1 %). The offset is
extrapolated as e∞ = e₃ − (e₂ − e₃)/3, because the force error falls like h²
between levels. If e∞ scales with (a/R)^q, q in 0.7–1.3 means first-order geometry,
1.7–2.3 second order, and |q| ≤ 0.15 not geometry.

| R | a/R | e₂ | e₃ | e∞ |
|---|---|---|---|---|
| 25 mm | 4 % | 1.04–1.07 % | 0.78–0.79 % | 0.69 % |
| 50 mm | 2 % | 0.73–0.75 % | 0.45 % | 0.35 % |
| 100 mm | 1 % | 0.57–0.59 % | 0.27–0.28 % | 0.17 % |

q = 0.996: the offset is about 0.175·a/R, the first-order effect of evaluating the
gap in the current configuration. Hertz theory uses the linear, reference-configuration
gap, so the large-sliding force exceeds it by that amount. For a/R ≤ 2 % it stays
below 0.4 %.

**Injected errors.** Each was applied once and reverted, and each must fail at
least one test of `tests/galerkin/test_contact2d_large_sliding.py`:

- E1, the pairing frozen in the reference configuration: 13 of 14 tests failed
  (11 with only the master frozen).
- E2, the rigid master's translation left out: the cylinder test failed.
- E3, one geometry pass only: all 14 failed.
- E4, the gap linearisation's sign flipped: 13 failed.
- E5, projection along the master normal: 10 failed, the moment test among them.

E1, E3 and E4 fail the patch tests, as registered.

**The cause of P1.** Measured over every T, path and single step, 0° and 30°:

- The displacement error is at most 3.5e-5 of the largest displacement, which is
  below the relative stretch mismatch of the two surfaces, 3.1e-4.
- The multiplier is a pressure per current slave length, 1 MPa/(1 + ε_xx,slave),
  to 2.6e-4.

Two checks were added after the result (post hoc), with the same function and
thresholds set from the explanation above:

- With equal materials on both sides, the patch is exact to 1e-9 along the path
  at 0° and 30°.
- With the registered materials, the displacement error stays below 3.1e-4 at
  every T.

**Post hoc additions.** The following were added after their first run, with
thresholds set from it, and are not registered criteria:

- M with a 10 mm push (three active slave nodes instead of one), the same thresholds.
- A rigid flat translated far under a pressed block leaves the state unchanged to
  1e-12.
- A coarse rigid cylinder slid by about 1.8 elements per step: the centroid stays
  within 0.25 h, F_x ≤ 1e-2 P and the force within 5 %.

`tests/galerkin/test_contact2d_large_sliding.py` checks:

- the patch along the path and in single steps (P2, and the post hoc bounds);
- the equal-material patch;
- the small-sliding limit of the patch (L0–L2);
- force and moment balance (M1–M3);
- the post hoc rigid flat and cylinder cases;
- the refusals and the convergence error.

The Hertz study H takes about 10 to 60 minutes per level on one thread and is not
part of the test suite.

## Friction with large sliding

`solve_large_sliding_frictional_contact_2d(steps, *, plane, friction_coefficient,
multipliers="standard")` adds Coulomb friction to [large sliding](#large-sliding).
The geometry is that of `solve_large_sliding_contact_2d` (current configuration, a
fixed-point iteration in every step). The friction is that of
`solve_frictional_contact_2d`: the same stick and slip sets, semismooth Newton
iteration and standard or dual multipliers. The bulk stays small strain.

```python
from galerkin.contact2d import solve_large_sliding_frictional_contact_2d

result = solve_large_sliding_frictional_contact_2d(steps, plane="strain", friction_coefficient=0.3)
c = result.steps[-1].contact[0]
c.tangential_traction        # Pa, along each slave edge's tangent (n_y, -n_x)
c.state                      # 0 open, 1 stick, 2 slip
c.slip_increment             # m, relative tangential motion in this step
```

### Inputs, results and method

- `steps`, `plane` and `multipliers` are as for `solve_frictional_contact_2d`;
  `friction_coefficient` is a scalar ≥ 0 or one value per pair.
- Returns `LargeSlidingFrictionalContact2DResult(steps, friction_coefficient, plane,
  multipliers)`. Each step is a `LargeSlidingFrictionalContactStep2DResult`, with the
  fields of `FrictionalContactStep2DResult` plus `geometry_iterations` and
  `geometry_change`. The contact surfaces are `FrictionalContactSurface2DResult`;
  their coordinates are the slave nodes' reference positions.
- **Slip.** The slip increment of slave node j is the mortar-weighted relative motion
  of slave and master since the previous step's converged state, ĝ_T,j = t_j · [Σ D_jk
  (x_k − x̄_k) − Σ M_jl (x_l − x̄_l)]. D and M are the mortar matrices of the current
  geometry; a rigid master moves by its change of translation. A rigid translation of
  all bodies together causes no slip. No history of master segments is stored.
- **First step.** Slip is measured from the reference configuration: the
  displacement zero and each rigid master at its nodes, as in
  `solve_frictional_contact_2d`. Tangential motion before the bodies touch therefore
  counts as slip. If a gap closes with tangential motion in one step, the friction
  acts as if the bodies had slid over that whole motion. To avoid it, close the gap
  in a step without tangential motion first, then move tangentially.
- **Start of a step.** Each step starts from the previous converged displacement
  plus the change of the contact-free solution. A step that only translates every
  body starts at its converged geometry and ends after one geometry iteration.
- The frictional state (stick, slip, the slip direction) is kept per slave node
  across geometry iterations and steps, as the paired nodes change.

### Limits of friction with large sliding

- Those of [large sliding](#limits-of-large-sliding), including the traction error up
  to the difference of the two surfaces' tangential strains.
- **Forces on fixed axes are not exactly μ times each other.** The Coulomb law holds
  at each node along its slave edge's tangent and normal (to round-off). In the current
  configuration those edges are tilted, so the total forces along fixed x and y are
  in the ratio μ only on a flat contact. On a dragged block whose trailing node lifts,
  Q/N differs from μ by 2.1e-6. Under a sliding cylinder the slave edges follow the
  curve, and Q/P differs from μ by about −0.077·a/R (−7.7e-4 at a/R = 1 %). In the
  local frame of the slave edges the ratio is μ to round-off.
- **A stop on the bound keeps its state.** When a slipping body stops exactly (no load
  change), every node stays on the Coulomb bound with zero slip, and round-off alone
  would decide stick or slip; without a rule the set iteration cycled in one case and
  raised `ContactConvergenceError`. An active node whose trial traction lies within
  `TIE_TOLERANCE` = 1e-10 (relative) of the bound therefore keeps its current stick or
  slip state and direction. The hold converges in one geometry iteration and keeps the
  tangential traction. A state that is genuinely within 1e-10 of the bound is
  classified by its previous iterate, not by the comparison.
- Not supported: rolling, rate-dependent friction, 3D, finite strain and large
  rotations, dynamics, self contact.

### Validation of friction with large sliding

The criteria were registered before the engine code. One rule was corrected after
results, before the final runs: the first step's slip datum (amendment below). The
numbers are on Linux, Python 3.12, NumPy 2.5.4 and SciPy 1.18.1, with
OPENBLAS_NUM_THREADS=1. h is the slave element size.

**Cases.**

- **F1, F3, F4, F6:** the patch and curved bodies of [large sliding](#validation-of-large-sliding),
  and a 1 × 0.5 block (6 × 3 cells, E 1 GPa, ν 0.3) pressed 0.1 mm onto a rigid line by
  its top and dragged along it. μ = 0.3.
- **F2 (small-sliding limit):** the stage-1 Hertz geometry at k = 2, pressed and then
  shifted tangentially so that Q = 0.5 μP (Cattaneo–Mindlin partial slip), against
  `solve_frictional_contact_2d`, with the problem scaled by σ = 1, 0.1 and 0.01.
- **F5 (sliding cylinder):** a rigid cylinder (R 100 mm, a = 1 mm) in full Coulomb
  sliding over the block of the large-sliding study H (E 1 GPa, ν 0.3, plane strain,
  k = 0..4). It is pressed at s = −3a and slid to −2a, then measured over s = −2a … 2a in
  41 steps. At each step the exact half-plane field of the sliding contact is
  prescribed on the sides and bottom.
- **F5 reference.** The friction on the block's surface is q = μp. With β = μ(1 − 2ν)/
  (2(1 − ν)) and tan πγ = β (γ = 0.02722), the contact condition is solved by
  p(t) = E* cos(πγ)/(2R) · (a + t)^{1/2−γ} (a − t)^{1/2+γ}. The zone centre lies 2γa behind
  the cylinder axis, and P = πa²E*(1 − 4γ²)/(4R). The pressure centroid lies (8/3)γa =
  0.0726a behind the axis. The pressure therefore shifts to the trailing side.
- **F5 reference checks.** Before any engine value: the tangential line-load
  displacement satisfied Navier's equations to 2.3e-7, the free surface to 6.6e-7 and
  its resultant to 4.1e-11. The quadrature of the field matched adaptive integration
  to 1.7e-15 at boundary points. The contact condition held across the zone, with
  curvature to 2.5e-9, slope to 4.9e-12 and no negative gap outside it. An independent
  boundary-element solve gave the zone centre to 6.6e-5a, the centroid to 1.1e-4a and
  the half-width to 1.5e-5a. The boundary-element solve uses the same tangential
  kernel, so it checks the integration and the zone, not the kernel's sign. The sign's
  independent test is F5c at k = 4.

| Criterion | Registered | Result |
|---|---|---|
| B0 the 13 existing contact2d solves and the large-sliding test cases (1493 hashed fields) | bit-identical, each OpenBLAS kernel | met: default, Haswell and SkylakeX, on the final engine |
| F1 μ = 0 against `solve_large_sliding_contact_2d`: patch, curved, H path at k = 2 | same sets; displacement and normal multipliers 1e-9; λ_T = 0 | met: patch 3.6e-10, curved 6.8e-10, H path 5.0e-13; λ_T exactly 0 |
| F2 small-sliding limit, registered datum (contact-free solution) | same sets at every σ; difference ≤ 10·max\|u\|/h; ≥ 5× per decade | **registered, not met**: sets differ at every σ; displacement 4.2e-3, 5.4e-3, 5.6e-3, normal multipliers 4.3e-2, 4.9e-2, 4.9e-2 (bounds 5.9, 0.59, 0.059 met); no fall |
| F2, corrected datum (reference configuration, post hoc) | as registered | same sets except the press step at σ = 1; differences 3.2e-2, 3.2e-3, 3.2e-4 (bounds met); falls 10.0× per decade |
| F3 long drag over 5 widths: full slip on the bound | 1e-12 | met: every contact node slips, on the bound exactly |
| F3 total Q/N = μ | 1e-9 | **registered, not met**: 2.1e-6 (in the slave edges' frame: 1.1e-16) |
| F3 stress and strain after 5 widths against 1 width | 1e-9 | met: 4.7e-11, 1.1e-10 |
| F4 both bodies translated 3 widths | no slip; same stick set; tractions 1e-10; one geometry iteration | met: slip 2.1e-15·max\|u\|, tractions 1.5e-12, one iteration |
| F5a k = 4 force | \|P_h/P − 1\| ≤ 0.5 % | met: 0.240–0.246 % (5.4–6.3 % at k = 0, 0.32–0.34 % at k = 3) |
| F5a k = 4 force ratio | \|Q_h/P_h − μ\| ≤ 1e-9 | **registered, not met**: −7.78e-4 at every step, about −0.077·a/R (post hoc a/R study below); every contact node slips, on the bound to round-off |
| F5b pressure L2 order, k = 0..4 | ≥ 0.85 at every step | **registered, not met**: 0.749–0.907. Pairwise 0.65, 0.86, 1.60, 0.19: the error levels off at k = 4 (5.2e3 → 4.5e3 Pa) |
| F5c pressure centroid against −(8/3)γa | ≤ 0.25 h, k ≥ 1; k = 4 negative and within 30 % | **registered, not met** for ≤ 0.25 h: 0.32 h at k = 4 (≤ 0.15 h at k ≤ 3); met for the sign and 30 %: −0.0822a … −0.0825a against −0.0726a |
| F5d k = 4 translation invariance | ≤ 0.2 % | met: 0.0056 % |
| F6 forward then back one width: friction reverses | at every slipping node | met: all 5 slipping nodes reverse |
| F6 dissipation = μN × total slip | 1e-9 | **registered, not met**: 1.7e-7 (node by node, μΣλ_N\|ĝ_T\|: exact) |
| C every step: sets settle; λ_N ≥ 0, zeros off the set; \|λ_T\| ≤ μλ_N; slipping nodes on the bound; stick slip ≤ 1e-12·max\|u\|; complementarity, gaps, balance, geometry change | as stage 1 | met: stick slip ≤ 3.0e-14·max\|u\|, gap ≥ −2.5e-13, complementarity ≤ 7.0e-14, balance ≤ 3.3e-11, change ≤ 2.0e-11 |
| C dissipation ≥ −1e-15 of μ·max λ·max\|u\| | registered | **registered, not met**: −1.8e-14, the round-off slip of stuck nodes (within their 1e-12·max\|u\| bound) times their traction |
| E injected errors E1–E6, each failing a registered test; E1, E2, E5 failing F3 or F4 | each | **registered, not met for E5** (E1–E4 and E6 met). E5 passes every registered test; a post hoc test catches it |
| K new tests, B0 and F5 at k = 0..2 under Haswell and SkylakeX | same verdicts; F5 within 1e-9, same sets | met: the 47 contact2d tests pass under both; B0 identical; F5 within 8.2e-14 (Haswell) and identical (SkylakeX), same sets |
| X0 stored values of another solver | optional | not done |

**Amendment (after results, before the final runs).** The registration measured the
first step's slip "from the contact-free solution (as `solve_frictional_contact_2d`
measures from zero)". The sentence contradicts itself: the small-sliding solver
measures from the reference configuration, and the two agree only when the contact-free
solution moves the contact surface by nothing tangentially. F2 showed it, because the
block's sides carry a prescribed field. A diagnostic run, from a temporary copy of the
module with only that rule changed, behaved as registered. The rule was then changed to
the reference configuration. F2's registered verdict stays not met. Every other result
here is from the corrected engine.

**Injected errors**, each applied once to the final engine and reverted, with the 11
tests of `tests/galerkin/test_contact2d_large_sliding_friction.py`:

- E1, slip from absolute positions: 5 tests failed.
- E2, the master's motion left out of the slip: 2 failed.
- E3, the coupling of the previous geometry in the slip: 2 failed.
- E4, the slip's tangent sign flipped (not the force's): 7 failed.
- E5, a rigid master's total translation instead of its step increment: only the two
  post hoc moving-line tests failed.
- E6, the tangential multipliers at half weight in the displacement: 6 failed.

**Post hoc additions**, made after their first results and labelled in the tests:

- A rigid line moved under a held block gives the dragged block's stresses (1e-9).
  When it stops under a slightly larger press, the slip is only that of the press
  (6e-7 measured, bound 1e-5).
- A gap closed with a sideways motion of 0.1 in one step: every contact node slips on
  the bound against the motion (the first-step datum).
- The force ratios in the slave edges' frame, which separate the Coulomb law from the
  projection on fixed axes: 1.1e-16 for F3. For F5, every contact node is on the bound
  to round-off (the largest deviation measured is 0), so the frame ratio is μ.
- The tie rule (after review). The variant tried first, "a node within 1e-10 of the
  bound sticks", removed the cycle but turned F4's slipping nodes, which are on the
  bound with zero slip in the translation step, to stick. It was rejected. The variant
  kept, "keeps its current state", left F1, F3, F4, F6 and the moving-line cases
  bitwise unchanged. A hold at the same press after a slide is a test.
- **The F5 offsets are finite contact geometry.** The decision rule was written before
  the runs. F5 at k = 3, s = −2a, with R = 50, 100 and 200 mm at fixed a gave a centroid
  excess beyond −(8/3)γa of −0.0190a, −0.0092a and −0.0043a (exponent in a/R 1.06), and
  Q/P − μ of −1.52e-3, −7.7e-4 and −3.9e-4 (exponent 0.985). Both are first order in
  a/R: about −0.92·(a/R)·a and −0.077·a/R. They do not fall with h, so the centroid
  error, measured in h, grows with refinement: 0.15 h at k = 3 and 0.32 h at k = 4.
  The same kind of mesh-independent part is the likely reason why the pressure L2 error
  levels off at k = 4 (F5b). That was not measured separately.
- F3's Q/N and the dissipation of C are checked in the tests against bounds set after
  their results.

`tests/galerkin/test_contact2d_large_sliding_friction.py` checks F1 (patch and curved),
F3, F4, F6, C, the post hoc cases and the refusals. The F5 and F2 studies take 10 to 70
minutes per level on one thread and are not part of the test suite.

## Complementarity constant per contact pair (2026-12-25)

The four sliding solvers of this page (small and large sliding, with and without friction) used to test their sets
with one constant for all pairs, from the largest Young's modulus of all bodies. With one body much stiffer than the
other, that c is far too large for the soft side and the frictional set iteration cycles: two blocks with the softer
one as the slave stopped with "active, stick and slip sets cycle" from a stiffness ratio of 1e4 in the small-sliding
frictional solver. Each pair now has its own c, from `E_p = min(slave, master)` (the slave's for a rigid master). The
lengths are still those of all pairs. The finite-strain solvers keep the old constant (see
[Limits of finite strain](#limits-of-finite-strain)).

The criteria were registered before the judging run (two revisions after review, both before it). Cases: a lower block
4 × 0.6 m (24 × 4 cells) held at its bottom, an upper block 1 × 0.5 m (7 × 4 cells) pressed by 0.2 mm at its top and
then moved along (1e-5 m in small sliding, 0.3 m in three rows in large sliding); the softer body has E = 1 GPa, the
other the ratio times that; ν 0.3, μ 0 and 0.3.

| Criterion | Registered | Result |
|---|---|---|
| N1 every case settles | ratios 1, 1e2, 1e3, 1e4, 1e5, 1e6; softer body as slave and as master; four solvers | met: at most 5 iterations a row (small sliding), 7 (large sliding) |
| N1 press forces agree | small sliding, large sliding and finite strain (where it settles) within 1e-3 | met |
| N1b softer slave | F against the same slave on a rigid line, at 1e6 ≤ 1e-4 and less than at 1e2 | met: 9.3e-7 to 9.5e-7 at 1e6, 9.3e-3 to 9.4e-3 at 1e2 |
| N1b softer master | \|F(1e6) − F(1e5)\| / F(1e6) ≤ 1e-4 | met: 1.4e-5 |
| N2 steel pair beside a pair 1e4 times softer | soft pair's force as solved alone: 1e-12 small sliding, 1e-9 large sliding | met: ≤ 1.8e-16 and ≤ 4.0e-12 |
| N2 fault injection | the old constant fails in the small-sliding frictional solver | met: "sets cycle" in both models (also in large sliding with the soft pair) |
| C3 equal moduli | bit-identical to the old constant | met; on every galerkin and simcase 2D contact test, the 295 solves (69 with different moduli) are bit-identical to those before the change |

The forces are normalised by E_soft × press. The large-sliding margin of N2 comes from its geometry stop (a change of
1e-10 of the largest displacement of all bodies), a scale common to the pairs. Recorded without a gate:

- **The global minimum** of the moduli in place of each pair's gives the same forces and iterations in every N2 case
  of the sliding solvers. Using the pair's own value cannot be told apart from it there.
- **A fine pair beside a coarse one.** The lengths in c are those of all pairs, so a pair with cells 100 times finer
  beside a coarse pair (same moduli) gives the coarse pair a c about 100 times too large. With friction, the coarse
  pair then stopped with "sets cycle" in both the small- and the large-sliding solver; alone it settles in 5 and 1
  iterations. Without friction both settle. Solve such pairs separately, or give them cells of a similar size.
- **Stacks of several bodies can still cycle, whatever the constant.** In an independent check on random stacks of
  2 to 4 blocks (moduli 1e7 to 3e12 Pa, friction 0 to 0.8), about 1 stack in 20 with friction still stopped with
  "sets cycle" for nearly any multiple of c, and about 1 in 40 without friction, for the old and the new constant
  alike. The stiffness ratio is not the only cause of cycling; the per-pair constant removes that cause only.
- **Finite strain** on the same cases: see [Limits of finite strain](#limits-of-finite-strain).

`tests/galerkin/test_contact2d_pair_scale.py` checks every criterion of the table and the message of the finite-strain
error.

## Finite strain

`solve_finite_strain_contact_2d(steps, *, plane="strain", material=NeoHookean2D)` and
`solve_finite_strain_frictional_contact_2d(steps, *, plane="strain",
friction_coefficient, material=NeoHookean2D)` replace the small-strain bulk of the
large-sliding solvers by a finite-strain one. Each `ElasticBody2D` is a plane-strain
compressible Neo-Hookean solid, W = μ/2 (tr C − 3) − μ ln J + λ/2 (ln J)², the law of
[hyperelasticity3d](hyperelasticity3d.md) with F₃₃ = 1. μ and λ are the plane-strain
Lamé constants of the body's E and ν, so the small-strain limit is the body's linear
material. The bulk is total Lagrangian on P1 triangles. Body forces and tractions are
dead loads. Prescribed displacements may be large, rigid rotations included.

```python
from galerkin.contact2d import solve_finite_strain_frictional_contact_2d

result = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=0.3)
st = result.steps[-1]
st.cauchy_stress[0]          # Pa, (T, 3, 3) per element, with sigma_zz
st.contact[0].state          # 0 open, 1 stick, 2 slip
st.residual_history          # scaled residual at every Newton iterate
result.halved_steps          # steps that had to be halved (see the limits)
result.doubtful_steps        # large steps whose two-sub-step answer differs
```

### Method and results

- **Geometry.** The mortar pairing, weighted gaps, D and M of the large-sliding
  solvers, in the current configuration. In 2D a piece is the overlap of one slave
  segment and one master segment, so their values, gradients and Hessians over the 8
  local DOFs (4 with a rigid master) are written in closed form. The derivatives are
  those of the closed-form expressions, carried by a small value, gradient and
  Hessian helper through the product, quotient and square-root rules; no automatic
  differentiation package is used (this differs from the registration's wording "no
  jets"). Segment ends are formed relative to each pair's first slave node, as a
  reference difference plus a displacement difference, so gaps keep the precision of
  the displacements.
- **Overlapping master pieces are refused.** Two master segments that overlap in
  projection on one slave edge (a folded or doubled master) raise an error that names
  the contact pair, the slave edge by its nodes and both master segments. This differs
  from the large-sliding solvers, which use the piece with the smallest gap.
- **Slip and friction force.** The weighted slip increment is t_j · (Σ D_jk Δx_k −
  Σ M_jl Δy_l) since the previous converged state, with the increments measured in
  the frame that turns with each slave edge: Δx_k = (x_k − x_1) − R_e (x̄_k − x̄_1) and
  Δy_l = (y_l − x_1) − R_e (ȳ_l − x̄_1), R_e the edge's rotation since then. A
  superposed rigid motion, rotation included, therefore causes no slip, also on a
  curved interface. On edges that do not rotate this is the registered increment; on
  rotating edges it differs from the registration, which took the increments in the
  fixed frame (that form is not frame indifferent on curved interfaces: a pressed
  curved pair turned by 90° in 3, 9 and 18 steps changed its tangential traction by
  8.4e-5, 2.5e-5 and 1.2e-5 of the peak pressure). t_j is the unit tangent of the
  length-weighted average of the current slave edge normals at the node. The friction
  force is the work of the traction on the material points, λ_T t_j · (D δx − M δy).
  The system is therefore unsymmetric.
- **Solve.** Each load step is one semismooth Newton iteration on the displacements
  and multipliers with the full tangent: the bulk tangent minus the geometric contact
  stiffness. The sets, the complementarity functions and the tie rule are those of
  `solve_large_sliding_frictional_contact_2d`. Each Newton system is equilibrated
  (rows, then columns), factored once with SuperLU and refined twice with that
  factorisation. Constraints that are combinations of the others (for example with
  matching slave and master meshes whose end nodes are held tangentially) are left
  out of the step. A backtracking line search on the scaled residual follows. A step
  stops when its sets repeat and the scaled residual is at 1e-12 or at its round-off
  floor (at most 1e-9). Each free force row is scaled by the largest of its load,
  contact force and absolute internal force Σ_e A |P| |∇N|, at least 1e-3 of the
  largest row scale and at least its own round-off over 1e-10; so a contact force
  10⁻⁶ of the bulk stress elsewhere is not measured against that stress. The round-off
  is ε(|K| |u| + ...). It is first taken with each body's mean displacement left out of
  u. That is too small for a stiff body that travels, whose iteration then converges and
  never stops; where all halvings fail, the step and the rest of the path are solved
  with the full u ([measured](#a-body-that-travels)). Each step
  starts from a contact-free predictor through the bulk tangent, each body's mean
  prescribed increment applied as a translation. The stress P is formed from F − I
  without cancellation, so small strains keep their precision. A step that fails is
  halved, at most 4 times; then `ContactConvergenceError` is raised. A failure is no
  settled sets within 50 iterations, a singular system, or no step that keeps J > 0 in
  every element.
- **Results.** `FiniteStrainContact2DResult` and `FiniteStrainFrictionalContact2DResult`
  hold `FiniteStrainContactStep2DResult` steps and `halved_steps`. A step has the
  fields of the large-sliding steps without the geometry iteration. `strain` is the
  Green–Lagrange strain and `stress` the Cauchy stress. Also per body:
  `first_piola_kirchhoff_stress`, `cauchy_stress` (with σ_zz), `deformation_gradient`
  and `jacobian`. Also per step: `residual_history`, `step_lengths`, `halvings`,
  `residual_floor` and `stopped_at_floor`.

#### A body that travels

A stored displacement is rounded at its full size, the common translation of its body
included. Cylinders on blocks (60 random ones, both elastic, the upper body pushed down)
showed what follows when the round-off estimate leaves that out: 22 stopped with
`ContactConvergenceError` although their sets had settled and their scaled residual
stayed at 1.1e-12 to 5.1e-11 for the rest of the 50 iterations. Of these 22, 16 solved
when the lower body was pushed up instead. With the full displacement, against criteria
registered on 2026-12-24 before the change:

| Check | Limit | Measured |
|---|---|---|
| Answers of before (the 60 contacts on three meshes, the pair exchanged, pushed from below) | every array, iteration count and list identical | 260 of 260 |
| Paths that stopped before, of the same sets | all answer | 160 of 160, of these samples only |
| Pushed down against pushed up, 60 pairs | force and largest pressure within 1e-7 | 7e-14 |
| 60 new contacts, both bodies carried by up to 20 times the approach, every second one with friction 0.3 | at least 57 answer; force within 1e-6 of the same contact not carried | 60 (3 before); 5e-15 without friction |
| Displacements of an accepted answer changed at random by 1e-6 of the body's deformation | the residual is above the floor | at least 1e7 times the floor |

A path that settles with the first estimate keeps its answer to the bit, needless
halvings included; with friction those change the slip a little (2e-6 in one test).

#### A stiff body under a small press

The body's rigid motion has been in the round-off estimate since the change above, and it is not what
refuses the answers below: that is the floor of the contact conditions. In that same second solve the forces and the contact
conditions are each held to their own floor. The floor of the conditions, the last digit
of the coordinates times the largest modulus over the shortest edge, passes 1e-9 for a
stiff body under a small pressure; the conditions must then hold to 1e-12, where a common
floor refused the step. Registered on 2026-12-24 before the change, on 120 random flat pairs (moduli
ratio 1 to 1e4, press 1e-8 to 1e-2 of the width, every third with friction 0.3):

- 97 answer (54 before): registered, not met, since the limit was 95 %. All 80 without friction answer. Of the 40
  with friction 23 stop: 21 have settled, with the contact conditions held only to 1e-10 to 2e-7 by the last digit of the coordinates, and 2 have not converged.
- The new frictionless answers are within 2.8e-5 of `solve_frictionless_contact_2d` for
  presses below 1e-4 (limit 1 %), and every answer of before is identical to the bit.

So a refusal is still possible, mostly with friction. The same frictionless pairs 1000
times larger stop in 34 of 42 cases, because their coordinates leave no exact zeros. Contacts
carried by more than about 1e5 times the press stop as well. In an independent review of
such refusals none gave a wrong answer.

### Limits of finite strain

- Plane strain only: plane stress at finite strain is a different law (incompressible
  through the thickness).
- Rigid masters only translate. Dead loads only: no follower pressure.
- No self contact, dynamics, plasticity, P2 elements, dual multipliers, AMG or
  JAX/PyTorch values.
- **Large steps and other equilibria.** A large step can reach another equilibrium.
  A step that had to be halved raises `ContactStepHalvingWarning` and is listed in
  `halved_steps`. A step need not be halved to land elsewhere: two free-sided blocks
  (7 × 3 and 5 × 2 cells) pressed frictionlessly to a stretch of 0.7 in one step
  converge to a tilted state 55 % from the uniform one. **The uniform state itself is
  unstable there:** the lowest eigenvalue of the stiffness on the motions the contact
  allows turns negative between stretches of 0.775 and 0.75 (between 0.825 and 0.815 for
  14 × 6 / 10 × 4 cells). Past such a point round-off decides which equilibrium even many
  small steps reach; `ContactStabilityWarning` names the steps that end there. A
  large step (a change of the Green–Lagrange strain above 0.1 in some element) is
  solved again in two sub-steps from the same start; if the two answers differ by more
  than 1 % of the step's deformation, `ContactStepEquilibriumWarning` is raised and the
  step is listed in `doubtful_steps` (`checked_steps` lists every large step; the
  one-step answer is kept). The check costs one more solve of each large step. It is
  not a proof: on one-step presses of the plain blocks to 0.8, 0.75 and 0.7 (four mesh
  pairs, μ 0 and 0.3; post hoc) it flagged both converged wrong states but one, which
  it missed (26 % off at 56 × 24 / 40 × 16, 0.75, μ 0.3), and flagged one exact state
  (14 × 6 / 10 × 4, 0.75, μ 0.3: the two-sub-step answer was the wrong one). With
  friction a large step is also path dependent: P_s's one-step press is flagged
  because in two sub-steps the bottom slips during the first half. Run large steps
  again with more steps and compare.
- **Unstable equilibria.** `ContactStabilityWarning` and `unstable_steps` name the load
  steps of a frictionless solve whose stiffness is negative in some motion that the
  active gaps and the supports allow, such as a column past its buckling load. A real
  body leaves that state. No answer changes. The count costs one factorisation per load
  step, 1.3 % of the solver's other time on 60 cylinders on blocks. It is not made with
  friction, where the tangent is not symmetric. It sees the active nodes as held in
  contact, and where nodes of the two surfaces coincide the stiffness itself depends on
  which side of the other node round-off puts them: a press within about 2 % of the
  critical one can be judged either way (0.813 or 0.8165 as the critical stretch of the
  14 × 6 / 10 × 4 blocks). Many paths stop with `ContactConvergenceError`
  where stability is lost, before any step ends in an unstable state.
- **Rigid punches.** Leave the walls of a rigid punch out of its polyline: the slave
  surface wraps the corners onto them and the solve stops with the overlap error
  (at 14 % depth on a 20 × 10 block). Without walls, a flat punch with sharp corners
  did not converge either, at 6 % depth (the active set flips at the node next to the
  corner); this is open. A flat punch whose corners lie on grid nodes stops in its first
  step (1 % depth on a 20 × 10 block): a node just outside a corner overlaps the punch by
  a sliver, and its multiplier grows without bound; with the corners moved to the middle
  of an element the same punch converges to 10 % depth. Make the body with the corners the slave: with a wide lower
  block as the slave under sharp corners the solve stopped with an error in all 8 runs
  of one comparison, and with the other choice all 8 passed.
- **A large rotation inside one contact step.** The tangential force depends on how a
  step that turns a contact surface far is split, not on rolling or on the choice of
  the slave. In one review case the first step turned an elastic wheel sector (R 1 m,
  half angle 0.6 rad, height 0.35 m, E 1 MPa, ν 0.3, μ 0.5) by 0.3 rad, moved it
  0.3 m and pressed it 5 mm at once. After it rolled back by 0.3 rad on a rigid plane,
  T/N at the end (half way) was −0.179 (−0.197) on 60 × 8 cells, −0.164 at 120 and
  −0.154 at 240; on an elastic block three times stiffer it was −0.148 (−0.180) with
  the wheel as the slave and −0.014 (+0.068) with the block as the slave. Two
  independent node-to-plane references of that case disagree with each other:
  −0.125 (−0.098) and −0.047 (+0.049). Coulomb friction depends on the path, and a
  one-step history of that size is measured differently in a fixed frame and in the
  frame that turns with each slave edge. With the wheel turned and moved before it
  touches, the solver agrees with an independent node-to-plane solution within 4 %
  (9 % half way) at 120 × 16 cells, −0.1056 (−0.0642) against −0.1096 (−0.0704); on
  the elastic block the two choices of the slave are 15 % apart, −0.066 (−0.030) and
  −0.076 (−0.044). The tangential force of rolling between two deformable bodies is
  therefore known only to about 15 %. Turn bodies before they touch, keep the
  rotation of a contact step small, and compare both choices of the slave. A wheel
  pressed before it turns agrees with the node-to-plane solution within 1 % at
  120 × 16 cells. The first press step of that wheel did not converge at 240 × 32
  cells on a rigid plane, nor at 120 × 16 on an elastic block, and a step without
  contact whose held faces only move rigidly does not converge either.
- **Very different moduli.** The finite-strain solvers keep one complementarity constant for all pairs, from the
  largest Young's modulus (the sliding solvers use one per pair, see
  [Complementarity constant per contact pair](#complementarity-constant-per-contact-pair-2026-12-25)). With the stiffer
  body as the slave, 42 of 45 problems settled at stiffness ratios from 10 to 1e5 (two blocks, pressed by 0.01 to 20 mm and
  moved along, with and without friction); the 3 others had friction and a press of 0.1 mm or less. With the softer body as
  the slave 23 of the 45 settled, and none of those 3. At a ratio of 1e6 most stop with either choice. Where both settle,
  the forces differ by 2 to 7 % on these coarse meshes. So try the stiffer body as the slave when such a pair stops.
  Taking the pair's constant here as well breaks the order check Q2 on P_f at its first residual
  triple (the first residual is c times the penetration, while every later iterate is unchanged); the constant, the
  floor and that check are the next change.
- **Small contact forces** were checked down to 10⁻⁶ of the bulk stress elsewhere.
- **Mesh distortion.** Under the 0.3 R cylinder of H1 the smallest current angle falls
  with h (11.5° to 1.8° at k = 0 to 3), about 3.3 contact half-widths from the
  centre, in the graded part of the mesh.
- There is no published comparison for finite-strain sliding.

### Validation of finite strain

**The stability warning**, registered on 2026-12-24 before it was written:

| Check | Limit | Measured |
|---|---|---|
| Blocks pressed in 10 steps, against the dense eigenvalues of the stiffness on the motions that keep the active gaps | the same verdict in every step | 1,512 of 1,512, 73 of them unstable (100 unlike pairs, and 60 pairs of one material registered after the first sample had shown 8 unstable steps) |
| A clamped column under a flat frictionless plate, thickness over length 1/12, 1/16 and 1/20, 16 cells across | the warning starts within 5 % of the shortening π²t²/(12 L²) | 1.017 of it for each (post hoc: 1.005 with 32 cells) |
| 60 cylinders on blocks | no warning where the dense count is 0 | none in 240 steps, none of them unstable |
| The same 60 | every array identical | 60 of 60, twice |
| The same 60, processor time of the solver | at most 25 % more | 12 % and 3 % less in two runs on a busy machine, so the difference is below the noise; the check itself, timed inside one run, is 1.3 % of the rest |
| Blocks, columns and cylinders again with the Haswell kernel of OpenBLAS | as above, against its own dense eigenvalues | the same: 1,512 of 1,512, 1.017, none in 240 |

The criteria were registered before any engine value existed, with one amendment
before the code. The fast checks are in `tests/galerkin/test_contact2d_finite_strain.py`
(42 tests, about 40 s on one thread); H1 and S1 are studies (scripts and
outputs outside the repository). "Post hoc" marks a check added after the results.

| Criterion | Registered | Result |
|---|---|---|
| B0, existing solvers | every hashed field of the existing contact2d suites bit-identical, default, Haswell and SkylakeX kernels | met: 87 solves, 6,961 fields (6,967 under Haswell), identical under each kernel |
| B1, uniform deformation | P exact to 1e-10 (stretch 1.5 × 0.8, simple shear γ = 1) | met: 8.4e-16 (stretch) and 4.7e-16 (shear), also through the solver |
| B2, against hyperelasticity3d | displacements to 1e-9 on a Kuhn extrusion | **registered, not met**: 1.7e-2 for a clamped block sheared by its top; a design error of the criterion (a Kuhn split is not mirror symmetric through the thickness, so the 3D discrete solution of a non-uniform state differs between the layers). Post hoc: the lifted force and tangent summed through the thickness equal the 2D ones (1e-12); a uniform state agrees to 1e-9 |
| Q0, segment pairs | 200 pairs, half within 1e-6 of an end crossing: gradient ≤ 1e-8, Hessian ≤ 1e-6, slope ≥ 1.8 | met: 6.0e-9 / 1.1e-8, slope ≥ 1.89; post hoc, the turning-frame slip: ≤ 1e-8, slope ≥ 1.8 |
| Q0, bulk | P and ∂P/∂F at 50 F, J in [0.3, 3]: same | met |
| Q1, Newton matrix | ≤ 1e-7 at the best step, slope ≥ 1.8, at P_f mid-path, R1 at 60°, sliding, a mixed state | met: 1.2e-10, 3.1e-10, 2.8e-10, 1.0e-11; slope 2.00 where measurable |
| Q2, rate | full-step tail ≤ 6 iterations | met: at most 4 iterations |
| Q2, rate | order ≥ 1.8 over residual triples above 1e3 × tolerance | met on P_f (smallest 2.21), Cattaneo–Mindlin (3.98) and Hertz (2.77); **registered, not met** on R1 with friction: in its rotation steps the full-step tail stalls (1.40e-4, 1.42e-4, then 1.2e-9), observed orders −979 and −30; cause not established. Post hoc: a pair without end crossings gives ≥ 1.8. Without the geometric stiffness (E1) P_f stops converging and the orders fall to 0.6–1.5 |
| P_f, two blocks | displacement, Cauchy stress and multipliers to 1e-9 (10 steps and one step) | met: u 1.4e-16, σ 1.5e-15, λ 5.7e-16 (10 steps); 1.4e-16, 1.5e-15, 3.8e-16 (one step, not halved) |
| P_s, full slip | multipliers, stress and slip to 1e-9 at every step | met: 9.8e-14; every node slips after pressing |
| R1, rotation | stress invariants, multipliers and sets unchanged to 1e-9 at 30, 60, 90° | met: 1.3e-14 / 6.2e-15 / 1.1e-14 (frictionless), 3.1e-14 / 1.9e-14 / 9.8e-15 (μ 0.3) (with the turning-frame slip increment, which differs from the registration on rotating edges). The small-strain large-sliding solver has a multiplier error of 0.83 at 10° and does not settle at 60° |
| R2, translation | no slip (1e-12 max\|u\| max w), sets unchanged, tractions to 1e-10, ≤ 2 iterations | met: 1 iteration; slip 1.3e-19 and 2.1e-18 of max\|u\| max w; tractions ≤ 2.3e-13 |
| L1, small-strain limit | difference to the large-sliding solvers falls ≥ 5× per decade (σ = 1, 0.1, 0.01), same sets | met: Cattaneo–Mindlin 1.57e-2, 5.04e-4, 5.03e-5 (×31, ×10); Hertz 5.05e-3, 5.96e-4, 6.05e-5 (×8.5, ×9.8) |
| H1, finite indentation | Richardson order ≥ 0.8 over k = 1..3 | met: 1.19 (frictionless), 1.03 (μ 0.3) |
| H1 | k = 3 within 1 % of the extrapolation | met: 0.022 % and 0.022 % |
| H1 | at 0.001 R within 1 % of plane-strain Hertz | **registered, not met** on the H1 meshes: 7.8 % at k = 3 (5 active nodes across the 0.19 mm contact). Post hoc, a fine zone only around the contact: 3.2 % (h = 31 µm), 0.58 % (h = 16 µm). The Hertz force is taken from the second moment of the contact force, P = π E* a²/(4R) with a² = 4 Σ x² f / Σ f (how a is obtained was not registered) |
| H1 | min J and min angle at 0.3 R reported | min J 0.785 (frictionless) and 0.790 (μ 0.3) at 0.01 to 0.15 half-widths from the centre; min angle 11.5°, 6.4°, 3.4°, 1.8° at k = 0..3, at 3.2 to 3.4 half-widths |
| S1, sliding | Coulomb law to 1e-12, slipping nodes on the bound | met: 0 (exact) |
| S1 | traction against the relative motion within 1e-9 rad | met: no slipping node with the traction along its slip |
| S1 | dissipation ≥ −1e-15 relative | met: no negative nodal dissipation |
| S1 | energy balance W − ΔE = D to 1e-3 per step | **registered, not met**: 0.68 % median, 0.73 % largest after the first slide step (18.7 % there, the stick-to-slip transition), at k = 2. Cause: the step discretisation of the work and dissipation; with twice the steps (k = 0) the median halves (0.77 % to 0.35 %) |
| S1 | steady force: max − min ≤ 1 % at k = 2 | **registered, not met**: 1.9 % (tangential), 1.4 % (normal), a monotone drift of the force towards the end of the slide (k = 0: 194.4 to 191.6 N/m); likely the front of the contact reaching the graded mesh (the fine zone ends 4 mm ahead of the final position); not established |
| S1 | each body balances to 1e-9 | met: ≤ 5e-15 |
| C, every step | λ_N ≥ 0 with exact zeros, Coulomb to 1e-12, gaps ≥ −1e-12 max\|u\|, complementarity, balance 1e-9, J > 0 | met in every step of the test file's runs |
| E1–E7, injected errors | each fails ≥ 1 test of the new file | met: E1 17, E2 26, E3 11, E4 3, E5 8, E6 11, E7 33 failing tests; each fails its target (E1 Q1 and Q2, E2 Q1 and B1, E3 R1, E4 R2, E5 P_s, E6 Q0, E7 B1) |
| K, kernels | the new tests and B0 under Haswell and SkylakeX: same verdicts; H1 at k = 0, 1 within 1e-9 and the same sets | met: the new tests pass under the default, Haswell and SkylakeX kernels; B0 identical under each; H1 at k = 0, 1 (both modes): forces within 2.5e-16 and the same sets in every step |
| I1, ironing | — | removed by amendment 1 (no legal copy of the article) |
| K1, rolling (registered after the result) | T/N at the end and half way within 10 % of an independent reference, and the two choices of the slave within 10 % of each other | **registered, not met**: with a first step that turns the wheel by 0.3 rad and slides it 0.3 m in contact, −0.179 (−0.197) at 60 × 8 cells, while the two independent references of that case differ, −0.125 (−0.098) and −0.047 (+0.049), and the slave choices give −0.148 (−0.180) and −0.014 (+0.068). Cause: the slip of a step with a large rotation depends on its frame. With the wheel turned before it touches: within 4 % (9 % half way) of the node-to-plane reference at 120 × 16, met; the two choices of the slave 15 % apart, not met |

Review checks, added after an independent review of the first stage (post hoc):

- **C1, uniform states in one step.** Two free-sided plain blocks (1 × 0.7 and 1 × 0.5 m,
  E 1 MPa, ν 0.3) pressed to a stretch of 0.999, 0.98 or 0.9 with μ 0 and 0.3 on four
  mesh pairs: all 24 converge and are exact to 1e-12 (before the solve was refined,
  20 failed). Stretch 0.9 with μ 0.3 is halved on the two finer pairs. With side
  rollers instead, 23 of 24 converge; the matching pair 28 × 12 / 28 × 8 at 0.9 with
  μ 0.3 does not.
- **C2, a curved frictional pair turned by its held faces** by 90° in 3 steps: the
  multipliers equal the pressed ones to 8.7e-13 of the peak pressure.
- **A small contact force under a large bulk stress**: at a contact pressure 1e-5, 3e-6
  and 1e-6 of the lateral stress the multipliers are exact to 3.1e-11, 8.6e-11 and 4.1e-10 (with one force scale for all rows, 3e-6 and 1e-6 came out 8.1e-7 and 2.7e-7 wrong).
