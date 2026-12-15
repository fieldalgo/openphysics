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

## Dual multipliers for friction

`solve_frictional_contact_2d(..., multipliers="dual")` replaces the standard P1
multipliers by dual (biorthogonal) ones. On each slave edge with linear shape
functions N₁ and N₂ the test functions are ψ₁ = 2N₁ − N₂ and ψ₂ = 2N₂ − N₁. Then
`∫ ψ_a N_b ds = δ_ab ∫ N_b ds`, so the slave mass matrix is diagonal, and the
nodal normal and Coulomb conditions are the consistent nodal form of the
continuous ones (Wohlmuth; Hüeber and Wohlmuth; Hüeber, Stadler and Wohlmuth).
Because ψ₁ + ψ₂ = 1, a constant pressure is still reproduced exactly.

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
- On a slave edge that the master covers only in part, biorthogonality holds on
  the whole edge, not on the covered part.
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
