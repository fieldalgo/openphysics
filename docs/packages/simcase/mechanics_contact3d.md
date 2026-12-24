# Contact of 3D bodies, frictionless or with Coulomb friction (`mechanics.contact3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_contact3d.md)

[Documentation home](../../README.md)

`mechanics.contact3d` solves small-strain contact without friction between the separate bodies of one `3d`
component, or between a body and a rigid plane or sphere. The solve is
[`galerkin.contact3d.solve_frictionless_contact_3d`](../galerkin/contact3d.md): linear tetrahedra, mortar
segment-to-segment coupling and an active set. With a `friction_coefficient` the solve is
[`solve_frictional_contact_3d`](../galerkin/contact3d.md#coulomb-friction) along a load path
([Coulomb friction](#coulomb-friction)). It is the kind `mechanics_nonlinear3d`, beside
[`mechanics.plasticity3d`](mechanics_plasticity3d.md), whose geometry, supports and `prescribed_displacement` it
shares. Studio's
[3D model](studio_3d.md#contact-plasticity-and-large-deformation) builds and runs models of this
kind, and **File › Open** opens a JSON document of it there.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Rigid sphere pressed into a quarter block",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [{"name": "block", "type": "layers", "z0": 0,
                  "layers": [{"name": "body", "thickness": 4, "material": "polymer"}]}]}}},
  "materials": {"polymer": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3}},
  "physics": {"indent": {"type": "mechanics.contact3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "contact": {"ball": {"slave": "z1", "rigid_sphere": {
      "center": ["0 mm", "0 mm", "54 mm"], "radius": "50 mm", "displacement": ["0 mm", "0 mm", "-0.02 mm"]}}}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

This is `examples/simcase/contact_sphere_on_block.json`: a quarter of a block (symmetry rollers on `left` and
`bottom`) under a rigid sphere of radius 50 mm pushed 0.02 mm into it, the Hertz case of a = 1 mm.

```python
from simcase import Document, run
result = run(Document.load("contact_sphere_on_block.json"))
result.displacement, result.stress                    # on the document mesh: (N, 3) m, (T, 3, 3) Pa
result.contact[0].contact_force, result.contact[0].contact_area   # galerkin's per-pair result: N, m^2
result.summary()["contact"]["ball"]                   # force, area, largest pressure, active nodes
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | as `mechanics.elasticity3d` |
| `physics.<name>.supports`, `prescribed_displacement` | as [`mechanics.plasticity3d`](mechanics_plasticity3d.md#prescribed-displacements) (no load factor: one solve) |
| `physics.<name>.traction`, `gauge_pressure`, `body_force_density` | as `mechanics.elasticity3d` |
| `physics.<name>.contact` | required, 1 to 16 pairs `{name: pair}` |
| `contact.<pair>.slave` | a boundary of one body: the surface whose nodes carry the contact pressure |
| `contact.<pair>.master` | a boundary of another body (elastic–elastic) |
| `contact.<pair>.rigid_plane` | `{"point": [L, L, L], "normal": [n, n, n], "displacement"?: [L, L, L]}`: the normal points out of the rigid body toward the slave (it is scaled to length 1) |
| `contact.<pair>.rigid_sphere` | `{"center": [L, L, L], "radius": L, "displacement"?: [L, L, L]}` |
| `physics.<name>.friction_coefficient`, `contact.<pair>.friction_coefficient` | a bare number ≥ 0 for every pair, and for one pair (overriding it); either makes the run frictional ([Coulomb friction](#coulomb-friction)) |
| `physics.<name>.load_factors` | with friction only: the load path, 1 to 200 finite factors; absent: `[1]` |
| `mesh.element_size` | required |

Each pair gives exactly one of `master`, `rigid_plane` and `rigid_sphere` (none: `E-KEY-MISSING`; two:
`E-CONTRACT`). A rigid surface's `displacement` is a translation (absent: it stays). Refused by name:
`element_order` (linear tetrahedra only), `load_steps` (give `load_factors` with friction), `load_factors` without
a friction coefficient (a frictionless run is one solve), `yield_stress`, E and ν on the physics entry, `force`,
`gravitational_acceleration`, `plane`, `absolute_pressure` (`E-ABSOLUTE-AS-LOAD`) and every heat key.

`simcase.contact3d_supports`, `simcase.check_contact3d` and `simcase.solve_contact3d` work as the
`mechanics.plasticity3d` helpers do.

## Bodies and surfaces

- **Bodies.** The mesh's node-connected parts, in the order of their smallest node, are the engine's bodies (a
  component of two disjoint boxes has two). Each becomes its own `Mesh3D` with its regions and faces; the results
  are put back on the document mesh's nodes and tetrahedra. Every body must be held against its six rigid motions
  by its own supports and prescribed displacements; the rigid-motion rule of `mechanics.elasticity3d` (which names
  the loose body) refuses one held only through contact. Load such a body by a prescribed displacement.
- **Contact surfaces.** A slave or master must select faces of exactly one body ("… lies on 2 separate bodies"),
  the two must be on different bodies ("… self contact is not supported"), and a contact surface carries no
  traction or gauge pressure. The faces are wound outward from their tetrahedra before they reach the engine.
- **Rigid plane.** Two triangles: a square in the plane, centred at the projection of the centroid of the slave
  nodes, half side twice their largest distance from that centroid, so it covers the slave.
- **Rigid sphere.** The slave must be one plane face normal to x, y or z (decided on the mesh, as for a roller), and
  the centre on the side the face looks to. The cap facing the slave is triangulated on a square grid of spacing at
  most `element_size / 4` over the slave's bounding rectangle grown by one `element_size`: the cells whose four
  corners lie within R sin 60° of the centre's axis, two triangles per cell, lifted onto the sphere. Slave nodes
  outside the cap have no multiplier. On the example the cap has 3,362 triangles.
- **No initial penetration.** A slave node more than 10⁻⁹ of the component's extent behind a rigid surface is
  refused with `E-DOMAIN`: "the rigid surface starts … m inside the slave; place it on or outside the slave's surface
  and move it by its displacement". Contact can start with a gap or touching.

## Run

Before any solve: the size bound (50,000 displacement unknowns, `E-MESH-COUNT`: the engine factors the free stiffness
of every body and keeps a dense column per active multiplier; its page measured 1.8 GB at 45,000 free unknowns), the
supports and prescribed displacements, the rigid-motion rule, the load rules and the contact surfaces above. Then
`solve_frictionless_contact_3d` with one `ElasticBody3D` per body (E and ν by region, the sorted prescribed
displacement, the tractions of its faces, the body force) and one `ContactPair3D` per pair. A document run and the
direct call give byte-identical results.

Refusals of the solve: galerkin's `ContactConvergenceError` (the active set does not settle within 50 iterations or
revisits a set) → `E-DOMAIN` at `physics.<name>.contact`; its `ValueError` (master projections that overlap on a
slave face, …) → `E-CONTRACT` there; a result that is not finite → `E-DOMAIN`.

**A contact that the mesh misses.** When a pair carries no force although the load presses its surfaces into each other between the
slave nodes, the run is refused: `E-DOMAIN` at `physics.<name>.contact.<pair>`, with the overlap. Other overlaps without a force give the warning
**`W-CONTACT-MISSED`** there, as do a contact found only in part and surfaces that do not face each other, and a patch of too few elements **`W-CONTACT-COARSE`** or **`W-CONTACT-PRESSURE`** ([below](#elements-across-the-contact)). Give both contact boundaries a smaller element size ([limits](../galerkin/contact3d.md#limits)).
`simcase run --strict` exits 3 on all three unless `physics.<name>.accept` names the code with a reason.

### Elements across the contact

`elements_to_edge` in the summary of each pair counts the elements from the middle of its contact patch to its edge (`null` without
contact, and for a patch that covers its whole slave face or every node that faces the master). A rigid sphere on a deep block gave, for Poisson's ratios up to 0.35:

| Elements to the edge | Force | Largest pressure, against Hertz | Said |
|---:|---:|---:|---|
| 1 | 10 to 50 % too high | 0.9 to 3.1 times | `W-CONTACT-COARSE` |
| 2 | 6 to 11 % too high | 1.4 to 2.3 times | `W-CONTACT-COARSE` |
| 3 | 2 to 5 % too high | 1.3 to 1.6 times | `W-CONTACT-PRESSURE` |
| 4 | 2 % too high | 1.2 to 1.4 times | `W-CONTACT-PRESSURE` |
| 6 | 1 % | 1.1 to 1.2 times | nothing |

At Poisson's ratios of 0.45 and 0.49 linear tetrahedra are too stiff as well: with 3.5 elements the force was still 4 to 12 % too high
(up to 16 % in a review) and the largest pressure 1.7 to 2.4 times Hertz's.

- **`W-CONTACT-COARSE`**: fewer than 3 elements to the edge, or a patch of fewer than 3 slave nodes across. The force can be wrong too.
- **`W-CONTACT-PRESSURE`**: the contact itself is within about 5 % (but see 0.45 and 0.49 above) and the largest pressure is not right: 3 to 6 elements to the edge, or a largest pressure more
  than 12 % above the average around its node, because the pressures of neighbouring nodes alternate (a Poisson's ratio near 0.5).
  Accept this code when only the force, the approach or the contact area is used.
- **Below the surface**: the elements of both bodies count to a depth of half the contact width. Fewer than 2 to that depth raise
  `W-CONTACT-PRESSURE`, less than 1 `W-CONTACT-COARSE`, however fine the surface is. `elements_to_edge` counts the surfaces only.
- **Two elastic bodies**: the coarser of the two surfaces counts. With meshes that differ, the largest pressure of a patch of 3 to 6 elements was up to
  2.8 times Hertz's, and a fine slave surface on a coarse master had a force 10 % off. Give both surfaces the same element size.
  A rigid master is not counted. The stiffness of the master does not enter the count: a very stiff and flat master is counted although its mesh
  hardly matters. In a review of cases right within 1 % in force and 5 % in pressure, 20 of 49 were reported, 15 before the master counted.
- **Not counted**: bending elsewhere in the bodies, which can put the force further off. A narrow block that presses a wide slave face
  leaves no open node beside the contact, so `elements_to_edge` is `null` and nothing is said of the very high pressure at the
  block's edge, which grows with every refinement.

**The example has 2.8 elements to the edge.** Its force is about 10 % above that of a fine mesh and its largest pressure is 1.8 times
Hertz's: do not read the largest pressure from it. It shows how to write the document, and its `accept` says so.

## Coulomb friction

```json
"physics": {"indent": {"type": "mechanics.contact3d",
  "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
  "contact": {"ball": {"slave": "z1", "rigid_sphere": {"center": ["0 mm", "0 mm", "54 mm"], "radius": "50 mm",
                                                       "displacement": ["0 mm", "0 mm", "-0.02 mm"]}}},
  "friction_coefficient": 0.5,
  "load_factors": {"values": [0.25, 0.5, 0.75, 1, 0.5]}}}
```

A `friction_coefficient` on the physics entry or on any pair makes the run frictional; a pair without one takes the
entry's, or 0 when the entry gives none. Without any, the run is the frictionless one above, unchanged.

`load_factors` is the load path: at the factor s every traction, gauge pressure, body force, prescribed displacement
and rigid-surface displacement is s times its document value, so the path above presses the sphere in four steps and
lifts it halfway back. Each factor is one `ContactLoadStep3D`; slip is measured from the previous factor's converged
state, so the result depends on the path. Factors may decrease (unloading) and need not end at 1. Separate stages
(press, then shear) are not one factor times the loads and cannot be written.

The run makes the checks before the solve above, builds one step per factor and calls
`solve_frictional_contact_3d(steps, friction_coefficient=[one value per pair])`. A document run and the direct call
give byte-identical results. galerkin's `ContactConvergenceError` (a step's Newton iteration does not settle within
50 iterations) is `E-DOMAIN` at `physics.<name>.contact`, naming the load factor of that step; its other
`ValueError` is `E-CONTRACT` there.

The result is `mechanics.contact3d-friction-result-v1`, layout `contact3d-friction-p1-node-tet-regions-v1`: the
arrays of the frictionless layout at the last factor, except that `displacement` and `reaction_force` are given at
every factor, and these:

| Array | Shape | Unit | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | the document's factors |
| `displacement`, `reaction_force` | (K, N, 3) | m, N | at every factor (time axis `load_factor`); the last row is the end of the path |
| `contact_state` | (M,) | | at the last factor: 0 open, 1 stick, 2 slip (`contact_active` is 1 when not open) |
| `contact_normal` | (M, 3) | 1 | galerkin's nodal unit normal, out of the slave |
| `tangential_traction` | (M, 3) | Pa | the nodal tangential multiplier: the friction traction on the slave is Σ λ_T,j φ_j |
| `slip` | (M, 3) | m | the slave's tangential motion relative to the master, summed over the path |

The summary adds `load_factors`; per pair `friction_coefficient`, `stick_area`, `maximum_tangential_traction`,
`stick_nodes` and `slip_nodes`; and `steps` (per factor: the Newton iterations, the complementarity residual and per
pair the contact force and the stick and slip counts). The example path above: 145 multiplier nodes, 3, 10, 49, 12
and 22 Newton iterations; the 49 of the third step is near the engine's limit of 50.

## Results

`mechanics.contact3d-result-v1`, layout `contact3d-p1-node-tet-regions-v1`.

| Array | Shape | Unit | |
|---|---|---|---|
| `displacement`, `applied_force`, `reaction_force`, `contact_force` | (N, 3) | m, N | on the document mesh's nodes |
| `strain`, `stress` | (T, 3, 3) | 1, Pa | per tetrahedron |
| `von_mises_stress` | (T,) | Pa | |
| `contact_node_ids`, `contact_pair_index`, `contact_active` | (M,) | | the slave multiplier nodes of every pair, pair after pair: node, pair (document order) and 1 when in the final active set |
| `contact_pressure` | (M,) | Pa | the nodal multipliers λ_j of p_h = Σ λ_j φ_j, compressive positive; exactly 0 when inactive |
| `gap` | (M,) | m | the weighted gap divided by ∫ φ_j after deformation |

The summary adds `bodies` (the regions of each body), `force_imbalance` (the sum of applied, reaction and contact
forces) and, per pair, the slave and master, the slave and master bodies, the rigid triangle count,
`contact_force`, `contact_area` (galerkin's: the paired area where p_h > 0), `maximum_contact_pressure`,
`multiplier_nodes` and `active_nodes`; then `active_set_iterations` and `complementarity_residual` (N m). `rounding` has
`checked` false, and the printed report says so: the contact solves do not estimate the
[rounding of slender bodies](../galerkin/contact3d.md#limits).

The example: 1,305 nodes, 6,144 tetrahedra, 7 active nodes after 3 active-set iterations, 1.8 s (one thread); the
quarter's contact force 9.478 N, the bodies balanced to 4 × 10⁻¹⁴ N.

## Validation

Criteria were registered before the implementation (2026-12-19), those of friction before its implementation the
same day. Tests: `tests/simcase/test_mechanics_contact3d.py` (48 tests, about 19 s at one thread).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | the example against `solve_frictionless_contact_3d` called by the test with its own body, tags and sphere cap (the rule above, written in the test); also on the `mesh3d_from_arrays` read-back | SHA-256 of every array equal | equal |
| I2 | the same body in mm and in m | ≤ 1e-10 relative | met |
| C-A1 | a 4 mm block on rollers pressed by a rigid plane 4 µm: σ_zz = −Eδ/L everywhere, every slave node active, pressure Eδ/L, area L² | ≤ 1e-9 | met |
| C-A2 | two boxes (200 and 100 GPa) across a 0.5 mm gap, the upper pushed 0.6 mm: σ_zz = −(d − g₀)/(H₁/E₁ + H₂/E₂) in both, pressure and force | ≤ 1e-9 | met |
| C-A2b | post hoc: C-A2 with the lower body made of two stacked steel boxes (three regions, two bodies). Added after a registered fault injection (each body given the material of the region with its index) passed C-A2, whose bodies and regions come in the same order | ≤ 1e-9 | met; catches that fault |
| C-A3 | the upper pushed 0.3 mm (the gap stays open): every multiplier 0, the upper translated by −0.3 mm, the lower at rest | exact zeros; ≤ 1e-12 | met |
| L3 | C-A1 against `mechanics.plasticity3d` (σ_y very high) with the same displacement prescribed on the top | ≤ 1e-9 | met |
| H1 | Hertz: the contact radius from the area, sqrt(4A/π), within 2h of Hertz's radius (3PR/(4E*))^(1/3) for the measured force P | ≤ 2h at h = a/2 (test), a/3, a/4 (study) | 0.084 h, 0.048 h, 0.090 h |
| H2 | the relative L2 difference between the multipliers and Hertz's profile p₀ sqrt(1 − r²/a²) at the slave nodes with r < a (study) | falls from a/2 to a/4 | 0.80, 0.60, 0.49 |
| — | refusals by name, value and on the mesh, before the solve; the engine's errors mapped | code and path | met |
| F-I1 | the example with friction 0.5 along [0.25, 0.5, 0.75, 1, 0.5] against `solve_frictional_contact_3d` called by the test with the steps it builds itself; also on the read-back | SHA-256 of every array of every step equal | equal |
| F-I2 | the same in mm and in m: displacement, pressure, tangential traction, slip | ≤ 1e-10 relative | 0 (identical) |
| F-A1 | a 6 × 5 × 3 mm block (E 1 GPa, ν 0.3, μ 0.3) on a rigid plane, its top moved by s(D_t, 0, −D_n) with D_n = 3 µm and the exact side tractions, at s = 0.5 and 1: below the threshold D_t* = μ(λ + 2G)D_n/G (D_t = 0.99 D_t*) every node sticks; displacement, stress, pressure, tangential traction and zero slip of the uniform state | ≤ 1e-9 | 1.4e-13 |
| F-A2 | the same at 1.01 D_t*, 30° from x: every node slips, \|λ_T\| = μλ_N, slip s(\|D_t\| − D_t*) along the shear | ≤ 1e-9 | 1.5e-13 |
| F-L1 | friction 0 (one factor) against the frictionless document: displacement and pressure, same active set | ≤ 1e-10 | 4.4e-15 |
| F-P1 | F-A2 with 0.1 on the entry and 0.3 on the pair against 0.3 on the entry | every array bit-identical | identical |
| — | documents without friction: every array and the summary of 26 runs against the code before the key | SHA-256 equal | 26/26, with the Haswell and SkylakeX OpenBLAS kernels |
| — | friction refusals by name (`load_factors` without friction, `load_steps`, negative coefficients, 0, more than 200 or non-finite factors) and the frictional engine's errors mapped; `simcase fix` writes `"0.3"` as `0.3` (bit-identical run); `simcase explain` lists both coefficients (unit 1) and `load_factors` | code and path | met |

Recorded, not a criterion (a separate study run at the three sizes, one thread): the total force at δ = 0.02 mm against the half-space
Hertz force (4/3) E* R^(1/2) δ^(3/2) = 29.30 N was 37.91, 36.57 and 35.91 N at h = a/2, a/3, a/4 (1.29, 1.25 and
1.23 times), above the registered expectation of a few to about 15 %. The block is 4a deep with a held bottom, and
linear tetrahedra are stiff at these sizes; the ratio falls with h. The peak multiplier was 1.85, 1.68 and 1.52
times Hertz's p₀ for the measured force: as the engine page reports, the peak converges slowly from above. The three
sizes took 1.8, 4.3 and 28.6 s and at most 780 MiB. H1 has little power at h = a/2, where 2h is as large as a.

## Limitations

- The engine's limits apply ([contact](../galerkin/contact3d.md#limits)): small strain and small
  sliding (the pairing is made once in the reference configuration), no self contact, P1 only, a body must be held
  without contact, the peak pressure converges slowly.
- With friction, the engine's limits also apply ([Coulomb friction](../galerkin/contact3d.md#coulomb-friction)): one
  coefficient for stick and slip, Coulomb per node, a Newton iteration that is not globally convergent (a step that
  does not settle is refused; more load factors can help), and a spurious friction traction on nonmatching meshes.
  The document checks above are uniform states on a rigid plane; partial slip (Cattaneo–Mindlin) is checked only in
  the engine.
- A rigid sphere needs a plane slave face normal to x, y or z; a rigid plane is a finite square sized from the slave.
  Other rigid shapes are not provided.
- Hertz's half space is not a document (a finite block with held faces); the checks above compare the contact
  radius for the measured force, which the far field barely changes, and record the force. The engine's own Hertz
  study prescribes the exact far field.
- **No new stored values of an independent tool.** This layer adds no numerics: I1 ties a document run to the
  engine, which is checked against stored scikit-fem 12.0.2 values on the same discretisation (its check S).
