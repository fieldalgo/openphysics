# Contact of planar bodies, small or large sliding (`mechanics.contact2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_contact2d.md)

[Documentation home](../../README.md)

`mechanics.contact2d` solves small-strain contact of planar elastic bodies (plane stress or plane strain) on one
`2d` region component: between the separate bodies of the mesh, or between a body and a rigid line or cylinder. The
surfaces may slide little (`"small"`, the pairing is made once) or far (`"large"`, the pairing follows the current
configuration), each without friction or with Coulomb friction. The solve is
[`galerkin.contact2d`](../galerkin/contact2d.md): linear triangles, mortar segment-to-segment coupling and an active
set. The kind is `mechanics_contact2d`; its geometry, boundary names and materials are those of the 2D region
mechanics documents ([`mechanics.elasticity2d`](mechanics2d.md)). Studio's [2D physics
page](workspace.md#contact-on-the-2d-page) runs it on all four routes.

| `sliding` | friction | steps | solver |
|---|---|---|---|
| `"small"` (default) | none | one | `solve_frictionless_contact_2d` |
| `"small"` | `friction_coefficient` | the load path | `solve_frictional_contact_2d` |
| `"large"` | none | the load path | `solve_large_sliding_contact_2d` |
| `"large"` | `friction_coefficient` | the load path | `solve_large_sliding_frictional_contact_2d` |

```json
{
  "openphysics": "0.3",
  "name": "Rigid cylinder pressed on an elastic block (Hertz line contact)",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "2d", "length_unit": "mm", "depth": null,
    "domain": {"xmin": -8.0, "xmax": 8.0, "ymin": -4.0, "ymax": 0.0},
    "background": {"material": "block"}, "features": [], "finalize": "later_wins", "boundary_tags": []}}},
  "materials": {"block": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3}},
  "mesh": {"element_size": "0.125 mm"},
  "physics": {"indent": {"type": "mechanics.contact2d", "plane": "strain",
    "prescribed_displacement": {"bottom": {"x": "0 mm", "y": "0 mm"}},
    "contact": {"top": {"slave": "top", "rigid_cylinder": {
      "center": ["0 mm", "50 mm"], "radius": "50 mm", "displacement": ["0 mm", "-0.02 mm"]}}}}}
}
```

This is `examples/simcase/contact_cylinder_on_block.json`: a 16 mm × 4 mm block, bottom held, sides free, under a
rigid cylinder of radius 50 mm pushed 0.02 mm into it (Hertz line contact, half-width about 1 mm). The second
example, `sliding_cylinder_on_block.json`, presses a cylinder of radius 100 mm 0.01 mm into the same block and then
slides it 2 mm with friction coefficient 0.3 ([Sliding and friction](#sliding-and-friction)).

```python
from simcase import Document, run
result = run(Document.load("contact_cylinder_on_block.json"))
result.fields["displacement"], result.fields["contact_pressure"]   # (N, 2) m on the mesh; (M,) Pa at the slave
result.summary()["steps"][-1]["contact"]["top"]                    # force per depth, width, peak, node counts
result.engine                                                       # galerkin's own result
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | as `mechanics.elasticity2d` (by region) |
| `physics.<name>.plane` | required: `"stress"` or `"strain"` |
| `physics.<name>.prescribed_displacement.<side or tag>.{x, y}` | required; each body must be held by its own |
| `physics.<name>.traction.<side or tag>`, `body_force_density` | as `mechanics.elasticity2d` (2-vectors) |
| `physics.<name>.contact` | required, 1 to 16 pairs `{name: pair}` |
| `contact.<pair>.slave` | an exterior boundary of one body: the surface whose nodes carry the contact pressure |
| `contact.<pair>.master` | an exterior boundary of another body (an elastic master) |
| `contact.<pair>.rigid_line` | `{"point": [L, L], "normal": [n, n], "displacement"?: [L, L]}`: the normal points out of the rigid body toward the slave (scaled to length 1) |
| `contact.<pair>.rigid_cylinder` | `{"center": [L, L], "radius": L, "displacement"?: [L, L]}` |
| `physics.<name>.sliding` | `"small"` (default) or `"large"` |
| `physics.<name>.friction_coefficient`, `contact.<pair>.friction_coefficient` | a bare number ≥ 0 for every pair, and for one pair (overriding it); either makes the run frictional |
| `physics.<name>.multipliers` | `"standard"` (default) or `"dual"`: the engine's multiplier space, with friction only |
| `physics.<name>.load_path.load_factor` | one factor per step: scales every traction, body force and prescribed displacement |
| `physics.<name>.load_path.translation.<pair>` | one (x, y) per step: the rigid surface's absolute translation, not scaled |
| `physics.<name>.load_factors` | shorthand of a `load_path` with only `load_factor` |
| `geometry.components.<c>.depth` | null: per metre of depth; a length: the summary adds totals in N |
| `mesh.element_size` | required |

Each pair gives exactly one of `master`, `rigid_line` and `rigid_cylinder` (none: `E-KEY-MISSING`; two:
`E-CONTRACT`). A rigid surface's `displacement` is a translation that the load factor scales (absent: it stays).
A list of more than three numbers, such as a long `load_factor` column, is written as a tagged array
`{"values": [...]}`.

Refused by name (`E-CONTRACT` unless stated): `load_steps` (give `load_path`), `element_order` (linear triangles
only), `force` and `force_per_depth` (point loads), `supports` (2D documents hold bodies by
`prescribed_displacement`), E and ν on the physics entry, every heat key, `gravitational_acceleration`,
`yield_stress`, `absolute_pressure` (`E-ABSOLUTE-AS-LOAD`), and `rigid_plane` / `rigid_sphere` (3D surfaces; give
`rigid_line` / `rigid_cylinder`).

Contract rules:

- Frictionless small sliding is one solve and takes no `load_path` or `load_factors`.
- `multipliers` needs a friction coefficient.
- `load_path` and `load_factors` together are refused.
- A `translation.<pair>` is refused on an elastic master (it moves by its own prescribed displacement), on a rigid
  surface that also gives `displacement`, and for a pair name that does not exist (`E-SELECTION-UNKNOWN`).
- Every column of `load_path` has the same length K, 1 to 200 (`E-DOMAIN`).
- A slave that also carries a traction is refused.

`simcase.solve_contact2d(document, mesh, region_materials)` solves on the region mesh that
`simcase.thermal_regions.build_region_mesh` returns; its fields equal `run`'s bit for bit.
`simcase.contact2d_mesh(document)` is the mesh step `run` takes (the region mesh, its materials, its minimum triangle
angle, the mesh time and the handoff's notes), and `simcase.solve_contact2d_meshed(document, meshed)` solves on it:
its fields, diagnostics and summary equal `run`'s but for the timing. A caller (Studio's 2D page) bounds the mesh
between the two.

## Bodies and surfaces

- **Bodies.** The mesh's node-connected parts, in the order of their smallest node, are the engine's bodies. Two
  bodies are separated by a void feature (a conforming mesh shares the nodes of touching regions, so touching
  regions are one body). Each becomes its own galerkin `Mesh` with its regions and boundary tags; the results are put
  back on the document mesh's nodes and triangles. Every body must be held against its rigid motions by its own
  prescribed displacements; one held only through contact is refused before the solve, naming its regions. Load such
  a body by a prescribed displacement, for example on its top.
- **Contact surfaces.** A slave or master selects exterior edges of exactly one body ("… lies on 2 separate bodies"),
  the two must be on different bodies ("… self contact is not supported"), and a contact surface shares no edge with
  a traction. Two pairs whose slaves (or masters) share an edge and that have the same partner (the same master
  body, or both a rigid surface) are refused ("… give each contact surface once"): the second would change
  the pairing of the first. For two rigid surfaces on one face, for example two rollers, tag one named piece of the face
  for each in `geometry.boundary_tags` and give each pair its own piece; the refusal says so. The surfaces reach the engine as the tags `contact:<pair>:slave` and
  `contact:<pair>:master`.
- **Rigid line.** A line perpendicular to the slave (the slave has no extent along it) is refused with `E-DOMAIN`
  ("… the line is perpendicular to the slave …"). A polyline along the line: over the slave's extent projected on the line, widened by the load
  path's translations and the slave body's prescribed displacements, plus two element sizes on each side, with short
  end segments of two element sizes.
- **Rigid cylinder.** The slave must be one straight boundary, and the centre on the side it looks to. The circle is
  a polyline over ±60° about the slave's normal, at a spacing of at most `element_size / 4`. On the Hertz example it
  has 3,353 nodes; on the sliding example 6,704.
- **No initial penetration.** A slave node more than 10⁻⁹ of the mesh extent behind a rigid surface is refused with
  `E-DOMAIN`: "the rigid surface starts … m inside the slave; place it on or outside the slave's surface and move it
  by its translation". Contact can start with a gap or touching.
- **The end of a rigid surface.** When an active slave node lies beyond the ends of a rigid line's polyline, or is
  paired on the first or last facet of a rigid cylinder's arc, at any step, the run is refused with `E-DOMAIN`: "contact.<pair>: the contact reaches the end of the rigid
  surface at step k (slave node n); …". Small sliding pairs the reference slave with the reference polyline, large
  sliding the current slave with the translated one. A slave node with no master at a step is counted per pair and
  step as `unpaired_slave_nodes`; it carries no multiplier.

## Run and the load path

Before any solve: the size bound (50,000 displacement unknowns, `E-MESH-COUNT`, as in 3D), the prescribed
displacements, the rigid-motion rule, the contact surfaces and rigid surfaces above. Then one `ElasticBody2D` per
body (E and ν by region, the sorted prescribed displacements, the tractions of its edges and the body force, each
times the step's load factor), one `ContactPair2D` per pair and, except for frictionless small sliding, one
`ContactLoadStep2D` per row of `load_path`. A rigid surface is `RigidSurface2D(polyline, prescribed_displacement)`
with the row's translation, or its `displacement` times the row's load factor. A document run and the direct call on
the inputs the kind builds give byte-identical results.

```json
"load_path": {"load_factor": {"values": [0.25, 0.5, 1, 0.5]}}
"load_path": {"translation": {"top": [["0 mm", "-0.01 mm"], ["0.1 mm", "-0.01 mm"], ["0.2 mm", "-0.01 mm"]]}}
```

The first path presses in three steps and unloads halfway; the second presses a rigid surface 0.01 mm and slides it
at that depth, which a load factor cannot write. Without a path, a document has one step of factor 1.

Refusals of the solve keep the engine's reason: galerkin's `ContactConvergenceError` is `E-DOMAIN` at
`physics.<name>.contact` ("the active set …" or, with large sliding, "the contact geometry … does not settle at step
k (…)"); its `ValueError` (for example redundant constraints of a pair and its mirror, slave and master swapped) is `E-CONTRACT` there, as
"the contact solve failed: <the engine's text>"; a result that is not finite is `E-DOMAIN`. A refusal of one pair
(a master behind the slave) is at `physics.<name>.contact.<pair>` and names the pair; the redundant-constraints
refusal names the document's pairs. A slave node whose prescribed displacements fix its constraint direction gives
the redundant refusal only when it is active on the converged sets: a held node that ends open, such as the
y-held corner of the Hertz half model, is solved.

The run's warnings (`W-CONTACT-LARGE-SLIDING`, `W-CONTACT-NO-PAIRED`, `W-CONTACT-CIRCLE-SIDES`) are also the
document's diagnostics: `openphysics run --strict` exits 3 on them unless `physics.<name>.accept` names the code
with a reason (`"accept": {"W-CONTACT-NO-PAIRED": "the pair is a placeholder"}`).

With large sliding and friction, slip in the first step is measured from the reference configuration (the engine's
definition): tangential motion before the surfaces touch counts as slip. Give a first row without tangential motion
(press, then slide), as the sliding example does.

## Sliding and friction

**Small sliding** pairs the surfaces once, in the reference configuration; the normal gap is linearised. A rigid
surface's tangential translation does not move the contact. In numbers: after a small-sliding solve, for each active
slave node j, t_j = |(u_j − u_m(j)) · τ_j| is its tangential motion relative to its paired master point (a rigid
master's translation counts as the master's motion) and ℓ_j the length of that master edge (the polyline segment or
the elastic master's boundary edge). The summary reports max t_j/ℓ_j per pair as
`maximum_tangential_motion_over_master_edge`. Above 1 the summary carries the warning `W-CONTACT-LARGE-SLIDING`:
"contact.<pair>: slave node n moved tangentially by t m (more than the master edge length ℓ m) at step k; small
sliding pairs the surfaces once, in the reference configuration; use sliding: \"large\"". On the Hertz example the
ratio is 0.088; a cylinder moved sideways by half a polyline spacing gives about 0.5 and no warning, by two spacings
about 2 and the warning.

A pair with no slave node paired with its master at any step (a master that never faces or overlaps the slave)
carries no force; the summary carries the warning `W-CONTACT-NO-PAIRED` for it: "contact.<pair>: no slave node is
paired with the master at any step, so the pair carries no force; check that the master faces the slave and overlaps
it".

A round body is meshed from a polygon: a circle gets its sides from `mesh.element_size`, or exactly
`circle_segment_count` sides from a `mesh.controls` entry on the circle
(`{"select": "disk", "circle_segment_count": 1024}`). The contact pressure follows the straight facets: on a steel
half disk (R 4 mm) pressed 0.05 mm onto a rigid line, the peak pressure with 32 sides is 3.3 times and with 128 sides
1.37 times that with 1024. When the contact zone of the last step holds a corner of a curved slave and a straight run of
its edges there is longer than a quarter of the contact width, the summary carries `W-CONTACT-CIRCLE-SIDES`:
"contact.<pair>: the curved slave is drawn with straight facets up to L m long, r of the contact width w m; …; give the
circle more sides (mesh.controls circle_segment_count)". A flat slave never warns; an elastic master is not checked.

**The contact patch.** When a pair carries no force at any step although the load presses its surfaces into each other between the slave nodes, the run
is refused: `E-DOMAIN` at `physics.<name>.contact.<pair>`, with the overlap. Other overlaps without a force, a large overlap left beside one and surfaces that do not face each other give the warning `W-CONTACT-MISSED`, a
patch of too few elements `W-CONTACT-COARSE` or `W-CONTACT-PRESSURE`. Give both contact boundaries a smaller element size
([limits](../galerkin/contact2d.md#limits)).

`elements_to_edge` in the summary of each step counts the elements from the middle of the contact patch to its edge. Below 3
`W-CONTACT-COARSE` says that the force can be wrong too (under a rigid cylinder, up to 25 % at 1 element and 5 % at 2). From 3 to 6
`W-CONTACT-PRESSURE` says that only the largest pressure depends on the mesh (up to 1.4 times the right one below 4). It also says so when the
largest pressure stands more than 12 % above the average around its node, because the pressures of neighbouring nodes alternate, which
happens on finer meshes too at a Poisson's ratio near 0.5. Fewer than 2 elements below the surface, to a depth of half the contact width,
raise it as well, and less than 1 `W-CONTACT-COARSE` ([more](mechanics_contact3d.md#elements-across-the-contact)). Accept it when only the force is used.

**The bodies behind the contact.** The triangles are linear, so a body that bends on few of them, or that is nearly incompressible, is
too stiff and the contact force too large: 2.4 times for a cantilever pressed at its end with one element through its thickness, up to
7 times for a thin block with ν near 0.5. The run says so with `W-P1-LOCKING` at `mesh.element_size`, judged from the stress of each
body at the step with the largest one ([estimate and limits](../galerkin/stress_recovery.md#in-documents)). There is no second-order
element here: use a smaller `element_size`, at least 8 elements through a wall that bends. In 139 random beams and thin blocks it
reported all 48 whose force was more than 10 % off and 57 of the 60 more than 5 % off. It also reported 4 of the 60 right within 2 %:
their bending was 10 to 19 % too stiff, but the cylinder's lowest point lay between two nodes, and the two errors cancelled.

On the Hertz example, large sliding differs from small sliding by 4.1 × 10⁻³ of the displacement (a/R = 0.02); with
the problem scaled down by 10 and 100 (R → R/σ, the depth × σ) the difference falls to 4.1 × 10⁻⁴ and 4.1 × 10⁻⁵,
with the same active set.

**Large sliding** evaluates the pairing in the current configuration by a fixed-point iteration (the summary's
`geometry_iterations` and `geometry_change` per step). Use it when surfaces slide by more than a master edge.

**Friction.** A `friction_coefficient` on the physics entry or on any pair makes the run frictional; a pair without
one takes the entry's, or 0 when the entry gives none. Each row is one load step; slip is measured from the previous
step's converged state, so the result depends on the path. `multipliers: "dual"` selects the engine's dual multiplier
space.

The sliding example presses a cylinder of R = 100 mm 0.01 mm into the block and translates it by 2 mm (2a) in 19
rows. After the press every contact node slips, |λ_T| = μλ_N at every node in its own frame (deviation 0 to
round-off), and Q/P − μ is −5.3 × 10⁻⁴. At `element_size` a/8 the pressure centroid's offset from the axis is
−0.052a to −0.055a against the exact −(8/3)γa = −0.0726a, about 25 to 28 % short: P1 triangles at a/8 resolve the
shift only partly, and the a/R part of the current-configuration geometry (about −0.92·(a/R)·a) adds to it. The run
takes about 70 s at one thread.

## Results

`mechanics.contact2d-result-v1`, layout `contact2d-p1-regions-v1` (one solve); `mechanics.contact2d-path-result-v1`,
layout `contact2d-path-p1-regions-v1` (a load path, K steps).

| Array | Shape | Unit | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | path formats only |
| `node_coordinates`, `triangles`, `triangle_regions` | (N, 2), (T, 3), (T,) | m | the document mesh |
| `displacement` | (N, 2) or (K, N, 2) | m | at every step on a path (time axis `load_factor`) |
| `strain`, `stress`, `von_mises_stress` | (T, 3), (T, 3), (T,) | 1, Pa | per triangle, at the last step |
| `applied_force_per_depth` | (N, 2) | N/m | at the last step |
| `reaction_force_per_depth`, `contact_force_per_depth` | (N, 2) or (K, N, 2) | N/m | per node |
| `contact_node_ids`, `contact_pair_index` | (M,) | | every slave node of every pair, pair after pair |
| `contact_paired` | (M,) or (K, M) | | 1 when the node has a master at that step |
| `contact_state` | (M,) or (K, M) | | 0 open, 1 active (frictionless); 0 open, 1 stick, 2 slip (friction) |
| `contact_pressure`, `gap` | (M,) or (K, M) | Pa, m | the nodal multipliers λ_j (compressive positive) and the weighted gap; 0 where unpaired |
| `tangential_traction`, `slip_increment`, `slip` | (K, M) | Pa, m, m | friction only: λ_T along each slave edge's tangent, the step's slip and its sum |
| `prescribed_node_ids`, `prescribed_components` | (D,) | | the held degrees of freedom |

The summary adds `bodies` (the regions of each body), `route`, `sliding`, `balance` (applied, reaction and the force
imbalance per depth), the maximum displacement, `complementarity_residual`, `warnings`, and per pair the slave and
master, their bodies, the rigid polyline's node count, the friction coefficient and
`maximum_tangential_motion_over_master_edge` (small sliding). `steps` holds per step the load factor and the
translations, with large sliding `geometry_iterations` and `geometry_change`, and per pair `force_per_depth` (the
contact force the slave receives, N/m), `contact_width`, `maximum_contact_pressure`, `active_nodes`,
`unpaired_slave_nodes` and, with friction, `stick_nodes` and `slip_nodes`. With a geometry `depth`, the per-pair
`force` and the balance's `applied_force`, `reaction_force` and `force_imbalance` (N) are the per-depth values times
the depth. The results are saved as `summary.json`, `fields.npz`, `model.json` and `log.txt`.

The Hertz example: 8,353 nodes, 16,384 triangles, 15 active nodes, contact force 16,375 N/m, about 2 s at one
thread.

## Validation

[Published problems as documents](published_problems.md) compares this page's documents with published values.

Criteria were registered before the implementation (2026-12-22). Tests: `tests/simcase/test_mechanics_contact2d.py`
(59 tests, about 4.5 minutes at one thread; L5 is marked slow).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | each of the four routes against the engine called directly on the inputs the kind builds | SHA-256 of every array equal | equal (4/4) |
| I1b | the Hertz example and two elastic bodies against an engine call built by the test from the geometry (node-connected bodies, edges selected by coordinates, the materials table) | ≤ 1e-12 | Hertz: displacement 1.4e-15, pressure 3.0e-14; two bodies: 4.3e-16 (not bit-identical: the test orders its edges by itself) |
| I2 | the Hertz example in mm and in m | ≤ 1e-10 relative | 0 (the same mesh, identical fields) |
| L1 | a one-row load path against none (frictional, large, large frictional) | bit-identical | identical |
| L2 | `translation` = `displacement` × `load_factor` against `displacement` | bit-identical | identical |
| L3 | `load_factors` against `load_path.load_factor` | bit-identical | identical |
| L4 | friction coefficient 0 against the frictionless route | ≤ 1e-10 (small), 1e-9 (large) | small: 1.5e-15 (displacement), 4.8e-14 (pressure); large: 1.2e-15, 3.2e-14; same active set |
| L5 | large against small sliding on the Hertz example scaled by σ = 1, 0.1, 0.01: the same active set; the difference falls ≥ 5× per decade | as stated | 15 active nodes at every scale; displacement 4.1e-3, 4.1e-4, 4.1e-5 (10.0× per decade); pressure 1.1e-2, 1.2e-3, 1.2e-4 |
| X1 | Hertz line contact: the active-node span within 3h of 2a(P), a(P) = √(4RP/(πE*)); the peak pressure within 5 % of √(PE*/(πR)) | 3h; 5 % | span 2a(P) − 1.58h; peak +2.2 % |
| X2 (i) | sliding cylinder, every translated row: every contact node slips; \|λ_T\| = μλ_N in each node's frame | ≤ 1e-9 of max λ_N | 19/19 rows all slip; 0.0 |
| X2 (ii) | the pressure centroid's offset negative and within 50 % of −(8/3)γa | [−0.109a, −0.036a] | −0.0522a … −0.0546a |
| X2 (iii) | the active-node span within 3h of 2a(P) on the sliding line a(P) = √(4RP/(πE*(1 − 4γ²))) | 3h | 2a(P) − 1.57h … − 2.57h |
| X2 reg. | Q/P − μ and the centroid's excess beyond −(8/3)γa (regression, measured with this engine; pins set post hoc from this implementation's first run) | within 10 % of −5.26e-4 and 0.0193a | mean −5.26e-4, 0.0193a |
| X3 | two elastic bodies, friction 0.3, load factors [0.25, 0.5, 1, 0.5], against `solve_frictional_contact_2d` on steps built by the test | bit-identical | identical |
| C | the warning on both sides of the limit | ratio ≤ 1: none; > 1: `W-CONTACT-LARGE-SLIDING` | Hertz as written 0.088, none; cylinder moved 0.5 and 2 spacings: 0.59 none, 2.09 warning; elastic master moved 0.5 and 2 edges: 0.50 none, 2.00 warning |
| D | a cylinder placed beyond the block's corner so that the corner meets the arc h/20 short of its end: refused; 3a short: runs; an elastic master 6 mm long against a 10 mm slave | refused / runs; unpaired count | refused at h/20 (`E-DOMAIN`); runs at 3a (1 active node) and at a; 12 unpaired slave nodes, as counted by the test |

**D as registered is not met as worded.** The registered test row, "a cylinder translated so that its contact
runs off the arc is refused", cannot be built: small sliding ignores a tangential translation, and large sliding moves
the arc with the cylinder, so translating it never brings the contact to the arc's end; at this depth the contact is
also less than one element wide, so a cylinder placed past the block's corner still runs at R·sin 60° − a. The test
places the cylinder instead (post hoc): refused when the corner meets the arc h/20 short of its end, runs at 3a and
at a. The refusal itself is met; the registered way of reaching it is not.

| E | the coarse Hertz block with depth 2 mm against none | fields bit-identical; totals = per depth × 0.002 exactly | met |
| R | every refused key and contract rule, with message and code; mesh-level refusals; an engine `ValueError` (two pairs on one surface) and `ContactConvergenceError` keep the engine's reason | as stated | met |
| S | save and read back; `simcase run`, `validate`, `explain` (pinned rows: 23 and 44) and `fix` on both examples | bit-identical | met |

X1 and X2 were frozen from a probe on a structured mesh; the examples use the region mesher, whose meshes differ
(8,353 against 4,257 nodes); the measured values lie in the probe's ranges.

## Limitations

The engine's limits, as a document meets them:

| Engine item ([galerkin contact2d](../galerkin/contact2d.md)) | When a document meets it | Where it is shown |
|---|---|---|
| Large sliding: a traction error up to the difference of the two surfaces' tangential strains (3.1e-4 for the engine's two-material patch) | an elastic master and slave of different materials under large sliding | here; not computed per run |
| Current-configuration geometry: a force offset of about 0.175·a/R (frictionless); with friction Q/P − μ ≈ −0.077·a/R and a centroid excess of about −0.92·(a/R)·a | curved contacts under large sliding | here and the sliding example; the summary's per-step contact force gives Q/P directly |
| Forces on fixed axes are not exactly μ times each other on tilted contacts (2.1e-6 on a dragged block) | large-sliding friction with a lifted or curved contact edge | here; the summary reports the force vector, not a ratio |
| The first step's slip is measured from the reference configuration | large-sliding friction whose first row closes a gap while translating | [Run and the load path](#run-and-the-load-path), with the remedy |
| On the Coulomb bound with zero slip a node keeps its state (TIE_TOLERANCE 1e-10) | a slide followed by a hold at the same load | here |
| Small strain, no large rotations | any large-sliding document | here; no check |
| The large-sliding pressure order levels off at a/32 meshes | very fine meshes of curved large-sliding contacts | here |

- Small sliding: the pairing is made once, so a tangential translation does not move the contact; the warning above
  says when the motion exceeds a master edge.
- No self contact, no axisymmetry, P1 only, no dynamics, no 3D (`mechanics.contact3d`). A body held only through
  contact is refused.
- A rigid cylinder needs a straight slave boundary; it covers ±60° about the slave's normal. A contact beyond that, or
  beyond a rigid line's end, is refused.
- Hertz's half plane is not a document (a finite block with a held bottom): the force at a given depth depends on the
  block in 2D, so the checks use the relation of force and half-width, a(P), for the measured force.
- At `element_size` a/8 the sliding example's pressure centroid is about 25 to 28 % short of the exact −(8/3)γa.
- **No stored values of an independent tool.** This layer adds no numerics: I1 ties a document run to the engine,
  whose page lists its own checks.
