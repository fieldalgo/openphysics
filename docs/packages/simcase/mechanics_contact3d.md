# Contact of 3D bodies, frictionless or with Coulomb friction (`mechanics.contact3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_contact3d.md)

[Documentation home](../../README.md)

`mechanics.contact3d` solves small-strain contact without friction between the separate bodies of one `3d`
component, or between a body and a rigid plane or sphere. The solve is
[`galerkin.contact3d.solve_frictionless_contact_3d`](../galerkin/contact3d.md): linear tetrahedra, mortar
segment-to-segment coupling and an active set. With a `friction_coefficient` the solve is
[`solve_frictional_contact_3d`](../galerkin/contact3d.md#coulomb-friction) along a load path
([Coulomb friction](#coulomb-friction)). With `sliding: "large"` the surfaces are paired in the current
configuration at every row of a load path, with or without friction ([Large sliding](#large-sliding)). It is the kind `mechanics_nonlinear3d`, beside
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
| `physics.<name>.load_factors` | with friction or large sliding: the load path, 1 to 200 finite factors; absent: `[1]` |
| `physics.<name>.sliding` | `"small"` (default: the surfaces are paired once, in the reference configuration) or `"large"` ([Large sliding](#large-sliding)) |
| `physics.<name>.load_path` | with friction or large sliding: the table of rows, `load_factor` and `translation.<pair>` ([Large sliding](#large-sliding)); not with `load_factors` |
| `mesh.element_size` | required |

Each pair gives exactly one of `master`, `rigid_plane` and `rigid_sphere` (none: `E-KEY-MISSING`; two:
`E-CONTRACT`). A rigid surface's `displacement` is a translation (absent: it stays). Refused by name:
`element_order` (linear tetrahedra only), `load_steps` (give `load_factors` with friction), `load_factors` or
`load_path` on a frictionless small-sliding run (it is one solve), `yield_stress`, E and ν on the physics entry, `force`,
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

## Large sliding

```json
"physics": {"slide": {"type": "mechanics.contact3d",
  "sliding": "large",
  "friction_coefficient": 0.3,
  "prescribed_displacement": {"z1": {"x": "6 mm", "y": "0 mm", "z": "0 mm"}},
  "contact": {"base": {"slave": "z0", "rigid_plane": {"point": ["0 mm", "0 mm", "0 mm"], "normal": [0, 0, 1]}}},
  "load_path": {
    "load_factor": {"values": [0, 0.25, 0.5, 0.75, 1]},
    "translation": {"base": [["0 mm", "0 mm", "0.003 mm"], ["0 mm", "0 mm", "0.003 mm"], ["0 mm", "0 mm", "0.003 mm"],
                             ["0 mm", "0 mm", "0.003 mm"], ["0 mm", "0 mm", "0.003 mm"]]}}}}
```

This is `examples/simcase/sliding_block_on_plane.json`: a 6 × 5 × 3 mm block whose top is carried one length along
x while a rigid plane under it, raised 3 µm in every row, presses it. `sliding: "large"` routes the document to
[`solve_large_sliding_contact_3d`](../galerkin/contact3d.md#large-sliding) or, with a friction coefficient, to
`solve_large_sliding_frictional_contact_3d`: pairing, normals, gaps and mortar integrals are evaluated in the current
configuration and the rows are solved by semismooth Newton. The strain stays small. The edge of the block is sharp, so its largest contact
pressure has no limit: 3.0, 4.0 and 5.4 MPa on elements of 1, 0.67 and 0.5 mm. Read the force, or the pressure under the middle.

| `sliding` | friction | solve |
|---|---|---|
| `"small"` (default) | none | `solve_frictionless_contact_3d`, one solve (unchanged) |
| `"small"` | `friction_coefficient` | `solve_frictional_contact_3d` along the rows (unchanged) |
| `"large"` | none | `solve_large_sliding_contact_3d` along the rows |
| `"large"` | `friction_coefficient` | `solve_large_sliding_frictional_contact_3d` along the rows |

**The rows.** `load_path` is a table, as in [`mechanics.contact2d`](mechanics_contact2d.md): `load_factor` scales every
traction, gauge pressure, body force and prescribed displacement of a row, and a rigid surface's own `displacement`;
`translation.<pair>` gives a rigid surface's absolute translation (x, y, z) in each row, not scaled. A table without
`load_factor` has factor 1 in every row; `load_factors` is the shorthand of a table with only `load_factor`; neither
gives one row of factor 1. Every column has one value per row (1 to 200 rows). A translation table is also taken by a
frictional small-sliding run, whose result format is unchanged. Refused by name: a translation of a pair whose master
is a body (move a body by its `prescribed_displacement`) or of an unknown pair, a translation beside the same
surface's own `displacement`, a column other than `load_factor` and `translation`, and a load path on a frictionless
small-sliding run.

**Rigid surfaces over the path.** For `sliding: "large"` the rigid plane and the grid of a sphere's cap cover the
slave's reach over the whole path: its nodes, each row's nodes moved by the row's factor times each extreme of the
slave body's prescribed displacements and back by the surface's motion in the row (the table's translation, else the
row's factor times the surface's own `displacement`), all grown by two element sizes along ±x,
±y and ±z. The plane is then the square of [Bodies and surfaces](#bodies-and-surfaces) over those points, and the cap
the grid over their rectangle; small sliding keeps the facets over the slave alone. A rigid plane whose normal points
away from the slave's faces (none of them faces it) is refused with `E-CONTRACT` at
`contact.<pair>.rigid_plane.normal`. A document run and the direct engine call with the same facets give
byte-identical results.

**Diagnostics.** The engine checks each pair after the path ([its limits](../galerkin/contact3d.md#limits-of-large-sliding)): a pair
that carries no force at any row while a master lies inside the slave is refused (`E-DOMAIN` at
`physics.<name>.contact.<pair>`); otherwise a master inside the slave where no slave node is in contact gives
**`W-CONTACT-MISSED`** and patches one slave node wide carrying more than half the force **`W-CONTACT-COARSE`**, at the
pair, naming the rows. A body that turns as a whole by more than 0.005 rad or whose elements turn by more than 0.03 rad
(the 95th percentile by volume) gives **`W-CONTACT-ROTATION`** at `physics.<name>.contact`: the solvers are linear in
the strain, so its stress and contact forces are not reliable (on the engine's page, a rolled wheel's normal force is
31 % high at 0.1 rad and a clamped strip bent by one thickness about 40 % low). `simcase run --strict` exits 3 on each
unless `physics.<name>.accept` names the code with a reason.

**Per-row prescribed displacements.** `load_path.prescribed_displacement.<key>` gives, per row, the absolute
displacement of each component the key holds (one length per held component, in x, y, z order), as `translation`
does for a rigid surface. The key must be in `prescribed_displacement`, which names the components it holds; their
values there must be 0, since the column replaces them (a non-zero one is refused: "the column … replaces this value:
write 0"). It needs `sliding: "large"`: small sliding pairs the surfaces once, in the reference, however far the rows
move a body. A node one component of which a column holds and another key or a support holds too is refused where
their values differ at a row, naming the row and both keys. A rigid surface's reach over the path takes the column's
values as they are. What a row's factor scales:

| Scaled by the row's `load_factor` | Not scaled (absolute per row) |
|---|---|
| tractions, gauge pressure, body force, the document's `prescribed_displacement`, a rigid surface's own `displacement` | `load_path.translation.<pair>`, `load_path.prescribed_displacement.<key>` |

**Two elastic bodies.** A pair whose master is a body slides large too: both surfaces are paired in the current
configuration. Press, then slide, by the column on the moving body's held face. The bodies may not start touching:
the mesher refuses two boxes that share a face (an inner face) and one 0.01 mm apart (a thin gap); give a gap of at
least a tenth of the element size (0.2 mm works at 0.6 to 2.5 mm) and let the first rows close it. Where a body
slides over the other's edge, its face bends over the corner and the contact pressure along the bent normal gives a
tangential force without friction: 0.5 % of the normal force for two 10 mm blocks slid 6 mm past an edge, about
1.5 × 10⁻⁴ and falling with the element size when no edge is crossed; the two bodies' forces and moments balance to
round-off. Make the softer body the slave: with the stiffer one as slave a 200 : 1 pair (μ 0.3, the four rows of T1 over a wider lower block)
took 17, 11, 8 and 6 iterations and raised `W-CONTACT-COARSE`, against 9, 8, 4 and 3 the other way round (21, 22, 8, 9
and 13, 9, 5, 5 before the engine's constant per pair, below). The cost
bound counts the faces of both sides of a body pair (below).

**A row that does not settle.** galerkin's `ContactConvergenceError` (a row's Newton iteration does not settle within
50 iterations, and its retry on a fixed clip topology fails too) at the first row is `E-DOMAIN` at
`physics.<name>.contact`: no row settled. At a later row k the engine hands back the rows it had solved, with its
checks run on them, and the run ends with **`E-PATH-STOPPED`** at `physics.<name>.contact`: "the path stopped at row k
(load factor s) …; the converged rows 0 to k − 1 are kept with this error". The error carries them as `partial`: the
same as those rows of the path solved without the failure, bit for bit (not the document cut to k rows, whose rigid
surfaces would be sized from the shorter path), with `complete: false` and `stopped: {"row", "rows"}` in its summary
and the surface-edge check run on them. `simcase run` writes the partial files; Studio ends the run as stopped with
those rows. Add rows (a shorter step per row) or refine the mesh. Two bodies of very different stiffness settled badly before 2026-12-24: with a lower block 1e4 times stiffer than the upper the first row did not settle at all (see T3b below). The engine now takes its complementarity constant per pair, from the pair's softer body, and blocks 1e6 times apart settle; a stiff body with a soft layer on its contact face still may not (the constant follows each body's largest modulus): model the layer as its own body.

**Result.** `mechanics.contact3d-path-result-v1`, layout `contact3d-path-p1-node-tet-regions-v1`; with friction
`mechanics.contact3d-path-friction-result-v1`, layout `contact3d-path-friction-p1-node-tet-regions-v1`. Every row gives
every field (time axis `load_factor`; K rows, N nodes, T tetrahedra, P pairs, M slave nodes of every pair, pair after
pair):

| Array | Shape | Unit | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | the rows' factors |
| `translation` | (K, P, 3) | m | each pair's translation in each row (0 for a pair the table does not move) |
| `displacement`, `applied_force`, `reaction_force`, `contact_force` | (K, N, 3) | m, N | |
| `strain`, `stress` | (K, T, 3, 3) | 1, Pa | |
| `von_mises_stress` | (K, T) | Pa | |
| `contact_node_ids`, `contact_pair_index` | (M,) | | every slave node of every pair, and its pair |
| `contact_paired` | (K, M) | | 1 when the row pairs the node with the master (its weight is above the engine's floor) |
| `contact_active` | (K, M) | | 1 when the node is in contact |
| `contact_pressure`, `gap` | (K, M) | Pa, m | 0 where the row pairs none |
| `contact_state` | (K, M) | | with friction: 0 open, 1 stick, 2 slip |
| `contact_normal`, `tangential_traction`, `slip_increment`, `slip` | (K, M, 3) | 1, Pa, m, m | with friction: the current nodal normal, the tangential multiplier, the objective slip of the row and the slip summed over the path |

The summary adds `sliding`, `load_factors`, per pair at the last row the force, area, largest pressure and node counts
(with friction the stick and slip counts, the stick area and the largest tangential traction), and `steps`: per row
the factor, the Newton iterations, the complementarity residual, `stopped_at_floor` and `fixed_topology` (whether the
row stopped at the residual's round-off floor, and whether it was solved again on a fixed clip topology), and per pair
the rigid translation, the force, the area and the node counts.

The example: 296 nodes, 1,026 tetrahedra, 74 slave nodes; 9, 4, 2, 1 and 1 Newton iterations; after the press every
slid row carries (−9.9153, 0, 33.0512) N, |Q/N| = 0.3, 65 nodes slipping and the trailing 9 open; about 5 s at one
thread, no warning.

### A slave beside its rigid surface

After the solve, for every pair with a rigid master and every row (the one
solve of a frictionless small-sliding run), a slave node is *beside* the surface when its current position, less the
surface's motion in that row, lies outside the footprint of the surface's facets and on or behind the surface's
continuation: its signed distance to the whole plane or sphere is at most 10⁻⁹ of the component's extent, or the row
has it in contact (the solve leaves a node in contact about 10⁻¹⁰ m from the surface, so distance alone would decide
by round-off). The footprint of a plane is its square grown by 10⁻⁹ of its side; that of a sphere the cap's kept
triangles projected onto the plane normal to the sphere's axis, with barycentric coordinates down to −10⁻⁹, so no
point falls out along an edge two cells share. Any such node gives **`W-CONTACT-SURFACE-EDGE`** at
`physics.<name>.contact.<pair>`, naming the rows and, per row, how many slave nodes are beside the surface. With large
sliding the force there is missing (the surface's edge is not a real edge) and the whole pair's force is not reliable
in those rows. With small sliding the surfaces are paired in the reference, so the result is that of a surface
without an edge; a silent check does not make a long motion right there, since the result stays that of the
reference pairing. The square is convex, so a slave face partly outside it always has a node outside; the cap's
cells are not, and a face can straddle a notch of them with all its nodes inside. A master body is not checked (its
edge is real). `simcase run --strict` exits 3 on it unless `accept` names it with a reason.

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

Large sliding: criteria registered before its implementation (2026-12-24, with two amendments: the reach of the
rigid surfaces, the result formats and the cost bound). Tests: `tests/simcase/test_mechanics_contact3d_large_sliding.py`
(18 tests, about 94 s at one thread, 39 s without the two listed as slow) and K7 in
`tests/simcase/test_studio_friction_model3d.py`.

| | Check | Criterion | Measured |
|---|---|---|---|
| K1 | the existing small-sliding documents (the example, the plane, two bodies closed and open, the friction example, the stick, slip and pair-coefficient blocks, friction 0, a missed load factor) against the code before the key | SHA-256 of every array and of the summary, and the diagnostics, equal | 10/10 equal |
| K2 | a block pressed along factors 0.25 to 1 while the plane is translated by three widths, frictionless and with μ 0.3, against the engine called by the test with its own bodies and the extended plane written in the test | SHA-256 of every array of every row equal | equal, both |
| K3 | four rows of factor 1 whose plane motion slides the sheared block (6 × 5 × 3 mm, μ 0.3, top at 1.2 D_t*) in full slip, with the side tractions of the uniform state: displacement, stress, pressure, tangential traction, slip increment and slip against the closed form; \|Q/N − μ\| | ≤ 1e-9 | 2.2e-12 (pressure), 1.7e-16 |
| K4 | three `load_path` rows give three steps, `load_factors` of two give two; a translation table of another length is refused by name | count; code and path | met |
| K5 | a strip 1 × 0.1 × 0.05 m clamped at both ends, pressed by a sphere (R 0.3 m) by one thickness: `W-CONTACT-ROTATION`; a sphere no row finds is refused at its pair (`E-DOMAIN`); a sphere one row presses and the next lifts to a shallow touch: `W-CONTACT-MISSED` at its pair, naming row 1; `--strict` exits 3 on each and 0 with `accept` | code, path, exit | met (the strip's 95th-percentile element rotation warns; checked first on the engine) |
| K6 | refusals by name: a translation on a body master or an unknown pair, an unknown column, a frictionless small-sliding load path, a translation beside the surface's displacement, a plane facing away | code and path | met |
| K7 | Studio: the example, and the same without friction, run through the route; every row's force and translation in the values; rows 1 and 5 drawn as the result's; the page's step table has the force and translation columns | equal | met |
| K8 | at most 60 s added to the default pytest | ≤ 60 s | about 51 s (the strip, the dragged sphere and K7 with friction in `tools/shards/added/simcase-contact3d-large-sliding.json`) |
| K9 | a block carried three widths over a plane that presses it by 3 µm: the same normal force in every row; a sphere (R 10 mm) dragged 5 mm across a held block against the engine with a cap written in the test over the whole path, and no active node within a grid spacing of the edge of the kind's cap | ≤ 1e-9; SHA-256 equal | 3.4e-14; equal, none |
| K9b | post hoc (code review): a plane carried 18 mm under a held block, written as the table's translation and as its own `displacement` along factors 0.2 to 1 | the same force in every row, ≤ 1e-9; every node paired | met; it fails without the fix (the own displacement was left out of the reach, and the contact was lost at the fourth row without a diagnostic) |
| K10 | injected faults: the translation scaled by the factor; the rows shifted by one; the plane not extended; the names of two pairs' warnings swapped | each fails a test | 3, 6, 3 and 1 tests fail |
| — | the cost bound: one row past the work bound is refused before the solve; the size bound's words | code and path | met |

The warning `W-CONTACT-SURFACE-EDGE`: criteria registered before its implementation (2026-12-24), tests in
`tests/simcase/test_mechanics_contact3d_surface_edge.py` (8 tests, about 9 s). Two changes after its first run, both
post hoc: a node the row has in contact counts as on the continuation (the registered distance test, below −10⁻⁹ of the
extent, flagged nodes in contact by the sign of round-off: 32 of the 74 at the last row of E1a where all 74 touch); and
the registered sphere case, a sphere dragged with the reach fault, cannot warn (the cap moves with the sphere and the
contact stays over its cells), so the sphere branch is checked on its geometry. No document has yet made the
warning fire on a sphere; its sphere branch is checked on geometry alone.

| | Check | Criterion | Measured |
|---|---|---|---|
| E1a | the block (μ 0.3) on a plane carried by its own displacement (−18 mm, 0, 3 µm) along factors 0.2 to 1, small sliding | the warning at the rows, with the counts, a count in the test gives | rows 1–4, 31, 65, 65, 65 of 74 (the last row's 9 others lifted); the force stays 6.61 … 33.05 N |
| E1b | the same with large sliding and the reach fault fixed in the code review put back | the rows whose force falls short, not the others | rows 2, 3, 4 (33, 74, 74 nodes beside; 24, 74, 74 unpaired: 9 beside nodes still paired by partly covered faces); silent with the reach as it is |
| E1c | a plane tilted 0.002 rad | warns | rows 1–4 |
| E1e | the plane carried off lowered by 10 µm | silent | silent |
| — | the sphere branch: inside the ball beyond the cells, on an edge two cells share, outside the ball, active just in front | beside, not, not, beside | met |
| E2 | without the check | no diagnostic | none |
| E3 | false alarms over 21 documents: the test documents of the two modules, both examples, the K documents and the review's two paths | none | none |
| E4 | every array and every other diagnostic of those 21 against the code before | equal | 21/21 |
| E5 | the check's time | ≤ 2 % of the solve | at most 0.23 % |

Two elastic bodies, the column and the stop: criteria registered before their implementation (2026-12-24, the
review's changes folded in before any judging run). Tests: `tests/simcase/test_mechanics_contact3d_two_body.py`.

| | Check | Criterion | Measured |
|---|---|---|---|
| T1 | two blocks 0.5 mm apart pressed then slid 4 mm by the column, frictionless and μ 0.3, against the engine called by the test with its own bodies and steps | SHA-256 of every array of every row equal | equal, both |
| T2 | two blocks in series (200 and 100 GPa) carried together 30 mm by the column while pressed 0.1 mm past the gap: σ_zz = −(d − g₀)/(H₁/M₁ + H₂/M₂), the force and the pressure in every row | ≤ 1e-9 | 3e-14 (the coinciding mesh lines expected to be a problem gave none) |
| T3 | a block slid 6 mm in full slip (μ 0.3) over a 30 × 30 mm block: at every active node \|λ_t\| = μλ_n; the bodies' forces and their moments about the origin balance | ≤ 1e-9 | met |
| T3b | a lower block 1e3, 1e4 and 1e5 times stiffer against the same upper body on a rigid plane by the engine's route: the difference falls 8 to 12 times per step, the last at most 1e-4 | as stated | **registered, not met**: the engine does not settle the first row at 1e4 and 1e5 (nor at 1e3 when the first row presses 2 µm), and 1e3 gives 6.3e-4 (μ 0.3: 6.5e-4). Post hoc, at 10, 100 and 1000 the difference falls 9.4 and 9.9 times (5.8e-2, 6.2e-3, 6.3e-4; with friction 6.1e-2, 6.5e-3, 6.5e-4), which a test asserts (8 to 12 times, the last below 1e-3) |
| T4 | the T3 path with both bodies carried a further 30 mm | forces ≤ 1e-9; displacements less the translation ≤ 1e-9 of the largest elastic displacement | met |
| T4b | the block carried 18 mm by the column over a rigid plane (6 mm under a sphere) against the surface moved by its translation | the same normal force in every row, ≤ 1e-9; no `W-CONTACT-SURFACE-EDGE` | met, both |
| T5 | the column's refusals (a non-zero document value, an unknown key, rows, components, small sliding, a node held by two names that differ at a row); factors 0.5 and 1 against 1 | code, path and words; bit-identical | met |
| T6 | an engine failure injected at row 2: `E-PATH-STOPPED` with rows 0 and 1 kept, bit-identical to those rows of the path solved without it; `simcase run` writes them; Studio ends the run as stopped; a warning of the kept rows stays; a failure at row 0 is `E-DOMAIN` | as stated | met; post hoc, the comparison is with the full path's rows, since the document cut to k rows sizes its rigid surfaces from the shorter path |
| T7 | the body-pair cost term at its boundary | one row past it refused | met; the term counts both sides' faces (a coarse slave on a four times finer master took 1.83 s per iteration where the slave faces alone gave 1.49 s) |

The stop that the survey found (two blocks, h 1.25 mm, μ 0.3, row 4) is kept as a record with the engine's iteration
record in `tests/simcase/contact3d_two_body_stop_record.json`; its convergence is the engine's.

T3b's cause, measured post hoc: the engine scales its complementarity function by a constant c taken from the
stiffest body's Young's modulus, so c grows with the stiffness ratio and the line search cycles (at 1e4 the merit stays
near 5.0 for 50 iterations). With c taken from the softer body in a measurement script, the first row at 1e4 and 1e5
settles in 4 full Newton steps; galerkin's small-sliding frictional solver fails the same way above 1e3 and settles
the same way. The next step is that engine change in galerkin, with its criteria registered on new cases before it is
judged; T3b's record above stays as it is.

After that change (galerkin, the complementarity constant per contact pair), T3b as registered is met: the
differences are 6.3e-4, 6.3e-5 and 6.3e-6 (falls 9.99 and 10.00), with friction 6.5e-4, 6.6e-5 and 6.6e-6 (9.99 and
10.00), in 4 to 10 iterations at the first row. A test asserts it (`tests/simcase/test_mechanics_contact3d_pair_scale.py`).

The cost bound (registered in the second amendment): a large-sliding run is refused with `E-MESH-COUNT` before the
solve when the masters have more than 100,000 facets (rigid facets and the faces of a master body; measured up to 37,472), when rows × displacement unknowns exceeds 2,500,000, or when rows × (U^1.5 / 10⁶ + facets / 10⁴ + the faces of both sides of every body pair / 240) exceeds 250; the refusal names the limit and the rows that would pass. The body-pair term is from two blocks: 5.9 to 8.4 ms per slave face and Newton iteration beyond the U^1.5 term with equal meshes; a coarse slave on a four times finer master took 1.83 s per iteration at 9,117 unknowns.
The second is about the seconds of one Newton iteration of every row at one thread: measured, an iteration took
about 1.25 × 10⁻⁶ U^1.5 s on a plane (8.6 s at 36,000 unknowns) and about 10⁻⁴ s more per facet of a sphere's cap,
1.6 times that with friction, and rows took 3 to 5 iterations; peak memory followed U (1.5 GB at 42,000) and the
saved result was about 166 bytes per unknown and row. It is an estimate: a row that needs up to 50 iterations, or
the retry on a fixed topology, can take ten times as long, and below about 5,000 unknowns an iteration takes longer than the estimate (0.25 s measured at 2,175, 0.13 s estimated). The search between two elastic bodies is not in the estimate beyond their faces. Within 200 rows the size bound is crossed only where the
work bound is too.

Recorded, not a criterion (a separate study run at the three sizes, one thread): the total force at δ = 0.02 mm against the half-space
Hertz force (4/3) E* R^(1/2) δ^(3/2) = 29.30 N was 37.91, 36.57 and 35.91 N at h = a/2, a/3, a/4 (1.29, 1.25 and
1.23 times), above the registered expectation of a few to about 15 %. The block is 4a deep with a held bottom, and
linear tetrahedra are stiff at these sizes; the ratio falls with h. The peak multiplier was 1.85, 1.68 and 1.52
times Hertz's p₀ for the measured force: as the engine page reports, the peak converges slowly from above. The three
sizes took 1.8, 4.3 and 28.6 s and at most 780 MiB. H1 has little power at h = a/2, where 2h is as large as a.

## Limitations

- The engine's limits apply ([contact](../galerkin/contact3d.md#limits)): small strain, small sliding unless
  `sliding: "large"` (the pairing is made once in the reference configuration), no self contact, P1 only, a body
  must be held without contact, the peak pressure converges slowly.
- With large sliding, the engine's limits of large sliding also apply
  ([large sliding](../galerkin/contact3d.md#limits-of-large-sliding)): the strain stays small, so a body that turns or
  bends far is not modelled (`W-CONTACT-ROTATION` says when); the Newton iteration is not globally convergent, and a
  row that does not settle ends the run without the rows before it. Rigid surfaces only translate (no rotation), and
  their extent is fixed before the solve from the path, not from the solved motion: a body that the contact itself
  carries further than its prescribed displacements and the translations can leave the surface:
  `W-CONTACT-SURFACE-EDGE` says so ([A slave beside its rigid surface](#a-slave-beside-its-rigid-surface)).
  agreement with the engine; curved contact under large frictional sliding is checked only in the engine.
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
