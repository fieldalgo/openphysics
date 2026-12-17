# CAD document version 15: studies on different meshes and field transfer

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v15.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 14](cad_document_v14.md) · [Version 13](cad_document_v13.md) · [Version 12](cad_document_v12.md)

**Status: planned contract (second draft for review, with the user's answers to Q1 to Q5).** This page is the
contract for stage 7d of Studio CAD, first part: studies that use different meshes, and the transfer of
fields between those meshes. Partial recompute of large models is a separate contract (stage 7d-2,
question Q5). Studio and the CAD worker do not read or write version 15 yet, and implementation starts
after version 14 lands. The tracks of section 14 implement it, and the acceptance cases of section 13 are
registered apart from them. The questions of section 15 were the user's, answered on 2026-12-15. A
later change may amend this page. The amending change must edit this page, its
Korean counterpart and the affected tests together.

Version 15 extends [version 14](cad_document_v14.md). Where this page does not restate a rule, the
version 14 section applies unchanged, and through it versions 13 to 4. Version 15 adds:

- **a mesh per study**: a study may state its own mesh settings, `mesh` (and a `joule` study
  `electric_mesh` for its electric part, a `thermo_structural` study without `heat` `heat_mesh` for
  its heat part), so that two studies of one run, or two parts of one study,
  mesh at different sizes (section 5);
- **field transfer** between those meshes: interpolation for temperature, a conservative projection for
  heat sources (section 9);
- a rule for **target nodes outside the source mesh**, with a refusal `CAD_TRANSFER` (section 9);
- the **transfers** of a run in its record: method, meshes, totals and conservation errors, and the
  distance of nodes outside the source mesh (section 10).

Not in this version (section 15): non-matching meshes of the parts of one assembly, which need coupling
across the parts' interfaces (Q2); an exact (supermesh) conservative projection (Q3); partial recompute
(Q5); transfer of fields to a mesh of another document or run; higher-order interpolation.

**Why a new version.** A version 14 reader refuses the unknown keys `mesh`, `electric_mesh` and `heat_mesh` with
`CAD_SCHEMA`, and a run of a study with its own mesh means more than a version 14 run of the same
document. So a document with them cannot be a version 14 file. A version 15 file is refused by version 14
readers with `CAD_VERSION_NEWER`. The upgrade from version 14 changes only the version; a document
without `mesh`, `electric_mesh` or `heat_mesh` means what it meant before and gives the same records (section 10).

## 1. Document

The document shape of version 14, part document or assembly, with `version` 15. A study may carry
`mesh`, a `joule` study also `electric_mesh`, and a `thermo_structural` study without `heat` also
`heat_mesh` (section 5):

```json
{"id": "study7", "name": "Heater", "kind": "joule", "mesh": {"h_mm": 1},
 "electric_mesh": {"h_mm": 0.5, "curve_tolerance_mm": 0.02}}
```

```json
{"id": "study8", "name": "Bracket", "kind": "thermo_structural", "mesh": {"h_mm": 1.3},
 "heat_mesh": {"h_mm": 2}}
```

```json
{"id": "study11", "name": "Quench", "kind": "thermo_structural", "reference_kelvin": 293.15,
 "heat": "study10", "mesh": {"h_mm": 2}, "coupling": {"thermoelastic": true}}
```

## 2. Identifiers

Unchanged.

## 3. Units

Unchanged. `h_mm` and `curve_tolerance_mm` are in millimetres whatever the document unit is, as the
run's settings are (version 12 section 8).

## 4. Materials

Unchanged.

## 5. Studies

Every study kind takes an optional `mesh` object `{"h_mm"?, "curve_tolerance_mm"?}`,
the mesh settings of the study's own part: the heat of a heat study, the structure of a `structural` or
`thermo_structural` study, the electric potential of an `electric` study, the heat of a `joule` study. A
`joule` study also takes `electric_mesh`, of the same shape, for its electric part. A
`thermo_structural` study without `heat` (which solves its own steady heat, version 11 section 5) also
takes `heat_mesh`, of the same shape, for that heat part; one with `heat` does not, since the named heat
study has its own `mesh`. Each field is optional; a field left out takes the run's setting, and an empty
object is not written. The keys come after the study's other keys and before `coupling`, in the order
`mesh`, then `electric_mesh` or `heat_mesh` (a study takes at most one of the two). A sweep (version 12)
takes none of them; each point is meshed with the swept study's settings.

A part's **resolved settings** are its study's field where given, else the run's `h_mm` and
`curve_tolerance_mm`. A `thermo_structural` study's heat part is its `heat` study, meshed with that
study's resolved settings, or, without `heat`, its own steady heat, meshed with its `heat_mesh`; a
`joule` heat study's electric part is meshed with that study's `electric_mesh`.

**Refusals.** With M the path `/studies/<i>/mesh`, `/studies/<i>/electric_mesh` or
`/studies/<i>/heat_mesh`, the first fault, in this order:

1. `CAD_SCHEMA` at M: `electric_mesh` on a study that is not `joule`, `heat_mesh` on a study that is not
   `thermo_structural` or beside `heat`, a value that is not an object, an unknown key, or keys out of
   order;
2. `CAD_SCHEMA` at `M/<key>`: a value that is not a finite number;
3. `CAD_RANGE` at `M/<key>`: a value the run request refuses for the same setting (version 9 section 7
   and version 12 section 8), with the same range.

Studio and the worker give the same code and path.

**At run time.** A document fixes only the fields it states, so a run also checks each part's resolved
settings: before meshing, in a run and in the estimate route (which answers with the refusal the run
would give), each part's resolved `curve_tolerance_mm` must be at most its resolved `h_mm`, the run
request's rule. Otherwise the run is refused with `CAD_RANGE` and the run request's words, at the study
field that makes the pair wrong: `/studies/<i>/<key>/curve_tolerance_mm` when the study gives the
tolerance and the run gives `h_mm`, `/studies/<i>/<key>/h_mm` when the study gives `h_mm` and the run
gives the tolerance. `<key>` is the field the part resolves from (`mesh`, `electric_mesh` or
`heat_mesh`), and for a `thermo_structural` study with `heat` the named heat study's own index and field.
A pair taken wholly from the study is refused by the reader as above; one taken wholly from the run keeps
the run request's refusal. The first faulty part in the order electric, heat, structure is reported. The
check comes before the estimate's element limit (version 12 section 8), as the run request's own
settings are checked before it, so a faulty pair whose mesh would also be over the limit is refused with
`CAD_RANGE`, not `CAD_MESH_LIMIT`.

## 6. Conditions

Unchanged.

## 7. Editing operations and undo

- `addStudy` and `editStudy` take `mesh`, on a `joule` study `electric_mesh`, and on a
  `thermo_structural` study without `heat` `heat_mesh`, written in the order of section 5; a field equal
  to the run's setting is still written (the run's settings are not part of the document), and an empty
  object is removed. `editStudy` clears any of them with null. Changing the kind keeps `mesh` and drops
  `electric_mesh` or `heat_mesh` from a kind that does not take it; setting `heat` drops `heat_mesh`.
- A unit change leaves `mesh`, `electric_mesh` and `heat_mesh` unchanged.

## 8. Meshing

Each distinct pair of resolved settings in a run gives one mesh, keyed as version 13 section 9 says (the
key covers the geometry and the settings, not the document's version). Parts with equal resolved
settings share one mesh, as in version 14; so does every part of a study without `mesh`, `electric_mesh` or `heat_mesh`. A run with one
mesh is meshed and solved exactly as in version 14.

**Before meshing.** The estimate (version 12 section 8, version 14 section 9) is made per mesh: each mesh
has its own expected and calibrated tetrahedra and nodes, and the element limit (600 000 tetrahedra,
judged on the expected count of version 6 section 8, as in version 12) and the memory thresholds of
version 12 apply to each mesh's own parts. The `tetrahedra` the estimate reports are the calibrated count
(up to 1.85 times the expected), not the count the limit compares, so a mesh within the limit can report
more than 600 000. The estimate's `tetrahedra`, `nodes`
and `memory_mb` are those of the largest mesh, and it adds `meshes`, one entry per mesh in the order of
the parts (electric, heat, structure), `{"parts", "h_mm", "curve_tolerance_mm", "tetrahedra", "nodes"}`;
an entry whose mesh has no curve tolerance (neither its study nor the run gives one) leaves out
`curve_tolerance_mm`, as a record's `settings` does.

- **`memory_advice_mb`** (version 14 section 9) is the largest of `memory_mb`, the coupled sum and
  `145 + Σ over the meshes of (the largest over that mesh's parts of (term_p − 145))`. Here term_p is
  the larger of version 12's value for part p's kind and p's per-path term (version 12 section 15), both
  with the T and N of p's mesh. The 145 MB base is counted once, since a run is one process. Parts on one
  mesh are solved in turn on the same arrays and take the largest, as in versions 12 and 14; parts on
  different meshes add, since a run holds its meshes at once. The coupled sum is version 14's,
  `145 + 2.49 × Σ_p k_p × T_p / 1000`, with T_p the tetrahedra of p's mesh. For a `thermo_structural`
  study with `coupling.thermoelastic` it adds version 14's term per saved interval and per step (section 9,
  "Results kept per saved interval"), with T the tetrahedra of the structure's mesh.
- **`time_s`** is `Σ over the meshes of (2.2 + version 12's terms for the parts on that mesh)`. The base
  of 2.2 s is counted per mesh, since each mesh is one more replay and meshing. For a coupled study only
  the solve terms are multiplied by its iteration count (the typical count at most the study's
  `iterations`), as version 14's estimate does, and each mesh's
  2.2 s is counted once. Where version 14 times the structure with its factorization kept (section 9,
  "The structure's time when its factorization is kept"), that structure part takes the place of the
  structural term times the iteration count where it applies (3N ≤ 10 000), with T, N and F those of the
  structure's mesh; the heat part and each mesh's 2.2 s are unchanged.
- **Transfer time is not modelled.** Measured by track F on box meshes on one thread, a conservative
  transfer took 3.3 s at 139 000 → 188 000 tetrahedra and 10.7 s at 399 000 → 530 000, and an
  interpolation 0.17 s and 0.58 s. A coupled run multiplies this by its number of transfers. This is not
  below the estimate's resolution (0.1 s). For a `joule` run at those sizes it is about 4 to 5 % of the
  modelled time, inside the time model's measured error band (stage 7c section 2: structural 0.92 to
  1.15 times the estimate, steady heat 1.30 to 1.62).

An estimate with one mesh has no `meshes` and is that of version 14: each sum above then has one term.

## 9. Field transfer

### 9.1 Which fields move

When two parts of a run use different meshes, the field one part gives another moves between them:

| From → to | Field | Method | When |
|---|---|---|---|
| heat → structure | temperature (nodal) | interpolation | each output time of a `thermo_structural` run; each iterate of a coupled one |
| structure → heat | thermoelastic heat `−T₀ β tr(ε̇)` (W/m³) | conservative projection | each iterate of a coupled thermo-elastic interval (version 14 section 9) |
| electric → heat | Joule heat `σ ∇φ · ∇φ` (W/m³) | conservative projection | each solve of a `joule` study; each iterate of a coupled one |
| heat → electric | temperature (nodal) | interpolation | each iterate of a coupled `joule` study (σ(T), version 14 section 4) |

A temperature is a state the target evaluates at its nodes, so it is interpolated. A heat source is a
density whose integral over a body is the physical quantity (the Joule power, the thermoelastic heat),
so it is projected to keep that integral. A material table of the target is evaluated as in version 14,
at each target tetrahedron's mean of the transferred nodal temperatures.

### 9.2 Interpolation

Each target node is located in a source tetrahedron of the same body: the tetrahedron whose barycentric
coordinates of the node are all at least −10⁻¹². A node on a shared face or edge lies in several; it takes
the one whose smallest barycentric coordinate is largest, then the lowest index in the source mesh's
order, so the choice is deterministic (all give the same value up to roundoff). Its value is the
barycentric combination of that tetrahedron's nodal values (P1). Section 9.4 gives the rule for a node
in no source tetrahedron.

**A node on an interface between two bodies.** A bonded contact shares its nodes (version 6 section 5),
so a target node on it belongs to both bodies. It is located among the source tetrahedra of the body that
comes first in the document's body order. The temperature is continuous across a bonded contact, and the
source mesh shares nodes there too (one conforming mesh per study, section 8). On a flat contact the node
lies on source faces shared by both bodies and its value uses only those faces' nodes, so either body
gives the same value up to roundoff. On a curved contact the two meshes inscribe the surface differently,
the node can lie inside one body's source tetrahedra near it, and the two choices differ by at most the
interpolation error below. A separated contact has a copy of the node on each side (version 6 section
5), and each copy takes its own body.

**Expected accuracy.** P1 interpolation reproduces a linear field exactly, so the transferred values
equal it to roundoff. For a smooth field u, the error at a target node is that of the source mesh's P1
interpolant, at most C h_s² max|D²u| (h_s the source element size): order 2 in the nodal maximum norm as
h_s shrinks. The target mesh adds no error at its nodes.

### 9.3 Conservative projection

A source density is constant on each source tetrahedron (P1 fields give a constant gradient, so the Joule
heat `σ ∇φ · ∇φ` with σ per tetrahedron is one; the thermoelastic heat is per tetrahedron in version 14).
On each target tetrahedron the transfer integrates it with a quadrature rule of degree 2 (four points),
each point located in the source mesh as in section 9.2, and divides by the target tetrahedron's volume:
the **raw** target density. Then, body by body, it multiplies the raw density by `S_b / R_b`, with S_b the
integral of the source density over body b's source tetrahedra and R_b that of the raw density over its
target tetrahedra, so that the **rescaled** total of each body equals the source total to roundoff.

**Expected accuracy.** The quadrature samples a piecewise-constant source, which jumps across source
faces. For a smooth physical density q the jump between neighbouring source tetrahedra is J ≈ h_s ‖∇q‖
(h_s and h_t the source and target element sizes), and it is 0 where q is uniform. A target tetrahedron
cut by a source face errs by at most about J times its volume. The cut tetrahedra lie in a band of width
h_t around the source faces, whose area per unit volume is of order 1/h_s, so for h_t ≤ h_s they fill a
fraction of order h_t / h_s of the body. Hence, per refinement scheme:

| Measure | Source fixed, target refined (h_t → 0) | Both refined at a fixed ratio (h → 0) |
|---|---|---|
| L1 distance between the raw target density and the source density | ≈ J h_t / h_s = h_t ‖∇q‖: order 1 in h_t | order 1 in h |
| raw total's relative error `(R_b − S_b) / S_b` | on a body without curved faces, at most of order h_t (the L1 bound), and signed errors can cancel, so it can fall faster; on a curved body it tends to a constant geometry term instead (below) | at most of order h, likewise |
| L1 distance between the raw target density and the closed-form q | does not converge: the source's own error (its P0 and gradient errors, of order h_s) remains | order 1 in h |

**The raw total on a curved body with the source fixed.** The target's domain tends to the true body, not
to the source mesh's, so R_b tends to the integral of the source density, extended as section 9.4 extends
it, over the true body, while S_b integrates it over the source mesh. Their difference is set by the source
geometry and does not vanish as h_t → 0. With R_b and S_b as above,
`R_b − S_b = ∫_target (raw − q_s 1_source) − ∫_(source outside target) q_s`, so

`abs(R_b − S_b) / S_b ≤ L1 / S_b + G`, with `G = Σ_f q_f A_f (d_f,source + d_f,target) / S_b`,

L1 the distance between the raw target density and the source density counted as 0 outside the source
mesh, and over the body's curved faces f: A_f the face's area (the worker's face table), d_f the face's
depth bound of section 9.4 in each mesh, and q_f the largest source density among the source tetrahedra
with a vertex on f, read from the source field (a closed form, where one exists, is a cross-check only,
since the discrete density can exceed it). Both meshes lie within d_f of the face, so the volume of the source the target misses
is at most A_f (d_f,source + d_f,target). L1 decreases with h_t and G does not, so G is the part that
remains. G drops the two bands' cancellation and is an upper bound with slack. On TR3b's shell, scheme S
(electric fixed at h 2, heat 1.4, 0.7 and 0.35 mm), track E measured raw relative errors of 3.66e-3,
3.77e-3 and 4.16e-3 against bounds `L1 / S_b + G` of 0.148, 0.093 and 0.067 (G 0.052, 0.039 and 0.036,
tending to 0.035), so the errors fill 0.025, 0.040 and 0.062 of the bound. For a coaxial shell G also has the closed form
`[(d_in,source + d_in,target) / a + (d_out,source + d_out,target) / b] / ln(b/a)`, which F found within
1.2 % of the q_f form.

A uniform q has J = 0, and the raw density is exact to roundoff in both schemes. The rescale makes the
totals exact and does not change the local order. The record keeps the raw error, the honest measure of
the quadrature, besides the rescaled one, which is roundoff by construction (section 10). Each case of
section 13 names its scheme.

### 9.4 Target nodes outside the source mesh

Two meshes of one body differ near curved faces: each inscribes its faces at its own size and tolerance,
so a target node can lie outside every source tetrahedron (by at most how far each mesh's faceted boundary
lies from the body's true faces). Such a node takes the value at the nearest point of the source body's
boundary faces (the source mesh's boundary triangles of that body), when its distance to that point is
at most

`limit = depth_source + depth_target + max(1e-6 × d, 1e-6 mm)`

with d the body's bounding-box diagonal (the contact rule of version 6), and depth_source and
depth_target bounds on how far that body's faceted boundary lies from its true faces in each mesh: in a
mesh, the largest over the body's curved faces in that mesh's PLC (version 9 section 7, its `curved`
entries) of the face's bound, by its `surface` (0 for a body without curved faces):

- **`plane`, `cylinder`, `cone`:** the face's `deviation_mm`, which is their largest depth. On a cylinder
  or a cone the depth over a triangle with an edge along a ruling is largest on an edge, where the worker
  searches. Track B's dense search over the registered corpora (517 requests, 3 092 curved-face entries;
  every cylinder face sampled as `lattice`, the cones 79 `lattice` and 20 `projection`) found the largest
  depth at most 1.00000005 times `deviation_mm` on every cylinder face and at most 1 + 1e-12 times it on
  every cone face, and at most 8.3e-12 mm on a plane.
- **`sphere`:** exact. Its centre c and radius R are fitted to the face's PLC vertices by linear least
  squares (the PLC gives no surface parameters; the worker puts the vertices on the sphere, 6e-9 mm at
  most in the corpora), with r the fit's residual, the largest of `abs(dist(v, c) − R)` over the
  vertices. The bound is the largest over the face's triangles T of `R − dist(c, T) + r`, with dist(c, T)
  the distance from c to the nearest point of T: c's foot on T's plane when it falls inside T, else the
  nearest point of T's nearest edge (the closest point of a segment, in closed form). An inscribed
  triangle lies in the ball, so the distance of its point p to the sphere is R − dist(c, p), largest
  where p is nearest c. `deviation_mm` samples only each triangle's centroid and edge midpoints and is
  not a bound here: the true largest depth exceeds it by up to 3.3 % per face (track B). A face whose fit
  fails (below) takes the rule of a torus.
- **`torus` and `other` (free-form):** the face's `deviation_mm` times the margin M below.

**When a sphere's fit fails.** The fit fails when the face has fewer than four vertices not on one plane,
or when its residual r is above 1e-6 mm. The largest vertex offset measured on the corpora's sphere faces
is 6e-9 mm (track B), and track F's fits of sphere faces of radius 2 to 10 mm left residuals of at most
2.1e-14 mm (4.3e-15 R), seam vertices included. The threshold leaves a factor of about 170 over the worst
offset and equals the limit's own smallest slack (1e-6 mm), while a cylinder or torus face fitted as a
sphere leaves 0.02 R to 0.3 R, many decades above it. The residual is added to the bound, so the bound does not rest on the threshold; the threshold
only decides whether the face is taken as the fitted sphere. A face whose fit fails takes the rule of a
torus (`deviation_mm` times M), never `deviation_mm` alone.

**The margin M for a torus or a free-form face is 1.10.** It is an empirical margin, not a proven bound.
Track B's dense search over the registered corpora (517 requests, 492 of them meshed, 3 092 curved-face
entries) found the largest depth of a face at most 1.058 times its
`deviation_mm` on a torus and 1.002 on a free-form face (per triangle, against that triangle's own
sample, 1.066 and 1.039; the bound applies the face's largest value to all its triangles, so the per-face
ratio is the one that counts). The dense maxima moved at most 0.23 % from a barycentric grid of 20 to one
of 40 and refinement added at most 0.06 %, so the measured torus ratio is near its converged value
(about 1.061 with both added), and M = 1.10 leaves about 3.7 % beyond that for faces outside the corpora.
The imported tori's vertices lie up to 0.0047 mm off the true surface (X3), and the measured depths,
taken against the true surface, include that. The free-form search was coarser (a grid of
8 and 8 refinements), and two requests of MQ7 at h 1 were not measured (the free-form search ran past
3 000 s); the margin is not known to hold there. A face deeper than M times its `deviation_mm` can refuse a run with `CAD_TRANSFER` `outside`
(a refusal with its distance and limit in `params`, never a wrong value). Such a case comes back as a
decision; M is not raised silently.

These bounds are computed for the transfer only: `deviation_mm`, the PLC and every record are unchanged.
A node beyond the limit refuses the run with
`CAD_TRANSFER`, `params` `{"reason": "outside", "from", "to", "body", "node_mm", "distance_mm",
"limit_mm"}`: the parts as section 10 names them, the body, the node's coordinates, its distance and the
limit. A conservative projection's quadrature point outside the source mesh follows the same rule. Two
meshes that do not hold the same bodies refuse with `CAD_TRANSFER` `reason` `bodies`, `params`
`{"reason", "from", "to", "bodies"}` (the bodies in one mesh only); this cannot happen with the meshing of
version 13 and is checked all the same.

### 9.5 Coupled loops across meshes

A coupled loop (version 14 section 9) transfers its fields at every iterate, in the order of section 9.1.
Its convergence test is unchanged and is made on each part's own mesh: the temperature change on the heat
mesh, the conductivity change on the electric mesh, the displacement change on the structural mesh.
`CAD_COUPLING` is unchanged.

## 10. Results

**A run with one mesh** gives exactly the record of version 14 (the same result name, keys, mesh key,
values and maps, to the bit, apart from `record.document.version`). It has no `meshes` and no `transfers`.

**A run with several meshes** writes, after `mesh`, the optional key `meshes`: one entry per mesh in the
order of section 8, `{"parts", "mesh_key", "settings", "nodes", "tetrahedra"}`, `parts` the list of the
parts on that mesh (`electric`, `heat`, `structure`). The top-level `mesh_key`, `settings` and `mesh` are
those of the study's own part (the structure of a `thermo_structural` run, the heat of a `joule` run).
Each result map lies on the mesh of the part that computes it, and names its mesh by `mesh_key`. A
mesh key identifies the inputs and the released versions, not the mesher's build ([version 6 section
8](cad_document_v6.md#8-meshing-every-model), "What the key identifies").

**Where each mesh lives.** The top-level `field` and `surface` (version 10 section 10, version 11) keep
the study's own mesh: its nodes, tetrahedra, regions and `boundary_faces`, and its parts' fields, exactly
as in version 14. Every other mesh's entry in `meshes` adds `field` and `surface` after `tetrahedra`, laid
out as the top-level ones and holding that mesh's geometry and the fields of the parts on it (for
example a `joule` run's electric mesh, with `potential_v` and `current_density_a_m2`). The study's own
mesh's entry has neither, so no geometry is written twice. A record with one mesh keeps version 14's
layout to the bit (TR8).

**The transferred values.** So that a transfer can be checked from the record alone, the target mesh's
`field` keeps what it received:

- an interpolation keeps the transferred nodal `temperature_k` on the target mesh: on the structure mesh
  of a `thermo_structural` run (the temperature its stresses were computed with) and on the electric
  mesh of a coupled `joule` run;
- a conservative projection keeps the **rescaled** density on the target mesh, one number per target
  tetrahedron: `joule_w_m3` or `thermoelastic_w_m3` on the heat mesh. The raw density is not written
  twice: in each body b it is `raw = rescaled × R_b / S_b`, with R_b the body's `total_raw` and S_b its
  `total_source` in the transfer's `bodies`, exact up to roundoff, since the rescale multiplied by
  `S_b / R_b` (section 9.3).

In a transient or coupled run these maps are those of the last transfer, the one its `transfers` entry
describes.

It also writes, after `versions`, the key `transfers`: one entry per field moved, in the order of section
9.1:

```json
{"transfers": [
  {"from": "electric", "to": "heat", "field": "joule_w_m3", "method": "conservative",
   "source_mesh_key": "…", "target_mesh_key": "…",
   "total_source": 2.5, "total_raw": 2.49973, "total_target": 2.5,
   "relative_error_raw": -1.08e-4, "relative_error": 2.2e-16,
   "nodes_outside": 12, "max_outside_mm": 0.0031}]}
```

`field` is `temperature`, `joule_w_m3` or `thermoelastic_w_m3`; `method` is `interpolation` or
`conservative`. A conservative entry gives the totals over all bodies (W) before (`total_raw`) and after
(`total_target`) the rescale and both relative errors against `total_source`; the per-body totals are
in `bodies`, `{"<body>": {"total_source", "total_raw", "total_target"}}`. An interpolation entry has no
totals. `nodes_outside` counts the target nodes (and quadrature points) that took the rule of section 9.4,
and `max_outside_mm` is their largest distance (0 when none). A transient or coupled run gives one entry
per field for the last transfer of the run, with `transfers_made` the number of transfers of that field
over the run and, over all of them, `largest_outside_mm` (the largest `max_outside_mm`) and, for a
conservative entry, `largest_relative_error_raw` and `largest_relative_error` (the largest absolute
values of `relative_error_raw` and `relative_error`), so that every iterate's totals are bounded by the
record (TR5).

Readers accept both keys or their absence; comparison (version 10 section 10) compares runs with equal
`meshes` and treats a different `meshes` as a different mesh.

## 11. Refusal codes

| Code | Meaning |
|---|---|
| `CAD_TRANSFER` | a field could not be moved between two meshes of a run: `reason` `outside` (a target node or quadrature point farther from the source body than the limit, section 9.4) or `bodies` (the two meshes do not hold the same bodies) |

It comes with the solve, after meshing, before the solve of the receiving part.

## 12. Compatibility

A version 14 document upgrades by changing only the version and gives the same records. A version 15
document without `mesh`, `electric_mesh` and `heat_mesh` downgrades to version 14 by changing the version; one with
them does not downgrade.

## 13. Registered cases

Each case names its independent reference. scikit-fem 12.0.2 (BSD-3-Clause, already a reference of the
corpus, cases CA1 and C3F) evaluates a P1 field at points on a given tetrahedral mesh; closed forms and
the source mesh's own integrals are the other references. Gmsh is GPL and runs only as a separate
process, so it is not used here. The expected orders come from sections 9.2 and 9.3; each bound is
three quarters of its expected order, as the corpus's P1 convergence cases register order 2 with at least
1.5 (EJ2, EL3, EL5, N1), because the nominal h of an unstructured mesh does not halve the element size
exactly (N1 measured the effect).

| Case | Run | Expected |
|---|---|---|
| TR1 | a box held to give a linear T, a `thermo_structural` study without `heat`, its heat on `heat_mesh` at h 2 mm and its structure on `mesh` at h 1.3 mm | every transferred nodal temperature equals the linear field at the target node to relative 1e-12 (P1 reproduces it, section 9.2); the record's `transfers` has one `interpolation` entry, `nodes_outside` 0 |
| TR2 | a slab (length L along x) with a uniform heat source q (`heat_source_density`, the only kind a document can state, versions 12 to 14), held at T₀ on both x faces and insulated elsewhere, so that `T = T₀ + q x (L − x) / (2 k)`, quadratic in x; a `thermo_structural` study without `heat`, its heat on `heat_mesh` at h 2, 1 and 0.5 mm and its structure on `mesh` at 0.65 times each (1.3, 0.65 and 0.325 mm, finer than the heat: the case interpolates onto a finer target) | the nodal maximum error of the transferred temperature against the closed form (the source solve's own error included, of the same order 2) decreasing, of order at least 1.5 (expected 2, section 9.2) between the two finest levels; at each level the transferred values equal scikit-fem's P1 evaluation of the source field at the target nodes to 1e-12 relative to the source field's largest absolute value. Two checks that do not depend on the mesh sequence, at every level, with the source's nodal values set to the closed form (the transfer's error alone): (i) each target node's transferred value minus the closed form equals `−(q / 2k) Σ λ_i (x_i − x)²`, λ_i the node's barycentric coordinates in the source tetrahedron that section 9.2 locates it in and x_i that tetrahedron's vertices' x, to 1e-12 relative to the closed form's largest absolute value; (ii) the largest absolute value of that error is at most the P1 ceiling, the largest over the source tetrahedra of `(q / 2k) w² / 4`, w the tetrahedron's extent in x (its largest vertex x minus its smallest), since the weighted spread of the x_i about x is at most w²/4. The nodal maximum's order depends on the mesh sequence: on the registered meshes (the mesher's defaults) the finest pair measured 1.501, and the same pair on a 10 × 5 × 5 mm slab 1.12, while the transfer matched (i) to 7e-16 at every level. A change of the mesh sequence that brings the order below 1.5 comes back as a decision; the levels are not changed to restore it |
| TR3a | EJ1's bar with a voltage across it, `joule`, electric at h 0.5 mm and heat at 0.65 mm | the Joule density is uniform (section 9.3: J = 0), so the absolute value of `relative_error_raw` is at most 1e-12 and the raw density of every target tetrahedron is within 1e-12 relative of `σ (V / L)²`; the rescaled total Joule heat equal to the source total to relative 1e-12 and to `I² R` (closed form) to the solve's own tolerance (EJ2's 1e-9) |
| TR3b | a coaxial cylindrical shell (radii a = 5 and b = 10 mm, length L = 10 mm, conductivity σ) with a voltage V between its inner and outer faces and its outer face held at 300 K (the Joule density does not depend on it while σ is constant), `joule`, in two schemes (section 9.3): S, electric fixed at h 2 mm and heat at 1.4, 0.7 and 0.35 mm (h_t < h_s, halving; a level with h_t = h_s would have equal settings, so section 8 would give both parts one mesh and there would be no transfer); B, electric at h 2, 1 and 0.5 mm and heat at 0.7 times each. The density `q = σ (V / ln(b/a))² / r²` is not uniform and the total is `P = 2 π σ L V² / ln(b/a)` (closed form) | at every level the rescaled total equal to the source total to relative 1e-12; at every level of both schemes `max_outside_mm` at most section 9.4's limit, and recorded; at scheme S's finest level `nodes_outside` at least 1, so that the case meets the outside rule at least once. Whether a target node falls outside the source mesh depends on where the two meshes' boundary vertices fall on the curved faces, not on h alone: measured, scheme S gave 0, 2 and 4 186 nodes outside at heat h 1.4, 0.7 and 0.35 mm, scheme B 0 at every level, and four probe pairs 0. Scheme S: the L1 distance between the raw target density and the source density decreasing, of order at least 0.75 in h_t (expected 1), integrated over the target mesh, exactly over the intersections of target and source tetrahedra (an integration independent of the transfer's quadrature: each intersection polytope's vertices enumerated, vectorized, from the planes of the two tetrahedra and its volume taken by scipy's `ConvexHull`; every 101st intersecting pair, in the order target tetrahedron then source tetrahedron, recomputed by scipy's `HalfspaceIntersection`, the two volumes agreeing to 1e-9 of the target tetrahedron's volume; a `HalfspaceIntersection` on every pair takes about 0.1 s per target tetrahedron, hours at these sizes; both BSD-3-Clause, used by the test only and imported only there), with the source density counted as 0 where a target tetrahedron sticks out of the source mesh, so that the distance also measures the curved faces' mismatch; the raw total's relative error at most `L1 / S_b + G` of section 9.3 at every level (its geometry term G remains as h_t → 0, so the error is not required to decrease). Scheme B: the source total against P decreasing, of order at least 1.5 (expected 2: the power is the potential's energy, whose error is the square of P1's order-1 energy-norm error, and the inscribed faces' volume errs at order 2; scheme S keeps the electric mesh fixed, so its source total does not change); the L1 distance between the raw target density and the closed-form q decreasing, of order at least 0.75 (expected 1); with the source fixed this distance would not converge (section 9.3), so scheme S does not judge it |
| TR4 | a 20 × 10 × 5 mm steel plate (x × y × z; E 2e11 Pa, ν 0.3, α 1.2e-5 1/K, k 50 W/(m K), ρ 7850 kg/m³, c 460 J/(kg K)), at 293.15 K initially, its top face (z = 5 mm) held at 393.15 K and its other faces insulated, a transient heat study of 10 steps to 2 s (about one diffusion time across the 5 mm, ρ c (5 mm)² / k ≈ 1.8 s); the structure held on its x = 0 face and free elsewhere, `reference_kelvin` 293.15, the tip displacement x_k the area-weighted mean z displacement of its x = 20 mm face; `thermo_structural` with `coupling.thermoelastic` over that heat study, on two meshes refined together (scheme B, section 9.3): heat at h 1, 0.7071, 0.5 and 0.3536 mm (a fixed ratio r = √2) and structure at 1.3 times each (1.3, 0.9192, 0.65 and 0.4597 mm). Preconditions: the coarsest level's structural h is at most half the plate's thickness (2.5 mm), so that every level has at least two elements through it; the finest level stays under the study time limit of 900 s (a finest level at heat 0.35 mm took 405 s; one at heat 0.25 mm was refused with `CAD_RUN_TIMEOUT`) | `stored_j` and the tip displacement x_k recorded at the four levels, the case judged on `stored_j`: the absolute successive differences D_k, the absolute value of `stored_j` at level k minus that at level k + 1, decreasing and the order `log(D₂ / D₃) / log(r)` of the finest pair, r = √2, at least 0.75 (expected at least 1: the run's slowest error is the projection's order 1 in h, section 9.3, the interpolation and the P1 solves converging at order 2 in the energy). The tip displacement is recorded, not judged: on unstructured meshes a value at one point does not converge monotonically (the same mesh gives the same value again, so this is not noise between runs), while what finite elements guarantee is convergence in the energy. The order is taken from the run's own levels, without a reference, because a one-mesh reference on any of the levels' meshes would bias the finest difference towards 0 and inflate the order, and one finer than every level (h 0.25 mm) costs more than the case is worth |
| TR5 | CJ1 (version 14) at its first time level only (50 steps to 1000 s), with electric at h 0.5 mm and heat at 0.7 mm, against CJ1 on one mesh; the full level set at these sizes is much heavier than the case needs | converges (no `CAD_COUPLING`); the iteration count per interval is recorded as measured, and track E pins it after the first run (the transfers add an error that does not change the loop's contraction, so the count is expected near CJ1's 9); the rescaled Joule total of every iterate equal to the source total to 1e-12; and the two-mesh run's results judged by CJ1's own items, including its 1e-6 K against backward Euler's recursion, 474.59727008596076 K (CJ1's fields are uniform, so both transfers are exact, section 9.3: J = 0, and a transfer that converged to a wrong value would show there) |
| TR6 | a cylinder (radius 10 mm), a `thermo_structural` study without `heat`, its heat on `heat_mesh` at h 2 mm with curve tolerance 0.1 mm and its structure on `mesh` at h 0.5 mm with 0.01 mm | accepted; `nodes_outside` above 0 and `max_outside_mm` at most the limit of section 9.4. `nodes_outside` is above 0 by construction: the fine structural mesh puts its boundary nodes on the true cylinder, and the coarse heat mesh's chords lie inside a convex surface, so those nodes sit just outside it |
| TR6b | a solid hemisphere of radius 5 mm (one `sphere` face and one plane), a `thermo_structural` study without `heat`, its heat on `heat_mesh` at h 2 mm and its structure on `mesh` at h 0.2 mm (neither with a curve tolerance); and the same run with the structure mesh's depth bound for the sphere face, as the limit of section 9.4 reads it, replaced by 0 through TR7's hook | both accepted. `nodes_outside` above 0 and `max_outside_mm` at most the limit of section 9.4 in both. In both, `max_outside_mm` is above the heat mesh's `deviation_mm` for the sphere face plus `max(1e-6 × d, 1e-6 mm)`: track B measured 0.07265 mm against 0.07227 mm on track F's transfer, so the injected run would be refused by a limit built from `deviation_mm` alone, and is accepted because the sphere's bound is exact (section 9.4) |
| TR7 | **fault injection**: TR6's run with the heat mesh's `deviation_mm` for the cylinder's face, as the limit of section 9.4 reads it, replaced by 0 (a stable test hook that track C provides in `cad_mesh`, used by no route), so that that limit falls below the distance of the nodes outside. The hook changes only the value the transfer limit reads: the mesh, its key and its checks (among them the volume check of version 7, which a deviation of 0 would fail first with `CAD_MESH_QUALITY`) keep the PLC's own reply. No unmodified document is expected to reach this refusal: every node outside lies within the depth bounds of section 9.4, exactly for planes and spheres and by the measured bound for the other kinds, and the case exists to prove that the refusal and its parameters work | refused with `CAD_TRANSFER` `outside`; `distance_mm` above `limit_mm`, `limit_mm` the limit computed from the injected value; the same run without the injection accepted (TR6) |
| TR8 | the corpus's version 14 coupled and one-way runs (CJ1, CE7, TE1) as version 15 documents without `mesh` | records bit-identical to version 14's, `mesh_key` included, apart from `record.document.version`; no `meshes`, no `transfers` |
| TR9 | EJ2's bar (EJ1's, L 20 mm, V 0.1 V, both terminal faces held at 300 K, k 10 W/(m K)) as a coupled `joule` study, electric at h 0.5 mm and heat at 0.65 mm, with a conductivity falling steeply with temperature under the fixed voltage (negative feedback): `{"kelvin": [300, 302.5, 306, 330], "values": [1e5, 1e5, 2e4, 2e4]}`; run at `relaxation` 1, then 0.5. Derivation from the bar's closed form: the mean temperature rise is `σ V² / (12 k)`, 8.333e-5 K per S/m, so the fixed-point map on the mean has the slope f' = −8.333e-5 × 22 857 ≈ −1.9 on the table's falling segment, where its fixed point lies (a rise of 4.51 K, σ ≈ 5.4e4 S/m). With relaxation ω the iteration's factor is `(1 − ω) + ω f'`: −1.9 at ω = 1, which diverges and settles into a two-cycle between the plateaus (rises of 8.33 and 1.67 K), and −0.45 at ω = 0.5, which converges. A rising σ under a fixed voltage (positive feedback, f' > 0) could not show this: if it diverges at ω = 1 it does at every ω in (0, 1] | at relaxation 1: refused with `CAD_COUPLING` `iterations`, `temperature_change_k` above `tolerance_k` (the change between iterates stays of the order of the plateaus' 6.7 K), the divergence diagnosed; at 0.5: converges, its iteration count recorded as measured and pinned by track E (the mean model predicts about 20 at the default 10⁻⁶ K); the refusal's words suggest a lower relaxation (version 14 section 14) |

Each case's tolerance not given above is the corpus's for its physics. Platforms: Linux runs every case; macOS and Windows run TR1, TR3a, TR6, TR7 and TR8; the multi-level and iterative cases (TR2, TR3b, TR4, TR5 and TR9) and TR6b (about 182 000 tetrahedra) run on Linux only.

## 14. Who changes what

| Track | Changes |
|---|---|
| A — schema and editing | This page (EN and KO); the readers of `mesh`, `electric_mesh` and `heat_mesh` (JS, Rust, Python) and the version 15 bump; `addStudy`/`editStudy`; the record readers of `meshes` and `transfers` |
| B — worker | Nothing new: each mesh's PLC already reports `deviation_mm` (version 9 section 7) |
| C — solve | Meshing per resolved settings; the transfers of section 9 (interpolation, conservative projection, the outside rule) and `CAD_TRANSFER`; the estimate's `meshes`; the records' `meshes` and `transfers` (track F prototypes the transfer functions) |
| D — Studio | Mesh settings per study in the study panel; the estimate's meshes; the transfers in the results |
| E — acceptance | TR1 to TR9, with TR6b |

## 15. Questions for review

All five were for the user **(user)**, who answered them on 2026-12-15 with the recommendation given for each.

- **Q1 How a study states its mesh.** (a) An optional `mesh` per study in the document (version 15),
  so that a result can be reproduced from the document alone; (b) per-study settings in the run request
  only, keeping version 14 documents. *Answer (user):* (a). Sections 1, 5, 7 and 12 follow it.
- **Q2 Non-matching meshes of the parts of an assembly.** They need the parts' interface coupled
  (mortar or similar), and then the conserved quantities across that interface, not only field
  transfer. *Answer (user):* later, as its own sub-stage; in this version an assembly's parts share each
  study's conforming mesh (per-part sizes inside it remain possible).
- **Q3 The conservative projection.** (a) Quadrature with a per-body rescale, exact totals, local error
  of order h, reported (section 9.3); (b) an exact supermesh intersection, locally conservative, at a
  much higher cost. *Answer (user):* (a), the local error reported before the rescale (section 10); (b)
  only if a case shows a local error that matters.
- **Q4 The outside limit.** The sum of the two meshes' recorded curve deviations plus the contact rule
  (section 9.4), refusing beyond. *Answer (user):* yes; a larger fixed tolerance would hide geometry
  errors.
- **Q5 Partial recompute of large models.** *Answer (user):* a separate stage 7d-2 contract after the
  transfer lands, since it reuses the transfer. Its draft is [stage 7d-2](cad_stage7d2.md).
