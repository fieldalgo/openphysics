# CAD document version 6: materials, interfaces, meshing every model, steady heat

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v6.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 5](cad_document_v5.md) · [Version 7](cad_document_v7.md)

**Status: contract, implemented.** This page is the contract for the fourth stage of Studio CAD:
meshing and steady heat on every model that version 5 can build. Studio and the CAD worker read and
validate version 6 and upgrade it, and versions 1–5, to the current version, which they save
([version 9](cad_document_v9.md) since stage 5c); the worker meshes and solves the models of this
page. All 44 cases of the [stage 4 acceptance corpus](cad_analysis_acceptance.md) are wired and run.
A later change may amend this page. The amending change must edit
this page, its Korean counterpart and the affected tests together.

Version 6 extends [version 5](cad_document_v5.md). It keeps the version 5 sketches, features, face
sources, references, change records and editing operations, and the version 4 identifiers, units,
transfer rule and undo rules. Where this page does not restate a rule, the version 5 section (and
through it the version 4 section) applies unchanged. Version 6 adds:

- materials, and a material, a heat source density and a mesh size for each body;
- interfaces between bodies whose faces touch over an area: bonded (heat passes, one temperature on
  the interface) or separated (no heat passes);
- condition kinds for convection, heat flux and local mesh size, beside the fixed temperature;
- meshing of every model: several bodies, curved faces and faces with holes, with curved faces
  sampled on their exact surface (worker protocol 5 and `--plc` version 2);
- the steady heat solve with a material per body, and a result record that keeps every input and
  version and reports heat rates per face, condition, interface and body.

Contact conductance between bodies, transient heat, Joule heating, structures and STEP exchange are
not in this version.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 6,
  "name": "Two-layer wall",
  "unit": "mm",
  "next_id": 12,
  "workplanes": [{"id": "wp5", "on_face": "body3/extrude2/sketch1/end", "offset": 0}],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY", "points": [], "lines": [], "arcs": [],
     "circles": [], "constraints": []},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 5, "flip": false},
    {"op": "sketch", "id": "sketch4", "plane": "wp5", "points": [], "lines": [], "arcs": [],
     "circles": [], "constraints": []},
    {"op": "extrude", "id": "extrude6", "sketch": "sketch4", "body": "body7", "operation": "new",
     "depth": 3, "flip": false}
  ],
  "materials": [
    {"id": "mat8", "name": "Steel", "thermal_conductivity": 45},
    {"id": "mat9", "name": "Insulation", "thermal_conductivity": 0.04}
  ],
  "bodies": [
    {"body": "body3", "material": "mat8"},
    {"body": "body7", "material": "mat9", "mesh_size": 1}
  ],
  "interfaces": [],
  "conditions": [
    {"id": "bc10", "kind": "fixed_temperature", "kelvin": 400,
     "faces": ["body3/extrude2/sketch1/start"], "unresolved": []},
    {"id": "bc11", "kind": "convection", "coefficient": 10, "ambient_kelvin": 300,
     "faces": ["body7/extrude6/sketch4/end"], "unresolved": []}
  ]
}
```

The sketches are abbreviated here (empty lists; each holds a rectangle). `wp5` lies on the `end` cap
of `extrude2`, so the second layer stands on the first. The two bodies touch over the cap and, with no
`interfaces` entry, are bonded (section 5).

The keys are written in the order shown. `materials`, `bodies` and `interfaces` are required and
written as `[]` when empty. Readers refuse unknown keys at every level and a `version` newer than they
support (`CAD_VERSION_NEWER`), as in version 5. An optional key is written only when it differs from
its default, so that saving is byte-stable; a key read with its default value (such as
`"heat_source_density": 0`) is accepted and kept as written, as version 5 keeps `construction: false`.

## 2. Identifiers

Version 5 section 2 applies. Materials take the prefix `mat`; conditions keep the prefix `bc`. Their
IDs come from `next_id` like every other ID. A body is named by the ID that its `new` feature gave it
(version 5 section 6).

## 3. Units

Version 5 section 3 applies to lengths and angles. In addition:

- `bodies[].mesh_size` and the `size` of a `mesh_size` condition are lengths in the document unit,
  checked like a version 5 dimension: 10⁻⁵–10⁶ mm after conversion. A unit change scales them like
  every other length.
- Physical values are in fixed SI units, whatever the document unit, and a unit change leaves them
  unchanged: thermal conductivity in W/(m·K), heat source density in W/m³, convection coefficient in
  W/(m²·K), heat flux in W/m², temperatures in K. Studio shows and takes temperatures in K.

| Field | Unit | Range |
|---|---|---|
| `thermal_conductivity` | W/(m·K) | (0, 10⁵] |
| `heat_source_density` | W/m³ | [0, 10¹²], default 0 |
| `coefficient` (convection) | W/(m²·K) | (0, 10⁶] |
| `ambient_kelvin`, `kelvin` | K | [1, 2000] |
| `flux` | W/m², positive into the solid | [−10⁹, 10⁹] |

Bounds are inclusive except where a parenthesis says otherwise. A value of the wrong type is
`CAD_SCHEMA` at its path; a number out of range is `CAD_RANGE` at its path, as for lengths and
temperatures in version 4.

## 4. Materials and body settings

**Materials.** `materials` lists `{"id", "name", "thermal_conductivity"}`. `name` is 1–80 Unicode
code points and not only white space (Unicode `White_Space`); names need not be unique. A material
need not be used.

**Body settings.** `bodies` lists at most one entry per body: `{"body"}` with at least one of the
optional `material`, `heat_source_density` and `mesh_size`. Each entry is checked in document order,
and the first failure is reported:

1. `body` must be made by a `new` feature of `commands`, else `CAD_ID_UNKNOWN` at `/bodies/<i>/body`;
2. it must not be consumed by a `boolean`, else `CAD_FEATURE_ORDER` at `/bodies/<i>`, with `params`
   `{"body", "consumed_by"}` as in version 5 section 6;
3. a second entry for the same body is `CAD_SCHEMA` at that entry, and so is an entry with `body`
   alone;
4. `material`, when present, must name a material of `materials`, else `CAD_ID_UNKNOWN` at
   `/bodies/<i>/material`;
5. the values are checked as in section 3.

`heat_source_density` is a uniform volumetric source in the whole body; `mesh_size` caps the element
size in the body (section 8). These checks read the document alone, so Studio and the worker refuse
alike.

A body with no entry, or with an entry without `material`, can be modelled, saved and meshed. The heat
solve refuses it with `CAD_MATERIAL_MISSING` and `params.body` (section 9). That is not a document
error: the document reads, saves and meshes.

## 5. Interfaces between bodies

Two bodies of the model **touch** where a face of one and a face of the other lie on the same
surface with opposite outward normals and overlap over an area (the contact area). Bodies that share
only an edge or a point, or touch along a line, do not touch. Bodies whose volumes overlap are refused
for meshing (section 8). Whether two bodies touch is decided by the worker from the geometry and is
not stored in the document. The worker reports it with every model (protocol 5, below).

Each pair of touching bodies has a state:

- **bonded** (the default): heat passes through the contact area, and the temperature is continuous
  across it. The mesh shares nodes on the contact area.
- **separated**: no heat passes through the contact area; each side is insulated there. The mesh has
  coincident nodes on the two sides that are not shared.

`interfaces` lists the separated pairs: `{"bodies": [<a>, <b>], "state": "separated"}`. `state` has
only that value; a bonded pair is the absence of an entry and is never written. Each body is checked
as in section 4, steps 1 and 2. The two bodies differ, and a pair appears at most once in either order
(else `CAD_SCHEMA` at the later entry). Writers put the two bodies in the order in which their `new`
features appear in `commands`; readers accept either order and keep it as written, since moving a
feature can change that order. An entry for two bodies that do not touch in the current model is kept
and has no effect, so a dimension change that parts two bodies and joins them again keeps the user's
choice. Heat never passes between bodies that do not touch, whatever their state.

**Covered parts of faces.** A contact area is not on the outer boundary. The part of a face that is
not in any contact area is its **exposed part**. A thermal condition (section 6) applies to the
exposed part of each of its faces, and the result reports the heat rate through that part. A thermal
condition that names a face with no exposed part is refused when meshing or solving with
`CAD_CONDITION_INTERFACE` and `params.face`; the model stays editable. A `mesh_size` condition
applies to the whole face, including its covered part.

**Worker protocol 5.** Every model reply (not only `--plc`) carries:

- `contacts`: one entry per touching pair,
  `{"bodies": [<a>, <b>], "tag": "~<a>|<b>", "area_mm2", "faces": [[<face on a>, <face on b>], …]}`,
  a and b in the order of their `new` features, `area_mm2` the exact contact area integrated over the
  exact surfaces as face areas are, and `faces` each pair of faces that meet in it, named by
  reference or by `?<body>/<n>`;
- in each `face_table` entry, `exposed_area_mm2` when part of the face lies in a contact area (absent:
  the whole face is exposed; 0: the face is covered).

If the worker cannot compute the contact of a touching pair, the ordinary reply lists that pair with
`"area_mm2": null` and `"faces": []`. Whether the faces of those two bodies are covered is then unknown,
so a reader does not take a face of theirs without `exposed_area_mm2` as wholly exposed. `--plc` refuses
such a pair with `contact` (section 8).

Protocol 5 is protocol 4 plus these keys. Studio lists the touching pairs from `contacts` together with
the `interfaces` entries, offers a state only for a listed pair, marks covered and partly covered faces,
and refuses in its own words to apply a thermal condition to a covered face. Studio need not draw the
contact outline in this version.

## 6. Conditions

A condition is `{"id", "kind", <value fields>, "faces", "unresolved"}` as in version 4 section 6.
Version 6 has four kinds:

| Kind | Value fields | Meaning |
|---|---|---|
| `fixed_temperature` | `kelvin` | the temperature on the exposed part of the faces |
| `convection` | `coefficient`, `ambient_kelvin` | heat flux `coefficient × (ambient_kelvin − T)` into the solid |
| `heat_flux` | `flux` | a uniform heat flux into the solid (negative: out of it) |
| `mesh_size` | `size` | the element size on the faces (section 8) |

The first three are **thermal conditions**; `mesh_size` is the other category. A face without a
thermal condition is insulated. An unknown kind, or a value field missing or extra for its kind, is
`CAD_SCHEMA`.

- **Overlap.** A face may appear in at most one thermal condition and in at most one `mesh_size`
  condition. Overlap is checked on `faces` only; `unresolved` items do not count. A document that
  breaks this is refused with `CAD_CONDITION_OVERLAP` at `/conditions/<i>/faces/<j>` of the later
  occurrence, with `params` `{"face", "condition", "kind"}`: the face, and the earlier condition and
  its kind. An editing operation that would break it is refused with the same `params` and leaves the
  document unchanged.
- **One value for a selection.** Applying a value of one kind to a selection follows version 4
  section 6, with "a condition" read as "a condition of the same kind". A selection that holds a face
  of a condition of another kind in the same category is refused with `CAD_CONDITION_OVERLAP`.
- **Replacing a kind.** Studio may offer to replace instead: the selected faces leave their
  conditions of the other kinds in that category as removing would (a condition left with no faces and
  no unresolved items is deleted), then take the new value. That is one history entry, and Studio
  names the conditions they left.
- **Removing.** Removing faces names a category (thermal or `mesh_size`); the faces' condition in the
  other category is unchanged.
- **Meeting fixed temperatures.** Two `fixed_temperature` conditions with different values whose
  exposed parts meet at an edge or a point (after the node split of section 8) are refused for solving
  with `CAD_CONDITION_CONFLICT` and `params.faces`, the first such pair in document order. The mesh
  route does not check this: a mesh does not depend on condition values.
- **Following faces.** The transfer rule of version 4 section 6 and the change records of version 5
  section 7 apply to every kind alike, through the one path `changeRecord → applyChangeRecord`.
- **Blocking.** A condition of any kind with a nonempty `unresolved` list blocks meshing and solving
  with `CAD_UNRESOLVED`, as in version 4 section 6.
- A condition may name a face of any surface kind and of any body.

## 7. Editing operations and undo

Version 5 section 9 applies: one user action is one history entry, only successful replays are
recorded, and undo and redo restore byte-identical JSON. Version 6 adds these operations, each one
history entry:

- add, rename, change the conductivity of, and delete a material. Deleting a material that a body
  entry names is refused with `CAD_FEATURE_IN_USE` at `/materials/<i>`, with `params`
  `{"material", "dependents"}`, `dependents` the bodies whose entries name it, in document order;
- set or clear the material, heat source density or mesh size of a selection of bodies. An entry is
  created when missing, and an entry left with `body` alone is removed;
- set the state of a pair of bodies. The operation accepts any two distinct bodies of the model;
  Studio offers only the pairs that the worker reports as touching. Setting `bonded` removes the entry;
- apply, replace or remove a condition of any kind on a selection of faces (section 6).

Feature edits keep `bodies` and `interfaces` consistent in the same history entry:

- an edit after which a body is no longer made or is consumed (deleting the `new` feature that makes
  it or changing its `operation`, or adding, editing, moving or deleting a `boolean`) removes that
  body's entry and the interfaces that name it. The operation returns the removed entries with the
  document, and Studio shows a notice with the history entry (not a refusal) naming the material
  assignments it removed;
- editing the `body` of a `new` feature renames the body in its entry and in `interfaces`;
- an edit that makes a body exist again (removing a tool from a boolean, deleting the boolean) does not
  restore its entry; undo does, with the rest of the document.

## 8. Meshing every model

**Class.** Every model that replays can be meshed: one or several bodies, faces of every surface kind
of version 5 section 7, and faces with any number of loops. A model is refused before meshing, after
`CAD_UNRESOLVED`, with `CAD_MESH_UNSUPPORTED` and `params.reason`:

- `overlap`: the intersection of two bodies has a volume above 10⁻⁹ of the smaller body's volume
  (`params.bodies`); the user joins, cuts or moves them. Smaller intersections are kernel tolerance
  and count as touching or apart;
- `contact`: the worker cannot compute a contact area, because the imprint fails or a contact piece
  lies on a surface of kind `other` (`params.bodies`),
  or, since version 16, the surface mesh would share other faces between the bodies than the replay's `contacts`
  list, with the first such face (`params.face`);
- `surface`: the worker cannot sample a face: the kernel's tessellation gives the face no triangles
  to start from (a horn torus, R = r; checked before any face of the body is sampled, so it comes
  first; added on 2026-12-18), projecting a sample onto the exact surface or edge fails, a projected triangle folds, meeting the size or the tolerance would exceed the element
  limit, or the points of a planar face are not exactly coplanar on the doubles (exact orient3d;
  the mesher accepts no other planar facet), as on most planes not normal to a coordinate axis
  (`params.face`, the face's reference or its `?<body>/<n>` tag). The first cause also carries
  `params.cause` `display` (added on 2026-12-18): the kernel's display mesh gives the face no
  triangle, and no other size or curve tolerance changes that. Without `params.cause` the refusal is
  one of the other causes, as before.

When several apply, the first in that order is given. The refusal is not an error in the model, so
the model stays editable and savable.

**Sizes.** The target element size at a point x of body b is

`size(x) = min(h, mesh_size(b), min over mesh_size faces f of (size_f + d(x, f) / 2))`

where `h` is the run's target size in mm, `mesh_size(b)` the body's (absent: no cap), `size_f` the
`size` of the `mesh_size` condition on face f and `d(x, f)` the distance from x to that face's facets
in the PLC; while sampling, the worker measures it to the exact face instead, and the two differ by at
most the face's `deviation_mm`. Sizes in the document unit are converted to millimetres first. The worker (sampling) and
the mesher compute `size(x)` alike. Before meshing, the expected tetrahedron count
`6.3 × ∫ dV / size(x)³` over the bodies' volumes, integrated on a grid no coarser than the smallest
size, is compared with the element limit; above it the run is refused with `CAD_MESH_LIMIT`.

**Curved faces and edges.** The `--plc` request carries `h_mm` and, optionally,
`curve_tolerance_mm`, which must be positive and at most `h_mm`. The worker samples every curved edge
into segments and every face that is not planar into triangles whose vertices lie on the exact edge
or surface, so that:

- no segment or triangle edge is longer than the size at its midpoint;
- when `curve_tolerance_mm` is given, the measured chord deviation (below) does not exceed it;
- an edge is sampled once, and both faces that use it, and both bodies that touch along it, use the
  same samples.

The triangles of a curved face, and the facets of a contact area on a curved surface, are **locked**:
the mesher adds no point to them or their edges (`locked_facets` of `meshloom.generate3d`), so every
boundary node of a curved face lies on its exact surface. A planar face is one facet with all its
loops, the outer loop first; its curved edges carry their samples and the mesher may add points to it.

Without a tolerance the chord deviation follows from the size alone, about `size² / (8ρ)` for a radius
of curvature ρ, so the geometric error shrinks with the square of the size, as the P1 error does,
and mesh convergence studies keep their order. A tolerance that binds caps the deviation at a coarse
size, and the geometric error then shrinks only in proportion to the tolerance.

**Contact areas and shared geometry.** For each pair of touching bodies the worker imprints the
contact outline on the facets of both faces, in the PLC only: the model's faces, references and face
tables do not change. The contact area becomes facets shared by the two bodies. Coincident vertices
and edges of different bodies are one vertex and one sampled edge in the PLC.

**PLC version 2.** The worker's `--plc` reply holds, besides the protocol 5 `bodies` and `contacts`:

```json
"plc": {"version": 2, "vertices_mm": [[x, y, z]], "facets": [[[0, 1, 2]]], "tags": ["body3/extrude2/sketch1/start"],
        "locked": [5, 6], "regions": [{"body": "body3", "seed_mm": [x, y, z]}], "holes": [{"seed_mm": [x, y, z]}],
        "curved": [{"tag": "body3/hole4/sketch3/wall/p5", "deviation_mm": 0.0012}]}
```

- `facets[i]` is a list of loops of vertex indices, the outer loop first; `tags[i]` names it. A facet
  of a face's exposed part is tagged with the face's reference, or `?<body>/<n>` for a face without
  one (version 5 section 10); a face may have many facets with its tag. A facet of a contact area is
  tagged `~<a>|<b>`, the tag of its pair in `contacts`.
- `locked` lists the indices of the locked facets.
- `regions` gives one point strictly inside each body, in the order of the reply's `bodies`.
- `holes` gives one point in each cavity, a bounded space outside every body: closed by an inner
  shell of one body (a box with a closed void, a hollow sphere) or by the faces of several bodies (a
  pocket under a lid). A model with cavities is meshed with each cavity left empty (meshloom's
  hole points); a cavity's faces are boundary faces of the bodies around it, and a body floating in a
  cavity is a body like any other. The list is empty when there is no cavity; a reply without it
  reads as empty. A cavity the worker finds no hole point for (section 13) is refused by the mesher
  as an unseeded region: `CAD_MESH_QUALITY`, reason `mesher`, stage `regions`.
- `curved` lists every tag with locked facets (curved faces, and contact areas on curved surfaces) with
  its `deviation_mm`: the largest distance to the exact surface measured at the edge midpoints and the
  centroid of each of its triangles, and for planes, cylinders, cones, spheres and tori not less than
  the exact chord sagitta of each triangle edge.

**Node split.** After meshing, a node is split into one copy per group of its tetrahedra that are
joined through mesh faces it lies on, where two tetrahedra of different bodies count as joined only
through a face of a bonded contact area. So bodies that share only an edge or a point, and the two
sides of a separated contact area, share no node. The thermal groups of section 9 are the connected
components of the split mesh.

**Checks after meshing.** The mesh is accepted only when:

- every tetrahedron has positive volume (else `reason` `orientation`) and every region and tag is
  present (`missing`). A volume that floating point cannot sign (at most `10⁻⁹` of the cube of the
  tetrahedron's largest edge component, or not finite) is decided exactly from the mesher's
  millimetre coordinates, so rounding never refuses a positive tetrahedron;
- the area of each tag's boundary triangles differs from the area of that tag's facets in the PLC by
  at most `10⁻⁶ × A` (`area`; this checks the mesher);
- the volume of each body's tetrahedra differs from the body's exact volume by at most
  `10⁻⁶ × V + Σ A_f × d_f`, summed over the body's tags in `curved` with exact area `A_f` and
  `deviation_mm` `d_f` (`volume`; this checks the model); `A_f` is the area of every face the tag
  covers (stage 5d, the user's decision of 2026-12-13: an earlier build took only the first face
  carrying the tag, a third to a half of a sweep's side that joins two tubes and a torus);
- no tetrahedron is a sliver: for each body, `min_ratio`, the smallest `V / h_loc³` over its
  tetrahedra, with `V` the tetrahedron's volume and `h_loc` the size field `size(x)` above at its
  centroid (both in millimetres, so the ratio has no unit), is at least `10⁻¹²` (`sliver`). Below it
  the conduction matrix is too ill-conditioned to solve: on curved meshes (contacts and a tube)
  ratios of `2.9 × 10⁻¹⁷` and below failed the solve's heat balance by 0.45 % to 10 %, ratios of
  `4.7 × 10⁻¹¹` and above solved with residuals at rounding.

That each tag's PLC area matches its exact face is the worker's own test, bounded by its deviation. A
failed check is refused with `CAD_MESH_QUALITY` and `params` `{"reason", "body", "face"}` (`face` only
for `area`; `sliver` adds `min_ratio`). These are bounds for accepting a mesh, not accuracy targets;
the acceptance cases set their own.

**Mesher failures.** When the mesher fails on a PLC that passed the checks above, the mesh is refused
with `CAD_MESH_QUALITY`, `params` `{"reason": "mesher", "stage", "body"}`, `body` only when the model
has one body (the mesher does not say which region failed). `stage` is one of:

| `stage` | The mesher could not | Whose defect |
|---|---|---|
| `recovery` | recover the boundary (put every facet into the tetrahedra) | the sampling at this size; another `h_mm` or `curve_tolerance_mm` may mesh |
| `insertion` | insert a point while refining | as `recovery` |
| `rounding` | round the exact result to doubles without equal points or flat tetrahedra | as `recovery` |
| `plc` | accept the PLC (not closed, or not a valid complex) | ours: the worker's PLC or the adapter; report it |
| `regions` | tell the regions apart from their seeds and holes (a space with neither, such as a cavity the worker found no hole point in) | ours: the worker or the adapter; report it |
| `internal` | finish for any other reason | ours; report it |

Reaching the mesher's point cap is `CAD_MESH_LIMIT`, not a stage. The mesher's own message is
logged, never sent.

**Mesh key.** A mesh is reused when its key matches. The key covers the versions (kernel, protocol,
PLC, adapter, meshloom), the settings (`h_mm`, `curve_tolerance_mm` when given, quality, alpha), the
PLC, the body mesh sizes and the `mesh_size` conditions with their faces. It does not cover materials,
heat sources, the values and faces of thermal conditions or the interface states: the node split runs
after meshing, so changing only those solves again on the same mesh.

**What the key identifies.** The key identifies the inputs and the released versions: meshloom enters as
its package version and its kernel's version (`meshloom.__version__` and `meshloom.kernel_version()`),
not as the build of its binary. Two builds of one version can give different meshes under one key:
meshloom kernel builds of 2026-12-08 and 2026-12-10 meshed the same electric part as 9 459 nodes and
43 175 tetrahedra and as 9 444 nodes and 43 127 tetrahedra. Records from two environments with equal
mesh keys therefore need not hold the same mesh; a comparison across environments holds only when both
used the same build. Within one server process the mesher does not change, so the reuse of a mesh by its
key there is sound. (A note added on 2026-12-17; the key itself is unchanged.)

## 9. The steady heat solve and its result

**Inputs.** The solve takes from the document the material and the heat source density of each body,
the thermal conditions and the interface states, and from the run `h_mm` and `curve_tolerance_mm`
when given. For a version 6 document a run request that also carries a conductivity or a heat source
density is refused with `CAD_SCHEMA` at that request field, so the document is the only source. A run
of a version 1–5 document takes the conductivity and heat source density of the request, upgrades the
document in memory (section 11) and adds the **run material**: one material
`{"id": "mat<n>", "name": "Material", "thermal_conductivity": <k>}`, with n the document's `next_id`,
which then increases by 1, and one `bodies` entry per body that is made and not consumed, in the order
of their `new` features, `{"body", "material": "mat<n>"}` plus `heat_source_density` only when it is
not 0. It saves a `cad-steady-heat-v3` record whose embedded document is the upgraded one.

**Order of refusals.** After the document checks of sections 4–6, `CAD_CONDITION_OVERLAP` among
them, the heat route checks `CAD_UNRESOLVED`, `CAD_MESH_UNSUPPORTED`, `CAD_CONDITION_INTERFACE`,
`CAD_CONDITION_CONFLICT`, `CAD_MATERIAL_MISSING`, `CAD_HEAT_ANCHOR` and `CAD_MESH_LIMIT` in that
order, then meshes and checks `CAD_MESH_QUALITY`, then solves; a solve refused at its heat balance
is `CAD_HEAT` with `reason` `balance`, the last refusal of a run. After the same document checks, the mesh route
checks the same up to `CAD_CONDITION_INTERFACE`, then `CAD_MESH_LIMIT` and `CAD_MESH_QUALITY`. Each check up to `CAD_HEAT_ANCHOR` needs only the document and the PLC, so no mesh
is built for a run that would be refused. Each refusal names the first offending item in document
order.

**Anchors.** The bodies joined by bonded contact areas form a thermal group. Each group needs at least
one exposed face with a `fixed_temperature` or `convection` condition, else the solve is refused with
`CAD_HEAT_ANCHOR` and `params.bodies` (the group's bodies in document order).

**Equation.** On each body, `−div(k grad T) = q` with the body's conductivity k and heat source
density q; fixed temperature, convection and heat flux on the exposed parts of the faces of their
conditions; insulated elsewhere, including the covered parts of separated pairs. Tetrahedra are
linear (P1), as in version 4.

**Heat rates.** (Amended in stage 7a; version 13 sections 10 and 14.) A `fixed_temperature` condition takes
its rate from the **assembled** residual of the solve, `K T − F` over every body minus the flux and
convection loads: at a held node this is the whole heat entering the solid there, and a bonded contact
that reaches the node takes none of it. Each held node's residual goes to the **held faces** that reach
it: when the held faces of one body reach the node, that body takes the whole residual; when held faces
of several bodies reach it, each such body takes its own element residual there. Within a body, the
consistent boundary flux of its share (the P1 boundary field whose mass matrix gives it, as for version
4 fixed faces) splits it between its held faces, and `outward_w` of a held face integrates that flux
over its exposed triangles. The rate of a condition is the sum of its faces', so a condition's faces
sum to it and all conditions together to the assembled residual over the held nodes. Flux and convection
faces give the integral of the applied flux, and insulated faces 0. A contact's rate from body a to
body b is read from a's side: at each node of the contact area, the rate out of a is the held faces'
share of a there less a's element residual (a's share: the whole residual, a's own residual or nothing,
as above), so a node that held faces reach gives the contact nothing, and a free node gives it −r_a, as
before the amendment. The same rate read from b's side differs only by the solver's residual at free
nodes. Where three or more bodies meet at an edge, its nodes follow
[version 17 section 14](cad_document_v17.md#14-what-passes-between-bodies-that-meet-three-or-more-at-an-edge). Each body then balances exactly: the sum of its faces' `outward_w` and of its contact rates out of
it equals its `generated_w` within the solver's precision, and a contact's two sides are opposite. Where
no held face reaches a contact area, every rate is the same as before the amendment, to the bit.
Before the amendment each body's own residual gave its fixed faces too, so a fixed face that met a
bonded contact at an edge or corner gave the contact part of its heat, an error of order h.

**Result record.** A run saves `{"result": "cad-steady-heat-v3", "run", "document", "settings",
"mesh_key", "mesh", "versions", "values", "maps", "field", "surface"}` like the version 5 record, with:

- `settings`: `h_mm`, and `curve_tolerance_mm` when given (no conductivity: it is in the document);
- `versions`: those of the mesh key, `galerkin`, and `heat_adapter: 3`;
- `values`:
  - `outward_w`: one entry per face reference of the model that has an exposed part, insulated faces
    included (0 W): the heat rate out of the solid through that part. Faces without a reference are
    insulated, so their rate is zero and they are not listed; internal tags are never keys;
  - `conditions_w`: per thermal condition ID, the sum over its faces (`mesh_size` conditions are not
    listed);
  - `interfaces`: per contact tag `~<a>|<b>`, `{"w", "area_mm2", "state"}`: the heat rate from a to b
    (0 when separated), the contact area and `bonded` or `separated`;
  - `bodies`: per body, `generated_w`, `volume_mm3`, `minimum_k` and `maximum_k`;
  - `balance_w`: the sum of all `outward_w` minus the sum of all `generated_w`, which is zero up to the
    solver's precision;
- `field.boundary_faces`: as in version 5, one entry per face reference for its exposed part; internal
  tags (`?…`, `~…`) are never written.

A reader refuses a `-v3` record with a field that this section does not list, at the top level, in
`settings`, in `values` and in each entry of `values`; `versions` holds exactly the versions of the
mesh key, `galerkin` and `heat_adapter`.

**History.** A result belongs to the document it embeds. A record is **current** when its `document`
equals the current document after removing the model `name` and every material `name`, and its
`settings` equal the run settings shown. Otherwise it is history: Studio lists it under earlier runs
with its time and what differs (geometry, mesh or physics), never as the current result, and
recomputing it uses its own document. How many runs are kept with the model is unchanged.

## 10. Refusal codes

The version 5 section 11 codes apply. New and changed codes:

| Code | Meaning |
|---|---|
| `CAD_MESH_UNSUPPORTED` | `params.reason` is now `overlap`, `contact` or `surface` (section 8); `bodies`, `curved` and `inner_loop` are no longer given |
| `CAD_MESH_QUALITY` | a mesh that fails the checks of section 8; `params` `{reason, body, face}`; `reason` `sliver` adds `min_ratio` (the smallest `V / h_loc³`, refused below `10⁻¹²`) and, where a smaller size may be worth trying, `smaller_size` and `h_mm` (version 16 section 21.5); `reason` `mesher` has `{stage, body}`, `body` only for a one-body model (section 8) |
| `CAD_HEAT` | with `params.reason` `balance`: the solve's heat balance failed. `params.error_rel` is `|Σ q_i| / Σ |q_i|` over the nodal heat rates `q_i` (sources, reactions at fixed nodes, prescribed flux, convection), a ratio, not a percentage (`null` when not finite); refused above `10⁻¹⁰`. Without `params` as before |
| `CAD_MESH_LIMIT` | now the size-field estimate of section 8 |
| `CAD_MATERIAL_MISSING` | the heat solve of a model with a body that has no material; `params.body` |
| `CAD_CONDITION_INTERFACE` | a thermal condition on a face with no exposed part; `params.face` |
| `CAD_CONDITION_CONFLICT` | two fixed temperatures with different values whose exposed parts meet; `params.faces` |
| `CAD_HEAT_ANCHOR` | gains `params.bodies`, the thermal group without an anchor |
| `CAD_CONDITION_OVERLAP` | also for two thermal conditions or two `mesh_size` conditions on one face; `params` `{face, condition, kind}` |
| `CAD_FEATURE_IN_USE` | also for deleting a material in use; `params` `{material, dependents}` |

A change that adds a code adds it to this table in both languages.

## 11. Compatibility

- **Reading.** Readers accept versions 1–6. A version 5 file is checked against the version 5 grammar
  first (a key that version 6 adds is `CAD_SCHEMA`), then upgraded, then checked as version 6.
  Versions 1–4 are upgraded to version 5 as in version 5 section 12 first. The upgrade sets `version`
  to 6 and inserts `materials`, `bodies` and `interfaces` as `[]` after `commands` and before
  `conditions`. Commands, references, conditions, IDs and `next_id` are unchanged.
- **Saving** writes version 6. An upgraded file replays with the same measures, references and
  conditions as the original. It meshes, and solves once its bodies have materials.
- **Older Studio builds** read at most version 5 and refuse version 6 with `CAD_VERSION_NEWER`.
- **Saved results** of kinds `cad-steady-heat-v1` and `-v2` keep their embedded document and their
  settings. Recomputing one upgrades the document in memory and adds the run material of section 9
  with the saved `conductivity` and the saved heat source density, so the recomputed values match.

## 12. Who changes what

| Part | Owns | Delivers |
|---|---|---|
| Schema and editing | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, `workspace-cad-features.mjs`, `workspace-cad-boundaries.mjs`, a new `workspace-cad-physics.mjs`, `tools/studio_cad/document.rs`, in `cad_replay.py` `check_document` and `conditions`, `workspace-cad-heat-record.mjs` | Version 6 read, validate and save; the upgrade from version 5; sections 2–7 in the document: materials, body entries, interfaces, condition kinds, overlap, the operations of section 7 with their refusals and returned removals; reading `-v3` records |
| Worker | a new `tools/studio_cad/plc.rs`, the `for_mesh` branch and the reply of `features.rs`, `faces.rs` `mesh_reason`, the PLC version check in `cad_replay.py` | Protocol 5 `contacts` and `exposed_area_mm2`; `--plc` version 2: sampling of curved edges and faces, facets with holes, several bodies with seeds, contact areas and their imprint, shared vertices and edges, `curved` deviations; the `overlap`, `contact` and `surface` refusals |
| Mesh and solve | `cad_mesh.py`, `cad_heat.py`, and the shared helpers of `thermal3d.py` they use | Multi-region meshing with the size field and locked facets; the size-field `CAD_MESH_LIMIT`; the node split; the checks and `CAD_MESH_QUALITY`; materials, sources, convection and flux; `CAD_CONDITION_CONFLICT`; anchors; heat rates; the `-v3` record and the mesh key; runs of version 1–5 documents and recomputing v1 and v2 records |
| Studio | `workspace-cad-panel.mjs`, `workspace-cad-heat.mjs`, `workspace-cad-mesh.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, the CAD wiring in `workspace-model3d-view.mjs`, a new `workspace-cad-materials.mjs` | Materials and body settings with body selection as panel state; interface states for the reported pairs; covered faces; condition kinds, replacement and mesh sizes on faces; results per face, condition, interface and body; current and earlier results; the new refusals and notices in English and Korean. The schema part's operations are injected as `ops`, as for the stage 3 feature tree |

The run material of section 9 is created only on the heat route. The schema part provides it as a reference
function, `assignRunMaterial` in `workspace-cad-physics.mjs`, and the heat route's Python writes the same bytes; an
acceptance case pins them.

`workspace-cad-changes.mjs`, `workspace-cad-history.mjs` and `workspace-cad-selection.mjs` keep their
version 5 behaviour; a part that must change one of them coordinates through this page. The worker and the mesh and solve part meet
at PLC version 2 as this page fixes it; the mesh and solve part may start from PLCs it builds itself for its tests, and Studio from
protocol 5 fixtures. Acceptance cases and their independent expected values are registered separately
from all four parts. Tests and pages whose version 5 expectations this page changes (the meshing class
of version 5 section 10, the refusal order of the heat route) are updated by the part that lands the
change, in a commit of its own that names the reason and the stage 4 cases.

## 13. Implementation notes

Notes that record how the version 6 implementation reads the rules above are added here by the
implementing parts.

- **Contact areas (protocol 5).** For each pair of bodies whose exact boxes touch, the worker first
  intersects them: an intersection above 10⁻⁹ of the smaller volume is an overlap, and the pair is
  not listed in `contacts`. Otherwise SMLib imprints each body with the other, which cuts each face
  where the other body meets it, and every piece whose interior point lies on the other body's
  boundary, with opposite outward normals, is part of the contact area. `area_mm2` is the sum of the
  exact areas of those pieces on the first body. When the two faces coincide completely, the imprint
  cuts nothing and returns no body; the worker then classifies the faces of the body itself. A face's
  `exposed_area_mm2` is its exact area minus the areas of its pieces, and reads 0 when that difference
  is within 10⁻⁹ of the face's area.
- **Reader and writer.** `workspace-cad-schema.mjs` (Studio) and
  `tools/studio_cad/document.rs` (worker) apply the same checks and the same upgrade, and give the same
  code, pointer and `params` for each document error (`tests/simcase/studio_cad_schema.cjs`). A version
  5 file is checked against the version 5 grammar first, with pointers into the file as written, then
  upgraded and checked as version 6; versions 1–4 are upgraded to version 5 first, as before.
- **Order of checks.** Keys and types come first, for the whole document in key order (workplanes,
  commands, materials, body entries, interfaces, conditions); a missing or extra value field of a
  condition is reported after its kind, so an unknown kind is `CAD_SCHEMA` at its `kind`. Then the
  identifiers, in one namespace, are checked in the order commands, workplanes, materials, conditions.
  Then the commands as in version 5 section 14, then each material's conductivity, the body entries in
  the steps of section 4, the interfaces (steps 1 and 2 of section 4 for each body in order, then the
  same body twice or a repeated pair, `CAD_SCHEMA` at `/interfaces/<i>`), and last the conditions in
  document order, each with its values and then its faces. The first failure is reported.
- **Material names.** A name is counted in code points and is refused when every character has the
  Unicode `White_Space` property (`\p{White_Space}` in Studio, `char::is_whitespace` in the worker).
- **Worker.** The worker reads every version 6 key. `prescribed_temperature` and the `kelvin` of the
  face table come from `fixed_temperature` conditions only; the other kinds are read by the mesh and the
  solve. Every face of a condition of any kind must resolve to a face of the model, else
  `CAD_REF_UNRESOLVED`, as for fixed temperatures; the faces of the other kinds are checked after the
  model is built, so on a mesh request a refusal of the meshing class comes first. An unresolved item
  of any kind blocks meshing (`CAD_UNRESOLVED`). `cad_replay.conditions` gives the faces of fixed
  temperatures only and reports an unresolved item of any kind.
- **Upgrade request.** `openphysics-cad-worker --upgrade` takes no option (an argument after it is
  refused with `CAD_WORKER` before the document is read, as an unknown option of `--plc` is), reads a
  document of version 1–6 from stdin and replies `{"ok": true, "protocol", "kernel_commit", "document"}` with the checked version 6
  document, or the refusal that a replay gives. The document's keys are written in the writer's order
  of section 1 and version 5 for every object, so the reply equals Studio's `readCadDocument` key for
  key and value for value (`tests/simcase/test_studio_cad_upgrade.py`, which also compares the
  independent oracle for version 4 and 5 files). `cad_replay.upgrade(doc)` runs it and returns
  `{ok: true, document}`; the heat route embeds that document in a record.
- **Saved results.** A `cad-steady-heat-v1` or `-v2` record is accepted only with an embedded document
  of version 2–5, the versions those records were written with; a version 6 document is embedded only
  by a `-v3` record.
- **Reading `-v3` records.** `workspace-cad-heat-record.mjs` reads the fields that the heat route
  writes: `versions` holds exactly `cad_kernel`, `cad_protocol`, `plc` (the PLC version), `adapter`,
  `meshloom`, `meshloom_kernel`, `galerkin` and `heat_adapter` 3; `mesh` holds the mesh statistics
  and is checked only for its node and tetrahedron counts. The embedded document is a valid version 6
  document without unresolved items whose every body has a material. `outward_w` keys are face
  references of the document, every face of a thermal condition among them; `conditions_w` has
  exactly the thermal conditions, each the sum of its faces' rates within 10⁻⁹ of the sum of their
  magnitudes; `interfaces` keys are contact tags of two bodies of the model in the order of their
  `new` features, `separated` exactly when the document's `interfaces` names the pair, with a rate of
  0; `bodies` has exactly the bodies of the model, with `generated_w` 0 for a body without a heat
  source; `balance_w` is the difference of the two sums within 10⁻⁹ of their terms. With maps,
  `field.region_names` are the bodies in the order of their `new` features, the field's node count
  follows from `nodes_m` (it may exceed the mesh's after the node split), `field.boundary_faces` has
  exactly the keys of `outward_w`, and each surface face lies on one body. A record without maps has
  neither `field` nor `surface`.
- **Editing operations.** `workspace-cad-physics.mjs` holds the operations of section 7:
  `addMaterial`, `renameMaterial`, `setMaterialConductivity`, `deleteMaterial`, `setBodySettings`
  (a field set to `null` is cleared, a value equal to its default is not written, new entries follow
  the existing ones in the order of the bodies' `new` features), `setInterfaceState`, and for
  conditions `applyCondition`, `replaceCondition`, `removeConditionFaces` (by category) and
  `resolveConditionItem`. The last checks overlap within the condition's category only, unlike the
  version 5 `resolveItem`. An operation that changes nothing returns its input. A refusal that the
  reader gives points into the resulting document; an overlap refusal of an operation has the path
  `''` and the params of section 6, naming the condition that holds the face.
- **What an operation returns.** The feature operations of `workspace-cad-features.mjs` return their
  documents as in version 5. A feature edit removes the entries and interfaces of the bodies it ends
  and renames those of a renamed body. What it removed, and the conditions a replacement took faces
  from, are returned with the document by `cadOperationNotice(doc)`: `{bodies, interfaces}` or
  `{left}`, or null.
- **Run material.** `assignRunMaterial(doc, conductivity, heatSourceDensity)` is the reference of
  section 9. It takes a document of version 1–5 and refuses version 6 with `CAD_VERSION`.
**Mesh and solve (`cad_mesh.py`, `cad_heat.py`).**

- The distance `d(x, f)` of the size field is to the facets tagged with the face's reference and to
  the contact facets of every contact whose `faces` include it, so the covered part counts, as
  section 8 says.
- The expected tetrahedron count was 6.3 Σ V_b / s_b³ with the exact volumes; [version 16 section 21.3](cad_document_v16.md#213-how-the-tetrahedra-are-counted)
  gives today's terms. With `mesh_size` faces, the excess of 1/size³ over 1/s_b³ is integrated on an octree, only where a face
  lowers the size. Each cell is refined until its edge is no longer than the smallest size the field
  can take in it, the field changing by at most half the distance. Each leaf uses 2 × 2 × 2 Gauss
  points and counts for the body holding its centre (generalized winding number). On a graded box the
  estimate is within 0.25 % of the closed form.
- The mesh is cached before the node split. The split and the heat solve read the interface states
  of the run. The two traces of a separated contact are insulated faces under internal tags of the
  form `~<a>|<b>@<body>`, which are never written.
- `CAD_CONDITION_CONFLICT` is decided on the PLC before meshing. Two fixed faces meet when they share
  a PLC vertex that stays one node: faces of one body, or of bodies joined at that vertex through
  bonded contact facets, transitively.
- Heat rates come from each body's element residual, `K T − F` minus that body's flux and convection
  loads, assembled with the same P1 integrals as galerkin's. The consistent boundary flux over the
  body's fixed faces and bonded contact sides gives the fixed faces and the contacts. Flux and
  convection faces report the integral of the applied flux, and insulated faces 0.
  `bodies[].volume_mm3` is the volume of the tetrahedra solved, the volume `generated_w` uses.
- `CAD_CONDITION_OVERLAP` is also checked by the heat route itself, with `params`
  `{face, condition, kind}`, before `CAD_UNRESOLVED`.
- A run of a version 5 document is upgraded to version 6 in Python. Versions 1–4 use the worker's
  upgrade (`cad_replay.upgrade`), so the bytes are Studio's; without it such a run is refused
  with `CAD_WORKER`.
- **Sampling (PLC version 2).** The first samples are the kernel's tessellation of each
  imprinted body: edge polylines on the exact edges and, on each face that is not planar, triangles
  on the exact surface whose boundary runs along those polylines. A segment of a curved edge, or a
  side of such a triangle, that is longer than the size at its midpoint, or farther from its
  geometry than `curve_tolerance_mm`, is split at its midpoint projected onto the exact edge or
  surface (closed form for lines, circles, cylinders, cones, spheres and tori, the kernel's closest
  point otherwise), in every polyline and triangle that uses it. A triangle of a face that is not planar
  whose centroid lies farther from the surface than the curve tolerance (`curve_tolerance_mm`, else the
  default of version 9, section 7, min(0.1 mm, h)), from its foot on the face's chart, else by
  projection, also has its longest side split: on a surface curved the same way in both directions a
  triangle whose sides all lie within the tolerance can still bulge past it, as on a spindle torus at
  0.01 mm (1.04 times the tolerance before this rule, added on 2026-12-18). Every triangle is measured
  once: those there at the first refinement (the kernel's tessellation, or a lattice piece's
  triangles), then each new one. Since `deviation_mm` measures the same points (each side's midpoint
  and the centroid), it is at most the curve tolerance whenever the sampling settles. The reported value
  uses the same foot as refinement, recomputed after a sample is moved (MQ8 reported 1.002 times the
  tolerance from a stale foot before 2026-12-18). A vertex of one body that lies on
  another body's edge, on its exact curve, is inserted into that edge, so coincident edges are one
  sampled edge. `deviation_mm` is measured at the side midpoints and centroids and as each side's
  chord sagitta, which is exact at the midpoint on cylinders and spheres and found by a search
  along the side on cones and tori. Measured so, it can be smaller than the largest distance over a
  triangle's interior (a known limit: on a ball of radius 5 at h 2 without a tolerance, 8.97e-2
  reported against 9.21e-2 found by dense sampling). A triangle that does not turn about the surface's outward
  normal at its centroid, more than 300,000 triangles on curved faces, or a segment too short to
  split is `surface`. The mesher requires a facet's points to lie exactly in one plane on the
  doubles, so on a plane normal to a coordinate axis every vertex takes the plane's coordinate;
  planar faces on other planes are not made exactly coplanar, and one that is not is `surface`.
  Two triangles of one curved face whose four points form a convex quad in one plane, or nearly
  (as between two rows of samples on a cylinder or two circles on a surface of revolution), are
  replaced by four triangles about the quad's centre projected onto the surface: a mesher that must
  keep a locked diagonal of such a cocircular quad leaves a flat tetrahedron on it. On a contact
  area this is done only when the four triangles all have a shape quality (4√3 · area / sum of
  squared sides) of at least 0.5; the mesher could not recover thinner fans there. Inside one curved
  face or contact area, a side whose two opposite angles add up to more than 180° is replaced by the
  other diagonal of its two triangles (a Lawson flip), when both new triangles still turn about the
  outward normal: such a side is not Delaunay, and a mesher that must keep it locked recovers it
  with a point on it that it cannot move afterwards (on a sphere near its poles). Sides on sampled
  edges are not flipped, and neither is a side whose new diagonal the splitting would divide again:
  one longer than the size at its midpoint or, with a curve tolerance, one whose midpoint lies farther
  than the tolerance from the surface (from its foot on the face's chart, or by the face's sagitta
  where there is no foot); such a flip only hands the splitting a side whose new sample opens the
  next flip, a chain that advances one step per round and need not end within the round limit.
  This was the cause of case X3b, NIST CTC-05 replayed at h 2 mm, whose chain of flips and splits
  did not settle within the 8 rounds; the limit itself is unchanged (added on 2026-12-18).
  Splitting, sharing, flipping and the fans above repeat until none changes
  anything, at most 8 rounds; a face still changing then is `surface`. A region's seed
  lies inside the exact body and inside the body's facets (their winding number about it is 1).
  Holes: the facets outside contact areas fall into closed surfaces joined by shared sides; a surface
  whose winding number is -1 about a point just off one of its faces, on its outward side, bounds a
  cavity (an outer surface gives 0). That point, a face's interior point stepped along its outward
  normal, is the cavity's hole when every body classifies it as outside and every body's facets wind
  0 about it.
  The worker reads `mesh_size` conditions since version 16 section 23. A body's `mesh_size` it does not read: the
  size of its curved faces is `h`.
