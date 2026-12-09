# CAD document version 6: materials, interfaces, meshing every model, steady heat

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v6.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 5](cad_document_v5.md)

**Status: planned contract.** This page is the contract for the fourth stage of Studio CAD:
meshing and steady heat on every model that version 5 can build. Studio and the CAD worker do not
read or write version 6 yet. The tracks of section 12 implement it, and the acceptance cases are
registered apart from them. A later change may amend this page. The amending change must edit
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
  sampled on their exact surface (worker `--plc` version 2);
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
    {"id": "cond10", "kind": "fixed_temperature", "kelvin": 400,
     "faces": ["body3/extrude2/sketch1/start"], "unresolved": []},
    {"id": "cond11", "kind": "convection", "coefficient": 10, "ambient_kelvin": 300,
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
its default, so that saving is byte-stable.

## 2. Identifiers

Version 5 section 2 applies. Materials take the prefix `mat`; their IDs come from `next_id` like every
other ID. A body is named by the ID that its `new` feature gave it (version 5 section 6).

## 3. Units

Version 5 section 3 applies to lengths and angles. In addition:

- `bodies[].mesh_size` and the `size` of a `mesh_size` condition are lengths in the document unit,
  10⁻⁵–10⁶ mm after conversion. A unit change scales them like every other length.
- Physical values are in fixed SI units, whatever the document unit, and a unit change leaves them
  unchanged: thermal conductivity in W/(m·K), heat source density in W/m³, convection coefficient in
  W/(m²·K), heat flux in W/m², temperatures in K.

| Field | Unit | Range |
|---|---|---|
| `thermal_conductivity` | W/(m·K) | (0, 10⁵] |
| `heat_source_density` | W/m³ | [0, 10¹²], default 0 |
| `coefficient` (convection) | W/(m²·K) | (0, 10⁶] |
| `ambient_kelvin`, `kelvin` | K | [1, 2000] |
| `flux` | W/m², positive into the solid | finite, \|flux\| ≤ 10⁹ |

A value out of range is `CAD_SCHEMA` at its path.

## 4. Materials and body settings

**Materials.** `materials` lists `{"id", "name", "thermal_conductivity"}`. `name` is 1–80 characters
of text that is not only white space; names need not be unique. A material need not be used.

**Body settings.** `bodies` lists at most one entry per body, `{"body", "material"}` with optional
`heat_source_density` and `mesh_size`:

- `body` must be made by an earlier `new` feature (else `CAD_ID_UNKNOWN` at `/bodies/<i>/body`) and
  not consumed by a `boolean` (else `CAD_FEATURE_ORDER` at `/bodies/<i>`, with `params`
  `{"body", "consumed_by"}` as in version 5 section 6). A second entry for the same body is
  `CAD_SCHEMA` at the second entry.
- `material` must name a material of `materials` (else `CAD_ID_UNKNOWN` at `/bodies/<i>/material`).
- `heat_source_density` is a uniform volumetric source in the whole body.
- `mesh_size` caps the element size in the body (section 8).

A body of the model with no entry can be modelled, saved and meshed, but the heat solve refuses it
with `CAD_MATERIAL_MISSING` and `params.body` (section 9). These checks read the document alone, so
Studio and the worker refuse alike.

## 5. Interfaces between bodies

Two bodies of the model **touch** where a face of one and a face of the other lie on the same
surface with opposite outward normals and overlap over an area (the contact area). Bodies that share
only an edge or a point do not touch. Bodies whose volumes overlap are refused for meshing (section
8). Whether two bodies touch is decided by the worker from the geometry; it is not stored.

Each pair of touching bodies has a state:

- **bonded** (the default): heat passes through the contact area, and the temperature is continuous
  across it. The mesh shares nodes on the contact area.
- **separated**: no heat passes through the contact area; each side is insulated there. The mesh has
  coincident nodes on the two sides that are not shared.

`interfaces` lists the pairs that are not bonded: `{"bodies": [<a>, <b>], "state": "separated"}`.
Each body is checked as in section 4. The two bodies differ; a pair appears at most once in either
order (else `CAD_SCHEMA`). An entry for two bodies that do not touch in the current model is kept and
has no effect, so a dimension change that parts two bodies and joins them again keeps the user's
choice. Heat never passes between bodies that do not touch, whatever their state.

**Covered parts of faces.** A contact area is not on the outer boundary. The part of a face that is
not in any contact area is its **exposed part**. A thermal condition (section 6) applies to the
exposed part of each of its faces, and the result reports the heat rate through that part. A thermal
condition that names a face with no exposed part is refused when meshing or solving with
`CAD_CONDITION_INTERFACE` and `params.face`; the model stays editable. A `mesh_size` condition
applies to the whole face, including its covered part.

## 6. Conditions

A condition is `{"id", "kind", <value fields>, "faces", "unresolved"}` as in version 4 section 6.
Version 6 has four kinds:

| Kind | Value fields | Meaning |
|---|---|---|
| `fixed_temperature` | `kelvin` | the temperature on the exposed part of the faces |
| `convection` | `coefficient`, `ambient_kelvin` | heat flux `coefficient × (ambient_kelvin − T)` into the solid |
| `heat_flux` | `flux` | a uniform heat flux into the solid (negative: out of it) |
| `mesh_size` | `size` | the element size on the faces (section 8) |

The first three are **thermal conditions**. A face without a thermal condition is insulated.

- **Overlap.** A face may appear in at most one thermal condition and in at most one `mesh_size`
  condition. A document that breaks this is refused with `CAD_CONDITION_OVERLAP` and `params.face`,
  and an editing operation that would break it is refused and leaves the document unchanged.
- **One value for a selection.** Applying a value of one kind to a selection follows version 4
  section 6, with "a condition" read as "a condition of the same kind". A selection that holds a face
  of a thermal condition of another kind is refused with `CAD_CONDITION_OVERLAP`; the user removes
  those faces from their condition first. Studio may offer the removal and the new value as one
  action, which is then one history entry.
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
  entry names is refused with `CAD_FEATURE_IN_USE` and `params.material`;
- set the material, heat source density or mesh size of a selection of bodies (one entry per body,
  created when missing);
- set the state of a pair of touching bodies;
- apply or remove a condition of any kind on a selection of faces (section 6).

Feature edits keep `bodies` and `interfaces` consistent in the same history entry:

- an edit that makes a body consumed (adding or moving a `boolean`, or changing a `new` feature's
  `operation`) removes that body's entry and the interfaces that name it, and Studio says which
  material assignment it removed;
- deleting the `new` feature that makes a body removes that body's entry and its interfaces;
- undo restores them with the rest of the document.

## 8. Meshing every model

**Class.** Every model that replays can be meshed: one or several bodies, faces of every surface kind
of version 5 section 7, and faces with any number of loops. A model is refused before meshing, after
`CAD_UNRESOLVED`, with `CAD_MESH_UNSUPPORTED` and `params.reason`:

- `overlap`: the volumes of two bodies overlap (`params.bodies`); the user joins, cuts or moves them;
- `contact`: two bodies touch on a face of surface kind `other`, whose contact area this version
  cannot compute (`params.bodies`);
- `surface`: the worker cannot sample a face within the tolerance below (`params.face`, the face's
  reference or its `?<body>/<n>` tag).

When several apply, the first in that order is given. The refusal is not an error in the model, so
the model stays editable and savable.

**Sizes.** The target element size at a point x of body b is

`size(x) = min(h, mesh_size(b), min over mesh_size faces f of (size_f + d(x, f) / 2))`

where `h` is the run's target size in mm, `mesh_size(b)` the body's (absent: no cap), `size_f` the
`size` of the `mesh_size` condition on face f and `d(x, f)` the distance from x to that face. Sizes in
the document unit are converted to millimetres first. A size field that would exceed the element
limit is refused with `CAD_MESH_LIMIT`, as now.

**Curved faces and edges.** The `--plc` request carries `h_mm` and, optionally,
`curve_tolerance_mm`, which must be positive and at most `h_mm`. The worker samples every curved edge
into segments and every face that is not planar into triangles whose vertices lie on the exact edge
or surface, so that:

- no segment or triangle edge is longer than the size at its midpoint;
- when `curve_tolerance_mm` is given, no point of a segment or triangle is farther than it from the
  exact curve or surface (the chord deviation);
- an edge is sampled once, and both faces that use it, and both bodies that touch along it, use the
  same samples.

The triangles of a curved face are **locked**: the mesher adds no point to them or their edges
(`locked_facets` of `meshloom.generate3d`), so every boundary node of a curved face lies on its exact
surface. A planar face is one facet with all its loops, the outer loop first; its curved edges carry
their samples and the mesher may add points to it.

Without a tolerance the chord deviation follows from the size alone, about `size² / (8ρ)` for a radius
of curvature ρ, so the geometric error shrinks with the square of the size, as the P1 error does,
and mesh convergence studies keep their order. A tolerance that binds caps the deviation at a coarse
size, and the geometric error then shrinks only in proportion to the tolerance. The worker reports the
deviation it reached (`curved` below).

**Contact areas.** For each pair of touching bodies the worker computes the contact area and imprints
its outline on the facets of both faces, in the PLC only: the model's faces, references and face
tables do not change. The contact area becomes facets shared by the two bodies.

**PLC version 2.** The worker's `--plc` reply holds, besides the protocol 4 `bodies`:

```json
"plc": {"version": 2, "vertices_mm": [[x, y, z]], "facets": [[[0, 1, 2]]], "tags": ["body3/extrude2/sketch1/start"],
        "locked": [5, 6], "regions": [{"body": "body3", "seed_mm": [x, y, z]}],
        "contacts": [{"bodies": ["body3", "body7"], "tag": "~body3|body7", "area_mm2": 600}],
        "curved": [{"tag": "body3/hole4/sketch3/wall/p5", "deviation_mm": 0.0012}]}
```

- `facets[i]` is a list of loops of vertex indices, the outer loop first; `tags[i]` names it. A facet
  of a face's exposed part is tagged with the face's reference, or `?<body>/<n>` for a face without
  one (version 5 section 10); a face may have many facets with its tag. A facet of a contact area is
  tagged `~<a>|<b>`, a and b in the order in which their `new` features appear in `commands`.
- `locked` lists the indices of the facets of curved faces.
- `regions` gives one point strictly inside each body, in the order of `bodies`.
- `contacts` lists every touching pair with its tag and the exact contact area, integrated over the
  exact surfaces as face areas are.
- `curved` lists every curved face by its tag with the largest distance from a point of its triangles
  to its exact surface (`deviation_mm`), measured by the worker.

**Checks after meshing.** The mesh is accepted only when every tetrahedron has positive volume, every
region and tag is present, and the measures agree with the model:

- the volume of each body's tetrahedra differs from the body's exact volume by at most
  `10⁻⁶ × V + Σ A_f × d_f`, summed over the body's curved faces f with exact area `A_f` and
  `deviation_mm` `d_f`;
- the area of each face's boundary triangles (exposed part plus covered part) differs from its exact
  area by at most `10⁻⁶ × A` for a planar face and `10⁻² × A` for a curved one;
- the area of each contact tag differs from `area_mm2` by at most the same bounds.

A failed check is refused with `CAD_MESH_QUALITY` and `params` `{"reason", "body", "face"}` (`reason`
one of `orientation`, `missing`, `volume`, `area`; `face` only for an area). These are bounds for
accepting a mesh, not accuracy targets; the acceptance cases set their own.

**Mesh key.** A mesh is reused when its key matches. The key covers the versions (kernel, protocol,
PLC, adapter, meshloom), the settings (`h_mm`, `curve_tolerance_mm` when given, quality, alpha), the PLC, the
body mesh sizes and the `mesh_size` conditions with their faces, and the set of separated pairs. It
does not cover materials, heat sources or the values and faces of thermal conditions, so changing
only those solves again on the same mesh.

## 9. The steady heat solve and its result

**Inputs.** The solve takes from the document the material and the heat source density of each body,
the thermal conditions and the interface states, and from the run `h_mm` and `curve_tolerance_mm`
when given.
For a version 6 document a run request that also carries a conductivity or a heat source density is
refused with `CAD_SCHEMA` at that request field, so the document is the only source.

**Order of refusals.** `CAD_UNRESOLVED`, then `CAD_MESH_UNSUPPORTED`, then `CAD_CONDITION_OVERLAP`,
then `CAD_CONDITION_INTERFACE`, then `CAD_MATERIAL_MISSING`, then `CAD_HEAT_ANCHOR`; the first one that
applies is given, and each names the first offending item in document order.

**Anchors.** Bodies joined by bonded contact areas form a thermal group. Each group needs at least one
exposed face with a `fixed_temperature` or `convection` condition, else the solve is refused with
`CAD_HEAT_ANCHOR` and `params.bodies` (the group's bodies in document order).

**Equation.** On each body, `−div(k grad T) = q` with the body's conductivity k and heat source
density q; fixed temperature, convection and heat flux on the exposed parts of the faces of their
conditions; insulated elsewhere, including the covered parts of separated pairs. Tetrahedra are
linear (P1), as in version 4.

**Result record.** A run saves `{"result": "cad-steady-heat-v3", "run", "document", "settings",
"mesh_key", "mesh", "versions", "values", "maps", "field", "surface"}` like the version 5 record, with:

- `settings`: `h_mm`, and `curve_tolerance_mm` when given (no conductivity: it is in the document);
- `versions`: those of the mesh key, `galerkin`, and `heat_adapter: 3`;
- `values`:
  - `outward_w`: per face reference, the heat rate out of the solid through its exposed part (W);
  - `conditions_w`: per condition ID, the sum over its faces;
  - `interface_w`: per contact tag `~<a>|<b>`, the heat rate from a to b (zero when separated);
  - `bodies`: per body, `generated_w`, `volume_mm3`, `minimum_k` and `maximum_k`;
  - `balance_w`: the sum of all `outward_w` minus the sum of all `generated_w`, which is zero up to
    the solver's precision;
- `field.boundary_faces`: as in version 5, one entry per face reference for its exposed part; internal
  tags (`?…`, `~…`) are never written.

**History.** A result belongs to the document it embeds. When the document's geometry, mesh settings
or physics change, Studio keeps earlier results as history, marked as computed from an earlier
document, and never shows them as the result of the current one.

## 10. Refusal codes

The version 5 section 11 codes apply. New and changed codes:

| Code | Meaning |
|---|---|
| `CAD_MESH_UNSUPPORTED` | `params.reason` is now `overlap`, `contact` or `surface` (section 8); `bodies`, `curved` and `inner_loop` are no longer given |
| `CAD_MESH_QUALITY` | a mesh that fails the checks of section 8; `params` `{reason, body, face}` |
| `CAD_MATERIAL_MISSING` | the heat solve of a model with a body that has no material; `params.body` |
| `CAD_CONDITION_INTERFACE` | a thermal condition on a face with no exposed part; `params.face` |
| `CAD_HEAT_ANCHOR` | gains `params.bodies`, the thermal group without an anchor |
| `CAD_CONDITION_OVERLAP` | also for two thermal conditions or two `mesh_size` conditions on one face |
| `CAD_FEATURE_IN_USE` | also for deleting a material in use; `params.material` |

A change that adds a code adds it to this table in both languages.

## 11. Compatibility

- **Reading.** Readers accept versions 1–6. Versions 1–4 are upgraded to version 5 as in version 5
  section 12, then version 5 to version 6: `version` becomes 6, and `materials`, `bodies` and
  `interfaces` are added as `[]`. Commands, references, conditions, IDs and `next_id` are unchanged.
- **Saving** writes version 6. An upgraded file replays with the same measures, references and
  conditions as the original. It meshes, and solves once its bodies have materials.
- **Older Studio builds** read at most version 5 and refuse version 6 with `CAD_VERSION_NEWER`.
- **Saved results** of kinds `cad-steady-heat-v1` and `-v2` keep their embedded document and their
  settings. Recomputing one upgrades the document in memory and gives its one body a material with
  the saved `conductivity` and the saved heat source density, so the recomputed values match.

## 12. Who changes what

| Track | Owns | Delivers |
|---|---|---|
| A — schema and editing | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, `workspace-cad-features.mjs`, `workspace-cad-boundaries.mjs`, a new `workspace-cad-physics.mjs`, `tools/studio_cad/document.rs`, `cad_replay.py` input checks, `workspace-cad-heat-record.mjs` | Version 6 read, validate and save; the upgrade from version 5; sections 3–7 in the document: materials, body entries, interfaces, condition kinds and overlap, the operations of section 7 with their refusals; reading `-v3` records |
| B — worker PLC | a new `tools/studio_cad/plc.rs`, the `for_mesh` branch of `features.rs`, `faces.rs` `mesh_reason` | `--plc` version 2: sampling of curved edges and faces, facets with holes, several bodies with seeds, contact areas and their imprint, `overlap`, `contact` and `surface` refusals |
| C — mesh and solve | `cad_mesh.py`, `cad_heat.py`, and the shared helpers of `thermal3d.py` they use | Multi-region meshing with the size field and locked facets; node splitting on separated contact areas; the checks and `CAD_MESH_QUALITY`; materials, sources, convection and flux per body and face; anchors; the `-v3` record and the mesh key; recomputing v1 and v2 records |
| D — Studio | `workspace-cad-panel.mjs`, `workspace-cad-heat.mjs`, `workspace-cad-mesh.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, the CAD wiring in `workspace-model3d-view.mjs`, a new `workspace-cad-materials.mjs` | Materials and body settings, interface states, condition kinds and mesh sizes on faces, results per face, condition, interface and body, history of earlier results, the new refusals in English and Korean |

`workspace-cad-changes.mjs`, `workspace-cad-history.mjs` and `workspace-cad-selection.mjs` keep their
version 5 behaviour; a track that must change one of them coordinates through this page. B and C meet
at PLC version 2 as this page fixes it; C may start from PLCs it builds itself for its tests.
Acceptance cases and their independent expected values are registered separately from all four
tracks.

## 13. Implementation notes

Notes that record how the version 6 implementation reads the rules above are added here by the
implementing tracks.
