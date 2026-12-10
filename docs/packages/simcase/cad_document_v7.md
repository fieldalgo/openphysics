# CAD document version 7: STEP import and export, fillets, chamfers and face edits

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v7.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 6](cad_document_v6.md)

**Status: planned contract (draft).** This page is the contract for the first part of the fifth stage
of Studio CAD (5a): reading and writing STEP, and the first edits of any body, imported or built.
Studio and the CAD worker do not read or write version 7 yet. The tracks of section 12 implement it,
and the acceptance cases are registered apart from them. A later change may amend this page. The
amending change must edit this page, its Korean counterpart and the affected tests together.

Version 7 extends [version 6](cad_document_v6.md). It keeps the version 6 materials, body entries,
interfaces, conditions, meshing and heat solve, and through version 6 the version 5 sketches, features,
face sources, references, change records and editing operations and the version 4 identifiers, units,
transfer rule and undo rules. Where this page does not restate a rule, the version 6 section applies
unchanged. Version 7 adds:

- STEP files kept inside the document, and an `import` feature that makes one body from one solid of
  such a file, with its faces referenced by their STEP face entity;
- export of the model's bodies to a STEP file (AP242), outside the document;
- edge references, and `fillet` and `chamfer` features of constant radius or distance;
- `offset_faces` and `delete_faces` features, the first direct edits of a face of any body;
- import diagnostics and repair, and the refusals that name what a file or an edit cannot do;
- meshing of planar faces on any plane (version 6 refuses most planes that are not normal to an axis).

Shells, sweeps, lofts, patterns, drafts, replacing the file of an import, assembly constraints,
transient heat, Joule heating and structures are not in this version.

The STEP reader and writer are those of the kernel that the worker pins (SolidCore `solidcore-step`
in SolidCraft v0.55.0, `021f71592a29056834e713a49926b41980b15825`), written from the public standard
and under permissive licences. SolidCore states that its API is experimental; the coverage of section 4
is what this version supports, whatever more the kernel reads.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 7,
  "name": "Bracket",
  "unit": "mm",
  "next_id": 9,
  "files": [
    {"id": "file1", "name": "bracket.step", "sha256": "…", "bytes": 48211, "text": "ISO-10303-21;\n…"}
  ],
  "workplanes": [],
  "commands": [
    {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 187, "occurrence": []},
    {"op": "fillet", "id": "fillet4", "body": "body3", "radius": 2,
     "edges": [{"id": "e5", "faces": ["body3/import2/face/31", "body3/import2/face/58"]}]},
    {"op": "offset_faces", "id": "offset6", "body": "body3", "distance": 1.5,
     "faces": ["body3/import2/face/102"]}
  ],
  "materials": [{"id": "mat7", "name": "Aluminium", "thermal_conductivity": 167}],
  "bodies": [{"body": "body3", "material": "mat7"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc8", "kind": "fixed_temperature", "kelvin": 350,
     "faces": ["body3/fillet4/round/e5"], "unresolved": []}
  ]
}
```

`files` is required, written after `next_id` and before `workplanes`, and is `[]` when empty. The keys
are written in the order shown. Readers refuse unknown keys at every level and a `version` newer than
they support (`CAD_VERSION_NEWER`), as in version 6. Saving stays byte-stable: a file's `text` is
written back exactly as it was read.

## 2. Identifiers

Version 6 section 2 applies. Files take the prefix `file`; the features `import`, `fillet`, `chamfer`,
`offset` (for `offset_faces`) and `delete` (for `delete_faces`); each edge entry of a fillet or a
chamfer takes the prefix `e`. All take their IDs from `next_id`.

## 3. Files

A file entry is `{"id", "name", "sha256", "bytes", "text"}`:

- `text` is the whole STEP file as read, a string. The file must be valid UTF-8 (STEP Part 21 is
  written in a 7-bit alphabet, so every conforming file is); another file is refused on adding with
  `CAD_IMPORT` `encoding`.
- `bytes` is the length of the UTF-8 encoding of `text`, at most 20 971 520 (20 MiB); a larger file is
  refused on adding with `CAD_IMPORT` `size`, `params` `{"bytes", "limit"}`.
- `sha256` is the lowercase hexadecimal SHA-256 of that encoding. A document whose `sha256` or `bytes`
  does not match its `text` is refused on reading with `CAD_IMPORT` `hash` at `/files/<i>`, so a hand
  edit of the text cannot pass silently.
- `name` is the file name the user chose, for display only (1–255 characters).

A file is never edited: every change to the imported shape is a feature. A file that no `import` names
is removed in the same history entry as the last such feature (adding a file and importing from it are
also one entry). The document unit does not apply to a file: STEP carries its own length unit
(section 4).

## 4. The import feature and the STEP coverage

`{"op": "import", "id", "file", "body", "item", "occurrence"}` makes the new body `body` from one solid
of the file. `item` is the STEP entity number of the solid (`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`,
or the solid the reader makes of a `FACETED_BREP` or a closed `SHELL_BASED_SURFACE_MODEL`), the
`source_item` the worker lists for it. `occurrence` is the list of assembly occurrence names from the
root product to the part that holds the solid, empty for a part without an assembly; it chooses one
placement when the part occurs several times. The body is placed by the file's placements along that
path. An import is a `new` feature: no `operation` field, and the body must not exist before it.

**Coverage.** Version 7 supports what the kernel reads of AP203, AP214 and AP242 (editions 1–4):
planar, cylindrical, conical, spherical and toroidal surfaces, B-spline and rational B-spline surfaces,
surfaces of revolution and of linear extrusion, trimmed and offset surfaces, lines, conics and B-spline
curves; length units of metres with SI prefixes and conversion-based units (inches); placements
(`AXIS2_PLACEMENT_3D`) and assembly occurrences (`NEXT_ASSEMBLY_USAGE_OCCURRENCE` with
`ITEM_DEFINED_TRANSFORMATION` or mapped items). Coordinates are converted to millimetres by the file's
unit, so a body measures the same whatever the document unit is. Not supported: edges given only by
parameter-space curves, offsets of a spline that the kernel cannot certify, transformations that
mirror or scale, and validation properties as input (they are read only for the diagnostics below).

**Adding an import.** Studio sends the file to the worker's `--step-list` request (section 10), which
answers with the solids of the file: for each, `item`, `occurrence`, `name`, `closed`, `faces`, the
measures of the placed solid (volume, area, bounding box in mm) and the file's own validation
properties when present, plus the file's schema, originating system and the reader's warnings. The user
picks one or more solids; each becomes one `import` command, in the order listed, in one history entry.

**Refusals.** An import that cannot make a closed, valid solid is refused with `CAD_IMPORT` at
`/commands/<i>` and `params.reason`:

| Reason | When | Extra `params` |
|---|---|---|
| `read` | the reader rejects the file (syntax, unsupported schema construct, a limit of the reader) | `message` |
| `empty` | the file has no solid | |
| `item` | `item` and `occurrence` name no solid of the file | `item`, `occurrence` |
| `open` | the solid is not closed: the reader left faces out | `left_out` (the STEP face numbers), `message` |
| `invalid` | the solid fails the kernel's validity check, and repair (below) does not make it valid | `checks` (the failing checks' names) |
| `encoding`, `size`, `hash` | section 3 | |

**Repair.** When the solid read fails the validity check, the worker runs the kernel's `repair` with
its default options once. A repaired solid that is valid is accepted and the reply lists what repair
did (`repaired`); Studio shows it with the import. Repair is part of the replay, so the same file
gives the same body on every replay and on every machine that runs the pinned worker.

## 5. Face references of imported and edited bodies

The grammar of version 5 section 7 is extended:

| Feature | Reference | Source (worker protocol 6) |
|---|---|---|
| import | `<body>/<import>/face/<n>`, n the STEP entity number of the face (`ADVANCED_FACE` or `FACE_SURFACE`) | `<import>/face/<n>` |
| fillet | `<body>/<fillet>/round/<edge ID>` | `<fillet>/round/<edge ID>` |
| chamfer | `<body>/<chamfer>/bevel/<edge ID>` | `<chamfer>/bevel/<edge ID>` |

`offset_faces` and `delete_faces` make no faces of their own. The version 5 rules then apply unchanged:
a face keeps its sources through later features by the kernel's exact face history; a face made new by
an operation has none (such as the blend of a corner where three rounds meet); a face has a reference
only when it has exactly one source and no other face carries it. **So the seam pieces of one STEP face
are ambiguous**: the kernel may cut a closed STEP face (a full cylinder) into pieces that share its
entity number, and those pieces are listed in `unresolved_sources` and cannot take a condition, as the
pieces of a split face cannot in version 5. Where the kernel reports no exact history for a fillet,
chamfer or face edit, the worker refuses the feature with `CAD_WORKER` `history`, as in version 5.

## 6. Edge references

A fillet or chamfer names its edges by the faces that meet there, never by a kernel index or a point:
an edge entry is `{"id", "faces": [<face reference>, <face reference>]}`, two distinct references in
document order of their features (ties by string order). The edge is **the edge shared by the two
faces**, looked up in the model built by the commands before the feature:

- a face reference that does not resolve there is refused with `CAD_REF_UNRESOLVED` at
  `/commands/<i>/edges/<j>/faces/<k>`, as a workplane's `on_face` is in version 5;
- two faces that share no edge, or more than one, are refused with `CAD_EDGE` at
  `/commands/<i>/edges/<j>`, `params.reason` `none` or `several` (`params.count`). Faces meeting
  along several edges are filleted by selecting another pair, or in a later version;
- an edge must lie on the feature's `body` (`CAD_EDGE` `body`).

An edit that renames a body rewrites the `<body>` part of the edge references in the same history
entry, as it does for conditions, interfaces and workplanes. An edit after which an edge reference no
longer resolves is refused, and the last valid model is kept (version 5 section 9); the user edits or
deletes the fillet first. A fillet or chamfer refers to the features of its edge faces, so deleting one
of them is `CAD_FEATURE_IN_USE` while the fillet stays.

## 7. Fillet, chamfer and face edit features

| Command | Fields | Effect |
|---|---|---|
| `fillet` | `body`, `radius`, `edges` | rounds each edge with a constant `radius` (a length, 10⁻³–10³ mm). All edges in one kernel call, so rounds that meet at a corner blend there |
| `chamfer` | `body`, `distance`, `edges` | bevels each edge with an equal `distance` on both faces (a length, 10⁻³–10³ mm) |
| `offset_faces` | `body`, `distance`, `faces` | moves each face along its outward normal by `distance` (signed length, nonzero, `|distance|` 10⁻³–10³ mm; negative moves into the material); neighbouring faces extend or trim to meet it |
| `delete_faces` | `body`, `faces` | removes the faces and closes the gap by extending the neighbouring faces (for example deleting the wall and floor of a hole fills the hole) |

`edges` and `faces` hold at least one entry and no entry twice (`CAD_SCHEMA`). Each feature changes
its `body`, which must exist. The kernel result must be one connected closed solid. Refusals, at
`/commands/<i>` with `params.reason`:

| Code | Reason | When |
|---|---|---|
| `CAD_FILLET` | `too_large` | the radius does not fit the faces around an edge; `params.max_mm` is the largest radius the kernel finds that works, or `null` |
| `CAD_FILLET`, `CAD_CHAMFER` | `kernel` | the kernel refuses the blend; `params.message` |
| `CAD_FACE_EDIT` | `kernel` | the kernel cannot move or delete the faces; `params.message` |
| all three | `empty`, `disconnected` | the result is empty or falls into pieces, as for version 5 booleans |

**Change records.** Version 5 section 7 applies. A fillet keeps the two faces of each edge
(`Modified`), so their conditions stay; its rounds are new faces with new references and no condition.
An offset or a delete keeps the moved and the extended faces with their sources. A face that a
`delete_faces` removes has no successor, so a condition on it becomes `unresolved` with reason
`deleted` (rule 2), and the user reselects; nothing is moved silently onto a neighbour.

**Dragging faces.** A drag on a face of an imported body, or on any face whose version 5 drag is not
defined, creates an `offset_faces` feature for that face on release (or edits the `distance` of the
last feature when it is an `offset_faces` of that face alone): one history entry. Version 5 drags are
unchanged.

## 8. Meshing

Version 6 section 8 applies to every body, imported or built, with two changes:

- **Planar faces on any plane.** A planar face whose points are not exactly coplanar on the doubles is
  no longer refused with `CAD_MESH_UNSUPPORTED` `surface`. The worker samples it into locked triangles
  on its exact plane, as it does a curved face, so the mesher adds no point to it; its `deviation_mm`
  is reported with the curved faces. A planar face whose points are exactly coplanar stays one facet,
  as in version 6.
- **Surfaces of kind `other`.** Faces on B-spline, revolved, extruded, trimmed and offset surfaces are
  sampled by projecting onto the exact surface through the kernel, as version 6 already does for kind
  `other`. A face the worker cannot sample stays `CAD_MESH_UNSUPPORTED` `surface`.

The mesh key of version 6 section 8 is unchanged in form. It hashes the PLC, so it changes with any
edit of the shape, and an imported body's key is the same on every machine that runs the pinned worker.

## 9. Export

Studio exports the bodies of a model that replays to one STEP file through the worker's
`--step-export` request (section 10): AP242, millimetres, one `MANIFOLD_SOLID_BREP` per body named by
its body ID, each face named by its reference when it has one (no name otherwise). Export does not
change the document and is not a history entry. A model that does not replay is not exported. A body
that the kernel cannot write is refused with `CAD_EXPORT` `kernel` and `params.body`. Reading an
exported file back gives bodies with the same measures within the acceptance tolerances; the face
references of the read-back bodies are new (`face/<n>`), and the names are shown for orientation only.

## 10. Worker protocol 6

Protocol 6 keeps the protocol 5 reply and adds:

- a model reply lists, per body, `import` (`{"file", "item", "occurrence", "repaired"}`) for an
  imported body, and the face table's `surface` gains `bspline` for faces on B-spline and rational
  B-spline surfaces (`other` remains for revolved, extruded, trimmed and offset surfaces);
- `--step-list`: input `{"protocol": 6, "text"}`, reply `{"schema", "system", "warnings", "solids"}` as
  section 4 lists, or a `CAD_IMPORT` refusal;
- `--step-export`: input the document, reply `{"text", "sha256", "bytes"}` or a refusal;
- the refusals of sections 4, 6 and 7.

Studio checks protocol 6 and the pinned kernel revision, as before. The file text reaches the worker in
the request: the worker reads no path.

## 11. Refusal codes and compatibility

The version 6 codes apply. New codes:

| Code | Meaning |
|---|---|
| `CAD_IMPORT` | a file or an import that cannot be used; `params.reason` `encoding`, `size`, `hash`, `read`, `empty`, `item`, `open` or `invalid` (sections 3 and 4) |
| `CAD_EDGE` | an edge entry whose faces share no edge or several, or whose edge is not on the feature's body; `params.reason` `none`, `several` or `body` |
| `CAD_FILLET` | a fillet that the kernel refuses; `params.reason` `too_large`, `kernel`, `empty` or `disconnected` |
| `CAD_CHAMFER` | a chamfer that the kernel refuses; `params.reason` `kernel`, `empty` or `disconnected` |
| `CAD_FACE_EDIT` | an `offset_faces` or `delete_faces` that the kernel refuses; `params.reason` `kernel`, `empty` or `disconnected` |
| `CAD_EXPORT` | a body that the STEP writer refuses; `params.body` |

`CAD_MESH_UNSUPPORTED` `surface` is no longer given for a planar face that is not exactly coplanar
(section 8). A change that adds a code adds it to this table in both languages.

- **Reading.** Readers accept versions 1–7. A version 6 file is checked against the version 6 grammar
  first, then upgraded: `version` becomes 7 and `"files": []` is inserted after `next_id`. Nothing
  else changes. Versions 1–5 are upgraded to version 6 first, as in version 6 section 11.
- **Saving** writes version 7. An upgraded file replays with the same measures, references, conditions
  and mesh key as the original.
- **Older Studio builds** read at most version 6 and refuse version 7 with `CAD_VERSION_NEWER`.
- **Saved results** keep their embedded document at the version it had. A result of a version 7
  document embeds its files, so it recomputes without the original STEP file.

## 12. Who changes what

| Track | Owns | Delivers |
|---|---|---|
| A — schema and editing | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, `workspace-cad-features.mjs`, `tools/studio_cad/document.rs`, in `cad_replay.py` `check_document` | Version 7 read, validate and save; the upgrade from version 6; files with their hash and size checks; the new commands and edge entries with their schema refusals; body renames in edge references; adding an import with its file in one entry and removing an unused file; `CAD_FEATURE_IN_USE` through edge faces |
| B — worker | a new `tools/studio_cad/step.rs`, a new `tools/studio_cad/blend.rs`, the new steps of the `replay.rs` command loop and of `features.rs`, `faces.rs`, `sample.rs` and `plc.rs` | Protocol 6: `--step-list`, `--step-export`, the import step with placement, validity and repair; edge lookup by face pairs; fillet, chamfer, offset and delete steps with exact face history and the new sources; `bspline` surface kind; locked sampling of planar faces that are not exactly coplanar; the refusals of sections 4, 6 and 7 |
| C — mesh, solve and server | `cad_mesh.py`, `cad_heat.py`, `cad_replay.py` (protocol check and the new worker requests), the Studio server routes for listing and exporting STEP | Imported and edited bodies through mesh and heat; protocol 6 in Python; the list and export routes; the version 6 open item on tetrahedron counts above the independent mesher's (stage 4): its cause and a fix or a recorded limit, against a criterion registered before the change |
| D — Studio | `workspace-cad-panel.mjs`, `workspace-cad-tree.mjs`, `workspace-cad-drag.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, the CAD wiring in `workspace-model3d-view.mjs`, a new `workspace-cad-import.mjs` and `workspace-cad-edges.mjs` | File menu import and export of STEP; the solid list with measures, warnings and repair before import; edge picking in the 3D view (an edge shows its two faces); fillet, chamfer, offset and delete editing in the feature tree; drags creating offsets; the new refusals in English and Korean |

`workspace-cad-changes.mjs`, `workspace-cad-history.mjs`, `workspace-cad-selection.mjs` and
`workspace-cad-physics.mjs` keep their version 6 behaviour; a track that must change one of them
coordinates through this page. The transfer of conditions keeps one path,
`changeRecord → applyChangeRecord`. B and A meet at the edge lookup as section 6 fixes it; C may start
from STEP files and protocol 6 replies it builds for its tests, and D from protocol 6 fixtures.
Acceptance cases and their independent expected values are registered separately from all four tracks.
Tests and pages whose version 6 expectations this page changes (the `surface` refusal of inclined
planar faces) are updated by the track that lands the change, in a commit of its own that names the
reason and the stage 5 cases.

## 13. Implementation notes

Notes that record how the version 7 implementation reads the rules above are added here by the
implementing tracks.
