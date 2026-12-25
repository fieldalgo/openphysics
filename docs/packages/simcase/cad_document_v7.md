# CAD document version 7: STEP import and export, fillets, chamfers and face edits

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v7.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 6](cad_document_v6.md) · [Version 8](cad_document_v8.md)

**Status: contract, implemented.** This page is the contract for the first part of the fifth stage of
Studio CAD (5a): reading and writing STEP, and the first edits of any body, imported or built. Studio
and the CAD worker read and validate version 7 and upgrade it, and versions 1–6, to the current
version, which they save ([version 9](cad_document_v9.md) since stage 5c); the worker imports and
exports STEP and builds the fillets, chamfers and face edits of this page. Of the 64 stage 5a cases of
the [stage 5 acceptance corpus](cad_part_acceptance.md), all are wired and run: U7 (a box whose vertex
lies 0.0005 mm off its edges reads as a valid solid) since stage 5d, and W3 (a face group keeps its
reference through an offset of a neighbour) since 2026-12-18, its moved disc at the spline-bounded area
tolerance the user set ([version 9 section 11](cad_document_v9.md#11-review-answers)). A later change may amend this page. The amending
change must edit this page, its Korean counterpart and the affected tests together.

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
- meshing of planar faces on any plane (version 6 refuses most planes that are not normal to an
  axis), with planar faces and faces on cylinders sampled on a lattice no finer than the size.

Shells, sweeps, lofts, patterns, drafts, replacing the file of an import, edges shared by two faces
along separate chains, assembly constraints, transient heat, Joule heating and structures are not in
this version.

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
    {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 187, "occurrence": [0, 1]},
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

- `text` is the whole STEP file, unchanged: Studio reads the chosen file as bytes and decodes it with a
  UTF-8 decoder that refuses invalid sequences and keeps a byte order mark and every carriage return.
  STEP Part 21 is written in a 7-bit alphabet, so every conforming file decodes. A file that does not
  decode, or that holds a character U+0000–U+001F other than TAB, LF and CR, is refused before any
  request with `CAD_IMPORT` `encoding`; Studio does not convert or correct it. (Those are the characters
  that the JavaScript and Python JSON writers escape differently, which would break byte stability; DEL
  and U+0080–U+009F are written as they are by both and are allowed.)
- `bytes` is the length of the UTF-8 encoding of `text`, and `sha256` the lowercase hexadecimal
  SHA-256 of that encoding. They are checked when a document is read and when a file is added, not
  again by an operation that keeps the entry unchanged. A mismatch is `CAD_IMPORT` `hash` at
  `/files/<i>`, `params` `{"field"}` (`sha256` or `bytes`), so a hand edit of the text cannot pass.
- `name` is the file name the user chose, 1–255 code points (else `CAD_SCHEMA`), for display only.
- **Limit.** The files of a document hold at most 10 485 760 bytes (10 MiB) together. Adding a file
  beyond that, or reading a document beyond it, is refused with `CAD_IMPORT` `size`, `params`
  `{"bytes", "limit"}`, `bytes` the total with the new file. The limit is set by the time the worker
  takes to list a file's solids (section 10).

A file is never edited: every change to the imported shape is a feature. Adding a file and importing
from it are one history entry; adding a file whose `sha256` equals an existing entry's reuses that
entry. A file that no `import` names is removed in the same history entry as the edit that removed its
last import; a document read with such a file keeps it as written. The document unit does not apply to
a file: STEP carries its own length unit (section 4).

**Copies of the text.** A file's text is held once wherever Studio keeps several documents: Studio's
undo history keeps one copy of each text by `sha256` and restores byte-identical JSON, and a session
file (and the browser recovery copy made from it) writes each text once, in a top-level table keyed by
`sha256`, with the document and each saved result holding their `files` entries without `text`;
reading the session restores every document and record exactly. A record exported on its own carries
its text.

## 4. The import feature and the STEP coverage

`{"op": "import", "id", "file", "body", "item", "occurrence"}` makes the new body `body` from one solid
of the file:

- `file` names an entry of `files` (`CAD_ID_UNKNOWN` at `/commands/<i>/file` otherwise);
- `item` is the STEP entity number of the solid's representation item (`MANIFOLD_SOLID_BREP`,
  `BREP_WITH_VOIDS`, `FACETED_BREP`), a positive safe integer;
- `occurrence` locates one placement of the part that holds the solid: the child positions (0-based) in
  the reader's product tree, from the list of root products to that product, such as `[0, 1]`; empty
  for a solid outside any product. Positions, not names, because one part placed twice has the same
  item, the same product names and often the same occurrence name. At most 64 positions, each a safe
  integer ≥ 0. The file text is immutable and the reader is pinned, so a path keeps meaning the same
  placement.

The body is placed by the file's placements along that path. An import is a `new` feature: no
`operation` field, and the body must not exist before it. Its editable fields are `item` and
`occurrence` (choosing another solid of the same file); `body` and `file` are not edited. Stage 7c's
`replaceCadFile` also rewrites them when the new text numbers the solid differently (a remap, recorded in
that operation's history entry and listed in its notice).

**Reading.** The worker reads with the kernel's tolerance healing on and its default validation mode
and rigor, fixed in the worker, so the same file gives the same body. A replay reads only the selected
solid (`step_import_selection_shared`), and the worker keeps a cache of imported bodies keyed by the
file's SHA-256, the selection and the pinned kernel and protocol (the kernel's import store, in a
directory the server chooses); a missing or unusable cache only means reading again, and no result
depends on it. A listing, or a replay that finds nothing in the cache, reads the whole file and keeps it
with the result of the reader's check; later listings and replays take the solids from there and do not
read the file again. When the cache holds only the places of the file's solids, a replay reads the selected
solid alone if the document imports fewer than half of the file's solids, and else the whole file once.
A solid that is refused as `invalid` or `open` is refused from the cache the next time, in the same words, without
being checked and repaired again. That refusal is kept under the text, the solid, how it is read, and the worker's
own sources beside its kernel. A refusal that more time or another try might change is not kept.
From version 16 the tests a solid was accepted with (`accept`, [version 16 section 4.9](cad_document_v16.md)) are kept in
the same way, so that the next import that accepts it takes the solid as read without judging it again.
**The imports first.** A request on a document with an import, when the cache does not hold what its imports rest on, is
preceded by one that only reads and checks them (`--imports-only`), with the same time limit of its own. The two do not
share a limit then: a model whose imports and meshing each end in time, but not together, was stopped at every try before,
since a stopped request keeps nothing. It applies to every request that replays a document: showing it, meshing it, a run,
an element count, a sweep, the results of a record, and the STEP export. It is sent at most once a request, and not when the
cache holds the imports, when there is no cache, or to show a document of imports alone. Its answer is not used, so a refused
import is refused by the request itself, in the same words. Of two requests at once on the same imports the second waits for the
first to read them. An import that alone takes longer than the limit is still
stopped (`CAD_WORKER` `timeout`). Stopping the request, and `CAD_BUSY`, are as for one worker.
The cache holds at most 1 GiB: the files written longest ago are removed first (since version 16, first of all those of replays past half of it: [version 16 section 10](cad_document_v16.md)). A directory that cannot be
written, or a full disk, only means reading again.
From version 16 the cache also holds the results of `defeature` features
([version 16 section 5.2](cad_document_v16.md)); no result depends on those either.

**Coverage.** Version 7 supports what the kernel reads of AP203, AP214 and AP242 (editions 1–4):
planar, cylindrical, conical, spherical and toroidal surfaces, B-spline and rational B-spline surfaces,
surfaces of revolution and of linear extrusion, trimmed and offset surfaces, lines, conics and B-spline
curves; length units of metres with SI prefixes and conversion-based units (inches), read per
representation context, so a solid uses its own context's unit; placements (`AXIS2_PLACEMENT_3D`) and
assembly occurrences. Coordinates are converted to millimetres, so a body measures the same whatever
the document unit is. Not supported: edges given only by parameter-space curves, offsets of a spline
that the kernel cannot certify, transformations that mirror or scale, surface models
(`SHELL_BASED_SURFACE_MODEL`, which the kernel reads as an open body: `open`), and validation
properties as input (the kernel checks them against the solids read and reports a mismatch among
the warnings).

**Adding an import.** Studio sends the file to the worker's `--step-list` request (section 10), which
reads the whole file and answers with its solids, in reader order: for each, `item`, `occurrence`, the
product `names` along it (for display), `name`, `closed`, `faces`, the measures of the placed solid
(volume, area, and the exact axis-aligned bounding box of its faces, edges and vertices, in mm) and
`validation`, `null` in this version: the kernel checks the file's validation properties against the
solids it reads and reports each part that measures otherwise among the warnings, without giving the
stated figures; plus the file's schema, originating system and the reader's warnings. At most 10 000 solids are listed; a file with more is refused with `CAD_IMPORT`
`read`, `params.message` naming the count. The user picks one or more closed solids; each becomes one
`import` command, in the order listed, in one history entry with the file. When no CAD model is open,
importing makes a new version 7 document named after the file (its name without the extension), in
millimetres.

**Refusals.** An import that cannot make a closed, valid solid is refused with `CAD_IMPORT` at
`/commands/<i>` and `params.reason`, the first that applies in this order:

| Reason | When | Extra `params` |
|---|---|---|
| `read` | the reader rejects the file (syntax, unsupported construct, a limit of the reader) | `message` |
| `empty` | the file has no solid | |
| `item` | `item` and `occurrence` name no solid of the file | `item`, `occurrence`; from `replaceCadFile` (stage 7c) also `import` and `candidates` |
| `renumbered` | (stage 7c, `replaceCadFile` only) the new file's solid at `item` and `occurrence` is another solid than the old file's, and no unique solid with the same names and occurrence can be remapped to | `import`, `item`, `occurrence`, `candidates` |
| `open` | the solid read is not closed (faces left out, a shell that does not close, a surface model) | `faces` (faces read), `file_faces` (faces in the file), `message`; from stage 8 also the listing's open-shell keys (version 16 section 4.4) |
| `invalid` | the closed solid fails the validity check, and repair does not make it valid | `checks` (from `structure`, `geometry`, `smlib`), `message` |
| `encoding`, `size`, `hash` | section 3 | |

**Repair.** When a closed solid fails the validity check, the worker runs the kernel's `repair` once
with `gap` 0.001 mm, `patch_holes` off (so no face is invented) and `heal_first` on. A repaired solid
that is valid is accepted, and the model reply lists what repair did (`repaired`: rebuilt, sewn,
healed and moved or grown items, with the largest gap closed); Studio shows it with the import once
the import replays. Repair is deterministic and part of the replay.

**Vertex snap before repair** (decided; stage 5d). Before the kernel's repair, the worker moves each
vertex that lies off its edges' curves to the point those curves share, when they meet there within
1e-7 mm and the move is at most 0.001 mm; each edge at that vertex then ends at the point, and so do
its curves on the faces. A solid that is valid after this step is accepted without the kernel's
repair, `repaired` listing `moved_vertices` and `largest_gap_mm` (the largest move) with the other
keys 0 or false; otherwise the kernel's repair runs once on it as above, and the two reports
combine: counts add, `largest_gap_mm` is the larger of the two. Faces keep their
order and count, so face references hold. Open item: the pinned kernel's repair reports half a
vertex's offset as the gap it closes, so in a file laid out as the worker's own export a vertex up to
0.002 mm off its edges is still accepted (measured on a 20 × 10 × 5 plate: offsets of 0.0011 to
0.00199 mm accepted with `largest_gap_mm` half the offset, 0.00201 mm refused), while in U7's file
0.0011 mm is refused. This build does not hold the kernel's repair to 0.001 mm.

## 5. Face references of imported and edited bodies

The grammar of version 5 section 7 is extended:

| Feature | Reference | Source (worker protocol 6) |
|---|---|---|
| import | `<body>/<import>/face/<n>`, n the STEP entity number of the face (`ADVANCED_FACE` or `FACE_SURFACE`) | `<import>/face/<n>` |
| fillet | `<body>/<fillet>/round/<edge ID>` | `<fillet>/round/<edge ID>` |
| chamfer | `<body>/<chamfer>/bevel/<edge ID>` | `<chamfer>/bevel/<edge ID>` |

`offset_faces` and `delete_faces` make no faces of their own. The version 5 rules then apply: a face
keeps its sources through later features by the kernel's exact face history; a face made new by an
operation has none (such as the rolling-ball blend of a corner where three rounds meet); where the
kernel reports no exact history for a step, the worker refuses the feature with `CAD_WORKER`
`history`.

**Face groups.** The step that creates a source may give it to several faces at once: the reader
splits a STEP face on a periodic surface into one face per band, and a round or bevel along a chain of
edges comes out in pieces. Such a source names those faces together, as a **group**: its reference
names every face of the group, and a condition, a PLC tag or an edge lookup on it applies to all of
them. A group keeps its reference while each of its faces is kept or modified one to one by later
features. When a later feature splits, merges or deletes a face of the group, the group's faces are
ambiguous by the version 5 rule (listed in `unresolved_sources`, no condition). Every other face keeps
the version 5 rule: a face has a reference only when it has exactly one source and no other face
carries it.

A closed STEP face (a full cylinder, as most writers give a hole wall) stays one face with a seam edge,
an edge whose two sides are the same face.

## 6. Edge references

A fillet or chamfer names its edges by the faces that meet there, never by a kernel index or a point:
an edge entry is `{"id", "faces": [<face reference>, <face reference>]}`, two distinct references (the
same reference twice is `CAD_SCHEMA` at `/commands/<i>/edges/<j>/faces`). Writers put them in the order
of their features in `commands`, ties by string order, through one function (`edgeEntry` of
`workspace-cad-features.mjs`); readers accept either order and keep it as written.

The edge is **the edges that the two faces (or face groups) share**, looked up in the model built by
the commands before the feature:

- readers check only that the feature part of each reference names a command before this one
  (`CAD_FEATURE_ORDER` at `/commands/<i>`); a reference that does not resolve in the model is refused
  by the worker with `CAD_REF_UNRESOLVED` at `/commands/<i>/edges/<j>/faces/<k>`, as a workplane's
  `on_face` is in version 5;
- the shared edges must form **one connected chain**, as a hole rim written as two half-arcs does; the
  entry names the whole chain. Faces that share no edge are refused with `CAD_EDGE` `none`, and faces
  that share several separate chains (such as the flat and the cylinder of a D-shaped shaft) with
  `CAD_EDGE` `several`, `params.count` the number of chains, at `/commands/<i>/edges/<j>`; such edges
  are not supported in this version;
- the edges must lie on the feature's `body` (`CAD_EDGE` `body`);
- a seam edge cannot be named by a pair of faces and is never filleted. Studio offers no edge whose two
  faces are not both referenced and says which face has no reference.

The kernel rounds (or bevels) the named chain and the edges tangent-continuous with it, as it
propagates a blend along a smooth chain; the round or bevel is one group (section 5).

An edit that renames a body rewrites the `<body>` part of every workplane `on_face` that names it, in
the same history entry; conditions follow through the change record, as in version 6. A body that a
later command names in `body` or `tools` cannot be renamed: the edit is refused as in version 5
section 9 (`CAD_ID_UNKNOWN` at that command's `body`, or `tools/<k>`). The `edges` and `faces` of a
fillet, chamfer, `offset_faces` or `delete_faces` lie on its own `body`, so they never need the
rename. An edit after which an edge or face reference no longer resolves is refused, and the last valid model is kept (version 5 section 9). A
fillet, chamfer, `offset_faces` or `delete_faces` refers to the features of the faces it names, so
deleting one of them is `CAD_FEATURE_IN_USE` with the command among `params.dependents`.

## 7. Fillet, chamfer and face edit features

| Command | Fields | Effect |
|---|---|---|
| `fillet` | `body`, `radius`, `edges` | rounds each edge with a constant `radius`. All edges in one kernel call, so rounds that meet at a corner blend there (a rolling ball where three meet) |
| `chamfer` | `body`, `distance`, `edges` | bevels each edge with an equal `distance` on both faces |
| `offset_faces` | `body`, `distance`, `faces` | moves each face along its outward normal by `distance` (negative: into the material); neighbouring faces extend or trim to meet it. A curved face moves too (a hole wall offset outward by `d` makes the hole's radius smaller by `d`) |
| `delete_faces` | `body`, `faces` | removes the faces and closes the gap by extending the neighbouring faces (deleting the wall of a through hole fills the hole) |

`radius`, `distance` and `|distance|` are lengths in the document unit, 10⁻³–10³ mm after conversion
(`CAD_RANGE`), scaled by a unit change like every other length (the sign of an offset is kept); an
offset `distance` of 0 is `CAD_RANGE`. `edges` and `faces` hold at least one entry and no entry twice
(`CAD_SCHEMA`). Each feature changes its `body`, which must be made by an earlier `new` feature or
import and not consumed (`CAD_FEATURE_ORDER` with `{body, consumed_by}`, as in version 5 section 6).
The editable fields are `radius` and `edges`, `distance` and `edges`, `distance` and `faces`, and
`faces`; `body` is not edited. The kernel result must be one connected closed solid. Refusals, at
`/commands/<i>` with `params.reason`:

| Code | Reason | When |
|---|---|---|
| `CAD_FILLET` | `too_large` | the radius does not fit the faces around an edge; `params.max_mm` is the largest radius below it, to 3 significant figures, that the kernel builds within a fixed number of tries, or `null` |
| `CAD_FILLET`, `CAD_CHAMFER` | `kernel` | the kernel refuses the blend |
| `CAD_FACE_EDIT` | `kernel` | the kernel cannot move or delete the faces (an offset that leaves no room inside the body, a delete whose neighbours cannot close the gap) |
| all three | `empty`, `disconnected` | the result is empty or falls into pieces, as for version 5 booleans |

A `kernel` refusal carries `params.message`, the kernel's English text, for the log and the details
view; Studio words every refusal from its code and its other `params`.

**Change records.** Version 5 section 7 applies, and `changeRecord` needs no change: it matches faces by
source. A fillet keeps the two faces of each edge (`Modified`), so their conditions stay; its round is a
new group with a new reference and no condition. An offset or a delete keeps the moved and the extended
faces with their sources. A face that a `delete_faces` removes has no successor, so a condition on it
becomes `unresolved` with reason `deleted` (rule 2), and the user reselects; nothing is moved silently
onto a neighbour.

**Dragging faces.** Version 5 drags are unchanged, and a face of a built feature whose version 5 drag
is not defined keeps naming the dimension to edit. A drag on a face of an imported body, on the round or
bevel of a fillet or chamfer, or on a face an `offset_faces` moved, creates an `offset_faces` feature for that
face on release, or edits the `distance` of the last command when it is an `offset_faces` of that face
alone; with Alt held, a drag on any other face does the same. A drag that ends at distance 0 records
nothing, or deletes that last `offset_faces`. Each is one history entry.

## 8. Meshing

Version 6 section 8 applies to every body, imported or built, with these changes:

- **Lattice sampling.** A planar face and a face on a cylinder is sampled from a
  staggered equilateral lattice laid in the face's parameters, with sides of the size (the size at the
  face, shortened only to meet `curve_tolerance_mm`), clipped to the face and joined to the samples of
  its edges by a constrained Delaunay triangulation in the parameter plane, then Lawson flips. No
  triangle edge is longer than the size at its midpoint, the interior points are placed for that rule
  only, not finer, and no two triangles sharing a side have their four points on one circle. Faces on
  a cone, sphere or torus, and faces of kind `other` and `bspline`, keep the version 6 sampling; a
  lattice for cones, spheres and tori is an open item (section 13).
- **Planar faces on any plane.** A planar face whose points are exactly coplanar on the doubles stays
  one facet, as in version 6. Any other planar face is no longer refused with `CAD_MESH_UNSUPPORTED`
  `surface`: its lattice triangles are locked, as a curved face's are, and listed in `curved` with
  `deviation_mm`, the largest distance of its sample points, as written in the PLC, from the exact
  plane; the area and volume checks of version 6 section 8 use it as they use a curved face's. A
  contact area on such a face is locked as on a curved surface, and both bodies use the same triangles
  there.
- The `--plc` reply lists, for every sampled face, `{"tag", "triangles", "deviation_mm"}`, so the
  triangle count of a face can be compared with its area / (0.433 size²).
- A face group (section 5) is tagged by its reference, all its faces together.

The mesh key of version 6 section 8 is unchanged in form. The files' names and text enter it only
through the PLC they produce. Two machines give the same key when their workers give the same PLC; the
acceptance cases compare keys within one platform only.

## 9. Export

Studio exports the bodies of a model that replays to one STEP file through the worker's
`--step-export` request (section 10): AP242, millimetres, one product holding one
`MANIFOLD_SOLID_BREP` per body named by its body ID, each face named by its reference when it has one
(no name otherwise), no time stamp and no validation properties, so the same model exports to the same
bytes. The default file name is the model name with `.step`. Export does not change the document and
is not a history entry. A model with unresolved conditions is exported if it replays (conditions are
not written). A model that does not replay is refused with the replay's own refusal; a body that the
kernel cannot write is refused with `CAD_EXPORT` `kernel` and `params.body`, and a model without a
body with `CAD_EXPORT` `empty`. Reading an exported file
back gives bodies with the same measures within the acceptance tolerances; their face references are
new (`face/<n>`).

## 10. Worker protocol 6 and the Studio routes

Protocol 6 keeps the protocol 5 reply and adds:

- a model reply lists, per body, `import` (`{"file", "item", "occurrence", "repaired"}`) for an
  imported body, and the face table's `surface` gains `bspline` for faces on B-spline and rational
  B-spline surfaces (`other` remains for revolved, extruded, trimmed and offset surfaces);
- the display mesh keeps, per drawn edge, both faces it bounds: `edge_faces` holds two face indices per
  edge (the second 2³²−1 for an edge with one face), and `edge_first` the index of each edge's first
  segment, so Studio can pick an edge and show its two faces;
- `--step-list`: input `{"protocol": 6, "text"}`, reply `{"schema", "system", "warnings", "solids"}` as
  section 4 lists, or a `CAD_IMPORT` refusal (stage 8 adds, without changing these, each solid's `color`,
  `layer`, `hidden`, `instance`, `face_colors` and `measure_reliable`, the open-shell keys
  `open_kind`, `free_edges`, `largest_gap_mm`, `loops` and `repairable_at_mm` (all `null` for a closed
  solid), and `issues`, the warnings as structured entries `{"code", "item", "part", "paths", "values",
  "message"}`: version 16 sections 4.1, 4.4 and 4.5);
- `--step-export`: input the document, reply `{"text", "sha256", "bytes"}` or a refusal;
- the refusals of sections 4, 6 and 7.

Studio checks protocol 6 and the pinned kernel revision, as before. File text reaches the worker in the
request: the worker reads no path.

**Routes and limits.** Studio serves `POST /api/model3d/cad/step-list` with `{"name", "text"}`,
replying with the worker's `--step-list` reply plus `sha256` and `bytes` of `text`, and
`POST /api/model3d/cad/step-export` with `{"doc"}`, replying with the worker's `--step-export` reply.
Both take the Host and Origin checks of the other CAD routes. A document without its files' `text` is
at most 131 072 bytes of JSON (the version 6 limit); a CAD request body (replay, mesh, heat, list,
export) is at most 131 072 + 2 × 10 485 760 bytes, refused with HTTP 413 before it is parsed. Studio
waits for the worker at most 60 s plus 3 s per MiB of file text in the request, the replay for meshing (`--plc`)
included, since stage 8, with the user's approval (before: 20 s, and 30 s for the replay for meshing since
[stage 7c](cad_stage7c.md#36-the-replay-for-meshing-waits-30-s)); past it the request is
refused with `CAD_WORKER` `params.reason` `timeout`. (A whole read takes about 1.4 s per MiB and a
selected solid well under 1 s at 20 MiB on a 4-core Linux machine with the pinned kernel; a single dense
solid near the limit may still time out, and is refused rather than waited for.)

## 11. Refusal codes, results and compatibility

The version 6 codes apply. New codes:

| Code | Meaning |
|---|---|
| `CAD_IMPORT` | a file or an import that cannot be used; `params.reason` `encoding`, `size`, `hash`, `read`, `empty`, `item`, `open`, `invalid` or, from stage 7c's `replaceCadFile`, `renumbered` (sections 3 and 4) |
| `CAD_EDGE` | an edge entry whose faces share no edge or several separate chains, or whose edge is not on the feature's body; `params.reason` `none`, `several` or `body` |
| `CAD_FILLET` | a fillet that the kernel refuses; `params.reason` `too_large`, `kernel`, `empty` or `disconnected` |
| `CAD_CHAMFER` | a chamfer that the kernel refuses; `params.reason` `kernel`, `empty` or `disconnected` |
| `CAD_FACE_EDIT` | an `offset_faces` or `delete_faces` that the kernel refuses; `params.reason` `kernel`, `empty` or `disconnected` |
| `CAD_EXPORT` | a body that the STEP writer refuses (`params.reason` `kernel`, `params.body`), or a model without a body (`empty`) |

`CAD_WORKER` gains `params.reason` `timeout` (section 10). `CAD_MESH_UNSUPPORTED` `surface` is no
longer given for a planar face that is not exactly coplanar (section 8). A change that adds a code adds
it to this table in both languages.

**Results.** Version 6 section 9 applies to version 7 documents as to version 6 documents: the document
is the only source of materials and heat sources. A run of a version 7 document saves a
`cad-steady-heat-v3` record as version 6 section 9 defines it, with the version 7 document embedded, its
files included, so it recomputes without the original STEP file. The `-v3` reader accepts an embedded
document of version 6 or 7 and checks it with that version's rules; a Studio build that reads at most
version 6 refuses such a record as it refuses the document. A record keeps its embedded document at the
version it had. A run of a version 1–5 document embeds its upgrade to the current version, version 7,
with the run material of version 6 section 9. Section 3 keeps one copy of each text in a session file.

**Compatibility.**

- **Reading.** Readers accept versions 1–7. A version 6 file is checked against the version 6 grammar
  first, then upgraded: `version` becomes 7 and `"files": []` is inserted after `next_id`. Nothing
  else changes. Versions 1–5 are upgraded to version 6 first, as in version 6 section 11.
- **Saving** writes version 7. An upgraded file replays with the same measures, references, conditions
  and mesh key as the original, except that a planar face that version 6 refused with `surface` now
  meshes and that the faces section 8 samples on a lattice give a different PLC, so a model with them
  gets a new mesh key.
- **Older Studio builds** read at most version 6 and refuse version 7 with `CAD_VERSION_NEWER`.

## 12. Who changes what

| Part | Owns | Delivers |
|---|---|---|
| Schema and editing | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, `workspace-cad-features.mjs`, `workspace-model3d-history.mjs`, `tools/studio_cad/document.rs`, in `cad_replay.py` `check_document`, `workspace-cad-heat-record.mjs` | Version 7 read, validate and save; the upgrade from version 6; files with their encoding, hash and size checks (a synchronous SHA-256 in JavaScript and in Rust, no new dependency); the new commands and edge entries with their schema refusals and `edgeEntry`; body renames in references; adding an import with its file in one entry, reusing and removing files; `CAD_FEATURE_IN_USE` through named faces; one copy of each text in the undo history; `-v3` records of version 7 documents |
| Worker | a new `tools/studio_cad/step.rs`, a new `tools/studio_cad/blend.rs` (edge lookup and the feature steps; the kernel's own fillet, chamfer, offset and delete), the new steps of the `replay.rs` command loop and of `features.rs`, `faces.rs`, `sample.rs` and `plc.rs` | Protocol 6: `--step-list`, `--step-export`, the import step with selection, placement, healing, validity, repair and the import cache; face groups; edge lookup by face pairs and chains; fillet, chamfer, offset and delete steps with exact face history; `bspline` surface kind; the lattice sampling of section 8 (also the stage 4 open item: curved walls sampled several times finer than the size, the cause of the tetrahedron counts above the independent mesher's), with the per-face triangle counts; the refusals of sections 4, 6 and 7 |
| Mesh, solve and server | `cad_mesh.py`, `cad_heat.py`, `cad_replay.py` (protocol check, the new worker requests and their size and time limits), `model3d_api.py`, the two new routes | Imported and edited bodies through mesh and heat; protocol 6 in Python; the routes with the limits of section 10 and the cache directory; `-v3` records of version 7 documents in `cad_heat.py`; the display mesh's `edge_faces` pairs and `edge_first`; checking the worker's lattice against the registered tetrahedron criterion |
| Studio | `workspace-cad-panel.mjs`, `workspace-cad-tree.mjs`, `workspace-cad-drag.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, `workspace-model3d-session.mjs`, the CAD wiring in `workspace-model3d-view.mjs`, a new `workspace-cad-import.mjs` and `workspace-cad-edges.mjs` | File menu import and export of STEP, with the strict decoding of section 3; the solid list with measures and warnings (a validation mismatch among them) before import, and what repair did after it replays; edge picking in the 3D view (an edge shows its two faces); fillet, chamfer, offset and delete editing in the feature tree; the drags of section 7; one copy of each text in session files and recovery; the new refusals in English and Korean |

`workspace-cad-changes.mjs`, `workspace-cad-selection.mjs` and `workspace-cad-physics.mjs` keep their
version 6 behaviour; a part that must change one of them coordinates through this page. The transfer
of conditions keeps one path, `changeRecord → applyChangeRecord`. The worker and the schema part meet at the edge lookup as
section 6 fixes it; the server may start from STEP files and protocol 6 replies it builds for its tests, and Studio
from protocol 6 fixtures. Acceptance cases and their independent expected values are registered
separately from all four parts, the tetrahedron criterion before the worker's lattice change. Tests and pages
whose version 6 expectations this page changes (the `surface` refusal of inclined planar faces, for
example the skew box of `tests/simcase/test_studio_cad_heat.py`; mesh keys and counts that the lattice
changes) are updated by the part that lands the change, in a commit of its own that names the reason
and the stage 5 cases.

## 13. Implementation notes

Notes that record how the version 7 implementation reads the rules above are added here by the
implementing parts.

- **Request limits.** `cad_replay` measures the 131 072 bytes on the document as it sends it to
  the worker (compact JSON, non-ASCII characters unescaped), with every file entry written without
  `text`; a larger document is refused with the server refusal `CAD_SIZE` before a worker starts. The
  time limit counts the UTF-8 bytes of the files' `text` in the request. A worker past its limit gives
  `CAD_WORKER` with `params.reason` `timeout` for every document version, in place of the earlier
  `CAD_TIMEOUT`. The server checks neither `sha256` nor the 10 MiB total of section 3: the document
  readers do.
- **STEP routes and the import cache.** `step-list` takes exactly `{"name", "text"}` (`name`
  1–255 code points; it does not reach the worker) and refuses, before a worker starts, a text with a
  C0 control character (U+0000–U+001F) other than TAB, LF and CR, or with an unpaired surrogate
  (`CAD_IMPORT` `encoding`; DEL and the C1 characters are allowed), and a text over 10 MiB
  (`CAD_IMPORT` `size`), as Studio's page already does. Its time limit is
  60 s + 3 s per MiB of the text. `step-export` checks that the worker's `sha256` and `bytes` describe
  its `text`. The import cache is `OPENPHYSICS_CAD_CACHE` when set (empty: no cache), else
  `$XDG_CACHE_HOME/openphysics/cad-import` or `~/.cache/openphysics/cad-import`; the server makes it
  with mode 700 and does not use a directory that another user owns or that others can write. That
  check reads the POSIX owner and mode bits only: on Windows it is not made (ACLs are not inspected),
  so there the directory is used whoever owns it or can write it. The
  server gives it to every worker request in the environment variable `OPENPHYSICS_CAD_STEP_CACHE`
  (an absolute path), and removes that variable from the worker's environment when there is no cache,
  so the worker uses no directory the server did not choose. With a cache it also gives
  `OPENPHYSICS_CAD_STEP_CACHE_BUDGET_S`, the shortest time limit, in seconds, of any request on the
  same text (60 s + 3 s per MiB). The worker keeps what a
  request read in memory and writes it into the cache only when the request ends within that budget, so a
  request the server stops at its limit, or one that only a longer limit let finish, leaves the cache as it
  was, and the next request on the text reads as it did (stage 8 found a replay that timed out with an
  empty cache and was refused `invalid` once a stopped replay had filled it). A request on a document with imports also
  carries `OPENPHYSICS_CAD_STEP_CACHE_MARK`, a file name the server makes from the worker's own file (path, size and time
  of change) and the document's imports. The worker writes that file with the rest, naming the cache's files the imports
  read or made; while all of those are there, the server knows the imports are kept. No reply depends on it.
- **Reader and writer.** `workspace-cad-schema.mjs` (Studio) and
  `tools/studio_cad/document.rs` (worker) apply the same checks and the same upgrade, and give the same
  code, pointer and `params` for each document error (`tests/simcase/studio_cad_schema.cjs`). A version
  6 file is checked against the version 6 grammar first (a `files` key or a version 7 command is
  `CAD_SCHEMA`), then upgraded and checked as version 7.
- **Order of checks.** The keys and types of the file entries come right after `next_id`; then those of
  workplanes, commands (with the new commands' fields: `item` a positive safe integer, `occurrence` at
  most 64 safe integers ≥ 0, `edges` 1–64 entries, `faces` 1–128) and the version 6 lists and
  conditions. Then the identifiers, in the order files, commands (an edge entry's ID after its
  command's), workplanes, materials, conditions. Then each file's text, in order: a control character
  (`encoding`), then `bytes`, then `sha256` (`hash`, `params.field`), and last the total (`size` at
  `/files`). Then the commands as in version 5 section 14: an import's `file` (`CAD_ID_UNKNOWN`), and
  for a fillet, chamfer or face edit its `body` (made by a `new` feature or an import and not
  consumed), the feature part of each named face, which must not name this or a later command
  (`CAD_FEATURE_ORDER` at `/commands/<i>`; a name that no command defines is left to the worker), and
  last its size (`CAD_RANGE`).
- **Hashing.** Studio computes SHA-256 synchronously itself (`workspace-cad-sha256.mjs`, checked
  against Node's), and the worker with the `sha2` crate of the pinned kernel build (`sha256_hex` in
  `document.rs`). Studio remembers the digests of the last eight texts it checked, so an operation that
  keeps a file entry does not hash it again; 10 MB takes about 0.2 s in a browser. `isFileText` is the
  one encoding check (U+0000–U+001F other than TAB, LF and CR); Studio also refuses a lone surrogate
  (`encoding`), which the worker cannot receive (its JSON reader refuses it with `CAD_SCHEMA`).
- **Document size.** Both readers count the document without the `text` of its files as compact JSON
  in UTF-8 bytes (`documentBytes`) and refuse more than 131 072 with `CAD_SIZE` (no path), right after
  the file entries' keys. JavaScript, Rust and Python may spell a number differently (`1e-05`,
  `1e-5`, `0.00001`), so near the limit the counts can differ by a few bytes; the server's count
  (`cad_replay`) has the last word, and Studio's is an early warning.
- **Editing.** `addImport(doc, {name, text, solids})` in `workspace-cad-features.mjs` adds the
  file (or reuses the entry with the same `sha256` and `bytes`) and one import per solid, with IDs from
  `next_id` (file, then import and body per solid), in one operation. A feature edit removes a file
  that an import named before the edit and none names after it; a file that no import named before is
  kept. `edgeEntry(doc, faces, id)` writes an edge entry's faces in the order of their features' commands,
  ties by string order (`<`); `addFeature` and `editFeature` give an edge entry without an ID one from
  `next_id` (prefix `e`). `featureDependents` counts the faces that edges and face edits name. An
  import counts as a body-making command in `workspace-cad-physics.mjs` too (body entries, the run
  material); this is the one change to `workspace-cad-physics.mjs`, agreed through the coordinator
  under section 12. The unit change scales `radius` and `distance`, keeping an offset's sign. A body
  rename rewrites workplane `on_face`; a rename of a body that a later command names is refused by the
  reader. `offsetFaceDrag(doc, face, distance)` is the document side of the drag of section 7: it edits
  or deletes the last command when it is an `offset_faces` of that face alone, and adds one otherwise.
  `blankCadDocument(name, unit)` makes a new empty document.
- **Face list.** The condition editor (`workspace-cad-boundaries.mjs`) offers one button per
  reference. A face group is that one button; choosing it lights every face of the group in the 3D view,
  and the selection's face count and area count all of them. `cadFaceLabel` words a face by the feature
  that made it: an imported face by its STEP entity number ("Face 102"), a round or bevel by its edge
  entry ("Round e5", "Bevel e7"), the start and end of an extrusion or revolve, a side, a hole's wall
  and floor. A face that `offset_faces` keeps keeps its reference and its words; a reference of no known
  form is shown as written.
- **Undo history.** `Model3dHistory` lives in `workspace-model3d-history.mjs` (re-exported by
  `workspace-model3d.mjs`). It stores each entry with every file text replaced by a mark that names its
  `sha256` and length, keeps each text once while an entry names it, and returns the full JSON text of
  an entry, byte for byte (`items`, `text`, `undo`, `redo`).
- **Worker.** The worker reads the version 7 commands; its import, fillet, chamfer and face-edit steps
  are described below.
  `--upgrade` writes `files` after `next_id` and an edge entry's keys as `id`, `faces`.
- **Faces on the lattice (section 8).** The worker samples on the lattice the faces on a cylinder
  whose edge loops close in its parameters, enclose no pole and agree with the face's area within
  5%, and the planar faces described below.
- **Why not cones, spheres and tori.** On these surfaces the rows of the lattice have different
  radii, so different numbers of points per turn. Two neighbouring rows then drift into phase
  somewhere around the axis, and there their four points lie on one circle (an isosceles
  trapezoid): no flip removes it, and the sampling does not settle. This was measured on a torus:
  the face was still unsettled after the 8 rounds and refused as `surface`. An open item is a lattice with the same number of points in every row and a phase rule
  per row.
- **Rows and edges.** The rows of a cylinder face are at most size·√3/2 apart, an even number of
  them, each started at the phase of the samples of the rims it lies between, interpolated, and
  every second one half a step on. Interior points closer than 0.4 of a step to the boundary are
  left out.
- **Four fixes the lattice needed.** (1) An edge that bounds a lattice face, and no face with kernel
  triangles, is sampled again at equal steps: a circle at equal arcs between its ends and the ends
  of other bodies' samples on it (so that both bodies' samples of a shared rim agree), a line at
  steps of at most size·√3/2, an even number of them. (2) The PLC lists only the vertices its facets
  use: samples that resampling replaced are left out, not written as stray points. (3) Boundary
  parameters within rounding of each other are made equal, so that samples in line on a rim or seam
  stay in line for the exact predicates of the triangulation. (4) A lattice face's triangles are not
  flipped across the chords of an edge's samples. A boundary triangle whose three points are in line
  is flipped with its neighbour, or left out when it lies outside the face.
- **Thin tetrahedra at a lattice face's edges.** Two more rules keep the mesher from tetrahedra
  much flatter than the version 6 sampling gave (measured with a curve tolerance of 0.01 mm). (1)
  Edges of two bodies on one curve are sampled again together or not at all: when one bounds a face
  with kernel triangles, its partner keeps its samples too, else sharing would put both bodies'
  samples on the edge a hair apart. (2) An edge is sampled again at the step of the lattice faces
  it bounds, shortened like theirs to meet the curve tolerance (a circle also by its own radius),
  so that a seam's samples are the rows and a rim's are in step with the row beside it. A rule that
  broke near ties of the flips toward the fold leaving a quad's tetrahedron outside the body was
  tried and left out: on the ring's inner wall at size 1 mm, whose rows make right isosceles
  triangles (exact ties), it doubled the triangles.
- **Planar faces on any plane.** A planar face on a plane normal to an axis is one facet, as in
  version 6. On any other plane, a face stays one facet while its samples are exactly coplanar; it
  is sampled on the lattice of its plane when its kernel samples are not, or when the refinement of
  a neighbouring face of locked triangles puts points along a shared edge that are not (the worker
  checks again after each such refinement, a few rounds at most, and refuses as `surface` a face
  still left). Such a face's `deviation_mm` includes each sample point's distance from the exact
  plane (about 1e-15 mm on the skew box).
- **Counts.** Every entry of `curved` has `triangles`; a planar face that stays one facet has no
  entry. On the ring of case N1 the tetrahedra fall from 20,906 to 6,572 at size 1 mm and from
  80,217 to 37,209 at 0.5 mm (criterion K1: at most 6,765 and 46,875), with the root mean square
  error over ΔT at 1.10e-3 and 3.65e-4 and the heat rate within 3.9e-4 and 1.6e-4 of the reference.
  The wall faces have 1.76, 1.31 and 1.08 times area / (0.433 size²) triangles at sizes 1, 0.5 and
  0.25 mm: the wall is 2 mm high, and an even number of rows at most size·√3/2 apart puts them 0.5,
  0.33 and 0.2 mm apart.
- **STEP list and export.** `--step-list` reads the whole file with healing on and lists
  the solids in the reader's order. Each solid's `measure` is the kernel's measure object, the same
  as a body's `measure` in the model reply (`volume`, `area`, `centroid`, `bbox` with `min` and `max`,
  and the topology counts), and `file_faces` is the number of faces the file gives the solid. The
  reader hangs a solid that is in no product under a root of its own making; such a solid has no
  product path, and its `occurrence` and `names` are `[]`. The pinned reader refuses a file that
  holds no body with an error rather than an empty list; the worker answers that error with
  `CAD_IMPORT` `empty`. The kernel checks a file's stated validation properties against the bodies
  read and reports each part that measures otherwise among `warnings`, but does not give the stated
  figures, so each solid's `validation` is `null` in this build. `--step-export` writes the bodies in
  the order the model reply lists them; a model without a body is refused with `CAD_EXPORT`,
  `params.reason` `empty` (section 9). The worker reads at most 131 072 + 2 × 10 485 760 bytes of input; the
  131 072-byte limit of a document without its files' text is checked where the document is read.
  SHA-256 comes from the `sha2` crate that the pinned kernel already builds (0.10.9).
- **Imports.** An import reads its solid as section 4 says and names each face
  `<import>/face/<n>` from the STEP face the reader reports for it. When the reader gives one STEP
  face several faces, they are one group (section 5). The model reply's `import` is
  `{"file", "item", "occurrence", "repaired"}`, `repaired` `null` when the solid was valid as read,
  else `{"rebuilt", "refused", "sewn", "healed", "moved_vertices", "grown_vertices", "grown_edges",
  "largest_gap_mm"}`. A repair that changes the number of faces is refused as `invalid`, since the
  face references would no longer hold.
- **Face groups.** The step that creates a source records how many faces it gave it (k).
  The source keeps its reference while exactly k faces of the model carry it, each as its only
  source; every face of the group then has the group's reference, and a condition on it applies to
  all of them. Contact areas between bodies are cut only in the PLC (version 6 section 8), never in
  the model's faces, so they do not touch a group.
- **Edges and blends.** An edge entry's two references stand for all their faces (a group's
  too). The edges with one face on each side, never a seam, are joined at shared vertices; one piece
  is the chain, several are `several`. The kernel takes each chain edge by the middle of its own
  curve, all entries' edges in one call; an edge in two entries' chains belongs to the first. A blend
  face along the edges of one entry takes `<feature>/round/<edge ID>` (or `bevel`); one along edges
  the kernel added by tangency takes the entry of the blend face it meets; one where entries meet,
  such as the rolling ball at a box corner, has no source. The pinned kernel builds some rounds
  that run off a face and consume it: a blend fits only when every face its edge entries name keeps
  a face. A fillet that does not fit is `too_large`, with `max_mm` found by halving the interval
  from 0 to the radius 20 times, rounded down to 3 significant figures and built once more (`null`
  when nothing fits); a chamfer that does not fit is `CAD_CHAMFER` `kernel`.
- **Face edits.** `offset_faces` gives the kernel a point inside each named face and the
  distance with its sign; `delete_faces` gives it the faces. The faces of the result keep the sources
  of the faces they come from.

**Studio.** A face that a `delete_faces` names is gone, so it is not dragged. A neighbouring
face that the delete extends keeps its own source, so the feature that made it decides its drag: an
offset when it is a face of an imported body, its version 5 drag otherwise.
