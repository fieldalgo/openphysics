# CAD document version 4: identifiers, units, workplanes, conditions and face tracking

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v4.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents)

**Status: contract, implemented in part.** Studio and the CAD worker read, validate and save
version 4. They upgrade versions 1–3 in memory (section 9) and refuse document errors with the codes
and JSON pointers of section 8. The worker builds `XY` sketches only (section 4). Studio changes the
unit as one edit (section 3). Not yet
implemented: protocol 3 face sources, multi-face selection, the transfer
rule of section 6 and the history of section 7. Until then a version 4 document follows the
version 3 condition rules, as section 11 describes. A later change may amend this
contract. The amending change must edit this page, its Korean counterpart and the
affected tests together.

Version 4 makes four things explicit that versions 1–3 imply from the file's contents:

- the identity of every entity;
- the length unit and the sketch plane;
- the set of faces that each boundary condition uses;
- how a condition follows its faces when the topology changes.

The geometry grammar is unchanged: one sketch with one closed straight-edged outline,
one extrusion, and optional side splits. Arcs, other planes in the worker, revolves,
holes, booleans and the feature tree come later. Version 4 is shaped so that they can
be added without another change to identity or conditions.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 4,
  "name": "Plate",
  "unit": "mm",
  "next_id": 3,
  "workplanes": [],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY",
     "points": [{"id": "a", "xy": [0, 0]}, {"id": "b", "xy": [20, 0]},
                {"id": "c", "xy": [20, 10]}, {"id": "d", "xy": [0, 10]}],
     "lines": [{"id": "bottom", "start": "a", "end": "b"}, {"id": "right", "start": "b", "end": "c"},
               {"id": "top", "start": "c", "end": "d"}, {"id": "left", "start": "d", "end": "a"}],
     "constraints": [{"id": "origin", "kind": "origin", "point": "a"},
                     {"id": "align-bottom", "kind": "horizontal", "line": "bottom"},
                     {"id": "align-right", "kind": "vertical", "line": "right"},
                     {"id": "align-top", "kind": "horizontal", "line": "top"},
                     {"id": "align-left", "kind": "vertical", "line": "left"},
                     {"id": "width", "kind": "length", "line": "bottom", "value": 20},
                     {"id": "height", "kind": "length", "line": "right", "value": 10}]},
    {"op": "extrude", "id": "extrude1", "sketch": "sketch1", "body": "body1", "depth": 5}
  ],
  "conditions": [
    {"id": "bc1", "kind": "fixed_temperature", "kelvin": 300,
     "faces": ["body1/extrude1/sketch1/start"], "unresolved": []},
    {"id": "bc2", "kind": "fixed_temperature", "kelvin": 320,
     "faces": ["body1/extrude1/sketch1/end"], "unresolved": []}
  ]
}
```

Readers refuse unknown keys at every level, as versions 1–3 do. Readers also refuse a
`version` greater than the newest one they support. In that case they keep the active
project and report the code `CAD_VERSION_NEWER` (section 8). All top-level keys are
required in a version 4 file. Empty lists are written as `[]`.

## 2. Identifiers

- **Syntax.** An ID is 1–64 ASCII characters from `A–Z a–z 0–9 _ . -`. The reference
  separator `/` and `#` are excluded.
- **One namespace.** IDs are unique across the whole document. This covers commands,
  sketch points, lines, constraints, bodies, split children, workplanes and conditions.
- **No reuse.** `next_id` is a positive integer. Studio names a new entity `<prefix><n>`
  with `n = next_id`, then increments `next_id`. It never derives a name from the
  smallest unused number. A deleted entity's ID is therefore never reused within the
  document. An old reference or a saved result can never silently resolve to a newer
  entity. Prefixes: `sketch`, `p` (point), `l` (line), `k` (constraint), `extrude`,
  `body`, `split`, `part` (split child), `wp` (workplane), `bc` (condition).
- **Imported IDs** that satisfy the syntax are kept as written. When a reader upgrades a
  file, it sets `next_id` to one more than the largest integer suffix of any ID in it
  (or 1 if none has one). This keeps `<prefix><n>` free of collisions.
- **Every command has an `id`**, including `split_side`. Version 4 has no
  `set_dimension` command (section 7).
- **No positions.** Files, references and conditions never contain kernel face indices,
  display triangle numbers or memory addresses.

## 3. Units

- `unit` is one of `mm`, `cm`, `m` and `in`. The exact factors are 1, 10, 1000 and
  25.4 mm. Every length in `commands` and `workplanes` uses the document unit. Angles,
  when added, use degrees. Temperatures use kelvin. The worker computes in millimetres.
  Saved results stay in SI units as they are now.
- **Changing the unit keeps the geometry.** Studio multiplies every stored length by the
  exact factor ratio and writes the result with up to 17 significant digits. Converting
  to another unit and back reproduces every replayed vertex, area and volume within a
  relative 10⁻¹². It is a single undo step.
- The existing value bounds still apply after conversion to millimetres:
  10⁻⁵–10⁶ mm for lengths and |coordinate| ≤ 10⁶ mm.

## 4. Workplanes

- `sketch.plane` names either a built-in plane or a workplane ID. The built-in planes
  are right-handed:
  - `XY`: sketch x → +X, sketch y → +Y, normal +Z;
  - `YZ`: sketch x → +Y, sketch y → +Z, normal +X;
  - `ZX`: sketch x → +Z, sketch y → +X, normal +Y.
- A workplane is `{"id", "origin": [x, y, z], "x_axis": [..3], "normal": [..3]}`.
  - `origin` is in the document unit.
  - `x_axis` and `normal` must be nonzero and perpendicular within 10⁻⁹ after
    normalization.
  - `y_axis = normal × x_axis`.
- An extrusion goes from the sketch plane along +normal by `depth`. The faces at the
  plane and at the far end are `start` and `end`.
- **Worker scope in this contract.** The worker builds only `XY`. Any other plane is read,
  validated and saved. The worker refuses to build it with `CAD_PLANE_UNSUPPORTED` and
  keeps the last valid model. A face-attached plane (`{"id", "on_face": <reference>}`)
  is reserved for later sketching on faces and is refused for now.

## 5. Face references

A face reference names a face by what created it:
`<body>/<feature>/<sketch>/start`, `…/end` or `…/side/<line-or-split-child>`. This is
the version 1–3 grammar, so mesh boundary names, saved results and `outward_w` keys are
unchanged. Later features extend the last part. A later feature never changes the
meaning of an existing reference. The first child of a `split_side` is the half that
touches the authored start point of its line. An operation that reverses a line's
direction must keep each child naming the same physical half, or report the change in
its change record (section 6).

After each replay, every current face falls into one of two groups:

- **Resolved.** Exactly one face carries the reference. Only a resolved reference can
  hold a condition, be meshed or be solved.
- **Ambiguous.** The face has no reference, or another face carries the same reference.
  An ambiguous face shows as not uniquely identifiable and cannot take a condition. This
  is the current rule.

### Worker reply (protocol 3)

Each `face_table` entry gains `sources`. This is the sorted list of document-level
origins that the kernel history reports for the face, or several origins for a merged
face:

| Source | Face |
|---|---|
| `<extrude>/cap/start`, `<extrude>/cap/end` | the cap on the sketch plane, the cap at the depth |
| `<sketch>/line/<line>` | the side swept by a whole sketch line |
| `<sketch>/line/<line>/<child>` | one half of a split side |

A reference is derived from `sources` and never from the kernel face index. A face has a
reference only when it has exactly one source and no other face carries that source.
The source names the reference: `…/start`, `…/end` or `…/side/<last ID of the source>`.
The reply also lists `unresolved_sources`. These are the sources that yield zero faces or
more than one face in this replay, and the sources of a merged face, which yield a face
they share. A refusal carries `code` and, where it applies, `path`, a JSON pointer into
the document (section 8). Studio accepts protocol 3 only from a worker built at the
pinned SolidCraft revision. A replay of a sketch or a solid also lists `points_mm`: the
solved position of each sketch point, keyed by point ID, in millimetres. Studio places and
rebuilds outline vertices from it (section 11).

`changeRecord(before, after)` in `workspace-cad-changes.mjs` builds the change record of
section 6 for an edit from the two documents. It compares entity IDs, never positions or
kernel face indices:

- adding or removing a side split;
- an outline edit that inserts or removes sketch vertices. The two outlines are cut at the
  points that both contain. Each pair of arcs between the same two points that differs
  becomes one item, from the faces of the old arc to the faces of the new one. Inserting
  a vertex into `bottom` therefore gives `from [side/bottom]` and
  `to [side/bottom, side/<new line>]`;
- a split line whose direction is reversed. Each child is followed to the child that
  touches the same point, so a condition stays on the same physical half;
- deleting the extrusion: every face has no successor.

Given the protocol 3 face tables of both replays, it also adds an item for each source
whose faces differ. Items that share a parent or a child are joined, so each item lists
complete sets.

## 6. Conditions and their face sets

- A condition is `{"id", "kind", <value fields>, "faces": [references], "unresolved": [...]}`.
- This contract has one kind: `fixed_temperature` with `kelvin` in [1, 2000]. Every
  condition of this kind is required.
- `faces` is a set of references (no duplicates). It is the selection the user made:
  one face, or several faces, such as both halves of a split side.
- A face may appear in at most one fixed-temperature condition. An overlap is refused
  with `CAD_CONDITION_OVERLAP` and the active model is kept.
- **One temperature for a selection.** Applying a temperature to a selection of faces is one
  editing operation:
  - no selected face belongs to a condition: a new condition holds the selection;
  - the selection equals one condition's faces: that condition takes the new value;
  - the selection is one condition's faces plus faces without a condition: that condition is
    extended to the selection and takes the value;
  - the selection is a proper subset of a condition's faces, or touches two conditions: the
    operation is refused with `CAD_CONDITION_OVERLAP`. The user edits the whole condition or
    first removes those faces from it.
- **Removing faces.** Removing faces from their condition keeps the condition while it has
  faces or `unresolved` items. A condition left with neither is deleted.
- The worker turns the resolved faces into the existing named-boundary input:
  `prescribed_temperature[reference] = "<kelvin> K"`.
- `unresolved` holds `{"face", "reason", "candidates"}` items:
  - `face` is a reference that no longer resolves.
  - `reason` is `split`, `merge` or `deleted`.
  - `candidates` are current resolved references, possibly none.
- A condition with a nonempty `unresolved` list blocks meshing and solving. The block
  covers every route, including recomputing a saved run from the current model. The
  code is `CAD_UNRESOLVED`.

### Transfer rule after a topology change

A topology change provides a change record: a list of `{"from": [old refs], "to": [new refs]}`
items. Each item lists the complete parent and child sets, including faces that carry no
condition. Commands that change topology produce the record when they are applied,
as `split_side` does now. The worker's `sources` provide it for changes that come from
geometry.

For each condition C and each reference r in C.faces:

1. r is not in any `from`: keep r.
2. r has no successor: move r to `unresolved` with `deleted` and no candidates.
3. r has one successor n, and every parent of n is in C.faces: replace r by n. Several
   parents that map to the same n become one entry.
4. r has one successor n, and n has a parent outside C.faces: move r to `unresolved`
   with `merge` and candidate n. Applying C to n would cover a surface the user did not
   choose.
5. r has more than one successor: move r to `unresolved` with `split` and all
   successors as candidates. Studio may offer "use all candidates". It does not apply
   that choice automatically.

Existing `unresolved` candidates are mapped through the same record. A candidate that
no longer exists is dropped. Resolving an item adds the chosen references to C.faces,
subject to the overlap rule, and removes the item. Removing the last face of a condition
without resolving it leaves the condition with empty `faces` and nonempty `unresolved`.
It does not delete the condition. Deleting a condition, which the user may always do,
removes its `unresolved` items with it. **No other path assigns a condition to a face.** The
acceptance test counts the cases where a condition ends up on a face that this rule does
not give it; the count must be zero.

## 7. Editing operations and undo

Studio separates **editing operations**, which are user actions, from **document
commands**, which form the model's ordered construction steps. An editing operation
maps one valid document to another.

- **Dimensions are edited in place.** Applying dimensions writes `value` on the length
  constraint. Version 4 has no `set_dimension`. When a reader upgrades a version 1–3
  file, it applies the last `set_dimension` for each target and drops the commands.
- **Transfer happens in the same step.** An operation that changes topology applies its
  own change record (section 6) in the same step. Undoing the operation restores the
  conditions and their `unresolved` lists exactly.
- **One user action is one history entry.** Examples:
  - a drag, recorded on release; Esc records nothing;
  - one Apply that changes several dimensions;
  - a unit change;
  - a split or merge together with its condition transfer;
  - resolving one unresolved item.
  Each entry has an English and a Korean label.
- **Only successful replays are recorded.** An operation is recorded after its replay
  succeeds. A refused operation leaves the document, the history and the selection
  unchanged and reports the refusal code.
- **Undo and redo.**
  - Undo or redo restores the byte-identical document JSON, including `next_id`.
  - Replaying the restored document yields the same references and measures. With the
    same worker binary, the floating-point values are identical.
  - A new operation after an undo discards the redo branch.
  - Replies carry the document revision that produced them. Studio ignores a reply for
    an older revision.
- **History belongs to the session.** It is not saved in the file. Opening a file starts
  a new history whose first entry is the opened document.

## 8. Refusal codes

Refusals keep an English sentence for logs and a stable `code`. Studio picks the
displayed text, including Korean, from the code and its parameters, and not from the
English sentence. Initial codes:

| Code | Meaning |
|---|---|
| `CAD_VERSION`, `CAD_VERSION_NEWER` | unsupported or newer document version, or a worker protocol or revision mismatch |
| `CAD_SCHEMA` | unknown key, wrong type or missing key (`path` given) |
| `CAD_ID_INVALID`, `CAD_ID_DUPLICATE`, `CAD_ID_UNKNOWN` | ID syntax, uniqueness or a dangling ID reference |
| `CAD_UNIT`, `CAD_RANGE` | unknown unit, or a length or temperature outside its bounds |
| `CAD_PLANE_UNSUPPORTED`, `CAD_PLANE_INVALID` | a plane the worker cannot yet build, or a degenerate workplane |
| `CAD_SKETCH_OPEN`, `CAD_SKETCH_CONSTRAINTS`, `CAD_SKETCH_PROFILE` | open outline; conflicting, redundant or missing constraints; not one simple closed profile |
| `CAD_EXTRUDE` | invalid extrusion or kernel failure |
| `CAD_REF_UNRESOLVED`, `CAD_CONDITION_OVERLAP`, `CAD_UNRESOLVED` | a reference that does not resolve to one face; a face in two fixed-temperature conditions; an unresolved condition blocks meshing or solving |
| `CAD_SIZE`, `CAD_BUSY`, `CAD_TIMEOUT`, `CAD_WORKER`, `CAD_MESH` | the existing server-side refusals |
| `CAD_REPLAY` | the current catch-all for worker refusals; version 4 replaces it with the specific codes above |

A change that adds a code adds it to this table in both languages.

## 9. Compatibility

- **Reading.** Readers accept versions 1–3 and upgrade them in memory:
  - IDs are assigned to `split_side` commands, and `set_dimension` commands are folded
    into their constraints (section 7);
  - `next_id` is set as described in section 2, and `workplanes` is set to `[]`;
  - each `fixed_temperatures` entry becomes one condition with one face;
  - each `pending_temperatures` entry becomes one condition with empty `faces` and one
    `unresolved` item that keeps its reason and candidates.
- **Saving.** Saving writes version 4. The upgraded file must replay with the same
  measures and resolved references as the original. Its conditions must map to the same
  faces with the same values.
- **Older Studio builds** refuse version 4 by version. They do not misread it.
- **Saved CAD heat results.** The `cad-steady-heat-v1` and `cad-steady-heat-v2` records
  keep their embedded document at the version it had when the run was made: 2, 3, or 4
  for new runs. Recomputing a saved result upgrades its embedded document only in
  memory. `outward_w` stays keyed by face reference.
- **Legacy polygon solids** (`workspace-sketch-solid.mjs`) are a different format and
  keep their current reader.

## 10. Who changes what

The stage that implements this contract runs in parallel tracks. Each track owns the
files listed below. A track that needs a change in another track's files coordinates
through this page, not by editing those files directly.

| Track | Owns | Delivers |
|---|---|---|
| Schema and migration | `workspace-cad-document.mjs`, a new `workspace-cad-schema.mjs`, the `Document`/`Command` parsing in `tools/studio_cad/replay.rs`, `cad_replay.py` input checks, `workspace-cad-heat-record.mjs` | Version 4 read, validate and save; upgrades from versions 1–3; unit change; workplane records; refusal codes for document errors |
| Commands and undo | `Model3dHistory` and its CAD wiring in `workspace-model3d-view.mjs`, a new `workspace-cad-history.mjs` | One entry per user action, labels, revision-tagged replies, byte-identical undo and redo |
| Kernel face tracking | `tools/studio_cad/faces.rs` and new worker modules, protocol 3 replies, `cad_mesh.py` adapters, a new `workspace-cad-changes.mjs` | `sources` and `unresolved_sources`; change records for side split and merge, and for outline edits that add or remove a vertex; refusal codes for kernel errors |
| Selection and conditions | `workspace-cad-topology.mjs`, `workspace-cad-boundaries.mjs`, a new `workspace-cad-selection.mjs`, `workspace-cad-mesh.mjs`, `workspace-cad-heat.mjs`, `cad_heat.py` condition input and the unresolved check at the start of `cad_mesh.generate` | Multi-face selections, the transfer rule in section 6, the overlap rule, reselection in English and Korean, the block before meshing and solving |

The worker's `replay.rs` has two owners. The schema track owns the input types and the
command loop. The face-tracking track owns face naming and the reply. The track that
lands second rebases onto the first. Acceptance cases and their independent expected
values are pre-registered separately from all four tracks.

## 11. Implementation notes

These notes record how the implementation reads the rules above where they leave a choice.

- **Reader and writer.** `workspace-cad-schema.mjs` (Studio) and `tools/studio_cad/document.rs`
  (worker) apply the same checks and the same upgrade. `tests/simcase/studio_cad_schema.cjs` checks
  that both give the same code and pointer for each document error.
- **Pointers into upgraded files.** A version 1–3 file is checked against the version 1–3 grammar
  first, with pointers into the file as written. Errors found after the upgrade point into the
  upgraded version 4 document.
- **Integer suffixes.** A suffix larger than 2⁵³ − 1 does not raise `next_id`. It cannot equal a
  generated name, because generated numbers stay below that bound and have no leading zeros.
  Allocation also skips a name that the document already uses.
- **Upgrade order.** The upgrade numbers `split_side` commands first, in command order, then the
  `fixed_temperatures` entries, then the `pending_temperatures` entries.
- **Template names.** The drawn rectangle keeps its descriptive point, line and constraint names
  (`a`–`d`, `bottom`, `right`, `top`, `left`, `width`, `height`). Its sketch, extrusion, body,
  split, split-child and condition IDs come from `next_id`. A sketch drawn in a blank document is
  therefore `sketch1`, and its extrusion and body are `extrude2` and `body3`.
- **Conditions until the transfer rule lands.** Studio edits conditions through a per-face view.
  Each face of a condition and each unresolved item is one item with the condition's ID. Edits apply
  the version 3 rules to these items, and the items are then grouped back into conditions by ID and
  value. A condition keeps its ID while it keeps its value. A face whose value changes on its own
  moves to a new condition.
- **Unit change.** `changeCadUnit` multiplies sketch coordinates, length constraints, extrusion
  depths and workplane origins by the ratio of the unit factors. It divides by the ratio when the
  target unit is larger, so a power of ten or 25.4 is applied with one rounding. JSON keeps the
  shortest representation of each double, at most 17 significant digits. Until the history of
  section 7 lands, the change is recorded as one ordinary history entry after its replay succeeds.
- **Outline vertices.** `insertVertex(doc, line, solved, t)` puts a vertex at fraction `t`
  (default 0.5) of a line's solved length. The line keeps its ID on the segment from its authored
  start to the new point. The new point `p<n>` and the new segment `l<n>` take IDs from `next_id`.
  If the line is horizontal or vertical, the new segment gets the same direction constraint and a
  length equal to its solved length. Otherwise the new point is fixed at its solved position. In
  both cases the line's own length constraint, if any, takes the solved length of the remaining
  segment. The shape and the degrees of freedom do not change.
- **Removing a vertex.** `removeVertex(doc, point, solved)` joins the vertex's two lines. The line
  that ends at the point survives (the first in authored order if neither or both end there) and
  runs to the other line's far end. The other line, the point and every constraint on them are
  removed. The survivor keeps a length constraint equal to its new solved length (under its own ID
  if it had one), and a horizontal or vertical constraint only if its new ends still share y or x.
  The replay decides whether the result is fully constrained. A refused replay records nothing.
  Deleting a sketch line is removing the vertex at its end (acceptance case T11).
- Both operations transfer conditions through `changeRecord(before, after)` in the same step.
  Positions come from `points_mm`, the solved sketch points by ID that the worker adds to each
  replay reply. Both refuse a line with a side split (`CAD_SKETCH_PROFILE`; merge the halves
  first) and an outline of three vertices.
- **Saved heat results.** Studio checks an embedded version 4 document with the full reader. Its
  `outward_w` keys are the faces of all its conditions.
