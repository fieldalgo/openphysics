# CAD document version 5: workplanes on faces, circles and arcs, features, face sources

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v5.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 4](cad_document_v4.md) · [Version 6](cad_document_v6.md)

**Status: contract, implemented.** This page is the contract for the third stage of Studio CAD,
basic parametric modelling. Studio and the CAD worker read, validate and save version 5, upgrade
versions 1–4, and build, edit and measure every construct of this page; every case of the
[stage 3 acceptance corpus](cad_parametric_acceptance.md) runs. Meshing and the heat solve stay
limited as section 10 says; [version 6](cad_document_v6.md) widens them. A later change
may amend this page. The amending change must edit
this page, its Korean counterpart and the affected tests together.

Version 5 extends [version 4](cad_document_v4.md). It keeps the version 4 identifiers, units, face
reference grammar, conditions, transfer rule and undo rules. Where this page does not restate a rule,
the version 4 section named here applies unchanged. Version 5 adds:

- sketches on any plane, on a planar face of the model, or on a plane offset from either;
- circles, arcs, construction curves and more sketch constraints, with diagnostics that say which
  entities are free and which constraints conflict;
- several sketches and features in one ordered feature list: extrude, revolve, hole and boolean, with
  new, join, cut and intersect operations;
- face sources and references for faces that the new features create, and how those faces follow
  later features;
- feature tree editing: change a feature's parameters or sketch, move it, delete it, and drag the
  planar faces of an extrusion.

Meshing and the heat solve keep the version 4 shape class in this version (section 10). Curved
faces, faces with holes and several bodies are modelled, saved and measured, but not meshed. That
belongs to stage 4.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 5,
  "name": "Bracket",
  "unit": "mm",
  "next_id": 10,
  "workplanes": [{"id": "wp4", "on_face": "body3/extrude2/sketch1/end", "offset": 0}],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY",
     "points": [{"id": "a", "xy": [0, 0]}, {"id": "b", "xy": [40, 0]},
                {"id": "c", "xy": [40, 20]}, {"id": "d", "xy": [0, 20]}],
     "lines": [{"id": "bottom", "start": "a", "end": "b"}, {"id": "right", "start": "b", "end": "c"},
               {"id": "top", "start": "c", "end": "d"}, {"id": "left", "start": "d", "end": "a"}],
     "arcs": [], "circles": [],
     "constraints": [{"id": "origin", "kind": "origin", "point": "a"},
                     {"id": "align-bottom", "kind": "horizontal", "line": "bottom"},
                     {"id": "align-right", "kind": "vertical", "line": "right"},
                     {"id": "align-top", "kind": "horizontal", "line": "top"},
                     {"id": "align-left", "kind": "vertical", "line": "left"},
                     {"id": "width", "kind": "length", "line": "bottom", "value": 40},
                     {"id": "height", "kind": "length", "line": "right", "value": 20}]},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 6, "flip": false},
    {"op": "sketch", "id": "sketch5", "plane": "wp4",
     "points": [{"id": "p6", "xy": [20, 10]}], "lines": [], "arcs": [], "circles": [],
     "constraints": [{"id": "k7", "kind": "coordinate", "point": "p6", "axis": "x", "value": 20},
                     {"id": "k8", "kind": "coordinate", "point": "p6", "axis": "y", "value": 10}]},
    {"op": "hole", "id": "hole9", "sketch": "sketch5", "body": "body3", "diameter": 8,
     "depth": "through"}
  ],
  "conditions": []
}
```

The workplane `wp4` lies on the top cap of the plate, with the frame of `sketch1` moved up by the
depth (section 4). The hole centre is dimensioned from that frame's origin.

Readers refuse unknown keys at every level and a `version` newer than they support
(`CAD_VERSION_NEWER`), as in version 4 section 1. All keys shown are required unless this page marks
them optional. Empty lists are written as `[]`. An optional key is written only when it differs from
its default, so that saving is byte-stable.

## 2. Identifiers

Version 4 section 2 applies. New entities take the prefixes `arc`, `circle`, `revolve`, `hole` and
`boolean`. `#` stays reserved (section 7).

## 3. Units

Version 4 section 3 applies. In addition:

- Lengths in the document unit: sketch coordinates and circle radii, the values of `length`,
  `coordinate`, `distance`, `radius` and `diameter` constraints, extrusion and hole depths, hole
  diameters, workplane origins and offsets. A unit change scales all of them by the exact ratio.
- Angles are in degrees: `angle` constraints and revolve angles. A unit change leaves them unchanged.
- The value bounds of version 4 apply after conversion to millimetres: 10⁻⁵–10⁶ mm for lengths, and
  |value| ≤ 10⁶ mm for coordinates, `coordinate` values and workplane offsets, which may be zero or
  negative. Angles lie in (0, 360] for a revolve and in (0, 180) for an `angle` constraint.

## 4. Workplanes

A sketch's `plane` names a built-in plane (`XY`, `YZ`, `ZX`, as in version 4 section 4) or a workplane
ID. The worker builds sketches on all of them; `CAD_PLANE_UNSUPPORTED` is no longer produced by a
version 5 worker. A workplane is one of:

- **Explicit:** `{"id", "origin", "x_axis", "normal"}`, as in version 4.
- **On a face:** `{"id", "on_face": <face reference>, "offset": <length>}`. The plane lies on the
  named planar face, moved by `offset` along the face's outward normal (a negative offset moves it
  into the material). Its frame comes from the feature that created the face, never from the trimmed
  face shape or a kernel index, so a sketch on a face moves with the face when dimensions change:

  | Face | Origin | `x_axis` | Normal |
  |---|---|---|---|
  | extrusion `end` | the sketch plane origin moved by the signed depth | the sketch plane's | the extrusion direction |
  | extrusion `start` | the sketch plane origin | the sketch plane's | opposite to the extrusion direction |
  | extrusion side of a sketch line, or one of its split children | the line's solved start point on the sketch plane | the line's direction, start to end | outward |
  | revolve `start` (angle < 360) | the sketch plane origin | the sketch plane's | outward |
  | revolve `end` (angle < 360) | the sketch plane origin turned by the angle about the axis | the sketch plane's, turned | outward |
  | hole `floor` | the hole centre on the floor | the hole sketch plane's | outward (toward the opening) |

  `y_axis = normal × x_axis` as for every plane. A face of another kind, or a face that is not planar,
  is refused with `CAD_PLANE_FACE`. The face is looked up in the model built by the commands before the
  sketch that uses the workplane. If its reference does not resolve there, the sketch is refused with
  `CAD_REF_UNRESOLVED` at `/workplanes/<i>/on_face`.

An edit that leaves a face-attached plane without its face is refused, and the last valid model is
kept (section 9). The user moves the sketch to another plane first.

## 5. Sketches

A sketch is `{"op": "sketch", "id", "plane", "points", "lines", "arcs", "circles", "constraints"}`.
Sketch coordinates `[x, y]` are in the plane's frame. Point and circle positions are the solver's
starting values; the constraints decide the shape.

- **Line:** `{"id", "start", "end"}`.
- **Arc:** `{"id", "center", "start", "end"}`, counterclockwise about `center` in the sketch frame from
  `start` to `end`. Its radius is `|start − center|`, and the solver keeps `|end − center|` equal.
- **Circle:** `{"id", "center", "r"}`, with `r` the starting radius.
- Any curve may carry `"construction": true` (optional, default false). Construction curves take part
  in constraints but not in profiles.

**Profiles.** The non-construction curves must form closed loops: every endpoint is shared by exactly
two curve ends, and a circle is a loop by itself (else `CAD_SKETCH_OPEN`). Two curve ends share an
endpoint when they name the same point, or points joined by kept `coincident` constraints (a snap
onto a point writes one, see below); such a group of points is one vertex of the loop. The loops must not cross
or touch. A loop inside another loop is a hole in it, and a loop inside a hole is a new region. The
regions found this way are the sketch's profile. A feature uses every region of its sketch. A sketch
with no curves holds only points; it is valid only for a hole.

**Constraints.** Each constraint has an `id` and a `kind`, and refers only to entities of its own
sketch:

| Kind | Fields | Meaning |
|---|---|---|
| `fixed` | `point` | the point stays at its stored position |
| `origin` | `point` | the point is at the plane origin |
| `coincident` | `points: [p, q]` | two points coincide |
| `point_on` | `point`, `curve` | the point lies on a line, arc or circle |
| `midpoint` | `point`, `line` | the point is the line's midpoint |
| `horizontal`, `vertical` | `line` | parallel to the sketch x or y axis |
| `parallel`, `perpendicular` | `lines: [l, m]` | two lines |
| `equal` | `curves: [c, d]` | equal length (two lines) or equal radius (two arcs or circles) |
| `tangent` | `curves: [c, d]` | a line and an arc or circle, or two arcs or circles, tangent where they meet or touch |
| `concentric` | `curves: [c, d]` | two arcs or circles share a centre |
| `length` | `line`, `value` | line length |
| `coordinate` | `point`, `axis` (`x` or `y`), `value` | the point's signed coordinate in the plane frame; may be zero or negative |
| `distance` | `from`, `to`, `value` | point to point, or point to line (perpendicular) |
| `radius`, `diameter` | `curve`, `value` | of an arc or circle |
| `angle` | `lines: [l, m]`, `value` | angle in degrees from `l` to `m`, counterclockwise |

`length`, `coordinate`, `distance`, `radius`, `diameter` and `angle` are **dimensions**: Studio edits
their `value` in place (version 4 section 7).

**Diagnostics.** Every replay that solves a sketch reports, for each sketch, `degrees_of_freedom`,
`free` (the IDs of points and curves that the constraints do not fully determine), `conflicting` and
`redundant`. Both lists are taken in document order: a constraint is `conflicting` when it cannot hold
together with the constraints before it that are kept, and `redundant` when those constraints already
imply it. Neither kind is kept, and `degrees_of_freedom` and `free` count the kept constraints only.
For a fully dimensioned rectangle followed by a second length on its top side, only that last
constraint is conflicting. A feature may only use a sketch that has zero degrees of freedom and no conflicting or
redundant constraints. Otherwise the feature is refused with `CAD_SKETCH_CONSTRAINTS`, and the
refusal's `params` carry `sketch`, `degrees_of_freedom`, `free`, `conflicting` and `redundant`. A sketch that no
feature uses yet may be under-constrained: it replays from its stored positions and reports its
diagnostics, so the user can see what is still free. Studio writes the explanation in English and
Korean from these fields.

**Snaps** are a Studio drawing aid. A snap writes an explicit constraint in the same editing
operation: onto a point gives `coincident`, onto a curve gives `point_on`, onto the horizontal or
vertical gives `horizontal` or `vertical`, onto a midpoint gives `midpoint`. A grid snap only sets the
stored coordinates. Nothing implicit is stored.

## 6. Features

`commands` is the feature list, in order. A command may refer only to entities that earlier commands
define (else `CAD_FEATURE_ORDER` at its path). Each sketch is used by at most one feature
(`CAD_SKETCH_REUSED`). Every feature names in `body` the body it creates (operation `new`) or the
existing body it changes.

A body that an earlier `boolean` consumed no longer exists. A later command that names it in `body`
or `tools` is refused with `CAD_FEATURE_ORDER` at the command's path, with `params`
`{"body": <the body>, "consumed_by": <the boolean's ID>}`; moving the command before the boolean
cures it. A `boolean` lists at least one body in `tools`, none of them its own `body` and none twice
(else `CAD_SCHEMA` at `/commands/<i>/tools`). Both checks read the document alone, so Studio and the
worker refuse alike, before any geometry is built.

| Command | Fields | Notes |
|---|---|---|
| `extrude` | `sketch`, `body`, `operation`, `depth`, `flip` | Along the sketch normal (`flip`: opposite) by `depth`. `start` is the cap on the sketch plane, `end` the cap at the depth. |
| `revolve` | `sketch`, `body`, `operation`, `axis`, `angle`, `flip` | `axis` is a construction line of the sketch, directed start to end, or `"x"` or `"y"` for a sketch axis through the plane origin. Turns counterclockwise about the axis direction (right-handed; `flip`: clockwise) by `angle` degrees. The profile must lie on one side of the axis and may touch it (else `CAD_REVOLVE`, `params.reason` `crosses`); an axis line that is not a construction line is `CAD_REVOLVE` `axis`, and a revolve the kernel refuses `CAD_REVOLVE` `kernel`. At 360 degrees there are no caps. |
| `hole` | `sketch`, `body`, `diameter`, `depth` | One cylindrical hole at each point of a points-only sketch, from the sketch plane against its normal. `depth` is a length from the sketch plane (flat floor) or `"through"` (on through the whole body). The plane may lie outside the body; a hole is `apart` only if its tool does not meet the body. |
| `boolean` | `body`, `operation`, `tools` | `union`, `cut` or `intersect` of `body` with the listed bodies, which are consumed. |
| `split_side` | `line`, `children` | As in version 4, on a side of any extrusion. |

`operation` of `extrude` and `revolve` is `new`, `join`, `cut` or `intersect`. `join`, `cut` and
`intersect` combine the feature's solid with `body`. A `hole` is a cut.

**Bodies.** After the replay the model is the set of bodies that are made and not consumed. Each body
must be one connected solid. A result that is empty, or that falls into several pieces, is refused
with `CAD_BOOLEAN` (or `CAD_HOLE`), and so is a cut, hole or intersection whose tool does not meet its
body. The `params.reason` is `empty`, `disconnected`, `apart` or `kernel`. A tool meets its body
only when their volumes overlap: a cut, hole or intersection whose tool touches the body only along
a face or an edge is `apart`. A union or join of two bodies that share a face merges them into one;
bodies that share only an edge stay two pieces and are `disconnected`.

## 7. Face sources and references

**References.** The grammar of version 4 section 5 is extended by feature kind:

| Feature | Reference |
|---|---|
| extrude | `<body>/<extrude>/<sketch>/start`, `…/end`, `…/side/<line, arc or circle>`, `…/side/<split child>` |
| revolve | `<body>/<revolve>/<sketch>/start`, `…/end`, `…/side/<line, arc or circle>` |
| hole | `<body>/<hole>/<sketch>/wall/<point>`, `…/floor/<point>` |

`<body>` is the body that holds the face now. Each sketch curve sweeps one face: a circle extruded
gives one cylindrical side, not two halves. A revolve curve on the axis sweeps no face. A boolean
creates no faces of its own. Version 1–4 references are version 5 references with the same meaning.

**Sources (worker protocol 4).** Protocol 3 sources (version 4 section 5) gain:

| Source | Face |
|---|---|
| `<sketch>/arc/<arc>`, `<sketch>/circle/<circle>` | the side swept by an arc or a circle |
| `<feature>/cap/start`, `<feature>/cap/end` | the caps of an extrusion or of a revolve under 360 degrees |
| `<hole>/wall/<point>`, `<hole>/floor/<point>` | the wall and the floor of one hole |

A face keeps its sources through later features by the kernel's exact face history: a face kept,
or trimmed differently (`Modified`), keeps its sources; a face merged from several faces lists all of
their sources; a face made new by an operation has none. A `join` or `union` merges coplanar faces
that meet along an edge into one face, which lists the sources of both. `cut` and `intersect` do
not merge: a face that lies on coincident faces of both operands, such as the cap of an intersection
of two boxes of equal height, is `Modified` from one operand's face as the kernel reports it (the
operand named in `body`), lists that one source and has a reference. A face split into pieces gives each piece the
same source. Where the kernel reports no exact history for a step, the worker refuses the feature with
`CAD_WORKER` and `params.reason` `history`; it never falls back to a guess by position or by
sampling. If this blocks a registered acceptance case, a fallback is decided by an amendment of this
page, not by the implementation.

The reference rule of version 4 section 5 then applies unchanged: a face has a reference only when it
has exactly one source and no other face carries that source. **So the pieces of a face split by a
later feature are ambiguous in this version**, and so is a merged face. They are listed in
`unresolved_sources`, they cannot take a condition and they cannot host a workplane. Naming the
pieces of a split face is left for a later version; `#` stays reserved for it.

**Reply.** A protocol 4 reply of a model lists `bodies`, each `{"id", "measure", "face_table"}`. A
`face_table` entry is the protocol 3 entry plus `surface` (`plane`, `cylinder`, `cone`, `sphere`,
`torus` or `other`). `sketches` is an object keyed by sketch ID; each value holds that sketch's
diagnostics (section 5): `degrees_of_freedom`, `free`, `conflicting` and `redundant`. Solved sketch
points keep the `points_mm` form of version 4: one object keyed by point ID (IDs are unique in the
document), each point in its own sketch's plane frame.

Each body also carries `mesh`, the version 4 display mesh of that body alone (`vertices_mm`,
`triangles`, `owners`, `edges_mm`, `edge_faces`); its `owners` are that body's face indices, so a
picked triangle `t` of body `k` is the entry of `bodies[k].face_table` whose `index` is
`owners[t]`. The protocol 3 top-level `body`, `measure`, `face_table` and `mesh` are not sent in
protocol 4: `bodies` is the only place, and a one-body model is the version 4 mapping under
`bodies[0]`. The change that switches the worker to protocol 4 moves every reader of those
top-level fields, in any part's file, in the same landing, so the worker and Studio never disagree
on main.

**Change records.** `changeRecord(before, after, {tables})` builds the version 4 section 6 change
record for any edit, including the feature tree edits of section 9, from the protocol 4 face tables of
the two replays: for each source whose faces differ, one item from the old faces to the new faces,
joined so that every item lists complete sets. A source whose face moves to another body only renames
the `<body>` part; that is one item with one parent and one child, so a condition follows it (rule 3).
Faces split into ambiguous pieces have no resolved successor, so a condition on the old face becomes
`unresolved` with reason `split` and no candidates (rule 5). A merged face has no reference either, so
a condition on any of its parents becomes `unresolved` with reason `merge` and no candidates, even
when the condition holds all of the parents (rule 4 applies in place of rule 3, which needs a
reference for the successor). Neither condition is silently put on a piece or on the merged face.

An edit that changes a feature's `operation` keeps the sources of the faces it sweeps, but a boss side
and a pocket wall are different surfaces for the user. Such an edit therefore gives every face whose
sources name that feature or its sketch no successor in the change record, so a condition on them
becomes `unresolved` with reason `deleted` and no candidates (rule 2). The user reselects.

## 8. Conditions

Version 4 section 6 applies unchanged, including the transfer rule. A condition may name a face of any
surface kind. Meshing and solving are limited by section 10.

## 9. Editing operations, the feature tree and undo

Version 4 section 7 applies: one user action is one history entry, only successful replays are
recorded, undo and redo restore byte-identical JSON. The feature tree is a view of `commands` in
order, with each sketch shown under the feature that uses it. Its editing operations are:

| Operation | Effect | Refused with |
|---|---|---|
| add a sketch or a feature | appended at the end of `commands`, IDs from `next_id` | the replay's code |
| edit a feature | change its parameters (`depth`, `angle`, `flip`, `operation`, `diameter`, `axis`, `tools`, `body`) | the replay's code |
| edit a sketch | change its curves, constraints or `plane` as one operation per user action; a snap is part of the action that made it | the replay's code |
| edit dimensions | one Apply writes the `value` of one or more dimensions | the replay's code |
| move a feature | moves a command to another position | `CAD_FEATURE_ORDER` if a command would come before one it refers to |
| delete a feature | removes the command and the sketch it uses | `CAD_FEATURE_IN_USE` while a later command or a workplane refers to it; `params.dependents` lists them |

A command or workplane **refers to** a feature when one of its fields names the feature, its sketch or
an entity of that sketch, the body the feature creates, or a face reference whose feature part is the
feature. `params.dependents` lists the direct referrers only, in document order; the user deletes from
the end of the chain.
| drag a face | see below | the replay's code |

Each operation computes its change record (section 7) and applies the transfer rule in the same step.
A refused operation leaves the document, the history and the selection unchanged, and the last valid
model stays on screen. The refusal names the command or workplane by `path`.

**Dragging faces.** A drag edits exactly one stored dimension and is recorded on release:

- the `end` cap of an extrusion edits its `depth`. The `start` cap is not draggable in this version,
  because moving it would move the sketch plane;
- a side of a sketch line edits the one `length` or `distance` dimension that sets that line's offset,
  when the sketch has exactly one such dimension (the version 4 rectangle drag);
- every other face is not draggable, and Studio says which dimension to edit instead.

## 10. Meshing and the heat solve in this version

Meshing (`--plc`) and the heat solve accept the version 4 shape class only: one body whose faces are
all planar and each bounded by one loop. Any other model is refused with `CAD_MESH_UNSUPPORTED` before
meshing, with `params.reason` one of `bodies` (more than one body), `curved` (a face that is not
planar) or `inner_loop` (a face with a hole in it). When several apply, the first in that order is
given. An unresolved condition is checked first: `CAD_UNRESOLVED` (version 4 section 6) comes before
`CAD_MESH_UNSUPPORTED`. Stage 4 widens this class. The refusal is not an
error in the model, so the model stays editable and savable.

A face without a reference (a merged face, or a piece of a split face) is meshed and solved as an
insulated face, like every face without a condition. It is tagged internally by its body and its
position in that body's `face_table`; the tag is not a reference, cannot take a condition and is not
written to a document or a saved result. Sources left with no face, as when a cut removes a tool's
caps, do not by themselves refuse meshing; a condition that does not resolve still does.

## 11. Refusal codes

The version 4 section 8 codes apply. Refusals may carry `params`, an object of values that Studio
uses to word the message. New codes:

| Code | Meaning |
|---|---|
| `CAD_PLANE_FACE` | a workplane on a face that is not planar or whose frame this page does not define |
| `CAD_SKETCH_REUSED` | a sketch used by two features |
| `CAD_FEATURE_ORDER` | a command refers to a later entity or to a body an earlier boolean consumed, or a move would make it do so |
| `CAD_FEATURE_IN_USE` | a feature that a later command or a workplane refers to cannot be deleted |
| `CAD_REVOLVE` | the profile crosses the axis, the axis is invalid, or the kernel refused the revolve; `params.reason` `crosses`, `axis` or `kernel` |
| `CAD_HOLE` | a hole sketch with curves or without points, a hole that misses its body, or a kernel failure; `params.reason` `sketch` or one of section 6 (`empty`, `disconnected`, `apart`, `kernel`) |
| `CAD_BOOLEAN` | an empty, disconnected or kernel-refused result, or a tool apart from its body |
| `CAD_MESH_UNSUPPORTED` | a model outside the meshing class of section 10 |

`CAD_SKETCH_CONSTRAINTS` gains the `params` of section 5. `CAD_EXTRUDE` keeps its meaning for
extrusions. A change that adds a code adds it to this table in both languages.

## 12. Compatibility

- **Reading.** Readers accept versions 1–5. Versions 1–3 are upgraded to version 4 as in version 4
  section 9, then version 4 to version 5: `version` becomes 5; each sketch gains `"arcs": []` and
  `"circles": []`; each extrusion gains `"operation": "new"` and `"flip": false`. References,
  conditions, IDs and `next_id` are unchanged.
- **Saving** writes version 5. An upgraded file replays with the same measures, the same resolved
  references and the same conditions as the original.
- **Older Studio builds** read at most version 4 and refuse version 5 with `CAD_VERSION_NEWER`.
- **Saved CAD heat results** keep their embedded document at the version it had (2–4, or 5 for new
  runs). Recomputing upgrades the embedded document only in memory.

## 13. Who changes what

| Part | Owns | Delivers |
|---|---|---|
| Schema and feature list | `workspace-cad-schema.mjs`, `workspace-cad-document.mjs`, a new `workspace-cad-features.mjs`, `tools/studio_cad/document.rs`, `cad_replay.py` input checks, `workspace-cad-heat-record.mjs` | Version 5 read, validate and save; upgrades from versions 1–4; unit change for the new lengths; the document side of the section 9 operations (add, edit, move, delete, with `CAD_FEATURE_ORDER`, `CAD_FEATURE_IN_USE`, `CAD_SKETCH_REUSED`) |
| Worker sketches and planes | a new `tools/studio_cad/sketch.rs` and `tools/studio_cad/planes.rs`, the sketch part of the `replay.rs` command loop | Circles, arcs, construction curves and the section 5 constraints; profiles with holes and several regions; diagnostics; built-in, explicit and face-attached planes with offsets; extrusions on any plane; case N3b |
| Worker features and face sources | `tools/studio_cad/faces.rs`, a new `tools/studio_cad/features.rs`, the feature part of the `replay.rs` command loop and the reply, `cad_mesh.py`, `workspace-cad-changes.mjs` | Extrusion operations, revolve, hole and boolean; protocol 4 sources and references through the kernel history; change records for the section 9 edits; the section 10 refusal |
| Studio editing | `workspace-cad-panel.mjs`, `workspace-cad-plane.mjs` (the sketch canvas), `workspace-cad-drag.mjs`, `workspace-cad-language.mjs`, `workspace-cad-ko.mjs`, the CAD wiring in `workspace-model3d-view.mjs`, new `workspace-cad-sketcher.mjs` and `workspace-cad-tree.mjs` | Picking a plane or a planar face; line, circle and arc tools with snaps; dimension and constraint editing with the diagnostics in English and Korean; the feature tree; face drags; one history entry per action |

`workspace-cad-selection.mjs`, `workspace-cad-boundaries.mjs`, `workspace-cad-topology.mjs`,
`workspace-cad-history.mjs`, `workspace-cad-mesh.mjs`, `workspace-cad-heat.mjs` and `cad_heat.py` keep
their version 4 behaviour; a part that must change one of them coordinates through this page. The
transfer of conditions keeps one path, `changeRecord → applyChangeRecord`.

`replay.rs` becomes a dispatcher. The schema part owns its input types, the worker sketch part the sketch steps, the worker feature part the feature steps
and the reply. Whichever part lands second rebases. Acceptance cases and their independent expected
values are registered separately from all four parts.

## 14. Implementation notes

Version 4 section 11 applies where it does not conflict with this page. Notes that record how the
version 5 implementation reads the rules above are added here by the implementing parts.

- **Reader and writer.** `workspace-cad-schema.mjs` (Studio) and `tools/studio_cad/document.rs`
  (worker) apply the same checks and the same upgrade, and give the same code and pointer for each
  document error (`tests/simcase/studio_cad_schema.cjs`). A version 4 file is checked against the
  version 4 grammar first, with pointers into the file as written: a key that version 5 adds is
  `CAD_SCHEMA`, a face-attached plane is still `CAD_PLANE_UNSUPPORTED`, and a command that names a
  later sketch is `CAD_ID_UNKNOWN`. It is then upgraded (section 12) and checked as version 5.
  Versions 1–3 are upgraded to version 4 as before, then to version 5. The upgrade writes the keys in
  the order of section 1.
- **Order and reuse.** A field that names an entity defined by a later command (a sketch, a line of a
  sketch, a body that a `new` feature creates, or the feature part of a face reference on which the
  sketch's workplane lies) is `CAD_FEATURE_ORDER` at the command's path, `/commands/<i>`; the first
  such command in document order is named. A name that no command defines stays `CAD_ID_UNKNOWN` at
  the field's path. The second feature that uses a sketch is `CAD_SKETCH_REUSED` at its command path.
  The body of `join`, `cut`, `intersect`, a hole and a boolean, and each boolean tool, must be made by
  an earlier `new` feature and not consumed by an earlier boolean; a consumed body is refused as
  section 6 says, with `params` `{body, consumed_by}`, in both readers.
- **Sketch entities.** A constraint field of the wrong kind (a `line` that names an arc, the `curve`
  of a `radius` that names a line) is `CAD_ID_UNKNOWN` at that field. A pair that the constraint
  cannot join (`equal` of a line and a circle, `tangent` of two lines) is `CAD_SCHEMA` at its
  `curves`. A revolve
  `axis` must be `x`, `y` or a line of its sketch (`CAD_ID_UNKNOWN`); that the line is a construction
  line is checked by the worker (`CAD_REVOLVE`), and so is a hole sketch with curves (`CAD_HOLE`).
  `construction: false` is accepted and kept as written; writers leave it out.
- **Face-attached planes.** The reader checks that `on_face` is a reference string and that its
  feature part is not made after the sketch that uses the plane. Whether the face exists and is
  planar is decided by the worker (`CAD_REF_UNRESOLVED`, `CAD_PLANE_FACE`).
- **Worker scope.** The worker solves every sketch, with all curves and constraint kinds of section 5,
  on `XY`, `YZ`, `ZX`, explicit and face-attached workplanes, and reports its diagnostics. It builds the
  features in document order, so a sketch on a face finds the face in the model built so far, and
  replies with worker protocol 4 (section 7).
- **Sketch steps.** A `coordinate` is held by a fixed helper point at the value on the axis and the
  solver's "same x" or "same y" relation, because the solver's axis distance is unsigned. When all
  constraints solve together, `redundant` is the solver's order-based list plus exact repeats of an
  earlier constraint. Otherwise the constraints are added one at a time in document order from the
  stored positions, and each one that does not solve with the kept ones is `conflicting`. `free` is
  sorted by ID. Loops are certified by the solver's profile search over the same curves: each loop it
  finds must consist of whole curves, so crossing or touching loops are `CAD_SKETCH_PROFILE`. A
  feature checks `CAD_SKETCH_OPEN` (at the sketch's path), then `CAD_SKETCH_CONSTRAINTS` (at its own
  path), then `CAD_SKETCH_PROFILE` (at the sketch's path).
- **Features.** The kernel turns a partial revolve toward the sketch normal for a positive
  angle, whatever the sign of the axis direction it is given. The worker therefore gives it the angle
  with the sign of the side of the axis the profile lies on (the axis direction × the profile's
  radial points along the normal on the positive side), negated for `flip`; reversing a construction
  axis line mirrors the solid. A cut or intersection whose tool's box does not meet the body's box is
  `apart` before any boolean; a cut whose result keeps every face of the body unchanged and takes no
  face from the tool is `apart` too (a tool that only touches a face or an edge). Bodies that share
  only an edge leave two material regions: `disconnected`. A through hole's cylinder runs from the
  sketch plane against its normal to 1% of the body's box diagonal beyond the box's far corner. A
  `split_side` is applied when its line's extrusion replays, although the command comes later in the
  list. Face areas and centroids in the face table are integrated over each face's exact surface and
  trim, not taken from a display tessellation. `--plc` tags each facet with its face's reference, or
  with `?<body>/<n>` (n, the face's position in that body's face table) for a face without one. A
  condition that names faces needs a solid; one left with unresolved items only (its feature was
  deleted) does not, so such a document replays and is refused for meshing with `CAD_UNRESOLVED`.
- **Saved heat results.** Studio checks an embedded version 4 or 5 document with the full reader of
  its own version. `cad_heat.py` reads the conditions of version 4 and 5 documents alike. In a run
  saved with its maps, a surface face with a reference has that one name and its boundary triangles
  in `field.boundary_faces`; a face without a reference (section 10) has `names: []` and no boundary
  entry, so its internal tag is never written. A name is a face reference of the run's document
  (`<body>/<feature>/<sketch>/…`, with a feature of its commands), never a tag. Every boundary entry
  belongs to a named face, and each face keeps its triangle count.
- **Feature list operations.** `workspace-cad-features.mjs` holds the document side of section 9:
  `addCommands`, `addSketch`, `addFeature`, `editFeature`, `moveFeature`, `deleteFeature` and
  `featureDependents`. Each maps a valid document to a valid one and leaves its input unchanged, or
  throws the reader's refusal; the caller replays the result, builds the change record and records
  the history entry. `addSketch` takes the sketch ID from `next_id`, then the IDs of the points,
  curves and constraints given without one (`p`, `l`, `arc`, `circle`, `k`); with `on_face` it first
  makes the workplane (`wp`, offset 0 unless given). `addFeature` takes the feature ID, then the
  body of a `new` extrusion or revolve, then the two children of a side split, so a part drawn from
  a blank document has the IDs of the corpus fixtures (`sketch1`, `extrude2`, `body3`, `wp4`,
  `sketch5`, `p6`, `hole7`). `moveFeature(doc, id, to)` puts the command at index `to` of the new
  list. `deleteFeature` removes a command and the sketch it uses; a workplane on one of its faces is
  kept until the user deletes it. `editFeature` changes only the parameters of section 9 for that
  command (others are `CAD_SCHEMA` at their path).
- **Unit change.** `changeCadUnit` also scales circle radii, the values of `coordinate`, `distance`,
  `radius` and `diameter` constraints, hole diameters and depths, and workplane offsets, with one
  rounding as in version 4 section 11. Angles are not changed.
- **Dimensions, sketch edits and workplanes.** `editDimensions(doc, values)` writes one Apply of
  dimension values keyed `<sketch>/<constraint>`, for every kind of section 5 (a constraint that is
  not a dimension is `CAD_SCHEMA` at its path). `editSketch(doc, id, edit)` changes a sketch's plane
  and adds or removes entities in one operation; removing an entity removes the constraints that
  name it. `addWorkplane` adds an explicit or face-attached workplane with an ID from `next_id`.
  `rebuildFromBlank(doc)` replays a document as these add operations from a blank one, taking from
  `next_id` each ID that `next_id` gives at that point. Every add operation that is given an ID moves
  `next_id` past that ID's integer suffix (`reserveIds`, the rule an upgrade applies, version 4
  section 2), so no later ID from `next_id` can repeat it.
