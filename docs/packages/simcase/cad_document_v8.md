# CAD document version 8: shells, patterns and drafts

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v8.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 7](cad_document_v7.md) · [Version 9](cad_document_v9.md)

**Status: contract, implemented.** This page is the contract for the second part of the fifth stage of
Studio CAD (5b): shells, patterns and drafts on any body, imported or built. Studio and the CAD worker
read and validate version 8 and upgrade it, and versions 1–7, to the current version, which they save
([version 9](cad_document_v9.md) since stage 5c); the worker builds the shells, patterns and drafts of
this page and meshes faces on cones. All 40 stage 5b cases of the
[stage 5 acceptance corpus](cad_part_acceptance.md#stage-5b-shells-patterns-and-drafts) are wired and
run; T3 (a steeper cone neck), registered as an open item until stage 5d, runs since the boundary sag
of [version 9](cad_document_v9.md) section 7. A later change may amend this page. The amending change must edit this
page, its Korean counterpart and the affected tests together.

Version 8 extends [version 7](cad_document_v7.md). Where this page does not restate a rule, the
version 7 section applies unchanged, and through it versions 6, 5 and 4. Version 8 adds:

- a `shell` feature that hollows a body to a constant wall thickness, leaving chosen faces open;
- a `pattern` feature that repeats earlier features of a body along a line, about an axis or in a
  mirror plane, each copy applied to the same body with its feature's own operation;
- a `draft` feature that tilts faces of a body by an angle about a neutral plane;
- the face sources and references of the faces these features make, and their refusals;
- a lattice for faces on cones, so that drafted cylinders mesh as planes and cylinders do.

Sweeps and lofts (stage 5c), variable thickness, closed hollows without an open face, patterns of
bodies, of fillets or of imports, assembly constraints, transient heat, Joule heating and structures are
not in this version.

The kernel is the one version 7 names (SolidCraft v0.55.0, `021f71592a29056834e713a49926b41980b15825`).
Its shell and draft operations and its booleans build the features below. The kernel lists inputs it
fails on (`tests/KNOWN_FAILING_TESTS` of that revision); section 6 names how they are refused.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 8,
  "name": "Heat sink",
  "unit": "mm",
  "next_id": 17,
  "files": [],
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
     "depth": 4, "flip": false},
    {"op": "sketch", "id": "sketch5", "plane": "wp4",
     "points": [{"id": "p6", "xy": [8, 10]}], "lines": [], "arcs": [],
     "circles": [{"id": "pin", "center": "p6", "r": 2}],
     "constraints": [{"id": "k7", "kind": "coordinate", "point": "p6", "axis": "x", "value": 8},
                     {"id": "k8", "kind": "coordinate", "point": "p6", "axis": "y", "value": 10},
                     {"id": "k9", "kind": "radius", "curve": "pin", "value": 2}]},
    {"op": "extrude", "id": "extrude10", "sketch": "sketch5", "body": "body3", "operation": "join",
     "depth": 20, "flip": false},
    {"op": "pattern", "id": "pattern11", "body": "body3", "features": ["extrude10"], "kind": "linear",
     "direction": {"plane": "XY", "axis": "x", "flip": false}, "spacing": 8, "count": 4},
    {"op": "draft", "id": "draft12", "body": "body3", "angle": 2, "neutral": "wp4", "flip": false,
     "faces": ["body3/extrude10/sketch5/side/pin", "body3/pattern11/1/extrude10/sketch5/side/pin"]},
    {"op": "sketch", "id": "sketch13", "plane": "XY",
     "points": [{"id": "e", "xy": [60, 0]}, {"id": "f", "xy": [90, 0]},
                {"id": "g", "xy": [90, 20]}, {"id": "h", "xy": [60, 20]}],
     "lines": [{"id": "l1", "start": "e", "end": "f"}, {"id": "l2", "start": "f", "end": "g"},
               {"id": "l3", "start": "g", "end": "h"}, {"id": "l4", "start": "h", "end": "e"}],
     "arcs": [], "circles": [],
     "constraints": [{"id": "anchor", "kind": "fixed", "point": "e"},
                     {"id": "align-l1", "kind": "horizontal", "line": "l1"},
                     {"id": "align-l2", "kind": "vertical", "line": "l2"},
                     {"id": "align-l3", "kind": "horizontal", "line": "l3"},
                     {"id": "align-l4", "kind": "vertical", "line": "l4"},
                     {"id": "box-width", "kind": "length", "line": "l1", "value": 30},
                     {"id": "box-depth", "kind": "length", "line": "l2", "value": 20}]},
    {"op": "extrude", "id": "extrude14", "sketch": "sketch13", "body": "body15", "operation": "new",
     "depth": 15, "flip": false},
    {"op": "shell", "id": "shell16", "body": "body15", "thickness": 1.5,
     "open": ["body15/extrude14/sketch13/end"]}
  ],
  "materials": [{"id": "mat-al", "name": "Aluminium", "thermal_conductivity": 167}],
  "bodies": [{"body": "body3", "material": "mat-al"}, {"body": "body15", "material": "mat-al"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc-base", "kind": "fixed_temperature", "kelvin": 350,
     "faces": ["body3/extrude2/sketch1/start"], "unresolved": []},
    {"id": "bc-pin", "kind": "convection", "coefficient": 25, "ambient_kelvin": 293.15,
     "faces": ["body3/pattern11/3/extrude10/sketch5/side/pin"], "unresolved": []}
  ]
}
```

The plate `body3` carries a pin (`extrude10`) and three copies of it 8 mm apart along x (copies 1 to 3,
section 4). The draft tilts the original pin and copy 1 by 2 degrees about the plate's top face
(`wp4`); a draft's `faces` and a shell's `open` may name a copy's faces. `body15` is a box shelled to
1.5 mm walls, open at its top. The convection condition lies on copy 3's pin.

The other keys and their order are those of version 7 section 1, and the keys of each new command are
written in the order shown (section 4). All keys shown are required. Readers refuse unknown keys at every
level and a `version` newer than they support (`CAD_VERSION_NEWER`). With the `pattern`, `draft` and
`shell` commands and the condition on copy 3 left out, this document at version 7 passes the version 7
reader unchanged.

## 2. Identifiers

Version 7 section 2 applies. The new features take the prefixes `shell`, `pattern` and `draft`, with IDs
from `next_id`.

## 3. Directions, axes and planes

Patterns and drafts name their directions through the planes and faces the document already has, so
that a direction on a face-attached workplane or a face follows it when dimensions change (version 5
section 4):

- a **plane** is a string: a built-in plane (`XY`, `YZ`, `ZX`) or a workplane ID. A mirror's `plane` and
  a draft's `neutral` are planes;
- a **direction** is an object with exactly one of two key sets, written in this order (missing,
  unknown or mixed keys are `CAD_SCHEMA`):
  - `{"plane", "axis", "flip"}`: the plane's `x_axis`, `y_axis` or `normal` (`axis` `"x"`, `"y"` or
    `"normal"`; another value is `CAD_SCHEMA`), reversed when `flip` is true;
  - `{"face", "flip"}`: a face reference, reversed when `flip` is true. A planar face gives its outward
    normal. A face on a cylinder or a cone gives its axis, directed by the feature that made the face:
    an extrusion's side along the extrusion (its `flip` applied), a revolve's side along the revolve
    axis, a hole's wall in the drilling direction; an imported face along the kernel's surface axis,
    which may reverse when the file changes. A face of another kind is `CAD_PLANE_FACE`;
- an **axis** has the same two forms and is a direction placed on a line: through the plane's origin
  for the first form, on the surface axis of the face for the second (so a circular pattern can turn
  about a hole's or a boss's axis; a planar face has no axis and is `CAD_PLANE_FACE`). `flip` reverses
  the axis and so the sense of the right-handed turn.

**References and order.** A workplane named here (in `direction`, `axis`, `plane` or `neutral`) must
exist (`CAD_ID_UNKNOWN` at `/commands/<i>/direction/plane`, `/commands/<i>/axis/plane`,
`/commands/<i>/plane` or `/commands/<i>/neutral`), and the feature of its `on_face` must come before
the command (`CAD_FEATURE_ORDER` at `/commands/<i>`), as for a sketch's plane in version 5 section 14.
For a `face`, readers check that its feature part names a command before this one (`CAD_FEATURE_ORDER`
at `/commands/<i>`, as in version 7 section 6); the worker looks the face up in the model built by the
commands before it (`CAD_REF_UNRESOLVED` at `/commands/<i>/direction/face` or `/commands/<i>/axis/face`).

In this version a `face` here, and a workplane's `on_face`, cannot name a face of a pattern copy, a
shell's inner wall or a drafted face: the worker refuses them with `CAD_PLANE_FACE` at that path (or at
`/workplanes/<i>/on_face`). A draft's `faces` and a shell's `open` may name such faces (section 4). A
merged face has no reference (version 5), so it cannot be named here (`CAD_REF_UNRESOLVED`). A face group
(version 7 section 5) gives a direction only when all its faces give the same one (a cylinder split into
bands); otherwise it is `CAD_PLANE_FACE`.

**Dependents.** A command that names a workplane or a face here refers to the workplane and to the
face's feature: deleting either is `CAD_FEATURE_IN_USE` with the command among `params.dependents`. A
workplane and the first feature that names it may be added in one history entry. Edge directions are
not in this version.

## 4. Shell, pattern and draft features

| Command | Fields | Effect |
|---|---|---|
| `shell` | `body`, `thickness`, `open` | hollows `body` inward to a wall of constant `thickness`, removing the faces of `open` (at least one face) so the hollow opens through them |
| `pattern` | `body`, `features`, `kind`, and per kind the fields below | repeats each feature of `features`, in order, at each copy position; copy `k` (1 to `count` − 1) applies the feature's tool moved by the copy's placement, with the feature's own operation, to `body`; `count` includes the original (copy 0) |
| `draft` | `body`, `faces`, `neutral`, `angle`, `flip` | tilts each face of `faces` by `angle` degrees about its line of intersection with the `neutral` plane; the pull direction is the neutral plane's normal, reversed by `flip`. With `flip` false the body narrows from the neutral plane toward the pull direction (below) |

**Pattern kinds.**

| `kind` | Fields | Copy `k` |
|---|---|---|
| `linear` | `direction` (section 3), `spacing`, `count` | moved by `k × spacing` along `direction` |
| `circular` | `axis` (section 3), `angle`, `count` | turned about `axis`, right-handed, by `k × 360 / count` degrees when `angle` is 360 (the copies evenly around), else by `k × angle / (count − 1)` degrees, so the last copy lies at `angle` |
| `mirror` | `plane` (section 3, a string) | mirrored in the plane; `count` is not written (a written `count` is `CAD_SCHEMA`) and is 2 |

Copies are numbered `k` = 1 to `count` − 1 in the order of the table (increasing distance along the
direction, increasing angle about the axis; the mirror copy is 1). The original feature is copy 0 and is
never written in a reference. Editing `direction`, `axis`, `plane`, `spacing` or `angle` keeps every
copy's `k`; editing `count` adds or removes the copies at the end.

**Keys.** Writers write the keys in this order; readers accept only these keys (`CAD_SCHEMA`):

| Command | Keys |
|---|---|
| `shell` | `op`, `id`, `body`, `thickness`, `open` |
| `pattern` `linear` | `op`, `id`, `body`, `features`, `kind`, `direction`, `spacing`, `count` |
| `pattern` `circular` | `op`, `id`, `body`, `features`, `kind`, `axis`, `angle`, `count` |
| `pattern` `mirror` | `op`, `id`, `body`, `features`, `kind`, `plane` |
| `draft` | `op`, `id`, `body`, `angle`, `neutral`, `flip`, `faces` |

**Fields.**

- `thickness`, `spacing` are lengths in the document unit, 10⁻³–10³ mm after conversion (`CAD_RANGE`),
  scaled by a unit change. `angle` of a draft is 0.1–45 degrees, of a circular pattern 1–360 degrees
  (`CAD_RANGE`); angles are not scaled. A shell's `thickness` is positive and hollows inward; a shell
  has at least one `open` face (a closed hollow is not in this version). A thickness near or above a
  round's radius may be refused (`CAD_SHELL` `kernel`).
- `count` is an integer 2–64 (`CAD_RANGE`). A pattern makes (`count` − 1) × (number of `features`)
  feature applications, a mirror 1 × (number of `features`); for example a `count` of 64 makes 63 with
  one feature and 126 with two. The patterns of a document make at most 256 together: readers add them
  up in command order and refuse the pattern that passes 256 with `CAD_PATTERN` `limit` at
  `/commands/<i>`, `params` `{"applications", "limit"}` (`applications` the total with that pattern).
- `open` and `faces` hold 1–128 face references and none twice (`CAD_SCHEMA`). Readers check the
  feature part of each, which must name a command before this one (`CAD_FEATURE_ORDER` at
  `/commands/<i>`, as in version 7 section 6); the worker refuses a face that does not resolve
  (`CAD_REF_UNRESOLVED` at `/commands/<i>/faces/<j>` or `/commands/<i>/open/<j>`) or that lies on another body
  (`CAD_SHELL` or `CAD_DRAFT` `body`, section 6). They may name faces of pattern copies, inner walls and
  drafted faces.
- `features` holds 1–64 feature IDs and none twice (`CAD_SCHEMA`). Each is an `extrude` or
  `revolve` whose `operation` is `join`, `cut` or `intersect`, or a `hole`, made before the pattern on
  the same `body` (else `CAD_PATTERN` `feature`, `params`
  `{"reason": "feature", "feature": <id>, "cause": "kind" | "new" | "body"}`). A pattern of a pattern, of a fillet, chamfer, face edit, shell, draft or import is
  not in this version.
- Each feature changes its `body`, which must be made by an earlier `new` feature or import and not
  consumed (`CAD_FEATURE_ORDER` with `{body, consumed_by}`, as in version 5 section 6). The editable
  fields are every field but `body` and `kind`.
- A feature that a pattern names, and a feature whose faces a shell's `open` or a draft's `faces` name,
  stay checked through every edit: changing a patterned feature's `operation` to `new` or its `body` is
  `CAD_PATTERN` `feature` (`params.cause` `new` or `body`); moving it to or after the pattern, shell or draft is
  `CAD_FEATURE_ORDER`; deleting it is `CAD_FEATURE_IN_USE` with the pattern, shell or draft among
  `params.dependents`. Later commands may name a patterned feature's faces (a fillet, a draft) as they
  name any face.

**Draft direction.** Each face of `faces` turns about its hinge line, the line where it meets the
neutral plane. With `flip` false, each drafted face leans inward as it goes from the neutral plane along
the pull direction: for a box 20 × 10 × 5 mm on `XY` with neutral plane `XY` (z = 0), pull +z and
tan θ = 1/10, the top face is 19 × 9 mm and the volume is 2780/3 mm³. This defines the sign; the worker
matches the kernel to it. The worker's measurement agrees: drafting only the x = 20 side of that box by
5 degrees gives 1000 − ½ · 5² · tan 5° · 10 = 989.064 mm³. A face that does not contain the pull direction (one that is not parallel to
it) is refused with `CAD_DRAFT` `pull`, and one that does not meet the neutral plane with `CAD_DRAFT`
`neutral` (section 6), both checked by the worker before the kernel runs. A face meets the neutral
plane when the plane lies within the face's extent along the pull direction, its ends included. An
angle at which drafted faces meet each other (such as all four sides of a box narrower than
2 × height × tan θ) is refused by the kernel (`CAD_DRAFT` `kernel`).

The kernel result of each feature must be one connected closed solid (`empty`, `disconnected`, as for
version 5 booleans). A pattern copy whose cut or hole tool does not meet the body is applied as it is
and changes nothing; a copy whose `join` tool does not touch the body makes the body fall apart and is
refused as `disconnected`. A copy of a through hole goes through the body at its copy position: the
worker sizes the copy's tool there, not where the original hole is.

The worker applies the copies of one feature as one boolean: it unites their moved tools, applies the
union with the feature's operation and checks the body once, and traces each face through both
histories to its copy. Tools of copies that meet are merged by the union, and their merged faces have
no reference, as in section 5. When the kernel refuses the united step, the worker applies the copies
one at a time to name the first copy it refuses (`params.copy`).

## 5. Face sources and references

The grammar of version 7 section 5 is extended:

| Feature | Reference | Source (worker protocol 7) |
|---|---|---|
| shell | `<body>/<shell>/inner/<face reference without its body>` | `<shell>/inner/<source>` |
| pattern | `<body>/<pattern>/<k>/<face reference without its body>` | `<pattern>/<k>/<source>` |

A face of a pattern copy, an inner wall and a drafted face cannot be a workplane's `on_face` or a
direction's `face` in this version (`CAD_PLANE_FACE`, section 3).

- **Shell.** Each inner wall is the offset of one outer face, and takes that face's source under
  `<shell>/inner/`: in section 1, the inner wall of `body15/extrude14/sketch13/side/l2` is
  `body15/shell16/inner/extrude14/sketch13/side/l2`. There is one inner wall per outer face; an outer
  face without a reference gives an inner wall without one. Outer faces keep their sources. The kernel
  reports a face of `open` as `Modified` into the rim ring where the wall meets the opening; the worker
  drops that face's source, so the ring has no reference and a condition on the open face becomes
  `unresolved` with reason `deleted`. A face the kernel makes new (a blend at a concave corner) has no
  source.
- **Pattern.** The faces that copy `k` of a feature makes take the sources of the faces the original
  feature makes, under `<pattern>/<k>/`, so every copy's faces have their own references. Source and
  reference are written apart, each with its own tail: in section 1, the source
  `pattern11/2/sketch5/circle/pin` is the face referenced `body3/pattern11/2/extrude10/sketch5/side/pin`. A group of the original (version 7
  section 5) is a group in each copy, with the same count. Faces that copies merge with each other or
  with the body (coplanar faces that touch, such as a boss copy's end cap on a plate) follow version 5,
  exactly as the original feature's faces do: a merged face lists all its sources and has no reference.
  A pattern names features, never a pattern, so a reference holds at most one `<pattern>/<k>` part.
  Readers and the worker tell the parts of a reference apart by the `op` of the command its second part
  names, never by the shape of an ID: IDs need no prefix (version 4 section 2).
- **Draft.** A drafted face is `Modified` and keeps its source; the faces next to it, trimmed by it,
  keep theirs. A draft makes no new face.

The version 5 and 7 rules then apply: a face has a reference only when it has exactly one source and no
other face carries it; a group (version 7 section 5) keeps its reference while its faces are kept one to
one; where the kernel reports no exact history for a step, the worker refuses with `CAD_WORKER`
`history`.

**Change records.** `changeRecord` keeps its version 5–7 rules (the structural rules of version 5
section 9 first, then the sources) and adds the copy rule below. A condition on a face of the original
feature never extends to the copies, nor one on a copy to the original or the other copies: each copy's
faces, and each inner wall, take conditions by their own references. Nothing is put on a face by
position, so no condition lands on the wrong face.

- **Copies and inner walls follow their original.** Every item that a structural rule gives for a
  feature `f` (extrude profiles, hole points, revolve curves, a move to another body) is repeated in the
  same change record for each copy of `f`: `{"from": [X], "to": [Y]}` gives
  `{"from": [<body>/<pattern>/<k>/X'], "to": [<body>/<pattern>/<k>/Y']}` for each `k`, `X'` and `Y'`
  being `X` and `Y` without their body part. The same holds for the inner walls of a shell:
  `<body>/<shell>/inner/X'` to `<body>/<shell>/inner/Y'`. A feature whose faces all end (deleted, or
  rebuilt on another sketch, body or operation) ends its copies and inner walls too.
- **Pattern edits.** Editing `spacing`, `angle`, `direction`, `axis` or `plane` keeps every copy `k`
  and its conditions. Raising `count` adds copies at the end, with no condition; lowering it gives the
  removed copies' faces no successor (rule 2, `deleted`). Removing a feature from `features` does the
  same for its copies; adding one adds copies with no condition; reordering `features` changes no
  reference.
- **Shell edits.** Editing `thickness` keeps the inner walls and their conditions. A face added to
  `open` has no successor (`deleted`), and so has its inner wall; a face removed from `open` comes back
  with its version 5–7 reference and an inner wall, both with no condition. The outer faces keep their
  conditions.
- **Draft edits.** A draft keeps its faces and their conditions; removing a face from `faces` keeps it
  as well (it is no longer tilted).

**Dragging faces.** Version 7 drags are unchanged. A shell's inner wall and a pattern copy's face are
not dragged; their drag names the dimension to edit (the shell's `thickness`, the pattern's `spacing`
or `angle`; the mirror copy's face names the pattern's `plane`). A drafted face keeps the drag of its
source; the draft's `angle` is edited in its row.

## 6. Refusals

New codes, at `/commands/<i>` with `params.reason`:

| Code | Reason | When |
|---|---|---|
| `CAD_SHELL` | `too_thick` | the kernel reports that the wall leaves no room inside the body; no other `params` (the worker does not search for a thickness that fits) |
| `CAD_SHELL` | `kernel` | the kernel refuses the shell (such as a gap in the offset's loops where two cylinders cross under an open face); `params.faces`, the references of the faces involved, when the kernel names them, else omitted |
| `CAD_SHELL` | `body` | a face of `open` lies on another body; `params.face` |
| `CAD_PATTERN` | `feature` | a feature of `features` that a pattern cannot repeat (section 4); `params` `{"reason": "feature", "feature", "cause"}`, `cause` `kind`, `new` or `body` (`reason` keeps one meaning, as `CAD_IMPORT` `hash` takes `params.field` in version 7) |
| `CAD_PATTERN` | `limit` | section 4; `params` `{"reason": "limit", "applications", "limit"}` |
| `CAD_PATTERN` | `kernel` | the kernel refuses a copy; `params` `{"copy", "feature"}`, the copy's `k` and the feature ID |
| `CAD_DRAFT` | `pull` | a face of `faces` does not contain the pull direction (it is not parallel to it, such as a top cap); checked by the worker before the kernel; `params.face` |
| `CAD_DRAFT` | `neutral` | a face of `faces` does not meet the neutral plane; checked by the worker before the kernel; `params.face` |
| `CAD_DRAFT` | `kernel` | the kernel refuses the draft; `params.face` only when the worker can name the face, else omitted |
| `CAD_DRAFT` | `body` | a face of `faces` lies on another body; `params.face` |
| all three | `empty`, `disconnected` | the result is empty or falls into pieces; for a pattern, `params` `{"copy", "feature"}` of the first application that does |

A face of a copy, an inner wall or a drafted face named as a workplane's `on_face` or a direction's
`face` is the version 5 code `CAD_PLANE_FACE` (section 3).

A `kernel` refusal carries `params.message`, the kernel's English text; Studio words every refusal from
its code and its other `params`.

## 7. Meshing

Version 7 section 8 applies, with one change: **faces on cones** are sampled on the lattice of
version 7 section 8, laid in the cone's developed (unrolled) parameter plane, with the same rules for
triangle size and Delaunay flips. Faces on spheres and tori, and of kinds `other` and `bspline`, keep
the version 6 sampling.

A wall thinner than about half the requested size is meshed with tetrahedra about as large as its
thickness, because the mesher refines a facet that the opposite wall encroaches; their count grows
about as (size / thickness)². The estimate before meshing counts that, from a local thickness (the
distance between facing facets of one body), so a model over the element limit is refused before
meshing (`CAD_MESH_LIMIT`). The version 6 and 7 rules about the size and the curve tolerance are
unchanged, and the K2 quality floor of the stage 5a cases applies. The acceptance cases register the
tetrahedron counts and times of thin shells and many-copy patterns.

## 8. Worker protocol 7

Protocol 7 keeps the protocol 6 requests and replies and adds the `shell`, `pattern` and `draft` steps,
their sources (section 5) and refusals (section 6), and the cone lattice (section 7). Studio and the
Python side check protocol 7 and the pinned kernel revision, as before.

## 9. Results and compatibility

**Results.** A run of a version 8 document saves a `cad-steady-heat-v3` record with the version 8
document embedded. The `-v3` reader accepts embedded documents of versions 6–8 and checks each with its
own version's rules. A run of a version 1–5 document embeds its upgrade to version 8.

**Compatibility.**

- **Reading.** Readers accept versions 1–8. A version 7 file is checked against the version 7 grammar
  first (a `shell`, `pattern` or `draft` command in it is `CAD_SCHEMA`), then upgraded: `version`
  becomes 8. Nothing else changes. Versions 1–6 are upgraded to version 7 first, as in version 7
  section 11.
- **Limits.** The limits of version 7 are unchanged: 131 072 bytes for the document without its file
  texts (`CAD_SIZE`) and 10 MiB of files (`CAD_IMPORT` `size`).
- **Saving** writes version 8. An upgraded file replays with the same measures, references, conditions
  and mesh key as the original, except that faces on cones are now sampled on the lattice, so a model
  with such a face gets a new mesh key.
- **Older Studio builds** read at most version 7 and refuse version 8 with `CAD_VERSION_NEWER`.

A change that adds a code adds it to section 6 in both languages.

## 10. Who changes what

| Track | Owns | Delivers |
|---|---|---|
| A — schema and editing | the version 7 files of track A | Version 8 read, validate and save; the upgrade from version 7; the three commands with their fields, ranges, the pattern limit and the plane and direction references of section 3; `CAD_FEATURE_IN_USE` through patterned features, named faces and named workplanes (`featureDependents`); the change-record copy rule of section 5 (`changeRecord`); face labels of copies and inner walls (`cadFaceLabel`); the oracle's `upgrade_v7` |
| B — worker | `tools/studio_cad/` (a new `shell.rs` or the step in `blend.rs`, the pattern step in `features.rs`, `faces.rs`) | Protocol 7; the shell, pattern and draft steps with exact face history and the sources of section 5; the refusals of section 6; the face directions of section 3; the copies of a pattern as one boolean of their united tools (section 4), and the version 7 hole step of several points moved to the same united boolean with the same results and sources; review of track C's cone lattice. Also, as an investigation only: whether a newer SolidCraft release repairs the stage 5a case U7 and computes the area of W3 within its registered tolerance (no pin change in this version) |
| C — mesh, solve and server | `cad_mesh.py`, `cad_heat.py`, `cad_replay.py`, `model3d_api.py` | Protocol 7 in Python; the in-memory upgrade of a version 1–5 run carried to version 8 (`upgrade_v6` in `cad_heat.py` checks the current version); the estimate before meshing from a local thickness (section 7); thin walls and many-copy patterns through mesh and heat with the registered counts, times and K2 floor, and the whole replay time of many-copy models on track B's step (section 11, question 5); the cone lattice of section 7 in the cone path of `tools/studio_cad/sample.rs` and `lattice.rs` (rows of equal point count with a staggered phase, so that no four points of neighbouring rows lie on one circle), which also closes the meshloom sliver open item of stage 5a |
| D — Studio | the version 7 files of track D | Shell (open faces), pattern (features, kind, direction or axis or plane, preview of the copies) and draft (faces, neutral plane, angle) editing in the feature tree, previewed by replaying the candidate document (nothing is recorded until Apply); the drags of section 5; the new refusals in English and Korean |

Tracks A and C land together: when the readers move to version 8, the Python side's in-memory upgrade
and its checks of the current version must move with them.

The acceptance cases and their independent expected values are registered apart from all four tracks,
before the implementation. Tests and pages whose version 7 expectations this page changes (mesh keys of
models with faces on cones) are updated by the track that lands the change, in a commit of its own that
names the reason.

## 11. Review answers

The tracks answered these questions before this page landed (12-10). The rules they settled are in the
sections named; a closed hollow without an open face and disjoint copies of a whole body are not in
this version (a pattern repeats features, so a `join` copy that does not touch the body is
`disconnected`).

1. **Shell history (B).** Outer faces are `Modified`, each inner wall is `Generated` from one outer face
   by the offset, one per outer face; an open face is `Modified` into the rim ring, whose source the
   worker drops (section 5).
2. **Shell `too_thick` (B).** The kernel refuses a wall with no room inside by a fixed error (from a box
   20 × 10 × 5 open at the top, every thickness up to 4.99 builds with the volume
   1000 − (20 − 2t)(10 − 2t)(5 − t), and 5 is refused), so the worker tells `too_thick` from `kernel`. A
   search for the largest thickness could take seconds per try on a large imported body, so
   `too_thick` gives no thickness (section 6).
3. **Pattern tools (B).** The worker keeps each feature's tool solid with its sources, and a moved tool
   reports the same history as the original (a fin copy on a plate: four faces kept and two merged with
   the plate's coplanar faces, as the original), so section 5's copy sources are exact. A mirror uses
   the kernel's placement with a reflection; a through hole's copy is sized at its position (section 4).
4. **Draft hinge line (B).** Each face turns about its line with the neutral plane (section 4), also when
   the face touches the neutral plane only along an edge (checked on a box at z = 0); drafted and
   neighbouring faces are `Modified` and no face is new. A face that does not contain the pull direction
   (such as a top cap) is `CAD_DRAFT` `pull`, one that does not meet the neutral plane `CAD_DRAFT`
   `neutral` (section 6).
5. **Pattern limits (B, C, E).** 64 copies per pattern and 256 applications per document stand. Applied
   one boolean per copy with a validity check each time, as the version 7 hole step does, the cost grows
   as the square of the copies (track C: 64, 144 and 256 holes in 11.8, 55.5 and 156 s of worker replay,
   past the 20 s limit). Applied as one boolean of the united tools (section 4), 16, 64 and 256 through
   holes in a 100 × 100 × 5 mm plate take 0.10, 0.39–0.50 and 1.78–1.89 s of kernel booleans (track B,
   same volumes), and every copy's faces trace to their copy. Track C measures the whole replay (face
   table and display mesh) of many-copy models on track B's step, and the acceptance cases register
   their times.
6. **Copy references (A).** No lexical collision. In every version 5–7 reference the second part is the
   command that made the face, and IDs are unique, so readers and Studio dispatch on the `op` of that
   command, never on an ID prefix or the position of a segment. A `pattern` or `shell` reference is then
   read as `<body>/<feature>/<k or inner>/<tail>`, the tail a reference without its body read by the same
   rules. Change records do need a rule, now in section 5.
7. **Face directions (B).** The worker keeps each feature's frame (an extrusion's plane and `flip`, a
   revolve's axis, a hole's plane), so it gives the direction of section 3 from the face's source; an
   imported face gives the kernel's axis. A merged face has no reference and cannot be named
   (`CAD_REF_UNRESOLVED`); a face group gives a direction only when all its faces give the same one, else
   `CAD_PLANE_FACE`.

## 12. Implementation notes

Notes that record how the version 8 implementation reads the rules above are added here by the
implementing tracks.

- **Reader and writer (track A).** `workspace-cad-schema.mjs` (Studio) and
  `tools/studio_cad/document.rs` (worker) apply the same checks and the same upgrade, and give the same
  code, pointer and `params` for each document error (`tests/simcase/studio_cad_schema.cjs`). A version
  7 file is checked against the version 7 grammar first (a `shell`, `pattern` or `draft` command is
  `CAD_SCHEMA` at its `op`), then only its version becomes 8. When one object has two or more unknown
  keys, which key the refusal points at may differ between the readers (Studio names the first as
  written, the worker the first in sorted order); the code is the same. This holds since version 7 and
  changes no rule of this page.
- **Order of checks.** A pattern's `kind` is checked before its keys (`CAD_SCHEMA` at `/kind`), so a
  key of another kind is named as unknown. Within a command the types come in key order: a shell's
  `thickness`, then `open`; a draft's `angle`, `flip`, then `faces`; a pattern's `features`, then its
  direction or axis (keys, then `axis`, then `flip`), its `spacing` or `angle`, and `count`. The
  references come after the identifiers, command by command: the body (made, not consumed), then a
  shell's open faces or a draft's faces (the feature part of each before this command), then a draft's
  neutral plane and its angle, or a shell's thickness; for a pattern, each feature in order (a command
  that exists before the pattern: `CAD_ID_UNKNOWN` or `CAD_FEATURE_ORDER` at `/features/<k>`; then
  `CAD_PATTERN` `feature` with `cause` `kind`, `new` or `body`), then the direction or axis (a workplane
  that exists and lies on a face of an earlier feature, or a face of an earlier feature) and the spacing
  or angle, or the mirror plane, then `count`, and last the running total of applications
  (`CAD_PATTERN` `limit`). Any command ID may be named in `features`; one that is not an `extrude`,
  `revolve` or `hole` is `cause` `kind`.
- **Editing (track A).** `addFeature` and `editFeature` of `workspace-cad-features.mjs` take the three
  commands with IDs from `next_id` (prefixes `shell`, `pattern`, `draft`) and write their keys, and a
  direction's or axis's, in the order of sections 3 and 4. `CAD_FEATURE_PARAMETERS` lists every field
  but `body` and `kind`; a field of another kind is refused by the reader. `featureDependents` counts a
  pattern that repeats the feature and a face that a shell opens, a draft tilts or a direction names;
  for a workplane ID it returns the sketches, patterns and drafts that name the workplane, and
  `deleteWorkplane` refuses those with `CAD_FEATURE_IN_USE` at `/workplanes/<i>`. A unit change scales
  `thickness` and `spacing`.
- **Change records (track A).** `changeRecord` repeats each item of the document rules for every copy
  and inner wall (section 5) of the feature the item's references belong to, copies first, then the
  inner walls of the shells after the feature or the pattern on the same body. From the documents
  alone it ends the faces of copies that a lowered `count`, a feature taken out of `features` or a
  deleted pattern removes, the inner walls of a deleted shell, and a face added to `open` with its inner
  wall. A copy's or inner wall's source belongs, for the source rules, to the feature it repeats.
- **Face labels (track A).** `cadFaceLabel(ref, word, doc)` reads the op of the command a reference's
  second part names; an ID's prefix is used only for a command the document does not hold. A copy is
  worded as its original with "copy k" ("사본 k"), an inner wall as "Inner wall" ("안쪽 벽") before the
  outer face's words.
- **Worker (track A's part).** Track B's steps replay a shell, pattern or draft that the readers
  accept (next note). `cad_replay.DOCUMENT_VERSION` is 8; the in-memory
  upgrade of a version 1–5 heat run (`upgrade_v6` in `cad_heat.py`) takes a version 6 document step by
  step to the current version, and a version 8 document carries its own physics as versions 6 and 7 do.
- **Worker (track B).** `tools/studio_cad/features.rs` builds the three commands. A pattern unites the
  moved tools of every copy of one feature (the kernel's `union_all`, whose history traces each face to
  its copy), applies the union with the feature's operation in one boolean and checks the body once; a
  hole with several points, and a cut extrusion with several regions, cut their tools the same way.
  When the kernel refuses the united step, the copies are applied one at a time to name the first that
  it refuses or that leaves the body in pieces (`params.copy`). A hole's copies are its tools, built
  once and moved with the kernel's rigid transform (a mirror reflects them); a through hole's tools
  are built to the longest reach any copy needs at its own plane, so each copy goes through the body
  there, and the extra length of a shorter copy lies past the body's box, where it cuts nothing.
  Section 3 is read in `face_direction`: a planar face gives the kernel's outward normal; a face on a
  cylinder or a cone gives its surface axis, directed by the frame of the feature that made it (an
  extrusion's signed depth, a revolve's axis, a hole's plane normal reversed); an imported face takes
  the kernel's axis as it is. A face group gives a direction only when every face gives the same
  direction on the same line. A face whose source starts with a pattern's or a shell's ID, or that a
  draft tilted, gives none (`CAD_PLANE_FACE`); the same rule refuses a workplane on it at
  `/workplanes/<i>/on_face`. Replies are worker protocol 7 (section 8). The face table measures a whole
  cylinder band (two full circles on its axis) and a planar face bounded by straight edges and whole
  circles in closed form (over 47 documents, areas within 4 × 10⁻¹⁴ mm² and centroids within
  3 × 10⁻¹³ mm of the kernel's integral); other faces are integrated as before.
- **Cone lattice (track C, section 7).** Every row of a cone face has the number of points per turn
  of its widest row. Rows with their own counts drift into phase somewhere, where two points of each
  lie at the same two angles: an isosceles trapezoid, four points in one plane and on one circle,
  which no flip removes and which leaves a flat tetrahedron between them. Each row is a third of a
  step on from the row before it, in the sense of the angle about the axis pointing away from the
  apex, and the number of gaps between the face's two rims is a multiple of three. A row half a step
  on from its neighbour, as on a cylinder, would share its planes of symmetry through the axis with
  that neighbour, and two points of each mirrored in such a plane are such a trapezoid; with a third,
  no plane is a mirror of both. On two cones that meet at a rim from either side (an hourglass), the
  rows beside the rim are then a third of a step on either side of its samples, not in phase with each
  other. Each lattice point also moves along its generator by up to a tenth of the rows' spacing, by
  an amount that does not repeat about the axis. A row of points on one circle has an empty sphere
  through it, the sphere tangent to the cone along that circle, so near the neck of an hourglass the
  whole row would be one flat Delaunay cell. A narrow row, whose points are much closer about the
  axis than the rows are apart, stays on its circle: there the quads between rows are long strips,
  and moving their corners only flattens them. The move fades out from rows whose spacing about the
  axis is half the rows' spacing to rows where it is a quarter.
  The face is triangulated in its developed plane: a point at distance s from the apex and angle θ
  about the axis lies at polar radius s and angle (θ − θ0) sin α. A circle edge of a cone face is
  sampled with that count, its step scaled by its radius over the widest radius; straight edges keep
  the step. The curve tolerance shortens the step by the face's least radius of curvature, its least
  distance from the axis over cos α. A face whose boundary reaches the apex keeps the version 6
  sampling. Cylinder faces are sampled exactly as in version 7 (the same PLC bytes). On a frustum
  r 5 → 3 over 6 mm the cone has 1.39 to 1.53 times area / (0.433 step²) triangles at sizes 2, 1 and
  0.5 mm (version 6 sampling: 1.6 to 3.2). One count per turn costs most where the radii differ most:
  on a frustum r 5 → 0.5 at curve tolerance 0.01 the mesh has about twice the tetrahedra of version 6
  sampling and takes four to five times as long. On a cone the lattice's sides are not all within
  the step: rows a third of a step apart about the axis make sides of up to about 1.09 steps on the
  widest row, and about 1.24 steps once points move along their generators. As on every curved face,
  the sampler then bisects each side longer than the size or farther from the surface than the curve
  tolerance, so the size and the tolerance hold as before.
- **Open items of the cone lattice (track C, for a later stage).** (1) A rim shared by two cones
  whose widest radii differ (an hourglass 5 → 2 → 4) takes the smaller step of the two, so the cone
  with the smaller widest radius has rows with a count per turn other than that rim's. It meshed
  above the K2 floor in every measured case, but the rows and the rim are not in step. (2) A narrow
  neck at curve tolerance 0.01 and size 2 is below the K2 floor of 1e-6 with the lattice and with
  version 6 sampling alike: a neck 4 → 1 → 4 over 4 mm gives 2.6e-7 (version 6: 2.3e-7). At size
  1 it gives 2.0e-6 (version 6: 1.8e-6). A neck 5 → 1.5 → 5 over 6 mm at size 2 gives 1.3e-6
  (version 6: 8.1e-7). Near such a neck the move along the generators has faded to a few
  thousandths of a millimetre. A larger move or a different fade lifted these necks above 2e-5 but
  brought a pin cone r 1 → 5 or a frustum r 5 → 0.5 to or below the floor, so both are left as
  they are here. A count per row that changes in steps that keep the rows out of phase would remove
  the long strips of the narrow rows, and with them both this conflict and most of the cost above.
- **Thin walls in the estimate (track C, section 7).** The estimate before meshing adds, for each
  body, 6.3 times the integral of 1 / (1.26 t)³ − 1 / size³ over its walls thinner than size / 1.26,
  t the local thickness: measured on an open cup of planar walls at sizes 1 and 2 mm, meshloom's cells
  in a wall of thickness t are about 1.26 t across. The boundary is sampled about size / 2 apart, and
  the thickness at a sample is the distance along its inward normal to the nearest sample within
  size / 1.26 that faces it, normals within about 26 degrees of opposite (two faces of a wedge, such
  as a cone meeting a plane at 45 degrees, are not a wall) and that lies ahead; a thickness below
  0.05 of the size is read as 0.05 of the size. A slot of air between two prongs is not a wall. On the
  cups the meshed count is 1.00 to 1.08 times the estimate below 0.5 mm; a 0.1 mm cup at size 2 is
  refused at once with `CAD_MESH_LIMIT`, where the mesher had run 34 s into its point cap. The
  estimate runs in the Studio server before the mesh worker starts, on every mesh and heat request,
  so it counts against neither the CAD worker's time limit nor the mesh worker's: 0.01 to 0.14 s on the
  cups, 0.02 to 0.23 s on the ring of case N1 at sizes 1 to 0.25 mm, 0.57 s on a plate with 64 holes
  at size 1.
