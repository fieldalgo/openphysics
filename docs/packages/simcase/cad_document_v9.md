# CAD document version 9: sweeps and lofts

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v9.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 8](cad_document_v8.md) · [Version 10](cad_document_v10.md)

**Status: contract, implemented.** This page is the contract for the third part of the fifth stage of
Studio CAD (5c): sweeps and lofts, and the meshing rules they and the stage 5b open items need. Studio
and the CAD worker read, validate and save version 9 and upgrade versions 1–8 to it; the worker builds
the sweeps and lofts of this page and meshes the faces they make as section 7 says. All 36 cases
registered for stage 5c in the [stage 5 acceptance corpus](cad_part_acceptance.md#stage-5c-sweeps-and-lofts)
are wired and run; T3, the open item of stage 5b, runs since stage 5d (the boundary sag of section 7),
and the open items of stage 5a run too, U7 since stage 5d and W3 since 2026-12-18 ([version 7](cad_document_v7.md), section 11 item 6). A later change may amend this page. The amending
change must edit this page, its Korean counterpart and the affected tests together.

Version 9 extends [version 8](cad_document_v8.md). Where this page does not restate a rule, the
version 8 section applies unchanged, and through it versions 7 to 4. Version 9 adds:

- a `sweep` feature that moves a closed profile along a path sketch of lines and arcs, or along a helix;
- a `loft` feature that skins a solid through two or more closed sections;
- the face sources and references of the faces they make, and their refusals;
- meshing rules for the faces they make (tori and free-form faces), a row-by-row point count for cones,
  and a time estimate before meshing.

Guide rails, lofts to a point, lofts of regions with holes, variable sections (twist, scale), sweeps
along free-form curves, closed paths, assembly constraints, transient heat, Joule heating and structures
are not in this version.

The kernel is the one version 7 names (SolidCraft v0.55.0, `021f71592a29056834e713a49926b41980b15825`).
Its sweeps (`sweep_with`, `sweep_helix`) and its loft build the features below. The kernel lists inputs it
fails on (`tests/KNOWN_FAILING_TESTS` of that revision); section 6 names how they are refused.

## 1. Document

```json
{
  "format": "openphysics-cad",
  "version": 9,
  "name": "Swept and lofted parts",
  "unit": "mm",
  "next_id": 21,
  "files": [],
  "workplanes": [{"id": "wp5", "origin": [60, 0, 0], "x_axis": [1, 0, 0], "normal": [0, 0, 1]},
                 {"id": "wp9", "origin": [0, 0, 30], "x_axis": [1, 0, 0], "normal": [0, 0, 1]},
                 {"id": "wp14", "origin": [0, 0, 20], "x_axis": [1, 0, 0], "normal": [0, 0, 1]},
                 {"id": "wp15", "origin": [0, 0, 40], "x_axis": [1, 0, 0], "normal": [0, 0, 1]}],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "ZX",
     "points": [{"id": "a", "xy": [0, 0]}, {"id": "b", "xy": [20, 0]}, {"id": "c", "xy": [40, 20]},
                {"id": "o", "xy": [20, 20]}],
     "lines": [{"id": "straight", "start": "a", "end": "b"}],
     "arcs": [{"id": "bend", "center": "o", "start": "b", "end": "c"}], "circles": [],
     "constraints": [{"id": "origin", "kind": "origin", "point": "a"},
                     {"id": "flat", "kind": "horizontal", "line": "straight"},
                     {"id": "run", "kind": "length", "line": "straight", "value": 20},
                     {"id": "smooth", "kind": "tangent", "curves": ["straight", "bend"]},
                     {"id": "r-bend", "kind": "radius", "curve": "bend", "value": 20},
                     {"id": "quarter", "kind": "coordinate", "point": "c", "axis": "y", "value": 20}]},
    {"op": "sketch", "id": "sketch2", "plane": "XY",
     "points": [{"id": "p", "xy": [0, 0]}], "lines": [], "arcs": [],
     "circles": [{"id": "outer", "center": "p", "r": 3}, {"id": "inner", "center": "p", "r": 2}],
     "constraints": [{"id": "k1", "kind": "origin", "point": "p"},
                     {"id": "k2", "kind": "radius", "curve": "outer", "value": 3},
                     {"id": "k3", "kind": "radius", "curve": "inner", "value": 2}]},
    {"op": "sweep", "id": "sweep3", "sketch": "sketch2", "body": "body4", "operation": "new",
     "path": {"sketch": "sketch1"}},
    {"op": "sketch", "id": "sketch6", "plane": "ZX",
     "points": [{"id": "q", "xy": [0, 65]}], "lines": [], "arcs": [],
     "circles": [{"id": "wire", "center": "q", "r": 1}],
     "constraints": [{"id": "q-z", "kind": "coordinate", "point": "q", "axis": "x", "value": 0},
                     {"id": "q-x", "kind": "coordinate", "point": "q", "axis": "y", "value": 65},
                     {"id": "r-wire", "kind": "radius", "curve": "wire", "value": 1}]},
    {"op": "sweep", "id": "sweep7", "sketch": "sketch6", "body": "body8", "operation": "new",
     "path": {"axis": {"plane": "wp5", "axis": "normal", "flip": false}, "pitch": 4, "turns": 3, "hand": "right"}},
    {"op": "sketch", "id": "sketch10", "plane": "XY",
     "points": [{"id": "f1", "xy": [100, 0]}, {"id": "f2", "xy": [110, 0]}, {"id": "f3", "xy": [110, 2]}, {"id": "f4", "xy": [100, 2]}],
     "lines": [{"id": "base-1", "start": "f1", "end": "f2"}, {"id": "base-2", "start": "f2", "end": "f3"},
               {"id": "base-3", "start": "f3", "end": "f4"}, {"id": "base-4", "start": "f4", "end": "f1"}],
     "arcs": [], "circles": [],
     "constraints": [{"id": "f1-x", "kind": "coordinate", "point": "f1", "axis": "x", "value": 100},
                     {"id": "f1-y", "kind": "coordinate", "point": "f1", "axis": "y", "value": 0},
                     {"id": "base-h1", "kind": "horizontal", "line": "base-1"},
                     {"id": "base-v2", "kind": "vertical", "line": "base-2"},
                     {"id": "base-h3", "kind": "horizontal", "line": "base-3"},
                     {"id": "base-v4", "kind": "vertical", "line": "base-4"},
                     {"id": "base-w", "kind": "length", "line": "base-1", "value": 10},
                     {"id": "base-t", "kind": "length", "line": "base-2", "value": 2}]},
    {"op": "sketch", "id": "sketch11", "plane": "wp9",
     "points": [{"id": "g1", "xy": [103, 0.5]}, {"id": "g2", "xy": [107, 0.5]}, {"id": "g3", "xy": [107, 1.5]}, {"id": "g4", "xy": [103, 1.5]}],
     "lines": [{"id": "tip-1", "start": "g1", "end": "g2"}, {"id": "tip-2", "start": "g2", "end": "g3"},
               {"id": "tip-3", "start": "g3", "end": "g4"}, {"id": "tip-4", "start": "g4", "end": "g1"}],
     "arcs": [], "circles": [],
     "constraints": [{"id": "g1-x", "kind": "coordinate", "point": "g1", "axis": "x", "value": 103},
                     {"id": "g1-y", "kind": "coordinate", "point": "g1", "axis": "y", "value": 0.5},
                     {"id": "tip-h1", "kind": "horizontal", "line": "tip-1"},
                     {"id": "tip-v2", "kind": "vertical", "line": "tip-2"},
                     {"id": "tip-h3", "kind": "horizontal", "line": "tip-3"},
                     {"id": "tip-v4", "kind": "vertical", "line": "tip-4"},
                     {"id": "tip-w", "kind": "length", "line": "tip-1", "value": 4},
                     {"id": "tip-t", "kind": "length", "line": "tip-2", "value": 1}]},
    {"op": "loft", "id": "loft12", "body": "body13", "operation": "new",
     "sections": [{"sketch": "sketch10"}, {"sketch": "sketch11"}]},
    {"op": "sketch", "id": "sketch16", "plane": "XY",
     "points": [{"id": "v1", "xy": [150, 0]}], "lines": [], "arcs": [],
     "circles": [{"id": "foot", "center": "v1", "r": 4}],
     "constraints": [{"id": "v1-x", "kind": "coordinate", "point": "v1", "axis": "x", "value": 150},
                     {"id": "v1-y", "kind": "coordinate", "point": "v1", "axis": "y", "value": 0},
                     {"id": "r-foot", "kind": "radius", "curve": "foot", "value": 4}]},
    {"op": "sketch", "id": "sketch17", "plane": "wp14",
     "points": [{"id": "v2", "xy": [150, 0]}], "lines": [], "arcs": [],
     "circles": [{"id": "neck", "center": "v2", "r": 2}],
     "constraints": [{"id": "v2-x", "kind": "coordinate", "point": "v2", "axis": "x", "value": 150},
                     {"id": "v2-y", "kind": "coordinate", "point": "v2", "axis": "y", "value": 0},
                     {"id": "r-neck", "kind": "radius", "curve": "neck", "value": 2}]},
    {"op": "sketch", "id": "sketch18", "plane": "wp15",
     "points": [{"id": "v3", "xy": [150, 0]}], "lines": [], "arcs": [],
     "circles": [{"id": "lip", "center": "v3", "r": 4}],
     "constraints": [{"id": "v3-x", "kind": "coordinate", "point": "v3", "axis": "x", "value": 150},
                     {"id": "v3-y", "kind": "coordinate", "point": "v3", "axis": "y", "value": 0},
                     {"id": "r-lip", "kind": "radius", "curve": "lip", "value": 4}]},
    {"op": "loft", "id": "loft19", "body": "body20", "operation": "new",
     "sections": [{"sketch": "sketch16"}, {"sketch": "sketch17"}, {"sketch": "sketch18"}]}
  ],
  "materials": [{"id": "mat-cu", "name": "Copper", "thermal_conductivity": 390}],
  "bodies": [{"body": "body4", "material": "mat-cu"}, {"body": "body8", "material": "mat-cu"},
             {"body": "body13", "material": "mat-cu"}, {"body": "body20", "material": "mat-cu"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc-in", "kind": "fixed_temperature", "kelvin": 350,
     "faces": ["body4/sweep3/sketch2/start"], "unresolved": []},
    {"id": "bc-wall", "kind": "convection", "coefficient": 10, "ambient_kelvin": 293.15,
     "faces": ["body4/sweep3/sketch2/side/outer", "body8/sweep7/sketch6/side/wire",
               "body13/loft12/sketch10/side/base-2", "body20/loft19/sketch16/side/foot"], "unresolved": []},
    {"id": "bc-root", "kind": "fixed_temperature", "kelvin": 330,
     "faces": ["body13/loft12/sketch10/start"], "unresolved": []}
  ]
}
```

`body4` is a tube of 3 mm outer and 2 mm inner radius swept along a 20 mm straight run and a 90 degree
bend of 20 mm radius (`sketch1`, on `ZX`: the run is along z, the bend turns toward x). The path starts
at `a`, the end that lies in the profile's plane `XY`, and the profile is perpendicular to the run
there. Its outer wall is one face group (version 7 section 5) of a cylinder band and a torus band, named
by the profile curve `outer`. `body8` is a wire of 1 mm radius wound three turns, right-handed, at a
pitch of 4 mm about the z axis through (60, 0, 0) (`wp5`); its profile lies on `ZX`, which holds that
axis. `body13` is a fin lofted from a 10 × 2 mm rectangle on `XY` to a 4 × 1 mm one 30 mm above it
(`wp9`), a ruled wall between two sections. `body20` is a vase lofted through three circles of 4, 2 and
4 mm radius at heights 0, 20 and 40 mm (`wp14`, `wp15`), a smooth skin. Every sketch is fully
constrained, and each is used by one feature.

## 2. Identifiers

Version 8 section 2 applies. The new features take the prefixes `sweep` and `loft`, with IDs from
`next_id`.

## 3. Paths and sections

- A **path sketch** is a sketch whose non-construction lines and arcs form one open chain: curves joined
  end to end through shared point IDs (version 5 section 5; points joined by a `coincident` constraint
  count as one), every curve end point used by at most two of them (an arc's `center` does not count),
  exactly two ends, no circle. Readers check
  this from the IDs alone, before any geometry, and refuse
  with `CAD_SWEEP` `path` at `/commands/<i>/path`, `params` `{"cause", …}`: `cause` `empty` (no line
  or arc), `circle` (with `curve`, its ID), `branch` (a point of three or more curves, with `point`, its
  ID), `closed` (no end) or `several` (more than one chain). Construction curves are ignored. The path sketch must be fully constrained, as every
  sketch is (`CAD_SKETCH_CONSTRAINTS`).
- The path **starts** at the end that lies in the profile's plane, within 10⁻⁶ of the model's size;
  if neither end does, the worker refuses with `CAD_SWEEP` `start`, `params.cause` `off_plane`. When
  both ends do, the path starts at the end where the profile's plane is perpendicular to the path (within
  0.01 degrees, as below); perpendicular at both ends is refused with `both_ends`, and at neither with
  `not_perpendicular`, its `angle` measured at the chain's first end: an end of the earliest path curve
  in the sketch's order, or that curve's start point when it holds both ends. Its curves are then taken
  in chain order from the start.
- Consecutive path curves meet **tangentially**: the angle between their tangents at the shared point is
  at most 0.01 degrees, checked by the worker on the solved sketch before the kernel (else
  `CAD_SWEEP` `corner`, `params` `{"point", "angle"}`, `point` the shared point's ID, so Studio can mark
  it). The kernel's mitred corners are not in this version.
- The **profile** of a sweep is a sketch with closed regions, as an extrusion's. Its plane must be
  perpendicular to the path's first tangent within 0.01 degrees (else `CAD_SWEEP` `start`,
  `params` `{"cause": "not_perpendicular", "angle"}`, the angle in degrees); Studio does not move it. The profile keeps its attitude to the path as it moves (the kernel's perpendicular
  frame). The profile is swept where it is drawn: a profile beside the path's start sweeps parallel to
  the path (about an arc's axis at its own distance), as the kernel does; nothing moves it onto the
  path.
- The worker checks before the kernel what the kernel would build without refusal: a corner (above),
  and a bend that folds the solid onto itself, where the profile reaches as far toward an arc's centre,
  in the arc's plane, as the arc's radius or farther (`CAD_SWEEP` `self_intersection`, section 6).
- A **helix** path is written instead of a path sketch: an `axis` (version 8 section 3, both forms), a
  `pitch` (the rise per turn, in the document unit), `turns` and `hand` (`"right"` or `"left"`); the
  height is `pitch` × `turns` and is not written. The profile rises along the axis and turns about it,
  right-handed or left-handed, keeping its attitude to the axis (a screw motion). Flipping the axis does
  not change the hand: the axis gives the direction of rise, `hand` the sense of turn. The worker gives
  the kernel's right-handed screw a left hand by reversing both the axis and the pitch's sign (the
  kernel turns right-handed about the reversed axis and, with the negative pitch, still rises along the
  written axis). The start angle is where the profile lies. The profile's plane must contain the axis
  (else `CAD_SWEEP` `helix`, `params.cause` `plane`), no region may cross it (`cause` `axis`), and its
  regions have no holes (`cause` `hole`: the kernel sweeps only outer loops along a helix).
- A **section** of a loft is a sketch with exactly one closed loop of non-construction curves and no
  hole. Readers count the closed loops by topology (cycles of curves joined through point IDs, and
  circles) and refuse none or more than one with `CAD_LOFT` `section`, `params` `{"sketch", "cause"}`,
  `cause` `none` or `several`; a single loop cannot hold a hole, so `hole` is the worker's (a loop of an
  imported or face-attached sketch that encloses another is reported by the worker). Sections are skinned in the order written.
  Two sections give a ruled wall (degree 1 across them); three or more give a smooth skin (degree 2 for
  three, 3 for four or more), as the kernel does: the document does not choose, and Studio shows which.
  A ruled loft through three or more sections is not in this version. Sections need not be parallel or
  have the same number of curves; the kernel pairs their spans by parameter and matches their start
  points and orientation itself, so no start point is written. Sections that do not follow one another
  along the loft are refused with `CAD_LOFT` `order`: before the kernel, where at an inner section the
  way from the previous section's centre and the way on to the next one cross its plane in opposite
  directions (circles that fold back through one another give the kernel a solid with a positive
  volume that passes its own validity check; a section's centre is the centroid of its region), and
  after it, where the kernel's solid has a non-positive volume; coplanar neighbouring sections and
  other inputs the kernel refuses are `CAD_LOFT` `kernel`.
  A ruled loft between two circles is a free-form face, not a cone (section 7).

**References and order.** A sweep's `sketch` and its path's `sketch`, and each section's `sketch`, must
name a sketch before the command (`CAD_ID_UNKNOWN`, `CAD_FEATURE_ORDER` as for an extrusion). Version 5's
rule that a sketch is used by one feature only holds for every sketch a feature names: a profile, a
path and each section (`CAD_SKETCH_REUSED` at the second use). Deleting a sweep or loft deletes all the
sketches it names, as deleting an extrusion deletes its sketch; deleting one of those sketches alone is
`CAD_FEATURE_IN_USE`. A section sketch may lie on a face-attached workplane added in the same history
entry, as a feature's first use of a workplane may (version 8 section 3).

## 4. Sweep and loft features

| Command | Fields | Effect |
|---|---|---|
| `sweep` | `sketch`, `body`, `operation`, `path` | moves every closed region of `sketch` along `path`; `operation` as for an extrusion (`new`, `join`, `cut`, `intersect`) |
| `loft` | `body`, `operation`, `sections` | skins one solid through `sections` in order; `operation` as for an extrusion |

**Keys.** Writers write the keys in this order; readers accept only these keys (`CAD_SCHEMA`):

| Command | Keys |
|---|---|
| `sweep` (sketch path) | `op`, `id`, `sketch`, `body`, `operation`, `path` with `{"sketch"}` |
| `sweep` (helix) | `op`, `id`, `sketch`, `body`, `operation`, `path` with `{"axis", "pitch", "turns", "hand"}` |
| `loft` | `op`, `id`, `body`, `operation`, `sections`, each `{"sketch"}` |

**Fields.**

- `path` holds exactly the keys `{"sketch"}` or `{"axis", "pitch", "turns", "hand"}` in that order;
  missing, unknown or mixed keys are `CAD_SCHEMA` at `/commands/<i>/path`, as a version 8 direction's.
- `pitch` is a length, 10⁻³–10³ mm after conversion (`CAD_RANGE`), scaled by a unit change. `turns` is
  0.1–20 (`CAD_RANGE`). The pinned kernel accepts up to its `MAX_HELIX_TURNS`, 1500, but its
  records cap the length of a helical edge well before that (a 0.4 mm circle at pitch 1 builds 100 turns
  in 8.5 s and fails at 400), and a square profile makes about eight faces per turn (802 faces at 100
  turns, 9 s), so this version stops at 20 turns and counts the helix's faces in the time estimate of
  section 7. A
  pitch smaller than the profile's extent along the axis makes turns overlap and is refused
  (`CAD_SWEEP` `helix`, `params` `{"cause": "overlap", "pitch", "extent"}`, lengths in the document
  unit).
- `sections` holds 2–16 sections and no sketch twice (`CAD_SCHEMA`), in skinning order; reordering them
  is an edit. Sections wrap in a `{"sketch"}` object so that a later version can add a section's start
  point or tangency. The kernel matches the sections' start points and orientation and pairs their
  spans by parameter (section 3); the document does not choose the pairing in this version.
- `body` and `operation` follow version 5 section 6: `new` makes a body, the others change a body made
  before and not consumed.
- Every field is editable, `body` and `operation` included, as an extrusion's (version 5); editing
  `path` may switch between a sketch and a helix. A unit change scales `pitch`; paths and sections are
  sketch coordinates and scale with them. How each edit carries references is in section 5.
- Deleting a sketch that a sweep or loft uses, or a sweep or loft whose faces a later command names, is
  `CAD_FEATURE_IN_USE` (version 8 section 4).
- A profile sketch or a loft's first section whose side is split (`split_side`, version 5) is not in
  this version (`CAD_SCHEMA` at the split).

Sweeps and lofts cannot be patterned in this version (`CAD_PATTERN` `feature`, `cause` `kind`), and a
draft's `faces` or a shell's `open` may name their faces as any face.

## 5. Face sources and references

| Face | Reference | Source (worker protocol 8) |
|---|---|---|
| wall of a sweep | `<body>/<sweep>/<sketch>/side/<curve>` | `<sweep>/<sketch>/<kind>/<curve>` |
| start, end of a sweep | `<body>/<sweep>/<sketch>/start`, `/end` | as an extrusion's caps |
| wall of a loft | `<body>/<loft>/<first section sketch>/side/<curve>` | `<loft>/<sketch>/<kind>/<curve>` |
| first, last section of a loft | `<body>/<loft>/<first section sketch>/start`, `/end` | as an extrusion's caps |

- **Sweep walls.** Each profile curve makes one wall. Where the path has several curves, the wall is one
  face per path curve (a plane or cylinder along a line, a torus or cylinder along an arc, free-form
  elsewhere); together they are one **face group** (version 7 section 5) named by the profile curve, in
  path order. Along a helix a wall is split per turn into free-form and cylindrical faces, one group per
  profile curve. The kernel reports every wall face as generated from its profile curve and the caps as
  the start and end caps, exactly (section 11).
- **Loft walls** are named by the curves of the first section; a wall the kernel splits at a knot or at
  a section is one group. Naming by pairing number (`side/<k>`) was not taken: `k` shifts when a
  first-section curve is added or removed, while curve IDs keep the extrusion outline rules. The kernel
  reports each wall face with the curve of every section it joins, numbered across the sections from
  the first; the worker names it by the first section's curve.
- A source of these features reads `<feature>/<sketch>/<kind>/<curve>`; readers and the worker tell it
  apart from a version 5 source (`<sketch>/line/<line>/<child>`, also four parts) by the `op` of the
  command its first part names, as version 8 section 5 does for references.
- The version 5–8 rules then apply: a face has a reference only when it has exactly one source and no
  other face carries it; groups keep their reference while their faces are kept one to one. A wall
  group is formed by its own feature's step: editing the path re-forms the group under the same
  reference (version 7's rule that a later feature splitting a group makes it unresolved does not apply
  to the feature's own edits), and its conditions apply to all its faces.

**Change records.** The structural rules of version 5 section 9 extend to the new features. Nothing is
put on a face by position:

- **Sweep.** The profile's outline rules are an extrusion's (its walls are the profile's sides).
  Editing the path sketch (moving, adding or removing path curves) or `pitch`, `turns` or `axis`, or
  switching between a path sketch and a helix, keeps every wall group, cap and condition: the groups
  change their number of faces, not their references.
- **Loft.** Editing the first section's curves follows the extrusion outline rules. Any edit that
  changes the number of curves in a section other than the first, adds or removes a section, or changes
  which sketch is first ends every wall (no successor, `deleted`): the pairing may move, and a condition
  is not carried to a wall it may no longer name. Reordering the other sections, or editing their
  dimensions, keeps every reference. The caps follow the first and last sections.
- Replacing a sweep's profile sketch, or the loft's first section (also by removing it or reordering
  another sketch to first), ends every face of the feature, caps included (rule 2, `deleted`), as
  rebuilding an extrusion on another sketch does. A feature that ends (another body or operation, as
  in version 8) ends its walls and caps.

**Planes, directions and drags.** A sweep's `start` cap and a loft's `start` and `end` caps lie in their
sketches' planes and may be a workplane's `on_face` or a direction's `face`, with that sketch's frame. A
sweep's `end` cap (its frame moved by the path) and every wall are `CAD_PLANE_FACE` there. A wall or cap is not dragged; its drag names where to edit it, as a pattern copy's does
in version 8: a sweep's profile sketch and its path sketch (or, for a helix, its `pitch` and `turns`); a
loft's section sketches in order, and for a cap the one section it lies on. A draft or shell that names
such a face follows version 8.

## 6. Refusals

New codes, at `/commands/<i>` with `params.reason`:

| Code | Reason | When |
|---|---|---|
| `CAD_SWEEP` | `path` | at `/commands/<i>/path`: the path sketch is not one open chain of lines and arcs; `params` `{"cause"}` with `point` or `curve` (section 3) |
| `CAD_SWEEP` | `corner` | at `/commands/<i>/path`: consecutive path curves are not tangent; `params` `{"point", "angle"}` |
| `CAD_SWEEP` | `start` | at `/commands/<i>/sketch`: `params.cause` `off_plane`, `both_ends` or `not_perpendicular` (with `angle`) |
| `CAD_SWEEP` | `helix` | at `/commands/<i>/path`: `params.cause` `plane`, `axis`, `hole` or `overlap` (with `pitch`, `extent`); `overlap` when `turns` > 1 and `pitch` is below the profile's extent along the axis, which the kernel builds as one solid with too little volume |
| `CAD_SWEEP` | `self_intersection` | the swept solid meets itself. Where the worker finds it from the path, a bend radius below the profile's extent toward the bend's centre: `params` `{"curve", "radius", "extent"}` (the arc's ID, lengths in the document unit); else a self-intersection the path does not show (an S-shaped path that comes back to itself) falls to the result checks after the kernel (`disconnected`, or the kernel's validity check, `params.message`) |
| `CAD_SWEEP` | `kernel` | the kernel refuses the sweep; `params.message` |
| `CAD_LOFT` | `section` | at `/commands/<i>/sections/<j>`: `params` `{"sketch", "cause"}`, `cause` `none` (no closed region), `several` or `hole` |
| `CAD_LOFT` | `order` | the sections do not follow one another along the loft: the way through an inner section's plane turns back (before the kernel), or the kernel's solid has a non-positive volume (section 4) |
| `CAD_LOFT` | `kernel` | the kernel refuses the loft (such as a section whose curves split an edge on a planar common line, the kernel's known failure T-156); `params.message` |
| both | `empty`, `disconnected` | the result is empty or falls into pieces |

`CAD_MESH_LIMIT` before meshing carries `params` `{"reason", "estimate", "limit"}`: `reason`
`elements` (version 6, the estimate and limit in tetrahedra) or `time` (section 7, in seconds), so Studio
can say "about N, limit M". `CAD_MESH_QUALITY` gains `reason` `angle` (section 7), with `face` and
`min_angle_deg`. Studio words every refusal from its code and
other `params`; a `kernel` refusal carries the kernel's English text in `params.message`.

## 7. Meshing

Version 8 section 7 applies, with these changes, settled by measurements and an independent
derivation.

- **Cones: points per row.** **(decided, C: `claude/cad5c-mesh @ 37252826d`)** Version 8 lays rows of equal
  point count with a staggered phase. On a cone the row circles shrink toward a narrow neck, so equal
  counts make short sides there (the stage 5b open item T4), and with a curve tolerance the step of the
  whole face was set by its smallest radius, oversampling the wide end about three times. Version 9
  gives each row its own count: the least power of two, at least 4, with 2πr/N at most the local step,
  where the local step is min(h, √(8ρ·tol/cos α)) and ρ is the row's radius of curvature. The rows are
  graded by the same local step. Phases are chosen so that 2·lcm(n_a, n_b)·(p_a − p_b)/2π stays at least
  0.3 from a whole number (a third of a step where it can), so that no four points of two neighbouring
  rows lie on one circle. Neighbouring faces that share a rim take the same samples on it. A full cone
  face's seam (its straight edge along a generator) is sampled at the graded rows' positions, not
  evenly at the face's smallest step, so that no thin triangles join it to the rows of the wide end
  (**decided, C: `claude/cad5c-mesh @ df7a9d561`**; frustum 5 to 0.5 at h 2 with a 0.1 mm tolerance
  had a smallest angle of 13.3 degrees with even seam samples). Measured on
  19 cone profiles at h 2, 1 and 0.5, with no tolerance and with 0.01 mm (114 meshes, all accepted),
  before the seam rule: smallest V/h³ at least 4.3e-6; T4 at h 2 and 0.01 mm 1.7e-4 (stage 5b:
  2.56e-7); frustum 5 to 0.5 at h 2 and 0.01 mm 4,794 tetrahedra in 3.7 s (stage 5b: 31,725 in 70 s).
  With the seam rule, T4 at h 2 and 0.01 mm gives 4.2e-6, four times the floor of 1e-6 (four sample
  points on the cone near one circle; moving the seam samples between rows, changing the phase of the
  row beside the rim or the threshold for flat quads did not restore the margin without losing it
  elsewhere, so a check for near-cocircular samples is an open item for a later stage), and every
  deviation of T3 to T5 stays within 0.1 mm with every smallest angle above 22 degrees; the 19
  profiles are not measured again. Stage 5d (case MQ4, a target of 1e-4) left T4 open: the mesher
  inserted no interior point in these cones, so their slivers were those of the surface samples. On T4's
  neck at h 2 and 0.01 mm it rejected 3,564 candidates: 3,254 because the walk to the circumcentre
  crosses a flat end cap (not a locked facet) and 310 because they encroach a subfacet of a cap; the
  rule that exempts small subfacets dropped both, and the sliver stage did not run, since no point was
  inserted before it (diagnosis of 2026-12-18; an earlier text said every candidate
  encroaches a locked surface facet). A larger seam jitter (0.45 to 0.7 of the gap) lifted T4 to
  1.3e-4 to 1.7e-4 but dropped other cones to 3.9e-6 to 3.4e-5, so it was not adopted. **(decided; the user's
  decision of 2026-12-18; meshloom since 2026-12-19, as its
  [overview](../meshloom/overview.md) states)** The mesher places points clear of a flat subfacet that is
  never split (exempt near a small angle) beside slivers. When a tetrahedron's circumcentre encroaches
  such a subfacet, or lies beyond it, and its smallest dihedral angle is below 15 degrees, points between
  its circumcentre and centroid are tried in its place, each pushed along the subfacet's inward normal
  out of its equatorial ball; the first one left is inserted. A candidate is skipped when it lies outside
  the circumsphere, when a vertex is nearer than max(0.2 × the tetrahedron's shortest edge, 0.25 × the
  subfacet's shortest edge), or when its cavity passes 1,000 tetrahedra, misses the tetrahedron or
  encroaches; nothing is tried against a subfacet shorter than 0.05 × the tetrahedron's size, and these
  points number at most 0.2 of the boundary's points (half until the maintainer decision of 2026-12-21:
  the most the 211 settings below use is 0.139, and the prism set of the geometry engine's seed 33 used
  0.47 and took 13 s, 5.4 s at 0.2). Beside a locked (curved) subfacet none is tried: the
  first form, which tried there too, moved the meshes of galerkin's nested spheres and took gate EC3's
  capacitance order below 1.8, and was reverted. On 211 mesh settings (the part corpus's fixture meshes,
  and T4's neck and the 19 cone profiles at h 2, 1 and 0.5 with tolerance 0.01 and the default): MQ4 is
  1.15e-4 (from 4.16e-6); no setting falls newly below 1e-6; the slivers left after improvement fall
  from 71,131 to 29,956; total meshing time is 614 s against 606 s without these points. A limit: on the
  187 settings measured both ways the smallest dihedral angle is worse on 24, the smallest V / h³ on 31
  and the smallest V / L_max³ on 20. With the first form such losses came from the refinement and
  smoothing that follow, not from the new points: a variant that refused every candidate whose new
  tetrahedra were worse than those it removed left the same worst tetrahedra. Refinement also stops at a
  size floor: a circumcentre, subfacet or subsegment split of an element with an edge shorter than
  1e-9 × the input's bounding-box diagonal is skipped and counted in `stats.floor_skips`, and the mesh
  is returned with the small tetrahedra it holds there, which the CAD route refuses below its sliver
  ratio; no split reaches the floor on these 211 settings. MQ5b, the imported loft of squares, stays an open item: at h 2
  and h 1 mm with tolerance 0.01 the mesh is the same, so its smallest V / h_loc³ differs by exactly 8,
  and its four worst tetrahedra are flat slivers whose vertices all lie on the boundary (dihedral angle
  1.6 degrees, longest edge 0.156 mm). The tolerance sets their sample spacing, which interior point
  insertion does not reach; K2's definition is unchanged (the user's decision of 2026-12-18).
- **Small circles and contact areas.** **(decided, C: `claude/cad5c-mesh @ 300c5d9fa`,
  `a37468040`)** A circle edge has at least four samples per turn, and a cylinder's lattice rows at
  least four points per turn (version 8: three), so a hole much narrower than the size no longer gets
  a chord through its axis, where a cylinder has no closest point and the wall was refused
  `CAD_MESH_UNSUPPORTED` (`surface`); the stage 5b fixture of 127 holes of 0.2 mm meshes at h 2 and
  1 (case MP1). On an area where two bodies touch, a flat quad of samples whose fan about its centre
  would be too thin (version 8 left it flat) has its longest outer side split at its point on the
  surface: a sphere in a spherical seat was refused as a sliver at h 1 and 0.5 with the default curve
  tolerance, four samples on one circle, and meshes with V/h³ at least 1.3e-3. At 0.01 mm that seat
  now meshes with V/h³ down to 3.5e-9, above Studio's floor of 1e-12 but below the corpus floor of
  1e-6, from triangles of 5 degrees near the sphere's pole; that is an open item for a later stage.
- **Spheres.** **(decided, C, stage 5d: `claude/cad5d2-mesh @ 276fd7a6a`)** A face of a revolved
  sphere is sampled on a lattice: every edge is a circle, either a rim about the axis or a meridian
  seam that the face uses on both sides; at most one pole lies on its boundary; and its loops, mapped
  to angle and polar distance, enclose the face's area within 5 % (Green's theorem, R²(1 − cos σ/R) dt
  along each loop, a segment at a pole adding nothing). The axis is that of one of its boundary
  circles, else the direction to an edge's end. Rims are sampled with cone_count of their radius at
  the sphere's step, so a neighbouring face shares them, and seams at the step. Rows lie on circles of
  latitude from the far edge to the pole, or to the near edge where the face has no pole, √3/2 of the
  step apart along the meridian, each with cone_count of its own radius points per turn (a power of
  two, at least four) and a phase shared by no plane of symmetry with the row before (mirror_margin,
  as on cones; the first row's reference is the far rim's samples, and a last row also keeps the
  margin with the near rim); a pole on the boundary is one sample. A cap with no pole on its boundary
  whose loops enclose one pole of the axis (where the kernel gives the face a normal at that pole: an
  imported sphere whose own axis is not its boundary circle's, as NIST FTC-06 face 351) is filled about
  that pole, its rows running in to it and the pole one sample. **(F, stage 8: `b5c4e1f3c`)** The
  triangulation is the
  constrained Delaunay one in the stereographic plane about the pole, which is conformal and keeps
  circles circles. The step is min(h, √(4R·tol)): a sphere curves both ways, so a triangle's middle
  lies farther from it than a chord's sag. Measured on the ball in its cup, √(8R·tol) gave deviations
  of 0.1121 mm at the default tolerance and 0.0121 mm at 0.01, √(5R·tol) 0.0109 mm at 0.01, and
  √(4R·tol) 0.0723 and 0.0091 mm, within both. That closes the open item above: at 0.01 mm the
  contact face's smallest angle goes from 5.0 to 24.8 degrees and the mesh's smallest V/h³ from
  3.45e-9 to 2.29e-4 at h 2 (2.76e-8 to 1.89e-3 at h 1). **(decided, C, stage 5d: `28d412783`)** A
  whole sphere (one loop with both poles on it, every other point of it on one half-plane through the
  axis, and an area within 5 % of 4πR²) is split along the circle of latitude through its seam's
  sample nearest the equator: that circle is one row, made once and shared by both sides, and each
  side is a cap about its own pole, filled as above. The shell's spheres (case MQ9) go from smallest
  angles of 10.4 and 11.4 to 25.0 and 25.1 degrees and from V/h³ 9.66e-4 to 1.01e-2 at h 2 (volume
  −0.81 %, within the corpus bound); at h 1 and 0.5 their smallest angle is at least 22.1 degrees.
  A patch bounded by edges of other faces (an eighth of a sphere at a rounded corner) keeps
  projection, as does a whole sphere whose seam is not one meridian edge. Of the 210 corpus PLC
  hashes, only the shell's at h 2 and 1 change. The 15-degree refusal of
  the next bullet covers sphere faces on the lattice as it does cones: the same row-phase rule keeps
  their angles, and the ball cup's contact face measures 24.8 to 25.9 degrees at h 2, 1 and 0.5 with
  the default tolerance, h 2 at 0.05 and h 2, 1 and 0.5 at 0.01, so no model meshing today is newly
  refused.
- **Tori.** **(decided, C, stage 5d: `0ae7709cd`)** A face of a ring torus (R > r) is sampled on a
  lattice: rows on circles about the axis, √3/2 of the step apart along the meridian, the step
  min(h, √(8·min(r, R − r)·tol)) from the torus's least radius of curvature, each row with
  cone_count of its radius points per turn and the cone's phase rule. The triangulation is the
  constrained Delaunay one in the conformal plane (t, u), u = ∫ds/ρ, where the metric is
  ρ²(dt² + du²), so shapes in that plane are shapes on the torus; stage 5c's attempts in the
  arc-length plane stretched the rows by their radii. Rims take a row's count of their radius; seams
  and closed tube circles take the rows' spacing. Measured with the default tolerance, projection to
  lattice: a groove (R 5, r 2) 15.64 to 26.05 degrees at h 2, 11.47 to 27.39 at h 1 and 10.98 to
  26.86 at h 0.5; a swept band (R 10, r 2) 17.37 to 27.3 at h 2; a fillet's torus 12.8 to 26.8 at
  h 2; at 0.01 mm and h 2 the groove has 3,064 triangles instead of 6,144 and V/h³ 1.82e-4 instead
  of 6.93e-5. Eight of the 210 corpus PLC hashes change, and case MF3 expects the lattice. Horn and
  spindle tori (R ≤ r) keep projection; imported tori and tori cut by other faces were not measured
  on the lattice. Before stage 5d, faces on tori (a sweep along an arc, a revolved arc, an imported
  torus) kept the version 6 sampling, with the default curve tolerance below. Measured with it on a cylinder of
  radius 5 with a groove or a bead of radius 2 at h 2, 1 and 0.5: smallest V/h³ 3.77e-4 to 8.54e-3,
  torus-face deviation 0.011 to 0.042 mm. Without that default, the groove at h 2 was refused
  (`CAD_MESH_QUALITY`, a sliver of 7.5e-17). Two
  attempts at a torus lattice in stage 5c left slivers at the rims (smallest angles 0.1 to 1.7 degrees) and refined points
  outside the trim, and with a tolerance of 0.01 mm the version 6 sampling gives a torus face 6,144 to
  8,960 triangles. On the NIST CTC-05 part the kernel's torus parameters also differ from the imported
  surface by about 1e-3 mm, so an analytic projection of imported tori is not safe.
- **Free-form faces.** **(decided, C)** Free-form faces (sweeps along a helix, lofts, imported B-spline faces)
  keep the version 6 sampling: points moved onto the exact surface; their `deviation_mm` is measured
  as for any curved face. **(decided, C: `claude/cad5c-mesh @ c8ac286e4`)** A sample's foot is found
  on the face's chart, the kernel's parameterisation of the face, by Gauss–Newton steps from the
  parameters of the side's ends, and is kept where it lies on the trimmed face; anything the chart
  does not settle falls back to the kernel's closest point. The samples are those of the kernel's
  closest point (every point within 4e-12 mm) in a fraction of the time: a two-turn helix at h 1 and
  0.01 mm takes 3.9 s (105.9 s by closest points), a smooth loft 0.65 s (13.1 s). The sampling follows the face's kind, so the same
  shape can arrive by two routes: a frustum lofted between two circles is a free-form face (version 6
  sampling), while the same frustum imported from STEP is a cone (the cone lattice); a helical face is
  free-form whether swept or imported, on the version 6 sampling. Each curved face's
  entry in the boundary description names its sampling, `"sampling"`: `"lattice"` or `"projection"`,
  and its surface kind, `"surface"`: `plane`, `cylinder`, `cone`, `sphere`, `torus` or `other`, where
  `other` is every free-form face, swept, lofted or imported (the kernel's B-spline kind is not told
  apart). **(decided, C, stage 5d: `31de678cb`)** Each sample inside a free-form face (not on its
  edges) moves along the face by 1 % of the face's shortest side, in a direction fixed by its index,
  so two mirror-image faces no longer give four samples on one plane and one circle across their
  shared edge: since `c8ac286e4` a loft of squares at h 0.5 was refused as a sliver, and it now meshes
  with V/h³ 1.38e-4 (4.78e-5 at 0.01 mm); 2 % raised a helix's deviation to 0.955 of the tolerance.
  Every one of the 492 corpus cells keeps its deviation within the tolerance. Open item: at h 2 and
  0.01 mm that loft's smallest V/h³ is 7.47e-7, below the corpus floor, from tetrahedra that are well
  shaped for their size (V/L³ 1.6e-3, L about 0.16 mm where the waist curves) but small against h;
  whether the corpus floor should divide by a local size awaits a decision.
- **Sides and angles of curved-face samples.** **(decided, C)** The worker's refinement after the lattice
  splits every curved-face side longer than the size and every side farther from the surface than the
  curve tolerance, so every side is at most h long and, with a tolerance, every deviation is at most the
  tolerance (measured: longest side 1.000 h, deviation 0.00999 mm at a tolerance of 0.01 mm). Each
  curved face's entry in the boundary description records its smallest triangle angle,
  `"min_angle_deg"`. On a cone sampled on the lattice, the face the chord rule below is derived for,
  the smallest angle must be at least 15 degrees, or meshing is refused with `CAD_MESH_QUALITY`,
  `params` `{"reason": "angle", "face", "min_angle_deg"}` (measured on 340 lattice faces of the corpus
  and the stage 5c probes: every cone face at least 16.0 degrees). Other curved faces only record it:
  measured smallest angles there go down to 9.89 degrees (shell sides, a torus groove at h 1 and 0.5,
  fillets, a helix at h 1) on models that mesh today, so refusing them would be a regression. The
  smallest angle of 9.95 degrees on the drafted planar faces of a draft at h 2 is an open item.
  Since stage 5d the refusal also covers sphere faces sampled on the lattice (Spheres, above).
  **(decided, C, stage 5d: `5a894c8a1`)** A straight edge beside a much shorter one (shorter than half
  the spacing) is sampled at a spacing that starts at that edge's length and grows by half the
  distance along it, so the draft's planar faces go from 9.95 to 24.34 degrees at h 2 (the open item
  above is closed); planar lattice faces in the corpus measure at least 22.86 degrees.
  **(B, stage 7b: `76623ed41`)** An edge of a lattice face that is not sampled again (a curve other than
  a line or a circle) is graded beside a much shorter edge in the same way: its segments are bisected
  until each is at most twice that edge's length plus half the distance along. On X3 (NIST CTC-05) a
  0.205 mm edge beside a 9.7 mm cylinder–torus edge had left four cylinder corners at 1.08 to 2.5
  degrees and failed meshing at h 10 to 14; they are now 11.06 to 12.21 degrees, and X3 meshes at h 8
  to 20. With the
  shell's spheres and the tori on lattices, the smallest projected angle in the corpus is 12.0
  degrees. Planes and tori are not refused below 15 degrees (coordinator's decision, stage 5d): a
  tilted planar face may itself have a corner sharper than 15 degrees (a narrow trapezoid, a
  chamfer's tip), which no mesh of it can exceed, while the rims and seams of cone and sphere
  lattices meet at right angles.
- **The chord and deviation rule.** **(decided; the user approved on 2026-12-11)** The independent derivation
  (`claude/cad5c-acceptance @ 4727295`) bounds a cone face's `deviation_mm` by h²/(8ρ_min), or by the
  curve tolerance where it is smaller, and its area deficit by an interior term A·d/ρ_min plus a term
  for each rim, (π/6)·sin α·min(h², 8ρ_c·tol), valid while d ≤ ρ_min/8 and every triangle's smallest
  angle is at least 15 degrees. The registered deviation bound of 0.1 mm stays. Where no curve
  tolerance is given, the worker samples curved faces with a default curve tolerance of 0.1 mm, so the
  stage 5b cases T3, T4 and T5 at h 2 meet 0.1 mm inside the derivation's range. The derived area bound,
  which is looser than the registered rule because of the rim term, applies to the stage 5b open cases
  T3, T4 and T5 only, in a commit of its own that names the reason; D2, T1 and T2 keep the registered
  rule, and if the version 9 sampling makes one of them exceed it, the user is asked again.
- **Boundary sag.** **(decided; the user approved on 2026-12-13, stage 5d)** A curved face's
  `deviation_mm` is measured from its surface only. Each curved face's entry in the boundary
  description also records `"boundary_sag_mm"`: the largest distance of a sampled segment on a curved
  edge of the face from that curve, at the segment's midpoint, or 0 where the face has no curved edge.
  It bounds how far the face's sampled boundary, and that of a planar face sharing the edge, lies from
  the exact one, and it is at most the curve tolerance (measured on the part and analysis corpora at
  h 2 and 1, with the default tolerance and with 0.01 mm: at most 0.998 of the tolerance, with every
  `deviation_mm` unchanged). The cap-area bounds of the stage 5b cases T3, T4 and T5 take the larger of
  the two values as their deviation: the r = 5 rim of T3 at h 2 has 16 points and a sag of 0.098 mm,
  which the surface deviation of 0.056 mm missed, so its cap's error of 2.00 mm² exceeded the bound of
  1.765 mm² and now meets 3.075 mm². This widens four cells with the default tolerance (T3 at h 2 and 1,
  T4 and T5 at h 1) and no other bound; every other bound and Studio's `CAD_MESH_QUALITY` checks keep
  `deviation_mm`.
- **Time before meshing.** **(decided, C: `claude/cad5c-mesh @ 024dc41ae`; B: `claude/cad5c-pattern @ 5ee7e9cf7`)** The
  estimate before meshing also bounds the worker's sampling and replay time. It counts F, the curved
  faces times their pattern applications, not sampled points: halving the size gives 2.5 times the
  points and 1.53 to 1.70 s. The quadratic term of stage 5b came from one exact closest-point query per
  face, each costing about as much as the whole body; version 9 classifies sample points by an analytic
  projection on planes, cylinders, cones and spheres, and moves points with the kernel only on the faces
  it seeds, with a byte-identical boundary description. Replay for meshing at h 2 then takes 1.6, 3.6,
  7.8, 10.6 and 14.6 s for 64, 144, 256, 324 and 400 holes (stage 5b: a timeout at 400); about
  1.6 + 0.02·F + 6e-5·F² s on one test machine. The pattern step then builds each hole tool once and
  moves its copies by a rigid transform (a through hole's tool reaches the farthest copy's exit; a blind
  hole keeps its depth), with the same references, sources and refusals and areas and volumes within
  1.5e-14 relative; replay for meshing at h 2 takes 12.2, 21.5 and 38.8 s for 400, 576 and 784 holes.
  A model with F over 400 is refused before meshing with `CAD_MESH_LIMIT`, `params`
  `{"reason": "time", "estimate", "limit"}`, instead of the worker's timeout `CAD_WORKER` `timeout`.
  Free-form faces are not in the estimate: on their chart their time does not follow their area or
  their sample points but the kernel's trim, centroid and fallback queries (with a 0.1 mm tolerance at h 1, a
  two-turn helix of 118 mm² takes 1.0 to 1.1 s and a twenty-turn helix of 1,184 mm² 23 to 24 s, ten
  times the area in 22 times the time, with 8,192 triangles). A model whose free-form faces take
  longer than the worker's limit (20 s then) is refused by its timeout, `CAD_WORKER` `timeout`, as the
  twenty-turn helix is at h 2 and 1 (since stage 7c the replay for meshing waits 30 s, [stage 7c
  section 3.6](cad_stage7c.md#36-the-replay-for-meshing-waits-30-s), and since stage 8 every request 60 s; the helix is not measured again); at h 0.5 or 0.01 mm it is refused `CAD_MESH_UNSUPPORTED`
  (`surface`). A faster trim check on faces whose trim is not their chart's rectangle is an open item
  for a later stage.

- **Thin walls (K3).** **(decided, C: `claude/cad5c-mesh @ 8d8d7d728`)** On the stage 5b tree K3 (a 0.2 mm
  shell at 1 mm, at most 1.5 times an independent Gmsh mesh, 5,484) gives 38,286 tetrahedra; the
  mesher's radius-edge bound refines the surface of a thin wall down to about its thickness. Version 9
  changes the worker, not the mesher. A thin wall is two planar faces of one body whose normals are
  within about 8 degrees of opposite, whose gap is less than h/1.26 and whose outlines' bounding boxes
  overlap in the plane. Both faces are sampled on the planar lattice at the size and passed to the
  mesher as locked triangles; the body's other faces are not locked (shared edges keep their line
  samples). The estimate counts no excess for a locked wall and 3.2 tetrahedra per locked triangle
  (measured 1.6 to 3.1; estimate over actual 1.0 to 2.5); since [version 16 section 21.3](cad_document_v16.md#213-how-the-tetrahedra-are-counted)
  a flat one counts 1.5. Measured: K3 5,268 tetrahedra, smallest V/h³
  1.46e-3, exact volume, 1.4 s; a 0.1 mm shell at 1 mm 5,990 tetrahedra in 1.6 s (stage 5b: 152,195 in
  32 s); a 1.2 mm wall at 2 mm is not locked. Of 150 boundary descriptions of the corpus (75 fixtures at
  h 2 and 1), the 132 without a cone or a thin wall are byte-identical. The wall is then one
  tetrahedron thick (aspect about h/t = 5), so the acceptance case K6 checks conduction across it
  against an independent reference (1789.4 W, tolerance 0.05).
  **(C, stage 8: `d6b35b422`)** A wall is thin only when its gap is also less than 0.5 times the smaller
  of the median segments of its two faces' outlines (K3: a 0.2 mm wall, outline segments of 0.83 mm at
  h 1, stays locked). A wall whose outline is already sampled about as finely as twice its thickness, such
  as curved edges at the curve tolerance on a part much larger than the wall, is left to the mesher, since
  locked triangles at the size would meet those samples at angles of a few degrees. A planar face on the
  lattice (a thin wall's or a tilted face's) takes a step of twice its outline's median segment, at least
  h/2 and at most h, where it took h. The 211 mesh settings of the part corpus give the same tetrahedra,
  quality, point counts and refusals.
  **(F, stage 12)** A thin wall less than h/8 thick (four times its thickness under h/2) has both faces and
  their edges laid at h/2, not h: at the size such a wall's tetrahedra are about h/t times as wide as they are thick.
  Measured on the public NIST CTC-03 at h 29.745 mm (plates 1 to 3 mm), tetrahedra with a mean ratio
  12 (3V)^(2/3) / Σl² under 0.05: e2 7,374 of 122,906 → 781 of 120,428, ap203 5,556 of 135,502 → 612 of
  133,618; its largest thermal-structural stress ap203 11.93 → 3.02 MPa (3.01 on a mesh at h/3), e2 3.87 →
  2.91 MPa. Plates 200 × 100 mm at h 11.18 grow 1.9 to 2.7 times (t 1 to 0.1 mm; criterion set before measuring:
  under 4). A floor of max(4t, h/2) for every wall under h/4 was measured first and dropped: it laid K3 at 0.8 mm,
  6,296 tetrahedra over its bound of 5,484; K3 (h/t = 5) is laid at the size as before. A wall of
  exactly h/8 (0.1 mm at 0.8 mm) stays at the size: four thicknesses are compared with h/2 less a share of 1e-9,
  so that the rounding of its measured gap does not depend on where the part lies.
  Of 42 public parts at their registered sizes, 37 are byte-identical, five change (CTC-03 e2, ap203 and two rc
  files, STC-10 e2) and none is newly refused.
- **Planes flush to a hair (stage 13).** Planar faces normal to one axis that share points and whose coordinates lie within
  the PLC's welding tolerance of each other are one plane: all their vertices take the coordinate of the first of them.
  Before, the shared points took the last face's coordinate, and the others were then not exactly in one plane and were
  given as locked triangles of their own vertices. Measured on a plate 60 × 40 × 20 mm with a hole of radius 6 and a pin
  of that circle extruded 20 mm as a second body, whose tops the kernel puts at 20 and 19.999999999999993: the plate's
  top was 22 triangles at every size (smallest angle 1.5 degrees), its mesh at h 4 2,999 tetrahedra with a worst mean
  ratio of 0.055; now one facet, 6,543 tetrahedra and 0.441, as a pin 5 mm longer (6,839 and 0.441).
  A group of such planes spans at most that tolerance: a plane that would widen it further keeps its own coordinate.
  A planar face still given as triangles has, for each edge inside it, the chord's midpoint as its exact point
  (`edge_points`, version 16 section 17.2), where it had none: on NIST CTC-01 rd at h 7 and 5.5, 3 such edges.
- **Flat tetrahedra in thin layers.** **(stage 8)** The two faces of a thin wall carry the same lattice, so many groups
  of four samples lie exactly in one plane, and the mesher can leave a tetrahedron on such a group: V / h³ of 1e-16 to
  1e-19, refused as `sliver`. A mesh refused for that alone has these tetrahedra, and no others, removed before it is
  refused. First the tetrahedra round one of the flat one's edges are replaced by the best other set on the same nodes;
  where that does not work and its nodes form a convex quadrilateral, one node goes where the diagonals cross and the
  tetrahedra round both diagonals are cut there. Where one diagonal lies on a facet, as when the flat tetrahedron lies on
  a tilted face whose samples are off its plane by rounding, that one stays, and the tetrahedra round the other are
  replaced by those from one node inside them to each of their outer triangles. Where none of this works, the nodes inside
  the body round the flat tetrahedra left are moved, once: round by round, each to where the worst tetrahedron it belongs to
  is best (the mesher can leave nodes 1e-8 mm from a face, in a row beside the long edge of a narrow triangle). A
  tetrahedron still flat is taken out with the flat ones beside it and those over them that a new node inside does not
  see whole, and the hollow is filled from that node (three flat ones side by side on one face). No node on a face or a
  contact ever moves. With more than 200 flat tetrahedra left neither is tried. An edge on a body's face or a contact is never removed or cut, so faces,
  contacts, areas and names stay as they were. The floor of 10⁻¹² is unchanged. Every check of version 6 section 8 then
  runs again on the result, and a mesh that cannot be cleaned, or fails a check, is refused as it was. The mesh's `stats`
  gain `flat_removed` `{"flips", "nodes"}`, the edge removals made and the nodes added, and `"moved"`, the nodes moved, where
  any were; a mesh that passed the checks as
  the mesher made it has no such key and is not changed. Measured on a chip package (16 × 16 × 1.6 mm, a 0.1 mm attach
  layer): a quarter of it meshes at all of 15 sizes from 0.25 to 3 mm (before: 4), the whole at 7 of 10 (before: none), with 0 to 6
  nodes added. Limit: at h 1.6, 1.5 and 0.8 mm the whole package is still refused; where examined (1.5 and 0.8) the mesh holds nodes
  the mesher put 1e-15 to 1e-14 mm off a plane (measured before nodes were moved). With moved nodes and refilled hollows
  two public parts mesh that were refused: CTC-04 at h 93.57 mm (746,312 tetrahedra, 173 nodes moved, smallest V / h³
  1.9e-12, about 30 s more) and CTC-02 at h 9 mm (1,067,043, one node added), both measured with the element limit
  lifted in the test.
- **X3 and the K2 floor (stage 7c section 3.3, user's decision).** The K2 floor of `V / h³` at least 1e-6
  is not applied to X3 (NIST CTC-05). Its smallest `V / h³` is recorded per size: 1.85e-6 at h 8,
  9.61e-7 at h 10, and 6.73e-8 to 1.31e-7 at h 12 to 20, set by a 0.205 mm feature beside its curved
  faces; every size meshes and solves.

## 8. Worker protocol 8

Protocol 8 keeps the protocol 7 requests and replies and adds the `sweep` and `loft` steps, their
sources (section 5) and refusals (section 6), and the meshing changes of section 7. Studio and the Python
side check protocol 8 and the pinned kernel revision, as before.

**`spline_edges` (added on 2026-12-18, the protocol number unchanged).** A face table entry, of a part or
of an assembly, may carry `spline_edges`: the number of the face's distinct boundary edges that the kernel
stores as splines, given only for a face on an analytic surface (plane, cylinder, cone, sphere, torus) and
left out when it is 0; a face on a `bspline` surface never has it. It is a fact about the kernel's model,
not a tolerance: the acceptance corpus relaxes a face's area only where a measure names that face and the
worker reports `spline_edges` on it (section 11 item 6, W3).

**`display` (added on 2026-12-18, the protocol number unchanged).** A replay that builds the display mesh
(every replay that is not `--plc`, `--step-export` or `--step-list`, of a part or of an assembly; the
measures and the face table come in the same reply) is refused with `CAD_WORKER`, `params.reason`
`display`, when the kernel's tessellation gives some face no triangle (a horn torus, R = r), instead of
returning a model with a face Studio cannot draw or pick. `params.face` names the first such face, in
body order and then face table order: its reference (qualified by its instance in an assembly) or its
`?<body>/<n>` tag. It applies to every document version, as `timeout` does (version 7). Meshing such a
face is `CAD_MESH_UNSUPPORTED` `surface` with `params.cause` `display` (version 6, section 8); a STEP export builds no display mesh
and writes it.

## 9. Results and compatibility

**Results.** A run of a version 9 document saves a `cad-steady-heat-v3` record with the version 9
document embedded. The `-v3` reader accepts embedded documents of versions 6–9 and checks each with its
own version's rules. A run of a version 1–5 document embeds its upgrade to version 9.

**Compatibility.**

- **Reading.** Readers accept versions 1–9. A version 8 file is checked against the version 8 grammar
  first (a `sweep` or `loft` command in it is `CAD_SCHEMA`), then upgraded: `version` becomes 9.
  Nothing else changes. Versions 1–7 are upgraded to version 8 first.
- **Limits.** The limits of version 8 are unchanged.
- **Saving** writes version 9. An upgraded file replays with the same measures, references and
  conditions as the original. Models with faces on cones get a
  new mesh key, because those faces are sampled with a count per row.
- **Older Studio builds** read at most version 8 and refuse version 9 with `CAD_VERSION_NEWER`.

## 10. Who changes what

| Part | Owns | Delivers |
|---|---|---|
| Schema and editing | the version 8 files of this part | Version 9 read, validate and save; the upgrade from version 8; the two commands with their fields and ranges; path and section checks readers can make without the kernel (a path sketch's chain and branches, a section's closed loops, by topology); `CAD_FEATURE_IN_USE` through used sketches; the change records of section 5; face labels; the oracle's `upgrade_v8` |
| Worker | `tools/studio_cad/` | Protocol 8; the sweep, helix sweep and loft steps with exact face history and the sources of section 5; the tangency, start and helix checks before the kernel; the refusals of section 6; areas and centroids of torus bands and frustums in closed form where the kernel's integration is the slow path. Also, as an investigation only: what a newer SolidCraft release changes for the kernel's known loft and shell failures (T-156, T-202) and for the stage 5a cases U7 and W3 (no pin change in this version) |
| Mesh, solve and server | `cad_mesh.py`, `cad_heat.py`, `cad_replay.py`, `model3d_api.py`, the cone path of `sample.rs` and `lattice.rs` | Protocol 8 in Python; the in-memory upgrade carried to version 9; points per row on cones; the time estimate before meshing; the K3 and frustum measurements of section 7 |
| Studio | the version 8 files of this part | Sweep (profile, path sketch or helix) and loft (sections in order) editing in the feature tree, previewed by replaying the candidate document; choosing a path sketch (a new selection kind); the drags of section 5; the new refusals and `CAD_MESH_LIMIT` `time` in English and Korean |

The schema and server parts land together, as in version 8. The acceptance cases, their independent expected values
and the independent derivation of section 7 are registered apart from all four parts, before the
implementation. Tests and pages whose version 8 expectations this page changes (mesh keys of models with
faces on cones) are updated by the part that lands the change, in a commit of its own that names the
reason.

## 11. Review answers

The parts answered the review questions of the draft before this page landed; their answers are
recorded here, and the rules they settled moved into the sections named.

1. **Kernel sweeps (B, 12-11, pinned revision).** `sweep` takes path segments of lines and arcs; the
   profile is swept where it is drawn (beside a line path: the same prism moved; beside an arc: about
   the arc's axis at its own distance; tilted: accepted, keeping its attitude). A profile plane that
   contains the start direction is refused in words. Kinked paths (mitred), a bend radius below the
   profile's reach (a body in two regions that passes the validity checks) and an overlapping helix
   (one valid body with too little volume) build without refusal, so the worker checks them
   (section 3). Path segments not end to end are refused by the kernel; the readers check the chain
   first. `sweep_helix` turns right-handed about its axis, `turns` in (0, 1500], any finite non-zero
   pitch (a negative one descends), no start angle, outer loops only.
2. **Kernel lofts.** Two to fifty closed planar sections in order; two are ruled (squares 2 → 1 over
   3 mm: 7 mm³; circles 2 → 1: 7π mm³, the wall a spline), three or more smooth (sections 2, 1, 2:
   20 % below the ruled frusta); no switch. Shifted start vertices, reversed loops and circles started
   90 degrees apart give untwisted solids, and different curve counts are accepted (a circle's one
   curve spans all four sides of a square). Out-of-order sections return a body with a non-positive
   volume; coplanar sections are refused in words. The kernel's known failure T-156 (two 20 × 10
   rectangles on planes 45 degrees apart sharing a long side on their common line) is refused as
   "SMLib loft: SMLib failed (status 1001)"; 5 mm off that line the loft builds.
3. **Face history.** All faces are generated from operand 0: sweep walls from their profile curve
   (outer loop, then holes), caps start and end; a circle along line, arc, line is a cylinder, a torus
   band and a cylinder from the same curve (one group). Loft walls carry the curves they join, numbered
   across the sections.
4. **Measures.** The kernel's area of a torus band takes 60–250 ms and of a helical face 360 ms, so
   the worker computes them in closed form: a band of a circle `r` swept along an arc `R`, angle `θ`,
   has area 2π r R θ and its centroid on the arc's bisector at (R² + r²/2) / R · sin(θ/2) / (θ/2) from the
   arc's centre; a helical face's area is a one-dimensional quadrature, which differs from the kernel's
   approximated face by about 10⁻⁷ relative (the volumes agree to 10⁻¹⁶). Loft walls take 5 ms or less.
5. **Hand, skins and turns.** A negative pitch turns the kernel's screw left-handed: from (3, 0, 0)
   a quarter turn about +z with pitch 2 ends at (0, 3, 0.5); about −z with pitch −2 at (0, −3, 0.5),
   rising along +z and turning left, as section 3 writes. Skins through three or more sections
   interpolate them (points 10⁻⁴ mm inside and outside a middle section classify inside and outside,
   ±10⁻⁵ mm on the boundary, for circles 2, 1, 2, squares 2, 1, 2 and four squares 2, 1, 1.5, 2). A ruled
   loft through three or more sections can be built as two-section lofts united (squares 2, 1, 2:
   14/3 mm³ exactly), but where neighbouring walls are coplanar the union merges them into a face with
   two sources and no reference, which needs a naming rule; it is left out of this version. The turn
   limit of section 4 comes from the probes there. The loop's first point plays no part in a loft's
   pairing (the kernel matches); a circle starts at its sketch's +x.
6. **A newer kernel (B, investigation only; the pin is unchanged).** The same probes on SolidCraft
   v0.60.2 (`f4a4d76`) give the same volumes and face kinds for every sweep and loft; only the face order
   of a square-to-circle loft differs. T-156 is still refused. The kernel's known failure T-202, a 2 mm
   shell of a box with a lofted tunnel, is refused on the pin ("Face Near missing Seam", so `CAD_SHELL`
   `kernel`) and builds on v0.60.2 (fixed after the pin). The stage 5a open items stay open: U7 is
   still refused, with more validity failures than on the pin, and W3 measures the same. A pin change
   would bring only the T-202 fix; it is not made in this version. W3's cause, found on 2026-12-18:
   `offset_faces` makes the kernel rebuild the moved disc's boundary circle as a spline up to 8.1e-9 mm
   inside it, so the disc's area is 1.704e-9 relative below 25 pi, its integral being exact; the user set
   the area of such a face (an analytic surface with a spline edge, with `spline_edges` in the
   face table and named in the corpus) to relative 1e-8 ([acceptance tolerances](cad_part_acceptance.md#tolerances)).

## 12. Implementation notes

Added by the parts as they land, in the order schema, worker, server, Studio.

- **Reader and writer.** `workspace-cad-schema.mjs` (Studio) and
  `tools/studio_cad/document.rs` (worker) apply the same checks and the same upgrade, and give the same
  code, pointer and `params` for each document error (`tests/simcase/studio_cad_schema.cjs`,
  `tests/simcase/test_studio_cad_upgrade.py`). A version 8 file is checked against the version 8
  grammar first (a `sweep` or `loft` command is `CAD_SCHEMA` at its `op`), then only its version
  becomes 9. The example of section 1 is read by both readers as a test.
- **Order of checks.** Within a command the types come in key order: a sweep's `operation`, then its
  `path`, which is `{sketch}` when it has a `sketch` key and is otherwise checked as a helix; a key
  outside that shape is `CAD_SCHEMA` at `/commands/<i>/path/<key>`, as a version 8 direction's is. A
  helix's `axis` is checked as a version 8 direction, then `pitch`, `turns` and `hand`. A loft's
  `sections` are a list of at most 16, each exactly `{sketch}`, then at least two with no sketch named
  twice (`CAD_SCHEMA` at `/sections`). The references come after the identifiers, command by command:
  a sweep's profile sketch, then the body (made, not consumed), then the path: a path sketch (before the
  sweep, used by no other feature, then the chain of section 3), or a helix's axis, pitch range and
  turns range. A loft's body comes first, then each section in order, each one completely (before the
  loft, used by no other feature, then its loops) before the next. A sketch named twice across features
  is `CAD_SKETCH_REUSED` at `/commands/<i>` of the second.
- **Editing.** `addFeature` and `editFeature` take `sweep` and `loft` with IDs from `next_id`
  (prefixes `sweep`, `loft`) and write their keys, a path's, a helix axis's and each section's, in the
  order of section 4; `operation` defaults to `new`, as an extrusion's does. `CAD_FEATURE_PARAMETERS`
  lists every field, `body` and `operation` included. `featureSketches` returns every sketch a feature
  uses (its profile, its path sketch, its sections); each is a dependent of the feature, deleting one
  alone is `CAD_FEATURE_IN_USE`, and deleting the feature deletes them all. A workplane that a helix's
  axis names is a dependent of the workplane. A unit change scales `pitch` and keeps `turns`.
  `rebuildFromBlank` adds a workplane that a feature names first (a helix's axis, a draft's neutral
  plane, a pattern's direction) just before that feature.
- **Change records.** A sweep's profile and a loft's first section follow the extrusion
  outline rules; editing a sweep's path, or another section's dimensions or order, keeps every
  reference. A loft whose other sections change their sketch set or curve counts ends every wall and
  keeps its caps; another profile or first section ends every face of the feature. A sweep's or loft's
  source `<feature>/<sketch>/<kind>/<curve>` belongs, for the source rules, to the feature its first
  part names.
- **Face labels.** `cadFaceLabel` words a sweep's wall as "Sweep wall · <curve>" ("스윕 벽 ·
  <curve>") and its caps as "Sweep start", "Sweep end" ("스윕 시작면", "스윕 끝면"), and a loft's
  as "Loft wall · <curve>", "Loft start", "Loft end" ("로프트 벽 · <curve>", "로프트 시작면",
  "로프트 끝면"), by the op of the command the reference names.
- **Worker (the schema part's share).** `cad_replay.DOCUMENT_VERSION` is 9, and `upgrade_v6` in `cad_heat.py`
  takes a version 6 document step by step to it; a heat record embeds a document of version 6 to 9.
  Until the worker's steps land, the worker refuses a sweep or loft at its command (`CAD_REPLAY`).
