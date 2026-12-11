# CAD document version 9: sweeps and lofts

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_document_v9.md)

[Documentation home](../../README.md) · [Experimental workspace](workspace.md#dimensioned-cad-documents) · [Version 8](cad_document_v8.md)

**Status: draft for review.** This page is the draft contract for the third part of the fifth stage of
Studio CAD (5c): sweeps and lofts, and the meshing rules they and the stage 5b open items need. Studio
and the CAD worker do not read or write version 9. The tracks of section 10 review this draft before it
lands; the acceptance cases are registered apart from them. Questions still open for review are marked
**(review)**.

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
  "name": "Bent tube and tapered fin",
  "unit": "mm",
  "next_id": 12,
  "files": [],
  "workplanes": [],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "ZX",
     "points": [{"id": "a", "xy": [0, 0]}, {"id": "b", "xy": [20, 0]}, {"id": "c", "xy": [40, 20]},
                {"id": "o", "xy": [20, 20]}],
     "lines": [{"id": "straight", "start": "a", "end": "b"}],
     "arcs": [{"id": "bend", "center": "o", "start": "b", "end": "c"}], "circles": [],
     "constraints": [{"id": "origin", "kind": "origin", "point": "a"},
                     {"id": "flat", "kind": "horizontal", "line": "straight"},
                     {"id": "run", "kind": "length", "line": "straight", "value": 20},
                     {"id": "smooth", "kind": "tangent", "line": "straight", "curve": "bend"},
                     {"id": "r-bend", "kind": "radius", "curve": "bend", "value": 20},
                     {"id": "quarter", "kind": "angle", "curve": "bend", "value": 90}]},
    {"op": "sketch", "id": "sketch2", "plane": "YZ",
     "points": [{"id": "p", "xy": [0, 0]}], "lines": [], "arcs": [],
     "circles": [{"id": "outer", "center": "p", "r": 3}, {"id": "inner", "center": "p", "r": 2}],
     "constraints": [{"id": "k1", "kind": "origin", "point": "p"},
                     {"id": "k2", "kind": "radius", "curve": "outer", "value": 3},
                     {"id": "k3", "kind": "radius", "curve": "inner", "value": 2}]},
    {"op": "sweep", "id": "sweep3", "sketch": "sketch2", "body": "body4", "operation": "new",
     "path": {"sketch": "sketch1"}},
    {"op": "sketch", "id": "sketch5", "plane": "XY", "...": "a 10 x 2 rectangle at x = 60"},
    {"op": "sketch", "id": "sketch7", "plane": "wp6", "...": "a 4 x 1 rectangle, 30 mm above"},
    {"op": "loft", "id": "loft8", "body": "body9", "operation": "new",
     "sections": [{"sketch": "sketch5"}, {"sketch": "sketch7"}]}
  ],
  "materials": [{"id": "mat-cu", "name": "Copper", "thermal_conductivity": 390}],
  "bodies": [{"body": "body4", "material": "mat-cu"}, {"body": "body9", "material": "mat-cu"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc-in", "kind": "fixed_temperature", "kelvin": 350,
     "faces": ["body4/sweep3/sketch2/start"], "unresolved": []},
    {"id": "bc-wall", "kind": "convection", "coefficient": 10, "ambient_kelvin": 293.15,
     "faces": ["body4/sweep3/sketch2/side/outer"], "unresolved": []}
  ]
}
```

**(review)** The example is abridged (`"..."`) until the keys of section 4 are settled; the landed page
gives a complete document that the worker replays as written, as version 8 section 1 does.

`body4` is a tube of 3 mm outer and 2 mm inner radius swept along a 20 mm straight run and a 90 degree
bend of 20 mm radius. Its outer wall is one face group (version 7 section 5) of a cylinder band, a torus
band and nothing more, named by the profile curve `outer`. `body9` is a fin lofted from a 10 × 2 mm
rectangle to a 4 × 1 mm one 30 mm above it.

## 2. Identifiers

Version 8 section 2 applies. The new features take the prefixes `sweep` and `loft`, with IDs from
`next_id`.

## 3. Paths and sections

- A **path sketch** is a sketch whose lines and arcs form one open chain, each curve's end the next
  curve's start, with no circle and no branch (else `CAD_SWEEP` `path`, `params.cause` `closed`,
  `branch`, `circle` or `empty`). Its curves are taken in chain order from the end that is not in the
  profile's plane, or **(review)** from the chain's first point in the sketch's point order.
- Consecutive path curves meet **tangentially**: the angle between their tangents at the shared point is
  at most 0.01 degrees, checked by the worker before the kernel (else `CAD_SWEEP` `corner`, `params`
  `{"point", "angle"}`). The kernel's mitred corners are not in this version.
- The **profile** of a sweep is a sketch with closed regions, as an extrusion's. Its plane must contain
  the path's first point and be perpendicular to the path's first tangent within 0.01 degrees (else
  `CAD_SWEEP` `start`). The profile keeps its attitude to the path as it moves (the kernel's
  perpendicular frame).
- A **helix** path is written instead of a path sketch: an `axis` (version 8 section 3), a `pitch` (the
  rise per turn, in the document unit) and `turns`. The profile turns about the axis right-handed and
  rises along it, keeping its attitude to the axis (a screw motion). The profile's plane must contain the
  axis (else `CAD_SWEEP` `helix`, `params.cause` `plane`) and no region may cross it (`cause` `axis`).
- A **section** of a loft is a sketch with exactly one closed region and no holes (else `CAD_LOFT`
  `section`, `params` `{"sketch", "cause"}`). Sections are skinned in the order written.
  **(review)** Two sections give a ruled wall (degree 1 across them); three give a skin of degree 2 and
  four or more of degree 3, as the kernel does: the document does not choose. Sections need not be
  parallel or have the same number of curves; the kernel pairs their spans by parameter (track B to
  confirm the pairing rule and where it refuses).

**References and order.** A sweep's `sketch` and its path's `sketch`, and each section's `sketch`, must
name a sketch before the command (`CAD_ID_UNKNOWN`, `CAD_FEATURE_ORDER` as for an extrusion). A
sketch may be both a section of one loft and the profile of an extrusion; a path sketch has no closed
region and cannot be a profile. Deleting a sketch a sweep or loft uses is `CAD_FEATURE_IN_USE`.

## 4. Sweep and loft features

| Command | Fields | Effect |
|---|---|---|
| `sweep` | `sketch`, `body`, `operation`, `path` | moves every closed region of `sketch` along `path`; `operation` as for an extrusion (`new`, `join`, `cut`, `intersect`) |
| `loft` | `body`, `operation`, `sections` | skins one solid through `sections` in order; `operation` as for an extrusion |

**Keys.** Writers write the keys in this order; readers accept only these keys (`CAD_SCHEMA`):

| Command | Keys |
|---|---|
| `sweep` (sketch path) | `op`, `id`, `sketch`, `body`, `operation`, `path` with `{"sketch"}` |
| `sweep` (helix) | `op`, `id`, `sketch`, `body`, `operation`, `path` with `{"axis", "pitch", "turns"}` |
| `loft` | `op`, `id`, `body`, `operation`, `sections`, each `{"sketch"}` |

**Fields.**

- `pitch` is a length, 10⁻³–10³ mm after conversion (`CAD_RANGE`), scaled by a unit change. `turns` is
  0.1 up to the kernel's `MAX_HELIX_TURNS` (`CAD_RANGE`). A pitch smaller than the profile's extent along
  the axis makes turns overlap and is refused (`CAD_SWEEP` `helix`, `cause` `overlap`).
- `sections` holds 2–16 sections and no sketch twice (`CAD_SCHEMA`). **(review)** Sections wrap in a
  `{"sketch"}` object so that a later version can add a section's start point or tangency.
- `body` and `operation` follow version 5 section 6: `new` makes a body, the others change a body made
  before and not consumed.
- The editable fields are every field but `body`; editing `path` may switch between a sketch and a
  helix. Dependents follow version 8 section 4: a sweep or loft that a later feature, condition or
  reference uses keeps its faces' references through edits that keep its sketches' curves (section 5).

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
  path order. A helix makes one free-form wall per profile curve. **(review, B)** whether the kernel's
  history gives each face of a wall its profile curve and path curve exactly (`sweep_origins`).
- **Loft walls** are named by the curves of the first section; a wall the kernel splits at a knot is one
  group. **(review, B)** whether a loft reports exact history; if not, the worker refuses with
  `CAD_WORKER` `history` (version 8 section 5) and this row changes.
- The version 5–8 rules then apply: a face has a reference only when it has exactly one source and no
  other face carries it; groups keep their reference while their faces are kept one to one.

**Change records.** The structural rules of version 5 section 9 extend to the new features: renaming or
replacing a profile or first-section curve carries its wall's reference as it does an extrusion's side;
changing `path`, `pitch`, `turns` or a later section keeps every reference and condition (the walls and
caps are the same faces, reshaped). Removing a section other than the first keeps them; replacing the
first section is a new set of walls with no conditions (`deleted`, rule 2).

**Dragging faces.** A sweep's or loft's face is not dragged; its drag names the dimension to edit
(**(review, D)**: the path's or section's sketch dimension nearest the face, or none).

## 6. Refusals

New codes, at `/commands/<i>` with `params.reason`:

| Code | Reason | When |
|---|---|---|
| `CAD_SWEEP` | `path` | the path sketch is not one open chain of lines and arcs; `params.cause` |
| `CAD_SWEEP` | `corner` | consecutive path curves are not tangent; `params` `{"point", "angle"}` |
| `CAD_SWEEP` | `start` | the profile's plane does not hold the path's start or is not perpendicular to it |
| `CAD_SWEEP` | `helix` | `params.cause` `plane`, `axis` or `overlap` (section 3, 4) |
| `CAD_SWEEP` | `self_intersection` | the swept solid meets itself (a bend radius below the profile's extent toward the centre); checked by the worker where it can be from the path's radii, else reported by the kernel |
| `CAD_SWEEP` | `kernel` | the kernel refuses the sweep; `params.message` |
| `CAD_LOFT` | `section` | a section has no region, several regions or a hole; `params` `{"sketch", "cause"}` |
| `CAD_LOFT` | `kernel` | the kernel refuses the loft (such as a section whose curves split an edge on a planar common line, the kernel's known failure T-156); `params.message` |
| both | `empty`, `disconnected` | the result is empty or falls into pieces |

`CAD_MESH_LIMIT` takes `params.reason` `time` (section 7). Studio words every refusal from its code and
other `params`; a `kernel` refusal carries the kernel's English text in `params.message`.

## 7. Meshing

Version 8 section 7 applies, with these changes. Each is to be settled by track C's measurements and
track E's derivation before this page lands.

- **Cones: points per row.** **(review, C)** Version 8 lays rows of equal point count with a staggered
  phase. On a cone the row circles shrink toward a narrow neck, so equal counts make short sides there
  (the stage 5b open item T4). Version 9 gives each row its own count, from the size at the row and its
  radius, with a rule that changes the count between neighbouring rows only where no four points of the
  two rows lie on one circle (phase-safe). Neighbouring faces that share a rim take the same samples on it.
- **Tori and free-form faces.** **(review, C)** Faces on tori (a sweep along an arc) are sampled on the
  same lattice in the torus's developed parameter plane with points per row as for cones, or keep the
  version 6 sampling, as track C's measurements decide. Free-form faces (`bspline`, `other`: sweeps
  along a helix, lofts) keep the version 6 sampling: points projected onto the exact surface by the
  kernel; their `deviation_mm` is measured as for any curved face.
- **The chord and deviation rule.** **(review, E)** Track E derives, before any acceptance case is run
  again, an upper bound on a sampled face's area deficit and on its `deviation_mm` from the size, the
  curve tolerance and the principal curvatures, for singly curved faces first (cylinders, cones) and
  doubly curved ones after. The derivation is a section of this page. Where its bound is as strict as or
  stricter than the stage 5b numbers, the worker meets it (for instance by tying the default curve
  tolerance to the size on curved faces). Where it is looser, the numbers are not changed until the user
  approves, and an approved change is a commit of its own that names the reason.
- **Time before meshing.** The estimate before meshing also bounds the worker's sampling and replay time
  from the model (**(review, C)**: from the number of sampled points, or from faces and pattern
  applications). A model over the bound is refused before meshing with `CAD_MESH_LIMIT`,
  `params` `{"reason": "time", "estimate_s", "limit_s"}`, instead of the worker's timeout
  `CAD_WORKER` `timeout` (stage 5b: about 324–400 pattern holes at a size of 2 mm).

The thin wall estimate of version 8 section 7 is unchanged. **(review, C)** The stage 5b case K3 (a 0.2 mm
shell at 1 mm, at most 1.5 times an independent Gmsh mesh) and the cost of frustums (about twice the
tetrahedra and five times the time of a cylinder of the same size) are measured, and this section states
what changes, if anything.

## 8. Worker protocol 8

Protocol 8 keeps the protocol 7 requests and replies and adds the `sweep` and `loft` steps, their
sources (section 5) and refusals (section 6), and the meshing changes of section 7. Studio and the Python
side check protocol 8 and the pinned kernel revision, as before.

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
  conditions as the original. Models with faces on cones (and, if section 7 so decides, on tori) get a
  new mesh key, because those faces are sampled with a count per row.
- **Older Studio builds** read at most version 8 and refuse version 9 with `CAD_VERSION_NEWER`.

## 10. Who changes what

| Track | Owns | Delivers |
|---|---|---|
| A — schema and editing | the version 8 files of track A | Version 9 read, validate and save; the upgrade from version 8; the two commands with their fields and ranges; path and section checks readers can make without the kernel (a path sketch's chain and branches, a section's regions); `CAD_FEATURE_IN_USE` through used sketches; the change records of section 5; face labels; the oracle's `upgrade_v8` |
| B — worker | `tools/studio_cad/` | Protocol 8; the sweep, helix sweep and loft steps with exact face history and the sources of section 5; the tangency, start and helix checks before the kernel; the refusals of section 6; areas and centroids of torus bands and frustums in closed form where the kernel's integration is the slow path. Also, as an investigation only: what a newer SolidCraft release changes for the kernel's known loft and shell failures (T-156, T-202) and for the stage 5a cases U7 and W3 (no pin change in this version) |
| C — mesh, solve and server | `cad_mesh.py`, `cad_heat.py`, `cad_replay.py`, `model3d_api.py`, the cone path of `sample.rs` and `lattice.rs` | Protocol 8 in Python; the in-memory upgrade carried to version 9; points per row on cones (and tori if section 7 so decides); the time estimate before meshing; the K3 and frustum measurements of section 7 |
| D — Studio | the version 8 files of track D | Sweep (profile, path sketch or helix) and loft (sections in order) editing in the feature tree, previewed by replaying the candidate document; choosing a path sketch (a new selection kind); the drags of section 5; the new refusals and `CAD_MESH_LIMIT` `time` in English and Korean |

Tracks A and C land together, as in version 8. The acceptance cases, their independent expected values
and track E's derivation of section 7 are registered apart from all four tracks, before the
implementation. Tests and pages whose version 8 expectations this page changes (mesh keys of models with
faces on cones) are updated by the track that lands the change, in a commit of its own that names the
reason.

## 11. Review answers

The tracks answer the **(review)** questions above before this page lands; their answers are recorded
here, and the rules they settle move into the sections named.

## 12. Implementation notes

Added by the tracks as they land, in the order A, B, C, D.
