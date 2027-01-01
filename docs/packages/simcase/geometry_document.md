# Geometry document: stage 0 contract

**English** | [한국어](../../locales/ko/pages/packages/simcase/geometry_document.md)

[Documentation home](../../README.md)

Status: **Accepted on 2026-11-03.** The
[stage 1 reader](geometry_reader.md) reads version 1 geometry blocks in
[format 0.3](document_format.md) documents, where each component declares its
`length_unit` (amended 2026-11-10, see [Units](#units)); the
[stage 2 engine](geometry_engine.md) builds the region complex, selectors and
provenance of 2D and axisymmetric components and meshes version 1 documents
(2026-11-04); the runners do not read the complex itself yet. The stage 4 amendment
(2026-11-08) defines the design velocity and the topology probe, which
[`simcase.geometry_velocity`](geometry_engine.md#design-velocity-stage-4)
implements. The stage 5 amendment (2026-11-27) fixes the 3D compile conditions,
the hand-off to meshloom and the mesher route of a `3d` component (see the
[stage 5 compile conditions](#stage-5-compile-conditions-amended-2026-11-27));
the 3D route through meshloom is experimental.
[`simcase.geometry_engine3d`](geometry_engine3d.md) takes boxes, slab layers and extrudes of
rect, trapezoid and polygon profiles through that route (slices 1 and 2), and cylinders and
spheres in meshloom's builder shapes (slice 3), and general cylinders and spheres among them
(slice 5).
Repository facts were checked against `main` at `015a6d8`, and those of the stage 5
amendment against `b4177fa`.

How the page is organised:
- Sections marked **frozen** are fixed since the page was accepted. The SHA-256 of
  the accepted page is recorded, and frozen sections now change only through a
  dated amendment listed in [Changes to this page](#changes-to-this-page).
- Keywords marked **reserved** are defined by a later stage. Until then, every
  reader refuses them by name.
- JSON contract (decided 2026-11-03): the envelope stays `"openphysics": "0.2"`,
  and only the `geometry` block carries `"version": 1`. A block without `version`
  is the 0.2 form and keeps working unchanged; no document is migrated. Studio
  projects and sipi JSON keep their own formats for now. **Superseded on
  2026-11-10** by the units and naming batch: the envelope is `"openphysics":
  "0.3"`, a format 0.2 document is refused by name (`E-FORMAT`), and a block
  without `version` is one of the flat forms of
  [format 0.3](document_format.md#geometry-three-forms-one-length_unit-each).

## Purpose and scope

All OpenPhysics physics should refer to one geometry document. Today geometry
is written in several separate ways:
- simcase shapes (`packages/simcase/src/simcase/geometry.py:107-142`)
- a meshine `Domain` built by hand (`packages/meshine/src/meshine/geometry.py:118-208`)
- `meshine.extrude` (`packages/meshine/src/meshine/extrude.py:33-60`)
- gmshio `.geo` text (`packages/gmshio/src/gmshio/geo.py:42-126`)
- sipi cross-sections, conductor-section meshes and power planes
  (`packages/sipi/src/sipi/crosssection.py:175-206`,
  `packages/sipi/src/sipi/conductor_mesh.py:59-164`,
  `packages/sipi/src/sipi/plane.py:181-218`)
- cavity boxes (`packages/simcase/src/simcase/cavity.py:124-209`)
- galerkin structured generators (`packages/galerkin/src/galerkin/mesh.py:81-260`,
  `packages/galerkin/src/galerkin/mesh3d.py:124-161`)
- Studio workspace files (`packages/simcase/src/simcase/studio/static/workspace-project.mjs:21-70`)

This page defines the one geometry block that all of them compile to.

**Frozen since acceptance:**
- the top-level structure;
- units and the fixed 1 pm internal grid;
- length and ratio parameters;
- the 2D, 2.5D and box features;
- the later-wins rule and the optional `imprint` finalize;
- the region complex and its provenance names;
- mesh tags and selectors;
- how physics, materials, mesh controls and studies refer to geometry;
- the mapping of current representations.

**Defined, but with no consumer before a later stage:** `path` and `segment`
in FEM (stage 2); `cylinder` and `sphere`, which meshloom takes from slice 3 of
stage 5 (amended 2026-11-27).

**Reserved:**
- component and feature keywords: `periodic`, `ellipse`, `rotation`, `axis` values
  other than `"z"`, `offset`, `surface`, layer `below`/`above`;
- parameter kinds `angle` and `count`;
- selector keys `inside`, `kind`, `all`, `except` and `covered_by`;
- 3D `imprint`;
- the mesh fields `node_feature` and `node_param`;
- any persisted form of the region complex.

**Not decided here:**
- the stage 2 exact 2D engine, or any code;
- mesh deformation and adjoints, which belong to galerkin;
- 3D arrangements beyond the stage 5 combinations (amended 2026-11-27);
- periodic boundaries in meshers or galerkin;
- the Wavebit adapter (see the [stage 3 preview](#stage-3-preview-wavebit-not-frozen));
- ECAD and STEP import, curved B-rep and NURBS;
- the Studio editor.

## Where the evaluator lives

The evaluator reads a geometry block, resolves the booleans and builds the region
complex. It lives in simcase and uses pure Python with exact integer and rational
arithmetic. No compiled code is added outside meshloom.

The evaluator must work without shapely. Shapely wheels carry GEOS
(LGPL-2.1), and sipi's browser calculator would ship it to the browser; the
stage 2 exact 2D engine replaces shapely in any case. The evaluator module itself
imports only the standard library and NumPy.

scipy is not restricted. sipi, galerkin and meshine already depend on it
(`packages/sipi/pyproject.toml:26`), and it is BSD-3-Clause. The runner chain
imports shapely (`packages/simcase/src/simcase/geometry.py:18-20`), so `import
simcase` loads that chain only when a public name such as `simcase.Document` is
first used. Importing `simcase.geometry_document` loads neither scipy nor
shapely.

## Top-level structure (frozen)

```json
"units": {"length": "m"},
"geometry": {
  "version": 1,
  "parameters": {"<param>": {"value": <number|expression>, "kind": "length" | "ratio", "range": [lo, hi]}},
  "components": {
    "<component>": {
      "dimension": "2d" | "axisymmetric" | "3d",
      "domain": {...},
      "background": {"material": <name|null>, "mesh_size": <length>},
      "features": [{"id": "...", "name": "...", "type": "...", ...}, ...],
      "finalize": "later_wins" | "imprint",
      "selections": {"<selection>": <selector>},
      "boundary_tags": [{"tag": "<mesh tag>", "select": <selector>}, ...]
    }
  }
}
```

The other envelope keys keep their meaning: `units`, `materials`, `physics`,
`mesh` and `study` (`packages/simcase/src/simcase/schema.py:51-69`). A `geometry`
block without `version` is the 0.2 form, and an adapter reads it (see the
[mapping](#mapping-of-current-representations-frozen)).

Amended 2026-11-10 (format 0.3): there is no `units` key. Each component
declares `length_unit`, and a `2d` component its `depth` (a length, or `null`
for per metre of depth); a length parameter carries its unit and an element size
is a quantity string ([document format 0.3](document_format.md)).

### Version

`version` is an integer. It belongs to the geometry block and does not replace
the envelope's `openphysics` string. The envelope stays `"0.2"` and moves only
when a change breaks compatibility. It moved to `"0.3"` with the units and
naming batch (2026-11-10).

### Units

**Superseded on 2026-11-10** by the units and naming batch. Each component
declares its own `length_unit` (one of `pm nm Angstrom um mm cm m in mil`), in
which its bare shape numbers are read, and a `2d` component declares its
`depth`; an undeclared unit is refused at the component's path
(`E-KEY-MISSING`). There is no document-wide `units` block, no `{"in_m": x}`
unit and no default unit. Geometry parameters of kind `length` carry their unit
(`"0.5 um"`), and element sizes are quantity strings. See
[document format 0.3](document_format.md#geometry-three-forms-one-length_unit-each).

As accepted, this section read: geometry numbers are in the document's
`units.length`, which a document with a version 1 block must declare; new
documents written by Studio and the API declare `"m"`; the `{"in_m": x}` escape
hatch stays and tagged `[value, "unit"]` pairs are refused.

**One body, one mesh (added 2026-12-23).** A body has the same 3D mesh and the same answer, bit for bit, whether it is written in
mm, um, nm, cm or m: 3 mm and 3000 um are the same number of picometres before meshing. The same numbers under another
unit are another body, a thousand times smaller, say, and its mesh can differ, because a coarse mesh is sensitive to the
last digit of its coordinates. That is the error of the mesh, not of the unit: two heated layers under elements of 0.8 mm (3 × 2 × 2 mm)
changed their largest displacement by 1.9 % when the body was made 1 ppm longer and by 1.5 % between five units; at 0.2 mm both were 0.2 %.
Refine the mesh before comparing such answers. Do not compare the largest stress of a body with a fixed face: where the
fixed face meets a free one the stress is singular, and it grew from 129 to 322 and 489 MPa at 0.8, 0.4 and 0.2 mm instead of converging.

**No angles.** Version 1 has no angle quantities.

### Internal grid: 1 pm (frozen)

Exact geometry works on integers of **1 pm** (10⁻¹² m). The document unit is
chosen separately. The grid is fixed and documents cannot change it.

1. **Reading.** A JSON number is read as the shortest decimal that round-trips
   the parsed double. The unit conversion reads numbers this way today
   (`packages/physmat/src/physmat/units.py:466-470`). So a literal with more than
   17 significant digits is read as its double.
2. **Evaluation.** Expressions are evaluated in exact rational arithmetic. Each bare number and each
   literal in an expression is first read with `physmat.units.exact_number`, the quantity reader's bound:
   one whose power of ten is beyond ±1000 is refused, `E-DOMAIN` *<path>: <raw> is far outside the pm
   grid*, before any arithmetic. So is a literal text with more than 4300 digits before or after its
   point, `E-DOMAIN` *<path>: a number with N digits after its point; at most 4,300 are read on each
   side*. A parameter's bare number is a ratio, not a length, so there the words are *<raw> is far
   outside the range of a double; no value can be stored.* A parameter's integer is read as it is; the
   resolver refuses one beyond a double. A refusal shows the request's text in double quotes (a number
   by its text, an oversized integer by its size). If the text is longer than 40 characters, it shows the
   first 40, then an ellipsis and the length: `"0.1111…" (320,002 characters)`.
3. **Scaling.** The result is multiplied by the exact ratio of the document
   length unit to 1 pm. Every length unit (`LENGTH_UNITS`,
   `packages/physmat/src/physmat/units.py:107`; `in` and `mil` are 25,400,000,000 and
   25,400,000 pm) is a whole number of pm, so an integer value in the document unit is
   an integer number of pm.
4. **Rounding, once.** A result that is not an integer is rounded half-to-even to
   the nearest pm, at reading time only. Each rounding is reported with its JSON
   path, the written value and the displacement. Nothing is rounded again later.

**Defining values** are a feature's own fields after expression evaluation, for
example:
- rect `x, y, w, h`; circle `cx, cy, r`; polygon `points`;
- trapezoid `cx, y, w, w_top, h`;
- box bounds; layer `z0` and thicknesses; domain bounds.

**Derived points are never quantized.** Derived points are points computed from
defining values:
- a rect's far corner `x + w`;
- a trapezoid's corners `cx ± w/2`;
- line and curve intersections;
- the point where a layer interface splits a sloped trapezoid side.

They are kept as exact rationals, or as exact constructions for curve
intersections (stage 2), and they record the provenance of the curves they come
from. Quantizing them would kink straight faces
(`packages/sipi/src/sipi/crosssection.py:294-326`).

**Range.** A coordinate must satisfy |k| < 2⁶³ pm, about 9.2 × 10⁶ m. A component
that exceeds this is refused, and the refusal names the extent.

**What the grid buys.** A touch stays a touch whatever unit the document declares.
Today an 8 × 8 grid of touching rectangles written in metres counts 4 crossings,
while its micrometre copy counts 0
(`packages/simcase/src/simcase/complexity.py:74-80`).

**What the grid does not fix.** The meshers' relative tolerances still apply
after the hand-off: `MERGE_EPS = 1e-9` and `SNAP_EPS = 3e-8` of the bounding-box
diagonal (`packages/meshine/src/meshine/geometry.py:33,57`). A 1 nm feature in a
10 cm domain (ratio 10⁻⁸) is below `SNAP_EPS`. Validation therefore refuses,
before the hand-off, any feature whose size relative to its component's
bounding-box diagonal is below the receiving mesher's tolerance, and names the
feature, its size and the ratio. Nothing disappears silently. Meshing such
multi-scale geometry correctly is a long-term item and is not scheduled in
stages 0–6.

**Hand-off to meshine.** meshine receives micrometre doubles. Each coordinate of
k pm becomes k/10⁶ µm, rounded once. Corners are computed exactly before that
single rounding, so a mesh can differ from today's 0.2 mesh at rounding level.

Example: `examples/simcase/pml_leaky_slab.json` (in µm) has a substrate with
`y = 0.47` and `h = 2.0`. Today its top edge is the floating-point sum 0.47 + 2.0
= 2.4699999999999998 (`packages/simcase/src/simcase/geometry.py:43-44`;
`packages/simcase/src/simcase/runner.py:130-135`). Under this contract it is 2.47.

Bitwise identity with today's meshes is not an acceptance criterion. Analytic,
independent-reference and stored-value checks must still pass at their current
thresholds.

**Hand-off to meshloom: rule H1 (amended 2026-11-27).**
- Coordinates go to meshloom in metres. Each defining value of k pm becomes
  `float(Fraction(k, 10**12))`, rounded once. Points of an axis-aligned plane
  therefore share one double, and the plane stays exact.
- Points on curved surfaces come from meshloom's builder.
- The output guarantees must hold on the doubles galerkin receives: exact
  `orient3d > 0` for every tetrahedron and the rest of the output contract table
  (`docs/packages/meshine/validation3d.md:45`).
- Dropped: the earlier proposal sent integer pm counts as doubles together with a
  separate scale. A later ×1e-12 would round every node again, and 1e-12 is not a
  power of two.

### Parameters (frozen)

`parameters` maps a name to `{"value": <number | expression>, "kind": ..., "range": [lo, hi]}`.

- The entire parameter **name** must match `[A-Za-z_][A-Za-z0-9_]*`.
- **Kinds.** `kind` is `length` (the default, in the document length unit) or
  `ratio` (dimensionless). The kinds `angle` and `count` are reserved.
- **Expressions** may use decimal literals, parameter names, `+ - * /`, unary
  minus and parentheses. Nothing else is allowed: no `min`, `max`, `sqrt` or
  trigonometry. Expressions are evaluated in exact rational arithmetic.
- **Kind rules:**
  - `+` and `-` need operands of the same kind;
  - length × ratio is a length;
  - length ÷ length is a ratio;
  - length × length is refused;
  - dividing by a length is refused unless the dividend is a length;
  - a decimal literal has no kind of its own: in `+` and `-` it takes the other
    operand's kind, and in `×` and `÷` it is a ratio. So `-w/2` and `t + 100` are
    lengths when `w` and `t` are.
- **Errors.** A cycle or a division by zero is an error that names the parameter.
- **Nesting.** One expression holds at most 64 levels open at once, an open parenthesis or a
  prefix sign being a level: `((…))` 65 deep or 65 signs in a row is `E-DOMAIN` *<path>: the
  expression nests more than 64 levels of parentheses and signs*. Its length is not bounded, and
  neither is a chain of parameters that name one another: a parameter is read before the one
  that names it, in whatever order the keys are written. A parameter that names many others is
  evaluated once more after they are read, not once per name.
- **Exact arithmetic.** Values are exact fractions. A result of `+ - × ÷` whose numerator or
  denominator needs more than 32,768 bits (about 9,860 digits) is `E-DOMAIN` *<path>: a value
  inside "<expression>" needs more than 32,768 bits in its numerator or denominator; the reader
  computes exactly and stops there*. A ratio squared again and again (`s1 = s0 * s0`, …) meets it
  within a few steps (from `1.0001`, at the twelfth), and a literal never does: the widest one the
  reader takes needs under 31,890 bits, so `<literal> + 0` computes. The operations of one
  geometry may together take at most 2^25 operand bits (numerator and denominator of both
  operands, summed); more is `E-DOMAIN` *the geometry's expressions need more exact arithmetic than
  this reader does for one document*. Small numbers cost their few bits, so a sum of 200,000 ones
  is read. The repository's documents use at most 703. What this refuses that read before: an
  expression whose value passes through more than 32,768 bits, even if it comes back down
  (`1e1000` ten times, then divided ten times), and arithmetic on a Python `Decimal` of more than
  4,300 digits (JSON text never gives one: its literals are bounded first).
- **Range.** The optional `range` bounds the parameter. Sweeps and derivatives use
  it, and so does a consumer that needs a static bounding box.

Any numeric geometry field may be an expression. That includes domain bounds,
feature fields and layer thicknesses. An element size is not: `element_size` (of a
feature, a background, `mesh` or a `mesh.controls` entry) is a length with its unit,
such as `"0.5 um"`, read by the quantity reader, so `"2 * t_ox"` there is
`E-UNIT-UNKNOWN`. Physics fields are not geometry, and this page does not give them
expressions.

### Components (frozen)

A component is one geometric model with one dimension.

- **`2d`**: x–y coordinates. `domain` is `{xmin, xmax, ymin, ymax}`, and it is the
  clip box, as today (`packages/simcase/src/simcase/geometry.py:110-111`).
- **`axisymmetric`**: the same 2D features read as (r, z).
  - `xmin ≥ 0` is required, and features that reach r < 0 are refused.
  - The domain side at r = 0 is named `axis` only when `xmin == 0`. Otherwise it
    is `left`.
  - `main` at `015a6d8` has no axisymmetric runner. Branch
    `codex/axisymmetric-thermal-lens` at `2c58b05` was not checked. When it lands,
    its tag names are aligned with this rule.
- **`3d`**: `domain` is `{xmin, xmax, ymin, ymax, zmin, zmax}`, as in the cavity
  (`packages/simcase/src/simcase/cavity.py:144-157`).

**`background`** is the region that fills the rest of the domain. It is named
`background`, and that name stays reserved
(`packages/simcase/src/simcase/geometry.py:133-136`;
`packages/simcase/src/simcase/schema.py:283-284`). Its `material` has three
forms:
- a material name;
- `null`: the rest of the domain is void. It is not meshed, and its border is
  a boundary of the mesh. The selector word `"exterior"` does not take that border: it is the
  outside of the domain only ([selector rules](#selector-rules-frozen)).
- **no `material` key**: the background is a homogeneous body whose properties
  the physics supplies. This form is allowed only in a component without
  features, and only for physics kinds that take homogeneous properties. Those are
  today's rectangle documents, where for example `thermal.steady2d` requires
  `materials == {}` (`packages/simcase/src/simcase/thermal.py:93-94`).

**Naming the component.** A physics entry names its component with
`"component": "<name>"`. The key may be left out when exactly one component is
not used as a footprint.

`periodic` is reserved.

### Features (frozen)

`features` is an ordered list, and the order is semantic: later features win (see
the [boolean rule](#boolean-rule-frozen)). Each feature has these fields:

**`name`** is the region name, a non-empty string, unique among the component's
features.
- It has today's role. Material tables, physics keys and result keys use it
  (`packages/simcase/src/simcase/thermal_regions.py:189-199,405-414`).
- Any string allowed today stays valid, except `background`.
- Writing MSH refuses names that would not come back unchanged through Gmsh and
  gmshio: empty names, names with a quote, NUL, a line break or a lone surrogate,
  and names over 128 bytes in UTF-8
  (`packages/meshine/src/meshine/mesh3d.py:377-426`). That is a limit of the
  writer, not a document rule.

**Features use `name`.** Every feature needs a `name`; `id` is an optional second identifier and defaults to the
name. A feature written with `id` and no `name` is refused: write `"name"`. (Where this page says "without `id`", as
for an extrude's inline `profile`, that shape is not a feature and takes neither key.)

**`id`** is the identifier used in provenance names and selectors.
- The entire id matches `[A-Za-z_][A-Za-z0-9_-]{0,63}` and is unique within the component.
- It defaults to `name` when `name` matches that grammar and is not reserved.
  Otherwise it is required.
- Reserved ids, matched case-insensitively (Studio already compares names that
  way, `packages/simcase/src/simcase/studio/static/workspace-shapes.mjs:58`):
  `background`, `domain`, `exterior`, `outer`, `void`, `axis`, `left`, `right`,
  `bottom`, `top`, `x0`–`z1` and `xmin`–`zmax`.

**`region`** (optional, defaults to `name`) puts several features into one
region. meshine and gmshio already merge pieces with the same name
(`packages/meshine/src/meshine/refine.py:691-696`;
`packages/gmshio/src/gmshio/geo.py:113-115`). Two cases are refused:
- a merge of features whose materials differ;
- a `region` value equal to the `name` of a feature outside that region.

**`material`** is a material name, or `null` for void.

**`mesh_size`** is optional and keeps its current meaning.

**Sub-names.** Every name that becomes a provenance part follows the part grammar
`[A-Za-z0-9_-]+`. That covers layer names, polygon `edges`, path segment names
and footprint parts.

### Finalize (frozen)

`finalize` chooses how evaluation treats boundaries that a later feature covers.

| Mode | Regions and materials | Covered boundaries |
|---|---|---|
| `later_wins` (default) | as today | removed |
| `imprint` (2D) | as today: the material still comes from the latest covering feature | kept as internal curves that carry provenance |

`imprint` is the optional mode that preserves interfaces. It is not a union: it
never merges regions and never changes a material.

**Realization.** `imprint` needs the region complex, so it arrives with the stage 2
engine. The stage 1 reader parses the keyword, and its compiler to the 0.2 builder
refuses it by name, since that builder removes covered boundaries. The engine will split a region into
pieces that share its region name. meshine merges such pieces and keeps the shared
segment as a constraint, but it does not report it as an interface
(`packages/meshine/src/meshine/refine.py:690-707`), so the engine lists these
curves in the new `provenance_edges` field (see [Mesh tags](#mesh-tags-frozen)).

3D `imprint` is reserved.

## Feature vocabulary (frozen unless marked)

Each feature type fixes its fields and its **parts**. A part is a named piece of
the feature's boundary, and provenance names are built from parts.

### 2D and axisymmetric

| `type` | Fields | Parts | Consumers |
|---|---|---|---|
| `rect` | `x, y, w, h` (lower-left corner and size; `w, h > 0`) | `left, right, bottom, top` | all 2D |
| `circle` | `cx, cy, r` | `boundary` | all 2D |
| `polygon` | `points` (≥ 3, implicitly closed, simple); optional `edges` (one part name per edge) | `e1..eN` (the edge from point i to point i+1), or the `edges` names | all 2D |
| `trapezoid` | `cx` (centre), `y` (bottom), `w` (bottom width), `h > 0`; optional `w_top` (default `w`) | `bottom, top, left, right` | sipi adapter; FEM 2D |
| `segment` | `points` (an open polyline); no `material` | `line` | sipi adapter now; FEM from stage 2 |
| `path` | `start: [x, y]`, `segments: [{"line": [x, y]} \| {"arc": {"center": [cx, cy], "to": [x, y], "ccw": bool}}]`, closed back to `start`; optional `name` per segment | `s1..sN`, or the segment names | none before stage 2 |

Rules:
- **`rect` and `trapezoid` stay distinct kinds from `polygon`.** No adapter turns
  them into polygons.
- **`segment` has no area.** It is a codimension-1 curve imprinted into the
  region that contains it, as sipi's zero-thickness strips are
  (`packages/sipi/src/sipi/crosssection.py:314-320,348-352`). A later area feature
  removes the part of it that it covers. meshine `Domain` takes only region loops
  (`packages/meshine/src/meshine/geometry.py:118-121`), so FEM accepts `segment`
  from stage 2.
- **Arcs in a `path`.** The radius is the distance from the current point to
  `center`. The end point is where the circle meets the ray from `center` through
  `to`. That end point is a derived point, equal to `to` when `to` lies on the
  circle. An arc of zero length, or one whose `to` equals `center`, is refused.

### 2.5D (inside a `3d` component)

| `type` | Fields | Parts |
|---|---|---|
| `extrude` | `profile` (one inline 2D shape, with neither `name` nor `id`), `zmin, zmax`; `axis: "z"` | `bottom, top`; the sides take the profile's part names (`pad.left`, `via.boundary`), except that a `rect` or `trapezoid` profile's `bottom` and `top` become `y0` and `y1` (`pad.y0`; amended 2026-11-27), and a `polygon` profile takes no edge named `bottom` or `top` (2026-11-29) |
| `layers` | `z0` (base); `layers: [{name, thickness, material \| footprint + map, region?}]` | see below |

**Profile parts in an `extrude` (amended 2026-11-27).** A `rect` or `trapezoid`
profile's parts `bottom` and `top` become `y0` and `y1`, so an extruded rect reads
like a box and its sides no longer share names with the caps `bottom` and `top`.
There is no 3D `extrude` consumer today, so no existing document changes.

**Polygon edges named like a cap (2026-11-29).** For the same reason, a `polygon`
edge may not be named `bottom` or `top` where the polygon is an extrude's profile:
it is refused at parse (`E-VALUE-FORM`, at the edge), for example "extrude 'p':
profile edge 2 is named 'top', which is this extrude's cap name; choose another
name". An edge named `z0` or `z1` names its own side (`p.z0`). A footprint polygon,
like a 2D polygon, keeps any edge name: its sides are named one level deeper than
the layer's caps (`stack.sub.pad.top` beside the cap `stack.sub.top`), so no name is
shared. An edge name is the user's own label: it is not checked
against directions, so an edge named `x0` on a side facing y is `p.x0`.

Rules for `layers`:
- **Slab layer.** A layer with `material` and no `footprint` is a slab across the
  domain's x–y extent.
- **Footprint layer.** A layer with `footprint` names a 2D component. That
  component's domain x–y extent must equal this component's.
- **`map`.** `map` sends each footprint region name to a material name, to `null`
  (void), or to `{"material": ..., "region": ...}`. Without `map`, the footprint
  regions keep their own materials. This is the table `meshine.extrude` takes,
  with callables written out as entries
  (`packages/meshine/src/meshine/extrude.py:13-18,36-41`).
- **Region name of a layer cell.** It is the explicit `region` if one is given,
  otherwise the material name. That is `meshine.extrude`'s rule. Two footprint
  regions mapped to the same material therefore merge, as today. Give them a
  `region` to keep them apart.
- **z levels** are cumulative exact sums of the thicknesses. They are affine in
  the thicknesses, as in the extruder.
- **Provenance names:**
  - layer cells: `<id>.<layer>`;
  - horizontal faces: `<id>.<layer>.bottom` and `<id>.<layer>.top`;
  - side faces: `<id>.<layer>.<footprint feature id>.<part>`, or
    `<id>.<layer>.domain.<side>` on the footprint's domain sides.
- `below` and `above` (half-space media) are reserved.

### 3D

| `type` | Fields | Parts | Consumers |
|---|---|---|---|
| `box` | `xmin, xmax, ymin, ymax, zmin, zmax` (the cavity form) | `x0, x1, y0, y1, z0, z1` | `em.cavity3d`; meshloom from stage 5 |
| `cylinder` | `cx, cy, r, zmin, zmax`; `axis: "z"` | `side, bottom, top` | meshloom from slice 3 of stage 5; none before |
| `sphere` | `cx, cy, cz, r` | `surface` | meshloom from slice 3 of stage 5; none before |

`docs/packages/meshine/validation3d.md:76-95` lists the pre-registered 3D cases,
which use boxes, cylinders and spheres.

**Inputs that stay meshloom API inputs.** Raw piecewise-linear complexes, fuzz
inputs and imported surfaces with arbitrary doubles (cases C7, C10, C13 and C14 in
`docs/packages/meshine/validation3d.md:76-95`) are not geometry documents.
Rounding them to a grid would defeat what those cases test.

### Stage 5 compile conditions (amended 2026-11-27)

These rules replace the proposal that stood here ("Proposed compile conditions for
stage 5", not frozen). Every test is exact, on the pm integers, before any rounding.

**Arrangement.**
- Every `box`, `extrude`, `cylinder` and slab layer is a vertical prism. A slab layer
  is a `layers` entry with a material and no footprint: a box over the domain's x–y
  extent between its exact z levels.
- The component is cut at every distinct z level. In each slab, the active prisms
  form a 2D later-wins arrangement, resolved by the stage 2 exact 2D engine and
  clipped to the domain. Feature order is list order.
- Horizontal faces exist where the cells above and below differ in region, or where
  one side is exterior. Their provenance set holds every prism part that lies in
  that plane and contains the face, whether or not that prism owns an adjacent cell.
- Vertical faces are a 2D curve × slab, carrying the curve's provenance. Pieces in
  adjacent slabs merge when the curve, both side regions and the provenance set are
  equal and no horizontal face meets the curve between them.
- `finalize: "imprint"` stays refused in 3D.

**Allowed and refused.**
- `box` and `extrude` with `box` and `extrude`: any overlap, touch or nesting; the
  later feature wins.
- A cylinder must stay a whole circle in every slab it spans. A circle cut by a line
  or by another circle is refused, and so is a tangent circle. A cap lies inside one
  face, or on none.
- Two cylinders: disjoint, strictly nested, or equal disks stacked cap to cap.
- A sphere lies strictly inside one cell. Its bounding box must meet no face, which
  is conservative.
- Two spheres: strictly disjoint or strictly nested.
- A sphere that contains a prism: refused.
- Footprint `layers` beside other features (the slice 5b rule): a footprint layer is a
  later-wins stack of vertical prisms over the layer's exact z range, at the `layers`
  feature's place in list order: one prism over the domain's x–y extent for the footprint's
  background, then one per footprint feature in the footprint's own order, each with the
  layer's `map` entry (or the footprint's own material; null is void). Later-wins over the
  stack is the footprint's own 2D later-wins arrangement, so the slab is the extruder's
  region × layer table; provenance follows the footprint names above. The footprint takes
  rect, trapezoid and polygon features with `finalize: "later_wins"`; a curved feature
  (circle, path), a segment and `finalize: "imprint"` are refused by name. Alone, footprint
  layers keep the extrude route.
- A `mesh.controls` `circle_segments` entry on a 3D surface: refused.
- Two distinct defining values of one axis that round to the same metre double
  (rule H1): refused, naming both.

Anything else is refused by name; a gmshio route is not planned.

**`E-3D-COMBINATION`** means that a component is valid but outside the stage 5
combinations. It is distinct from `E-CONTRACT`, `E-VALUE-FORM` and `E-DOMAIN`, which
keep their meaning. Its path is the later feature's `features[i]`. The message stems
are fixed:

| Case | Message stem |
|---|---|
| a cylinder crossing a side | `cylinder {a!r} crosses the side {b}.{part} between z = {z0} and {z1} {unit}; a cylinder must lie inside or outside every side it spans` |
| a cylinder tangent to a side | `cylinder {a!r} touches {b}.{part} at one line; move it inside or away` |
| a cap partly on a face | `cap {a}.{bottom\|top} lies partly on {b}.{part}; a cap lies inside one face or on none` |
| two cylinders crossing | `cylinders {a!r} and {b!r} cross between z = {z0} and {z1} {unit}; they must be disjoint, nested or stacked cap to cap` |
| a sphere meeting a face | `sphere {a!r} touches or crosses {b}.{part}; a sphere lies strictly inside one region` |
| two spheres meeting | `spheres {a!r} and {b!r} touch or cross; they must be disjoint or strictly nested` |
| a sphere containing a prism | `sphere {a!r} contains {b!r}; stage 5 takes spheres inside one region only` |
| a footprint feature other than rect, trapezoid or polygon beside other features | `layers {a!r}: footprint {fp!r} has {type} {f!r}; beside other features a footprint layer takes rect, trapezoid and polygon features only` |
| a footprint segment beside other features | `layers {a!r}: footprint {fp!r} has segment {f!r}; beside other features a footprint layer takes no segments yet` |
| a footprint with `finalize: "imprint"` beside other features | `layers {a!r}: footprint {fp!r} uses finalize "imprint"; beside other features a footprint layer takes "later_wins" only` |
| `circle_segments` on a 3D surface | `mesh.controls: circle_segments on {sel!r} is not taken for 3d surfaces yet; use size` |
| two values rounding together | `{a}.{part} and {b}.{part} round to the same coordinate {x} m ({axis} = {u} {unit} and {w} {unit})`; a vertex of sloped edges is named by its edges, `{e1}/{e2} at {e3}` (the edge of constant other coordinate after "at", when there is one) |

**Mesher route.** A `3d` component that holds only one `layers` feature keeps the
`meshine.extrude` route, unchanged. Every other `3d` component goes to meshloom.
On both routes the body is the domain's: the layers are clipped to `zmin` and `zmax`, and height
that they leave is the background's region `background`, or empty when the background is void. (Until
2026-12-23 the extrude route took the layers alone and ignored the domain's height and the background.)
On the extrude route `I-LAYER-CLIPPED` names each layer that the domain cuts or leaves out, and a layer
whose region is `background` is refused where the background fills the rest: the two would be one region.
Existing `em.cavity3d` documents keep their current route and results. The 3D route
through meshloom is **experimental**. meshloom's version 1 is accepted as graded on main `42233693`; its later changes are
not graded ([acceptance record](../meshloom/acceptance.md)).

## Boolean rule (frozen)

The default is today's rule, "later wins"
(`packages/simcase/src/simcase/geometry.py:107-142`):
- **Clipping.** Every feature is clipped to the domain.
- **Regions.** The region of feature i is clip(i) minus the union of clip(j) for
  every later feature j > i.
- **Background.** `background` is the domain minus all features.
- **No merging by material.** Features are never merged because they share a
  material. Two touching features with the same material stay two regions with an
  interface between them. Only `region` merges features.
- **Covered features.** A feature that later features cover completely yields no
  region. What a selection that names it does is set by the
  [selector rules](#selector-rules-frozen).
- **Disjoint pieces.** One region may consist of several disjoint faces, as with a
  MultiPolygon today (`packages/simcase/src/simcase/geometry.py:213-216`).
- **Slivers.** Today's relative rule stays: a piece whose exact area is below
  `AREA_EPS = 1e-12` × the domain area is a sliver
  (`packages/simcase/src/simcase/geometry.py:27-38`). The response depends on the
  physics, as today: a note for EM and a refusal for region heat
  (`packages/simcase/src/simcase/thermal_regions.py:139-157`).
- **3D.** The same rule applies, limited to the stage 5 combinations. The cavity
  keeps its structured-grid centroid rule
  (`packages/galerkin/src/galerkin/material_cavity.py:342-346`) and its
  grid-plane check (`packages/simcase/src/simcase/cavity.py:130-141`). Both are
  mesh and physics checks, not geometry.

When regions overlap, meshine on its own gives the area to the **earlier** region
(`packages/meshine/src/meshine/refine.py:430-436`). Evaluation therefore resolves
booleans before the hand-off and never passes overlapping features to `Domain`.

## Output: the region complex (frozen)

Evaluating a component produces an in-memory region complex. Version 1 has no
persisted format for it. Diagnostic dumps are not a contract.

**Cells** are faces in 2D and volumes in 3D. Each cell has a region name, a
material and the provenance of its feature.

**Curves (2D) and surfaces (3D)** each carry:
- `kind`: `line`, `arc` or `circle` in 2D; `plane`, `cylinder` or `sphere` in 3D;
- exact parameters: end points, centre, radius, axis;
- a **provenance set**: every feature part, domain sides included, whose source
  curve or surface contains the entity. This holds whether or not that feature
  owns an adjacent cell. Example: a via's bottom cap lying on the stack's bottom
  plane carries both `via3.bottom` and `stack.sub.bottom`.
- the cell on each side, or `exterior`.

**Vertices** are grid points or derived constructions.

Provenance grammar:

```text
provenance := id "." part ( "." part )*
id         := a feature id, "domain" or "background"
part       := [A-Za-z0-9_-]+
```

Examples: `via3.side`, `core.top`, `stack.sub.bottom`,
`stack.top.die.left`, `domain.bottom`.

The 2D domain sides are `domain.left`, `domain.right`, `domain.bottom` and
`domain.top`, with `domain.axis` in axisymmetric components. The 3D domain faces
are `domain.x0` to `domain.z1`.

### Mesh tags (frozen)

The shared mesh type does not change: `nodes`, cells, `regions`, `region_names`,
`boundary_edges` / `boundary_faces`, `boundary_nodes` and optional `interfaces`
(`packages/galerkin/src/galerkin/interop.py:55-111`;
`docs/packages/meshine/validation3d.md:38-54`). Every exterior edge or face
carries exactly one tag.

**Default tags** are exactly what each consumer emits today. No existing tag
changes.

| Consumer | Default exterior tags |
|---|---|
| 2D through meshine | `left, right, bottom, top` from `box_sides`; `outer` for any other edge (`packages/meshine/src/meshine/geometry.py:303-372`) |
| axisymmetric | the same, with `axis` replacing `left` when `xmin == 0` |
| 2.5D through `meshine.extrude` | `z0`, `z1`, the footprint's own side tags, and `void` (`packages/meshine/src/meshine/extrude.py:33-60`) |
| `em.cavity3d` | `x0`–`z1`, with `xmin`–`zmax` as aliases (`packages/simcase/src/simcase/cavity.py:46`) |
| 3D through meshloom (stage 5; added 2026-11-27) | `x0`–`z1` on the domain faces; `void` for every other exterior face, as on the extrude route |

**`boundary_tags`** is an optional ordered list of `{"tag": ..., "select": <boundary selector>}`.
- An exterior entity takes the tag of the first entry whose selection contains it.
  If no entry contains it, it keeps its default tag.
- A tag may not equal a region name, because gmshio refuses one name used in two
  dimensions (`packages/gmshio/src/gmshio/mesh.py:101-102`).
- A tag is written as a physical name of a .msh file, so it follows the rule of meshine
  `write_msh` and gmshio's `.geo` names (amended 2026-12-05): a non-empty string without a
  double quote, NUL, a line break (any character `str.splitlines` breaks at) or a lone
  surrogate, of at most 128 bytes in UTF-8. Gmsh 4.15.2 drops an empty name, ends one at NUL,
  keeps only its first 128 bytes, and a line break splits the `$PhysicalNames` line. Spaces at
  either end, tabs, backslashes, other control characters and non-ASCII text are kept. The
  reader refuses a tag that breaks the rule with `E-VALUE-FORM` at
  `geometry.components.<name>.boundary_tags[<i>].tag`, naming the character and its index
  (or the byte count) and the tag's `repr`. Until then only a quote and `\n` were refused,
  and every other such tag was lost or changed in a written .msh. Feature, region and
  material names keep their rule: the .msh writer refuses them, not the document.

`boundary_tags` reproduces the tags that code reads today:
- the constant `outer` in sipi (`packages/sipi/src/sipi/conductor_mesh.py:157,163`;
  `packages/sipi/src/sipi/crosssection.py:380`) and in galerkin
  (`packages/galerkin/src/galerkin/solver.py:33`);
- the terminal, `outline` and `cutout` tags of a power plane
  (`packages/sipi/src/sipi/plane.py:220-285`);
- `inner` and `outer` of the annulus (`packages/galerkin/src/galerkin/mesh.py:118-148`).

**New optional fields (additive).** `provenance_edges` (2D) and
`provenance_faces` (3D) map each provenance name to the `(E, 2)` / `(F, 3)` mesh
entities that carry it:
- An entity with several provenance names appears under each of them.
- Internal curves kept by `imprint` also appear there.
- Selections resolve against these fields, so a selection can cover part of a
  side tag. Example: a terminal on part of `left`.
- galerkin does not read these fields yet. It also ignores `interfaces`, and in 3D
  it keeps only boundary node sets
  (`packages/galerkin/src/galerkin/interop.py:100-111`). Consumers of the new
  fields wait for that work.

**Unchanged.** Interfaces keep the sorted region-pair key
(`packages/meshine/src/meshine/refine.py:704-707`;
`packages/meshine/src/meshine/mesh3d.py:43-55`).

**Exact circles.** A circle or arc keeps one curve identity: every region that
touches it receives the same `meshine.Circle` object. This replaces two
heuristics, the 5 % area match of holes and the `round(·, 12)` key
(`packages/simcase/src/simcase/geometry.py:187,223-227`). meshine still has only
full circles (`packages/meshine/src/meshine/geometry.py:60-81`), so arcs in the
mesh wait for stage 2.

### Face names of a layers body in 3D

A `layers` body meshed on the 3D extrude route has six default face tags. Four come from its 2D profile, the domain's
x–y rectangle, and two from the stack's ends:

| Tag | Face | Outward normal |
|---|---|---|
| `left` | x = xmin | −x |
| `right` | x = xmax | +x |
| `bottom` | y = ymin | −y |
| `top` | y = ymax | +y |
| `z0` | z = zmin, the stack's base | −z |
| `z1` | z = zmax, the stack's top | +z |

So in 3D `bottom` and `top` are vertical sides, named as in the 2D profile they are extruded from, and the faces
below and above the stack are `z0` and `z1`. A body standing on a floor at z = zmin touches it with `z0`. The
provenance names of a layer's own horizontal faces, `<name>.<layer>.bottom` and `<name>.<layer>.top`, are a
different thing: they name the faces between and at the ends of the layers.

## Selector rules (frozen)

A selector is `{"region": <expr>}` or `{"boundary": <expr>}`, with an optional
`"optional": true`. An expression is either a string or an object with exactly
one key.

**String resolution** depends on the entity type. A region string never resolves
to a boundary, and a boundary string never resolves to a region.

For `region` strings, in this order:
1. a named selection of region type;
2. a region name;
3. a feature id, which means the regions that feature owns.

When steps 2 and 3 match the same feature (the default `id` = `name`), that
counts as one match. A string that matches different entities is refused.

For `boundary` strings, in this order:
1. a named selection of boundary type;
2. a mesh tag: a default tag from the table above or a declared `boundary_tags`
   tag. It selects exactly the entities that carry that tag.
3. a provenance name (it contains a dot);
4. a feature id, which means every curve or surface whose provenance names that
   feature.

Because of this split, a region named `top`, which is valid in 0.2, does not
clash with the side `top`. Selection names follow the `id` grammar and its
reserved list. They may not equal a region name or a mesh tag.

**Object keys:**

| Key | Meaning |
|---|---|
| `{"feature": "via3"}` | the regions the feature owns; for `boundary`, every entity whose provenance names it |
| `{"provenance": "via3.side"}` | the entities that carry that provenance name |
| `{"material": "Cu"}` | the regions with that material; for `boundary`, their outer boundary |
| `{"between": [A, B]}` | boundary only: entities with a cell of A on one side and a cell of B, or `"exterior"`, on the other. `"exterior"` is the outside of the domain: faces of A on void are not taken, and are reported (`W-SELECTION-VOID`). To take them too, name the void in a second `between`, or write `{"of": A}` where A touches no other region |
| `{"of": A}` | boundary only: the boundary of the region set A |
| `{"any": [...]}` | the union of the listed selectors; `any` takes a list, and a string, an object or a number under it is refused (`E-VALUE-FORM`) |

The keys `inside`, `kind`, `all`, `except` and `covered_by` are reserved.

**Empty results:**
- **Named selections.** A selection in `selections` or `boundary_tags` that
  resolves to nothing is an error at evaluation, and the error names the
  selection. `"optional": true` turns this off. In a sweep the error belongs to
  the sweep point where it happens. A side whose edges or faces earlier
  `boundary_tags` entries took still counts as matched in a later entry, since
  the first entry keeps them.
- **Members of `any`.** Each member must match something too, wherever the `any`
  stands (also under another `any`, `of` or `between`). A member that matches
  nothing, such as a misspelled `nonsense.left`, is refused
  (`E-SELECTION-UNKNOWN`) with its place, as in
  `selections.held.boundary.any[1]`. `"optional": true` on the selection or the
  boundary tag allows such members as well: use it where a feature may be absent
  or covered, as at some points of a sweep or an optimization. Each selection,
  boundary tag or member that matched nothing in this way is named by the info
  `I-SELECTION-EMPTY`: look there for a misspelled name. A member that names another
  selection follows that selection's own flag, so one member can be made
  optional by giving it a name. `mesh.controls` has no flag of its own; list a
  named optional selection there.
- **Physics keys** that name a region keep today's behaviour for each kind:
  - validation accepts a shape that later shapes cover completely
    (`packages/simcase/src/simcase/thermal_regions.py:139-146,189-199`);
  - at run time, region heat refuses a heat source on a region that did not
    survive (`packages/simcase/src/simcase/thermal_regions.py:330-336`);
  - EM accepts covered shapes.

**No raw ids.** Selectors never contain node, edge, face, cell or kernel ids. The
polygon edge parts `e1..eN` refer to the author's point order, not to engine
entities.

**Stability.** `feature`, `provenance`, `material`, `between`, `of` and `any`, and
names that resolve to them, keep their meaning under any parameter change that
keeps the topology.

## How the rest of the document refers to geometry (frozen)

**Physics.** Existing keys keep their shape:
- A key that names a side is a boundary string, so `boundary: {left: pec}` still
  validates (`packages/simcase/src/simcase/schema.py:316-318`).
- A key that names a region is a region string, so
  `heat_source_density: {heater: ...}` (format 0.2: `heat_source_w_m3`) still validates
  (`packages/simcase/src/simcase/thermal_regions.py:189-199`).
- Other boundary names, such as `heater_top`, are allowed by this contract but
  accepted by no runner yet. Today region heat refuses any tag that is not a side
  (`packages/simcase/src/simcase/thermal_regions.py:285-288`), and EM requires
  exactly the four sides.

**Materials** are assigned per feature through `material`, then resolved through
`materials` and physmat, as today.

**Mesh.** These stay as they are:
- `mesh.size`, `min_angle` and `grading`
  (`packages/simcase/src/simcase/schema.py:351-355`);
- feature `mesh_size`;
- `mesh.subdivisions`, which stays a mesh setting.

A new optional list, `mesh.controls`, holds entries of these forms:
- `{"select": <name>, "size": h}`: a uniform size on the selection;
- `{"select": <name>, "circle_segments": n}`: the circle vertex count. Today it is
  `n = max(16, int(2πr/(size/2)))`
  (`packages/simcase/src/simcase/geometry.py:198`), and `n = 32` for sipi planes
  (`packages/sipi/src/sipi/plane.py:42`).
- `{"select": <name>, "z_divisions": n}`: layer divisions;
- `{"select": <name>, "near": h0, "far": h1, "distance": d}`: a size that grows
  linearly with distance from the selection, the gmshio Threshold field
  (`packages/gmshio/src/gmshio/geo.py:254-258`).

**Studies.** A sweep may name `geometry.parameters.<p>.value` through
`simcase.sweep_point`, which reads one document per point ([sweep points](sweep_point.md)).
A study sweep (`study.type` `"sweep"`) is run on one mesh, so it names a physics value
only: `geometry.parameters.<p>.value` there is `E-CONTRACT` at `study.parameter`
(`study_values` in `packages/simcase/src/simcase/resolve.py`) until runners remesh at each point.

## Parameters, sweeps and derivatives (frozen)

- **Sweeps.** Each sweep point evaluates the geometry again from the parameters.
  The topology may change between points, and any change is reported.
- **Design velocity.** For each length parameter p, evaluation supplies
  V = ∂x/∂p for defining values, derived points and curve parameters. V is taken
  from the exact, unrounded expressions. Moving mesh nodes and adjoints belong to
  galerkin.
- **Topology changes.** A topology change at p refuses the derivative and names
  the features involved. The engine never differentiates silently across a
  topology change. The exact probe (step size and degeneracy test) is defined by
  the stage 4 amendment.

**Stage 4 amendment (2026-11-08).** It defines the last sentence above and the
interface of the design velocity:

- **Parameter.** p is one independent length parameter: `kind: "length"`, and a
  `value` that is a number or an expression without parameter names. Parameters
  derived from p follow it through their expressions.
- **What is supplied.** For one component of dimension `2d` or `axisymmetric`,
  `simcase.geometry_velocity.design_velocity` supplies V = ∂x/∂p:
  - of every length field, by JSON path (a forward-mode derivative of the exact
    expression);
  - of every vertex of the region complex, defining or derived, solved exactly
    from the curves and defining points through it;
  - of every curve: the end velocities of a line; the centre velocity and dr/dp
    of an arc or circle.

  V is dimensionless, so it does not depend on the unit. It is exact. It is taken
  at the rounded geometry, from the unrounded expressions.
- **Mesh nodes.** A mesh node on a curve receives V:
  - on a line: the end velocities interpolated linearly;
  - on an arc: the centre velocity plus dr/dp along the normal, with the
    tangential part of the ends interpolated in angle.

  The node also receives the curve and the vertex it lies on (node provenance).
  Interior nodes, remeshing, element inversion and adjoints belong to galerkin.
- **Topology probe.** The derivative is refused, naming the features, unless
  both tests pass:
  - (a) at every vertex, the constraints of its curves and defining points have
    one common solution that fixes both components;
  - (b) the exact evaluations at p ± δ have the combinatorial signature of p.
    δ = 2⁻²⁰ pm / 2^⌈log₂ max |V|⌉ of parameter change. Each length field takes
    its base pm count plus the exact change of its expression, on a grid fine
    enough that nothing is rounded a second time. The signature covers cells,
    curves with provenance, sides and end-vertex incidence, and selections.

  A topology event closer than δ is also refused, which is conservative. The
  parameter's `range` does not limit the probe.
- **Refused by name:**
  - ratio and derived parameters;
  - `3d` components;
  - `path` arcs whose start, centre or end moves;
  - tangent contacts, even when the motion keeps the tangency.

## Consumers

Every consumer refuses what it cannot take, and the refusal names the feature or
keyword.

| Consumer | Takes | Refuses |
|---|---|---|
| FEM 2D (meshine) | `2d` components (and `axisymmetric` once a runner exists); `rect`, `circle`, `polygon`, `trapezoid` | `path` and `segment` until stage 2; reserved keywords |
| [stage 2 engine](geometry_engine.md) (`simcase.geometry_engine`) | `2d` and `axisymmetric` components with every 2D feature, both finalize modes, void and merged regions; its hand-off gives meshine the complex as loops; the runners read such a document through `doc.regions()`, and `mesh.controls` `circle_segments`, `size` and the distance grading reach its hand-off (2026-11-06/07) | `3d`; a `path` whose boundary meets itself; an arc whose `to` is not on its circle (the end point must be a grid point); at the hand-off, a `segment` curve inside one cell; axisymmetric outside region heat (the waveguide runner and Studio refuse it; steady and transient region heat take it with full-revolution rates, 2026-11-07/08), void in the waveguide runner (region heat takes it as an insulated-unless-named hole, 2026-11-08); axisymmetric and interface potentials in [region electric conduction](electric_joule.md#material-regions-electric-steady-conduction), which takes the same regions and boundary names otherwise (2026-11-08), and in [region steady Joule heating](electric_joule.md#material-regions-steady-joule-heating) (2026-11-09); region geometry in `joule.temperature2d` documents |
| [design velocity](geometry_engine.md#design-velocity-stage-4) (`simcase.geometry_velocity`, stage 4) | one independent length parameter of a `2d` or `axisymmetric` component; static `path` arcs; the meshine mesh of the complex's last hand-off for node velocities | ratio and derived parameters; `3d`; moving `path` arcs; tangent contacts; any topology change at p (both tests of the probe) |
| [region mechanics](mechanics2d.md#material-regions-and-named-boundaries) (`mechanics.elasticity2d`, `mechanics.thermoelastic2d`) | `2d` components through the stage 2 engine, with E, ν, α and k from `materials` and the boundary names of region heat for displacement, traction and pressure (2026-11-08) | `axisymmetric`; a void background; interface selections for displacement, traction and pressure (galerkin fixes exterior nodes only) |
| FEM 2.5D (`meshine.extrude`) | `layers`, and `extrude` along z | sloped or curved sidewalls: the extruder makes vertical prisms only (`packages/meshine/src/meshine/extrude.py:4-19`) |
| `em.cavity3d` | `box` with the grid-plane rule | other 3D features |
| FEM 3D (meshloom, stage 5; experimental) | every `3d` component but a lone `layers` feature (the extrude route) and `em.cavity3d` documents: the [stage 5 combinations](#stage-5-compile-conditions-amended-2026-11-27); [`simcase.geometry_engine3d`](geometry_engine3d.md) takes boxes, slab layers and rect, trapezoid and polygon extrudes (slices 1 and 2), cylinders and spheres in meshloom's builder shapes (slice 3), and general cylinders and spheres among them (slice 5) | everything else, refused by name (`E-3D-COMBINATION`); a gmshio route is not planned |
| sipi | `2d` components through its adapter, which keeps sipi's overlap refusals (`packages/sipi/src/sipi/crosssection.py:216-239`) | — |
| Wavebit RCWA and FDTD | defined by the stage 3 amendment | — |

## Examples

### A 2D thermo-optic cross-section with parameters and selections

```json
{
  "openphysics": "0.2",
  "name": "Heated SOI strip",
  "units": {"length": "nm", "temperature": "K"},
  "geometry": {
    "version": 1,
    "parameters": {"w": {"value": 500}, "t": {"value": 220}, "gap": {"value": 1000, "range": [500, 2000]}},
    "components": {
      "xs": {
        "dimension": "2d",
        "domain": {"xmin": -3000, "xmax": 3000, "ymin": -2000, "ymax": 3000},
        "background": {"material": "SiO2"},
        "features": [
          {"name": "core", "type": "rect", "x": "-w/2", "y": 0, "w": "w", "h": "t", "material": "Si", "mesh_size": 20},
          {"name": "heater", "type": "rect", "x": -1000, "y": "t + gap", "w": 2000, "h": 100, "material": "heater_metal"}
        ],
        "finalize": "later_wins",
        "selections": {
          "heater_top": {"boundary": "heater.top"},
          "core_wall": {"boundary": {"between": ["core", "background"]}}
        }
      }
    }
  }
}
```

The `physics`, `materials` and `mesh` blocks are left out and work as today.
`prescribed_temperature: {"bottom": "300 K"}` resolves `bottom` as a mesh tag, and
`heat_source_density: {"heater": "1e15 W/m^3"}` resolves `heater` as a region (format 0.3 names). A sweep point
with `w = 501` gives `x = -250.5` nm, which is −250500 pm and lies on the grid.

### A sipi microstrip with a tapered trace

The box is 4 mm wide, h = 0.2 mm, the copper is 35 µm thick, and the document
unit is `m`:

```json
"features": [
  {"name": "substrate", "type": "rect", "x": -0.002, "y": 0, "w": 0.004, "h": 0.0002, "material": "substrate"},
  {"name": "air", "type": "rect", "x": -0.002, "y": 0.0002, "w": 0.004, "h": 0.002035, "material": "air"},
  {"name": "signal", "type": "trapezoid", "cx": 0, "y": 0.0002, "w": 0.0003, "w_top": 0.00028, "h": 0.000035, "material": "conductor"}
],
"boundary_tags": [{"tag": "outer", "select": {"boundary": {"between": [{"any": ["substrate", "air"]}, "exterior"]}}}]
```

How it maps from sipi:
- **Materials.** The layers' `eps_r` and `tan_delta` become `materials` entries
  named `substrate` and `air`.
- **Physics** names the conductors:
  `"conductors": {"signals": ["signal"], "reference": {"boundary": "bottom"}}`.
- **Order.** The layers come first, bottom-up, and the traces come after them.
  That reproduces sipi's rule that a conductor cuts the dielectric
  (`packages/sipi/src/sipi/crosssection.py:294-326,354-368`).
- **Two meshing roles.** The electrostatic consumer meshes only regions that are
  not conductors, so conductors are holes, as today. The conductor-section
  consumer meshes them as metal
  (`packages/sipi/src/sipi/conductor_mesh.py:59-164`).

### A 2.5D package stack with a via

```json
"components": {
  "plan": {"dimension": "2d", "domain": {"xmin": 0, "xmax": 10000, "ymin": 0, "ymax": 10000},
           "background": {"material": "mold"},
           "features": [
             {"name": "die", "type": "rect", "x": 3000, "y": 3000, "w": 4000, "h": 4000, "material": "Si"},
             {"name": "via3", "type": "circle", "cx": 1500, "cy": 1500, "r": 150, "material": "Cu"}]},
  "pkg": {"dimension": "3d", "domain": {"xmin": 0, "xmax": 10000, "ymin": 0, "ymax": 10000, "zmin": 0, "zmax": 2500},
          "background": {"material": null},
          "features": [
            {"name": "stack", "type": "layers", "z0": 0, "layers": [
              {"name": "sub", "thickness": 1000, "footprint": "plan", "map": {"die": "FR4", "via3": "Cu", "background": "FR4"}},
              {"name": "top", "thickness": 1500, "footprint": "plan", "map": {"die": "Si", "via3": "mold", "background": "mold"}}]}
          ],
          "selections": {"via_wall": {"boundary": "stack.sub.via3.boundary"}, "sink": {"boundary": "stack.sub.bottom"}}}
}
```

The layer cells are named `FR4`, `Cu`, `Si` and `mold`, following the extrude
rule. `meshine.extrude` can take this stack today. The default tags are `z0`,
`z1`, the footprint's sides and `void`.

## Mapping of current representations (frozen)

Terms used in the table:
- **LOSS**: information this contract cannot hold.
- **Rename**: a name changes and the change is reported.
- **Rounding**: a value moves onto the 1 pm grid once, with a report.
- **Behaviour**: a validation change that loses no geometry.

| Current representation | Source | Expressed as | Loss and changes |
|---|---|---|---|
| simcase 0.2 `geometry.domain/background/shapes` (`rect`, `circle`, `polygon`, `name`, `material`, `mesh_size`) | `packages/simcase/src/simcase/schema.py:278-292`; `packages/simcase/src/simcase/geometry.py:41-49` | One `2d` component with `finalize: later_wins`. Shapes become features, and `name` stays the region name. `id` = `name` when it fits the grammar and is not reserved, otherwise `s<i>` (list position). Physics keys and result keys are unchanged. | No LOSS. Rounding: values off the 1 pm grid are rounded; none in `examples/simcase` (see the appendix). Behaviour: (1) one validator replaces the weaker EM validator (`packages/simcase/src/simcase/schema.py:278-292`) and the region-heat one (`packages/simcase/src/simcase/thermal_regions.py:44-75`), so EM documents with self-intersecting polygons or non-finite numbers are refused; (2) corners are exact and then rounded once, so meshes differ from today at rounding level |
| Isolated exact circle; hole heuristic | `packages/simcase/src/simcase/geometry.py:71-104,216-229` | `circle` kind in the complex, with one shared curve identity | None. The heuristic is removed. |
| Occluded circle (128-gon) | `packages/simcase/src/simcase/geometry.py:46` | `circle`; after booleans, the arcs come with stage 2 | None in the document. Until stage 2 the mesh still uses the polygon. |
| MultiPolygon region; sliver rules | `packages/simcase/src/simcase/geometry.py:27-38,213-216` | One region with several faces; the same `AREA_EPS` rule | None |
| Rectangle documents (thermal, electric, Joule, uniform transient) | `packages/simcase/src/simcase/thermal.py:80-99`; `packages/simcase/src/simcase/steady_boundary_contract.py:59-71`; `packages/simcase/src/simcase/electric_joule.py:27-37` | A `2d` component with a domain, no features and a background without a `material` key. `mesh.subdivisions` stays in `mesh`. | None. A 0.2 document keeps today's dispatch by key presence (`packages/simcase/src/simcase/thermal_regions.py:30-36`); in version 1 the background without a `material` key marks the homogeneous body. |
| `em.cavity3d` boxes and wall keys | `packages/simcase/src/simcase/cavity.py:46,124-209` | A `3d` component with `box` features and later-wins. Default tags are `x0`–`z1`, with the `xmin`–`zmax` aliases. The grid-plane and centroid rules stay mesh checks. | Rename: a box named `background` (legal today, `packages/simcase/src/simcase/cavity.py:121-124`) is renamed. Gain: box names now reach the region complex (today only bounds and material reach the solver, `packages/simcase/src/simcase/cavity.py:400-406`). |
| PML thickness, bend, grading centre | `packages/simcase/src/simcase/pml_contract.py:18-41`; `packages/simcase/src/simcase/schema.py:351-355` | Unchanged physics and mesh fields | None |
| Region complexity guard; Studio limits | `packages/simcase/src/simcase/complexity.py:46-93`; `packages/simcase/src/simcase/studio/thermal_regions_api.py:47-60` | Unchanged, counted on features | None |
| Classic Studio | `packages/simcase/src/simcase/studio/static/index.html:750` | Edits the document, as now | None |
| Studio workspace project and session v1–v5; capability endpoints | `packages/simcase/src/simcase/studio/static/workspace-project.mjs:21-70`; `packages/simcase/src/simcase/studio/static/workspace-notebook.mjs:9-23`; `packages/simcase/src/simcase/studio/server.py:80-135` | Application formats that compile to geometry v1, with no geometry semantics of their own. Shapes become features: `name` is the display name, and `id` is generated when the name has spaces. The window becomes `domain`. The heat plate becomes a rectangle document. | LOSS for drafts only: shapes with no material (`''`). Rounding: Studio keeps values to 10⁻⁶ nm (`packages/simcase/src/simcase/studio/static/workspace-shapes.mjs:15-16`), and moves skip that tidy step (`packages/simcase/src/simcase/studio/static/workspace-shape-editor.mjs:9-16`). Anything below 1 pm is rounded. These formats stay for now; whether they retire is decided separately, after looking at real user files. |
| Studio optical solver document (`s1..sN`, rects written as polygons) | `packages/simcase/src/simcase/studio/static/workspace-shapes.mjs:91-98` | A 0.2 document, as in row 1 | That document is already lossy compared with the project. The contract is fed from the project, not from it. |
| sipi `CrossSection`: layers, traces (rect, trapezoid, zero thickness), box side flags, ground flag | `packages/sipi/src/sipi/crosssection.py:42-206` | A `2d` component: full-width layer `rect`s bottom-up, then the traces in trace order as `rect`, `trapezoid` or `segment`. `eps_r` and `tan_delta` become `materials` entries named after the layer. Physics gets `conductors` (ordered `signals`, plus a `reference` selection that holds the ground traces and grounded sides). The side flags become physics on side tags. `outer` comes from `boundary_tags`. | No LOSS of geometry. Rename: a layer and a trace with the same name (allowed today, because the lists are checked separately, `packages/sipi/src/sipi/crosssection.py:195-200`) would merge as regions, so one of them is renamed. Rounding: template arithmetic such as `(w+gap)/2` (`packages/sipi/src/sipi/templates.py:65`) gives values like 0.00015000000000000001 m, about 10⁻⁸ pm off the grid. Behaviour: the rectangular path's exact float coincidences (`packages/sipi/src/sipi/crosssection.py:319,348-353`) can change, which the identity test `tests/sipi/test_manufacturing_sections.py:19` would see (open question). Overlap and touch refusals (`packages/sipi/src/sipi/crosssection.py:216-239`) stay in the adapter, so later-wins never resolves a sipi overlap. Selections replace the tolerance-based conductor node pick (`packages/sipi/src/sipi/crosssection.py:389-410`). |
| sipi local dielectric regions and polygon conductors (`DielectricRegion`, `PolygonTrace`, cross-section v3) | `packages/sipi/src/sipi/polygons.py` | `polygon` features: the regions after the layers and before the traces, so a region cuts the layers it lies in and a conductor cuts both. Written by `sipi.geometry_v1.to_geometry_v1`. | None. Rounding: offset mask corners carry floating-point residues of at most 10⁻⁶ pm. |
| sipi JSON `sipi.cross-section/1,/2` and the line and volume wrappers | `packages/sipi/src/sipi/document.py:13-161`; `packages/sipi/src/sipi/line_model.py`; `packages/sipi/src/sipi/volume_line.py` | Application formats that compile to geometry v1. The schema version (/1 or /2) is a property of the sipi format. | None. Template parameters are not stored today. |
| sipi conductor-section mesh (`signal-<i>`, `reference`, `_bottom`/`_top`/`_side`, `ground_thickness`) | `packages/sipi/src/sipi/conductor_mesh.py:59-164` | Built by that consumer from the same geometry plus its mesh options | None. The synthetic names become a mesh detail of that consumer. |
| sipi `PowerPlane`: outline, holes, three kinds of terminal | `packages/sipi/src/sipi/plane.py:42-71,181-286` | The outline is a `polygon` or `circle` with region `copper`. Holes are later features with `material: null`. A whole-loop terminal is `{"boundary": {"feature": <id>}}`. An edge terminal is an `any` of named polygon `edges`. `boundary_tags` reproduces the terminal names, `outline` and `cutout`. Thickness goes to physics, and the circle `n` becomes `circle_segments`. | None. The adapter refuses overlapping holes and holes outside the outline; today they fail at `packages/sipi/src/sipi/plane.py:282-285`. |
| meshine `Domain` built directly (regions tile, same-name merge, `Circle`) | `packages/meshine/src/meshine/geometry.py:104-208` | Features, with `region` for merges. `domain` is the bounding box of all loops and `background` is `null`. `box_sides` gives the default tags, a constant name becomes one `boundary_tags` entry, and per-loop names become per-feature entries. | LOSS: arbitrary coordinate callbacks for `boundary_names`. |
| `meshine.shapes` rib and fiber | `packages/meshine/src/meshine/shapes.py:11-49` | Features; the fiber's `outer` comes from `boundary_tags` | None |
| `meshine.extrude` (region × layer → material or None, z levels, `z0`/`z1`/`void`) | `packages/meshine/src/meshine/extrude.py:33-60` | `layers` with `footprint` and `map`. Callables become tables, divisions become `z_divisions`, and custom `bottom`/`top`/`void` names are mesh options of the extrude consumer. | LOSS: a footprint given only as a ready-made `TriMesh` is not geometry and stays a mesh-level API. |
| gmshio `Geo` polygons; ready-made rib, fiber and box cavity | `packages/gmshio/src/gmshio/geo.py:42-126,227-302` | Features. `pec` is a `boundary_tags` entry covering every box face. The Threshold field becomes a distance-graded `mesh.controls` entry. | LOSS: `raw()` `.geo` text and Gmsh field syntax |
| galerkin structured generators: rectangle, annulus (`inner`/`outer`), disk and layered rectangle (`layer0..`), box (`x0`–`z1`) | `packages/galerkin/src/galerkin/mesh.py:81-260`; `packages/galerkin/src/galerkin/mesh3d.py:124-161` | Domain only; a circle with an inner void circle, tags from `boundary_tags`; nested circles or rects named `layer<i>`; a 3D domain. Structured meshing stays a mesh option. | None |
| meshloom point sets | `packages/meshloom/src/meshloom/_core.py:60-77` | Not geometry | — |
| meshloom builders (planned) and raw-double inputs | `packages/meshloom/src/meshloom/__init__.py:41-46`; `docs/packages/meshine/validation3d.md:76-95` | Builders become stage 5 features | Raw PLC, fuzz and imported-surface inputs stay meshloom API inputs, out of scope. |
| Wavebit RCWA and FDTD scenes | Wavebit API | Stage 3 amendment | Not part of this frozen mapping |

## Appendix: walk of current examples

The walk was made against `main` at `015a6d8`. It checks that every value which
would become a defining value lies on the 1 pm grid in its declared unit, and
that every name maps to an `id` without renaming.

**simcase documents.** The 20 built-in examples (`packages/simcase/src/simcase/examples.py`,
including the thermal and electric examples it registers) and the 25
`examples/simcase/*.json` files: 45 documents, 364 numbers inside their
`geometry` blocks.
- All 45 declare `units.length` (format 0.2; since 2026-11-10 each component
  declares its `length_unit`, see [Units](#units)).
- All 364 numbers are integer numbers of pm. No rounding is needed.
- No shape name needs a generated `id`.
- One rounding-level corner change is known: `pml_leaky_slab.json` (see the
  [internal grid](#internal-grid-1-pm-frozen)).

**sipi.** Every `CrossSection` and `PowerPlane` built while running `tests/sipi`
was recorded. sipi documents in `docs/packages/sipi` contain no cross-section
JSON, only dielectric documents.
- 778 cross-sections, 75 distinct, with 608 length values in metres. 20 values
  lie off the grid by at most 10⁻⁷ pm. They are floating-point residues of
  template arithmetic, such as a width of `0.0005499999999999999` m, and would be
  rounded once with a report.
- The lower-left `x` of a trace written as `rect` is its centre minus half its
  width. No recorded trace puts that value off the grid other than through the
  same residues. An odd number of pm in width would put it half a pm off.
- No section has a layer and a trace with the same name.
- 8 power planes with 68 values: all on the grid.

**Studio projects.** The repository holds no saved project files. The shapes in
the Studio tests (`tests/simcase/studio_workspace_*.cjs`) are integer nm or
0.5 nm, all on the grid. Names with spaces or markup, such as `Wedge <b>`, take a
generated `id`, as the [mapping](#mapping-of-current-representations-frozen) says.

**meshine, gmshio and galerkin examples.** `examples/meshine/extrude_chip.py`,
`examples/meshine/compare_with_gmsh.py`, `examples/gmshio/hadley_rib_mesh.py`
and the galerkin examples that call `rectangle_mesh`, `annulus_mesh`, `disk_mesh`,
`layered_rectangle_mesh` and `box_mesh` use short decimal values (for example
`rectangle(-5, -5, 5, 5)`, z levels `0, 1, 1.5, 2.5`, slab `0.3`, `0.5e-3`). All
lie on the grid.
- The `rest` region of `extrude_chip.py`, a rectangle with a hole, becomes a
  `rect` feature followed by the later `die_zone` feature. The per-layer material
  lists become `layers` entries with a `map`.
- The rib's tiled `core`, `box` and `clad` loops become features that do not
  overlap, so the boolean rule changes nothing.
- The Threshold field of the gmshio rib becomes one distance-graded
  `mesh.controls` entry on the `core` selection.

**Finding: inputs without a unit.** meshine `Domain`, gmshio `Geo` and the
galerkin generators take bare numbers. Their adapters therefore take the length
unit from the caller and refuse to run without one.

**Adapters.** `sipi.geometry_v1.to_geometry_v1` writes a `CrossSection` and
`meshine.geometry_v1.to_geometry_v1` writes a hand-built `Domain` (with a required
`length_unit`) as version 1 blocks; see the [stage 1 reader](geometry_reader.md).

## Stage 3 preview: Wavebit (not frozen)

This section is not normative. It lists what the stage 3 amendment has to add.
The Wavebit facts behind it were not checked against a Wavebit checkout at a named
commit. The amendment must cite the public Wavebit repository at a specific SHA.

A first lowering that needs none of the additions below exists:
[a layers component as a Wavebit RCWA stack](geometry_wavebit.md). It takes an axis-aligned
rectangular cell with features inside it and refuses the rest by name.

- **Periodic cell:** two lattice vectors, including oblique and hexagonal cells,
  stored exactly. That needs an `(a, b, angle)` form or `√` in expressions.
- **Periodic semantics:** features wrap instead of being clipped, and the lattice
  cell is the fundamental domain.
- **New features:** an `ellipse` kind; free `rotation` together with its angle
  unit; extrusion along x and y; a rotated 3D box.
- **Layers:** z-invariant layers with half-space media (`below` / `above`).
- **Lowering rules:** an extruded circle becomes a cylinder, not a prism.
- **Out of scope:** raster permittivity layers are material data, not geometry.

## Resolved questions (2026-11-02)

1. Features below the meshers' relative tolerances are refused at validation
   with their name, size and ratio. Supporting them is a long-term item.
2. sipi's rectangular-limit identity test stays as it is until the stage 1
   adapter exists. Replacing node identity by a comparison against analytical
   or stored references at the existing tolerances then needs a separate
   decision. Tolerances are not loosened.
3. The evaluator stays in simcase. It must work without shapely; scipy is not
   restricted (see [Where the evaluator lives](#where-the-evaluator-lives)).
4. sipi JSON and Studio projects keep their own formats and are read through
   the stage 1 adapters. Whether they retire is decided separately, after looking
   at real user files. New geometry features land in version 1 first.
5. Wavebit lowering (periodic cells, ellipses, rotation, angles, x/y extrusion)
   is deferred to a stage 3 amendment. The
   [stage 3 preview](#stage-3-preview-wavebit-not-frozen) stays non-normative.

## Open questions

1. Point selectors (a reference node, a probe) are not defined. Which stage adds
   them?

## Changes to this page

Frozen sections change only through dated amendments listed here. Other sections
(the stage 3 preview, the open questions and anything marked "not frozen") are
updated through ordinary pull requests as the stages are built, and the change is
listed here too.

- 2026-11-03: Stated the JSON decision where the page still called it open (the
  envelope stays `"0.2"`; 0.2 rectangle documents keep their dispatch); said that
  Studio and sipi formats stay until user files are reviewed; moved `imprint` to the
  stage 2 engine, the stage 1 compiler refusing it by name.
- 2026-11-03: Added the sipi v3 row (local dielectric regions and polygon
  conductors) to the mapping and named the sipi and meshine adapters.
- 2026-11-03: Accepted. Frozen sections are fixed from this version on.
- 2026-11-04: Status and the consumers table name the stage 2 engine, which
  meshes version 1 documents, and what it refuses (not frozen sections). Frozen text is unchanged: the engine's
  grid-point rule for arc end points is a consumer refusal the contract allows.
- 2026-11-08: Stage 4 amendment, approved by the founder on 2026-11-08: the
  design velocity (parameter, what is supplied, mesh nodes), the topology probe
  (first-order vertex test and exact probe at p ± δ) and what is refused, under
  "Parameters, sweeps and derivatives". The earlier frozen text is unchanged.
  Also: a consumers row and a status sentence (not frozen sections).
- 2026-11-08: The consumers table names region mechanics (not frozen sections).
- 2026-11-10: Units and naming batch (format 0.3): the Units section is
  superseded by each component's `length_unit` and `depth`, the top-level
  structure and the version section say so, and the JSON contract note says that
  the envelope is `"0.3"` and a format 0.2 document is refused by name. The
  accepted text of the Units section is summarised in place; the rest of the
  frozen text is unchanged. Also: the status sentence and the appendix (not
  frozen sections).
- 2026-11-27: Stage 5 amendment, approved by the founder on 2026-11-27 (A1–A5).
  A1: the proposed compile conditions for stage 5 are replaced by the stage 5
  compile conditions (arrangement; allowed and refused), the code `E-3D-COMBINATION`
  with its message stems and the mesher route; what stage 5 does not take is refused
  by name, and a gmshio route is not planned. A2: a default-tags row, 3D through
  meshloom (`x0`–`z1` on the domain faces, `void` elsewhere), additive only. A3: the
  hand-off to meshloom is rule H1 (metres, each pm value rounded once; the pm-count
  proposal is dropped, with the reason). A4: in an `extrude`, a `rect` or `trapezoid`
  profile's `bottom` and `top` become `y0` and `y1`; no existing document changes. A5:
  the consumers of `box`, `cylinder` and `sphere`, the "defined, but with no consumer"
  and "not decided here" lists, the status lines and the consumers table; stale
  citations fixed (`validation3d.md:44` is now `:45`; `cavity.py:104-145` is now
  `:124-209` for the cavity boxes and `:144-157` for the 3D domain). The rest of the
  frozen text is unchanged.
- 2026-11-27: The status lines and the consumers table name
  `simcase.geometry_engine3d`, which takes boxes and slab layers through meshloom
  (slice 1 of stage 5; not frozen sections).
- 2026-12-23: [Units](#units) says that one body has one 3D mesh in every length unit, and how far similar bodies of
  another size differ on a coarse mesh. An explanation; nothing frozen changes.
