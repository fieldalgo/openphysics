# The exact 2D geometry engine (stage 2)

**English** | [한국어](../../locales/ko/pages/packages/simcase/geometry_engine.md)

[Documentation home](../../README.md)

`simcase.geometry_engine` is stage 2 of the
[geometry document contract](geometry_document.md). It takes one `2d` or
`axisymmetric` component that the [stage 1 reader](geometry_reader.md) has
parsed and builds the contract's **region complex**: cells with a region name, a
material and the feature that owns them; curves of kind `line`, `arc` or
`circle` with exact parameters, the provenance names of every feature part whose
source curve contains them, and the cell on each side; and the resolved
selections and boundary tags. It replaces the shapely booleans of the flat-block
route for everything the complex describes, and shapely is now a test reference only.

The engine imports only the standard library. Nothing in it is approximate: the
defining values are integer picometres, intersections of lines are rational,
intersections with circles are quadratic numbers `a + b*sqrt(D)`, and every
decision (the order of points along a curve, the order of curves around a
vertex, the orientation of a boundary, whether a ray crosses a boundary) is
taken with integer arithmetic. So a touch stays a touch whatever unit the
document declares, and the same component written in nanometres and in metres
gives the same complex.

## Use

```python
from simcase.geometry_document import parse
from simcase.geometry_engine import evaluate

model = parse(document)                   # a document with a version 1 geometry block
rc = evaluate(model, "xs")                # the component name may be left out when there is one

rc.region_names()                         # surviving regions in feature order, then "background"
rc.cells                                  # Cell: index, region, material, feature, loops, area (pm^2)
rc.curves                                 # Curve: kind, vertices a and b, params, provenance, left, right, tag
rc.selections                             # name -> ("region" | "boundary", frozenset of cell or curve indices)
rc.area_of_region("core")                 # pm^2
rc.euler()                                # (V, E, F, C): V - E + F == 1 + C always holds

domain, namer, materials = rc.to_domain(size)   # the meshine hand-off, size in micrometres
```

`python -m simcase geometry model.json [-c component]` prints the same complex
of a version 1 document (cells, curves with provenance and tags, selections)
as a diagnostic; it reads the geometry block without the physics validation of
`Document.load`, so void, merged, `path` and multi-component documents are
shown too. It is not a persisted format. The experimental Studio
[geometry lab](geometry_lab.md) draws the same complex and re-evaluates it as
parameters change.

- A `Cell` is one face. A region that later features cut into pieces, or that
  `region` merges from several features, has several cells with the same
  `region`; `loops` lists its outer loop and its holes as `(curve index,
  forward)` pairs. A void cell (`material: null`) has `void == True`. A cell
  that `region` merged from several features lists them all in
  `feature_indices`, names the earliest in `feature`, and takes the smallest
  of their `mesh_size` values; `{"feature": id}` selects every cell the
  feature owns a piece of.
- A `Curve` is a maximal piece of one supporting line or circle between two
  vertices. An `arc` runs counter-clockwise from vertex `a` to `b` around
  `params["center"]` with `params["r2"]` the radius squared; a `circle` is a
  whole circle that nothing else touches, split at two vertices. `left` and
  `right` are cell indices, `None` for the exterior of the domain.
- `tag` is the mesh tag of a curve that borders the exterior or a void cell:
  `left`, `right`, `bottom`, `top` (`axis` for an axisymmetric component whose
  `xmin` is zero) on the domain sides, `outer` elsewhere, or what
  `boundary_tags` assigned, first matching entry first.
- `vertices` are `(x, y)` pairs of `simcase.geometry_engine.Q2` numbers in
  picometres. `float()` gives a double; `.approx(bits)` a rational within
  `2**-bits`.
- `area` is the exact chord polygon plus the circular segments in floating
  point, so it is accurate to the double rounding of the segment terms.

### What it decides

- **Later wins.** The owner of a face is the latest feature among those that
  contain it, found by walking from the unbounded face across the edges and
  toggling the features each edge bounds. No sample point is ever taken.
- **`later_wins`** removes an edge between two faces of one region, unless a
  `segment` feature that no later area feature covers lies on it.
  **`imprint`** keeps every edge inside the domain, so a covered boundary
  survives as a curve between two cells of one region.
- **`segment`** features are zero-area curves imprinted into the region that
  contains them. A later area feature removes the part it covers (the part
  that later features own on both sides, under `imprint` too; a segment on
  the boundary of such a feature stays). A segment that crosses a region
  splits it into two cells.
- **Provenance** is geometric: a curve carries the part name of every feature,
  and the domain side, whose source curve contains it, whether or not that
  feature owns a neighbouring cell.
- **Selections and `boundary_tags`** resolve as the contract's
  [selector rules](geometry_document.md#selector-rules-frozen) say. A named
  selection that selects nothing is refused unless it is `optional`. So is a
  `mesh.controls` selector that selects nothing (for example `"pin.boundary"` on a rect,
  whose parts are `.left`, `.right`, `.bottom` and `.top`): the region kinds and `em.modes2d`
  refuse it at validation with `E-SELECTION-UNKNOWN` at `mesh.controls[i].select`, unless it
  names an `optional` selection. Before, such a control was accepted and graded nothing
  (`em.modes2d` refused a name that is none of the selectors, or a size on a boundary, only
  when meshing, without a path).

### What it refuses

Every refusal names the feature.

- A `3d` component. The engine is 2D; stage 5 covers 3D.
- A `path` whose boundary crosses or touches itself, repeats a point, or whose
  boundary overlaps itself along a piece.
- An arc segment of a `path` whose `to` does not lie exactly on the arc's
  circle (`|to - center|^2 != r^2` in picometres). The contract allows the end
  point to be a derived point; this engine takes only arcs that start and end on
  the grid, so that every supporting line has rational coefficients and every
  circle an integer radius squared. Put a line segment between two arcs, or
  choose `to` on the circle.
- At the hand-off, a `segment` curve that lies inside one cell: meshine takes
  region loops only.

## The meshine hand-off

`to_domain(size, unit_pm=10**6)` builds a `meshine.Domain`:

- each coordinate is rounded **once**, from picometres to the mesher's unit
  (micrometres by default);
- an arc becomes a polyline whose vertices the two cells on its sides share,
  with the vertex count a whole circle would get from `max(16, int(2πr /
  (size / 2)))`, the flat-block rule. Where a smaller size h acts on the arc (the
  `element_size` of a cell beside it, a distance grading or `mesh.grading`), its steps are at most
  h / 2 there: meshine splits a step of an arc at its midpoint, not on the circle, so an
  arc refined below its first steps would stay a polygon whose corners make the
  stress or flux grow with every refinement. An arc that would need more than
  20000 steps is refused by name;
- a circle, whole or cut, that has only the 16 sides of this rule's lower bound is
  reported once as `I-CIRCLE-SIDES` at `mesh.element_size`, with the size below which it
  gets more (0.74 r). Halving `mesh.element_size` above that size leaves the circle as it is: the
  peak stress at a hole of r = 1 mm moves by 1 % from 2 mm to 1 mm elements while it is
  14 % too low. The field away from the circle is not affected much;
- a `circle` curve becomes one `meshine.Circle` object that the inside cell and
  the surrounding cell's hole share, so mesh nodes on it are projected onto the
  exact circle; its vertex count is raised above the flat-block rule when needed so
  that the sagitta of its chords stays below the distance to the nearest other
  curve (a chord may not cut across a feature inside the circle), and a circle
  that would need more than 20000 vertices is refused by name;
- cells of one region are added under that name as separate loops, and
  meshine merges them and keeps the shared segment as a constraint (that is
  how `imprint` pieces travel);
- void cells are not added, so their borders become exterior boundary tagged
  `outer` unless `boundary_tags` says otherwise;
- after the rounding, the polylines are checked: two vertices rounding to one
  point, a zero-length piece or two pieces crossing is refused by name rather
  than meshed.

The namer it returns maps a boundary segment's midpoint to the tag of the
nearest exterior polyline piece.

After `meshine.generate`, the mesh edges can be read back by curve:

```python
mesh = generate(domain, namer)
rc.curve_edges(mesh)                 # {curve index: (E, 2) node pairs on that curve}
rc.provenance_edges(mesh)            # {"core.top": (E, 2), "domain.left": ..., ...}
rc.selection_edges(mesh, "wall")     # the edges of a boundary selection
```

An edge belongs to a curve when both nodes lie on one piece of its polyline, or
on its circle, within `1e-9` of the mesh diagonal (meshine's merge tolerance)
and are consecutive there; a mesh that does not come from the complex's last
`to_domain` (a hand-off vertex without a node) is refused; nothing is read back from the mesher, so the
internal constraints of `imprint` pieces, which meshine keeps but does not
report as interfaces, are found too. This is the contract's `provenance_edges`
field. For a version 1 document, `build_mesh` and the region heat mesh builder
put it on the galerkin `Mesh` they return (`mesh.provenance_edges`, node pairs,
the same in every unit); a flat-block document's mesh carries `None`. Nothing in
galerkin reads the field yet.

A document with a version 1 geometry block is meshed through this route.
`Document.from_dict` keeps the parsed model (`doc.geometry_model`, integer
picometres, unit-free) and, for a 2D region component, **keeps the block
itself in `doc.data`**: the validators, summaries and result files read it
through the accessors `doc.domain`, `doc.background` and `doc.regions()` (one
entry per declared region, merged features as one entry with the smallest
`mesh_size`, `material` None for void), the micrometre frame the mesher receives
carries the model without re-reading the block, and `build_domain` evaluates the
complex once (`doc.complex()`) and hands it to meshine as above, with the
flat-block route's sliver rule (a piece under `1e-12` of the domain area is left out and noted in
`doc.notes`). The mesh-limit routes (`check_mesh_limits`, a run with
`max_input_vertices`) take the same engine route and count the same loop
vertices. So `imprint`, `segment`, void, merged regions and `path` documents
load and run. A homogeneous rectangle component and a box-only 3D component are
still compiled to the flat block their kinds read (`to_flat`), losslessly.

What the runners refuse, by name: the waveguide runner takes exterior edges on
the four domain sides only, so a `boundary_tags` entry that renames a side, a
void region or a sliver gap is refused before the solver; region heat takes a
void feature as a hole whose border is insulated unless named, and names its
`boundary_tags`, `outer` and exterior selections for boundary data ([named
boundaries](thermal_regions2d.md#named-boundaries)); a `segment` that
ends inside a cell is refused at load (meshine takes region loops only); an
axisymmetric component is taken by steady region heat only ([axisymmetric
documents](thermal_regions2d.md#axisymmetric-documents)); the waveguide and
transient runners and Studio refuse it by name (the waveguide runner at validation, whatever `xmin` is); region heat refuses a
feature that the domain cuts away or that is a sliver (a feature later
features cover is allowed, as a covered flat-block shape is). Arcs reach the mesher
with the flat-block circle vertex rule, `max(16, 2πr / (mesh.size / 2))` per circle
from the global mesh size, so a coarse `mesh.size` gives coarse arcs unless a
`mesh.controls` entry (below), `mesh.grading` or a region's own size asks for finer ones. A flat block is meshed by the
shapely route as before. The loops reach meshine in a different vertex order from the
shapely route, so a version 1 copy of a flat-block document gives a different refined
mesh and results that agree at discretization level, as the contract's internal
grid section says (region heat example: 595 against 597 nodes, maximum and mean
temperature within 6e-4 and 4e-4 of the temperature rise; waveguide examples:
effective indices within 2e-6 to 1.6e-4).

A piece of a region that is left out as a sliver is reported as `W-PIECE-DROPPED`, and a whole shape as `W-SHAPE-DROPPED`.

### `mesh.controls`

The contract's optional `mesh.controls` list is read for a version 1 document
with a 2D region component (a flat block has no selections and is refused with
it). Each entry is `{"select": <target>, <one control>}`; later entries win. The
keys are those of [format 0.3](document_format.md); lengths are quantity strings.

- `select` names a declared selection, or is a region selector (a region name,
  a feature id, `{"feature": ..}`, `{"material": ..}`) or, failing that, a
  boundary selector (a tag, a provenance name such as `core.boundary`,
  `{"of": ..}`, `{"between": ..}`). A name that is none of these is refused at
  load, with `E-SELECTION-UNKNOWN` at `mesh.controls[i].select` and the select as the
  document writes it: `mesh.controls[i].select: select "<name>": '<name>' is not a selection,
  a region or a feature id`.
- `circle_segment_count: n` (an integer, at least 8) sets the vertex count of
  every circle that the selected curves lie on, or that bounds a selected cell,
  in place of the flat-block rule. A cut circle's arcs take their share of `n`. A
  whole circle whose chords at `n` would cut across a neighbouring curve is
  raised to the count the clearance needs, and the raise is reported as
  `I-MESH-CONTROL-RAISED` at `mesh.controls` in the diagnostics of the document
  given to the runner (`build_mesh`, the region heat and transient region runs).
  An arc has the finer of this and the steps of the sizes that act on it.
- `element_size: "h"` (a positive length) sets the mesh size of the selected
  cells, over the feature's own `element_size`. A void has no triangles, so a size on it, or a
  void feature's own `element_size`, acts on its edge: the edge gets steps of at most h / 2, as from a
  region of that size beside it. A control on a void that no meshed region touches is
  refused by name. A size on a boundary selection
  is not implemented yet and is refused by name, as is the contract's
  `z_divisions`. A void feature's own `element_size` on a void that no meshed region
  touches is taken, has no effect and gives the warning `W-MESH-INPUT-UNUSED`.
- `near: "h0", far: "h1", refinement_distance: "d"` (three positive lengths,
  together) is the contract's distance grading: the mesh size is `h0` on the
  selection and grows linearly with the distance from it to `h1` at `d` and
  beyond. The distance is to a boundary selection's curves (polylines and true
  circles) and to a region selection's cells, zero inside them. Several
  gradings, and `mesh.grading`, combine by minimum; meshine also takes the minimum with the
  cells' own sizes. Both runners apply it (`runner.build_mesh`, the region heat
  mesh builder, the mesh-limit routes).

`rc.to_domain(size, controls=[...])` takes the same entries under the engine's
names (`size`, `near`, `far`, `distance`, `circle_segments`) with lengths in
picometres (`Document.controls_pm()`);
`rc.size_function(controls, unit_pm)` is the gradings' size function in mesher
units after a hand-off (`geometry.size_function(frame)` for a micrometre frame);
`rc.select(expr)` resolves a target to `("region", cells)` or
`("boundary", curves)`.

A run meshes the document's micrometre frame (`views.MicrometreFrame`, internal),
which `views.region_mesh` and `modes_document.kernel_document` build from the
document's exact values: a flat shape number is its picometre count in
micrometres, `float(Fraction(k, 10**6))`, and an element size or a control length
is `float(exact metres * 10**6)`; a version 1 block keeps its exact model, which
the engine reads in micrometres (it is unit-free, so nothing re-reads the block).
`geometry.build_domain` and `geometry.size_function` take a frame only. A frame,
like the region view it is made with (`thermal_regions.handoff_03`), is never
written: `to_dict()` refuses it. Results record the original document.

## Design velocity (stage 4)

`simcase.geometry_velocity` implements the [stage 4
amendment](geometry_document.md#parameters-sweeps-and-derivatives-frozen) of the
contract (2026-11-08). For one independent length parameter p, it gives
V = ∂x/∂p of a 2D or axisymmetric component. It imports only the standard
library, and NumPy for meshes. Nothing else changes: `parse`, `evaluate` and
`to_domain` give the same results whether or not a derivative is asked for.

```python
from simcase.geometry_velocity import design_velocity, TopologyChange

dv = design_velocity(document, "w")      # the document dict; component= when there are several
dv.defining["geometry.components.xs.features[0].w"]   # Fraction(1)
dv.vertices[v]                           # (Vx, Vy) as Q2, exact
dv.curves[i]                             # CurveMotion: va, vb (ends); vc, dr for an arc or circle
dv.area_derivative("core")               # d(area)/dp in pm
dv.perimeter_derivative("core")          # dimensionless
dv.complex                               # the RegionComplex at p, equal to evaluate()'s

domain, namer, _ = dv.complex.to_domain(size)
nv = dv.node_velocity(generate(domain, namer))
nv.values, nv.curve, nv.vertex           # (N, 2) V of nodes on curves; their curve and vertex, -1 otherwise
```

**What V is.** x and p are both exact picometres (each component reads its
numbers in its `length_unit`, and a length parameter carries its unit), so V is
dimensionless and does not depend on the unit. V is computed at the rounded geometry, from the unrounded
expressions:
- **Length fields.** The expressions are evaluated once more with p as a dual
  number.
- **Vertices.** V solves the exact linear constraints of every curve and
  defining point through the vertex, in its field: rational, or a + b√D on a
  circle.
- **Split points of a whole circle.** They move radially.
- **Points along a curve.** On a line, a point moves with the end velocities
  interpolated linearly. On an arc, it moves with vc + dr·n, plus the ends'
  tangential parts interpolated in angle. The normal part is fixed by the
  geometry; the tangential part is a convention.

**Node velocity.** `node_velocity(mesh)` reads the curves' mesh edges as
`provenance_edges` does: exterior boundaries, interfaces and internal
constraints. It returns:
- the V of each node on a curve;
- the curve and the vertex each node lies on;
- zero for interior nodes, which galerkin moves (`galerkin.shape.extend_velocity`).

**Refused.** `TopologyChange` is a `GeometryError`. Its `features` hold the ids
of the features involved (`domain` for a domain side), and the message names
them and the location. It is raised when:
- the constraints at a vertex disagree, for example a touch that opens, an
  overlap that starts or three concurrent curves that separate;
- the constraints fix one direction only (a tangent contact);
- the exact evaluations at p ± δ differ in combinatorial signature, with
  δ = 2⁻²⁰ pm / 2^⌈log₂ max |V|⌉ (`dv.delta_pm`).

`exact_complex(document, p, offset)` evaluates the geometry without rounding the change. Pass a
length such as `"1 nm"` or a number of picometres. A float keeps its exact binary
value. A Boolean or an unsupported type raises `E-VALUE-FORM` at `offset`.
Non-finite numbers, decimals outside the quantity reader's numerical range and
perturbations that overflow the geometry calculation raise `E-DOMAIN` there.

Also refused by name:
- unknown, ratio and derived parameters;
- `3d` components;
- `path` arcs whose start, centre or end moves (static arcs are taken).

**Checked** (`tests/simcase/test_geometry_design_velocity.py`, pre-registered
D1–D8, 2026-11-08):

| Check | Criterion | Result |
|---|---|---|
| Closed forms | rect dA/dw = h, dP/dw = 2; circle dA/dr = 2πr, dP/dr = 2π, within 1e-12; corner V exact | pass |
| Derived points | line–line V exact; line–circle dx/dr = ±r/√(r² − 1) within 1e-12 | pass |
| Exact finite differences | linear dependence exact; y = 8/a observed order ≥ 1.9, ≤ 1e-9 at the smallest step | order 2.000; 3.6e-12 at 2⁻¹⁶ µm |
| Rounded-document finite differences | area of a cut circle, h = 1 µm to 1 nm, best within 1e-6 | 4.3e-10 at 1 nm (2.2e-12 at 0.1 nm; the 1 pm rounding floor appears at 1 pm) |
| Topology | touching rects, a corner leaving a domain side, tangent circles, a segment through a corner, a moving closed-path start: refused with the features; a touch linked by an expression is not refused | pass |
| Unchanged outputs | `parse` and `evaluate` unchanged; the complex is equal before and after a derivative | pass |
| Node velocity | circle nodes V·n = dr/dp within 1e-12, tangential 0; vertex nodes equal the vertex V | pass |

### Shape derivative of a document

`simcase.shape_derivative.shape_problem(document, parameter)` takes a document and
the name of one of its length parameters, and returns everything a gradient
needs:

```python
import jax
from simcase.shape_derivative import shape_problem

jax.config.update("jax_enable_x64", True)
problem = shape_problem(document, "a")              # a Document or its dict
inner = problem.mesh.boundary["inner"]              # a selection of the document
value, slope = problem.derivative(lambda r: r.reaction_heat_rate_per_depth[inner].sum())
# slope = d value / d a, per metre of a; backend="torch" for PyTorch
```

The helper does four things:
- It meshes the document as `run` does: the same galerkin mesh in metres, the
  same nodes in the same order, the same solver inputs.
- It gives the curve nodes their design velocity with `node_velocity`, read from
  the complex that was meshed.
- It moves the interior nodes with galerkin's harmonic `extend_velocity`.
- Its `solve(t)` runs the document's galerkin solve with
  `motion=MeshMotion(design_velocity=W, t=t)`.

`problem.design_velocity` (W), `on_curve`, `arguments` (the solver's keyword
arguments) and `admissible_interval` are public. t is the change of the
parameter in metres, so every derivative is per metre of the parameter, whatever
unit the document writes it in. No element inverts for t inside
`admissible_interval`. galerkin never remeshes: for a larger step, change the
parameter in the document and call `shape_problem` again.

Covered, on the material regions of a version 1 `2d` component (`problem.physics`
names the kind, and `solve(t)` returns that solver's result):

| Physics | galerkin solve |
|---|---|
| `thermal.steady2d` | `thermal.solve_steady_heat` |
| `thermal.transient2d` | `transient_heat.solve_transient_heat` |
| `electric.steady2d` | `electric.solve_steady_electric` |
| `mechanics.elasticity2d` | `elasticity.solve_elasticity` |
| `mechanics.thermoelastic2d` | `thermal_mechanical.solve_steady_thermoelasticity`: the heat stage is solved again on the moving mesh, so the temperature moves with the geometry |
| `thermal.steady2d`, `thermal.transient2d` on an `axisymmetric` component | the same solvers with `coordinate_system="axisymmetric"`, as `run` solves them (2026-11-22). Nodes on the symmetry axis keep a zero radial velocity: the radial component is extended again with them held at 0. A design that moves a point of the axis off it is refused |
| `em.modes2d`, vector formulation | the runner's vector solve (`galerkin.kernels.solve_modes` on the mesh over the wavelength) and its choice of modes; `solve(t)` returns `{"effective_index": ...}` under exp(−iωt). A degenerate mode's derivative is NaN with a `DegenerateModeWarning`, as in galerkin. With a `pml` (2026-11-22), the modes are chosen from the numbers on the moved mesh, as `run` chooses them. The design velocity leaves the layer in place: it is zero on every node of an element whose factors are not 1, and its normal component is zero on the outer faces |

Refused by name (`DocumentError`):
- a flat geometry block;
- an `axisymmetric` component of another physics;
- another physics, such as Joule heating;
- for modes: the scalar formulation (simcase's own eigensolver has no moving-mesh
  path), a bend (its factor depends on every node), a design that moves a point
  inside the PML or across an outer face, a sweep and mode tracking;
- a `mechanics.thermoelastic2d` document with an inward heat flux, a convection or
  a traction: the workflow takes Dirichlet temperatures, a heat source and
  insulation, prescribed displacements and a body force only;
- a `gauge_pressure` of either mechanics kind: simcase applies it as a traction
  that follows the normals, and a motion takes constant tractions only;
- the parameters the design velocity refuses, including a topology change at p.

Checked (`tests/simcase/test_shape_problem.py`, pre-registered C1–C6 on
2026-11-21, measured that day on Linux with JAX 0.12.0.1 and PyTorch 2.14.1):

| Check | Criterion | Result |
|---|---|---|
| C1 annulus a < r < b, inner radius | dQ/da → 2πkΔT/(a ln²(b/a)): order ≥ 1.5, ≤ 1e-3 at the finest mesh (JAX, PyTorch) | 7.9e-3, 2.1e-3, 5.8e-4 at 0.8, 0.4, 0.2 µm (order 1.9) |
| C2 two-material series strip, interface position | Q and dQ/dL1 within 1e-9 (exact for P1) | ≤ 1.7e-14 and ≤ 7.8e-14 |
| C3 equal to `run` | mesh, inputs and plain solve bit for bit; at t = 0 temperature and reactions within 1e-12 | pass (reactions 5.5e-15; they failed at 2.0e-12 before 2026-11-21, below) |
| C4 same-mesh central difference | within 1e-6 | 9.7e-9 |
| C5 refusals | as listed above (a sweep was pre-registered too: steady heat validation refuses it first) | pass |
| C6 `run` unchanged | the region heat, Joule, mechanics and electric tests | pass |

The other physics are checked in `tests/simcase/test_shape_problem_physics.py`
(pre-registered P1–P6 on 2026-11-21, measured that day as above), on a 2 × 1 mm
strip of two materials split at x = L1, the parameter:

| Check | Criterion | Result |
|---|---|---|
| P1 electric, series strip | I and dI/dL1 within 1e-9 (exact for P1) | ≤ 4.4e-16 and ≤ 1.2e-14 |
| P2 elasticity, series bar, ν = 0, traction on the right | end displacement and its L1 derivative within 1e-9 (exact) | ≤ 1.2e-15 and ≤ 1.1e-15 |
| P3 thermoelastic, 400 K / 300 K ends | heat stage derivative equals the steady heat problem's within 1e-12; end displacement derivative vs a same-mesh central difference within 1e-6; flux, convection and traction refused | pass; 2.2e-9 |
| P4 transient heat with a source, 0–1000 s | heat out at 1000 s: derivative equals the steady problem's within 1e-6; same-mesh central difference within 1e-6 | 2.9e-9; 7.6e-10 |
| P5 equal to `run` | nodes and triangles bit for bit; t = 0 fields within 1e-12 | pass, all four |
| P6 refusals | Joule heating and a gauge pressure by name (modes were refused here until the modes checks below) | pass |

Modes are checked in `tests/simcase/test_shape_problem_modes.py` (pre-registered
Q1–Q5 on 2026-11-21, measured that day as above) on a 0.22 µm silicon strip in
oxide at 1.55 µm, the parameter its width w = 0.5 µm:

| Check | Criterion | Result |
|---|---|---|
| Q1 dn_eff/dw | same-mesh Richardson difference within 1e-6 (JAX, PyTorch) | 1.58 per µm; 6.5e-11 (a plain central difference is 2.7e-5 off) |
| Q2 equal to `run` | n_eff at t = 0 within 1e-12 | 1.8e-15 |
| Q3 document unit | the strip in µm and in nm: the same mesh bit for bit, the same derivative per metre within 1e-12 | equal |
| Q4 refusals | scalar formulation, PML, sweep, flat geometry | pass |
| Q5 other kinds unchanged | the C and P checks | pass |
| Q6 (added after the review, not pre-registered) | `run` at w ± 0.01 µm, each meshed anew: the gap of that difference to the derivative at least halves from 0.1 to 0.05 µm and is ≤ 2 % at 0.05 µm | 4.9 %, 0.65 % |

Q2 also runs a lossy core (k = 0.01): Im n_eff > 0 and equal to `run`'s, so a wrong
conjugation would show. A degenerate pair is galerkin's rule (NaN with a
`DegenerateModeWarning`) and is not tested separately here. For modes, `arguments`
holds the runner's kernel inputs (the micrometre mesh, whose nodes move with
1e6 W, the kernel permittivity and the solve point), and `solve` cannot run under
`jax.jit`: the mode choice reads numbers.

P3 and P4 replace the plan's analytic references, which P1 does not reproduce. For
P3, a temperature linear in x gives a quadratic displacement, and a jump of α or
of T′ at the interface makes the thermal strain incompatible. For P4, region
transient documents take no inward flux, and the strip with a source is not exact
for P1 in 2D.

C3 pre-registered the reactions at t = 0 within 1e-12 of `run`'s, relative to
their largest value. They first measured 2.0e-12: galerkin's moving-mesh heat solve
computed with absolute temperatures (about 300 K over a 1 K range), and the test
asserted 64 ε · max |T| / range for a while. Since galerkin takes temperatures
relative to each component's offset there as well
([S9](../galerkin/shape_derivative.md#validation)), they agree to 5.5e-15 and the
test asserts the pre-registered 1e-12.

## Validation

The pre-registered checks G2-1 to G2-7 (HQ work record, 2026-11-04) are in
`tests/simcase/test_geometry_engine.py`, with shapely as the test reference.
Measured on 2026-11-04 (Linux, Python 3.12, pinned environment):

| Check | Criterion | Result |
|---|---|---|
| G2-1 shapely, general position | 2000 seeded cases of rects and convex polygons with no touching, shared vertex or vertex on an edge: per-region area within 1e-12 relative, same face and hole counts | all agree. 300 touching cases agree in area and face count; 27 differ only in representation (shapely's hole touching the shell is the engine's pinched loop) |
| G2-2 circles and arcs | two-circle lens, circle cut by a rect, concentric annulus and a path with arcs against closed forms, 1e-12 relative | pass |
| G2-3 Euler | on every complex the tests build: V − E + F = 1 + C, cells tile the domain within 1e-12 | pass |
| G2-4 invariance | translation by whole picometres, 90° rotation and mirror keep the cells, curves, provenance and areas | pass |
| G2-5 degenerate inputs | externally and internally tangent circles, concentric rings, collinear overlapping edges, a vertex on an edge, three curves through one point, the 8 × 8 grid of touching rects in nm, µm and m (64 cells, 144 curves), against hand-derived counts and areas | pass |
| G2-6 current documents | all 51 built-in and example documents: region names, materials and face counts equal the shapely route's; areas equal except where a circle is involved | pass; circle regions differ by the 128-gon approximation (4.0e-4 of a circle's area, 1.3e-5 of a fibre cladding), one zero-area sliver part of the shapely route (`pml_leaky_slab`, the `0.47 + 2.0` corner) is absent |
| G2-7 time | Studio maximum (8 shapes × 12 vertices) under 0.2 s; a PCB-like plane with 200 features under 10 s, pure Python | 0.07–0.08 s and 2.2–2.3 s |

The gate values of G2-7 are proposals confirmed after this measurement; the
other criteria are fixed.
