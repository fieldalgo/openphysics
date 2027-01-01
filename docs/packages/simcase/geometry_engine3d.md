# 3D boxes, slab layers, extrudes, cylinders and spheres through meshloom (stage 5, experimental)

**English** | [한국어](../../locales/ko/pages/packages/simcase/geometry_engine3d.md)

[Documentation home](../../README.md)

**Status: experimental.** Version 1 of the mesher, [meshloom](../meshloom/overview.md), is accepted as graded on main
`42233693`; later changes to it are not graded ([acceptance record](../meshloom/acceptance.md)). `simcase.geometry_engine3d` is slice 1 of stage 5
of the [geometry document contract](geometry_document.md), with slice 2: it builds the 3D
region complex of the `box` features, slab layers and `extrude` features (rect, trapezoid
and polygon profiles) of a `3d` component, under the contract's
[stage 5 compile conditions](geometry_document.md#stage-5-compile-conditions-amended-2026-11-27),
and meshes it with `meshloom.generate3d`. Slice 2 adds `extrude` features of rect, trapezoid
and polygon profiles; slice 3 adds cylinders and spheres in meshloom's builder shapes
([below](#cylinders-and-spheres-in-builder-shapes-slice-3)), and slice 5 general cylinders and
spheres among the prisms ([below](#general-cylinders-and-spheres-slice-5)).
[`thermal.steady3d`](thermal_steady3d.md) reads it.

## Use

```python
import simcase

result = simcase.build_mesh3d(document)        # a format 0.3 document (dict or simcase.Document)
mesh = result.mesh                             # galerkin.Mesh3D, in metres
mesh.tagged_faces                              # {"x0": (F, 3), ..., "void": (F, 3)}
result.provenance_faces["cap.z1"]              # (F, 3) faces of every face that carries the name
result.selections["joint"]                     # ("boundary", (F, 3) faces) or ("region", tetrahedra)
result.selection_nodes["joint"]                # the node indices of a selection
result.complex                                 # the 3D region complex (cells, faces, provenance)
```

`build_mesh3d(document, component=None)` takes a document with a version 1 geometry
block (the component may be left out when there is one) and its `mesh` block:

| Key | Meaning |
|---|---|
| `mesh.element_size` | the size of every region that gives none |
| feature or background `element_size` | the size of that feature's or the background's regions |
| `mesh.controls` `{"select": <region selection>, "element_size": h}` | the size of the selected regions; later entries win |
| `mesh.controls` `{"select": <region selection>, "near": h0, "far": h1, "refinement_distance": d}` | a distance grading: the size is h0 on the selection and grows linearly with the distance from it to h1 at d and beyond ([below](#distance-grading)) |
| `mesh.element_count_limit` | default 600000; checked before meshing against the estimate T = 6.3 ∫ dV / s³ (below, `E-MESH-ESTIMATE`) and divided by 3 into meshloom's point cap (meshloom counts the points it inserts; meshes over 1,000 tetrahedra had 3.07 to 5.8 tetrahedra per point when measured on 2026-12-02, and a mesh of a few hundred tetrahedra can have fewer, so a limit within a few percent of such a small mesh's count can be met by the cap first), so a thin part whose points alone would exceed the limit is refused by meshloom's thin facet, thin gap or thin strips check before refinement, or when refinement passes the cap, and the message says where the cap comes from; checked again after meshing against the tetrahedra built, on the meshloom route (prisms and general cylinders and spheres) and the builder route: a mesh with more is refused inside `build_mesh3d` (`E-MESH-COUNT`, with the count, the limit and the estimate), so nothing is returned or solved, and a count equal to the limit is taken |

A region takes the smallest size of its cells. The estimate is T = 6.3 ∫ dV / s³ over the
meshed volume, where s = min(h_r, 1.2 lfs) is the element size, smaller in thin layers and gaps.
meshloom takes one size per region, but its refinement makes tetrahedra about as small as the
local feature size lfs near faces closer than h, graded back to h away from them, so a layer of
thickness t ≪ h costs about area / t² tetrahedra whatever h is. The engine cuts the component on
the grid of every x, y plane and z level; along each grid line lfs is the distance to the
second-nearest meshed face (between t/2 and t inside a gap of width t, d + t at a distance d
outside it), up to the first void, which refinement does not cross. The integral is exact per
grid block and axis, and the three axes are added. Where no two meshed faces are closer than
h / 1.2 the estimate is 6.3 Σ V_r / h_r³ as before. With general cylinders and spheres the curved pieces the
grid does not see count the same way, each with its thickness t: a cylinder (min(height, 2r)), the gap
between a cap and the next level, an annulus between nested cylinders (the radial gap), a sphere (2r) and a
shell between nested spheres (the least radial gap). That estimate, and its `E-MESH-ESTIMATE` refusal, come
before anything else is searched, so a piece too thin for its size is refused before meshloom is called. Faces closer than 1e-6 of the domain
diagonal count as one face: a sliver that thin (above the 3e-8 tolerance, so not refused) can
make meshloom not return, and no count describes it (see Limits). The factor 1.2 was fitted on a separate
calibration set (thin sheets, patches and gaps; built / estimate 0.75–1.41) before the checks
below were measured: on Studio card 1 with t_ox 2, 5 and 10 µm at h 15, 20 and 40 µm,
built / estimate is 0.73–0.86 (it was 0.92–45 with 6.3 Σ V_r / h_r³), and on the G1 box sets
of seeds 0–9 at 0.25 mm it is 1.04–1.40 (`tests/simcase/test_mesh3d_estimate_thin.py`,
2026-11-28).

**Beside a finer region.** meshloom triangulates a face shared by a region of size h_f and a coarser
one (h_c) at the fine size and grades the coarse side back up from it, and Σ V_r / h_r³ does not count
that layer. Card 1 with its oxide and via controlled to 3.4, 2.4 and 1.7 µm was built with 2.10, 1.68
and 1.42 times its estimate; at 1.7 µm, 734,088 tetrahedra under the 600,000 limit (`E-MESH-COUNT`
now refuses that after meshing). The estimate adds, on the coarse side,
6.3 [a Σ_F A_F (1/h_f² − 1/h_c²) + b Σ_e L_e (1/h_f − 1/h_c,e)] with a = 1.54 and b = 6.7. F runs over
the meshed faces between two meshed regions of different size, and e over the edges where two
non-coplanar such faces of the fine region meet (h_c,e the smaller coarse size). A face on the domain
boundary or against void never counts, so a component of one size keeps its estimate bit for bit.

a and b were fitted once, by least squares on the relative residual, on their own calibration set,
and frozen before the checks below were measured. The set was a box refined 4, 8 and 16 times in a
block, the same box in a block with a coarse side of 5.5 h_c, and a 10 µm slab at 5 and 2.5 µm in a
40 µm stack. After the fit, built / estimate there is 0.879–1.086
([study](../../../studies/mesh3d_estimate_transition_calibration.py)). A first, single-term form
(only the face term) fitted these cases poorly, 0.970–1.677, and was replaced before any check.

| Check | Case | Band | Built / estimate (Linux, 2026-11-29) |
|---|---|---|---|
| G-3 | card 1, SiO2 and via at 3.4, 2.4, 1.7 µm (1.7 µm on main pushes only) | 0.67–1.5 | 1.059 (142,246 / 134,278), 0.976 (312,493 / 320,062), 0.936 (734,088 / 784,513) |
| G-4 | a 20 µm Cu box at 2 µm in a 200 µm Si block at 40 µm; card 1 with its via alone at 2 µm | 0.67–1.5 | 0.969 (17,155 / 17,709); 1.010 (19,057 / 18,869) |
| G-5 | every component of one size: the Studio cards, card 1 at Studio's suggested sizes, G-1's cases, the G1 box sets of seeds 0–199, the thick box (214 documents), and Studio's size advice for card 1 | bit-identical to before | identical |

The checks are in `tests/simcase/test_mesh3d_estimate_transition.py`; G-1 and G-2 above are unchanged.
At the default limit, card 1 with its oxide and via at 1.7 µm is now refused before meshing (estimate
784,513). The builder shapes keep 6.3 Σ V_r / h_r³ and the extrude route its own count. The
estimate is reported in
`result.diagnostics` as `I-MESH-ESTIMATE` (info), with the estimated meshing time
([meshing time](#meshing-time)); above the limit, the document is refused with the estimate
(`E-MESH-ESTIMATE`). A size on a boundary selection and `z_divisions` are refused by name for
3D components.

### Distance grading

`near`, `far` and `refinement_distance` (three positive lengths, together) on a region selection
give the size `near` on the selection, growing linearly with the distance from it to `far` at
`refinement_distance` and beyond, as in [2D](geometry_engine.md). `select` takes a region
expression: a region name or a named region selection (`"via"`), `{"feature": id}` or
`{"material": m}`. The `{"region": ...}` wrapper belongs to the component's `selections` block,
not here. The distance is the exact Euclidean distance to the selected cells, zero inside them.
Several gradings combine by minimum. meshloom takes the result as its `h_field`, which caps each
region's own size pointwise, so the size at a point is the smallest of its region's size and every
grading there. A document without a grading makes the same meshloom call as before.

```json
"mesh": {"element_size": "40 um",
         "controls": [{"select": {"feature": "via"}, "near": "1.5 um", "far": "40 um",
                       "refinement_distance": "200 um"}]}
```

A selected cell must have axis-aligned sides (a box, a slab layer, a rect extrude, or what a
later axis-aligned feature leaves of one): such a cell is a union of blocks, and the distance to
a block is closed-form. Refused by name:

| Case | Message (path `mesh.controls[i]` unless stated) |
|---|---|
| the three keys not together | `a distance grading needs near, far and refinement_distance together, got [...]` (`E-CONTRACT`, the 2D rule's words) |
| a length that is not positive, or not a length | the quantity registry's message at `mesh.controls[i].<key>` (`E-DOMAIN`, `E-UNIT-DIMENSION`); `near` and `far` are read as `element_size`, the distance as `refinement_distance` |
| a `select` that is no selection (null, a number, a list, an object without exactly one selector key) | `expected a region selection, a name or an object with one selector key such as {"feature": id}, got <value>` (`E-VALUE-FORM` at `mesh.controls[i].select`; an `element_size` control likewise). The grading's own refusals show a written value, the `select` included, as the document writes it (its JSON text: `"SiO2"`, `{"feature": "via"}`, `null`); the selector's own sentence after the colon is unchanged |
| a name or id the selector does not know | the selector's sentence under the control's index: `mesh.controls[i]: select "<name>": '<name>' is not a selection, a region or a feature id` |
| the `{"region": ...}` wrapper | `select {"region": "SiO2"}: the {"region": ...} wrapper belongs to the component's selections block; here write the region's name ("SiO2"), or {"feature": id}, {"material": m} or {"any": [...]}` |
| a boundary selection | `a distance grading on a boundary selection is not taken yet for 3d components; select a region` |
| a selected cell with a sloped side (a trapezoid or sloped polygon extrude, or a cell cut by one) | `a distance grading measures the distance to cells with axis-aligned sides; the selection holds '<provenance>', which has a sloped side` |
| a component with a sampled surface (cylinders, spheres) | `a distance grading (near, far, refinement_distance) is not taken yet for a 3d component with a sampled surface` (`E-3D-COMBINATION`) |

As in 2D, `near` larger than `far` is not refused.

**A size that rises faster than the distance is meshed as rising with the distance.** When
(`far` − `near`) is more than `refinement_distance`, the mesher is given the same grading with
`refinement_distance` = `far` − `near`, so that it finds the selection wherever it sits (it samples
the size on an octree and would otherwise miss a small selection with a steep ramp). The result
says so once per such entry, from `build_mesh3d` and from `estimate_mesh3d`: `I-MESH-GRADING-CAPPED`
(info) at `mesh.controls[i]`, "mesh.controls[0]: the grading asks the size to go from 1 um to 40 um
over 4 um, 9.75 times faster than the distance; it is meshed as if refinement_distance were 39 um.
A refinement_distance below 39 um gives the same mesh". The document written with that distance
gives the bit-identical mesh and no note. A grading with `near` ≥ `far` is given as written.

**A short refinement distance does not buy a coarser mesh.** Three statements of different
standing, by the requested slope (`far` − `near`) / `refinement_distance`:

- *Above 1, exact.* The mesher is given slope 1 (the paragraph above): every shorter distance gives
  the same mesh, bit for bit.
- *Between about 0.33 and 1, approximate, a fact of the mesher.* It coarsens at its own rate, so the
  mesh is denser than requested away from the selection, and a shorter distance changes it only a
  little: a 20 µm box in a 400 µm cube graded 3 / 60 µm builds 8,681 tetrahedra at a distance of
  60 µm (slope 0.95) and 10,112 at 150 µm (slope 0.38). On a 20 µm box graded to 40 µm in a 200 µm
  cube, the mean edge length over the requested size, away from the box, is 1.18–1.29 at a
  requested slope of 0.2, 0.64–0.87 at 0.36–0.39 and 0.04–0.42 at 0.72–0.78 (inside the box it is
  1.28–1.40 at every slope). meshloom defines no gradation bound of its own.
- *The estimate's model.* The estimate counts every such grading at one slope, 0.33, a fitted
  number (next paragraph), not a property the mesher guarantees: those two meshes have the same
  estimate, 10,490.

**The selection should be at least about two `near` wide.** The mesher is certain to reach cells of
at most 2.27 `near` around the selection, no finer: a selection thinner than that is taken, and the
size found inside it is at most about that bound rather than `near` (a 1 µm plate graded with
`near` 2 µm is meshed at 2 µm around it).

**The estimate under a grading.** T = 6.3 ∫ dV / s³ with s = min(h_r, 1.2 lfs, c f_g): the
estimate above plus 6.3 ∫ [1 / min(s₀, c f_g)³ − 1 / s₀³] dV, s₀ = min(h_r, 1.2 lfs). f_g is the
grading with its slope capped at g and held at its fine end: for `near` ≤ `far`,
`refinement_distance` replaced by max(`refinement_distance`, (`far` − `near`) / g); for
`near` > `far`, where the fine size is reached at `refinement_distance` and holds beyond it, the
size min(`near`, `far` + g (`refinement_distance` − d)) at a distance d inside it. c = 1.06 and
g = 0.33. The integral is a fixed quadrature over the grid blocks, so the value is reproducible,
and without a grading the term is absent and the estimate keeps its value bit for bit. This is the
estimate's count only; what the mesher is given is the document's grading, with the one change of
the paragraph above for slopes over 1.

**The work of the count is bounded by the document's limit.** The quadrature costs about 10 µs and
0.65 kB per cell (Linux, 2026-11-29; reported, not gated), and a document far over its limit would
pay for every cell. Two rules bound it.

- *The cell limit.* At most 2.5 × `mesh.element_count_limit` cells are integrated (1,500,000 at the
  default limit; the registered documents need at most 2.227 × their estimate). A level whose cut
  would pass that number is integrated as it stands, a coarser count. The bound scales with the
  limit: a caller that raises `element_count_limit` raises the work bound with it.
- *The certified stop.* At every level each cell has a lower bound of what it will add, from an
  upper bound of the grading's size and a lower bound of s₀ in it. Once the sum puts the estimate
  over the limit the count stops, and the refusal says so (`E-MESH-ESTIMATE`): "component
  'stack3d': at least 804967 tetrahedra from the element sizes (T = 6.3 sum(V/s^3), s the element
  size, smaller in thin layers and gaps; the count stopped once it was certainly over the limit);
  the limit is 600000 (mesh.element_count_limit)". The number is the bound at the moment of
  stopping, so it sits just above the limit: that document, card 1 with its oxide graded
  1 / 40 / 150 µm, has a full estimate of about 2.9 million. The user learns "over the limit", not
  "five times over". A refusal that was not stopped keeps "about N", and a document under its
  limit is never stopped: its estimate is the full count, bit for bit.

The refusal carries two attributes for callers that show their own words: `tetrahedra`, the number
in the message, and `lower_bound`, True only for the certified stop. Measured on that document:
26 s and 1.3 GiB with neither rule, 1.2 s and 0.4 GiB with both; with the oxide graded
0.5 / 40 / 150 µm (a full estimate of about 20 million), 164 s and 7.9 GiB against 0.4 s. The stop
is checked against the full count on 64 seeded over-limit documents (it is taken in 62) and on
these: "at least N" is never above the full estimate.

c and g were fitted once, jointly, by least squares on the relative residual, on their own
calibration set, and frozen before the checks below were measured
([study](../../../studies/mesh3d_estimate_grading_calibration.py), which records the history and
which numbers were seen before which freeze). The set is a 20 µm box in a 200 µm cube at 40 µm
graded with near 1, 2, 4 µm and distance 50, 100, 200 µm to far 40 and to far 20, and the same
box through a 10 µm layer of a stack: 21 cases, built / estimate 0.786–1.226 after the fit. A
first form with one constant and no cap **failed** its stop criterion, fixed beforehand (built /
estimate in 0.67–1.5 on the calibration set): 0.848–2.052, the case near 4 µm, distance 50 µm at
2.052. The capped form is the one re-registration.

| Check | Case | Band | Built / estimate (Linux, 2026-11-29) |
|---|---|---|---|
| K1–K4 | a calibration-check set not measured before the freeze: a 20 µm box in a 400 µm cube at 60 µm, near 3, far 60, distance 60, 150, 400 µm; a 40 µm box in a 200 µm cube at 40 µm, near 2, far 30, distance 80 µm | 0.67–1.5 | 0.828 (8,681 / 10,490), 0.964 (10,112 / 10,490), 0.919 (42,567 / 46,328), 1.086 (78,484 / 72,283) |
| D4(b), blind | Studio card 1 with one grading added: from `via`, near 1 µm, far 40, distance 200 µm (its built count was known beforehand, its estimate was not); from `SiO2`, near 3 µm, far 40, distance 150 µm (never built or estimated before). Main tier (`OPENPHYSICS_GEOMETRY3D_FULL=1`) | 0.67–1.5 | 1.040 (86,406 / 83,119); 1.218 (211,654 / 173,704) |
| D4(b), **not blind** | card 1 graded from `via` with near 2 and 1.5 µm (far 40, distance 200 µm). Their estimates at c = 1 without a cap were seen, by mistake, before the freeze | 0.67–1.5 | 1.029 (34,767 / 33,786); 1.008 (47,156 / 46,776) |
| D4(a) | built size on card 1 at 1.5 / 40 / 200 µm: mean edge length of the tetrahedra within twice the target of a point, over the target min(h_r, f_g), at the via centre and 50 and 150 µm below it | 0.64–1.92 | 1.375, 1.224, 1.349 |
| D6 | two gradings and a region size combine by minimum: a 400 µm cube at 40 µm with boxes graded 4 / 40 / 200 and 5 / 40 / 200 µm and a box of `element_size` 4 µm; at each point the smallest candidate is at most 1/3.5 of the next | 0.64–1.92 | 1.424, 1.219, 1.568 |
| D4(c), D4(d) | a graded document over its limit; the same with the grading's term forced to zero | `E-MESH-ESTIMATE` before meshing; `E-MESH-COUNT` after | as stated |
| D5 | no grading: the meshloom call and the estimate; a graded mesh in two fresh processes | the same call and the estimate bit for bit; the same SHA-256 | as stated |

The band 0.64–1.92 is meshloom's own graded gate (1.281 × [0.5, 1.5],
[meshloom](../meshloom/overview.md)), fixed before measuring. D4(a) and D6 use requested slopes of
at most 0.2, so they do not depend on g. One more check of that set, K5 (a grading beside a
region of another size: the 20 µm box graded 2 / 40 / 100 µm with a second box at 10 µm), reads
1.036 (20,673 / 19,960; 2026-12-01): the grading's term and the term beside a finer region are
added as they are. Where both act on the same volume the sum counts it twice, so the sum is never
below what either term alone gives; that is a statement about the two terms, not about the mesh
(here the estimate is 3.5 % under the built count). The
checks are in `tests/simcase/test_mesh3d_distance_grading.py` and
`tests/simcase/test_mesh3d_estimate_grading.py`.


The main-tier checks of the grading (the blind D4(b) cases, all 20 placements of the visibility
test, the work bound's 64 documents and full counts, and X3 of
[thermal.steady3d](thermal_steady3d.md)) are defined only with `OPENPHYSICS_GEOMETRY3D_FULL=1`. Main
pushes and manual dispatch run them in the CI job `geometry3d-full-grading`; their numbers on this page
are from local runs with that switch. Pull
requests run the rest.

`simcase.mesh3d_route(document, component=None)` names the route that meshes the component, from the
parsed geometry alone, with no estimate and no meshing, so it answers when the estimate is refused:
`"extrude"` for a lone `layers` feature (meshine's extruder), `"builder"` for cylinders and spheres in a
meshloom builder shape, `"meshloom"` otherwise (prisms, and general cylinders and spheres). It is the one
rule `estimate_mesh3d` (its `route`) and the 3D kinds use; a document the parser refuses raises the
parser's `GeometryError`.

`simcase.DEFAULT_ELEMENT_COUNT_LIMIT` is the tetrahedron limit a document without `mesh.element_count_limit`
gets, `simcase.TETRAHEDRA_PER_VOLUME` the estimate's tetrahedra per cubed element size, and
`simcase.point_cap(limit)` meshloom's `max_points` for a tetrahedron limit. Studio's CAD mesh route uses
the same three, so its refusals and caps match this engine's.

`simcase.estimate_mesh3d(document, component=None)` gives the estimate without meshing:
a `Mesh3DEstimate` with `component`, `tetrahedra` (T rounded to an integer), `limit` (the
`mesh.element_count_limit` in effect), `seconds` (the estimated time, 2 s plus 0.26 ms per estimated
tetrahedron, [meshing time](#meshing-time)) and `diagnostics` (the same `I-MESH-ESTIMATE` that
`build_mesh3d` adds). It runs exactly what `build_mesh3d` runs before meshloom, so every
refusal that blocks meshing blocks the estimate too, in the same words:
`E-MESH-ESTIMATE` above the limit, `E-CONTRACT` (a piece below the mesher tolerance),
`E-3D-COMBINATION` and the others. Studio calls it to refuse an
over-limit document before it starts a meshing process ([3D view](studio_3d.md#mesh)).
A component holding only one slab `layers` feature, which `build_mesh3d` refuses for the
`meshine.extrude` route, gets that route's own count, 3 × footprint triangles × solid sub-layers
(`route` `"extrude"`): exact when the footprint's lower bound A / (0.468 h²) is at most 10,000
triangles (the 2D footprint is meshed: E1 at 0.8 mm gives 7,680, the mesh made, in about 20 ms; at
0.4 mm 49,152 in about 40 ms; `count` `"exact"`), otherwise that lower bound, worded "at least N
tetrahedra (extrude route; the exact count is known after the footprint mesh)" (`count`
`"lower bound"`; 0.468 h² is the largest triangle meshine's refinement leaves, circumradius ≤ 0.6 h).
The limit refuses either before any mesh. When only the lower bound is known and it is under the
limit, `build_thermal3d_mesh` checks the exact count after the footprint mesh and refuses before
extruding, with `E-MESH-ESTIMATE` in the same words, so nothing over the limit is built. On this
route the seconds are rough: the route has its own time per tetrahedron (`EXTRUDE_SECONDS_PER_TETRAHEDRON`, not measured),
and its message gives a range in the rounding below, from two thirds of the seconds to the seconds
(*meshing takes roughly 12 s to 18 s*, or *roughly 2 min* when both ends read alike). Elsewhere `route` is
`"meshloom"` or `"builder"` and `count` `"estimate"`.

meshloom is no simcase dependency. Without it `build_mesh3d`, and the 3D kinds that mesh through it, refuse
by name after their pre-mesh refusals (added 2026-12-07; before, a bare `ModuleNotFoundError`), in the
display's form: `E-CONTRACT` at `geometry.components.<name>`, “component '<name>': meshing it needs
meshloom, which is not installed (install it with pip install "openphysics[cad]")”. `estimate_mesh3d` refuses in the same words on
the builder route and for general cylinders and spheres, whose surfaces it samples with meshloom; for
prisms it samples nothing and still gives the count.

`simcase.geometry_engine3d.evaluate3d(model, component=None)` returns the complex alone,
for a model from `simcase.geometry_document.parse`. It refuses a component holding one
`layers` feature, which is meshed on the extrude route. For display (Studio),
`simcase.display_complex3d(model, component=None)` returns the exact complex of any `3d`
component the meshloom route takes, that one included: the complex the meshloom route would build. It
meshes nothing and changes nothing `build_mesh3d` does or refuses. `model` is what
`simcase.parse_geometry` returns; `component` may be left out when the model has exactly one
`3d` component (2d footprints beside it are allowed). An unknown name, a `2d` or axisymmetric
component, and an omitted name with no or several `3d` components are refused by name
(`E-CONTRACT` at `geometry.components.<name>`).


### Meshing time

The time the engine and Studio state for the mesh step on the meshloom and builder routes is an
estimate from the element count, not a bound and not a whole run's time (a run also solves): 2 s plus
0.26 ms per estimated tetrahedron (`mesh3d_estimate.mesh_seconds`, `START_SECONDS` and
`SECONDS_PER_TETRAHEDRON`). The 2 s covers starting the mesh job and reading its result. The messages
name no constant: *meshing takes about N s (estimated from the element count; a document whose count is
under-estimated, or a slower machine, can take longer)*, or *about N min* from a minute. The engine's
message, Studio and the geometry lab page write the time by one rule (`mesh3d_estimate.mesh_time_text`
and the pages' `meshTimeText`, held to one case table, `tests/simcase/mesh_time_text_cases.json`),
rounded up and never shown below the estimate: whole seconds under 60 s, whole minutes from 60 s, so
from a minute on the words can be up to twice the estimate (60.1 s reads *about 2 min*; 157.4 s,
card 1 at 6.36 µm, *about 3 min*).

**Measured, on one machine.** What follows is a dated observation of one machine, not a target: the
time varies with the machine and its load. On a cloud container with an Intel Xeon at 2.30 GHz, 4 vCPU,
one thread per core, the recorded study (`studies/mesh3d_time_bound_study.py`, its results in
`studies/mesh3d_time_bound_results.json`: Studio cards 1 and 2 from about 8,000 to 580,000 estimated
tetrahedra and the G-3 and G-4 documents above, each through Studio's own mesh job, three repeats; main
ddaf0df9, 2026-11-29) found no run above the estimate: it was 1.34–2.66 times the slowest repeat
(median 2.34). The study's targets of at most 3 and a median of at most 2.5 were chosen from that data
after measuring; no test asserts them. The earlier 0.6 ms per estimated tetrahedron was 2.5–6.1 times
the measured time on that machine.

**Where it does not hold.** The estimate rests on the count, so it is low wherever the count is low.
The tightest case of the study, G-3 with SiO2 and via at 3.4 µm (36.9 s against 27.5 s, a margin of
1.34), had built / estimate 1.06; at the highest built / estimate recorded for a document (1.40, G-2)
that margin falls to about 1.0, and inside the band the count tests accept (up to 1.5 for G-3 and G-4,
2.0 for G-1 and G-2) it goes below 1. A slower or loaded machine takes longer too. A document whose
parts meet over a patch too thin for the count to see (the repository's `slow_patch` test document:
estimated about 3 s) runs far past its estimate. What a test holds whatever the meshloom version
(`tests/simcase/test_studio_mesh3d_process.py`): the job is still meshing past twice its estimate,
and at least 8 s, with *taking longer than the estimate* set, and Cancel ends it within 2 s, leaving
no process and no files. How it ends if nobody cancels it depends on the meshloom version: on the
recorded runs it ran for minutes and ended in a finished mesh (main 1ba1ab0c, 114 s) or in the count
refusal (main f3af49fd, the table below). Thin gaps with no facet joining them are
refused at once with meshloom's "thin gap" message. Measured once through Studio's mesh job, outside
the study (main f3af49fd with this change, meshloom kernel sha256 e5e240fe…, the same machine class,
one job at a time, 2026-11-29; `studies/mesh3d_time_outside.py`, its output in
`studies/mesh3d_time_outside_results.jsonl`):

| Document | Route | Estimated tetrahedra | Estimate (s) | Built tetrahedra | Wall (s) | Outcome |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| `thin_gap` (test document) | meshloom | 7,083 | 3.84 | — | 0.675 | refused at once ("thin gap") |
| sphere in a box (r 0.5 m in 2 m, h 0.1 m) | builder | 50,400 | 15.1 | 42,873 | 5.231 | inside |
| card 2 as shipped | builder | 25,200 | 8.55 | 23,427 | 3.332 | inside |
| G-2 box sets, seeds 0–9 at 0.25 mm | meshloom | 2,822–9,677 | 2.73–4.52 | 3,946–12,225 | 1.372–3.034 | inside (built / estimate 1.03–1.39) |
| `slow_patch` (test document) | meshloom | 2,782 | 2.72 | — | 116.627 | **exceeds**: ends in the count refusal at 612,598 tetrahedra (limit 600,000) |

The extrude route keeps its own rough 0.4–0.6 ms per tetrahedron (`EXTRUDE_SECONDS_PER_TETRAHEDRON`,
not measured).

## What it builds

- **Prisms.** Every `box`, every slab layer (a layer with a `material` and no
  `footprint`) and every `extrude` of a rect, trapezoid or polygon profile is a vertical
  prism. A slab layer covers the domain's x–y extent between its exact z levels; its cells
  are named by its `region`, otherwise by its material, as on the extrude route. An
  extrude's profile goes to the 2D engine as the profile itself, so its derived points (a
  trapezoid's corners, the intersections of sloped edges) stay exact rationals.
- **Later wins.** The footprints of all prisms go once through the
  [stage 2 engine](geometry_engine.md) with every boundary kept, so each fine 2D cell
  carries the exact set of prisms whose footprint contains it. Cutting the component at
  every distinct z level, a cell's region in a slab is that of the last active prism that
  contains it, or the background. This equals the contract's per-slab rule: the
  later-wins arrangement of the prisms active in that slab, resolved by the stage 2 engine. A cell is a fine
  2D cell times one slab; `material: null` makes it void. In an `em.driven3d` document
  a void is a perfect conductor, and the mesh is graded to its sharp edges
  ([Metal inside the guide](em_driven3d.md#metal-inside-the-guide)); no other kind does this.
- **Faces.** A horizontal face lies where the regions above and below differ, or where
  one side is outside the domain; a vertical face where the regions on the two sides of a
  fine curve differ. Faces between two void cells, or between a void cell and the outside,
  are not meshed and not listed. Faces with equal sides and provenance are merged, in the
  plane and across slabs; a horizontal face whose boundary meets itself at a vertex is
  split into rectangles (axis-aligned boundaries) or into its fine cells, a pinched fine
  cell into the triangulation of its own vertices whose smallest altitude is largest
  ([extrudes](#extrudes-slice-2)), so that every loop meshloom receives is simple. A sloped side is
  one vertical quad per fine curve and run of slabs: it is split at every 2D vertex, and the
  horizontal faces keep every vertex along a sloped edge, so no point ever has to be put
  into a sloped edge after rounding.
- **Provenance.** A face carries every part whose surface contains it, whether or not
  that feature owns a neighbouring cell: `<box>.x0` … `<box>.z1`, `domain.x0` …
  `domain.z1`, and for a slab layer `<id>.<layer>.bottom`, `<id>.<layer>.top` and
  `<id>.<layer>.domain.x0` … `<id>.<layer>.domain.y1` on its sides, and for an extrude
  `<id>.bottom` and `<id>.top` on its caps and the profile's part names on its sides
  (contract A4: a rect or trapezoid gives `left`, `right`, `y0` and `y1`; a polygon `e1` … `eN`
  or its `edges` names): the contract's
  `<id>.<layer>.domain.<side>` with the 3D domain face names, because the 2D names would
  clash with the layer caps (`<id>.<layer>.bottom` and `.top`). `meshine.extrude` emits no
  provenance, so the two routes cannot name these differently. A vertical face
  carries the parts of the prisms active in its slabs only.
- **Tags.** An exterior face on a domain face is tagged `x0`–`z1`; every other exterior
  face (against a void cell) is tagged `void`. `boundary_tags` renames them, first
  matching entry first.
- **Selections** follow the contract's [selector rules](geometry_document.md#selector-rules-frozen):
  `{"boundary": "z0"}` (a tag), `{"boundary": "domain.z0"}` and `{"boundary": "cap.z1"}`
  (provenance names), `{"boundary": "cap"}` (every face whose provenance names the
  feature), `{"boundary": {"between": [a, b]}}`, `{"boundary": {"of": a}}`,
  `{"region": name}`, `{"region": {"feature": id}}` and `{"region": {"material": m}}`.
  A named selection that selects nothing is refused unless it is `optional`. So is a
  `mesh.controls` entry whose select selects no region, unless it names an `optional`
  selection: a distance grading as before, and an `element_size` control (`E-CONTRACT` at
  `mesh.controls[i]`; before, it was accepted and sized nothing). An `element_size` on a selection that
  is all void is refused too (`E-CONTRACT` at `mesh.controls[i].element_size`): a void is not meshed. To
  refine the mesh around it, give `near`, `far` and `refinement_distance`.
  A selection or boundary tag that the build cannot resolve (an unknown name or feature, a
  selection that refers to itself, one that selects nothing) is refused at its own path,
  `geometry.components.<name>.selections.<selection>` or
  `geometry.components.<name>.boundary_tags[i].select`. Any other refusal raised inside the
  build without a path (an internal one) is placed at `geometry.components.<name>`.

## Extrudes (slice 2)

An `extrude` of a rect, trapezoid or polygon profile is a prism between its `zmin` and
`zmax`. It mixes freely with boxes and slab layers, and the later feature wins.

- **Exact points.** The profile goes to the stage 2 engine as itself. Derived points (a
  trapezoid's corners, where two sloped edges cross, a vertex of one profile on another's
  sloped edge) stay exact rationals in pm until the hand-off, where each is rounded once
  (rule H1).
- **Sloped sides.** A sloped side is one vertical quad per fine curve and run of slabs,
  split at every 2D vertex. The ends of sloped curves stay vertices of the axis-aligned faces
  they touch, so the quads meet the other faces in whole edges.
- **Part names (contract A4).** The caps are `<id>.bottom` and `<id>.top`. A rect or
  trapezoid's sides are `y0`, `right`, `y1` and `left` (the profile's `bottom` and `top`
  become `y0` and `y1`, so they do not clash with the caps). A polygon's sides are `e1` …
  `eN` or its `edges` names.
- **Pinched cells.** A fine cell whose boundary meets itself at a vertex is not a simple
  loop and cannot be handed on as one. When its boundary is not axis-aligned, it is split
  into the triangulation of its own vertices whose smallest altitude (2 area / longest edge)
  is largest. Exact dynamic programming over the cell's polygon finds it; a lone hole is
  bridged in every valid way and the best is kept, so it is optimal over every
  triangulation. A first-found ear could leave a sliver the input does not have: one
  0.33 pm thick in a cell whose smallest piece is 13 µm. With two or more holes each hole
  is bridged by its shortest valid bridge (optimal among the triangulations that hold those
  bridges). A bridge crosses no earlier bridge and, at both of its ends, lies in the
  interior angle of the occurrence of the vertex it uses: on the polygon a vertex repeats
  where an earlier bridge ends, on a hole where two features touch at a vertex, so that one
  hole loop passes through it twice. Checked in
  `tests/simcase/test_geometry_engine3d_pinched_cells.py`: a slab with two triangles sharing
  an apex and further triangles (40 seeded sets, 400 in the full tier), four written
  documents with a hole loop through a vertex twice beside another hole, a family built so
  that the shared vertex is the nearest bridge end and a family of polygons touching on a
  lattice (5 seeds each, 300 in the full tier). The checks compare the seeded slab, written and
  nearest-apex documents against exact region volumes. For the lattice documents they check
  total volume. For the written, nearest-apex and lattice documents they also independently
  verify the orientation, containment, disjoint interiors and exact coverage of the triangles. A pinched cell with
  one hole costs the most: every bridge is tried, each with the whole dynamic programme
  (observed 2026-12-01: a polygon wall around a polygon bore with a tab touching the bore,
  67 vertices, 76,673,196 orientation tests and 66 s for one build).
- **Below the tolerance.** The contract's below-tolerance refusal measures the derived
  vertices exactly. A set whose input holds a piece below 3e-8 of the diagonal, often a
  vertex a fraction of a pm from another profile's edge, is refused by name before the
  hand-off.

The table compares `display_complex3d` before the bridge change (main `5caf77fcc`) and
after it on 2026-12-04. Identical means the recorded levels, cell fields and face fields
have the same digest. The controls use `many_holes` with six hole counts and seeds 100–139,
and `plate` with five hole counts and seeds 0–39 (fixtures at `e35a8101`).

| Documents | Total | Identical | Previously refused, now formed | Changed among formed | Newly refused |
|---|---:|---:|---:|---:|---:|
| Four fixed slab configurations | 4 | 2 | 2 | 0 | 0 |
| Slab with touching triangles | 400 | 307 | 93 | 0 | 0 |
| Four written documents | 4 | 0 | 4 | 0 | 0 |
| Nearest bridge end at the shared apex | 300 | 145 | 155 | 0 | 0 |
| Polygons touching on a lattice | 300 | 174 | 126 | 0 | 0 |
| Slab with separated holes | 240 | 240 | 0 | 0 | 0 |
| Plate with separated holes | 200 | 200 | 0 | 0 | 0 |

## Footprint layers beside other features (slice 5b)

A footprint layer of a `layers` feature that stands beside other features is a later-wins
stack of vertical prisms over the layer's exact z range, at the `layers` feature's place in
list order. The first prism covers the domain's x–y extent and takes the footprint's background.
Then comes one prism per footprint feature, in the footprint's own order. Each takes the
layer's `map` entry for its region, else the region's own material (null: void), named by the
explicit `region`, else the material, as `geometry_document.layer_stack` names the extrude
route's cells.

- **Why a stack.** Later-wins over the stack is the footprint's own 2D later-wins arrangement,
  so the slab equals the extruder's region × layer table. No new arrangement code is needed:
  the prisms go through the same path as extrudes.
- **Names.** Caps are `<id>.<layer>.bottom` and `.top`, the background's sides
  `<id>.<layer>.domain.<side>`, and a footprint feature's sides
  `<id>.<layer>.<footprint feature id>.<part>` with the 2D part names (a rect's `bottom`,
  `right`, `top`, `left`; a polygon's `e1` … `eN` or its `edges`). Cells carry `<id>.<layer>`.
  The depth tells them apart: a cap name has three dot-separated parts and a side name four, so
  `<id>.<layer>.bottom` is the layer's cap and `<id>.<layer>.<feature>.bottom` a rect's side.
- **Taken and refused.** The footprint takes rect, trapezoid and polygon features with
  `finalize: "later_wins"`. A circle or a path, a segment and `finalize: "imprint"` are
  refused by name (`E-3D-COMBINATION` at the `layers` feature).
- **Alone.** A footprint stack alone keeps the `meshine.extrude` route; `display_complex3d`
  refuses it, as before.

## Cylinders and spheres in builder shapes (slice 3)

A `3d` component whose features exactly match one of `meshloom.builder`'s public
configurations, on its pm values, is meshed by that builder at `mesh.element_size`. The
builder's input goes to `meshloom.generate3d` unchanged (with `max_points` =
`mesh.element_count_limit` / 3, rounded up), so the mesh is the builder's mesh, bit for bit; its tags are
renamed to the document's provenance names afterwards.

| Document | Builder | Provenance |
|---|---|---|
| one `cylinder` with a material, `zmin`, `zmax` the domain's, strictly inside it in x–y; background with a material (the slab) | `via_in_slab` (C4) | `<id>.side`, `<id>.bottom` and `<id>.top` (with `domain.z0` and `domain.z1`), `domain.x0` … `domain.z1` |
| one `sphere` with a material strictly inside the domain; background with a material | `sphere_in_box` (C5) | `<id>.surface`, `domain.x0` … `domain.z1` |
| one `sphere`; background `material: null` (the domain only bounds it) | `sphere` (C1) | `<id>.surface` |
| concentric spheres listed outermost first (later wins gives the shells); background `material: null`; the innermost may be `material: null` (a hole) | `nested_spheres` (C11) | `<id>.surface` of each |

Exterior faces on a domain face take its tag (`x0`–`z1`), the others `void`. Interfaces are
keyed by region pair, as for boxes. The builders sample the curved surfaces (ring and geodesic
sampling live in meshloom), and each sampled surface is reported as `I-SURFACE-SAMPLED` (info)
at its feature: the provenance name, the kind, the exact parameters in pm, h in m, the builder
with `meshloom.__version__` and `kernel_version()`, the sampling read from the builder's points
(points per ring m and the ring z levels with the sagitta bound r(1 − cos(π/m)), or the
geodesic frequency n), and the measured V5 deviation of the mesh nodes on the surface from the
exact parameters. `result.complex` is `None`: the exact complex of a sampled surface is not
built yet, and `evaluate3d` and `display_complex3d` refuse such a component by name
(`E-3D-COMBINATION` at `geometry.components.<name>`); `simcase.display_shapes3d` draws it
([Display shape](#display-shape)).

One size only: a feature or background `element_size`, `mesh.controls` sizes, `selections`
and `boundary_tags` are refused by name with a sampled surface, until a later slice.

The below-tolerance refusal applies here too, before the hand-off and after the touch and cross
stems: the smallest exact clearance, a via's surface to each domain side (C4), a sphere to each
domain face (C5) or the difference of consecutive radii (C11), below `MESHER_RELATIVE_TOLERANCE`
(3e-8) of the diagonal is refused with `E-CONTRACT` at `geometry.components.<name>` and the
parser's sentence, naming the later feature. C1's and C11's domains only bound void space (the
builders mesh no box there), so a sphere's distance to them is not checked.

### Display shape

`simcase.display_shapes3d(model, component=None)` returns a `Display3D`: a display shape of a
builder-shaped component, separate from the mesh, for the Studio 3D view. It meshes nothing and
does not change what `build_mesh3d` does or refuses. The component is picked as
`display_complex3d` picks it; what no builder takes is refused in `recognise`'s own words
(`E-3D-COMBINATION` naming the feature, the touch and cross stems included), and a component
with no cylinder or sphere is refused by name (`E-CONTRACT`), pointing to `display_complex3d`.

`Display3D` carries `component`, the builder `shape`, `domain` (pm), `length` (the display
length ℓ = domain diagonal / 200, pm), `faces`, `regions`, `note` and `section(axis, at_pm)`.
`faces` and `regions` hold the attribute types `simcase.geometry_display3d.DisplayFace` and
`DisplayRegion` (not in `simcase.__all__`; their fields are the contract Studio reads):

- `DisplayFace`: `index`; `shape` (`plane`, `cylinder` or `sphere`); `axis` (0–2) and `coord`
  (pm) for a plane, `None` for a curved face; `names` (sorted: the mesh's provenance names of
  the triangles it stands for); `tag` (`x0` … `z1`, else `void`; `None` inside); `exterior`;
  `minus` and `plus` (region names; a plane's minus side has the smaller coordinate, and a
  curved face's minus side is its **outside**, its plus side its **inside**, so `via.side` reads
  background | via); `area` (m², the exact face's); `segments` (n of a ring, f of a sphere, 0 for
  a rectangle); `vertices` ((V, 3) float64 pm; on a plane the axis coordinate is exactly the
  integer `coord`); `triangles` ((T, 3) int64); `edges` ((E, 2, 3) float64 pm, the outline).
- `DisplayRegion`: `name`, `material`, `void`, `volume` (m³, the exact body's) and `faces` (the
  ids of the faces it is on a side of).

`section(axis, at_pm)` (axis `"x"`, `"y"`, `"z"` or 0–2) returns a dict: `segments` ((S, 2, 3)
float64 pm), `faces` (the face id of each segment) and `regions` (the non-void regions the
plane meets); a plane outside the domain is refused.

| Shape | Faces (name sets) |
|---|---|
| C4 `via_in_slab` | four side rectangles `domain.x0` … `domain.y1`; at z0 the annulus {`domain.z0`} and the disc {`<id>.bottom`, `domain.z0`}; at z1 likewise; `<id>.side` (background \| via) |
| C5 `sphere_in_box` | six rectangles and `<id>.surface` (interior) |
| C1 `sphere` | `<id>.surface` (exterior) |
| C11 `nested_spheres` | one sphere per radius, `<id>.surface`, interior or exterior as the builder tags them |

Each face's name set is the name set of the mesh triangles it stands for, so a pick gives the
mesh's names. The display rule (adopted design §4.3): straight-edged planar faces are exact;
a cylinder side is two rings of the inscribed n-gon with n = min(256, max(48, ⌈2πr/ℓ⌉)), the
disc a fan of the same n-gon and the annulus a strip between it and the rectangle, every vertex
on the exact plane; a sphere is an icosahedral geodesic grid of frequency
f = min(64, max(8, ⌈1.05 r/ℓ⌉)), 10 f² + 2 vertices, every vertex on the sphere. Sections are
exact: a cylinder cut by z gives the n-gon, cut by x or y two lines at ±√(r² − d²); a sphere cut
at d < r a circle of ρ = √(r² − d²), drawn with n from the same rule at ρ. The shape is drawn for
display; the mesh follows it to within its size. Checks: [3D view](studio_3d.md#checks).

## General cylinders and spheres (slice 5)

A `3d` component with cylinders or spheres that matches none of the four builder shapes is built by
`simcase.geometry_curved3d` and meshed through `meshloom.generate3d` like the prisms. A component
that matches a builder shape keeps that route unchanged (G7).

**What it takes.** Every test is exact on the pm integers, before any rounding, under the contract's
[stage 5 compile conditions](geometry_document.md#stage-5-compile-conditions-amended-2026-11-27):

- **Cylinders among prisms.** In every slab a cylinder spans, its disk lies strictly inside one
  owner-cell of the prisms: the cells that have one last active prism, or the background. It also
  lies strictly inside the domain. A cylinder is clipped to the domain's z range; one wholly outside
  the domain has no part, nor has one whose disk lies wholly outside a domain side, as a box outside
  has none (the slab is meshed alone).
- **Rings.** A slab level strictly between a cylinder's `zmin` and `zmax` becomes a ring on its side
  wherever the regions on either side change there (for example a box top inside the cylinder).
- **Caps.** A cap lies inside one face or on none. The disk's owner is also one in the slab beyond
  the cap. The horizontal provenance over the disk is one at the cap and at every level where a face
  lies inside the disk.
- **Two cylinders** whose z ranges overlap are disjoint (d > r1 + r2) or strictly nested
  (d < |r2 − r1|). If their ranges only touch, they may also be equal disks stacked cap to cap.
  Equal disks stacked cap to cap form one column, sampled as one side, so the ring they share is the
  same points on both cylinders (coax is nested cylinders).
- **Spheres.** A sphere's bounding box meets no face of the prisms and no cylinder side or cap;
  inside a cylinder it lies strictly within the solid. Its owner is one over the box. Two spheres are
  disjoint or strictly nested.
- **Later wins.** A point inside disks and spheres belongs to the last feature, in list order, of
  the host prism (or background) and every cylinder and sphere that contains it. A cylinder or sphere
  that a later feature covers has no surface (it names no face).

**The exact complex.** `result.complex` is a `simcase.geometry_curved3d.CurvedComplex3D`. It holds:

- the prism complex's faces, with each disk cut out where a ring meets them;
- the cylinder side pieces (`<id>.side`, merged across slabs while both regions and the cylinder stay
  the same);
- the disk and annulus faces, carrying the host face's names plus `<id>.bottom` and `<id>.top`;
- the spheres (`<id>.surface`).

A curved face's minus side is its outside. `volume_of_region(name)` is exact, a + bπ pm³.
`evaluate3d` and `display_complex3d` return this complex, and `display_shapes3d` draws it
([below](#display-of-general-cylinders-and-spheres-slice-5-display)). Its interface:

| Attribute | Meaning |
|---|---|
| `faces` | `CurvedFace`s: `kind` (`plane`, `cylinder`, `sphere`), `provenance`, `minus`/`plus` (owners; `minus_region`, `plus_region` give region names, None for void or outside), `exterior`, `tag`, `area` (exact (a, b), a + bπ pm²), `sides` |
| `cells` | one `RegionCell` per region: `index`, `region`, `material`, `void`, `feature_index` (its first owner in feature order, −1 the background) |
| `faces[i].sides` | (minus, plus) as sets of `cells` indices, empty for the outside: the prism complex's face interface, so code written for it (Studio's mesh job) reads a curved complex unchanged |
| `region_names()` | the non-void regions in feature order, the background last, as the prism complex orders them |
| `volumes`, `volume_of_region(r)`, `volume_m3(r)` | exact region volumes (a, b), a + bπ pm³; `volume_m3` in m³ |
| `feature_volumes` | the exact volume each feature keeps, by feature index (−1 the background), as (a, b) for a + bπ pm³ (`Fraction`s) |
| `coarsened` | None when drawn at the full rule; else N, the cap under which every circle was drawn over the triangle budget (general route; see Size) |

**Sampling.** Each sampled surface is reported as `I-SURFACE-SAMPLED` at its feature.

**Lost volume.** (Only 3D: a 2D circle loses at most 2.55 % of its area, at 16 sides, and is reported as `I-CIRCLE-SIDES`.)
The mesh nodes lie on the surface and its faces are flat, so a cylinder or a sphere is smaller in the mesh
than drawn, and heat, charge or mass summed over it is short by as much. `W-CURVED-VOLUME` reports a body, or a hole, that
loses over 2 %, with an element size that is small enough; the builder shapes too. Where the answer loses more than the
volume the limit is lower: 1 % for a cylinder that a fluid flows through, whose flow loses twice as much, 1 % for a cylinder and
1.2 % for a sphere in which currents are induced (loss up to twice and 5/3 as much). The focal distance of a ball or a rod that
rays pass through loses a third and a half of it, so there the limit is 6 % and 4 %.
A bar (mechanics and piezoelectricity: a cylinder with nothing behind its side) is reported from 1 %: its bending and torsional stiffness lose twice the volume, its axial
stiffness and its mass as much as the volume, and the warning gives both.
A hollow bar is judged with its bore, which shrinks as well: its section can be right, or larger than drawn. A cylinder inside
more of the same (a solid block, a fluid, a conductor) keeps 2 %. In the other kinds a bore is not counted: a pipe around a
rod or a hollow conductor loses less than the warning says.
Where the solve curves the faces of a spherical hole ([finite-strain plasticity](mechanics_finite_plasticity3d.md)), the loss
is that of the curved faces: 3.0 % on 20 of them, 0.22 % on 80.

| Radius over element size | 0.9 or less | 1 | 2 | 3 | 5 |
|---|---|---|---|---|---|
| Sphere | 39.5 % | 12.7 % | 5.9 % | 3.4 % | 1.5 % |
| Cylinder | 7.5 % | 7.5 % | 1.9 % | 0.86 % | 0.48 % |

- **Cylinder sides.** meshloom's `builder.cylinder_side` samples each run of side pieces at
  h_s = the smaller region size on the two sides, with rings at the run's levels. There are m points
  per ring, m = 8·ceil(2πr/(8 h_s)), raised by meshloom where an interval is thin. The diagnostic
  gives m, the ring z levels (pm) and the sagitta bound r(1 − cos(π/m)).
- **Spheres.** `builder.sphere_patch` samples a sphere at frequency n = ceil(1.0515 r/h_s). The
  diagnostic gives n.
- **Thin nested gaps.** A sampled surface lies up to its sagitta inside the exact one, so with a thin
  gap the outer surface of a nested pair crossed the inner one, and meshloom refused the hand-off
  (`InvalidPLC`, `RecoveryError`). The pairs are a disk in its parent disk (per slab), a sphere in its
  parent sphere, and a sphere in its innermost cylinder. Each pair's least gap t is exact, counting
  the centre offset. Both surfaces are now sampled at s_p = min(h, 1.2 t), h the gap region's size,
  where that is below h_s: a side only in the runs that overlap the gap's z range. That is the size
  the estimate counts the gap at. The sagitta s_p²/(8R) ≤ 0.18 t²/R is then below t. The diagnostic's
  h_s is then s_p, marked as a thin nested gap's. Before sampling, the estimate refuses a gap too thin
  for the element limit. On every hand-off, prepare checks that each inner sampled point lies strictly
  inside the outer sampled surface's inradius cylinder or ball. That condition is sufficient, not
  necessary, and always holds for what the sampler produces. If it fails, prepare refuses with
  `E-3D-COMBINATION` at the inner feature ("cylinders 'a' and 'b' are t mm apart, closer than their
  sampling (sagitta mm) can keep apart"). Documents without a thin nested gap are sampled as before.
- **Common fields.** The diagnostic also carries the exact parameters (pm), h_s (pm), the sampler,
  `meshloom.__version__`, `kernel_version()` and the measured V5 deviation of the mesh nodes on the
  surface.
- **Locked triangles.** The triangles are locked (`locked_facets`): refinement adds no point on them.
- **Rings in planar facets.** The planar facets take the rings as their outer loops (disks and
  annuli) or as holes (the faces around a disk).
- **Not convex.** `cylinder_side` rotates consecutive rings by half a step, so the sampled side is
  not an m-gon prism. It is a stack of antiprisms, convex per band between two consecutive rings but
  not as a whole: for r 0.125–0.5 mm and 1–3 ring intervals, 832–14,272 sample points lie strictly
  outside some side triangle's plane (exact, 2026-11-29). G1c's sampled oracle therefore tests per
  band.

**Sizes and names.** Feature and background `element_size` give the region sizes. `mesh.controls`,
`selections` and `boundary_tags` are refused with a sampled surface until a later slice. Mesh faces
carry the provenance names above. `result.facet_faces[i]` holds the mesh faces of complex face i
(`face_of_facet` is the identity). Exterior faces are tagged as on the prism route. The estimate is
6.3 (Σ V_r/h_r³ + the prism complex's thin-layer term + the thin curved pieces' term + the sampled
surfaces' grading term), on the exact volumes, and is checked before the surfaces are sampled. The
grading term counts the elements a sampled surface forces. meshloom triangulates a locked sampled
surface at its own edge s and grades each side back up to that side's size. With #471's frozen
transition constants and h_f = s, the term is TRANSITION_FACE Σ A (1/s² − 1/h_side²) +
TRANSITION_EDGE Σ L (1/s − 1/h_side). It runs over every sampled surface (A its exact area) and every
side where s < h_side, and over each side run's two end rings (L their length). s is a side run's chord
2πr/m or a sphere's edge 1.0515 r/n, from the sampler's arithmetic without sampling. h_side is the size
the estimate gives the piece on that side: an annulus or shell at its gap, a disk or ball at its
diameter, elsewhere h. An off-centre gap is counted at its local thickness t = R − r − d cos θ, both
here and in the thin term, by closed-form integrals over the angle. Without this term, a 7 × 7 array
of vias at d/pitch 0.1 was estimated at 19,266 tetrahedra against 805,111 built; it is now 985,651.
Nested cylinders 0.01 mm apart meshed 1,465,302 tetrahedra before the count refused them; they are
now refused before meshing. `thermal.steady3d`
takes the route as `"meshloom"`, naming boundaries by tag, part or feature id, as on the builder
route.

**Refusals** (`E-3D-COMBINATION` at the later feature's `features[i]`): the contract's stems, and two
cases the contract allows but this slice does not take yet (decision 2026-11-29, a conservative
slice 5 rule, not the contract's meaning):

| Case | Message |
|---|---|
| a cylinder crossing a prism side | `cylinder '<a>' crosses the side <b>.<part> between z = <z0> and <z1> <unit>; a cylinder must lie inside or outside every side it spans` |
| a cylinder tangent to a prism side | `cylinder '<a>' touches <b>.<part> at one line; move it inside or away` |
| a cap partly on a face | `cap <a>.<bottom\|top> lies partly on <b>.<part>; a cap lies inside one face or on none` |
| two cylinders crossing | `cylinders '<a>' and '<b>' cross between z = <z0> and <z1> <unit>; they must be disjoint, nested or stacked cap to cap` |
| a sphere meeting a face or a cylinder | `sphere '<a>' touches or crosses <b>.<part>; a sphere lies strictly inside one region` |
| a sphere containing a prism or a cylinder | `sphere '<a>' contains '<b>'; stage 5 takes spheres inside one region only` |
| a prism wholly inside a disk (not taken yet) | `box '<b>' lies inside cylinder '<a>''s disk; a prism inside a cylinder is not taken yet` |
| a disk or sphere across the joint of two prisms of one region (not taken yet) | `cylinder '<a>' lies across the joint of '<b>' and '<c>', which share the region '<r>'; a cylinder across two prisms of one region is not taken yet` (and the same for a sphere) |
| a trapezoid or polygon extrude beside a general cylinder or sphere | `extrude '<name>' has a <trapezoid\|polygon> profile; beside a cylinder or sphere that meshloom's builder shapes do not cover, a 3d component takes only boxes, slab layers and rect extrudes` |
| a footprint stack beside a general cylinder or sphere (at the `layers` feature) | `layers '<name>' has footprint layers; beside a cylinder or sphere that meshloom's builder shapes do not cover, a 3d component takes only boxes, slab layers and rect extrudes` |

Footprint layers with other features stay refused (slice 5b). The H1 rounding check covers the
cylinder ends. Below-tolerance clearances are refused with the contract's `E-CONTRACT` sentence,
naming the later feature: a circle to a side, two circles, ring levels, and a sphere to a face, a
cylinder or another sphere.

## Display of general cylinders and spheres (slice 5-display)

`display_shapes3d` draws a component with cylinders or spheres in no builder shape as shape
`"general"`, from its exact `CurvedComplex3D`. It runs the checks of `geometry_curved3d.analyse`, not
`build_mesh3d`'s mesh checks (the mesher tolerance, rule H1 on cylinder ends, pieces too small to mesh;
Studio's check reports those in its `mesh` part while the shape forms), so it can draw what
`build_mesh3d` refuses. What `analyse` refuses it refuses in the same code, path and words (D7). Beyond
that it refuses exactly these, and raises nothing but `GeometryError`:

- in `build_mesh3d`'s code, path and words, what it cannot draw: a component whose every cell is void;
  two prism values that round to one double; a nested pair closer than the mesher tolerance (for it
  alone the display runs `build_mesh3d`'s pre-mesh checks and gives their first refusal);
- its own, `E-CONTRACT` at the component, its two counted limits (see Size): more than 200,000
  triangles with every circle at 12 sides or at the fewest its nesting needs; more than 16,000 sides
  raised by nesting on one planar face;
- its own, `E-CONTRACT` at the component: meshloom not installed; meshloom's compiled kernel not
  available; a planar face that meshloom's facet triangulation refuses both in absolute and in local
  coordinates (“face <names> cannot be triangulated for display in absolute or in local coordinates
  (<meshloom's words>)”, see Planar faces);
- its own, `E-CONTRACT` at the cylinder whose circle has the most sides on the face
  (`geometry.components.<c>.features[<i>]`; at the component for a face without a circle, which no
  document reaches today): a planar face that, drawn in doubles, has a triangle folded over: “cylinder '<name>' lies too far from the origin for its details in doubles: face <names> would be
  drawn folded. Move the geometry toward the origin or use a smaller length unit.”

So apart from its two counted limits and the last two refusals it draws every document `build_mesh3d` accepts. Its words equal
`build_mesh3d`'s when build has no earlier reason: build reads the mesh block first, so for a document
with a bad mesh option build names that and the display names its own reason. It meshes nothing.

- **Faces.** One `DisplayFace` per complex face, in the complex's order: display face i is complex
  face i, so the mesh's face ids (`result.facet_faces`) are the display's. `names` are the complex
  face's provenance; `minus` and `plus` are region names (a curved face's minus side is its outside);
  `area` is the exact face's area in m².
- **Planar faces.** Their exact polygons: straight edges exact, each circle (a disk, an annulus or a
  hole) the inscribed n-gon with n = min(256, max(48, ⌈2πr/ℓ⌉)), ℓ = diagonal / 200, as for the
  builder shapes, with one exception: the outer circle of a nested pair (decided on the exact pm
  integers: (r_o − r_i)² > dx² + dy², z ranges sharing a plane) takes at least the smallest n whose
  sagitta r_o (1 − cos(π/n)) is at most half the gap g = r_o − r_i − d (an exact lower bound of g,
  (R² − D) / (R + ⌊√D⌋ + 1) with R = r_o − r_i and D = dx² + dy², positive for every nested pair), on every face
  and section of its column, so that its n-gon clears the inner circle by at least g/2. That minimum
  wins over the size budget below. `build_mesh3d` refuses gaps below 3e-8 of the diagonal, and that n
  is about π √(r_o / g), so for any document it accepts it stays below about 12,900. A pair whose exact
  gap is below that tolerance (decided exactly) cannot be drawn: for it alone the display runs `build_mesh3d`'s pre-mesh checks and refuses
  with their first refusal, in their code, path and words. They are triangulated by meshloom's constrained Delaunay triangulation of a facet
  (`meshloom._core.triangulate_facet`, a private entry: the display of general cylinders and spheres
  needs meshloom's compiled kernel and is refused by name, `E-CONTRACT`, without it; the builder shapes'
  display does not). The triangulation takes the vertices' floats in m; where it refuses them because
  they cross (far from the origin floats round to the coordinate's spacing, 512 pm at 4e18 pm), the
  face is triangulated again from the same points taken relative to an exact integer origin, the middle
  of the face's extent, before they become floats; the vertices stay the absolute floats. Each planar
  face is then checked as drawn: every triangle's orientation on the drawn float vertices, decided
  exactly (a float determinant with its error bound, else exact rationals). A face with a triangle folded
  over is refused by name (see above): where the floats' spacing is coarser than a pair's clearance, the
  drawn n-gons cross and no drawing of them is correct. Only a triangle turned over refuses: a triangle
  that the floats' spacing collapses to zero area is drawn. Every vertex lies on the face's integer plane
  and circle vertices lie on their circle, to the floats' spacing at their coordinates (far from the
  origin the drawn vertices are rounded to it).
- **Curved faces.** A cylinder side piece is two rings of the same n-gon over its z range; a sphere is
  the geodesic grid of f = min(64, max(8, ⌈1.05 r/ℓ⌉)).
- **Size.** Before drawing, the display counts the triangles it will draw: a planar face V + 2H − 2
  (V loop vertices, H holes; its triangulation adds no point), a cylinder piece 2n, a sphere 20 f².
  Up to 200,000 (`geometry_display3d.DISPLAY_TRIANGLES`) the rules above hold. A component over it is
  drawn with fewer sides: every circle's n goes under one cap N, the largest in [12, 256] that brings
  the count within the budget (a nested pair's outer circle keeps the n it needs), and
  `Display3D.coarsened` is N (None when nothing is lowered). Spheres keep their f. Areas and volumes in
  the answer stay the exact ones, not the polygon's. A component still over the budget with every
  circle at 12 sides or at the fewest its nesting needs is refused (`E-CONTRACT`, at the component),
  naming the circle with the most sides and the pair that needs them. Such a component can be neither
  viewed nor meshed from Studio's form, although `build_mesh3d` meshes it (400 spheres of r 0.2 mm in
  10 × 10 × 1 mm: 512,012 triangles at the floor). The second counted limit: on one planar face the
  circles that nesting raises above the rule may have at most 16,000 sides in all
  (`geometry_display3d.NESTED_SIDES`); a face above it is refused, naming the face, the total and the
  largest. It counts sides and does not bound the drawing time, which grows faster than the points: a
  document whose near-wall pairs stay under it can take one to two minutes to draw, and one near-wall pair
  through several layers can be refused by the triangle budget (see [Limits](#limits)). A document with
  no raised circle is never touched by it. Measured on 4 layers with vias of r 0.2 mm at
  a 1 mm pitch: 100 vias are drawn at the full rule (72,642 triangles); 400 vias are drawn with
  N = 32 (194,442 triangles, 12.5 s instead of 24.2 s). The triangulation of a planar face of at least
  256 loop vertices is kept, by plane, exact loops and n, in a cache of at most 64 faces and 64 MB,
  guarded by a lock (Studio draws from a thread pool), so a second display of the same component
  (Studio's section requests) takes 0.3 s and 1.6 s.
- **Regions.** One `DisplayRegion` per region of the complex, with its exact volume (m³).
  `Display3D.feature_volumes` is the complex's `feature_volumes`: the exact volume each feature keeps,
  (a, b) for a + bπ pm³ by feature index, −1 the background. It is empty for the builder shapes.
- **Sections.** `section(axis, at)` is exact as for the builder shapes. A planar face is cut as a
  closed set, by the even-odd rule over its straight edges and circles: an edge lying on the plane is a
  segment of the outline, so both domain faces of every axis give their outline, as on the prism route. A region is listed where the closed plane meets
  it in a set of positive area, as on the prism route: a plane through its interior, a plane holding
  one of its faces (on an interface between two regions both are listed), and a plane on the domain
  boundary (the regions inside it). A plane tangent to a cylinder's side (x or y = c ± r) gives the
  one vertical line where it touches, a segment of zero width. A plane tangent to a cylinder or sphere meets it in a line or a
  point only, so the region is not listed there; the same holds for the builder shapes.

Studio draws these components with no change of its own apart from the check's coverage
([3D view](studio_3d.md#cylinders-and-spheres)).

## The meshloom hand-off

- **Coordinates (rule H1).** Each pm value k becomes `float(Fraction(k, 10**12))` metres,
  rounded once, so the points of an axis-aligned plane share one double and the plane
  stays exact; a derived rational point is rounded once too. The points of a sloped quad lie
  on two vertical lines, so the quad stays planar in doubles. Two distinct values of one axis
  that round to one double are refused, naming both; with extrudes, every 2D vertex counts,
  derived ones included, named by the smallest part name through it.
- **Facets.** Each face is one planar facet, outer loop first. Every point of the
  complex that lies on an axis-aligned edge of a facet is put into that edge, so two facets
  meet in whole edges or points and never overlap partly along a line; a sloped edge has no
  point inside it by construction. Each facet has its own tag
  (`f<i>`), which the result maps back to its tag and provenance.
- **Regions.** One exact interior point per bounded component (with sloped curves: the
  middle of the widest interval of a fine cell's mid-height line, checked inside after
  rounding), named by its region; an
  enclosed void gets `None` and is not meshed. A void that reaches the domain boundary is
  outside the mesh.
- **Sizes.** `h` is one size, or one per region.
- **Mesh faces.** Exterior faces come from the facet tags. Interior faces come from
  meshloom's `interfaces` and are assigned to their facet by exact equality of the
  axis-aligned plane and, when a plane holds several facets, an exact test of the face's
  centroid against each facet's polygon; a face on a sloped facet goes to the quad whose
  rounded base segment is nearest its centroid (within 1e-9 of the segment's length). `mesh.interfaces` is keyed by the sorted pair of
  region names, wound from the first to the second.
- **Errors.** meshloom's errors (`InvalidPLC`, `RecoveryError`, `RoundingError`,
  `RegionError`, `RefineError`, `MeshError`) are re-reported as
  `simcase.geometry_engine3d.Mesh3DError` with the provenance names and features of the
  facets the error names (`.cause`, `.facets`, `.provenance`).

The mesh carries meshloom's guarantees on the doubles galerkin receives: exact
`orient3d > 0` for every tetrahedron and the output contract of the
[3D validation plan](../meshine/validation3d.md).

## What it refuses

Code `E-3D-COMBINATION` at the feature's `features[i]`, with the contract's message stems:

- an `extrude` of a circle profile: `extrude '<name>' is not taken yet in a 3d component (an
  extruded circle is a cylinder); boxes, slab and footprint layers, rect, trapezoid and polygon
  extrudes, cylinders and spheres are`. A `cylinder` or `sphere` in no builder shape is taken on the general
  route ([slice 5](#general-cylinders-and-spheres-slice-5)). That list is not every combination:
  a trapezoid or polygon extrude beside a general cylinder or sphere is still refused
  ([above](#general-cylinders-and-spheres-slice-5));
- a cylinder crossing or touching a domain side, a sphere touching or crossing a domain face,
  and two spheres touching or crossing, with the contract's fixed stems (`cylinder '<a>'
  crosses the side domain.<s> between z = <z0> and <z1> <unit>; …`, `cylinder '<a>' touches
  domain.<s> at one line; …`, `sphere '<a>' touches or crosses domain.<s>; …`, `spheres '<a>'
  and '<b>' touch or cross; …`). The other stems are slice 5's ([above](#general-cylinders-and-spheres-slice-5));
- beside other features, a footprint with a feature other than rect, trapezoid or polygon:
  `layers '<name>': footprint '<fp>' has <type> '<f>'; beside other features a footprint layer
  takes rect, trapezoid and polygon features only`; with a segment: `… has segment '<f>';
  beside other features a footprint layer takes no segments yet`; with `finalize: "imprint"`:
  `… uses finalize "imprint"; beside other features a footprint layer takes "later_wins" only`;
- two values that round to one double: `<a> and <b> round to the same coordinate <x> m (<axis> =
  <u> <unit> and <w> <unit>)`, at the later feature. `<u>` and `<w>` are the two values as written,
  exact decimals in the component's unit (`p/q` for a value with no finite decimal). Each value is
  named by a part whose own value it is: a box or slab bound, a domain side, or a side of constant x
  for an x value. A vertex that no such side passes (a corner of sloped edges, or a point where a
  sloped edge crosses another) is named by the edges that meet there, joined with `/`; edges of
  constant other coordinate are left out of that list, and when one was left out it says where the
  vertex is: `<edges> at <edges>`, for example `B.e2/B.e3 and B.e3 at A.y1 round to the same
  coordinate 50000.0 m (x = 49999999999999997 pm and 49999999999999999 pm)`;
- `circle_segment_count` in `mesh.controls`: `mesh.controls: circle_segments on '<select>'
  is not taken for 3d surfaces yet; use size` (at `mesh.controls[i]`).

Before the hand-off, a piece of the arrangement below the mesher tolerance
(`MESHER_RELATIVE_TOLERANCE` = 3e-8 of the component's bounding-box diagonal, the contract's
[What the grid does not fix](geometry_document.md#internal-grid-1-pm-frozen)) is refused as the
parser refuses a whole feature, with `E-CONTRACT` at `geometry.components.<name>` and the same
sentence: `feature '<name>' is <size> pm across, <ratio> of the component's diagonal, below the
mesher tolerance 3e-08; it would vanish in the mesh. …`. The pieces are the distance from a 2D
vertex to a fine curve that does not end there (a short curve, or a thin neck between two
curves), the height of a slab that a meshed vertical face spans, and the width (2 area /
perimeter) of a meshed horizontal face; the later feature whose part bounds the piece is named.
The check runs after the rounding check.

A covered face strip is refused before the hand-off too, when the strips alone would take more
tetrahedra than `mesh.element_count_limit`. Where a feature's face ends inside a coplanar face of a
later feature (two boxes that overlap by a small offset, say), the provenance contract lists the
earlier feature on the covered part, so that part stays a separate face: a strip as wide as the
offset, which meshloom has to mesh at that width. A strip is a meshed axis-aligned face with a
coplanar neighbour sharing boundary with it, the same regions on each side, the same exterior flag
and tag and another provenance, and the narrower of the two (width 2 area / perimeter). Each costs
about 60 tetrahedra per length / width (area / width²): 60.6 to 77.9 measured on 13 face-overlap
documents on 2026-12-02, so 60 does not count more than the mesh has. Over the limit, `build_mesh3d`
and the estimate refuse with `E-MESH-ESTIMATE` at the later feature's `features[i]`: `component
'<c>': <n> face strips about <w> <unit> wide, <L> <unit> long in all, where feature '<a>' ends inside a
face of feature '<b>' (<faces>); meshing them takes about <T> tetrahedra (60 per length / width), over
the limit of <limit> (mesh.element_count_limit). Let the faces meet without a strip: align them, or
overlap by more`. Two boxes sharing a face with a 1e-3 mm overlap meshed for 254 s and were then
refused with `E-MESH-COUNT`; they are refused at once. Strips under the limit are meshed as before. Studio's builder check shows these words and suggests no element size, as no size makes the strips cheaper.
Sloped faces and the general cylinder and sphere route are not checked.

A component that holds only one `layers` feature keeps the `meshine.extrude` route
(`simcase.geometry_document.layer_stack`, unchanged) and is refused by `build_mesh3d`
(`E-CONTRACT`), and `em.cavity3d` documents keep their own route and results.

## Validation

Pre-registered checks, run by `tests/simcase/test_geometry_engine3d.py` (G1–G6, P1) and
`tests/simcase/test_geometry_cavity3d.py` (P4, P5).
The G1, P1, P4 and P5 measurements, which depend on the mesher, were repeated on 2026-12-06 on Linux x86-64 (Python 3.12, one BLAS thread), using meshloom 0.0.2 built from main `153f66c` (`_kernel.abi3.so` SHA-256 `8e2f2c69…`);
the other rows report the Linux measurements from 2026-11-27.

| ID | Case | Metric | Threshold | Measured |
|---|---|---|---|---|
| G1 | 200 seeded later-wins sets of at most 8 boxes on a 4 × 3 × 2 grid (mm), with touches, nesting, shared planes, boxes beyond the domain and void, at h = 0.25 grid unit; a brute-force oracle (the last box containing a point) | (a) tetrahedra whose exact centroid the oracle puts in another region; (b) relative region volume error | (a) 0; (b) ≤ 1e-12 | all 200: (a) 0; (b) at most 2.8e-16 (199 sets meshed, 496–12,664 tetrahedra; seed 69, one void box over a void background, has nothing to mesh and is refused by name) |
| G2 | G1 sets and E1 | faces under a provenance name off the part's exact surface; complex faces on a part's surface that do not list it; mesh area per name against the exact faces (1e-12); exterior faces not in exactly one tag | 0 | 0 |
| G3 | every mesh of the test file | V1 (exact orient3d ≤ 0 on the output doubles) and V2 of [validation3d](../meshine/validation3d.md) | 0; all hold | 0; all hold |
| G4 | E1 written in m, mm, µm and nm, h = 0.8 mm | SHA-256 of the canonical mesh arrays | identical | identical |
| G5 | E1, h = 0.8 mm, 3 fresh processes | SHA-256 | identical | identical |
| G6 | one document per refusal above | code, path, names in the message | 100% | 100% |
| P1 | E1 through meshloom and through `meshine.extrude`, against `refsol.thermal3d.layered_slab` (exact for P1) | max nodal \|T_h − T\|; relative error of the top heat rate | ≤ 1e-10; ≤ 1e-9 | below |
| P4 | E4 at h = 0.24, 0.12, 0.06 m through `galerkin.solve_cavity`, against `refsol.cavity.rectangular_cavity_modes` | relative k² error of the first cluster (the three modes at k² = 2π²), the maximum over the three | decreases with h; observed order ≥ 1.5; finest < 1e-2 | 1.5e-2, 1.9e-3, 3.8e-4; order 2.63; finest 3.8e-4 |
| P5 | E5 at h = 0.24, 0.12, 0.06 m through `galerkin.solve_material_cavity`, against `refsol.material_cavity.slab_loaded_cavity_modes` | relative k² error of the first four modes, ascending computed matched to ascending reference roots, the maximum over the four | decreases with h; observed order ≥ 1.5; finest < 2e-2 | 1.1e-2, 2.8e-3, 9.0e-4; order 1.77; finest 9.0e-4 |

E1 is three slab layers of thickness 1, 0.5 and 1 mm (z levels 0, 1, 1.5, 2.5 mm) with
k = 1, 0.01 and 1 W/(m K) over a 10 × 10 mm domain; T = 0 on `z0`, T = 1 on `z1`, sides
insulated; solved with `galerkin.solve_steady_heat_3d`.

P1, measured:

| Route | h (mm) | Tetrahedra | max \|T_h − T\| | top heat rate |
|---|---|---|---|---|
| meshloom | 0.8 | 4,891 | 1.6e-15 | 1.7e-15 |
| meshloom | 0.4 | 28,284 | 2.3e-15 | 1.4e-14 |
| `meshine.extrude` | 0.8 | 7,680 | 4.8e-15 | 8.8e-14 |
| `meshine.extrude` | 0.4 | 49,152 | 2.2e-15 | 2.1e-15 |

E4 and E5 are cavities written as geometry documents and meshed by `build_mesh3d`; the tests
call galerkin's public cavity solvers on the `Mesh3D` with every face PEC. E4 is one `3d`
component with the domain [0, 1]³ m, a vacuum background and no features. E5 adds a `box`
over z ∈ [0, 0.5] m with the full x and y extent, which is the region `slab` (ε_r = 4); the rest
is the region `background` (vacuum). The observed order is the least-squares slope of log e
against log h over the three sizes. The pairwise orders, the spurious-mode count (computed modes
more than 10% from every reference root) and the times are reported and not gated. The
reference roots of E5 are k²/π² = 0.6907, 0.6979, 0.6979, 1.0021, then 1.4625 twice.

P4 and P5, measured (one core; mesh and solve seconds, 2026-12-06):

| Case | h (m) | Nodes | Tetrahedra | Error | Spurious | Mesh (s) | Solve (s) |
|---|---|---|---|---|---|---|---|
| E4 | 0.24 | 243 | 682 | 1.5e-2 | 0 | 0.1 | 0.2 |
| E4 | 0.12 | 1,072 | 3,897 | 1.9e-3 | 0 | 0.5 | 0.4 |
| E4 | 0.06 | 5,867 | 26,122 | 3.8e-4 | 0 | 3.2 | 16 |
| E5 | 0.24 | 270 | 753 | 1.1e-2 | 0 | 0.1 | 0.3 |
| E5 | 0.12 | 1,145 | 4,197 | 2.8e-3 | 0 | 0.6 | 0.5 |
| E5 | 0.06 | 6,189 | 27,775 | 9.0e-4 | 0 | 4.0 | 14 |

The pairwise orders are 2.99 and 2.27 for P4, and 1.94 and 1.61 for P5.

Pull requests run G1 on 25 fixed seeds of the 200 (every eighth) in the source test parts;
`OPENPHYSICS_GEOMETRY3D_FULL=1` runs all 200, as the CI job `geometry3d-full` does on main
pushes and manual dispatch ([what CI runs](../../development.md#what-ci-runs)). P4 and P5 run
in that job only. Pull requests run a smoke test of E4 and E5 at h = 0.24 m, which checks only
that each case meshes and solves.

The slice 2 checks were registered on 2026-11-27 and 2026-11-29 and run in
`tests/simcase/test_geometry_engine3d_extrude.py`.
The G1-P and F mesher observations were repeated on 2026-12-04 on Debian 13 x86-64,
using meshloom 0.0.2 built from main `5caf77fcc` (`_kernel.abi3.so` SHA-256 `d0c2ed08…`).
The other rows report the Linux measurements from 2026-11-29.

| ID | Case | Metric | Threshold | Measured |
|---|---|---|---|---|
| G1-P | 200 seeded later-wins sets of at most 8 boxes, slab layers and rect, trapezoid and polygon extrudes on a 4 × 3 × 2 mm domain (profiles on a 0.5 mm grid), h = 0.25 mm; a brute-force oracle (exact point in polygon, the last prism wins) | (a) tetrahedra whose exact centroid the oracle puts in another region; (b) relative region volume error | (a) 0; (b) ≤ 1e-12 | (a) 0. 198 sets meshed, with 583 (seed 161) to 35,502 (seed 83) tetrahedra. (b) peaked at 3.9356e-15 (seed 139). A regression guard checks that seeds 15 and 141 are all void and refused by name. |
| G2, G3 | every G1-P mesh | provenance faces on their part's exact surface (sloped parts within 1e-12 of the diagonal); every complex face on a part's surface lists it; one tag per exterior face; V1, V2 | 0; all hold | 0; all hold |
| G6 | a circle profile; two derived coordinates that round to one double | code, path, both names | 100% | 100% |
| A4 | rect, trapezoid and polygon extrudes | part names; selectors on them | as listed above | as listed |
| F | 60 seeded sets of 2–3 polygon extrudes in pm with a T-junction (a vertex of one on another's sloped edge) and collinear sloped shared planes, each in a subprocess with a 120 s limit | a set passes if it meshes and keeps G1(a), G1(b), V1 and V2, or ends in a named `RoundingError`, or in the below-tolerance refusal before the hand-off; any other exception or a timeout fails it | ≥ 30 of 60 pass; no set meshes with a tetrahedron in another region, a volume error above 1e-12 or a V1/V2 failure (such a mesh fails the test whatever the count) | All 60 passed. The 55 meshes had a maximum relative volume error of 5.964e-15 (seed 51). The other five sets were refused below the tolerance. Regression guards pin those seeds (16, 41, 42, 46, 55), their piece-size range (0.097–0.30 pm) and seed 4's smallest piece (8.4 µm). Seed 4 previously failed with meshloom `RefineError` "subfacet … is degenerate in doubles". It has meshed since meshloom ea5ca8d9 began treating a facet point within rounding of a vertex as that vertex. The `seed4` test in `tests/meshloom/test_geometry_defects.py` covers this case. |
| T1 | every pinched cell of G1-P and F (42 cells) | the engine's smallest altitude against an independent DP in the test file (no engine code) and, for cells of at most 10 vertices, a brute-force enumeration of all triangulations | equal, exactly | Equal. A regression guard checks the 42 cells, including the 3 checked by brute force. |
| T2 | the same cells | every triangle's altitude at least 3e-8 of the diagonal, or the set ends in the below-tolerance refusal | 0 violations | 0; one set (F seed 55) is below and is refused |
| S1 | slice 1's 25 pull-request G1 seeds and E1 | complex and meshloom hand-off SHA-256 against main's record (`geometry3d_slice1_digests.json`) | identical | identical |

A first bound for pinched cells, no triangle thinner than the plan's smallest
vertex-to-curve distance, failed and was withdrawn: no triangulation on a cell's own
vertices can meet it in G1-P seed 175 (the best is 300 µm against 500 µm) and fuzz seeds 1,
24, 27 and 53. The optimum is 0.60–1.89 times that distance over the pinched sets. A regression guard checks both ends of this range. Pull
requests run 25 of the G1-P seeds; `geometry3d-full` runs all 200.

Slice 5b, pre-registered (2026-11-29), run by
`tests/simcase/test_geometry_engine3d_footprint.py`.
The G1-L and E-L measurements were repeated on 2026-12-06 with the kernel of slice 1's repeat (main `153f66c`);
the other rows report the Linux measurements from 2026-11-29.

| ID | Case | Metric | Threshold | Measured |
|---|---|---|---|---|
| G1-L | 200 seeded later-wins sets: one `layers` feature of 1–3 layers, at least one a footprint layer over a 2D footprint of 1–4 rect, trapezoid and polygon features whose `map` sometimes sends a region to null and sometimes merges two regions by material, with 1–5 boxes and extrudes before and after it; 4 × 3 × 2 mm, 0.5 mm grid, h = 0.25 mm; a brute-force oracle (the last entry wins; a footprint layer answers with the footprint's own 2D later-wins through `map`) | (a) tetrahedra whose exact centroid the oracle puts in another region; (b) relative region volume error | (a) 0; (b) ≤ 1e-12 | all 200: (a) 0; (b) at most 4.5e-15 (all 200 meshed, 2,295–53,288 tetrahedra) |
| G2, G3 | every G1-L mesh | as for G1-P | 0; all hold | 0; all hold |
| G6 | a circle, a path with an arc, a segment and `finalize: "imprint"` in a footprint beside other features | code, path, names | 100% | 100% |
| S1 | slice 1's 25 pull-request G1 seeds and E1; the 25 pull-request G1-P seeds | complex and hand-off SHA-256 against main's records (`geometry3d_slice1_digests.json`, `geometry3d_slice2_digests.json`) | identical | identical |
| E-L | a lone stack of three footprint layers whose regions map to one material per layer, which is E1, through meshloom and on the extrude route, against `refsol.thermal3d.layered_slab` | max nodal \|T_h − T\|; relative error of the top heat rate | ≤ 1e-10; ≤ 1e-9 | below |

E-L, measured:

| Route | h (mm) | Tetrahedra | max \|T_h − T\| | top heat rate |
|---|---|---|---|---|
| meshloom | 0.8 | 4,891 | 1.6e-15 | 1.7e-15 |
| meshloom | 0.4 | 28,284 | 2.3e-15 | 1.4e-14 |
| `meshine.extrude` | 0.8 | 9,600 | 2.3e-15 | 1.3e-14 |
| `meshine.extrude` | 0.4 | 59,424 | 1.5e-15 | 2.3e-16 |

E-L2, reported only: the same stack with the core layer mapping the pad (4 × 4 mm) to k = 1 and
the rest to k = 0.01. It has no closed form; the top heat rates of the two routes differ by
2.5e-2, 5.3e-3 and 6.2e-3 (relative) at h = 0.8, 0.6 and 0.4 mm, so the difference does not
shrink monotonically. E-L and E-L2 call
`galerkin.solve_steady_heat_3d` as P1 does, because `thermal.steady3d` refuses a lone
footprint stack. Pull requests run 25 of the G1-L seeds; `geometry3d-full` runs all 200.

Slice 3, pre-registered with the adopted design (2026-11-27), run by
`tests/simcase/test_geometry_engine3d_curved.py`; C1, C4, C5 and C11 are the
[3D validation plan](../meshine/validation3d.md)'s cases written as documents (in m).
G7–G10 were measured again on 2026-12-06 with the kernel of slice 1's repeat (main `153f66c`);
the other rows report the Linux measurements from 2026-11-27.

| ID | Case | Metric | Threshold | Measured |
|---|---|---|---|---|
| G7 | C4 at h 0.2, 0.1; C5 at 0.24, 0.12; C11 at 0.2, 0.1, against `generate3d(**builder.<fn>(...))` | nodes, connectivity, regions; faces per renamed tag | bitwise identical | identical (2,260–26,445 tetrahedra) |
| G8 | C4 (r = 0.3 through [−1,1]² × [0,1]) at h 0.2, 0.1, 0.05 | e_V = \|V_via − πr²L\| / πr²L; least-squares slope against the ring chord s = 2πr/m | slope ≥ 1.8; e_V(finest) ≤ 5e-3 | slope 1.99; e_V 1.9e-2, 8.6e-3, 3.1e-3 (m = 16, 24, 40) |
| G9 | C1 (unit ball) at h 0.2, 0.1, 0.05 | e = \|ΣV − 4π/3\| / (4π/3) (V6); slope against h | slope ≥ 1.8; e(0.05) ≤ 1.5e-3 | slope 1.87; e 1.5e-2, 4.6e-3, 1.1e-3 |
| G10 | G7's meshes | V5's δ on every node of a curved surface, against the document's exact parameters in pm | ≤ 1e-15 | at most 1.9e-16 |
| G2, G3 | G7's meshes | provenance faces on their parts (curved within 1e-12 of the diagonal); one tag per exterior face; V1, V2 | 0; all hold | 0; all hold |
| G6 | one document per stem that builder shapes can meet, and per staged configuration | code, path, names | 100% | 100% |
| S1 | slice 1's 25 pull-request G1 seeds and E1 | complex and mesh SHA-256 against main a5c61f8 | identical | identical |

G8 and G9 run on main pushes and manual dispatch only (`geometry3d-full`).

Slice 5, pre-registered (2026-11-29, fixed before measuring), run by
`tests/simcase/test_geometry_curved3d.py`.

G1c's generator (`g1c_case(seed)`):

- It starts from slice 1's box sets, `g1_case(seed)`.
- With `random.Random(1_000_000 + seed)` it adds 1–3 cylinders, each at a random place in the feature
  list: centre on a 1/8 mm lattice, r in {1/8 … 6/8} mm, zmin < zmax from {0, 0.5, 1, 1.5, 2} mm,
  void with probability 0.1. With probability 0.25 a draw stacks an accepted cylinder's disk on its
  cap.
- With probability 0.5 it adds one sphere: r in {1/8 … 4/8} mm.
- A draw is kept only if an independent predicate in the test (exact rectangle, disk and sphere tests)
  allows it, up to 50 draws.
- Over the 200 sets: 49, 72 and 79 sets with 1, 2 and 3 cylinders; 107 with a sphere; 105 with a
  stack; 2 with nesting; 122 with a ring; 35 with a void cylinder or sphere.

G1c, G10, P6 and X1 were measured again on 2026-12-06 with the kernel of slice 1's repeat (main `153f66c`);
the other rows report the Linux measurements from 2026-11-29.

| ID | Case | Metric | Threshold | Measured |
|---|---|---|---|---|
| G1c (a) | 200 G1c sets at h = 0.25 mm; oracle: the last feature containing the exact centroid (exact point-in-box, -disk and -ball) | tetrahedra in another region, except in the band of a curved surface (a cylinder within its z range with r cos(π/m) ≤ ρ ≤ r, a sphere between the sampled polyhedron's inradius and r, and only between the two regions that surface separates); caps and planar faces have no band | 0 | 0 on all 200 (678–16,573 tetrahedra); 23 tetrahedra in bands in all |
| G1c (a2) | the same, with every disk replaced by its sampled solid and every sphere by its polyhedron (exact half-space tests, per convex piece: a sphere's polyhedron, and each band between two consecutive rings of a side, the convex hull of the two rings) | tetrahedra in another region; exact convexity of every piece | 0; all convex | 0; all convex |
| G1c (b1) | the same | \|V_mesh − V_exact\| per non-void region over Σ 2πr²(1 − cos(π/m)) L over its cylinders + Σ 4πr²(r − ρ_in) over its spheres + 1e-12 V_domain | ≤ 1 | at most 0.64 |
| G1c (b2) | the same | \|V_mesh − V_poly\| / V_domain per non-void region, V_poly the exact volume with each disk and sphere replaced by its sampled solid | ≤ 1e-12 | at most 4.1e-16 |
| G2, G3, G10 | every G1c mesh and the slice 5 configurations below | provenance faces on their parts (curved within 1e-12 of the diagonal); complex faces list the parts they lie on; mesh area per planar name against the exact faces with each disk replaced by its ring polygon (1e-12); one tag per exterior face; V1, V2; V5 δ on every curved-surface node | 0; all hold; ≤ 1e-15 | 0; all hold; at most 1.5e-16 |
| G6 | one document per slice 5 refusal (the table above) | code, path, names | 100% | 100% |
| P6 (main) | coax E6 in m: a = 0.5 (void), b = 0.75, c = 1 over z ∈ [0, 1], k1 = 1 on (a, b), k2 = 4 on (b, c), T = 301 K inside, 300 K outside, caps insulated; Q = 2πLΔT / (ln(b/a)/k1 + ln(c/b)/k2) = 13.1617 W; h 0.2, 0.1, 0.05 | e_Q(0.05); slope of e_Q against the inner ring chord s = 2πa/m | ≤ 1e-2; ≥ 1.5 | e_Q 6.55e-3, 2.80e-3, 8.12e-4 (m = 16, 32, 64; 1,992–96,491 tetrahedra); slope 1.51 |
| X1 (reported) | a copper via (r 0.3 m, k 100) through two slab layers (k 1 and 10, 0.5 m each) over [−1, 1]², T 300 K on `z0`, 301 K on `z1`, h 0.1: `meshine.extrude` of a footprint with the circle (n = m) against this route | relative difference of Q | not gated | 1.96e-3 (37.0511 W, 45,000 tetrahedra; 37.1236 W, 24,800 tetrahedra; m = 24) |

Slice 1's and slice 3's checks (G1–G10, S1, P1–P5) are unchanged.

The configurations slice 5 adds are each meshed and checked like a G1c set:

- several cylinders;
- a box top inside a cylinder, which makes a ring;
- a cylinder hidden in one slab by a later box;
- coax;
- two cylinders stacked cap to cap, of two regions and of one;
- spheres among boxes;
- a sphere inside a cylinder;
- a void cylinder capped inside a box.

Pull requests run the 25 G1c seeds range(0, 200, 8) and the configuration and refusal tests;
`geometry3d-full` runs all 200 seeds, P6 and X1.

Slice 5-display, pre-registered (2026-11-29), run by
`tests/simcase/test_geometry_display3d_curved.py`, `tests/simcase/test_studio_model3d_curved_agreement.py`
and `tests/simcase/test_studio_model3d_coverage_general.py`. Two checks were re-registered after a result,
through recorded decisions; the first registrations are listed failed.

| ID | Case | Metric | Threshold | Measured (Linux, 2026-11-29) |
|---|---|---|---|---|
| D1 (first registration) | Studio's check, display, mesh estimate, mesh and run on the four W5 documents and G1c seeds 0, 8, 16 | all accept, or all refuse with the same code, path and words | 7/7 | failed by definition: the two W5 documents without a mesh block are checked ok while the estimate refuses (decision 2026-11-29-openphysics-geometry-stage5-slice5-display-d1-after-result) |
| D1′ | the same seven; for a document without a mesh block the check's `mesh` part is its answer for meshing, its path compared at the engine refusal (Studio's estimate and mesh replies carry none) | as D1 | 7/7 | 7/7 (PR: mesh and run on seed 0; main: all seven) |
| D2 | G1c PR seeds (25) | mesh provenance triangles not in exactly one display face whose names equal the triangle's provenance | 0 | 0 |
| D3 | the same | display face area against the exact face area; region volume against `volume_m3` (relative) | ≤ 1e-15 | at most 1.76e-16; n-gon area deficit reported: at most 2.85e-3 |
| D4 | the same | planar vertices off their integer plane; curved and circle vertices off their exact surface by more than 1e-12 ℓ | 0 | 0 |
| D5 (first registration) | 3 seeded planes per axis per G1c PR seed | segment ends off the exact intersection; section regions against the oracle at 200 seeded points | 0; equal | 0; failed on 8 of 225 planes: the random points miss small real regions |
| D5′ | the same planes; oracle points plus a witness at each cut cylinder's or sphere's centre and in each cut box (decision 2026-11-29-openphysics-geometry-stage5-slice5-display-d5-after-result); and near-tangent and tangent planes | as D5 | 0; equal | 0; equal on 225 planes and the 6 tangent cases (a closed-extent rule listed a region at a tangent plane before the fix) |
| D6 | C1, C4, C5, C11 | SHA-256 of `display_shapes3d` against main c358762 | identical | identical |
| D7 | the 11 slice 5 refusal documents | `display_shapes3d` and `build_mesh3d` refuse with the same code, path and words | 100% | 100% |
| D5-L (review fix D-6) | the 25 G1c PR seeds, a plane on every feature coordinate of every axis (box bounds, cylinder z ends, centres and centre ± r, sphere centres and centre ± r, both domain faces): 591 planes | section regions against an exact oracle (each feature's one-sided limit on the plane from either side inside the domain, later wins, at the witnesses of the plane's breakpoint grid); and, for regions with no curved face, against the prism route's regions on the base complex | 0; equal | 0 on 591 planes; equal |
| D-9 (review fix) | the 25 G1c PR seeds at both domain faces of every axis (150 planes) | (a) the intervals each display planar face without a circle covers, against the prism route's rule on its base face; (b) segment ends that meet no other segment's end or interior (1e-12 ℓ) | 0; 0 | 0; 0 |
| D-7 (nested disks) | 200 seeded documents: an outer cylinder r_o ∈ [0.3, 1] mm and an inner one r_i ∈ [0.05, 0.3 r_o] at a gap log-uniform in [3e-8 diagonal, 1e-3 r_o], toward a chord midpoint (100) or at random (100), over the full z range or half of it; the gap/r decades 1e-1 … 1e-6; a 2 mm outer and 0.2 mm inner circle 1e-4 mm apart | every document `build_mesh3d`'s pre-mesh path accepts is drawn: exceptions; inner ring vertices not strictly inside the outer polygon (exact orientation test); ring vertices off their circle (1e-12 ℓ) | 0; 0; 0 | 200 of 200 accepted and drawn (108 raised before the fix); 0; 0; the largest n 5,104 (7,224 with the exact rule and the g/2 margin) |
| D-11 (review fix) | 4 slab layers with vias of r 0.2 mm at a 1 mm pitch (100 and 400 vias); 400 spheres of r 0.2 mm; G1c seeds 8, 16 and 24 with the budget set midway between their drawing at the floor and at the full rule | drawn triangles against the budget and the estimate; D2 (names and face ids), D3 (the exact areas and volumes the display carries) and D4 (the drawn vertices) on the coarsened displays | 100 vias at the full rule; 400 vias coarsened within 200,000; the spheres refused; D2–D4 as registered | 72,642 at n 48; 194,442 at N 32, equal to the estimate; refused at 512,012; D2–D4 hold |
| D-14 (review fix) | a cylinder 1 pm from a box side; a sliver below the tolerance between two boxes; a builder via 1 pm from the domain side; a cylinder end and a prism value that round to one double; two prism values that round to one double; every cell void | `build_mesh3d` refuses each; the display draws the first four and refuses the last two with `build_mesh3d`'s code, path and words; no other exception (also over the D-7 search) | as stated | as stated (the rounding pair crashed with “the facet's outer loop is collinear” and the all-void component drew nothing before) |
| N1 (nested pairs) | 300 frozen nested pairs (150 in 4 × 3 × 2 mm, 150 in a 4 × 4 via array), gap log-uniform in [1e-4 pm, 1e-3 r_o], the triangle budget lowered in every second one (all 300 with `OPENPHYSICS_GEOMETRY3D_FULL=1`, every 5th without) | exceptions other than `GeometryError`; display refusals that are not `build_mesh3d`'s (same code, path and words) or a named display limit; inner ring vertices not strictly inside the outer polygon | 0; 0; 0 | 0; 0; 0 (55 drawn, 6 coarsened, the largest n 6,791; 245 refused in `build_mesh3d`'s words) |
| N2 (face bound) | the D-7 and D-11 sets and the 25 G1c PR seeds without a raised circle (all of D-7 with `OPENPHYSICS_GEOMETRY3D_FULL=1`, every 8th without); 8 and 16 near-wall pairs on one face; one pair at the tolerance through 12 layers | arrays against those recorded before the face bound; the face bound's words and numbers against the n map; the triangle budget's words | identical; as stated; as stated | identical; refused at 30,784 and 43,536 raised sides in 0.01 s (88.7 s and 121.9 s to draw before); refused by the triangle budget |
| N3 (face cache) | four threads on the face cache with a thread switch forced between the cache's `get` and `move_to_end`; 160 MB of faces drawn | exceptions; bytes held | 0; ≤ 64 MB | 0; ≤ 64 MB |
| Coverage | Studio's check of C4 and C11 against main; general documents (a box with a later cylinder, a box covered by a later box beside a sphere) | coverage JSON identical to main; exact owned and body volumes; full, partial and none met | identical; 1e-15 | identical; as stated |

### Stored references (slice 6)

Two cases have a stored reference with its own mesh and solve. The mesh comes from Gmsh (4.15.2,
GPL-2.0-or-later), started as a separate process by `gmshio.gmsh_command()` and never imported by the
generator. The solve is
scikit-fem 12.0.2 (BSD-3-Clause). The records are in `tests/simcase/reference_values/skfem/`, written
by `studies/geometry3d_slice6_reference_values.py`. `tests/simcase/test_reference_geometry3d_slice6.py`
reads them and imports no reference tool. Each value is extrapolated by Richardson at ratio 2
(trusted order 1.0 to 4.5) and carries an error estimate e_R. The threshold is max(3 e_R, the design
value), and a quantity gates a tier only if 3 e_R is at most the design value.

| Case | Quantity | Extrapolated reference (from h = 0.2, 0.1, 0.05 m) | Ours: relative error at h = 0.2, 0.1, 0.05 m | Threshold | Result |
|---|---|---|---|---|---|
| HS1: a 0.6 m box via (k 100) through a 1 m slab (k 1) under a 0.2 m spreader (k 400), 2 m × 2 m; 300 K on z0, 301 K on z1 | Q, the heat rate through z1 | 38.452068 W (order 1.62, e_R 8.9e-5) | 5.5e-3, 2.1e-3, 8.4e-4 (order 1.36) | 5e-2 at 0.2 (pull requests, a regression guard); 1e-2 at 0.05, monotone, order ≥ 1.0 (main) | pass |
| HS1 with 1e3 W/m³ in the via, 300 K on z0 | Tm, the mean temperature rise over the via | 3.0829054 K (order 1.61, e_R 1.2e-5) | 8.6e-3, 2.8e-3, 8.3e-4 (order 1.69) | as Q | pass |
| the same | ΔT_max, the largest rise | 4.555087 K (order 1.61, e_R 1.2e-4) | 5.5e-4, 7.7e-4, 8.0e-5 | every level ≤ 1e-2 (a regression guard) | the registered monotonicity and order FAILED; the guard holds |
| C9: [0,1]³ with the block [0.25,0.75]² × [0,0.5] at εr 4, PEC | the first four k² | two levels only (0.12, 0.06 m) | not compared | none | cannot gate |

- **ΔT_max** was registered with Q's gates. On the main tier its error rose between 0.2 and 0.1 m
  (order −0.49), the two levels above the reference's resolution. All three signed errors are
  negative, and the maximum's node moves between levels. Our reading, not a proven mechanism: a P1
  nodal maximum is a sampled quantity, while the reference's P2 sequence is monotone. The
  thresholds were not changed. ΔT_max became a regression guard, and Tm was registered fresh before
  any value of ours was computed for it.
- **C9** cannot gate. h = 0.03 m (the registered finest level) was not run: it was predicted to need
  31–40 GB of factor memory on a 16 GB machine. The first attempt (COLAMD) was stopped unfinished at
  about 20 min and 4.3 GB. The fallback h = 0.04 m (79,067 unknowns) was stopped by the 80 % memory
  rule at 13,331 MB. Two levels give no extrapolation, and 3 e_R (7.1e-2 to 7.6e-2) is above every
  design value. A third level needs a larger machine, estimated at 45–55 GB for 0.03 m, or a
  reference that does not need a full sparse factor.
- The **linear solves** of HS1 stop on a normwise backward error of at most 1e-12, with the final
  true relative residual within 10 times its rounding level. That criterion replaced "true relative
  residual ≤ 1e-12", which float64 cannot certify for HS1-T at 0.05 m (rounding level 1.08e-11).
- The main tier runs with `OPENPHYSICS_GEOMETRY3D_FULL=1` on Linux only, in CI as a step of the
  main-only job `geometry3d-full-curved-builders` on main pushes and manual dispatch. Pull requests
  check 5e-2 at h = 0.2 m only, so a change the main tier catches (such as a 1 % move of a stored
  reference) passes a pull request's run and fails the next main-only run.
- The gates do not detect a lateral misplacement of the via by up to 0.2 m (a third of its width): Q,
  Tm and ΔT_max barely change. A vertical one is caught, by Q and by the counted z0 heat rate.
- A record re-forged consistently (a level changed, its order, extrapolation, e_R and hashes recomputed)
  passes every test as long as its extrapolated value stays within the gates. Measured on 2026-12-01 by
  scaling each stored extrapolated value against our cached results: a move of about 0.2 % or more in Q
  or Tm (Q also at −0.1 %), or of 1 % in ΔT_max, fails the main tier; a 5 % move fails the
  pull-request tier in one direction only (Q and ΔT_max lower, Tm higher). Only the generator's compare
  mode, which regenerates and diffs the record, catches smaller moves, and no job runs it automatically.

## Limits

- Experimental. The mesh's quality is meshloom's, whose version 1 is accepted as graded on main `42233693` and whose later
  changes are not graded ([acceptance record](../meshloom/acceptance.md)).
- The estimate with general cylinders and spheres is high for some shapes. The figures below are
  built / estimate measured on its test sets (2026-11-29 to 2026-12-01, kernel built from main
  f3af49fd; the band sets and G1c/141 and G1c/69 measured again on 2026-12-06 with the kernel of
  main `153f66c`, the same to the digits shown; the independent check's values below were not
  repeated); on those sets it is never low by more than 2×, and other documents can lie lower than
  these ranges:
  - Arrays and concentric cylinders: 0.81–0.91.
  - Concentric spheres: 0.60–0.62. The sampled triangles' mean edge is 1.144 times the estimate's
    1.0515 r/n (measured for n = 2–88), so the grading term counts the sphere finer than it is.
  - Off-centre nested pairs: disks 0.56–0.62 and spheres 0.50–0.51 at gaps 0.02–0.05 mm. A 3 × 3
    array of off-centre pairs, gap 0.035–0.065 mm, measured 0.46. The sampler samples both surfaces of
    a pair at the least gap's size all round, while the estimate counts the gap at its local
    thickness.
  - Small documents where the grading term dominates: of G1c's sets at h 0.25 mm with r 0.125 mm,
    the eight most affected measured 0.33–0.73. The lowest are G1c/141 at 1,342 / 4,126 = 0.33 (before
    the term it was 2.8× low) and G1c/69 at 678 / 1,618 = 0.42.
  - Outside these sets, an independent check (2026-12-01) measured off-centre arrays at 0.429 and
    0.419, off-centre spheres at 0.497 and centred disks at h 0.5 mm at 0.695.
  - So for any of these shapes `E-MESH-ESTIMATE` can refuse a document whose mesh would fit. Raising
    `mesh.element_count_limit` lets it mesh, and the built mesh is still checked against the limit
    after meshing (`E-MESH-COUNT`).
- The complex keeps no face between cells of one region, so the mesh does not conform to a
  feature merged into another feature's region. A named region selection that selects part of
  such a region (`{"feature": ...}` of the merged box) picks the tetrahedra whose centroid lies
  in it, which is inexact: a 2 × 3 × 1 mm box merged into a layer's region at 0.8 mm gets 165
  tetrahedra, 36 of them across its sides, and 5.03e-2 more volume than the box
  (`tests/simcase/test_thermal3d_region_keys.py` pins it). A heat source key refuses such a split.
- `I-THIN-LAYER` (info) names each meshed region with fewer than two elements through its
  thickness: on the meshloom route t over the median tetrahedron extent along that axis, on the
  extrude route the exact sub-layer count. With general cylinders and spheres the region's box also
  counts their exact extents (centre ± r). Card 1 at 40, 20 and 10 µm names `SiO2` and `via` (about
  one element through the 10 µm oxide, where the Tmax rise is 4–9 % low,
  [3D steady heat](thermal_steady3d.md)); with both
  controlled to 3.4 µm it names none. Its hint names what acts on the route: a smaller
  `mesh.controls` `element_size` here, and on a component that holds only a `layers` feature, which
  takes no control, `mesh.element_size` or the feature's `element_size` at most half the thickness
  (the message gives the number); following either removes the report. The thickness is the smallest extent of the region's
  axis-aligned bounding box, so a region thin only in part (an L-shape, a shell) or thin along a
  direction that is not an axis is not detected. It is an aid, not a resolution guarantee
  (`tests/simcase/test_mesh3d_thin_layer.py`).
- Boxes, slab layers, footprint layers of rect, trapezoid and polygon footprints, extrudes of
  straight-edged profiles, z cylinders and spheres. Footprint layers alone take the extrude route
  (`display_complex3d` refuses them; `thermal.steady3d` refuses a lone footprint stack). An extruded
  circle is refused (it is a cylinder). The builder shapes take one element
  size; the general route takes feature and background sizes, but no `mesh.controls`,
  `selections` or `boundary_tags` with a sampled surface yet.
- Not taken yet on the general route (slice 5's conservative rule, decision 2026-11-29; the contract
  allows them): a prism wholly inside a cylinder's disk, and a disk or sphere across the joint of two
  prisms of one region. A cylinder covered by a later feature in the slabs beside one of its caps
  names no face at that cap.
- Beside a general cylinder or sphere only rect extrudes are taken; trapezoid and polygon extrudes
  are refused by name (sloped sides beside a curved shape are a later slice). Rect extrudes with
  curved shapes are checked by hand cases only: G1c's generator has no extrudes.
- Footprint layers beside a general cylinder or sphere are refused by name (slice 5b's stacks are
  checked beside boxes, slab layers and extrudes only).
- A vertex of one profile on the sloped edge of another (a T-junction) is exact in the
  complex but not in doubles: meshloom may refuse such a set with `RoundingError`, re-reported
  with the provenance of the facets involved (check F under [validation](#validation)). None of
  the 60 fuzz sets does on main f3af49fd (2026-11-29): all of them mesh or are refused below the
  tolerance.
- Builder shapes have no exact complex: `evaluate3d` and `display_complex3d` refuse them by name,
  and the 3D view draws them from `display_shapes3d`'s display shape. General curved components
  have their exact `CurvedComplex3D` (`evaluate3d`, `display_complex3d`, `result.complex`), which
  `display_shapes3d` draws.
- Both are drawn for display: the drawn rings and spheres are the display rule's n-gons and grids,
  not the mesh's sampling. A planar face whose circles lie closer together than the display n-gons'
  sagitta could not be triangulated; none occurred in the checks below.
- The display's face bound (`NESTED_SIDES`, 16,000 raised sides per planar face) counts sides; it
  does not bound the drawing time. A document whose near-wall nested pairs stay under it can take one
  to two minutes to draw, and one near-wall pair through several layers can be refused by the triangle
  budget, since each layer's faces repeat its raised circle (one pair at 1.01 times the tolerance
  through 12 layers is refused so). Measured on 2026-12-01, one process on a 2.1 GHz Xeon:

  | Case | 4,000 raised sides | 8,000 | 16,000 |
  | --- | --- | --- | --- |
  | one face: a rectangle with one raised hole | 0.31 s | 1.09 s | 3.18 s |
  | the same with two raised holes | 2.86 s | 11.07 s | 44.22 s |
  | the same with sixteen raised holes | 0.93 s | 3.25 s | 13.22 s |

  | Document (2 × 1 × 1 mm, two pairs of r 0.45 and 0.1 mm at a 75 pm gap, n 7,696 each, 15,392 raised sides on a face) | Triangles | Time |
  | --- | --- | --- |
  | no layers | 92,988 | 85.8 s |
  | two layers | 139,178 | 121.6 s |

  The check that a drawn planar face has no triangle folded over (see Planar faces) took 0.8 to 1.8 ms
  on faces of 16,004 to 16,034 triangles (2026-12-01, with other runs on the machine), against seconds
  to draw them.

- One size per region, plus [distance gradings](#distance-grading) from region selections with
  axis-aligned sides; no sizes on surfaces yet, and no grading from a boundary selection, from a
  cell with a sloped side or in a component with a sampled surface.
- A `refinement_distance` shorter than about (`far` − `near`) / 0.33 makes the mesh little or no
  coarser ([above](#distance-grading)): the mesher coarsens at its own rate. The estimate counts
  such a grading at slope 0.33; built / estimate is 0.79–1.23 on the calibration set, 0.83–1.09 on
  its check set, and 1.22 on card 1 graded from its oxide (the estimate 18 % low).
- A selection thinner than about two `near` is not meshed at `near` inside it (the bound is
  2.27 `near`).
- **The estimate counts high on small and slender selections with steep gradings**, outside the
  0.67–1.5 band of the registered checks. Observed on 2026-12-01, built / estimate: seeded cubes two
  to three `near` wide 0.533–0.695 (9 of 12 under 0.67); a 1 × 1 × 60 µm rod 0.563; needles
  0.592–0.779. The consequence: `E-MESH-ESTIMATE` can refuse a document whose mesh would fit (one
  with a limit of 6,000 was refused at an estimate of about 6,656 and builds 3,554 tetrahedra, 59 %
  of the limit). Raise `mesh.element_count_limit` for such a document; the count is checked again
  after meshing. The constants are not refitted for these cases.
- `I-THIN-LAYER` measures the built mesh by the median over a region's tetrahedra. A layer refined
  only near a graded selection can lose its report while most of its area still has one element
  through it: card 1 reports `SiO2` and `via`; graded from the via at 1.5 / 40 / 200 µm it
  reports neither, although the oxide away from the via is meshed as before.
- The estimate sees a thin feature's grading only along the grid lines through it: around a
  small isolated thin box it counts low, and where two axes are thin at once it counts high.
- The estimate does not count slivers thinner than 1e-6 of the domain diagonal (it treats their
  two faces as one). Between the 3e-8 tolerance and that size, the two cases measured (two
  boxes as a strip and as a gap, the 862 pm cases below) now end at once with a meshloom
  `RefineError` naming the thin facet or the two close faces; a shape not measured there may
  still refine for minutes, and Studio's mesh job is cancellable.
- Pieces far thinner than the element size, though above the tolerance, may not mesh. Two
  boxes with a face offset by 862 pm (6e-8 of a 14.4 mm diagonal) at h = 0.8 mm did not mesh in
  600 s on 2026-11-27, where the same boxes without the offset mesh in about a second. meshloom
  now ends such an input at once with a `RefineError` naming the thin facet, or the two faces
  when they are close together with no facet joining them, when it would need more points than
  its cap; near the cap it can still refine for minutes ([meshloom
  limits](../meshloom/overview.md#limits)). Studio meshes in a separate, cancellable process.
- Faces and cells are listed per fine 2D cell and slab; the complex is an in-memory
  diagnostic structure, not a persisted format.
- Python: the complex is built in pure Python with exact rationals. A component with many
  prisms builds an arrangement that grows with the number of distinct planes and edges.

## Platform limits

Recorded from the report-only platform run 49446883313 and, after the fact, from the diagnostic run 49458319049,
which saved the drawn arrays of each platform; the test and what it compares are unchanged, so on macOS and
Windows it fails in report-only runs. N2's array comparison
(`tests/simcase/test_geometry_display3d_fixes.py::test_n2_documents_without_a_raised_circle_draw_their_recorded_arrays`)
draws 28 documents without `OPENPHYSICS_GEOMETRY3D_FULL`. On macOS-15, 10 of them draw different triangles from
Linux's (`vias-4`, `vias-10` and G1c seeds 8, 56, 72, 104, 144, 160, 168, 176); on Windows-2022, 9 (`vias-4`,
`vias-10` and seeds 8, 16, 56, 104, 160, 168, 176). In each of them the vertex and triangle counts equal Linux's,
the vertices differ by at most 4.8e-7 pm (8.9e-17 of the domain diagonal, the last bits of the coordinates),
and the triangles differ on some faces (37 faces on macOS, 85 on Windows). Four more documents (seed 48 on
macOS; seeds 72, 96 and 128 on Windows) differ only in those last bits, with the same triangles.
