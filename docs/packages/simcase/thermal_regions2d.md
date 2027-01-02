# Heat documents with material regions

[한국어](../../locales/ko/pages/packages/simcase/thermal_regions2d.md)

A `thermal.steady2d` or `thermal.transient2d` document whose `geometry` has
`background` or `shapes` describes several materials. It uses the same geometry as electromagnetic
documents: named shapes, each naming a material, drawn in order over a
background (later shapes cut earlier ones). Thermal properties come from the
`materials` table. The mesh follows every region boundary. The headless API and
CLI run these documents, and Studio validates, runs and shows them within its
region limits (see Limits below). Region documents are
[format 0.3](document_format.md): every value carries its unit and keys are registry
quantity names; a format 0.2 region document is refused by name (`E-FORMAT`).

Rectangle documents without `background`/`shapes` keep the
[original contract](thermal_steady2d.md) and its
[boundary extension](thermal_steady_boundary2d.md) unchanged.

## Example

The shipped example `thermal_regions` (`examples/simcase/thermal_regions.json`,
`simcase example thermal_regions`) is a steel plate with an embedded copper
heater in insulation, cooled at the bottom and by convection at the top:

```json
{
  "openphysics": "0.3",
  "name": "Heated steel plate in insulation",
  "geometry": {
    "length_unit": "mm",
    "depth": null,
    "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 20},
    "background": {"material": "insulation"},
    "shapes": [
      {"name": "plate", "type": "rect", "x": 5, "y": 5, "w": 30, "h": 6, "material": "steel"},
      {"name": "heater", "type": "circle", "cx": 20, "cy": 8, "r": 2, "material": "copper", "element_size": "0.5 mm"}
    ]
  },
  "materials": {
    "steel": {"thermal_conductivity": "45 W/(m K)", "source": "document value"},
    "copper": {"thermal_conductivity": "400 W/(m K)", "source": "document value"},
    "insulation": {"thermal_conductivity": "0.04 W/(m K)", "source": "document value"}
  },
  "physics": {"heat1": {
    "type": "thermal.steady2d",
    "heat_source_density": {"heater": "5000000 W/m^3"},
    "prescribed_temperature": {"bottom": "300 K"},
    "convection": {"top": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "295 K"}}
  }},
  "mesh": {"element_size": "2 mm", "minimum_angle": "28 deg"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```bash
simcase validate examples/simcase/thermal_regions.json
simcase run examples/simcase/thermal_regions.json -o heated_plate
```

## Example: a finned heat sink

The gaps between fins are void features (`"material": null`). Their border is the boundary `outer`, so one convection on
`outer` cools every fin side and the base between the fins; the outermost sides are `left` and `right`, the fin tips `top`.

```json
{
  "openphysics": "0.3",
  "name": "Heat sink with three fins",
  "geometry": {"version": 1, "components": {"sink": {
    "dimension": "2d", "length_unit": "mm", "depth": "60 mm",
    "domain": {"xmin": 0, "xmax": 26, "ymin": 0, "ymax": 30},
    "background": {"material": "physmat:aluminum"},
    "features": [
      {"name": "gap1", "type": "rect", "x": 2, "y": 5, "w": 10, "h": 25, "material": null},
      {"name": "gap2", "type": "rect", "x": 14, "y": 5, "w": 10, "h": 25, "material": null}]}}},
  "physics": {"heat": {
    "type": "thermal.steady2d",
    "inward_heat_flux": {"bottom": "5000 W/m^2"},
    "convection": {
      "outer": {"heat_transfer_coefficient": "25 W/(m^2 K)", "ambient_temperature": "25 degC"},
      "left": {"heat_transfer_coefficient": "25 W/(m^2 K)", "ambient_temperature": "25 degC"},
      "right": {"heat_transfer_coefficient": "25 W/(m^2 K)", "ambient_temperature": "25 degC"},
      "top": {"heat_transfer_coefficient": "25 W/(m^2 K)", "ambient_temperature": "25 degC"}}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

The base's underside is the hottest: 326.86 K (53.7 °C) for 7.8 W. Check it by hand with the fin equation. With
m = √(hP/(kA)) for a fin of perimeter P and section A, these fins are 97.7 % effective (convection at the tip included);
three fins, the base between them and its two edges give 326.77 K, 0.1 K less. For another sink, replace h by your
fan's or free convection's value: it decides the answer far more than k does.

## Input

- `geometry.length_unit`: the unit of the domain and shape numbers, which are plain
  numbers (as in every format 0.3 geometry); `geometry.depth`: a length such as
  `"40 mm"`, or `null` for results per metre of depth.
- `geometry.domain`: the rectangle; its four sides are the boundary tags
  `left`, `right`, `bottom`, `top`.
- `geometry.background`: `material` and optional `element_size` (a length such as
  `"0.5 mm"`). The background region is named `background`.
- `geometry.shapes`: list of `rect` (`x`, `y`, `w`, `h`), `circle` (`cx`, `cy`,
  `r`) or `polygon` (`points`, at least three `[x, y]`, not self-intersecting),
  each with a unique nonempty `name` (not `background`), a `material` and an
  optional `element_size`. No other keys are accepted. Shapes are clipped to the
  domain. A shape that lies outside the domain or is smaller than 1e-12 of the
  domain area is refused (electromagnetic documents drop it without a message in
  the run log). A shape that later shapes cover completely gets no triangles; the
  run log names it. Zero-area pieces left by clipping (where a shape only touches
  the domain or another shape from outside) are not meshed.
- `materials`: `{material name: {...}}` with `thermal_conductivity` > 0 (such as
  `"45 W/(m K)"`, required for every material used; steady and transient heat also read a
  [temperature table](thermal_conductivity_table.md)), `volumetric_heat_capacity` > 0
  (required by transient heat) and an optional `source` note. The table is shared with
  region mechanics and region electric conduction, so `youngs_modulus`, `poisson_ratio`,
  `linear_expansion_coefficient` and `electrical_conductivity` are accepted and checked
  when present. A property heat does not read is reported as `I-UNUSED-PROPERTY` (checked,
  not used). Every used local material must be defined here (`E-MATERIAL-UNKNOWN`,
  `E-PROPERTY-MISSING`). Unused materials are allowed.
- **Library materials (steady heat).** A region of a steady heat document may name a
  library material, `"physmat:<Name>"`, whose `thermal_conductivity` physmat gives as one
  constant: Si 148, SiO2 1.38, GaAs 55, Al2O3 35, Si3N4 20, Au 317 and Ag 429 W/(m K).
  These are **constant 300 K handbook values**: the conductivity does not follow the
  temperature. Where the temperature rise is large, write a local record with your own value
  (or a [temperature table](thermal_conductivity_table.md), which steady heat reads).
  The summary lists the value under the reference (`material physmat:Si: thermal_conductivity
  148 W/(m K) (physmat, constant 300 K handbook value)`). A library material whose
  conductivity physmat gives as a temperature model (Cu, Al) or not at all (vacuum,
  standard_air, …) is `E-PROPERTY-MISSING`, naming it; a record whose source states no
  temperature (Si3N4, Au, Ag) is also `I-DATUM-ASSUMED`. The sourced thermal and mechanical
  records (`"physmat:copper"`, `"physmat:fr4_through_thickness"`, …;
  [physmat](../physmat/overview.md#thermal-and-mechanical-records-sourced-29315-k)) give a constant
  at 293.15 K with its relative uncertainty, which the summary shows (`thermal_conductivity 396.9
  W/(m K) (physmat, constant at 293.15 K, relative uncertainty 1.0%)`); the same limits apply
  (no temperature law), and the result equals a local record with the same number typed in, bit for
  bit. A document that reads optics refuses these records (`E-CONTRACT`: no optical model). Transient heat reads no library
  material (it also needs `volumetric_heat_capacity`, which the library does not give).
- `physics.<name>`: `type`, `heat_source_density` (one quantity such as
  `"5e6 W/m^3"`, or `{region name: quantity}` with regions not listed at zero; an
  unknown region is `E-SELECTION-UNKNOWN`), `prescribed_temperature`,
  `inward_heat_flux` and `convection` (`heat_transfer_coefficient`,
  `ambient_temperature`) with the side rules of the rectangle documents (corner
  conflicts refused, a prescribed side or positive convection anchor required, no
  natural condition on a prescribed side). A steady document also takes `radiation`
  and `natural_convection`: see [Radiation and natural convection](#radiation-and-natural-convection). A side with no condition is insulated and
  reported once as `I-DEFAULT-BOUNDARY` at `physics.<name>.inward_heat_flux.<side>`.
  `thermal_conductivity` here is refused: it comes from `materials`. A [version 1
  geometry block](geometry_document.md) may name more boundaries, see
  [Named boundaries](#named-boundaries).
- `mesh`: `element_size` (a length, required) and `minimum_angle` (default `"28 deg"`,
  at most 33 degrees); `element_count_limit` (default 600000) refuses a mesh whose
  estimated element count is larger (`E-MESH-ESTIMATE`). `subdivision_count` is
  refused, and `grading`, which only `em.modes2d` reads, is not used and gives the warning
  `W-MESH-INPUT-UNUSED`. A version 1 block may add `mesh.controls`
  (`element_size`, `refinement_distance`, `circle_segment_count` on its selections).
- `study` `{"type": "single"}`; `results.plots` must be false. `results.mesh_check` (steady heat, not axisymmetric) solves
  the document again on a finer mesh: [Is the mesh fine enough?](mesh_check.md).

The reader records every default in `defaults_applied` and every value it read in
`resolved_inputs` (authored text, SI value and unit).

A source named for a region that does not survive meshing (fully covered by a
later shape) is refused when the document runs.

## Mesh and solve

Geometry and global/per-region element sizes first go to micrometres from the
document's exact values, as for electromagnetic documents: each shape number from
its picometre count, each size from its exact value.
meshine then performs constrained Delaunay refinement with the requested
minimum angle. Its canonical coordinates are converted directly to SI metres
for the heat solver, without a round trip through the document unit.
Every shape boundary is a chain of element edges, so each triangle lies in
one region. Curved boundaries are inscribed polygons: the meshed area of a
circle is smaller than pi r^2 by O(h^2). The meshed problem is passed to
`galerkin.thermal.solve_steady_heat` with conductivity and source mapped by
region name ([multimaterial](../galerkin/multimaterial.md)).

A circle that no later shape overlaps (including one lying wholly inside it) and
no other boundary touches keeps its nodes on the exact circle. Any other circle
is meshed as a polygon like the other shapes, so neighbouring regions share one
boundary: 128 sides, or more where a smaller size h acts on it (its own, that of a shape
that meets it, of the background or `mesh.grading`), so that its sides are at most h / 2. On a
polygon coarser than the mesh the flux or stress at the corners would grow with every
refinement.

**A very thin strip between two shapes.** Two dimensions rounded apart leave a strip that nobody drew: a box of width 99.998 mm in a domain of
100 mm. The mesh follows it with triangles as small as it is wide, and those beside it grow back to `element_size` step by step. A strip
10 mm long between a shape and the right wall of a 100 mm square (one machine; a slower one took 57 s for the last column):

| Width of the strip | 0.1 mm | 0.01 mm | 0.005 mm | 0.002 mm |
| --- | --- | --- | --- | --- |
| Triangles, `element_size` 10 mm | 884 | 6,251 | 12,191 | 30,472 |
| Time | under 1 s | 2 s | 6 s | 36 s |

Per width of its length a strip takes about 2 triangles inside and about 5 more on each side that is meshed: 7 at a wall, 12 between two
shapes. The time per triangle depends on the document: 100,000 between two shapes took about as long as 23,000 at a wall.

`W-GEOMETRY-GAP`, before anything is meshed, names the two sides, the width and the number of triangles where strips at most 3e-4 of the
component's longer side wide take about 1,000 triangles or more together. Fewer cost little time and are not reported. If the two were meant to meet, give them the same coordinate. A strip that is
meant is acknowledged with `accept` on the component. The width that one shape states itself (its `w` or `h`) is never
reported. Not seen: strips between slanted or curved sides, a step of the same size where two shapes nearly line up (it costs few
triangles), and 3D components. Tests: `tests/simcase/test_thin_gaps.py`.

**Meshing near small angles.** A circle that touches or crosses another
boundary, or a sharp polygon corner, makes an input angle below 60 degrees,
where plain Ruppert refinement does not finish. meshine treats such corners,
refuses an input it still cannot resolve with an error, and drops the
sub-resolution edges that clipping can leave
([meshine overview](../meshine/overview.md#small-input-angles)).
Every placement of the shipped example's heater (r = 2 mm) that used to run
without end now meshes. Measured on Linux, best of five runs:

| Heater placed across | Crossing | Time | Triangles | Smallest angle |
| --- | --- | --- | --- | --- |
| The bottom side | tangent | 0.51 s | 3030 | 1.41° |
| | 18° | 0.22 s | 2093 | 18.28° |
| | 20° | 0.19 s | 2062 | 21.09° |
| | 25° | 0.20 s | 2018 | 23.91° |
| | 35° | 0.25 s | 1979 | 28.11° |
| | 45° | 0.13 s | 1716 | 28.45° |
| The plate's top edge (from above) | tangent | 0.78 s | 3942 | 1.41° |
| | 18° | 0.51 s | 2554 | 18.28° |
| | 30° | 0.26 s | 2602 | 28.39° |
| | 45° | 0.18 s | 2116 | 28.52° |

The heater is meshed as a 128-sided polygon, so its corner with the edge is
1.41° when it is tangent and differs from the nominal crossing angle by up to
1.4° otherwise (18.28° at 18°, 21.09° at 20°). Where that corner is below the
28° bound, the triangle in it keeps the corner's angle. Every triangle below
28° lies within 0.03 mm of the touch or crossing point, and every triangle
reaching farther than 0.1 mm from it is at least 28.0°. Region areas equal the
clipped geometry to 1e-12 mm², except at 45°: there clipping leaves an edge of
6.3e-7 mm (1.4e-8 of the domain diagonal), which meshine drops, and the region
areas change by 3.1e-9 mm². The 30, 41, 50 and 60 degree crossings and a
0.001 mm clearance from the bottom side, which meshed before, give the same
meshes node for node. Crossings of either edge at every odd angle from 1 to 89
degrees mesh in at most 1.1 s.

What remains: termination is measured on these cases, not proved, and only on
Linux. An input meshine still cannot handle ends with an error instead of
running on: the point cap, the round limit, or a boundary point the
triangulation cannot resolve, which the error names (for example a vertex about
1e-9 to 1e-7 of the domain diagonal off an edge it does not belong to; move it
onto the edge or clear of it). Shapes clear of other boundaries still give the
best triangles. Electromagnetic documents use the same mesher and behave the
same way.

For inputs that convert to the same micrometre numbers, the length units mm,
m, um and nm produce identical SI nodes, connectivity, region and boundary tags,
and steady/transient fields in the same numerical environment. This includes an
affine transient initial temperature: its domain origin uses the same
canonical-to-SI conversion as the mesh. Material, load and temperature values and
study times are resolved from their own units and do not depend on the length
unit. Saved `node_coordinates` are in metres, and `model.json` keeps the document
as written. The one summary value that can move by rounding across length units is
`minimum_triangle_angle`, measured on the triangulation in the document's numbers
(compared to 1e-12 in the regression below).

This is not a promise for inputs that differ after conversion (even by one
ulp), or across library versions/platforms. Canonical meshing can change a
previous non-um document's discretization; analytical accuracy and convergence
criteria still apply. meshine itself does not promise unit-invariant node
positions.

## Heat generated in a thin layer

Heat generated uniformly in a layer of thickness h bends the temperature across it by q h²/(8 k), and a linear element is
straight. A heated layer one element thick therefore loses the rise inside it and shares its heat unevenly between its two faces.
A 0.05 mm layer of 0.01 W/(m K) that generates 1e4 W/m² between two 1 mm plates rises 10.4 K; with 0.5 mm elements the 2D answer
was 7.3 K and the 3D one 7.8 K.

**`W-SOURCE-RESOLUTION`** says so at `physics.<name>.heat_source_density` (with the region's name when it has its own value),
when the bend q h²/(8 k) of an element, h its smallest height, exceeds 1.5 % of the temperature span. It gives the bend and the element size
that removes the warning, with the number of such elements through the region along the heat flow. Give that size to the region as its `element_size` in 2D. In a 3D `layers` feature split the layer into that many
layers of its material. The span includes the ambient temperatures of convection, natural convection and radiation. Where all nodes have one temperature (one element
between two walls of the same temperature), the warning says so and measures against the bend itself. The result is
returned as it is. [`thermal.steady3d`](thermal_steady3d.md) and the rectangle documents are checked alike, steady
[Joule documents](electric_joule.md#meshes-too-coarse-for-the-heat-of-the-current) by a rule of their own; transient and coupled documents are not.

The gates were registered before the code (2026-12-24). The error is the largest difference from the closed form anywhere, inside the elements too,
over the temperature span. The first limit, 3 %, missed 2 of 33 errors above 5 % on 78 random layered cases; the limit was
lowered to 1.5 % after that and judged on new cases:

| Gate | Cases | Measured |
|---|---|---|
| Every error above 5 % warns | 120 new layered cases, 2D and 3D; 32 heated cylinders | 51 of 51; 10 of 10: met |
| No warning where the error is below 1 % | the same | 0 of 41; 0 of 9: met |
| The advised size removes the warning and leaves less than 5 % | the 15 warned cylinders and 19 warned layers | met, at most 1.7 % |
| The bend is 0.3 to 1.5 times the error, where that is above 2 % | the 120 cases | 0.2 to 23 times: registered, not met |

- An independent sample found misses: about 20 of about 375 errors above 5 % had no warning, each below 11 % and mostly inside the elements.
- In 3D the number of layers removed the warning in 51 of 51 new random stacks (first version: 22 of 61).
- `physics.<name>.accept`: `{"W-SOURCE-RESOLUTION": "<reason>"}` acknowledges the warning, so that `run --strict` passes it. It takes
  `W-CONDUCTIVITY-RESOLUTION` and, in transient documents, `W-TRANSIENT-OVERSHOOT` and `W-TIME-STEP` as well.
- The last gate is **registered, not met.** A layer that loses its rise also shortens the temperature span the bend is
  measured against, so the largest errors read far too large. The bend says that the mesh is too coarse, not by how much the
  temperatures are off.

## A mesh that a finer one moves

A heat flux that enters through the side of a thin layer that conducts badly has to leave across the layer's thickness, and the
temperature bends across it near the side. One linear element across the layer is straight, and the peak there comes out low:
a 2.8 mm layer of 0.076 W/(m K) between layers of 0.79 and 2.9 W/(m K), 794 W/m² entering along the whole side, peaks 13 % low
with 3.24 mm elements. Such runs gave no warning before: the heat is not generated in the body, and no convection meets a fixed
temperature there.

**`W-HEAT-RESOLUTION`** checks the solve itself. After a linear steady solve, each triangle of the mesh is cut in four at the middles
of its edges, twice where the result has at most 20,000 triangles and once otherwise, and the same problem is solved again. The
highest and the lowest temperature of the two solves, scaled as for linear elements (the error falls with the square of the size),
estimate the error of the run at either end, as a share of the span: the rise above the lowest temperature the document gives (a
held temperature or an ambient), or the drop below the highest, whichever is larger. A heated and a cooled body are judged alike.
Beyond 2.5 % the warning is at `physics.<name>`. It gives the place the finer solve moves most, by how much, the estimated error,
and an element size for that place, with the name of the region it lies in. Give that size to that region as its `element_size`: the whole mesh at that size can be far more triangles than the check or the run takes. The result is returned as it is.

- Where `W-SOURCE-RESOLUTION`, `W-CONVECTION-CORNER` or `W-CONTACT-WITHOUT-AREA` has already warned for the document, this check says nothing more.
- Not checked, and `I-HEAT-RESOLUTION-SKIPPED` says why: a conductivity that depends on the temperature, radiation, natural
  convection, radiation exchange, motion, quadratic elements and curved sides, and a mesh of more than 50,000 triangles.
- Region, rectangle and axisymmetric documents and the heat entry of a 2D chain are checked; transient documents are not. 3D steady documents have their own check, against quadratic elements ([thermal.steady3d](thermal_steady3d.md#mesh-check)).
- `physics.<name>.accept`: `{"W-HEAT-RESOLUTION": "<reason>"}` acknowledges the warning.
- The check costs one or two more solves on the finer mesh: about as long as the run on small meshes, and at most half of it beyond
  one second.
- [Tests](../../../tests/simcase/test_heat_resolution.py).

The gates were registered before the code (2026-12-31) and judged once on new random documents: 1,600 plates with a chip,
a side flux or 2 to 4 layers, the first 400 of them again with every heat flux and source of the other sign, 480 corners
where a held temperature, a convecting side or a chip meets a layer boundary, 46 axisymmetric layered cylinders and 79 chains.
The error is that of the highest or the lowest temperature against the same document at a sixth of the element size (a
twelfth where more than 4 % off), as a share of the span.

| Gate | Cases | Measured |
|---|---|---|
| Every error above 5 % warns | 82 plates and corners above 5 %; 12 cooled; 0 cylinders | 82 of 82 (64 of them quiet before); 12 of 12: met |
| At most 0.5 % warn where the error is below 1 % | 1,737 plates and corners; 332 cooled; 44 cylinders | 0.23 %, 0.30 %, 0: met |
| The advised size gives less than 1 % in 95 %, and the rest is within 2.5 % or warns again | the 134 warned plates and corners | 96.3 %; one is 4.3 % high at the advised size and quiet: registered, not met |
| The same words in metres, with the heat of the other sign, turned and flipped | 909 documents; 400 pairs; 832 turned and flipped | the unit and the sign: met; 7 turned and 7 flipped estimates differ by more than 10 %: registered, not met |
| The arrays and summaries do not change | all 2,620; the 270 shipped examples | met; 265 examples are the same, and 5 differ between two runs of the same code: not decidable for those 5 |
| No new warning on the shipped examples, the guides and Studio's records | 270 examples; 350 tests of the guides and of Studio's runs | no new code on any of them: met |
| The check costs at most half the run, or one second | all 2,620 | 3 cost 0.52 to 0.97 of runs of 2 to 4 s: registered, not met |
| One finding, one warning | all 2,620 | met |
| The default tests take at most 60 s longer | the 122 test files that solve 2D heat | 100 s in the check over 6,850 solves, and 16 s of new tests: registered, not met |

- The advised size is an estimate from the square law. One plate was 2.2 % low on its own mesh, the estimate said 7.4 %, and at
  the advised size it came out 4.3 % high with no warning; the warning therefore asks to run again at that size.
- A turned or flipped document is meshed anew, and the error itself changes with the mesh: 7 of 832 estimates moved by more
  than 10 %, the largest from 5.8 % to 7.3 %.
- Cutting twice costs more than half of a run of 2 to 4 s on three of the 2,620 documents.
- Every 2D heat document the tests solve is checked: 6,850 solves cost 100 s together.
  A rule that stops after one cut where that cut moves neither end by more than 0.5 % (or 0.1 %) was registered and
  judged on 3,270 documents to save the second cut; it lost 9 (4) warnings and missed 6 (3) errors above 5 %, because a thin
  layer crossed by one element moves little after one cut and much after two. It was not taken.
- Five examples (two of phase change, freezing, a compressible flow and a crack) give other arrays each time they run, on the
  code before this check too, so their arrays could not be compared.

## Results

`result_format` is `thermal.steady2d-regions-result-v2` and `field_layout`
`thermal2d-p1-node-cell-regions-v2` (the format 0.2 pair `-result-v1` and
`-regions-v1` is retired: a saved result with it is refused by name). The saved
fields are those of the rectangle boundary layout under their registry names
(`node_coordinates`, `triangles`, `temperature`, `heat_flux`,
`generated_heat_rate_per_depth`, `reaction_heat_rate_per_depth`,
`residual_heat_rate_per_depth`, `prescribed_node_ids`, `prescribed_temperature`,
`outward_prescribed_heat_rate_per_depth`, `ambient_convective_heat_rate_per_depth`,
`outward_convective_heat_rate_per_depth`, `applied_heat_rate_per_depth`) plus
`triangle_regions` (integer region id per triangle, no unit). Boundary fields are
always present (zero when no natural condition is given). `field_units` gives each
array's unit. The summary adds `region_names` (index order of `triangle_regions`),
`regions` (material, triangle count and meshed `area` per region), the `materials`
table, `minimum_thermal_conductivity`, `maximum_thermal_conductivity`, the mesh counts
and the achieved `minimum_triangle_angle` (rad); every physical value is
`{value, unit}`, and the summary keeps `resolved_inputs`, `defaults_applied`,
`diagnostics`, `extent` and `timing.wall_time`. Signs and units are those of the
boundary contract: reaction is inward thermostat heat, total outward heat
(`outward_heat_rate_per_depth`) is
`sum(outward_prescribed + outward_convective - reaction)`, all nodal rates are W/m
of depth.

### Radiation and natural convection

A steady region document, planar or [axisymmetric](#axisymmetric-documents), takes `radiation`
(`emissivity`, `ambient_temperature`) and `natural_convection` (`heat_transfer_coefficient`,
`ambient_temperature`, `reference_temperature_difference` default `"1 K"`, `exponent` default 0.25)
on sides or [named boundaries](#named-boundaries), with the fields, formula, units and refusals of
[the rectangle page](thermal_steady_boundary2d.md#radiation-and-natural-convection). A radiating or
naturally convecting edge holds a part's temperature as a convection edge does (a positive emissivity or
coefficient), so a part need not have a fixed temperature. Either key on the symmetry axis `axis` is refused
(`E-CONTRACT`), as `convection` is.

A nonempty key gives `thermal.steady2d-regions-result-v3` with `thermal2d-p1-node-cell-regions-v3`
(axisymmetric: `thermal.axisymmetric-regions-result-v3` with `thermal-axisymmetric-p1-node-cell-regions-v3`):
v2 plus the inputs `radiation` and `natural_convection` (defaults filled in) and
`outward_radiative_heat_rate_per_depth` and `outward_natural_convective_heat_rate_per_depth` (W/m; on the
axisymmetric route `outward_radiative_heat_rate` and `outward_natural_convective_heat_rate`, W over the full
revolution) as balance values and as (N,) NPZ arrays. The balance counts both. Documents without the keys
keep v2 unchanged. Studio's heat routes run a planar region document with the keys and send the result in
the payload format `studio-thermal-steady-regions-v3`, with the rate arrays of the nonempty keys; the page
draws each on the boundary nodes ([steady heat in Studio](thermal_studio.md)). An axisymmetric region
document stays refused by Studio. An empty object is the same as no key. `export_fields` refuses the layout by name:
`layout '<layout>' holds radiation and natural convection heat rates; its VTU export is not supported yet:
read them from fields.npz`.

A planar steady region document also takes `enclosure_radiation`: listed boundaries (such as the
boundary of a void feature) exchange radiation with each other and the surroundings, with galerkin's view
factors; see [radiation exchange between surfaces](thermal_enclosure_radiation.md).

### Convection beside a fixed temperature

Where a boundary at a fixed temperature T₀ meets one with convection, the temperature leaves T₀ as the distance to a power
p, and the convection limits the flux beside the corner only within k/h_c of it (h_c the `heat_transfer_coefficient`, k the
conductivity). For one material that meets the corner with the angle α, p = 90°/α: 1 at a right angle, 1/2 on a flat side (a
heated pad beside a cooled surface), 1/3 at an inward corner of 270°. Elements that are coarse for either let through too much
heat: a 40 mm × 20 mm sheet of insulation (0.04 W/(m K)) with 200 W/(m² K) along one side and 2 mm elements loses about 35 %
more than it should. The answer converges as the elements shrink, but the smaller p, the more slowly.

**`W-CONVECTION-CORNER`** says so, at `physics.<name>.convection.<boundary>.heat_transfer_coefficient`, when the estimated
excess is more than 5 % of the convective heat rate. It gives the estimate and the element length at the corner that brings
it below 5 %, or says that finer elements will not help where p is so small that this length would be under a thousandth of
the present one. The result is returned as it is. `run --strict` stops on it; write the coefficient as
`{"value": "200 W/(m^2 K)", "accept": {"W-CONVECTION-CORNER": "<reason>"}}` to accept it.

The estimate reads the solved temperatures. The change of the heat rate is the energy that the error of the temperature shares
with the error of w, the share of T₀ − T_amb that reaches each point when nothing else heats the body. Without a source or a
flux the two are one, and the change is `A / |T₀ − T_amb|` per metre with `A = c E + b h_c e (T₀ − T)²`: E is the sum of
k |∇T|² over the elements around the corner, e the length of the first convective element edge and T the temperature at its
far end. A source or a flux makes A larger, mostly by a smooth temperature that the elements hold exactly. So A is compared
with what w gives by itself, `k (T₀ − T_amb)² G(h_c e/k)`, G being the change measured in wedges much larger than k/h_c (the
table `LARGEST` of `simcase/convection_corner.py`; less where the convective side is shorter than k/(2 h_c)). Where A is the
larger, the estimate is the geometric mean of the two for p up to 2/3 and the smaller one from p = 1. A source can also turn
the change round, and the warning then says "too little". p follows from the angles and conductivities of the elements around
the corner, so corners where materials meet are covered. A conductivity that depends on the direction counts as the geometric
mean of its two principal values across the corner, with the angles taken in the coordinates in which it does not depend on it.
c, b and G depend on p and on the order of the elements:

| Corner angle of one material | 45° | 60° | 90° | 135° | 180° | 270° |
|---|---|---|---|---|---|---|
| p | 2 | 1.5 | 1 | 0.67 | 0.5 | 0.33 |
| c, b with linear elements | 0.074, 0.132 | 0.065, 0.146 | 0.216, 0.164 | 0.401, 0.182 | 0.544, 0.190 | 0.843, 0.196 |
| c, b with quadratic elements | 0, 0.045 | 0, 0.050 | 0, 0.069 | 0.024, 0.099 | 0.116, 0.113 | 0.246, 0.132 |

They are interpolated in 1/p; for p below 1/3, c and b follow the line of the last two as far as p = 0.1, and G the power 2p of
the element length. The estimate is also used in 3D, along the common edge, by [`thermal.steady3d`](thermal_steady3d.md),
[`thermal.transient3d`](thermal_transient3d.md), [`joule.steady3d`](joule_steady3d.md),
[`joule.transient3d`](joule_transient3d.md) and [`thermoelectric.*`](thermoelectric3d.md), and in 2D by
[`thermal.transient2d`](thermal_transient2d.md), read at the last time, `joule.steady2d` and `joule.temperature2d`. The heat
stage of the thermoelastic kinds, of `mechanics.buckling3d` and `mechanics.prestressed_modes3d` with a thermal prestress and of
[`em.induction_heating3d`](em_induction_heating3d.md) is checked in the same way.
[`thermal.conjugate2d`, `thermal.conjugate3d`](conjugate_heat.md) by default, [`thermal.buoyant2d`](buoyant_flow.md) and
`element_order` 2 of the 3D mechanics kinds use quadratic elements.

Two earlier forms were withdrawn after reviews. One (2026-12-23), fitted to a right angle alone, stayed silent at errors of 10 to
24 % for angles of 150° and more and of 39 % where materials meet. The next counted the smooth temperature of a source as an
error and warned of 8 to 4700 % on results that were right to 0.14 %. The gates below were registered on 2026-12-24 before
the present form was measured. c, b and G were fitted only to wedges of one material without a source, h_c e/k up to 20 for c
and b and 130 for G. Changes made after a first look are **post hoc**: the length under which a body counts as small (chosen on
234 of the documents with a source) and the slope of G below p = 1/3; each was then judged on cases not seen before. Error is
the convective heat rate against that of a mesh graded into the corner, or of a much finer one:

| Gate | Cases | Measured |
|---|---|---|
| Every error above 7 % warns | 2,030 wedges of 20° to 330°, one or two materials with conductivity ratios of 0.01 to 100, linear and quadratic; 416 cooled fins of 0.5 to 3 mm | met: 1,082 and 105 errors above 7 % |
| The same | 393 random plates, pads, slanted sides and inward corners with a source or a flux and T₀ within 1 to 10 K of T_amb | 137 of 138 warn; one at 7.1 % does not: **registered, not met** |
| No warning where the error is below 3 % | the wedges and the fins | one wedge warns, at 2.0 %: **registered, not met** |
| The same | the 393 with a source or a flux | 7 of 211 warn: **registered, not met** |
| The estimate is 0.6 to 1.6 times the change where the error is above 7 % | the wedges | 0.75 to 1.6 in 1,050 of 1,082, up to 2.1 in the others: **registered, not met** |
| The same | the fins | 0.52 to 1.51, below 0.6 in three with h_c e/k ≥ 45: **registered, not met** |
| The same | the 393 with a source or a flux | 103 of 138; 0.53 to 3.1 in all: **registered, not met** |
| Solved again with the recommended length, no warning and an error below 7 % | the wedges, 617 solved again | no error above 7 %; 4 warn once more: **registered, not met** |
| The same | the 393 with a source or a flux, 169 solved again | two errors above 7 % (7.4 and 12.3 %), 5 warn once more: **registered, not met** |
| No shipped example warns and no result changes | shipped examples | met |

Documents measured in the same way: a pad on a flat side, plane and axisymmetric, an insulated solid and a wall under a flow in
`thermal.conjugate2d`, `thermal.buoyant2d` and `thermal.conjugate3d` warn at every error above 7 %, with estimates of 0.6 to 1.3
times the change there.

**Why the estimate strays** (measured 2026-12-24, after the gates, on new cases: wedges, fins and corners with a source, each against a
mesh graded into the corner).

- **The layout of the elements.** c and b know p and the order of the elements, not their shape. The same corner with the same h_c e/k,
  cut into two to six elements, moves the estimate by up to 1.4 times: from 0.65 to 0.93 of the change on a flat side at
  h_c e/k = 0.3. An estimate below 0.7 of the change stays silent at an error of 7 %.
- **Two materials.** c and b were fitted to one material, and a corner where materials meet shares the change differently at the same p. A
  corner of 261° whose fixed side conducts 45 times better gives 2.04 times the change, and one material with the same p 1.00 times.
  Among 345 random corners of two materials two warned below an error of 3 %, among 117 of one material none.
- **Quadratic elements at a large h_c e/k.** b was fitted up to 20, where the change over h_c e is still growing: on fins with a right
  angle it is 0.066 at 10, 0.092 at 45 and 0.102 at 100, against b = 0.069. The estimate falls to 0.57 of the change at 45 and
  0.49 at 100. Linear elements stay at 0.94 to 1.04 from 20 to 200.
- **A source or a flux.** The change is the energy that the two errors share, and the geometric mean is that energy only when both have
  the same shape. Otherwise the estimate is too large by one over the cosine between them. It is clearest on a flat side
  and at 270° with h_c e/k above 1: 8.6 times the change where the cosine is 0.27.
- **The recommended length** takes the present ratio of the estimate for granted and aims at 4 %. Where the ratio on the new mesh is more
  than 1.25 times the present one, the new mesh warns again.

**Limit: a heated pad with strong cooling.** On a flat side (a pad at T₀ beside a cooled surface) with a strong source, T₀ close to
T_amb and h_c e/k above 1, false warnings are common. An independent review found none in 35 cases with h_c e/k below 1, 8 in 26 from 1 to
5, and 21 in 31 above 5: 29 of the 57 above 1. The estimates were 5 to 31 % where the change was 0.3 to 2.9 %, and finer elements left the ratio as large.
The 7 of 211 above comes from a sample that does not single out this condition. No error above 7 % was missed. Compare the heat rate with that of
elements half as long before you refine further.

In 3D on coarse meshes, with one or two elements across the depth of a bar, two gates are **registered, not met**: the
estimate is 0.54 to 0.58 times the change in four cases (errors of 8.7 to 56 %), and one of them, `thermal.transient3d` with an
error of 8.7 % (estimate 4.4 %), gave no warning. On the finer 3D meshes the estimate is 0.7 to 1.2 times the change. Where two
convective sides with different ambient temperatures meet, the same kind of error arises and is not counted.

The warning is too strict beside a fixed temperature on a flat convective side when the body has a uniform source, T₀ is within
10 K of T_amb and h_c e/k is above 1. In a separate set of 92 such pads with an error below 3 %, 29 warned (none of 35 below
h_c e/k = 1), with estimates of 5 to 31 % where the change was 0.3 to 2.9 %. In a 3D pad whose conductivity tensor is turned
against the sides, an error of 13.8 % gave no warning (estimate 3.2 %).

## Named boundaries

A document with a [version 1 geometry block](geometry_document.md) may give
`prescribed_temperature`, `inward_heat_flux` and `convection` entries (and
the transient runner its `prescribed_temperature`) to boundaries beyond the
four domain sides:

- the exterior tags the [stage 2 engine](geometry_engine.md) declares: a
  `boundary_tags` name, and `outer` on the border of a void feature
  (`material: null`) or of a sliver gap;
- a boundary selection of the component (`selections`); the mesh names its
  nodes under the selection's name (`mesh.boundary[name]`) and, when every
  curve of the selection lies on the exterior (the domain or a void), tags its
  edges too (`mesh.boundary_edges[name]`), beside the side or `outer` tag the
  same edges carry. `prescribed_temperature` may name any selection, an
  interface between two regions included (a prescribed temperature on an
  internal surface; galerkin fixes interior nodes, 2026-11-08); flux and
  convection need exterior edges, so an interface selection is refused by name
  for them.

A void feature is a hole: it is not meshed and its border is an exterior
boundary that is **insulated unless named** (HQ decision 2026-11-08). A side
that borders a void feature only has no mesh edge and is refused by name when
data is given to it. One mesh edge takes one flux and one convection entry: a
side tag and a selection on the same edges, both given data, are refused.
A connected part with no fixed temperature and no convection with a positive
coefficient, such as an island inside a void ring, is refused when the
document runs, by the names of its regions; a convection on `outer`, the void
border, holds it.
Every boundary selection's edges, interior ones included, are on the galerkin
mesh as `mesh.selection_edges` (the contract's `provenance_edges` read for
selections); nothing else reads them yet.

Checks G5-1 to G5-5 (`tests/simcase/test_thermal_named_boundaries.py`,
pre-registered in the HQ work record on 2026-11-08, measured the same day on
Linux, Python 3.12, pinned environment): a steel disc with a void hole in a
void plate, Dirichlet on both circles through `boundary_tags` and through a
selection, matches the logarithmic profile within 1e-3 of the temperature
difference at the mid radius; a flux on the hole wall gives exactly `g` times
the wall's polygon length and a convection on it the series-resistance rate
within 2e-3, both with heat balance within 1e-10; an unnamed hole is insulated
with the balance within 1e-10; the refusals (interface selections for flux and
convection, unknown names, a region selection, doubled edges); the transient
runner's Dirichlet on a selection and its refusals; a document without a
version 1 block keeps its four sides. G6-2 and G6-3 (2026-11-08): an interface selection fixed at a
temperature gives the same outward heat on the domain sides as the same
rectangle cut out as a void with that temperature on its wall, within 1e-3, and
the fixed region sits at that temperature within 1e-9; the transient runner's
long-time solution with an interface selection matches the steady one within
1e-6.

## Axisymmetric documents

A `thermal.steady2d` or `thermal.transient2d` region document whose [version 1
geometry block](geometry_document.md) has an `axisymmetric` component is a body
of revolution: the component's (x, y) are (r, z), `domain.xmin` is the inner
radius (`0` for a solid) and the same features, materials and sources apply.
The mesh is built in (r, z) by the [stage 2 engine](geometry_engine.md) and
solved with galerkin's [axisymmetric measure](../galerkin/thermal_axisymmetric.md)
(`coordinate_system="axisymmetric"`, volume measure `2πr dr dz`; the transient
runner through [axisymmetric transient heat](../galerkin/transient_heat.md#axisymmetric-transient-heat)).

- **Sides.** With `xmin == 0` the r = 0 side is the mesh tag `axis`, which is
  the symmetry axis: it carries natural regularity and takes no
  `prescribed_temperature`, `inward_heat_flux` or `convection` entry
  (refused by name, as is `left`, which such a domain does not have). The
  physical sides are `right` (the outer radius), `bottom` and `top`. An annulus
  (`xmin > 0`) keeps `left` as its inner radius.
- **Result.** The run returns an `AxisymmetricRegionThermalRunResult`, whose
  identifiers are `thermal.axisymmetric-regions-result-v2` and
  `thermal-axisymmetric-p1-node-cell-regions-v2`. Its nodal rates are
  **full-revolution powers in W**, under the registry names without
  `_per_depth`: `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate`,
  `outward_prescribed_heat_rate`, `ambient_convective_heat_rate`,
  `outward_convective_heat_rate` and `applied_heat_rate`; the summary's totals are
  named the same way (`generated_heat_rate`, `outward_heat_rate`, ...) and it records
  `coordinate_system: "axisymmetric"`. Temperature (K), heat flux (W/m²) and triangle
  regions are as in a Cartesian run; each region's area is its `meridional_area`.
  The Cartesian identifiers and `_per_depth` names are never used for such a result,
  and `geometry.depth` is refused (a body of revolution has no depth).
- **Transient result.** A `thermal.transient2d` document returns an
  `AxisymmetricTransientRegionRunResult` with the identifiers
  `thermal.axisymmetric-transient-regions-result-v2` and
  `thermal-axisymmetric-transient-p1-node-cell-regions-v2`: the histories of
  a [transient region result](#transient-documents) with the nodal rates in W
  under `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate` and
  `heat_storage_rate`, the stored heat in J as `stored_heat` and the quadratic
  functional in J K as `thermal_energy_functional`; the summary's totals are named
  the same way (`generated_heat_rate`, `heat_storage_rate`, `outward_heat_rate`,
  `heat_rate_imbalance`, `stored_heat`, `thermal_energy_functional`) and it records
  `coordinate_system: "axisymmetric"`. The prescribed-temperature names are those of
  the steady case (`axis` and a `left` at r = 0
  refused by name); the initial field, sampled histories and source map are
  the Cartesian transient contract.
- **Not taken.** The waveguide runner (a body of revolution is not its
  physics; refused at validation whatever `xmin` is) and Studio (no
  axisymmetric payload, steady or transient) refuse an axisymmetric component
  by name. `export_fields` and `export_time_series` write the saved results as
  VTU and PVD with (r, z) points.

Checks G4-1 to G4-5 (`tests/simcase/test_thermal_axisymmetric_regions.py`,
pre-registered in the HQ work record on 2026-11-07, measured the same day on
Linux, Python 3.12, pinned environment): a uniformly heated solid cylinder
(mesh size 0.1 mm on a 3 mm radius) matches the exact parabola
`Q (R² − r²) / (4k)` at every node within 2e-3 of the axis rise, absorbs
`Q π R² L` within 1e-9 and balances its heat within 1e-10; a heated core in a
conducting shell matches the analytic axis and interface rises within 2e-3; a
source-free annulus conducts logarithmically within 1e-3 of the temperature
difference at the mid radius; the axis and left-side refusals, the other
runners' and Studio's refusals, and the result identifiers and field names.

Checks G7-5 (same file, pre-registered on 2026-11-08 and measured the same
day): the transient cylinder document returns the transient axisymmetric
identifiers with the plain (no `_per_depth`) names only, saves and exports them (VTU at a
time index and the PVD series), its source power is `Q π R² L` within 1e-12,
its heat content at t0 `c T0 π R² L` within 1e-12 and its per-step balance
defect within 1e-10 of the rates; with geometrically growing steps it reaches
the steady axisymmetric document's temperatures within 1e-6 of the rise on
the same mesh (reaction within 1e-6); the axis and left-side refusals and the
Studio refusal of the transient document. The engine-level checks G7-1 to
G7-4 (Bessel-series cooling convergence, balances, exact content, steady
limit, Cartesian default) are on the
[galerkin page](../galerkin/transient_heat.md#axisymmetric-transient-heat).

## Validation

`tests/simcase/test_thermal_regions.py`, gates fixed before the
comparison:

| Check | Gate |
| --- | --- |
| Layered wall document (10 mm steel with Q = 2e5 W/m^3, 20 mm insulation, 400/300 K) against `refsol.thermal_multilayer.layered_slab`, mesh size 2, 1, 0.5, 0.25 mm | T L2 order >= 1.8 and flux L2 order >= 0.9 on the last two intervals; heat balance <= 1e-10 |
| Same wall in mm, m, um and nm | SI nodes, triangles, T and flux identical; existing absolute analytical error bounds retained |
| Shipped example against a direct `solve_steady_heat` call on the same mesh | Temperature and reaction identical; source heat = Q x meshed heater area to 1e-12; heater area within 1% of pi r^2; outward = source to 1e-10 |
| Saved fields and summary | Formats, `triangle_regions`, boundary fields, region table, materials, total area, model copy |
| CLI | validate and run exit 0; an existing output exits 1 |
| 19 invalid documents, a covered source region, a shape outside the domain and a shape below the sliver limit | Refused with `DocumentError` |
| A shape covered by a later shape | No triangles; named in the run log |
| Heater moved across the plate's top edge | Meshes (in a subprocess with a 300 s limit) as a polygon; heat balance <= 1e-10 |
| Heater tangent to the bottom side or the plate's top edge, or crossing the side at 18, 35 and 45 degrees and the edge at 18 and 45 degrees (7 placements that did not finish before) | Meshes in a subprocess with a 120 s limit, in under 10 s; tags exactly the four sides; region areas equal `resolve_regions` to 1e-9 mm^2 (1e-8 at 45 degrees); smallest angle >= the smaller of the input corner and 28 degrees, less 1e-6 |
| Exact-circle rule | Only a circle clear of every other boundary, with no later shape inside it, is meshed as an exact circle |
| A concave shape that clips to a polygon plus a line piece | Only the polygon part is meshed; heat balance <= 1e-10; an electromagnetic document keeps its exact circle |
| Rectangle documents | Non-empty `materials` still refused; original result format |
| Studio validation | The example validates with `ok: true` on Studio's thermal route with no mesher or worker call |

Observed when first run (mesh size 2 → 0.25 mm):

| Quantity | Values | Orders |
| --- | --- | --- |
| T L2 (K m) | 4.07e-6, 1.03e-6, 2.59e-7, 6.42e-8 | 1.98, 2.00, 2.01 |
| Flux L2 (W/m) | 0.478, 0.241, 0.121, 0.0603 | 0.99, 1.00, 1.01 |

The engine-level per-region validation, including composite cylinders and
interface heat rates, is in [multimaterial](../galerkin/multimaterial.md).

## Transient documents

A `thermal.transient2d` document with `background`/`shapes` uses the same
geometry, `materials` table and `mesh` (`element_size`, `minimum_angle`) as the
steady region documents, with the transient time contract of
[thermal_transient2d](thermal_transient2d.md): `study: {"type": "transient",
"time": {"unit": "s", "values": [...]}}` with explicit increasing times,
`initial_temperature` (a uniform quantity such as `"300 K"`, or an `affine` object)
and `prescribed_temperature` per side (a quantity, or a tagged array sampled at the
requested times, agreeing with the initial field at t0). Every used material needs
`thermal_conductivity` (one value, or a [temperature table](thermal_conductivity_table.md)) and
`volumetric_heat_capacity`; `heat_source_density` is a
quantity or a `{region name: quantity}` map. Physics-level `thermal_conductivity` or
`volumetric_heat_capacity` is refused. The shipped example is
`transient_thermal_regions` (`examples/simcase/transient_thermal_regions.json`).

Results use `thermal.transient2d-regions-result-v2` and
`thermal2d-transient-p1-node-cell-regions-v2` (the `-v1` pair is retired): the
rectangle transient fields under their registry names (`time`, `temperature`,
`heat_flux`, `generated_heat_rate_per_depth`, `reaction_heat_rate_per_depth`,
`residual_heat_rate_per_depth`, `heat_storage_rate_per_depth`,
`stored_heat_per_depth`, `thermal_energy_functional_per_depth`, ...) plus static
`triangle_regions`. The summary adds `region_names`, `regions`, `materials` and the
mesh counts. `stored_heat_per_depth` is `1^T M T` with each region's capacity. Full
histories are kept in memory (O(steps x (nodes + triangles))); the convergence study
below peaked at about 825 MiB.

Validation (`tests/simcase/test_transient_thermal_regions.py`):

| Check | Gate |
| --- | --- |
| Q_i = r c_i in every region, insulated sides | T = T0 + r t at every node and time to 1e-10 of 300 K; flux below 1e-9 W/m^2 |
| Long-time limit (steps of 500 s to 1e4 s) against the steady region document | Identical mesh; final temperature within 1e-9 of the temperature rise |
| Direct `solve_transient_heat` call on the same mesh | Temperature, flux, reaction and heat content identical |
| Layered wall heated from a uniform 300 K (Q 2e5 / 5e4 W/m^3, ends 300 K) against `refsol.transient_heat_multilayer.LayeredWall.source_driven`, mesh size 4, 2, 1, 0.5 mm, dt = 1/64 s, observed at 20 s | T L2 order >= 1.8 and flux L2 order >= 0.9 on the last two intervals; at 0.5 mm halving dt changes each error by <= 5% |
| One material everywhere against the rectangle transient document | Source heat equal to 1e-12; maximum temperature within 2e-3 K |
| Saved fields, CLI, 11 invalid documents (one a shape outside the domain), Studio validation | Formats, regions, materials; exit codes; `DocumentError`; Studio validates with no worker or mesher call |

Two earlier configurations of the convergence gate failed because backward
Euler's first-order time error was not separated from the space error:

| Configuration | Observed | Result |
| --- | --- | --- |
| dt = 1/4 s to 180 s | 20, 60, 180 s | T orders on the last interval 0.62, 0.52, 0.88; dt/2 changed T errors by 43%, 44%, 37% (flux orders 0.99-1.00 passed) |
| dt = 1/64 s to 20 s | 5, 10, 20 s | Last-interval T orders 1.72, 1.86, 1.92; dt/2 changed T errors by 13%, 7.1%, 4.4% |

The retained gate observes 20 s, the only time that met the separation gate in
the second run; that time was chosen after the run. Observed (mesh size 4 →
0.5 mm): T L2 1.81e-4, 4.75e-5, 1.18e-5, 3.11e-6 K m (orders 1.93, 2.01, 1.92),
flux L2 0.942, 0.477, 0.241, 0.121 W/m (orders 0.98, 0.99, 1.00), dt/2 change
4.4% (T) and 3e-8 (flux). Earlier transient times at these resolutions are
covered only by the exact-reproduction and engine-equality checks above and by
the engine validation in [multimaterial](../galerkin/multimaterial.md).

## Mesh limits for callers

A caller that runs documents it did not write, such as a server, can bound what
a region run meshes before anything is solved. `simcase.run` takes three
optional keyword-only limits:

```python
from simcase import MeshLimitError, check_mesh_limits, run

try:
    result = run(doc, max_input_vertices=2048, max_nodes=10201, max_triangles=20000)
except MeshLimitError as exc:
    print(exc.quantity, exc.count, exc.limit)     # for example: input_vertices 2054 2048
```

- `max_input_vertices` bounds the loop vertices the geometry passes to meshine
  (below). It is checked while the domain is assembled, before meshine builds it.
- `max_nodes` is passed to meshine as `max_points`, so meshing stops at the
  first insertion past it (meshine's `MeshSizeLimitError`); the exact node count
  is compared again after meshing.
- `max_triangles` is compared with the exact triangle count after meshing.

Every check runs before the solve. Each limit is a positive `int` or `None`, and
`None` is not checked: with no limit the run is exactly the unlimited one, and
meshine keeps its own default cap of 300,000 points unless `max_nodes` is given.
The limits apply to region documents only: steady and transient heat,
[region electric conduction and steady Joule heating](electric_joule.md#material-regions-electric-steady-conduction),
and [region mechanics](mechanics2d.md#material-regions-and-named-boundaries).
Giving one for a rectangle heat, electric, Joule or mechanics document, a
`joule.temperature2d` document or an electromagnetic or cavity document is a
`ValueError`, and so is a `bool`, a float or a value below 1. The two heat kinds,
the electric/Joule kind and the mechanics kind declare which of their documents
take limits in the physics registry (`PhysicsKind.accepts_mesh_limits`), and `run`
hands the limits to their runners through it; no other kind's runner changes. `max_nodes` needs
a meshine that has `MeshSizeLimitError`: with an older meshine installed, a run
that sets it raises `ImportError`, and every other run is unchanged.

Only `max_input_vertices` bounds the work before meshing. `max_nodes` and
`max_triangles` act once meshine has built the domain, which tests every
loop edge against every vertex (O(E·V)), and an isolated circle makes its
vertices before that, or fails while making them at a `mesh.element_size` near zero.
Without `max_input_vertices`, the steady example with its regions sized 2 mm
and a global `mesh.element_size` of 0.004 mm is refused by `max_nodes` 10,201 only after
tens of seconds (28 s and 45 s in two measurements on Linux), and at 5e-324 it
still ends in an `OverflowError`, as with no limit.
For documents from others, give `max_input_vertices` too.

**Loop vertices.** A loop vertex is one entry of a loop given to meshine's
`Domain.add_region` after the shapes' booleans, in outer rings and holes alike:

- a shape inside the background counts twice, once as its own ring and once as
  the background's hole;
- a later shape can cut an earlier one into many parts, each with its own
  loops: two crossing combs of 255 points each give 32,776;
- a circle that another boundary touches or crosses, or that a later shape
  overlaps, is a 128-gon, or has ceil(πr / h) sides per quarter for the smallest size h that
  acts on it, if that is more;
- an isolated circle, meshed as an exact meshine `Circle`, counts
  max(16, int(4πr / `mesh.element_size`)) with the **global** `mesh.element_size`,
  even when it sets its own `element_size`, and counts again as the hole of the
  region around it. The shipped steady example at `mesh.element_size` 0.0246 mm has
  2054 loop vertices, 2042 of them from the heater.

The count is taken before meshine's own T-junction splits, so the loops meshine
processes can be longer. It is the count of what is meshed: the document's
micrometre copy (see Mesh and solve). The shapes' booleans and the circle rule
do not depend on the unit, so the count is usually the same as in the
document's own numbers, and it is the same on the 22 millimetre documents the
tests use.
Where 4πr / `mesh.element_size` lies within rounding of an integer it can differ: the
steady example with regions sized 2 mm at `mesh.element_size` 4π·2/20 mm has 52 loop
vertices in millimetres and 50 in the micrometre copy that is meshed, and 50 is
what is counted. `check_mesh_limits(doc, *, max_input_vertices)` returns the
count of a region document without building the domain or changing the
document, or raises `MeshLimitError`. It counts the micrometre copy a run meshes:
the micrometre frame made from the document's exact values (`views.region_mesh`).
A `Document` that was never read
(`Document(data)`, `Document.copy()`) is read first, as its run would read it.
An isolated circle whose own count is
over the limit is refused before its vertices are made, with that count's
estimate (in micrometres) in the message, so under `max_input_vertices` a
`mesh.element_size` near zero raises `MeshLimitError`, not a division,
overflow or memory error; an element size below 1e-300 m is refused by the reader
(`E-DOMAIN` at `mesh.element_size`), and a mesh estimated above
`mesh.element_count_limit` elements by `E-MESH-ESTIMATE`.

**`MeshLimitError`** is a `ValueError`, not a `DocumentError`: the document is
valid, and the caller's limit refuses it. `quantity` is `'input_vertices'`,
`'nodes'` or `'triangles'`; `limit` is the limit; `count` is the exact count,
or `None` when meshing stopped at the `max_nodes` cap or one isolated circle
alone is over `max_input_vertices`. The message names the quantity, the count
and the limit.

**Before validation: `region_complexity`.** Validating a region document
resolves the shapes' booleans, and that cost grows with the boundaries that
cross each other, even where later shapes cover the crossings and none of them
reaches the mesh. Two 255-point sawtooth polygons whose edges cross 64,455
times, under four covering rects and after 58 small ones, take 18.5 s and
32 s in `Document.from_dict` alone (two measurements on Linux with Python 3.12
and shapely 2.2.0). `region_complexity(data, *,
max_shapes=None, max_circles=None, max_polygon_points=None)` reads the raw
document (the dict JSON gives, before `Document.from_dict`) and returns
`RegionComplexity(shapes, circles, polygon_points, boundary_crossings)`:

- `shapes` is the length of `geometry.shapes`, `circles` the entries of type
  `circle`, and `polygon_points` the summed lengths of the polygons' `points`;
- these three come from the lengths alone; when one is over the maximum given
  for it, `boundary_crossings` is `None` and no geometry is built;
- otherwise `boundary_crossings` is the number of pairs of boundary segments
  from different shapes that properly cross, whose interiors meet in exactly
  one point: touching at an end point, a T-junction or a collinear overlap does
  not count. A rect is its 4 edges, a circle the 128-gon simcase meshes it
  with, and a polygon its edges. Each pair is decided with GEOS's robust
  orientation predicates on the coordinates as given. That is the test
  shapely's `crosses` makes for two segments, except where an end point lies
  within rounding of the other segment: `crosses` rounds the intersection point
  it computes and can call such a crossing a touch. The pairs are found with
  one shapely STRtree query, and only the pairs whose bounding boxes meet are
  tested. The caps bound that work: within 64 shapes, 16 circles and 512
  polygon points a document has at most 2748 segments, so at most 3,774,378
  pairs to test (see the tests below). The example above takes 0.04 to 0.08 s
  on one machine and 0.07 to 0.14 s on a slower one; within those caps, the
  costliest layouts found take 0.3 to 0.8 s (chord stars, polygons whose edges
  are chords through one centre: up to 158,868 crossings) and 0.5 to 1.6 s
  (diagonal and corner fans, below) on the slower machine.

It never raises on malformed data: a document, `geometry` or `shapes` of the
wrong type counts zero, and an entry that is not a dict, has an unknown type or
has a coordinate that is not a finite number counts as a shape (and its points
as points) but adds no segment; `Document.from_dict` raises on it later, a
`DocumentError`, or shapely's `GEOSException` for a circle whose extent
overflows a float. A shape with a coordinate beyond the range where shapely
decides crossings exactly (nonzero and below 2^-300 or above 2^300 in
magnitude) is not measured: each of its segments counts as crossing every
segment of every other shape, an upper bound, so an extreme scale cannot hide
crossings, and a document with such a shape reports a large count that says
nothing about its real crossings.

It counts the document's own numbers, the ones `Document.from_dict` resolves
first. A run resolves the shapes again, twice, on the micrometre copy it meshes
(see Mesh and solve). A decimal unit factor can re-round exact contacts in that
copy, as the scaling check below shows, so the copy's crossings can differ from
the count by such contacts. The micrometre copy counts the same on 22 valid
millimetre documents in the tests (both examples at three mesh sizes, the region
fixtures, the heaters above and three crossing layouts) and on the covered
crossings above (measured once). Two of the costliest layouts change (158,868
to 158,860 and 121,634 to 121,624), but they are not valid documents:
`Document.from_dict` refuses their self-intersecting polygons before any boolean.
These measurements are of millimetre documents. In another unit the factor to
micrometres is another power of ten, and valid documents can differ too
(measured once, on the test documents rewritten with every length scaled): the
8 x 8 grid of touching rects counts 4 in metres and 0 on its micrometre copy,
and 0 and 16 in kilometres; the heaters centred on the plate edge count 0 and
16 in megametres.

`tests/simcase/test_region_mesh_limits.py` checks the mesh limits with criteria
fixed before the change, measuring every node and triangle count in the test instead
of storing it: limits at the exact node, triangle and loop counts of both
examples give the saved arrays and summary of the unlimited run, and one less
is refused before the solver is called; each limit works alone; documents
without regions and invalid values are refused; and the count equals the sum of
the loops meshine receives on 22 documents. Tests added when the limits moved
onto the micrometre copy and the physics registry, not pre-registered, check
that the count is the one of the domain each run hands to meshine in mm, nm and
m documents and in the document above where the units change it, that a
document that was never validated gets the count of its run, and that only a
kind that accepts limits receives them. `tests/simcase/test_region_complexity.py`
checks `region_complexity` against criteria fixed before it was written: the
counts equal direct counts, and malformed input never raises; the crossings
equal a brute force with shapely's `crosses` on every segment pair, on 12
seeded random documents with exact contacts and on the hidden crossings above;
realistic layouts (both examples, an 8 x 8 grid of touching rects, 64 stacked
strips, 8 heaters across the plate edge) stay at or below 256 crossings, in
fact at most 16 (heaters centred on the edge meet it only at vertices of their
128-gons, which count 0; 0.3 mm higher they cross it 16 times); the hidden
crossings count over 1024 (in under 0.5 s, and the costliest layouts found in
under 1 s: a time criterion that failed, see below); scaling every coordinate
by 1e-6 or 1e6 keeps the counts; and over
a maximum nothing is built. The comparison with `crosses` holds on its corpus
but not in general: a review found documents whose segments cross by less than
a rounding error, where `crosses` reports a touch. A test added after the
criteria therefore compares the count with exact rational arithmetic, on such
documents at scales from 1e-80 to 1e80 and on the corpus above. One criterion
failed when first run: scaling by 1e-6 and 1e6 changed the counts of the
costliest layouts (for the one with 8 polygons, 158,868 became 158,874 and
158,860; each of the four changes at 1e-6). In exact arithmetic, vertices of
their circles' 128-gons lie on sides of their rects; in floating point each
such contact is a touch, a crossing by about a rounding error or a near miss,
and a decimal factor rounds it again, so a touch can become a crossing and a
crossing a miss. The count still equals exact arithmetic at every scale, and
scaling by powers of two, which rounds nothing, keeps every count. Layouts with
contacts that rounding can turn into a proper crossing are therefore left out
of that check; after the failure, copies of the four layouts with their
circles moved off the rects' sides were added to it, and they keep their
counts. The time criterion failed too. On a machine slower than the first, the
chord stars took 0.3 to 0.8 s per call in the test, and in one of 26 runs one
call took 1.015 s, over the bound. Diagonal fans, found afterwards (polygon
edges that zigzag between two opposite corners of a square holding all 16
circles, so that every edge's box holds every circle segment), give about
twice as many segment pairs whose boxes meet (2.53 and 2.56 million against
1.10 to 1.20 million) and took 0.5 to 1.6 s per call on that machine, over 1 s
in 15 of 120 calls in twenty runs of the test. A review then found corner fans
(polygons that return to one corner of that square at every other point, so
that all their edges also meet there): a few more such pairs (up to 2.57
million) and, with 8 polygons, the most pairs that meet (197,824 against at
most 158,906 for the others). In ten later runs of the test they took
0.5 to 1.3 s per call, over 1 s in 7 of 60 calls, and the diagonal fans 0.5 to
1.6 s, 8 of 60. By owner decision (2026-10-27) the time criterion stays
recorded as failed, and the tests print the times but no longer check them.
They check a deterministic work bound that follows from the caps instead. A
document within 64 shapes, 16 circles and 512
polygon points gives at most 2748 boundary segments (16 circles of 128, one
polygon with all 512 points and 47 rects of 4; one test document reaches it),
so the STRtree query returns at most 2748² pairs, at most 3,774,378 pairs are
tested, each costs at most five predicate evaluations (one, and four end-point
tests for a pair that meets), and the other shapely calls make or take at most
10,356 items (two end points and a prepared line per segment; a centre, a disc,
a ring and its 129 coordinates per circle). The two pair numbers are what
testing every pair would give: they hold for any document within the caps, but
a brute force would meet them too. What rules a brute force out is a count made
without shapely, which checks on each document that only the pairs whose
bounding boxes meet are tested. A counting stand-in for shapely, which fails
the test on any shapely call it does not count, measures this work on the
hidden crossings, the chord stars, two diagonal fans, two corner fans and 12
seeded random documents within the caps (6 that fill every cap). The most
measured is 2,572,136 query pairs, 1,249,950 tested pairs and 2,041,246
predicate evaluations, about a third of their bounds or less. The bound limits
work, not time: the time per pair depends on the machine.

## Limits

- **Bodies that meet at a point only** let heat through that depends on the mesh; in steady and transient documents `W-CONTACT-WITHOUT-AREA` [tells of it](thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point).
- Studio validates, runs and shows steady and transient region documents
  within its region limits (shapes, circles, polygon points, boundary
  crossings and loop vertices, then node and cell counts); see
  [steady Studio, Region documents](thermal_studio.md#region-documents).
- Piecewise-constant isotropic properties; perfect contact at interfaces.
- Next to a circle that touches or shallowly crosses another boundary, or a
  sharp polygon corner, triangles in either region can be as sharp as the input
  corner or a little sharper (measured 13.0° beside a 14° polygon corner); an
  input meshine cannot resolve ends with an error (see Mesh and solve).
- Plane geometry of unit depth (`depth: null`) or a stated `geometry.depth`; no
  thermal properties from built-in materials.

### Canonical length regression

`tests/simcase/test_thermal_length_canonical.py` compares a translated domain
with rectangles, an isolated circle, a polygon, background and per-shape element
sizes with the shape numbers in mm, m, um and nm (format 0.3 has no custom length
unit). Steady flux/Robin loads and transient affine initial data exercise both
solve paths. Every numeric saved array, region/material assignment, boundary tag
and summary value must be identical, except `minimum_triangle_angle` (within 1e-12,
see Mesh and solve); the original model must be preserved. Existing layered-wall
analytical convergence tests remain required.

## VTU and PVD export

Install `simcase[export]` (meshio, MIT) to view saved region results in ParaView.
`export_fields(fields_npz, output, *, time_index=-1)` accepts
`thermal2d-p1-node-cell-regions-v2`,
`thermal-axisymmetric-p1-node-cell-regions-v2` (points are (r, z), the
rates are the full-revolution powers in W) and the transient
`thermal2d-transient-p1-node-cell-regions-v2` and
`thermal-axisymmetric-transient-p1-node-cell-regions-v2`.
`export_time_series(fields_npz, output_dir, *, name="fields")` accepts the
transient layouts and writes one VTU per stored time plus a PVD collection with
exact `time` values in seconds. Neither function reruns the solver or changes the
saved result. A result saved before format 0.3 (the `-regions-v1` layouts) is
refused by name (`RETIRED_LAYOUTS`).

```python
from simcase import Document, run
from simcase.export import export_fields, export_time_series

# Run from the repository root, with new output paths.
steady = run(Document.load("examples/simcase/thermal_regions.json"), verbose=False)
steady_dir = steady.save("out/region-steady")
export_fields(steady_dir / "fields.npz", "out/region-steady/view.vtu")
transient = run(Document.load("examples/simcase/transient_thermal_regions.json"), verbose=False)
transient_dir = transient.save("out/region-transient")
export_fields(transient_dir / "fields.npz", "out/region-transient/initial.vtu", time_index=0)
export_time_series(transient_dir / "fields.npz", "out/region-transient/paraview")
```

Open `view.vtu` or `paraview/fields.pvd` in ParaView. Color by the **cell**
array `triangle_regions` to distinguish regions (even when they use the same
material), or by `temperature` to inspect the nodal temperature. IDs are the
unchanged zero-based indices into `summary.json["region_names"]`;
`summary.json["regions"][name]["material"]` identifies each material. The same
summary is in the NPZ metadata. Each VTU's FieldData holds `units` (every exported
array's unit, as `field_units`) and `conventions` (the sign sentence of each signed
array). Names, properties and boundary tags are not copied into VTU; keep the
original NPZ/summary for their meaning.

| VTU association | Arrays and units |
|---|---|
| Points | `node_coordinates`, embedded at z = 0, in metres regardless of the geometry's length unit |
| Point data | `temperature` (K); stored nodal heat rates, reactions, residuals and storage rates (W/m of depth; W for an axisymmetric result) |
| Cell data | `heat_flux` (W/m², zero z component); `triangle_regions` (integer, no unit) |

Steady region exports include `generated_heat_rate_per_depth`,
`reaction_heat_rate_per_depth`, `residual_heat_rate_per_depth`,
`outward_prescribed_heat_rate_per_depth`, `ambient_convective_heat_rate_per_depth`,
`outward_convective_heat_rate_per_depth` and `applied_heat_rate_per_depth`. Their
flux/convection signs and outer-side boundary conditions remain those described
above. Transient exports include `generated_heat_rate_per_depth`; reaction, residual
and `heat_storage_rate_per_depth` arrays exist only from the second stored time. No
initial rate is invented. Domain histories such as stored heat, boundary-node
subsets and names remain in NPZ/summary. No point/cell interpolation or region
renumbering occurs.

An existing VTU is refused; a series directory must be new or empty. Series
failures remove files created by that call. Missing, non-integer, negative or
incorrectly shaped `triangle_regions` arrays are rejected before output is
created. This is an exporter for valid `save()` results, not a full validator
for arbitrary NPZ archives. It does not support restart or transient
flux/Robin input; `export_xdmf` writes the same arrays to one XDMF file
([XDMF](overview.md#xdmf-and-abaqus-and-nastran-meshes)). The separate rectangular steady `boundary-v3` layout is
exported by the same function with its own arrays ([overview](overview.md#viewing-in-paraview)).

`tests/simcase/test_export_regions.py` checks all exported arrays against NPZ,
all stored timesteps, initial-rate absence, region IDs distinct from material
IDs, the FieldData block, output protection and failure cleanup. Equivalent
mm/m/um/nm problems must give exactly equal SI export arrays in the same numerical
environment, subject to the canonical-length condition above. These consumers
also run against installed wheels on Linux, macOS and Windows.
