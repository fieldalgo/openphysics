# Document format 0.3: the exact reader, the slot table and diagnostics

**English** | [한국어](../../locales/ko/pages/packages/simcase/document_format.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) ·
[physmat.units](../physmat/units.md)

Status: **the shared reader of format 0.3 is in place, and every kind reads format 0.3 only:
heat (`thermal.steady2d`, `thermal.transient2d`), electric conduction and Joule heating
(`electric.steady2d`, `joule.steady2d`, `joule.temperature2d`), mechanics
(`mechanics.elasticity2d`, `mechanics.thermoelastic2d`), waveguide modes (`em.modes2d`) and
rectangular cavities (`em.cavity3d`).** A document whose envelope is the JSON string `"0.3"` takes
the reader described here. A format 0.2 document of any kind is refused by name (`E-FORMAT`,
with what to write instead). The kinds moved one at a time (heat, electric and Joule,
mechanics, `em.modes2d`, `em.cavity3d`), and the internal 0.2 helpers of the kernel hand-offs
went last (C11b): the mesher and the mode kernel receive a micrometre frame built from each
document's exact values. A kind registered without physics slots refuses its
0.3 document with `E-CONTRACT` ("documents are not read in format 0.3 yet").

Format 0.3 keeps today's document skeleton (`geometry`, `materials`, `physics.<name>`,
`mesh`, `study`, `results`) and changes only what the units and naming rules require:

- **Every dimensional value carries its unit**, as on a datasheet: `"200 GPa"`, `"25 degC"`,
  `"0.25 um"`. A bare number in a dimensional slot is `E-UNIT-MISSING`, zero included
  (`"0 V"`). Dimensionless values and counts stay bare numbers (`0.3`, `2`).
- **Keys are full registry quantity names**: `thermal_conductivity`, `youngs_modulus`,
  `element_size`, `minimum_angle`. No unit suffixes, no symbols.
- **There is no `units` block.** Each geometry component declares its `length_unit`, in which
  its bare shape numbers are read, and a planar component declares its `depth`.
- **Diagnostics are coded and never dropped**: each is `{code, severity, path, message, fix,
  suggestions, acknowledged}`, printed by `simcase validate` and `simcase run`.

Units, menus, codes and the exact conversion are those of
[`physmat.units`](../physmat/units.md); this page is how documents use them.

## Reading: exact JSON

`simcase.reader` reads the document text:

| Input | Result |
|---|---|
| a number with a fraction or exponent | `decimal.Decimal` of its text (`0.1000000000000000000001` stays that decimal) |
| an integer | `int` |
| `NaN`, `Infinity`, malformed JSON, an undecodable byte | `E-JSON` |
| a UTF-16 or UTF-32 text | `E-JSON` ("save it as UTF-8") |
| a leading UTF-8 byte order mark | accepted and dropped |
| a duplicate key at any depth | `E-KEY-DUPLICATE` at the object's path |
| a number literal longer than 1000 characters, or a Python integer whose text would be (`Document.from_dict`, `reader.read`) | `E-DOMAIN` at its path, before any arithmetic |
| a quantity string whose number has more than 4,300 digits before or after its point | `E-DOMAIN` at its path, named by its counts, before any conversion |
| objects and arrays nested more than 64 deep (the outermost is level 1), in a JSON text or a Python object (`Document.from_dict`, `reader.read`); a text without the format 0.3 key that is too deep for `json.loads` (`Document.load`, `Document.loads`, the CLI) | `E-JSON` ("the JSON nesting is too deep") |
| `-0`, `-0.0` | +0.0 in the resolved tree |

How deep `json.loads` reads a text without the format key depends on the platform's Python
(CPython 3.12 on Linux reads 5,000 levels; on Windows Server 2022 such a text was refused as too
deep), so the depth at which such a text is refused differs between platforms.

`Document.from_dict` reads a Python object the same way: a float through its shortest
`repr` (`0.1` is the decimal 0.1), a non-finite float or a non-string key as `E-JSON`.
`reader.dumps` writes what `json.dumps` writes with the same arguments, and a `Decimal` as its
own text; for a tree without `Decimal` the bytes are identical.

## The envelope

`"openphysics"` must be the JSON **string** `"0.3"`. A missing key, the number `0.3`, `"0.2"`
or any other value is `E-FORMAT` at `openphysics`, and reading stops: format 0.2 documents are
not read by this reader. The document's physics types choose its kind as today; a kind that
does not read format 0.3 yet refuses with `E-CONTRACT` at `physics.<name>.type`, and a type that
no kind claims is `E-VALUE-FORM` there, naming the physics types this release reads.

A document with `couplings`, or with physics entries of more than one kind, is a
[multiphysics document](multiphysics_document.md): it declares the envelope
`"openphysics": "0.3/multiphysics.1"` on top of format 0.3, and a `"0.3"` document of that
shape is `E-FORMAT` at `openphysics`, naming the envelope. Its physics entries are each read
by their own kind as described here.

Top-level keys: `openphysics name geometry materials physics mesh study results
display_units`. `units` is `E-KEY-UNKNOWN` with "units travel with each value".
`display_units` (optional) maps a quantity name or the display group `length` to a unit on
its menu; it changes no value and is used only for display (the extent lines).

## The slot table

`simcase.slots` maps every path of a document to one slot: a structural object or list, a
registry quantity (in document or in material place), a shape number, a `length_unit`, a
`depth`, an enum, a name, a material reference, a selector, a boolean, a string, a study
path, a list of counts, an acknowledgement or a refused key. The shared slots (envelope,
the three geometry forms, materials, mesh, study, results) are in `simcase.slots`; each
physics kind brings the slots of its `physics.<name>` entries as data
(`PhysicsKind.slots`). Pattern syntax: dotted segments, `*` for one map key, `[]` for one
list item, `["a.b"]` for a literal key, `{type}` after `physics.*` for entries of that
type, and `<rect>`, `<regions>` or `<v1>` after `geometry` for that geometry form.

```bash
python -m simcase.slots --check      # exit 1 when slot_table.json differs from the generator
python -m simcase.slots --write      # regenerate it (deterministic, sorted)
```

`slot_table.json` is generated, frozen and shipped; `tests/simcase/test_slots.py` runs
`--check`. Today it lists the shared slots and no kind.

**The walk.** For every authored path, in document order, exactly one slot must match, and
the first rule that applies gives the path its one error:

1. a refused key, with its own code and message (`units`; `base` in a material record;
   `absolute_pressure` in a load slot is `E-ABSOLUTE-AS-LOAD`);
2. an unknown key: `E-KEY-UNKNOWN` at that path, with "did you mean" from the sibling
   names, the registry's symbols and refused aliases of the sibling quantities (`E`
   suggests `youngs_modulus`) and the closed table of 0.2 names (`mesh.size` names
   `element_size`; `outward_flux_w_m2` names `inward_heat_flux` and says that the value
   changes sign, as a message, never as a fix);
3. the value form: `E-VALUE-FORM` (a boolean for a number, an object for a quantity string,
   a list of more than 3 strings, `{"in_m": ...}`);
4. the value itself, converted once through `physmat.units`, which gives the unit, menu,
   domain and band codes.

Then the requirements (`E-KEY-MISSING` at the missing path) and the defaults below.

## Value forms

| Form | Example | Where |
|---|---|---|
| quantity string | `"0.25 um"`, `"45 W/(m K)"` | every dimensional scalar |
| tagged array | `{"unit": "s", "values": [0, 0.1, 0.3]}` | series (`study.time`, swept values); the [moisture types](moisture3d.md#keys) also take `"maximum_step"` in `study.time` |
| [times by steps](#study-times-by-steps) | `{"unit": "ms", "start": 0, "stop": 20, "steps": 200}` | `study.time` of every transient type |
| short list of at most 3 quantity strings | `["0 um", "0.11 um"]` | vectors (`position`, `traction`) |
| component object | `{"x": "0 mm"}` | displacement components |
| annotated value | `{"value": "4 J/(m^3 K)", "accept": {"W-MAGNITUDE": "manufactured solution"}}`; for a vector or an array around the whole value, `{"value": ["0 m/s^2", "-0.01 m/s^2"], "accept": {…}}` | any quantity slot |
| bare number | `0.3`; a count `2` (never `2.0`) | dimensionless values and counts |
| complex | `{"re": 4.0, "im": 0.04}`; `{"n": 3.48, "k": 0.01}` inside `refractive_index` | under exp(−iωt); a negative imaginary part is `E-GAIN` |

An annotated value acknowledges a warning: it is still printed and stored, marked
`acknowledged` with its reason. Errors cannot be acknowledged.

### Study times by steps

`study.time` takes `start`, `stop` and `steps` in place of `values`. `steps` is the number of equal steps, not of times: 200 steps
from 0 to 20 ms are **201 times**, with both ends, and the log says so. All four keys are required.

- **The instants** are start + (stop − start) k / steps, formed exactly and rounded once. They are bit for bit those of the same decimal
  times written out in `values`, so the results are too.
- **Saved files:** `model.json` keeps the document as written. The resolved document, the saved `time` and the summary hold the list of
  times, as with `values`.
- **Refused:** `values` beside these keys (`E-CONTRACT`), a missing key (`E-KEY-MISSING`; the unit `E-UNIT-MISSING`), another key
  (`E-KEY-UNKNOWN`), `steps` that is not an integer or `start` and `stop` that are not bare numbers (`E-VALUE-FORM`), a `stop` not later than
  `start`, steps too short for double precision and more than 1,000,000 steps (`E-DOMAIN`). A type's own limit on the number of times
  applies too, and is checked before the times are formed.
- `maximum_step` of the [moisture types](moisture3d.md#keys) stands beside these keys as beside `values`. Swept values (`study.values`)
  are a list.
- Versions of simcase before this form refuse such a document (`E-VALUE-FORM` at `study.time`).
- Studio opens, checks and runs such a document, and saves it as written until its times are changed: its editors of the times write
  `values`.

## Geometry: three forms, one `length_unit` each

| Form | Recognised by | `length_unit` | `depth` |
|---|---|---|---|
| flat rectangle | `geometry: {length_unit, depth, domain}` | `geometry.length_unit` | `geometry.depth` |
| flat regions | a `background` or `shapes` key | `geometry.length_unit` | `geometry.depth` (2D); `E-KEY-UNKNOWN` for a 3D `domain` with `zmin`/`zmax` |
| version 1 components | `"version": 1` | `geometry.components.<c>.length_unit` | `geometry.components.<c>.depth` on a `2d` component; `E-KEY-UNKNOWN` on `axisymmetric` and `3d` |

Five 3D types also take a mesh from a file, [`geometry.mesh_file`](mesh_file.md).

- `length_unit` is required and is one of `pm nm Angstrom um mm cm m in mil`; `µm` and `Å`
  are read through the character map; `km` is `E-UNIT-NOT-ACCEPTED`, `{"in_m": x}`
  `E-VALUE-FORM`. In the component form, `geometry.length_unit` and `geometry.depth` are
  `E-KEY-UNKNOWN`.
- `depth` is a length (`"40 mm"`, `> 0`) or `null`, which means per metre of depth.
- **Shape numbers** are bare numbers in the component's unit, put on the 1 pm integer grid
  once (`physmat.units.length_to_pm`). A value that moves is `I-PM-ROUNDING` (below
  1e-3 pm) or `W-PM-ROUNDING`. In the resolved tree a shape number is `pm_to_m` of its pm
  count, and the mesher receives the same grid value, so a moved number is meshed where the
  diagnostic says it is stored. In a flat block the far side of a rect (`x + w`, `y + h`) is rounded once, and the stored size is the
  distance to it; a side that lies halfway between two pm but for the rounding of doubles is taken as halfway, as the wall it meets is.
  The sides of a circle (`cx + r`) are not: `cx` and `r` are rounded each on its own, so with more decimals than 1 pm a circle drawn to touch a wall may end 1 pm beside it. There, two coordinates that differ only by the rounding of doubles are one, a wall
  of the domain first: `x: -2.6, w: 4.8` ends on `xmax: 2.2`. A wider gap stays a gap. Of a circle, or a
  polygon with more than 64 different values along an axis, only the outermost two are remembered for the shapes after it.
- **Version 1 blocks** ([geometry document](geometry_document.md)) keep their grammar, read
  per component: each component's numbers and the literals of its expressions are in its
  own `length_unit`, so two components may use different units. Geometry `parameters` stay
  outside every component and carry their unit: a length parameter's `value` and `range`
  are quantity strings (`"0.5 um"`) or expressions of other parameters; a bare length value is
  `E-UNIT-MISSING`, a parameter named like a unit (`nm`, `h`, `bar`) is `E-ID-CLASH`, a unit
  inside an expression (`"220 nm + gap"`) is `E-EXPRESSION-KIND` ("declare a parameter"),
  and a bare number added to a length inside a parameter expression is `E-UNIT-MISSING`.
  Parameter values are exact picometres, so the design velocity V = dx/dp is the same number
  as in 0.2.
- **Element sizes** are quantity strings, never expressions: `element_size` on the
  background, a shape, a feature, `mesh` and a mesh control (today's `mesh_size` and
  `size`).
- A geometry-level warning is acknowledged with `accept` on the flat block or the component
  (`{"W-GEOMETRY-SCALE": "<reason>"}`).
- A warning the physics itself raises, in its checks, on the mesh, during the solve or in the result, is
  acknowledged with `accept` in the physics entry: `physics.<name>.accept: {"W-THIN-FILM": "<reason>"}`. Every
  physics type takes it. **It covers every warning of that code the entry raises**, also ones that come up only in a later run. A value outside its usual range
  (`W-MAGNITUDE`) and the cross-checks below are not covered: accept those beside the value or on the geometry.
  An `accept` in the wrong one of these places leaves its warning open, and `I-ACCEPT-UNUSED` says so and where to write it.

## Materials

`materials: {<name>: <record>}` as today. A local name is any non-empty string without `:`
(`E-ID-CLASH`). A record's keys are registry property names (`thermal_conductivity`,
`volumetric_heat_capacity`, `electrical_conductivity`, `youngs_modulus`, `poisson_ratio`,
`linear_expansion_coefficient`, `mass_density`, `refractive_index`,
`relative_permittivity`, `relative_permeability`) and `source`. Every property present is
converted and checked; one that no physics of the run reads is `I-UNUSED-PROPERTY`. Registry
properties that this release does not read (`shear_modulus`, `bulk_modulus`,
`elasticity_tensor`, `mean_linear_expansion_coefficient`, `volumetric_expansion_coefficient`,
`specific_heat_capacity`, `loss_tangent`, `reference_resistivity`) are `E-CONTRACT`; `base`
and `description` are `E-KEY-UNKNOWN`. `refractive_index` also takes the Sellmeier model
form `{"model": "sellmeier", "constant", "terms": [{"strength",
"resonance_wavelength_squared"}], "valid": {"vacuum_wavelength": [lo or null, hi]},
"reference_medium": "vacuum"}`.

A **material reference** is a local name, which resolves only to its record
(`E-MATERIAL-UNKNOWN` otherwise, suggesting `"physmat:<Name>"` for a library name), or
`physmat:<Name>`, matched exactly against `physmat.names()`, `physmat.thermomechanical_names()` and `physmat.temperature_table_names()` without case folding or aliases
(`E-LIBRARY-UNKNOWN` with "did you mean": `physmat:sio2` → `physmat:SiO2`). Each kind sets
which library references its documents may use (waveguide modes: any; steady heat: any
library material with a constant `thermal_conductivity`, its 300 K handbook value or the sourced
293.15 K value of a thermal and mechanical record ([heat regions](thermal_regions2d.md)), or a
physmat temperature table, read as a [`temperature_table`](thermal_conductivity_table.md#physmats-tables); the cavity: `physmat:vacuum`; transient heat,
electric, Joule and solid mechanics: none, `E-CONTRACT`; [the full table](../../modeling/materials.md#put-a-library-material-into-a-document)). A library record
whose source states no temperature is `I-DATUM-ASSUMED` at the reference.

## Defaults

No dimensioned value has a default. The reader applies only these, and echoes each in
`defaults_applied` as `{path, value, reason}`; the authored tree is never changed:

| Path | Default |
|---|---|
| `materials` | `{}` |
| `geometry.shapes` (flat regions) | `[]` |
| `mesh.minimum_angle` (with `mesh.element_size`) | `"28 deg"`; at most `"33 deg"` |
| `mesh.element_count_limit` (with `mesh.element_size`) | `600000` |
| `materials.*.refractive_index.constant` | `1` |
| each kind's own (`name`, `study`, `results`, counts, boundary conditions) | with that kind |

A kind may leave out a default its solve does not use: a `joule.temperature2d` document with
`iteration.method: "newton"` still holds `iteration.relaxation_factor` 0.5 in its SI tree but does
not list it in `defaults_applied` or `explain` ([electric and Joule](electric_joule.md)).

## Cross-checks and the extent line

Before anything is meshed, each geometry component gets one **extent line**, which says
what its numbers mean:

```text
geometry (length_unit mm): 40 mm x 20 mm = 0.04 m x 0.02 m; depth per metre (null); element_size 2 mm, about 760 triangles
```

A rectangle ends with `subdivision_count 32 x 16 = 1024 triangles`, a cavity with
`cavity size x f/c = ...`. Then:

| Code | When |
|---|---|
| `E-MESH-ESTIMATE` | the estimated triangle count (2A/h² over the domain, plus the same for every shape, feature or control with its own size, plus the radial grading in `em.modes2d`) exceeds `mesh.element_count_limit`; the message names a `length_unit` that would give a sane count. A size too small to square gives an infinite count and this code; a size whose square is beyond a double is `E-DOMAIN` at the size's own path, and a grading the estimate cannot compute in doubles is `E-DOMAIN` at `mesh.grading` |
| `E-MESH-FILE` | the file of `geometry.mesh_file` cannot be read, or its mesh cannot be used ([what is checked](mesh_file.md#what-is-checked)) |
| `E-MESH-UNJOINED`, `W-MESH-UNJOINED` | bodies of a mesh file touch without common nodes: refused, or with `"unjoined": "intended"` a warning ([bodies that touch](mesh_file.md#bodies-that-touch-or-overlap)) |
| `E-MESH-COUNT` | a built mesh is over a count limit, and nothing is returned or solved: a 3D component's mesh (meshloom or builder route) has more tetrahedra than `mesh.element_count_limit`, which before meshing is checked against the estimate only (the message gives the count, the limit and the estimate); or, at `mesh.element_size`, a `mechanics.thermoelastic3d` mesh has more displacement unknowns (3 × nodes) than that kind's limit (the message gives the nodes, the unknowns and the limit), or a 2D or axisymmetric mesh reaches the mesher's 300,000 points |
| `W-GEOMETRY-SCALE` | the estimate is below 10; or `length_unit` `m`, every shape number a whole number and a diagonal above 10 m (millimetres written as metres); or, with a vacuum wavelength, a smallest feature outside 1e-3..1e3 wavelengths or a domain above 1e4 |
| `W-GEOMETRY-GAP` | two sides along x or y of different shapes, or of a shape and the domain, leave a strip at most 3e-4 of a 2D component's longer side wide, and the strips of the component take about 1,000 triangles or more: mostly a rounded dimension. It gives the sides, the width and about how many triangles the strip takes, before meshing ([thin strips](thermal_regions2d.md#mesh-and-solve)). `accept` stands on the component |
| `W-SELECTION-VOID` | a selection or a `boundary_tags` entry `{"between": [A, "exterior"]}` leaves out outer faces (2D: edges) of A that lie on void. It gives their share and a selector that takes them too ([selector rules](geometry_document.md#selector-rules-frozen)). `accept` stands on the component |
| `W-CURVED-VOLUME` | after meshing: a cylinder or a sphere has over 2 % less volume in the mesh than drawn (1 % for a round pipe with flow, a cylinder with induced currents and a bar in mechanics; 1.2 % for a sphere with induced currents), because its elements are large against it. It gives the share and an element size that keeps it below the limit ([sampling](geometry_engine3d.md#general-cylinders-and-spheres-slice-5)). `accept` stands on the component |
| `W-CELL-MESH` | a homogenization document whose mesh is too coarse for its effective tensor: an entry or a modulus is off by about 3 % or more, or flat faces widen the gap between curved inclusions; at `mesh.element_size`, after the solve ([estimate and check](homogenization.md#the-mesh-warning)) |
| `W-CAVITY-SCALE` | cavity size × target frequency / c outside 0.1..100 |
| `W-TRANSIENT-OVERSHOOT` | after a transient heat solve: a temperature lies more than 1 % of the run's span below every initial, prescribed and ambient temperature without a heat sink, or above them all without a heat source; the time step is too short for the elements ([transient heat](thermal_transient2d.md#boundary-samples-and-initial-agreement)). Also a pore pressure beside a drained face ([porous media](porous2d.md#warnings-on-the-steps)) |
| `W-TIME-STEP` | after a transient heat, Joule or thermoelectric solve, or a transient flow without a prescribed flow through a boundary: the time error estimated from neighbouring steps exceeds 2.5 % of the temperature range or of the largest speed; the message gives the instant, the size and a shorter step ([long steps](thermal_transient2d.md#time-error-of-long-steps), [flow](transient_flow.md#results)). After a phase-change run: a second solve with other steps differs by more than 2 % of the largest changed volume; the message gives the estimate, its time and a number of steps ([the time-step check](thermal_phase_change3d.md#the-time-step-check)); or a sine-driven `em.transient_eddy3d` document with steps so long that the loss or the voltage may be more than 5 % off ([3D transients](em_transient_eddy3d.md#is-the-time-step-short-enough)); or transient porous media with an estimate above 4 % of the fluid volume that has moved or of the pressure range ([porous media](porous2d.md#warnings-on-the-steps)); or a `species.transport2d` document with `"fixed"` steps whose summed error estimates exceed 4 % of a species' largest concentration ([species](species_transport2d.md#results)) |
| `W-WAVEFORM-SAMPLING` | a time table of a transient flow document whose impulse the study times miss or add to by more than 5 % ([flow](transient_flow.md#results)); a sine of an electroquasistatics document with fewer than 20 steps in a period ([electroquasistatics](em_electroquasistatic2d.md#warnings)); in validate, at `study.time` |
| `W-SOURCE-RESOLUTION` | after a steady heat solve: the heat generated in a region bends the temperature within one element by more than 1.5 % of the temperature span, which a linear element cannot hold; the message gives the element size to use ([heat in a thin layer](thermal_regions2d.md#heat-generated-in-a-thin-layer), [Joule documents](electric_joule.md#meshes-too-coarse-for-the-heat-of-the-current)) |
| `W-CONDUCTIVITY-RESOLUTION` | after a steady heat solve: a temperature table of `thermal_conductivity` changes too much within single elements, which take the conductivity of their mean temperature, and the heat rate can be far off; the message gives the region and the temperatures ([steep tables](thermal_conductivity_table.md#tables-that-change-steeply)); after a steady Joule solve the same of the `electrical_conductivity`, with the estimated error of the current |
| `W-THERMAL-RUNAWAY` | after a steady Joule solve with a conductivity that follows the temperature: the voltage or current probably has no steady state, or lies within about 0.5 % of the largest that has one ([thermal runaway](electric_joule.md#no-steady-state-thermal-runaway)); after a steady thermoelectric solve the end is near on a mesh too coarse to place it ([thermoelectric](thermoelectric3d.md#no-steady-state)) |
| `W-DEPTH-RATIO` | depth over the in-plane diagonal outside 1e-6..1e6 |
| `W-MESH-INPUT-UNUSED` | the document gives `mesh.grading` and none of its physics reads it: only `em.modes2d` grades its mesh with it, and the mesh of every other 2D type is built as if the key were absent. Remove it; to refine, use `mesh.controls` of a version 1 geometry block or a smaller `element_size`. A document that also holds an `em.modes2d` entry gives no warning. It cannot be acknowledged with `accept`: delete the key. The same code is given at the `element_size` of a segment, which has no area, and of a void that no meshed region touches (in 3D, of any void): the size has no effect there. That one can be acknowledged on its value |
| `W-MESHER-MISSING` | `simcase validate` only: a `3d` component is not one `layers` stack, so it needs meshloom, and meshloom is not installed; `run` would refuse it. The exit code stays 0 (3 under `--strict`, as for any warning). For a plain box the message gives the `layers` feature that needs no meshloom |
| `W-SHALLOW-DEPTH` | a planar `flow.stokes2d` or `flow.navier_stokes2d` run whose `depth` is not many times the width between its walls, so that a floor and a ceiling would add more than 10 % to the pressure loss ([a shallow channel](flow2d.md#a-shallow-channel-the-floor-and-the-ceiling-are-not-in-2d)) |
| `W-LAMINAR-LIMIT` | after an `fsi.steady2d`, `fsi.transient2d` or `flow.navier_stokes2d` solve, and on reading a `flow.navier_stokes2d` document that gives a uniform velocity at an end: the Reynolds number of a pipe, annulus or plane channel, on its mean speed and hydraulic diameter, is above 2300, so the real flow is usually turbulent and the laminar solution may not be the real pressure loss, or load on the solid. The result is returned and the exit code stays 0 (3 under `--strict`, as for any warning) |
| `W-DESIGN-UNIFORM` | `mechanics.topology2d` and `mechanics.topology3d`: the run stopped with a design that is still almost uniform; at `physics.<name>.relative_tolerance`, after the optimization ([what a run says about its design](mechanics_topology2d.md#what-a-run-says-about-its-design)) |
| `W-FILTER-RADIUS` | `mechanics.topology2d` and `mechanics.topology3d`: fewer than 3 triangles (or one tetrahedron) other than its own lie within `filter_radius` of an element on average, so the filter does little or nothing and the design depends on the mesh. The design is returned; use at least two element sizes |
| `W-CONVECTION-CORNER` | after a heat, Joule, thermoelectric, conjugate, buoyant, thermoelastic or induction heating solve in which convection meets a fixed temperature: the elements at the corner are too coarse for the coefficient or for the corner's angle and let through more than 5 % too much of the convective heat rate, by an estimate. It names the element length that brings it below 5 %, and is accepted on the `heat_transfer_coefficient` ([convection beside a fixed temperature](thermal_regions2d.md#convection-beside-a-fixed-temperature)) |
| `W-ITERATION-LIMIT` | `mechanics.topology2d` and `mechanics.topology3d`: the updates ended at `iteration_limit` (above 0) before the design changed by at most `relative_tolerance`. The design is returned, but it is not an optimum; give a larger limit |
| `W-SATURATION` | after the solve of a magnetic field of currents or magnets (magnetostatics, eddy currents, induction heating, rotating machines, moving conductors; not `em.eddy_current_axisymmetric`, which has no current of its own): a region with a constant `relative_permeability` of 100 or more is above 2 T in 1 % or more of its volume, where almost every ferromagnetic material is saturated ([the limit](em_magnetostatics2d.md#iron-past-saturation)) |
| `W-PRESCRIBED-FLOW` | after a 2D or 3D flow solve or a fluid–structure one, for a flow rate that is off what `prescribed_velocity` gives because points shared by two names keep the velocity of the one written first (and those shared with a solid are at rest). At an inlet more than 1 % off: it has too few elements; refine the mesh near the walls. At a wall that lets through more than 1 % of the largest prescribed flow rate: an inlet is written before it. Write the walls first; write an inlet before them only if they are parallel to its velocity and its flow rate is warned about. In `thermal.conjugate2d` and `thermal.conjugate3d` the order does not matter: the slower name keeps the point. The result is returned |
| `W-ACTUATION-MESH` | an `em.electrostatic_actuation2d` run whose limit voltage is more than 1.5 % above that of the same mesh with every triangle split in four, on the unsafe side; at `physics.<name>`, after the solve ([actuation and mesh](em_electrostatic_actuation2d.md#a-mesh-too-coarse-for-the-limit)) |
| `W-CHECK-FAILED` | a check that solves again after the run (for the error of a coarse mesh, of long time steps, of small-strain theory, of a frame's parts, or for a thermal runaway) was refused or ran out of memory: the result stands and is returned, but this error is not known; the message gives the solver's reason |
| `W-MESH-CHANGE` | a result with `results.mesh_check` whose displacement (with or without its rigid motion), temperature, or largest stress or heat flux away from every point without an upper limit changed by more than 5 % between two meshes: the mesh is not shown to be right; at `mesh.subdivision_count` or `mesh.element_size`, naming the next mesh to try ([plates and shells](mechanics_shell.md#is-the-mesh-fine-enough), [heat and elasticity](mesh_check.md)); in 3D only for the largest stress or heat flux |
| `W-PEAK-UNBOUNDED` | a heat or elasticity result with `results.mesh_check` whose largest stress or heat flux is at a corner, a support end or a material corner (in 3D along an edge or a border) where the exact value has no upper limit, and grows as it must there: no finer mesh settles it, so it is not a number to quote ([the rule](mesh_check.md#the-largest-stress-and-heat-flux)) |
| `W-PRESSURE-UNCERTAIN` | after a 2D or 3D flow solve, also the flow of a conjugate heat, `species.transport2d` or `fsi.steady2d` document (there it is the load on the solid): rounding leaves the pressure of a region, or a `reaction_force`, uncertain by more than about 1e-4 of its scale, as with a channel much thinner than the rest of the domain or viscosities far apart. The message gives the size and says whether only the level is uncertain or the pressure differences too. The result is returned unchanged; `simcase run --strict` then exits 3 with the results written ([error of the pressure](../galerkin/stokes.md#error-of-the-pressure)) |
| `W-CELSIUS-AS-KELVIN` | an absolute temperature written in K or mK below 150 K while another one is at least 250 K; a list of temperatures (a prescribed list per study time, a table's temperature axis, a `valid` range) warns once at its path, an axis only when every point is below 150 K; a prescribed list counts
element by element for the 250 K, an axis or range only when all its points are at or above 150 K ([lists](#celsius-written-as-kelvin-in-lists)). In a `thermal.phase_change2d` or `thermal.phase_change3d` document, every such temperature below 150 K, whatever the others are, once per path; each value of a list per study time is checked ([range warnings](thermal_phase_change2d.md#range-warnings)) |
| `W-MATERIAL-PAIR` | properties of one material, or of one physics entry, that no ordinary uniform material has together, such as a density of 7.85 kg/m³ beside a Young's modulus of 200 GPa; at the value most likely to be wrong, with what it would have to be ([below](#properties-that-do-not-go-together)) |
| `E-TEMPERATURE-NONPOSITIVE` | a transient 3D result with a solved temperature at or below 0 K, refused at `physics.<name>` before it is returned; the message gives the lowest value, its time and its node position (a temperature that is not finite is refused first, with `E-CONTRACT`) |
| `W-PHASE-STEP` | a `thermal.phase_change2d` result in which more than 5 % of the nodes (of the melting regions, in the region form) go from fully solid to fully liquid (or back) within one step, or more than 10 % of the melting material melts or freezes in it; at `study.time`, naming the worst step's end time and share and how many steps are over the limit ([phase change](thermal_phase_change2d.md#results)) |
| `W-PHASE-INEXACT` | a `thermal.phase_change3d` result in which some step took an inexact Newton direction (an iterative linear solve that was not accepted, above the engine's direct fallback size); at `study.time`, naming the count and the steps ([3D phase change](thermal_phase_change3d.md#results)) |
| `W-PHASE-BOUNDS` | a `thermal.phase_change3d` result whose engine warned that a solved temperature left the range of the start, prescribed and ambient temperatures on a side where no source or flux adds or removes heat; at `physics.<name>`, with the engine's text and the causes that apply. A warning, not a refusal: it can appear on ordinary runs, the meshes not being the engine's Kuhn box mesh ([3D phase change](thermal_phase_change3d.md#results)) |
| `I-PHASE-CONDUCTION-ONLY` | a `thermal.phase_change3d` result in which some region melts: the melt is modelled by conduction alone, with no flow, and a melt heated from the side or from below can melt several times faster; at `physics.<name>` ([conduction only](thermal_phase_change3d.md#conduction-only)) |
| `I-PHASE-HEAT-STEP` | a `thermal.phase_change3d` run with phase change: the largest step's share S of the heat moved at the nodes, with that step and its end time, at `study.time`; not an error estimate, with no limit ([reading S](thermal_phase_change3d.md#reading-s)) |
| `I-PHASE-NOT-REACHED` | a melting region of a `thermal.phase_change3d` run none of whose nodes changes its liquid fraction; at `physics.<name>`, naming its highest (or, starting liquid, lowest) nodal temperature against its solidus (or liquidus), or, starting inside its melting range, that it stays partly molten ([3D phase change](thermal_phase_change3d.md#results)) |
| `I-TIME-STEP-NO-VERDICT` | a phase-change run whose time-step check gives no verdict; at `study.time`, with the reason: one step, nothing changed phase, less than 1 % changed, or a changed region fewer than 25 cells deep ([the time-step check](thermal_phase_change3d.md#the-time-step-check)) |
| `I-TIME-STEP-CHECK-OFF` | a phase-change run without its time-step check: `time_step_check: false`, or a sweep, fit, optimization or uncertainty point that skips it; at `physics.<name>.time_step_check` ([the time-step check](thermal_phase_change3d.md#the-time-step-check)) |
| `E-SOLVE` | a `thermal.phase_change3d` step that did not converge; at `study.time`, naming the time index, the time and the engine's reason; no partial result ([3D phase change](thermal_phase_change3d.md#document)) |
| `I-SELECTION-EMPTY` | a selection or boundary tag with `"optional": true`, or a member of an `any` in it, matches nothing; at its path, one entry for each ([empty results](geometry_document.md)) |
| `W-TOP-IS-A-SIDE` | a 3D component of one slab `layers` feature, whose upper and lower faces are `z1` and `z0`, while the physics names the sides `top` or `bottom`: either no `z0` or `z1` is named anywhere, or a key other than supports (`prescribed_displacement`, supports by component, counts as one) names one of the two sides, but neither the other nor the face it may stand for (`top` without `z1`, `bottom` without `z0`); at that key. `"accept": {"W-TOP-IS-A-SIDE": "<reason>"}` in the component acknowledges it, at every key of the document, one added later too. Supports on `bottom` alone with the load on `z1` are not reported ([mesh routes](thermal_steady3d.md#mesh-routes)) |
| `W-REGION-COVERED` | a 2D shape larger than the domain covers all of it, so that nothing is left of the background, of an earlier shape of another material or of a hole; at the shape, naming them, acknowledged by `accept` on the geometry or the component. Several shapes that cover the domain together are not reported |
| `I-REGION-COVERED` | the same of a rectangle of just the domain's size, which may be meant so |
| `I-SHAPE-CLIPPED` | a 2D rectangle or trapezoid, or a 3D box with a material, reaches outside the domain, which cuts it; at the shape, with its extent and the domain's. A circle or polygon, often cut by a symmetry side on purpose, is not reported |
| `I-LAYER-CLIPPED` | a 3D component of one `layers` feature whose `domain` does not hold a whole layer: it ends inside the layer or below it, or starts inside the layer or above it; at that layer, with its heights, what is left of it and the domain's heights ([the two routes](geometry_document.md)) |
| `I-CIRCLE-SIDES` | a document meshed from geometry regions in which a circle, whole or cut, has only 16 sides, the fewest, because `mesh.element_size` is above 0.74 of its radius; at `mesh.element_size`, once for each circle, with the size below which it gets more ([the hand-off](geometry_engine.md#the-meshine-hand-off)) |
| `I-ACCEPT-UNUSED` | an `accept` names a warning that stays open, because it stands where that warning is not accepted: `W-PIECE-DROPPED` on the geometry (the mesh raises it, so it belongs in the physics entry), `W-MAGNITUDE` in the physics entry (it belongs beside the value). The message gives the place. An `accept` for a warning that did not come up is not noted, nor one beside a value when the open warning is about another value |
| `I-CHECKED-AT-RUN` | `simcase validate` only, for a `thermal.phase_change2d` region document: a wall held at the isothermal melting temperature of a region, or two boundary names that may share mesh edges (a side and a selection on it, or a natural condition beside a prescribed temperature). Which regions a wall touches and which edges a name holds are known only on the mesh, so `run` checks them and refuses there; the exit code stays 0 ([phase change](thermal_phase_change2d.md#material-regions)) |
| `W-P1-LOCKING` | a static mechanics document (`mechanics.elasticity2d`, `mechanics.thermoelastic2d`, `mechanics.elasticity3d`, `mechanics.thermoelastic3d`, `mechanics.contact2d`, `mechanics.cohesive2d`, `mechanics.hyperelasticity3d`) whose linear cells are too stiff for its load, in bending or near incompressibility, or one of plasticity at `element_order` 1 (`mechanics.plasticity3d`, `mechanics.finite_strain_plasticity3d`) that [locks](../galerkin/plastic_locking.md#in-documents), at `physics.<name>.element_order`; otherwise at `mesh.element_size` or `mesh.subdivision_count`, after the solve, with the estimated error ([estimate and limits](../galerkin/stress_recovery.md#in-documents)); or a modal, harmonic, vibro-acoustic, transient or buckling document, or a piezoelectric one, at `element_order` 1, at `physics.<name>.element_order` (at `mesh.element_size` with `connections` or when the shape of the body [shows it too](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)), or one of explicit dynamics ([estimate and limits](../galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff)); or a topology optimization whose final design its elements are too stiff for, at `mesh.element_size` ([what a run says](mechanics_topology2d.md#what-a-run-says-about-its-design)) |
| `W-MEAN-DILATATION-SOFT` | a `mechanics.finite_strain_plasticity3d` document at `element_order` 2 whose mean-dilatation elements are too soft for the bending they carry, usually fewer than 3 through the thickness; at `physics.<name>.mean_dilatation`, after the solve ([table](mechanics_finite_plasticity3d.md#the-soft-element-warning)) |
| `W-LOAD-STEPS` | a `mechanics.plasticity3d` path with so few load factors that its displacements or reactions are off by more than 5 %; at `physics.<name>.load_factors` or `load_cases`, after the solve ([estimate and limits](../galerkin/plastic_steps.md)). On a `mechanics.finite_strain_plasticity3d` path, load steps so large that this may be so, or with `load_step_check` is ([rule](mechanics_finite_plasticity3d.md#the-load-step-warning)) |
| `W-SMALL-STRAIN` | a frame whose deflection or stability [its own test](frame3d.md#what-a-run-says-about-its-own-answer) finds wrong, or a linear static, plate, shell or `mechanics.transient3d` result that turns by more than 0.3 rad, strains by more than 5 %, or whose deflection large-deformation theory would change by more than about 10 %; at `physics.<name>`, after the solve ([small-strain theory](mechanics_elasticity3d.md#small-strain-theory)) |
| `W-FEW-TIME-STEPS` | a `mechanics.transient3d` motion with fewer than 10 time steps per period, or whose history runs late over many periods; at `study.time`, after the solve ([too few time steps](../galerkin/structural_transient3d.md#too-few-time-steps)) |
| `W-RESONANCE-SKIPPED` | a `mechanics.harmonic3d` sweep of 5 frequencies or more with a resonance between them whose largest amplitude is more than 10 % above every one listed (`I-RESONANCE-SKIPPED` with 3 or 4 frequencies); at `physics.<name>.frequency`, after the solve, with its frequency and amplitude ([finding a resonance](mechanics_harmonic3d.md#finding-a-resonance)) |
| `W-CELLS-ACROSS` | a 3D flow document (`flow.stokes3d`, `flow.navier_stokes3d`, `flow.transient_navier_stokes3d`, `thermal.conjugate3d`) whose mesh blocks a passage, has fewer than 1.5 cells across one between facing no-slip walls or fewer than 4 free velocity nodes in its narrowest section, or whose steady inlet brings no fluid because earlier names hold its every node; at `mesh.element_size`, after the solve, with the place ([3D flow](flow3d.md#limits)) |
| `W-CONCENTRATION-LAYER` | a steady `species.transport2d` result whose elements are too thick for the layer in which a reaction or a flow changes a concentration: concentrations and total rates can be off although the balance closes; at `physics.<name>.species.<species>`, with the place and an element size ([species transport](species_transport2d.md#results)) |
| `W-CONCENTRATION-RANGE` | a `species.transport2d` result in which a concentration leaves the range of the prescribed, bulk and initial ones by more than 1 % on a side where nothing makes or uses the species; at `physics.<name>.species.<species>` ([species transport](species_transport2d.md#results)) |
| `W-INFLOW-NO-INLET` | a `species.transport2d` document or result in which the velocity enters a boundary where a species has neither a prescribed concentration nor a mass transfer; at the boundary's `prescribed_concentration` path, naming the species ([species transport](species_transport2d.md#results)) |
| `W-RADIATION-THIN`, `W-RADIATION-LAYER`, `W-RADIATION-NEGATIVE`, `W-RADIATION-ENGINE` | the engine's warnings on a `thermal.participating_radiation2d` solve: P1 in a thin medium, cells coarse for the boundary layers, negative radiation, any other ([refusals and warnings](participating_radiation2d.md#refusals-and-warnings)) |
| `W-AXISYMMETRIC-FLUX` | an axisymmetric `em.magnetostatics2d`, `em.eddy_current_axisymmetric` or `em.transient_eddy2d` solve whose mesh is too coarse for the flux beside a large permeability; at `physics.<name>`, with the share by which inductance and energy are too low and how many times smaller the elements must be ([why](../galerkin/magnetostatics.md#flux-beside-a-large-permeability)) |
| `W-MHD-HARTMANN-LAYER`, `W-MHD-SIDE-LAYER`, `W-MHD-TURBULENT`, `W-MHD-WALL`, `W-MHD-ENGINE` | a `flow.mhd_duct2d` or `flow.mhd2d` solve: too few cells across a Hartmann or side layer where the solved velocity is too coarse as well, with the `mesh.controls` entry to add; laminar flow not certain; a thin wall that conducts too well for the arithmetic; any other engine warning ([liquid-metal documents](mhd2d.md#diagnostics)) |
| `W-MHD-END-FIELD`, `W-MHD-SHORT-DUCT`, `W-MHD-FACTORIZATION`, `W-MHD-MEMORY` | a `flow.mhd3d` document or solve: the magnet's field has not reached its limit where the duct ends; the duct ends too near to the magnet's end for its currents or its flow; the slower factorization answered; several GB of memory. It also gives the codes of the row above, with `grid_refinement` as the remedy ([3D liquid-metal duct](mhd3d.md#diagnostics)) |
| `E-MHD-CRITICAL-HEATING`, `W-MHD-NEAR-CRITICAL`, `W-MHD-OWN-HEAT`, `W-MHD-NOT-DEVELOPED`, `W-MHD-AXIAL-CONDUCTION`, `W-MHD-ENTRY-MESH` | a `thermal.mhd_duct2d` solve: heating at which a vertical duct has no unique developed flow (refused), or above half of it; the flow's own heat not small beside the heating; an outlet that is not developed; conduction along the duct not small; a heated layer thinner than a cell. It also gives the codes of `flow.mhd_duct2d` ([heat in liquid-metal ducts](mhd_duct_heat2d.md#diagnostics)) |
| `W-EHL-FILM-GRID`, `W-EHL-GRID-EDGE`, `W-EHL-STARVED`, `W-EHL-RANGE`, `W-EHL-ROUGHNESS`, `W-EHL-FRICTION`, `W-OIL-EXTRAPOLATED`, `I-EHL-SPIKE` | a `mechanics.elastohydrodynamic_contact` document: the film or the grid, a short inlet, the range of the solver, a film not much thicker than the roughness, friction with sliding, an oil outside the temperatures of its data sheet, a pressure spike set by the grid ([lubricated contacts](elastohydrodynamic_contact.md#diagnostics)) |
| `W-ENCLOSURE-BALANCE` | a `thermal.steady3d` result with `enclosure_radiation` in which a closed or almost closed enclosure exchanges with its ambient temperature more than 3 % of the heat its surfaces exchange with each other; at `physics.<name>.enclosure_radiation` ([radiation exchange](thermal_enclosure_radiation.md#results)) |
| `W-BOUNDARY-LAYER-MESH` | an `acoustics.thermoviscous2d` document whose mesh does not resolve the boundary layers at the walls or where a wall meets a driven or open end, or the wavelength; at `mesh.element_size`, judged at the highest frequency before the solve; or, after it, a boundary whose mean velocity or end impedance is over 1 % from the one given ([thermoviscous acoustics](acoustics_thermoviscous2d.md#which-wall-model)) |
| `W-WAVELENGTH-MESH` | an `em.driven3d` document whose elements are too long for the guided wave, so that the scattering parameters may be off by more than 0.05; at `mesh.element_size`, once the scattering matrix is solved ([driven guides](em_driven3d.md#is-the-mesh-fine-enough)); or an `em.cavity3d` mode with too few cells per wavelength, after the solve ([cavities](cavity3d.md#is-the-mesh-fine-enough)); or an `acoustics.pressure3d` or `acoustics.modes3d` result whose cells are too large for its waves ([cells for waves](../galerkin/wave_cells.md)); or an `em.tm0_axisymmetric` document whose mesh is coarse for its field ([TM0 ports](em_axisymmetric.md#tm0-ports-emtm0_axisymmetric)); or a `mechanics.explicit_dynamics3d` load or prescribed motion that sends waves too short for the elements, after the run ([after the run](mechanics_explicit3d.md#after-the-run)) |
| `W-SKIN-DEPTH` | an `em.eddy_current3d`, `em.induction_heating3d` or sine-driven `em.transient_eddy3d` document whose conductors are meshed too coarsely for their skin depth: the loss and the resistance may be off by more than 3 %; at `mesh.element_size`, after the solve ([3D eddy currents](em_magnetic3d.md#is-a-conductors-mesh-fine-enough-for-its-skin-depth)). Also an `em.eddy_current2d`, `em.eddy_current_axisymmetric`, `em.induction_heating_axisymmetric` or sine-driven `em.transient_eddy2d` document with less than one element per skin depth at a conductor's surface ([2D eddy currents](em_eddy_current2d.md#results)) |
| `W-PORT-NEAR` | an `em.driven3d` document with a port so near a discontinuity that higher modes reach it: the scattering parameters may be off however fine the mesh is; at `physics.<name>.ports`, after the solve ([driven guides](em_driven3d.md#is-a-port-far-enough-from-the-dielectric)); or an `em.tm0_axisymmetric` document whose modes above TEM reach a port ([TM0 ports](em_axisymmetric.md#tm0-ports-emtm0_axisymmetric)) |
| `W-LAYER-RETURN` | an `em.driven3d` document whose matched layer sends part of the wave back: a stronger layer changes the scattering parameters by more than 0.02; at `physics.<name>.pml.pml_thickness`, after the solve ([matched layer](em_driven3d.md#a-matched-layer-the-guide-goes-on-or-opens-into-space)) |
| `W-EDGE-ORDER` | an `em.driven3d` document with `element_order` 1 and a sharp metal edge inside the guide, where the field is unbounded: up to 0.14 off in the checked cases; at `physics.<name>.element_order`, after the solve. Use `element_order` 2 |
| `I-MESH-CONDUCTOR-EDGES` | info: the mesh of an `em.driven3d` document is graded to the sharp edges of the metal inside the guide; at `mesh.conductor_edge_size` |
| `W-MOVING-AXIAL-FIELD` | an `em.moving_conductor3d` document whose uniform applied field has a part along the axis of a rotating body: more than 5 % of the rest of the body's loss is made by the mesh; at `physics.<name>.motion.<entry>`, after the solve ([moving conductors](em_moving_conductor3d.md#limitations)) |
| `W-CONTACT-LARGE-SLIDING` | a `mechanics.contact2d` result with small sliding in which a contact node moved farther along the surface than its master edge is long; at `physics.<name>.contact.<pair>` ([contact](mechanics_contact2d.md)) |
| `W-CONTACT-COARSE`, `W-CONTACT-PRESSURE` | a `mechanics.contact2d` or `mechanics.contact3d` result whose contact patch has too few elements for its force and pressure, or only for the largest pressure; at the contact pair, after the solve ([elements across the contact](mechanics_contact3d.md#elements-across-the-contact)) |
| `W-PLATE-THICK` | a `mechanics.plate2d` plate thicker than half the length across from its held sides, where plate theory no longer holds; often a thickness or a rectangle in the wrong unit ([a shelf](mechanics_shell.md#a-shelf-the-supports-decide-the-answer)) |
| `W-PLATE-MESH` | a plate document, or one of a shell on a plane, whose mesh is too coarse, or its cells too long, so that the deflection or the moments are off by more than 3 % by its estimate; after the solve ([plates](mechanics_shell.md#plates-estimated-in-every-run)) |
| `W-SHELL-MESH` | a document of a curved shell (static, frequencies or buckling) whose cells are so long, most often around its curve, that a finer grid changes the largest displacement, a frequency or the lowest load factor by more than 5 %; or whose cells look that long when the finer grid is too large to be solved; after the solve ([curved shells](mechanics_shell.md#curved-shells-solved-again-where-the-cells-are-long)) |
| `W-SHELL-THICK` | a static or buckling document of a cylinder or sphere thicker than 0.1 of its radius with a pressure: the load acts on the middle surface, and the stresses are too low ([thick shells](mechanics_shell.md#pressure-on-a-thick-curved-shell)) |
| `W-POINT-STRESS` | a static plate or shell whose largest stress is at a point force, or is there after two halvings of the cells: it grows with every finer mesh ([point forces](mechanics_shell.md#the-stress-under-a-point-force)) |
| `W-LAYER-SHEAR` | a plate or shell of layers whose deflection, frequency or load factor is off by more than 5 % because its layers do not have the default `shear_correction_factor`, or because plate theory itself does not hold for so soft a core; after the solve ([layers](mechanics_laminate.md#soft-cores-the-shear-stiffness-of-the-layers)) |
| `W-FACE-WRINKLING` | a plate or shell of layers whose stiff skins buckle on their own on the soft core below plate theory's buckling load, or near the load of a static document; after the solve ([wrinkling](mechanics_laminate.md#skins-that-wrinkle)) |
| `W-CRACK-GRID` | an edge crack in `mechanics.elasticity2d` whose grid is too coarse for the stress intensity factors at the tip; at `mesh.subdivision_count`, after the solve ([crack grids](mechanics2d.md#grids-too-coarse-for-the-crack)) |
| `W-CLOSE-MODES`, `W-RIGID-MODES` | a response spectrum result whose combination takes peaks as unrelated although natural frequencies lie close together (SRSS), or although the modes lie in the rigid range of the spectrum and peak together ([response spectrum](mechanics_response_spectrum3d.md#results)) |
| `W-FATIGUE-SIGN` | a fatigue life whose equivalent stress misses a change of sign of the stress, so that the life can be far too long ([fatigue](fatigue_life.md#results)) |
| `W-CURRENT-STEP` | an `em.transient_eddy2d` or `em.transient_eddy3d` document whose current is switched on or jumps within one time step: that step's voltage and field depend on the step ([2D](em_transient_eddy2d.md#results), [3D](em_transient_eddy3d.md#saturable-iron)) |
| `I-VERY-HOT` | a heat solve of solids (`thermal.*`, `joule.*`, `thermoelectric.*`, `em.induction_heating*`, thermoelasticity) whose hottest temperature, at any time, is above 4000 K, where almost no solid stays solid: a voltage or a power whose size or unit may be wrong; at `physics.<name>`, with that temperature and the entry's own sources of heat. Not given where the document itself gives a temperature above 4000 K, nor for the types with a fluid (`thermal.buoyant2d`, `thermal.conjugate2d` and the like), nor for a [multiphysics document](multiphysics_document.md), whose temperatures you check yourself. It is a note: `--strict` does not stop on it |
| `I-CRACK-RUN` | a phase-field crack that grew between two load factors: the peak of the reaction may lie between them, above the largest stored one; with both factors and a bound ([between two factors](mechanics_phase_field_fracture2d.md#a-crack-that-runs-between-two-load-factors)) |
| `I-CORNER-MAXIMA` | a flow in which two prescribed velocities that differ meet at a corner: the largest pressure and wall shear there grow with every refinement ([flow results](flow2d.md#results)) |
| `W-ENGINE` | any run: a solver or a library under it gave a Python warning that has no code of its own; the message starts with its class |
| `W-ROTOR-STEP` | an electric machine whose rotor turns by unequal steps on the sliding circle, so that induced voltages and currents can be wrong; the document types of this release, with one speed and even times, do not reach it ([rotating machines](em_rotating_machine2d.md)) |
| `W-LENGTH-SCALE` | a `mechanics.phase_field_fracture2d` document whose `length_scale` is more than ten times the body, as with a wrong unit ([fracture](mechanics_phase_field_fracture2d.md)) |
| `W-MODE-WINDOW` | an `em.modes2d` run whose box is small: at `geometry`, its walls shift the index of a mode; at `physics.<name>.mode_count`, fewer modes were found than asked and the walls may have pushed one below the cladding index ([the window and the mesh](waveguide_tutorial.md#what-the-run-estimates)) |
| `W-STATIC-MODES` | an `em.modes2d` run whose wavelength is at a cutoff of the box, so that static solutions can appear among the modes |
| `W-THIN-FILM` | a `flow.thin_film2d` result outside a limit of the film model or its mesh; the message starts with the code in `film_warnings` ([thin films](thin_film2d.md)) |
| `W-BOUNDARY-LAYER-RANGE` | an `acoustics.thermoviscous2d` document with `"wall_model": "boundary_layer"` whose walls are within ten boundary layers of each other or as tightly curved; at `physics.<name>.wall_model` ([thermoviscous acoustics](acoustics_thermoviscous2d.md#which-wall-model)) |
| `W-SOLID-WAVELENGTH-MESH`, `W-FLUID-WAVELENGTH-MESH`, `W-NARROW-GAP-MESH`, `W-WET-SURFACE-MESH`, `W-RESPONSE-MESH`, `W-SLOW-COUPLING`, `W-POINT-NEAR-SURFACE`, `W-EXTERIOR-ACOUSTICS` | a warning of the solver of a `mechanics.vibroacoustic_exterior3d` document, in its own words, after the solve ([when and where](mechanics_vibroacoustic_exterior3d.md#warnings)) |
| `W-SECTOR-ODD-CELLS` | an `em.rotating_machine2d` or `em.rotating_machine_static2d` document in which a sector, or a gap between two, spans an odd number of cells, so that even a symmetric machine gets a false torque; at the layer's `sectors`, naming the sectors and the doubled `angular_divisions` ([cell diagonals](em_rotating_machine2d.md#cell-diagonals)) |
| `W-TORQUE-MESH` | an `em.rotating_machine2d` or `em.rotating_machine_static2d` run whose largest torque is more than 2 % from that of quadratic elements on the same mesh, at `geometry.machine.angular_divisions`, with the divisions to use ([torque and mesh](em_rotating_machine2d.md#a-mesh-too-coarse-for-the-torque)) |
| `W-TRANSMISSION-END` | an `acoustics.thermoviscous2d` document whose `transmission.to` boundary has an impedance more than 1 % from the gas's ρc, so that the end reflects and the transmission loss is not the usual one, at `physics.<name>.transmission.to`; or whose power transmission coefficient is above 1, at `physics.<name>.transmission`; or where the sound at `from` or `to` need not be, or is not, a plane wave, at `physics.<name>.transmission.from` or `.to` ([thermoviscous acoustics](acoustics_thermoviscous2d.md#results)) |
| `E-INFLOW-DIRECTION`, `E-INFLOW-SUBSONIC`, `E-EXTRAPOLATED-INFLOW` | a `flow.compressible2d` document whose subsonic inflow direction does not point into the domain at some edge, whose supersonic inflow state is subsonic (the message gives its total pressure and temperature), or whose initial state enters a supersonic outflow at a normal Mach number of 1 or more; refused before the first step at the condition's path ([compressible flow](compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions)) |
| `W-INFLOW-SUBSONIC-EDGES`, `W-EXTRAPOLATED-INFLOW`, `W-OUTFLOW-PRESSURE-IGNORED`, `W-OUTFLOW-BACKFLOW`, `W-OUTFLOW-SHOCK-HELD`, `W-INFLOW-CLIPPED` | a `flow.compressible2d` document or result in which an inflow or outflow condition is misused: from the initial state in validate where the document proves it, and from the engine's misuse counts per boundary tag in the run; at the condition's path ([compressible flow](compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions)) |
| `W-LOW-MACH`, `W-SHORT-END-TIME`, `W-NOT-STEADY`, `W-WEAK-SHOCK-LIMITER` | a `flow.compressible2d` document whose largest inflow Mach number is below 0.2 (or whose run ends with the engine's low-Mach warning), a single study shorter than one transit of the domain or still changing at its end, or the default limiter with a jump of pressure ratio below 1.3 ([compressible flow](compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions)) |
| `W-POROUS-RANGE` | an `acoustics.pressure3d` or `acoustics.thermoviscous2d` document whose porous absorber is outside its model's range at a listed frequency, or has a viscous length above the thermal one; at `physics.<name>.porous_regions.<region>` ([porous absorbers](acoustics_porous_regions.md#warnings-and-refusals)) |
| `W-POROUS-MESH` | the same documents, when the longest element edge in a porous region is too long for the wave in the material at the highest frequency; at `mesh.element_size` |
| `W-POROUS-FRAME` | the same documents, when `outward_normal_velocity` drives a face of a porous region, or one of its `acoustic_screens` is a mass on it: a frame on a vibrating wall moves with it, which the models leave out; at `physics.<name>.porous_regions.<region>` ([when the frame matters](../galerkin/porous_acoustics.md#when-the-frame-matters)) |
| `W-ABSORPTION-PLANE-WAVE` | the same documents with `absorption`, when the sound at that boundary is not a plane wave (no coefficient is given) or the frequency is above its first cut-on; at `physics.<name>.absorption` ([results](acoustics_porous_regions.md#results)) |
| `W-BAND-RESOLUTION` | the same documents with [one-third octave bands](acoustic_bands.md), when a resonance between the frequencies solved makes a band value wrong, or when that could not be judged; at `physics.<name>.frequency` |
| `W-PERFORATED-PLATE-RANGE` | an `acoustics.thermoviscous2d` or `acoustics.pressure3d` document whose perforated plate is outside the range of its model; at `physics.<name>.perforated_plates.<plate>` ([perforated plates](acoustics_perforated_plates.md#warnings-and-refusals)) |
| `W-PERFORATED-PLATE-RIM` | an `acoustics.pressure3d` document, after meshing, whose perforated plate or screen ends inside the gas, where its linear elements are inaccurate; the same path ([three dimensions](acoustics_perforated_plates.md#three-dimensions)) |
| `W-PERFORATED-PLATE-LEVEL` | the same documents, after the solve, when the gas in the holes moves so fast that jets are estimated to add more than 10 % to the plate's resistance ([loud sound](acoustics_perforated_plates.md#loud-sound)) |
| `W-POTENTIAL-JUMP` | an `em.transient_electroquasistatic2d`, `em.electroquasistatic2d`, `em.transient_electroquasistatic3d` or `em.electroquasistatic3d` result in which two conductors at different potentials meet with no gap: the charge or current near their corner grows without bound as the elements shrink, so it is a value of the mesh. At `admittance_matrix` whatever the written potentials ([electroquasistatics](em_electroquasistatic2d.md#warnings)) |
| `W-CHARGE-REVERSAL`, `W-QUASISTATIC` | an `em.transient_electroquasistatic2d` (or `3d`) result with a step so long that the solve reverses a relaxing charge, at `study.time`; an `em.electroquasistatic2d` (or `3d`) result at a frequency and size where the missing induction or wave propagation matters, at `physics.<name>.frequency` ([electroquasistatics](em_electroquasistatic2d.md#warnings)) |
| `W-POTENTIAL-JUMP` | an `em.electrostatics2d`, `em.electrostatics3d`, `electrochemistry.secondary2d` or `electrochemistry.tertiary2d` result in which two boundaries at different potentials meet with no gap: the charge or current near their corner grows without bound as the elements shrink, so it is a value of the mesh. In `em.charged_particles3d` the electric field, and with it the largest field and paths close to the corner. Also at `capacitance_matrix`, whose conductors are 1 V apart whatever potentials are written ([electrostatics](em_electrostatics2d.md#shared-nodes-the-order-of-prescribed_electric_potential-decides)) |
| `W-CONCENTRATION-JUMP` | a `species.transport2d` or `electrochemistry.tertiary2d` result in which two boundaries fix a species at different concentrations and meet with no gap: the diffusive inflow of each grows in size without bound as the elements shrink, so it is a value of the mesh; their sum is not affected ([species transport](species_transport2d.md#results)) |
| `W-PRESCRIBED-INFLOW` | a `species.transport2d` result in which an inlet's advective inflow of a species is off that of its `prescribed_concentration` by more than 1 % of the largest one prescribed: it meets an inlet of another concentration at a corner, and one node cannot hold two values. The solution is returned; the difference falls with the element size ([species transport](species_transport2d.md#results)) |
| `W-SKIN-DEPTH` | an `em.eddy_current3d`, `em.induction_heating3d` or sinusoidal `em.transient_eddy3d` result whose cells on a conductor's surface are higher than half its skin depth; at `mesh.element_size`, after the solve ([skin depth](../galerkin/wave_cells.md#skin-depth)); or an `em.eddy_current2d` or `em.induction_heating_axisymmetric` result with less than one element per skin depth at a conductor's surface ([how it is counted](em_eddy_current2d.md#results)) |
| `W-CONDUCTOR-LOSS-MESH` | an `em.eddy_current3d` or `em.induction_heating3d` result whose cells make the loss of a conductor more than 5 % too high by estimate, as in a thin sheet in a field along it; at `mesh.element_size`, after the solve ([thin sheets](../galerkin/wave_cells.md#thin-sheets)) |
| `W-ABSORBING-GUIDE` | an `em.driven3d` result with an absorbing face at the end of a guide, which reflects part of the mode; at `physics.<name>.absorbing`, after the solve ([absorbing face](../galerkin/wave_cells.md#an-absorbing-face-at-the-end-of-a-guide)); an `acoustics.pressure3d` result with [an end of impedance ρc that sends waves back](../galerkin/wave_cells.md#the-impedance-ρc-at-the-end-of-a-duct), at `physics.<name>.specific_acoustic_impedance` |
| `W-METAL-START` | an electroquasistatics run in time whose voltage jumps at the first instant on a body with metal: the loss and the conduction currents there, before the metal's charge has moved, mean nothing |
| `W-CHARGE-TIME-STEP`, `W-FIELD-RESOLUTION` | an electroquasistatics result whose time steps, judged from a run with every step halved, leave more than about 3 % of error in a charge or a current, or whose mesh, judged from the field's change between elements, more than about 2 % in a charge, a current, a loss or an admittance ([electroquasistatics](em_electroquasistatic2d.md#warnings)); of `em.electrostatics3d` the mesh alone, in a charge, a capacitance or the stored energy ([3D electrostatics](em_electrostatics3d.md#warning-a-coarse-mesh)). `em.electrostatics2d` and `em.magnetostatics2d` judge the mesh alone too, in a charge or a flux linkage and the energy ([2D electrostatics](em_electrostatics2d.md#warning-a-coarse-mesh), [2D magnetostatics](em_magnetostatics2d.md#warning-a-coarse-mesh)) |
| `W-CHARGE-NOT-JUDGED` | an `em.electrostatics3d` solve with `"solver": "amg-pcg"` and no `capacitance_matrix`: the mesh was not judged for the charges of the named conductors ([3D electrostatics](em_electrostatics3d.md#warning-a-coarse-mesh)) |

`W-WIEDEMANN-FRANZ` and `W-SOUND-SPEED` are never raised: `W-MATERIAL-PAIR` judges both.
Not checked yet: `W-TIME-SCALE`, `W-STRAIN-LARGE`,
`W-DATUM-FAR`, `W-LIBRARY-RATIO`, `W-TEMPERATURE-RANGE`, `W-EFFECTIVE-INDEX-RANGE`,
`W-ANISOTROPY-MISSING`, `I-VERTEX-SNAPPED`, `E-SCALE-MISMATCH`.
A rectangle document has no tagged length, so only the extent line and the
millimetres-as-metres pattern show a mis-declared rectangle.

### Celsius written as kelvin in lists

The shared `W-CELSIUS-AS-KELVIN` reads the lists of temperatures the reader converts as well as single values: a
tagged array (`{"unit": "K", "values": [...]}`), a short list of quantity strings and a `valid.temperature` range
`[lo, hi]`. Ten slots of the slot table take a list of absolute temperatures: the temperature axis of a
`thermal_conductivity`, `electrical_conductivity` or `seebeck_coefficient` table (`materials.<m>.<property>.temperature`),
the `valid.temperature` range of a `linear_resistivity` conductivity (in `materials` and in a `joule.temperature2d`
entry), the two `temperature` values of a lubricant's `data_sheet` (`mechanics.elastohydrodynamic_contact`; checked as
an axis), and `prescribed_temperature.<boundary>` of `thermal.transient2d`, `thermal.transient_buoyant2d`,
`thermal.phase_change2d` and `thermal.phase_change3d`.

- Every element of a prescribed list counts for "another temperature of at least 250 K", in whatever unit it is
  written. A table's temperature axis or a `valid` range counts only when all its points are at or above 150 K: a
  copper table from 4 K to 300 K is no evidence that a 77 K wall is a slip, so a cryogenic document beside it stays
  silent, while a table of 250 to 500 K beside a 25 K wall still warns there.
- A list of prescribed temperatures warns when any of its elements written in K or mK is below 150 K: a wall list
  `{"unit": "K", "values": [295, 70, 70]}` beside a 300 K ambient warns.
- A table's temperature axis, and a `valid` range, warns only when every point is below 150 K. A cryogenic table that
  starts at 4 K or 77 K and reaches room temperature stays silent beside a 300 K wall; an axis in °C written as K,
  20 to 120, is caught.
- One warning per list path. It names the elements below 150 K by place and value (`values[1] = 70 K`) and suggests
  the list in °C: a tagged array's `unit` becomes `degC`; in a short list or a range each element written in K or mK
  keeps its number with `degC`.
- It is acknowledged by an `accept` on the list's value object,
  `{"value": {"unit": "K", "values": [...]}, "accept": {"W-CELSIUS-AS-KELVIN": "<reason>"}}`. An `accept` in the
  physics entry does not acknowledge it, as for the other value warnings (`I-ACCEPT-UNUSED`). Under `--strict` an
  open one gives exit code 3.
- In a `thermal.phase_change2d` or `thermal.phase_change3d` document the kind's own rule
  ([range warnings](thermal_phase_change2d.md#range-warnings)) warns at a prescribed list first; this rule adds none
  at that path, so each path has one warning.
- A kind that refuses a document temperature outside a table's axis or `valid` range (`E-OUTSIDE-VALID`, for example
  in `thermoelectric.steady3d` and `joule.temperature2d`) refuses an axis in °C written as K beside a 300 K
  temperature; the warning comes beside the refusal and says why.

What stays silent:

- a list whose elements are all at or above 150 K, such as 160 to 400 written as K but meant in °C;
- a table axis that reaches 150 K or above anywhere, such as an axis in °C written as K from 20 to 200;
- a list in °C or °F: it is converted, not written in K;
- a list of a document with no other temperature of at least 250 K (outside the phase-change kinds, whose own rule
  warns below 150 K whatever the other temperatures are).

The 150 K and 250 K numbers are those of the single values. Temperatures that a kind reads outside the slot table,
and `study.values` of a sweep, are not checked as lists.

The repository's own documents give no `W-CELSIUS-AS-KELVIN`, before this rule read lists and after: 654 documents,
the JSON under `examples/` and `tests/` (documents inside fixtures included), the examples registry and every
`*_examples.py` module, the Studio examples, and for each physmat temperature table and thermomechanical record a
document of a kind that reads it beside a 300 K boundary temperature, with each table's temperature points also written
inline as a k(T) axis. Four thermomechanical records, `tin`, `silicon_carbide`, `fr4_in_plane` and
`underfill_generic`, give no thermal conductivity, and no kind that reads a temperature names them; none of them has
a temperature axis.

C1 (g), the three cryogenic tables: the rule reads only a table's temperature axis, so the test writes the real
temperature ranges of copper (4 to 300 K), silicon (77 to 400 K) and bismuth telluride (100 to 400 K) with made-up
property values, and says so; the registration was amended to this before the test was written. The three give no
warning beside a 300 K boundary temperature.

### Properties that do not go together

`W-MAGNITUDE` looks at one value at a time. Its range must hold air and steel, rubber and diamond, so 7.85 kg/m³ passes as a density and
200 MPa as a Young's modulus. Together with the rest of the material they are not possible. `W-MATERIAL-PAIR` judges combinations whose
range over ordinary uniform materials is narrow:

| Combination | For | Ordinary uniform materials |
|---|---|---|
| √(E/ρ) | any solid; ρ > 4500 kg/m³ | 5 to 25,000 m/s; ≥ 700 m/s |
| E beside k | k ≥ 50 W/(m K) | ≥ 0.5 GPa |
| E·α | any | ≤ 10 MPa/K |
| α beside k | k ≥ 8 W/(m K), isotropic | ≥ 2e-7 1/K |
| yield stress/E | any, the upper limit from E = 0.1 GPa | 3e-6 to 0.3 |
| k/(ρc) | any | 1e-8 to 3e-3 m²/s |
| ρc | k ≥ 2 W/(m K); ρ ≥ 500 kg/m³ | ≥ 3e4; ≥ 4e5 J/(m³ K) |
| ρ beside k | k ≥ 2 W/(m K) | ≥ 30 kg/m³ |
| viscosity | ρ < 100; 100 to 600; ≥ 600 kg/m³ | 3e-6 to 3e-4; ≥ 2e-6; ≥ 3e-5 Pa s |
| Prandtl number | ρ < 100 kg/m³; any other | 0.1 to 5; ≥ 0.002 |
| speed of sound | any; ρ ≥ 900 kg/m³ | 50 to 12,000; ≥ 400 m/s |
| ρ × (speed of sound)² | ρ < 50 kg/m³ | 100 Pa to 100 MPa |
| k/σ | σ ≥ 1e5 S/m, the upper limit from 1e6 | 5e-7 to 2e-3 V²/K |
| S²σ/k | any | ≤ 0.01 1/K |
| ρ, E beside σ | σ ≥ 2e6 S/m | ≥ 200 kg/m³, ≥ 0.5 GPa |

E is `youngs_modulus` (or the largest entry of `elasticity_tensor`), ρ `mass_density`, k `thermal_conductivity`, c `specific_heat_capacity`
(ρc also `volumetric_heat_capacity`), α `linear_expansion_coefficient`, σ `electrical_conductivity`, S `seebeck_coefficient`.

```text
with youngs_modulus 2e+11 Pa and mass_density 7.85 kg/m^3, the speed of sound in this solid is 159600 m/s; ordinary uniform
materials have 5 to 25000 m/s. Is mass_density 7850 kg/m^3 or youngs_modulus 2e+08 Pa meant?
```

The message names each single value that, a thousand or a million times larger or smaller, mends all combinations. A material made up on purpose is
acknowledged on any value of the combination: `{"value": "7.85 kg/m^3", "accept": {"W-MATERIAL-PAIR": "<reason>"}}`.

**Where to use `accept`.** What stands for several materials at once, or is no ordinary matter, can be right and still be told. The value that the message
offers is then wrong: keep yours and write the reason beside it. In a review with 106 materials picked to be difficult, 24 were told, among them:

| Material | Told for |
|---|---|
| a winding taken as one material: σ along the wires, k across them (3e7 S/m, 0.8 W/(m K)) | k/σ |
| a polymer filled with tungsten or lead powder, as a radiation shield | √(E/ρ) of a dense solid |
| a soft thermal pad with carbon fibres (k 50 to 100 W/(m K), E 1.5 to 20 MPa) | E beside k |
| a carbon composite made to have no thermal expansion | α beside k |
| a metal foam, a stretchable conductor | E beside σ |
| an arc plasma, hydrogen at 2000 K | k/(ρc), ρ beside k |
| foam, or water with bubbles | viscosity, speed of sound |
| helium below about 15 K or hydrogen vapour below about 60 K, in a flow document that gives no temperature | viscosity |

What it does not see:

- **A material with one property, or with E and the Poisson ratio alone**, has nothing to compare.
- **A slip that looks like another real material.** Water with 1 Pa s could be an oil. A slip by ten is not looked for.
- **Dimensionless flow.** With a density of exactly 1 the viscosity is not judged.
- **Very cold parts.** Heat capacities fall to zero there: a document with a temperature below 100 K gets no combination with c, nor k/σ, nor the viscosity of a light fluid.
- A temperature table is told only when all of it is outside, and a combination not at all when one of its values already has `W-MAGNITUDE`.

Slips by a thousand that mostly stay silent, with their share on the 461 materials below:

| Slip | Silent | Because |
|---|---|---|
| electrical conductivity too small | 135 of 135 | it could be a semiconductor or an insulator |
| viscosity of a liquid too large | 125 of 125 | it could be a syrup or a melt |
| Seebeck coefficient too small | 10 of 10 | metals have such values |
| thermal conductivity of a liquid too large | 79 of 96 | it could be a liquid metal |
| yield stress too small | 77 of 142 | very soft pure metals have such values |
| thermal conductivity of a solid too large | 102 of 242 | a poor conductor becomes a metal |
| thermal expansion too small | 87 of 201 | glasses near zero; told for heat conductors only |
| Young's modulus too small | 75 of 233 | glass, stone and ceramics become a rubber; told when the material is dense or a conductor, or has a yield stress that does not fit |

How often it is right (2026-12-24, bands and criteria registered before the code; the function was given each material directly):

| Criterion | Gate | First list, 294 materials | After one amendment, new list of 461 |
|---|---|---|---|
| real materials told without need | ≤ 1 % | 9, **3.1 %, not met** | 3, 0.65 % |
| density a thousand times too small, not told before | ≥ 80 % told | 87.8 % | 85.5 % |
| Young's modulus a thousand times too small, not told before | ≥ 60 % | 82.3 % | 64.8 % |
| any property a thousand times too large or small, not told before | ≥ 50 % | 62.3 % | 61.4 % |
| the right value is among those offered | ≥ 95 % | 99.3 % | 99.4 % |

Of all 4,270 slips on the new list 46 % were told by `W-MAGNITUDE` before, 33 % are told now, and 21 % stay silent. The amendment freed the strength
of rubbers, very light solids and Kevlar. The three left are steel at 4 K, a copper foam of 8 % density and lunar soil in vacuum. Both lists were
written from memory by two authors who did not know the bands, not copied from a cited table. None of the 544 example documents and none of
physmat's materials is told.

## Diagnostics

New to warnings? [When a run gives a warning](../../guide/warnings.md) lists every code with what to do.

The diagnostics of a document form one append-only list (`doc.diagnostics`): no stage
removes or replaces an entry of another, and validating a document again appends only what is new.
Running a document again, also a `result.doc`, works on a copy with a new list from its current data: a note of the run before, such as a
mesh too coarse, does not stay in the new result when it no longer holds, and the earlier result keeps its own.
Codes are physmat's closed list. A **fix** keeps every SI value and may be applied
without asking (`"25K"` → `"25 K"`, `"12 ppm/degC"` → `"12 ppm/K"`, `2.0` → `2` for a count,
and a character alias `"1 µm"` → `"1 um"`); a **suggestion** may change the meaning (`"10 mPa"`
→ `"10 MPa"`) and is applied only by a person.

Severities: an error refuses the document; a warning is printed; an info is listed. Exit
codes of the command line: **0** valid (and the run succeeded), **1** run failure, **2**
document errors (also unreadable JSON and a missing file), **3** refused only because of
`--strict` (an unacknowledged warning, or `I-DATUM-ASSUMED`).

`run --strict` checks twice, for every physics type and for multiphysics documents:

- **Before the solve.** With an unacknowledged warning in the document, nothing is run and nothing is written.
- **After the run.** When meshing, solving or checking the result added a warning nobody acknowledged, the results
  are written and the exit code is 3. The message names the codes.

Without `--strict` such a run ends with 0. Either way the warnings are in `summary.json` under `diagnostics`, and
`run` prints them under "warnings raised by the run:" unless `--quiet` is set. A note of a run without a warning, such as
`I-VERY-HOT`, stands under "notes on the run:".
`simcase optimize --strict` and `simcase uncertainty --strict` follow the same rule: the model is checked before
the first run, and a warning raised by any of the runs gives 3 at the end, with the result written.

A solver, or a library under it, can also give a plain Python warning. Each one a run meets becomes a diagnostic at
`physics.<name>`, with its own code where there is one and `W-ENGINE` where there is none, so `--strict` counts it and
`accept` can acknowledge it. `W-ENGINE` can be any warning of any library, so its `accept` names each one, by the class of
the warning or by at least 12 characters of its text:
`"accept": {"W-ENGINE": {"NewEngineWarning": "<reason>", "the colour map": "<reason>"}}`. Every other one stays open.
The general codes of single kinds, `W-BUOYANT-ENGINE`, `W-LAMINATE-ENGINE`, `W-MHD-ENGINE`, `W-MOVING-ENGINE` and
`W-RADIATION-ENGINE`, take the same form. Where a message does not start with a class, name a part of its text.
Python shows the warnings as well. Notices to programmers, such as `DeprecationWarning`,
and what matplotlib says about a picture, such as a letter its font lacks, are left out.

`DocumentError` and `GeometryError` take `(message, *, path=None, code="E-CONTRACT",
diagnostics=())`. A refusal raised from one message, as every kind refusal is, prints exactly
that message and is recorded as one `E-CONTRACT` diagnostic (at the path the message starts
with). A refusal of the reader prints one line per error: an `E-CONTRACT` line as its
message, any other code as `<path>: <message> (<code>)`. A line names its path once: a
message that already starts with `<path>: `, once or more, keeps one, and the diagnostics keep
their messages as raised. Warnings and infos are in `.diagnostics`, not in `str()`.

## Command line

```bash
python -m simcase validate model.json [--json] [--strict]
python -m simcase run model.json [-o out] [-q] [--strict]
python -m simcase explain model.json [--json]
python -m simcase fix model.json [--in-place]
python -m simcase optimize spec.json [-o out] [--json] [--workers N] [--strict]
python -m simcase uncertainty spec.json [-o out] [--plan] [--resume] [--workers N] [--json] [--strict]
```

- `validate` prints the extent lines, the summary and every diagnostic; `--json` prints
  `{"valid", "extent", "diagnostics", "defaults_applied", "resolved_inputs"}`.
- `run` prints the extent lines and the diagnostics before it meshes, and refuses as
  `validate` would; its `log.txt` starts with the same lines.
- `explain` lists one row per input: path, authored text, SI value, canonical unit, the
  `length_unit` of a shape number; then one row per enum input (a physics `type`, a support,
  `model.type`, `element_order`, …) with its value as written and `"kind": "enum"`, printed
  `path: value`; then each default with its reason. The enum rows are in document order.
- `fix` applies every fix by replacing only the JSON string or number token at its path:
  every other byte (spacing, key order, line endings, a byte order mark) stays. It never
  applies a suggestion, lists what it did, and refuses to write unless every SI value the
  document resolved before is bit-identical after. Without `--in-place` it prints the result.

A format 0.2 document is refused by every command (exit code 2): `validate` and `run` print
its `E-FORMAT` refusal with what to write instead, and `explain` and `fix` refuse it. `simcase
geometry` refuses it by name too.

## Python

```python
from simcase import Document
from simcase import reader

doc = Document.load("model.json")       # .loads(text), .from_dict(obj); DocumentError on any error
doc, diagnostics = reader.check(text)    # without raising: for validate, explain, fix
```

| Member | Meaning |
|---|---|
| `doc.data` | the authored tree, never changed (numbers are `Decimal`, so `json.dumps` refuses it) |
| `doc.si` | the resolved SI tree: the keys of `data` without `accept`; a quantity string is its SI float, a tagged array or short list a list, a complex value a `complex`, a count an `int`, a shape number metres |
| `doc.exact(path)`, `doc.pm(path)`, `doc.um(path)` | the exact rational SI value; the pm count of a shape number; micrometres from the exact value (never `si / 1e-6`) |
| `doc.degrees(path)` | the angle number the mesher takes: the authored number when written in `deg` |
| `doc.authored(path)`, `doc.resolved_inputs()` | the authored token; `{path: {authored, value, unit[, length_unit]}}` |
| `doc.defaults_applied`, `doc.diagnostics`, `doc.extent_lines()` | as above |
| `doc.canonical_json(separators=(",", ":"))` | sorted, decimal-preserving JSON of `data`; for a 0.2 document the bytes `json.dumps(data, sort_keys=True, ...)` gave, used by the result-snapshot guards |
| `doc.source_bytes`, `doc.save(path)` | the bytes read; a 0.3 document saves them as read |
| `doc.with_value(path, si, exact)` | a copy with one resolved value replaced (a sweep point) |

`simcase.quantities` re-exports the registry functions (`q`, `convert`, `menu`, `quantity`,
`names`, `format`). `simcase.results_common` holds what every 0.3 result shares: value
objects `{"value", "unit"}`, tagged arrays, complex values under exp(−iωt), the
`field_*` maps, the summary envelope (`diagnostics`, `defaults_applied`, `resolved_inputs`,
`extent`, `timing.wall_time`), `metadata_json`, `model.json` (the authored bytes) and the
`log.txt` header. `simcase.export.inject_field_data` adds the VTU unit metadata: a
`<FieldData>` block with two `UInt8` arrays in ASCII, `units` and `conventions`, each the UTF-8
bytes of a JSON object (not `String`, which meshio 5.3 cannot read back; meshio drops field
data when it writes VTU itself). A `fields.npz` whose layout is in `export.RETIRED_LAYOUTS`
is refused by name; each kind's step fills that table when it replaces its identifiers.

## Checks

| Check | Test |
|---|---|
| Exact reading: one double for `"200 GPa"`, `"200000 MPa"`, `"2e11 Pa"`; `"25 degC"` is the double nearest 298.15; long literals from their text; micrometres and degrees handed on from the exact and authored values; `model.json` equals the bytes read; a Python dict resolves like its JSON text; BOM and UTF-16; `-0`; no shipped negative zero; `json.dumps` never called on `doc.data`; `str()` of refusals | `tests/simcase/test_reader.py` |
| `canonical_json()` gives `json.dumps`'s bytes for every example, built-in example and harness fixture | `tests/simcase/test_reader.py` |
| The frozen slot table equals its generator; quantity slots name registry quantities placed in documents or materials; every path of every converted example and fixture outside `physics`, `study.tracking` and `results.mode_overlap` (the kinds' own slots) matches exactly one slot; a path in no slot is `E-KEY-UNKNOWN` | `tests/simcase/test_slots.py` |
| `validate`, `run`, `explain`, `fix` and the exit codes; the result helpers; the VTU metadata read back through `xml.etree` and meshio; retired layouts | `tests/simcase/test_cli_units.py` |
| Version 1 geometry in 0.3: the picometre model that the numbers of the pre-batch geometry mean, the design velocity in any length unit and the geometry-lab view; a format 0.2 document refused by name; refusals with code and path | `tests/simcase/test_geometry_units.py` |
| Every check of the retired kernel contract (the format 0.2 `em.modes2d` validator that checked the kernel hand-off until C11b) is a format 0.3 refusal of the same defect, with its code and path; its tracking check of a vector sweep also stays on the hand-off, as before | `tests/simcase/test_units_em.py` |
| No stage passes diagnostics on by filtering note text (P2-9, a grep over `packages/simcase/src`) | `tests/simcase/test_reader.py` |

They run on a test-only kind (`tests/simcase/units_toy_kind.py`), so that they do not depend
on which built-in kinds read format 0.3 yet.

## Not done yet

- Each remaining code is raised by the kind that needs it, with its step (`E-SPECTRAL` is
  raised by `em.modes2d` for an entry with more than one spectral key, `I-DEFAULT-BOUNDARY` by
  heat, electric/Joule, mechanics and `em.modes2d`, `E-OUTSIDE-VALID` by `joule.temperature2d`,
  `W-GAUGE-ATMOSPHERIC` and `E-ABSOLUTE-AS-LOAD` by mechanics). `I-DEFAULT-BOUNDARY` looks at the curves or faces and not at
  the names: a side that a selection holds has its condition, and one that it holds in part is reported as "a part of" the side.
- The JSON Schema and generated documentation tables of the slots.
