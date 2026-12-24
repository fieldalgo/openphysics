# Thin film documents (`flow.thin_film2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/thin_film2d.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) · [Document format 0.3](document_format.md)

The type solves a film much thinner than it is wide by the Reynolds equation, through [`galerkin.thin_film`](../galerkin/thin_film.md): an oil film
with cavitation, a steady gas film with slip, or the gas squeezed under a vibrating plate. Forces are totals in N.

```python
from simcase import Document, run, examples

r = run(Document.from_dict(examples.EXAMPLES["thin_film_journal_bearing"]))
r.bearing()                 # load, attitude angle, torque, Sommerfeld number, in SI
r.summary()["film_friction_force"]
```

Shipped examples: [`thin_film_journal_bearing.json`](../../../examples/simcase/thin_film_journal_bearing.json),
[`thin_film_thrust_pad.json`](../../../examples/simcase/thin_film_thrust_pad.json) and
[`thin_film_squeezed_plate.json`](../../../examples/simcase/thin_film_squeezed_plate.json).

## Geometry, mesh and materials

A version 1 block with one `2d` component: the film seen from above, or a bearing surface unrolled along its circumference, meshed by `mesh.element_size`. Write
`"depth": null`: the film's thickness is its gap. The background needs a material; a void feature is a hole, whose border is the boundary `outer`. Every material gives one
constant `dynamic_viscosity`. `mass_density`, the same in every region or in none, only feeds the checks of inertia and turbulence.

## Physics keys

| Key | Film | Meaning |
|---|---|---|
| `film` | all | `"liquid"`, `"gas"` or `"squeeze"`; required |
| `gap` | all | one of the records below; required |
| `prescribed_pressure` | liquid, gas | `{boundary: pressure}`, at least one; absolute for a gas |
| `wall_velocity` | liquid, gas | `{"lower": [x, y], "upper": [x, y]}`; a wall left out is at rest. The gap is fixed in space |
| `cavitation` | liquid | `"mass-conserving"` (the default), `"reynolds"` or `"none"` |
| `cavitation_pressure` | liquid | required except with `"none"`, on the scale of `prescribed_pressure` |
| `prescribed_film_fraction` | liquid | `{boundary: 0 to 1}`, how full the oil is that the walls carry in; only with `"mass-conserving"`, and 1 where the pressure is above `cavitation_pressure` |
| `absolute_pressure` | gas, squeeze | the ambient pressure; required |
| `slip_model` | gas, squeeze | `"none"` (the default), `"first-order"` or `"veijola"` |
| `mean_free_path`, `accommodation_coefficient` | gas, squeeze | with a slip model; the second only with `"first-order"` |
| `displacement`, `frequency` | squeeze | the amplitude by which the whole gap changes, and its frequency; required |
| `vented_boundaries` | squeeze | a list of boundaries at the ambient pressure; required |

A key of another film is refused, not ignored. A boundary with no pressure is sealed (`I-DEFAULT-BOUNDARY`). Two boundary names that hold the same mesh edge are refused.

| `gap.type` | Other keys | Gap |
|---|---|---|
| `"uniform"` | `gap` | the same everywhere |
| `"per_region"` | `gap_per_region: {region: gap}` | one per material region: a step bearing |
| `"linear"` | `gap`, `gradient: [gx, gy]` | `gap` at the domain's lower left corner, plus gx per metre in x and gy per metre in y |
| `"journal"` | `radius`, `radial_clearance`, `eccentricity_ratio`, `smallest_gap_at` | `C (1 - e cos((x - x0)/R))` |

## Journal bearings

**Which way x runs.** x is the unrolled circumference and y the shaft's axis. The film moves towards larger x when the walls' x velocities sum to a positive number, towards smaller x when negative; both are
taken. `smallest_gap_at` is the x at which the shaft comes closest.

**The attitude angle** runs from the load on the shaft to the smallest gap, positive in the direction of motion. For a plain bearing it lies between 0 and 90° whichever way the shaft
turns. The load is the film's push on the bearing: `load_along_line_of_centres` towards the smallest gap, `load_across_line_of_centres` towards larger x.

**The Sommerfeld number** is `S = mu N D L/W (R/C)^2`, or `(mu N/P)(R/C)^2` with the pressure `P = W/(L D)`. N is in **revolutions per second**, the summed x velocity over 2πR: the shaft's speed when one
wall is at rest. D is 2R, L the component's extent in y, W its load. Half a bearing (one side sealed at mid-length) gives the same S. It is `null` when the viscosity differs between regions. A load within rounding of zero, as of a centred shaft, is given as 0, and its attitude angle and Sommerfeld number are `null`.

**A full bearing needs a groove line.** Both ends of the rectangle carry the groove's pressure. A film that runs through 360° without a groove cannot be written as a document; the engine solves it with
`periodic_tags`. A component longer than 2πR is refused; one shorter by less than 1 % warns, because it leaves a narrow groove that was probably not meant.

Stiffness and damping are not given for a bearing.

## Squeezed gas: refine at the vented edges

The pressure falls to ambient in an edge layer of thickness `sqrt(p_a h^2 Q/(12 mu omega))`, the plate's width over the square root of its squeeze number. At a squeeze number near 1000 and 64 equal cells
across the plate, the engine's damping is **1 to 2 % low** ([the engine's gate G11](../galerkin/thin_film.md#validation)). A run warns when a mesh edge on a vented boundary is longer than 0.3 of the layer. To
refine only there, put the interior in a feature of its own and give the remaining rim a smaller size:

```json
"features": [{"name": "core", "type": "rect", "x": 0.06, "y": 0.06, "w": 0.88, "h": 0.88, "material": "air"}],
"mesh": {"element_size": "0.03 mm", "controls": [{"select": "background", "element_size": "0.004 mm"}]}
```

## Results

`flow.thin_film2d-result-v1`, layout `thin-film2d-p1-v1`. `fields.npz` holds the mesh, `pressure` (complex, `exp(-i omega t)`, for a squeezed film) and, for a liquid, `film_fraction` and `cavitated`. The summary gives
the force, its moment about the origin, the friction force on both walls, the flow through each boundary, the liquid balance, the pressure range and the ruptured share of the area; for a journal the `bearing` block;
for a squeezed film the stiffness and damping. `validity` holds the numbers behind the engine's warnings, and `film_warnings` every warning of the run as `{"code", "message"}`. The code is the number in `validity` that passed its limit, `lowest_pressure`, `edge_layer` or `nearly_closed`.

**The force of a liquid film counts from zero on your pressure scale**, and so do the moment, the bearing's load and its Sommerfeld number. Written as gauge pressures they are what the shaft or the pad carries. Written as absolute pressures they include
the atmosphere on the area of the film: the shipped thrust pad gives 2161 N in gauge and 2415 N in absolute pressures. The load of a bearing over the full circle does not change, that of a part of a circle does. Use gauge pressures for loads. A gas film counts its force from `absolute_pressure`.

Where two boundaries with different pressures meet, the corner takes the pressure of the boundary written first.

With `"reynolds"` the balance does not close: that condition creates liquid in the ruptured zone. With `"veijola"` there is no friction force.

## Cost

`thin_film2d.estimate(doc)` gives the expected nodes, about 2.1 per element-size square, and the seconds of the solve; the run prints both. They are advice, not a limit. The time law was fitted on meshes of 300 to 17,000 nodes on
one thread of one machine: 16,000 nodes took 1.3 s for an oil film and 0.4 s for a squeezed plate.

## Validation

Criteria T1 to T13 were registered on 2026-12-23 before the code. Tests: `tests/simcase/test_thin_film2d.py`.

| Id | Case | Gate | Measured |
|---|---|---|---|
| T1 | 11 documents over the three films, cavitation and slip models and gap records, against direct engine calls | bitwise equal | met |
| T2 | Lund and Thomsen's two-groove bearing, L/D = 1, eccentricity 0.650, as two documents | S 3 % plus rounding, direction 1°, side flow 3 % | 0.32 %, 0.01°, 1.6 % |
| T3 | square plate, squeeze number 10, against Blech's series | 0.5 % | 0.12 % |
| T4 | the same film in other units | 1e-12 | met |
| T5 | 53 refusals by path | before meshing where the document alone decides | met |
| T6, T7 | engine warnings in the result; journal numbers computed apart | 1e-12 | met |
| T8 | the three examples: balance and saved fields | 1e-10; equal | met |
| T9 | expected nodes of the examples; time is a report | 30 % | met |
| T11 | squeeze number 1000: a warning at 1/64 of the width, none with a rim at 1/256 | then 0.5 % | met |
| T12 | the default cavitation with an exact front: rupture and reformation in a long journal | load 1.2 × element size, fronts 2 elements, flow 0.5 % | 0.001 × element size, 0.22 elements, 6e-6 |
| T13 | both directions of motion | 1 % | met |

**Decided after a run, not registered:** the 2.1 nodes per square of the estimate was fitted on 15 meshes that include the examples' sizes, so T9 is no independent check. The refined rim of T11 was narrowed from
0.15 to 0.06 of the width to save test time; both meet the gate. The slip factor behind the edge-layer warning is written in simcase, which may not import galerkin's private names, and a test holds it equal to the
engine's. `pressure` and `cavitation_pressure` also take kPa, MPa, bar and psi.

T1 only shows that the document adds no error. The physics rests on the [engine's own gates](../galerkin/thin_film.md#validation).

## Limits

- Steady films and small harmonic motion of a rigid plate that moves in parallel. No film in time, no moving gap shape, no joined edges, no tilting motion: the Python API has these.
- A gap that changes by more than 13 % within an element along the flow is warned of (`gap_change_per_element`): the force and the flow can be off by more than 5 %. Fewer than about 12 elements from one open edge to the next can be
  that far off too, without a warning ([the engine's limits](../galerkin/thin_film.md#limits)).
- One component, constant properties, no heat. Headless (Python and the command line; Studio does not run it).

[Published problems as documents](published_problems.md) compares this page's documents with published values.
