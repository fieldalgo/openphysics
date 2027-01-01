# Thermoelectric coolers and generators on a 3D component

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermoelectric3d.md)

[Documentation home](../../README.md)

`thermoelectric.steady3d` and `thermoelectric.transient3d` solve DC conduction and heat conduction together on one
`3d` component of a version 1 geometry block, with the Seebeck, Peltier and Thomson effects. The equations and the
solver are [galerkin's](../galerkin/thermoelectric3d.md). The geometry, mesh routes and boundary names are those of
[`joule.steady3d`](joule_steady3d.md). [Studio](studio_3d.md#thermoelectric-devices)
opens and runs both.

```json
{
  "openphysics": "0.3",
  "name": "One cooler leg",
  "geometry": {"version": 1, "components": {"leg": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 0.4, "ymin": 0, "ymax": 0.4, "zmin": 0, "zmax": 1.6},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "leg", "thickness": 1.6, "material": "p_type"}]}]}}},
  "materials": {"p_type": {
    "electrical_conductivity": "1000 S/cm", "thermal_conductivity": "1.5 W/(m K)",
    "seebeck_coefficient": "200 uV/K"}},
  "physics": {"cooler": {
    "type": "thermoelectric.steady3d",
    "inward_current": {"z0": "0.4 A"},
    "prescribed_electric_potential": {"z1": "0 V"},
    "prescribed_temperature": {"z1": "300 K"},
    "initial_temperature": "300 K",
    "iteration": {"temperature_tolerance": "1e-6 K"}}},
  "mesh": {"element_size": "0.1 mm"}
}
```

```python
from simcase import Document, run
result = run(Document.load("cooler.json"))
result.temperature, result.electric_potential       # (N,) K and V; a transient temperature is (S, N)
result.balance()["outward_heat_rate_by_boundary"]   # W per name, positive out of the body
result.save("out/")
```

`simcase.solve_thermoelectric3d(doc, mesh)` solves the document on `build_thermal3d_mesh`'s mesh.

Examples (round illustrative material values, not data of a product):

- [`thermoelectric_couple_cooler.json`](../../../examples/simcase/thermoelectric_couple_cooler.json): an n and a p leg
  between copper pads and a copper bridge, 3 A, 30 K colder on the bridge;
- [`thermoelectric_generator_leg.json`](../../../examples/simcase/thermoelectric_generator_leg.json): a leg between
  300 K and 200 °C feeding a 20 mΩ resistor, all three properties as tables;
- [`thermoelectric_pulse_cooling.json`](../../../examples/simcase/thermoelectric_pulse_cooling.json): a current step
  that cools the end of a leg below its best steady temperature for a moment;
- [`thermoelectric_contact_cooling.json`](../../../examples/simcase/thermoelectric_contact_cooling.json): a copper plate
  on a leg with a [contact resistance](#contact-resistance), which raises the lowest temperature from 230 K to 260 K.

## Signs

The summary carries these sentences as `current_sign`, `outward_sign`, `power_sign` and, with a contact, `contact_sign`.

- **Current:** `inward_current` is positive **into the model**.
- **Heat:** `outward_heat_rate_by_boundary` and `outward_heat_rate` are positive **out of the body**. The heat a cooler
  takes from its cold side is therefore **minus** the cold boundary's value. The value at a terminal includes the Peltier
  heat of its contact with the lead, whose Seebeck coefficient is 0.
- **Power:** `inward_electric_power` is positive into the model, so it is negative for a generator.
- **Contact:** `contact_current` is positive from the first region of `between` to the second. `contact_heat_rate` is the
  total heat that leaves a side into the contact; half of the contact's Joule heat is released on each side.

With a positive Seebeck coefficient (p-type), the end where the current **enters** cools and the end where it leaves
heats up; with a negative one (n-type) it is the other way round.

Heat is **not** divided into Joule, Peltier and Thomson parts: the solver gives only the total heat flux q = −k∇T + S T J.
The summary gives no coefficient of performance either, because it depends on which side is meant to be cold. For a cooler it is
the heat taken from the cold side divided by `inward_electric_power`; Studio shows it for the side you choose.

## Keys

| Key | Meaning |
|---|---|
| `physics.<n>.prescribed_electric_potential` | `{boundary name: V}`, at least one. Every separate body needs one, directly or through the resistor |
| `physics.<n>.inward_current` | `{boundary name: total A}`, positive into the model. The face is an equipotential whose voltage follows from the solution. In a transient also a stepped current, [below](#transients) |
| `physics.<n>.external_resistor` | `{"boundaries": [name, name], "resistance": "0.1 Ohm"}`: one resistor outside the body |
| `physics.<n>.prescribed_temperature` | `{boundary name: temperature}` |
| `physics.<n>.inward_heat_flux` | `{boundary name: W/m²}`, positive into the body; the **total** heat flux, its Peltier part included |
| `physics.<n>.convection` | `{boundary name: {"heat_transfer_coefficient", "ambient_temperature"}}` |
| `physics.<n>.contact` | `{contact name: {"between": [region, region], "electrical_contact_conductance", "thermal_contact_conductance"}}`, [below](#contact-resistance) |
| `physics.<n>.initial_temperature` | required: where the steady iteration starts, or the uniform start of a transient |
| `physics.<n>.iteration` | `temperature_tolerance` (required) and `iteration_limit` (50; 1 to 1000) of the Newton iteration |
| `materials.<m>.seebeck_coefficient` | of either sign, such as `"200 uV/K"`; a constant or a `temperature_table`. A metal contact or an insulator can take `"0 V/K"`; the key is never assumed |
| `materials.<m>.electrical_conductivity` | a constant, a `temperature_table`, or [`linear_resistivity`](joule_steady3d.md#temperature-dependent-conductivity) |
| `materials.<m>.thermal_conductivity` | a constant or a `temperature_table` |
| `materials.<m>.volumetric_heat_capacity` | transient only, required: one constant |
| `mesh.element_size` | required |

Faces without an electric condition are insulated, and so are faces without a heat condition; each is reported once as
`I-DEFAULT-BOUNDARY`. Both fields use one mesh, where each face carries one name: give the terminal and the heat
condition of a face under the same name. Regions that touch are perfectly bonded unless a contact lies between them.

## Contact resistance

```json
"contact": {"solder": {"between": ["pad", "leg"],
                       "electrical_contact_conductance": "1e8 S/m^2",
                       "thermal_contact_conductance": "5e4 W/(m^2 K)"}}
```

A contact covers the **whole** interface of two regions with a layer of zero thickness ([the
model](../galerkin/thermoelectric3d.md#contact-resistance)). Both conductances are required and more than zero.
`electrical_contact_conductance` is the inverse of the specific contact resistance: 1e-6 Ω cm² is `"1e6 S/cm^2"`.
A region's name is the one the summary lists under `regions`: a feature on the meshloom route, a **material** on the
extrude route (layers only). There, two layers of one material are one region; give the material twice, under two names,
to put a contact between them.

The temperature and the potential jump at a contact, so the solved mesh has a node on each side of it. `fields.npz` holds
that mesh: the interface's nodes appear twice, at the same coordinates. The rest of the mesh is unchanged.

Where a third region is bonded to both sides, the edge of the contact would hold one temperature for the two sides. The
solver does not take that, and the document is refused with the region's name; give that region a contact with one of the
two as well.

## Temperature tables

```json
"seebeck_coefficient": {"model": "temperature_table",
  "temperature": {"unit": "K", "values": [250, 300, 350, 400]},
  "values": {"unit": "uV/K", "values": [180, 200, 215, 222]}}
```

A value is linear between the points ([the table's own rules](thermal_conductivity_table.md#input-checks-before-the-solve)).
A conductivity written as a physmat record (`"thermal_conductivity": "physmat:copper_vs_temperature"`,
`"electrical_conductivity": "physmat:copper_vs_temperature"`) is read as the record gives it: the thermal conductivity
linear between the record's points, the electrical conductivity with 1/sigma linear between them, as in
[`joule.steady3d`](joule_steady3d.md).
**A temperature outside the table is refused, never extrapolated** (`E-OUTSIDE-VALID`): the initial and fixed
temperatures before the solve, and any temperature the iteration reaches. The refusal is at the property and names the
range and the temperature.

The equations need absolute temperatures. Write degrees Celsius with their unit (`"25 degC"`), which the reader
converts. When a refused temperature would lie inside the table as degrees Celsius, the refusal says so:

> 25 K lies outside the 290 to 315 K of material leg's seebeck_coefficient; the property is not extrapolated. 25 K would
> be inside the range as 25 degC: write a temperature in degrees Celsius with its unit, "25 degC".

A temperature that only the solution reaches brings no such advice. An ambient temperature may lie outside a table, so one
that looks like degrees Celsius written as kelvin is named when the solution leaves the table.

With constant properties only, no range exists and `"25 K"` is solved as 25 K.

## Transients

`thermoelectric.transient3d` takes `study`: `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, 2 to 1000
increasing times. The step is backward Euler; the potential follows the temperature without delay. A current may be
stepped:

```json
"inward_current": {"z0": {"times": {"unit": "s", "values": [0, 10, 10.5]},
                          "values": {"unit": "mA", "values": [450, 1100, 450]}}}
```

Each value holds from its time until the next one. The first time is the first study time and every other one is a study
time, so that no interval holds two values. Fixed temperatures hold from the first study time on; every other node
starts at `initial_temperature`. Right after a current step the temperature of
an insulated end changes as √t, so take short intervals there.

### Long steps

The run estimates the error that its steps leave in the temperature and adds **`W-TIME-STEP`** at `study.time` above 2.5 % of the temperature
range (initial, fixed and ambient temperatures included), as the transient heat documents do
([method](thermal_transient2d.md#time-error-of-long-steps)). The message gives the instant, the size and a shorter step. The estimate starts again at every
time of a stepped current. `physics.<n>.accept` with that code acknowledges the warning. The solution is not changed.

The gates were registered before the code (2026-12-24), for `joule.transient3d` and this kind together: random bars of one or two materials, 1 µm to 1 m, with constant
or temperature-dependent σ, a fixed end, convection or no cooling, switched currents and contacts. The true error is taken from the same mesh with 4 and 8
times as many steps, extrapolated. The first 115 documents have 1 to 40 steps; 100 more with 15 to 120 steps were registered after the first were judged.

| Gate | 1 to 40 steps | 15 to 120 steps |
|---|---|---|
| Documents more than 5 % off, without a word before | 55 of 115 | 21 of 100 |
| Every one of them is warned | 55 of 55: met | 21 of 21: met |
| No warning below 1 % | 1 of 13 warned: **registered, not met** | 0 of 28 warned: met |
| The estimate is 0.5 to 2 times an error above 1 % in at least 85 % | 74 of 102: **registered, not met** | 66 of 72: met |
| The advised step brings the error under 5 % | 10 of 87 stay above it, up to 11 %; all of them are warned again: **registered, not met** | not measured |
| The estimate takes at most 2 % of the run | at most 1.6 %: met; once 4.3 % in a repeat on a busy machine | at most 0.7 %: met |

- **Limit: one to three steps.** Every estimate outside the 0.5 to 2 is too large, most of them in runs, or in pieces between two switches, of one to three steps. The one needless warning is a bar
  without cooling in a single step, whose uniform heating backward Euler takes exactly.
- **Limit: the advised step** counts on an error that shrinks with the step. All ten that stayed above 5 % have a fixed temperature, and in the five
  looked at closer (post hoc) the error sits in the first three new steps, right after the start, and is at most 4.4 % after the fifth. Take shorter steps right after the start, and run
  again to see that the warning goes.
- **Not every step has to be as short as the advice.** Taken evenly over the whole run it can ask for more study times than a document takes: 200 for `joule.transient3d` and `thermal.transient3d`, 1000
  here. Take it up to the time that the message names, let the steps grow where the change slows down, and start short again after each switch of the current. The example
  [`thermoelectric_pulse_cooling.json`](../../../examples/simcase/thermoelectric_pulse_cooling.json) does so with 68 steps, where its shortest one taken evenly would need 7,000.

An independent review (2026-12-24) with 459 other documents, 98 with a contact, found every one of 232 errors above 5 % warned and 4 warnings among 60 documents below 1 %. With the advised step taken evenly 30 of 333
stayed above 5 %, up to 14 %, and all 30 were warned again.

## Results

`summary.json` has `result_format` `thermoelectric.steady3d-result-v1` or `thermoelectric.transient3d-result-v1`, the
inputs as read, the regions, the sign sentences, `minimum_temperature`, `maximum_temperature` (per study time in a
transient, with their locations and `stored_heat`) and `balance`. In a transient each entry of `balance` has one value
per interval.

| `balance` key | Unit | Meaning |
|---|---|---|
| `terminal_electric_potential`, `inward_current` | V, A | per terminal |
| `inward_electric_power` | W | what the terminals supply, ΣVI |
| `resistor_power` | W | dissipated in the external resistor, when there is one |
| `contact_joule_power` | W | Joule heat of all contacts, when there are any |
| `outward_heat_rate_by_boundary` | W | per name with a heat condition; fixed temperatures that share an edge are split as in [`thermal.steady3d`](thermal_steady3d.md#heat-rate-per-fixed-temperature-name) |
| `outward_heat_rate` | W | their total |
| `heat_storage_rate` | W | transient only |
| `heat_rate_imbalance`, `relative_conservation_residual` | W, 1 | the energy balance; a result above 1e-6 is refused |
| `iteration_count` | 1 | Newton steps |

With contacts, `contact` gives each one's inputs, `area` and `contact_current`, and for each side the lowest, highest and
area-averaged temperature and `contact_heat_rate`. That heat is known per node, so it is left out when a node belongs to
two contacts; `fields.npz` holds it per node.

`fields.npz` holds `node_coordinates` (N, 3), `tetrahedra` (T, 4), `tetrahedron_regions` (T,), `temperature` and
`electric_potential`, and per node in W `reaction_heat_rate`, `outward_convective_heat_rate` and
`outward_prescribed_heat_rate`. A steady file also holds `current_density` and `heat_flux` (T, 3) and the three
properties (T,) at the tetrahedra. In a transient file `time` is (S,), `temperature` (S, N), `stored_heat` (S,), and
`electric_potential`, the heat rates and `heat_storage_rate` (S − 1, N), one row per interval. `simcase export` does not
take these layouts yet.

## Size and accuracy

`temperature_tolerance` stops the iteration; it does not set the accuracy. The error of a converged result comes from the
mesh and, in a transient, from the time step, so refine both and compare.

The solver is direct, and its time and memory grow faster than the mesh. Steady, constant properties, a 0.4 × 0.4 × 1.6 mm
leg on the extrude route, one thread:

| `element_size` | Tetrahedra | Nodes | Time | Peak memory of the process |
|---|---|---|---|---|
| 0.05 mm | 24,576 | 4,785 | 8 s (3 Newton steps) | 0.3 GB |
| 0.04 mm | 61,440 | 11,849 | 27 s (3 Newton steps) | 0.6 GB |
| 0.025 mm | 196,608 | 35,425 | 16 min (5 Newton steps, other work on the machine) | 3 GB |

Property tables, contacts and compact shapes were not measured; a shape closer to a cube than this slender leg can need
more memory for the same mesh. A transient solves such a system several times per interval.

## No steady state

Where the heat of the current grows with the temperature (a resistivity that rises under a given current, or falls under a voltage; a
thermal conductivity that falls), the steady states end at some current or voltage. Linear elements lose the temperature rise between
their nodes, so their own end lies higher: a leg whose resistivity rises as e^(βθ) was answered up to 1.40 times its largest current
with 2 elements along it, 1.10 times with 3, 1.05 with 4 and 1.01 with 8, without a word.

**`W-THERMAL-RUNAWAY`** at `physics.<name>.inward_current`, or `prescribed_electric_potential`, now says so after a steady solve when the
end on the document's own mesh is near compared with the share of the rise that one element hides. It does not decide whether a steady
state exists: halve the elements along the current and see whether the solve still answers. The result is returned as it is, and
`accept` acknowledges the warning. Transients are not checked, and neither is a body that no given current and no difference of given
voltages drives: a generator with an external resistor, or a short circuit.

With one element between two given temperatures no temperature is free, and the answer shows no rise at any current. The warning says so
where a property changes much over the hidden rise: for the leg above from 0.65 of its largest current. **Below that nothing is said.** Use
at least 8 elements along the current. The legs measured below have 2 or more.

The gates were registered before the code (2026-12-24), for random legs: a constant, rising or falling σ(T) and k(T), S of either sign or
0, some with a copper plate or one insulated end, 2 to 12 elements along the leg, a given current or voltage. Their largest drive is that
of 32 elements. The constant of the rule was chosen on 231 legs and judged on 316 others, and on 403 legs
with convection along their sides.

| Gate | Measured |
|---|---|
| At most 5 % of the answers beyond the largest drive give no warning | 0 of 20: met |
| At most 5 % of the answers at 0.9 of it or less warn | 8 of 42: **registered, not met**; in 6 of the 8 the highest rise was 10 to 23 % off |
| The first gate, with convection along the sides | 0 of 32: met (19 before the edges on the surface were solved for) |
| At most 5 % of the answers at 0.9 of the largest drive or less warn, with convection along the sides | 4 of 44: **registered, not met**; the highest rise was 0.6 to 20 % off |
| Stored fields unchanged | one leg, bit for bit: met |
| No shipped example warns | met |
| At most 25 % more time | 33 to 60 % where the check runs, under 5 % elsewhere: **registered, not met** |

Between 0.9 and 1 of the largest drive, which was not judged, 19 of 59 warned, and 24 of 80 with convection along the sides.

## Coarse meshes

A steady document does not warn that its mesh is coarse (but for the [end of the steady states](#no-steady-state)). A linear element does not hold the
temperature rise inside it, so with one or two elements along a leg **the highest temperature can be far too low**. The heat rates and the voltage
are much better: they follow from the balance of the nodes.

The size of the error was measured on 400 random documents (registered before the runs, 2026-12-24): single legs, legs between copper plates, two
materials in series and couples; a constant or rising resistivity; currents of 0.16 to 2.2 times the one of the largest cooling; the far end fixed, cooled or insulated.
The reference has a quarter of the element size; the 322 documents where it was settled count.

| Elements along the leg | Documents | Largest error of the temperature, over the span | of a heat rate, over the largest | of the voltage |
|---|---|---|---|---|
| 1 | 49 | 58 % | 8.9 % | 8.9 % |
| 2 | 60 | 18 % | 2.1 % | 7.8 % |
| 3 | 51 | 3.7 % | 3.2 % | 3.2 % |
| 4 to 6 | 98 | 3.1 % | 1.7 % | 1.7 % |
| 8 and 12 | 64 | 0.7 % | 0.2 % | 0.2 % |

10 of the 322 were more than 5 % off, all with one or two elements. A warning was to be built if more than 5 % of the documents were off that much without
a word; it was 3.1 %, so there is none. **Use at least 4 elements along each leg, and 8 where the highest temperature matters.** Side cooling and contacts were
not in this measurement, nor were transients.

## Refusals

By name, with a code and a path. Before meshing: no fixed potential; a potential and a current on one face; a resistor
that joins a face to itself, two fixed potentials or a current terminal; a steady document without a fixed temperature or
convection; a missing property; an unknown boundary or region name; two contacts on one interface; a step time that is no study time. On the mesh, before the
solve: a separate body without a potential, terminals that touch, a contact between regions that share
no face, a fixed temperature outside a table, and more than
4,000,000 interval values (intervals × nodes; six such arrays are 0.2 GB).

During the solve: a temperature that leaves a table, and `E-LOOP-DIVERGED` when no state is found. Too large a current
has no steady state (thermal runaway); the refusal then says to lower the current or voltage, and in a transient it
names the interval. When the iteration stops at `iteration_limit`, the refusal says that this does not prove that there
is no solution.

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

`tests/simcase/test_thermoelectric3d_documents.py` and `tests/simcase/test_split_regions.py`. The gates were registered before the kinds were written. The engine had met
the closed forms of K3 before, so K3 checks the document path (units, names, keys) and the error on the mesh
generators' irregular meshes, not the physics anew. The physics is checked [with the
engine](../galerkin/thermoelectric3d.md#validation), whose page also lists the gates it misses.

| Gate | Check | Bound | Measured |
|---|---|---|---|
| K1 | document = a direct engine call on the same mesh: a current; a resistor with tables and two materials; a voltage with convection and heat flux; a transient with a stepped current; a contact, steady and transient | equal, bit for bit | equal |
| K2 | five problems in SI and in mm, mA, mV, µV/K, °C, S/cm, S/cm², mΩ, ms; every slot with a unit is written in two | T 1e-12, V and heat rates 1e-10, relative | met |
| K3a | largest cooling of a leg, 229.669 K, elements 0.05 mm | cold face mean 0.05 K, largest nodal error 0.3 K | 1.1e-5 K, 0.0097 K |
| K3b | Peltier heat of a junction, ±0.3 A, 0.05 mm | junction mean 0.05 K, nodal 0.3 K, heat rate 1e-3 | 1.4e-7 K, 0.0018 K, 4.3e-7 |
| K3c | a contact between two materials, ±0.3 A and 0 A with 40 K across, 0.05 mm: closed form | side means 0.05 K, heat rates and voltage 1e-3 | 4.8e-9 K, 5.2e-10 (largest nodal error 0.0065 K) |
| K3d | generator with a matched load: 0.2 A, 4 mW, efficiency 1/12 | 1e-3 | met |
| K3e | constant Thomson coefficient, S(T) as a table every 2 K | nodal 0.3 K | 0.028 K |
| K3f | a current pulse of 2.5 times the best steady current, lowest 214.212 K, 0.05 mm, 400 steps in the pulse | 0.5 K | 214.275 K |
| K4 | the refusals above, by code, path and words | all | met |
| K5 | energy balance of each solve | 1e-10 | met |
| K6 | two processor kernels of the linear algebra library (AVX-512 and AVX2) | T 1e-9 relative | 2.2e-16 |
| K7 | two processes | the same summary | the same |
| K8 | the 90 earlier example documents, before and after this change | the same arrays and summary, timing apart | the same |
| K9 | splitting the nodes of a contact: volumes, areas, tags and the bonds of a third region stay | exact | met |
| K9 | a contact of 1e12 S/m² and 1e9 W/(m² K) against the bonded solution | 1e-3 K | 7.5e-4 K |

The examples are checked as well: the couple against the textbook formula of its legs (the copper left out; 0.1279 W
against 0.129 W), the generator against a one-dimensional solution of the same equations by SciPy (current and heat
within 1e-3), the pulse against the closed form of its steady
start, and the contact against three heat balances (within 0.02 K).

Each of these faults, put in on purpose, makes a test fail: the current's sign, the resistor's unit, µV/K read as V/K,
degrees Celsius read as K, the heat rate's sign, a stepped current read one interval
late, and the two contact conductances swapped.

## Limitations

- P1 elements only: gradients are constant in each element. Refine and compare before trusting a hot spot.
- One resistor, one current history shape (steps), constant heat capacity, no volumetric heat source, no radiation.
- A contact covers a whole interface, has constant conductances and no Seebeck coefficient of its own.
- The properties are isotropic and depend on temperature only.
- A coarse mesh can answer a current that has no steady state; `W-THERMAL-RUNAWAY` [tells of it](#no-steady-state).
- Conductors that meet along an edge or at a point only let a current through that depends on the mesh, also one that a temperature
  difference drives; `W-CONTACT-WITHOUT-AREA` [tells of it](electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point), in a transient once.
  `physics.<n>.accept` acknowledges it. On an interface with a `contact` it is not looked for.
- A converged state is one solution. Near the largest current a second, hotter one can exist; `initial_temperature`
  decides which is found.
- physmat has no Seebeck coefficients and no thermoelectric materials. Give your own values with their source.
