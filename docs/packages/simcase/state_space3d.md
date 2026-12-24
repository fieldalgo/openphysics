# State-space models from documents (`thermal.state_space3d`, `mechanics.state_space3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/state_space3d.md)

[Documentation home](../../README.md)

A document of these types does not solve for a field. It makes a **small model with named inputs and outputs** from the 3D
mesh, a few states instead of thousands of temperatures or displacements. A control or system tool then runs any history through it in
milliseconds.

- `thermal.state_space3d`: heat conduction, on [`galerkin.state_space3d`](../galerkin/state_space3d.md).
- `mechanics.state_space3d`: small vibrations of a part, on [`galerkin.structural_state_space3d`](../galerkin/structural_state_space3d.md).

Those pages explain the methods and their accuracy.

## Heat

The example [`state_space_chip_plate.json`](../../../examples/simcase/state_space_chip_plate.json) heats a silicon chip on
an aluminium plate. The heating power and the coolant temperature go in, the mean and the corner temperature of the chip
come out.

```sh
python -m simcase run examples/simcase/state_space_chip_plate.json -o chip
```

```python
from galerkin.state_space_export import load_state_space

model = load_state_space("chip/state_space.npz")
answer = model.simulate(time=[0, 1, 10, 100], inputs={"power": 10.0, "coolant": 300.0})
answer.output                            # (time, output): the chip's mean and corner temperature in K
```

### Keys

Geometry, mesh routes, boundary names, materials, `prescribed_temperature`, `heat_source_density`, `inward_heat_flux` and
`convection` are those of [`thermal.transient3d`](thermal_transient3d.md), all constant. A fixed temperature may differ
from the initial one.

| Key | Meaning |
|---|---|
| `physics.<n>.inputs` | required: `{name: {...}}`, 1 to 50 inputs that vary in time and act in addition to the constant data |
| `physics.<n>.outputs` | required: `{name: {...}}`, 1 to 200 outputs |
| `physics.<n>.time_range` | required: `[shortest, longest]`, the times after a change of an input at which the response matters, such as `["1 s", "10000 s"]` |
| `physics.<n>.initial_temperature` | required: one temperature |
| `physics.<n>.relative_tolerance` | allowed estimated error of the reduction, default 0.01 |
| `physics.<n>.accept` | `{"W-NO-EFFECT": reason}`: acknowledges the warning that an input changes nothing or an output cannot change, because every node it acts on has a fixed temperature |
| `results.model_files` | any of `"npz"`, `"mat"`, `"fmu"`; default `["npz"]`. The `.npz` archive is always written |

| Input `type` | Unit | Its keys |
|---|---|---|
| `heat_rate` | W | `boundary` or `region`: a total rate, spread evenly |
| `heat_flux` | W/m² | `boundary` |
| `heat_source` | W/m³ | `region`, or none for the whole body |
| `ambient_temperature` | K | `boundary`, `heat_transfer_coefficient` and `start` |

`start` is the temperature the exported FMU uses until the importing tool sets one; without it the unit would start at 0 K.
Other inputs start at 0.

| Output `type` | Unit | Its keys |
|---|---|---|
| `temperature` | K | `position`, three lengths, inside the body |
| `mean_temperature` | K | `boundary` or `region` |

## Vibrating parts

The example [`state_space_arm.json`](../../../examples/simcase/state_space_arm.json) is an aluminium arm held at its left end. Its right end is a rigid
interface `tip`: six forces and moments go in there, six motions come out. A traction on the top and the displacement in the middle are further ones.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/state_space_arm.json"))
model = result.model
model.natural_frequency[:2]              # 417 and 1605 Hz
model.frequency_response(frequency=[100, 400])[model.output_names.index("tip.displacement_z"), model.input_names.index("tip.force_z")]
```

Geometry, mesh routes, boundary names, materials and `supports` are those of [`mechanics.harmonic3d`](mechanics_harmonic3d.md).

| Key | Meaning |
|---|---|
| `physics.<n>.frequency_limit` | required: the highest frequency you need. The run finds the fewest modes that serve it, at most 200. The summary gives the frequency the model really serves |
| `physics.<n>.supports` | `{boundary: "fixed" \| "roller"}`. A body without supports needs interfaces and can then move freely |
| `physics.<n>.interfaces` | `{name: {"boundary": ..., "position": [...]}}`. The face moves as one rigid body, **which stiffens the part**: use it where a stiff flange or a bolted block sits. Without `position` the reference point is the centroid of the face. Input `name.force_x` ... `name.moment_z` (N, N m), output `name.displacement_x` ... `name.rotation_z` (m, rad) |
| `physics.<n>.inputs` | `{name: {...}}`: `traction` (Pa; `boundary`, `direction`) or `body_force` (N/m³; `direction`, and `region` or none for the whole body) |
| `physics.<n>.outputs` | `{name: {"type": "displacement", "position": [...], "direction": [...]}}` (m) |
| `physics.<n>.modal_damping_ratio` | one ratio for every mode; or, instead, `mass_proportional_damping_coefficient` and `stiffness_proportional_damping_coefficient`. No damping without them |
| `physics.<n>.element_order` | 2 (default) or 1. Linear tetrahedra are far too stiff in bending |
| `physics.<n>.accept` | `{code: reason}`: acknowledges a warning of the table below |

The length of a `direction` does not count. Interfaces must not share an edge or a point with each other or with a support. Inputs and outputs are optional when there is an
interface; the six of each interface count towards the limits of 50 and 200.

| Warning | When |
|---|---|
| `W-P1-LOCKING` | linear tetrahedra are too stiff: under a load when the estimate, which is too low, reaches 10 %, with that amount, or from a frequency about 12 % too high; `element_order` 2 removes this |
| `W-FREQUENCY-ROUNDING` | rounding may move a natural frequency of a very slender body by more than 1 % |
| `W-MODEL-ERROR` | the estimated error of a pair of input and output is above 1 % of their largest responses. The estimate is an order of magnitude. In a very slender body, or a stiff one on a soft support, the full solve that the model is compared with can be the wrong one: for a strip of 4 m × 40 mm × 1 mm the estimate was 32 % and the error 0.7 % ([table](../galerkin/structural_state_space3d.md#very-slender-bodies)) |
| `W-NO-EFFECT` | supports hold every node that an input acts on, or the point of an output, in its direction. That entry then does nothing and its estimated error is 0 |

**Without damping** the error is estimated with a trial damping ratio of 2 %, since the response at a resonance has no bound; the summary then gives `trial_damping_ratio`, and the text of
`W-MODEL-ERROR` says so. An estimate above 10 is refused with or without damping.

`python -m simcase run --strict` ends with an error when one of them is not acknowledged.

## Names of both types

- **A name** is used once over all inputs, outputs and interfaces. It has no point, and `time` is reserved.
- **A face has one name.** Two different boundary names in the inputs, outputs and conditions must not share faces; the same name may be used
  several times.
- **A region** is the `region` name of a feature or layer, or the name of its material when it has none.

## Results

- `summary.json`: the inputs and outputs in the order of the model, with units, what they stand for and the starts; the number of states;
  the estimated error of every pair of input and output; the warnings and the files.
- `state_space.npz`, `state_space.mat` and `state_space.fmu`: the model, as described under
  [state-space models as files](../galerkin/state_space_export.md). There is no `fields.npz`, and nothing to view in ParaView.
- **Every warning of the run is also written into the model files** as `notes`, with the reason when the document acknowledges it. In the FMU they are
  part of the description. Someone who gets only the file can read them.

### Another format later

```sh
python -m simcase state-space chip --format fmu --name chip_on_plate -o chip.fmu
```

This writes the model of a result folder again, as `npz`, `mat` or `fmu`, without reducing the mesh again. The FMU keeps the starts and the warnings; `--name` defaults to
the name of the document. Without `-o` the file is `state_space.<format>` in the folder. A file that exists is not replaced.

## Refused before any solve

- An unknown type, boundary or region; a name used twice, with a point, or `time`; no input or no output; more than 50 or 200 of them; a point outside
  the body.
- A prescribed temperature as input, and a largest or smallest temperature as output. The message names the way around.
- Temperature-dependent conductivity, radiation, natural convection and `heat_source_window`: the model is linear with constant properties.
- A body whose steady temperature nothing sets: give a fixed temperature, a convection or an `ambient_temperature` input.
- For vibrating parts: a body that nothing holds, interfaces that touch, a traction on a fixed face or on faces of a support with another name, both kinds of damping, a constant load.
- More than 50,000 nodes for heat, or 50,000 displacement components (three times all nodes, with those on the edges) for parts (`E-MESH-COUNT`). Compact bodies cost most, on one core:
  a cube with 46,656 nodes took 6 minutes and 1.7 GB, and a quadratic one with 46,875 components 6 minutes and 3.2 GB.

Two refusals need part of the work. A model whose estimated error is above 10 is refused after the reduction, because rounding has taken over ([when](../galerkin/structural_state_space3d.md#very-slender-bodies)). And a `frequency_limit` that 200 modes do not serve is found after those modes were computed. The message says how far they reach.

## Validation

The criteria were registered before the code. Tests: `tests/simcase/test_thermal_state_space3d.py` and
`tests/simcase/test_mechanics_state_space3d.py`.

Heat:

| Case | Criterion | Measured |
|---|---|---|
| E1. The example, and a meshed block with every other type of entry, against the engine called directly | every array bit for bit | the same |
| E2. The example in metres, inputs and outputs reversed | 1e-9, matched by name | met |
| E3. 10 W and a coolant of 290 K from 290 K and from 330 K, against `thermal.transient3d` with 50, 99 and 197 steps | 1 % of the range at 197 steps | 0.62 % and 0.70 % |
| E5. The saved archives, and the starts in the FMU | the numbers of the run | the same |
| E5. The files of the command against those of the run | same numbers; the FMU byte for byte | the same |
| E6. The refusals above | code and path, no matrix factored | all |

In E3 the difference halves with the steps of the full solve, so most of it is the error of those steps.
E3 uses 2 mm elements, the others the example's 1 mm.

Vibrating parts:

| Case | Criterion | Measured |
|---|---|---|
| E1. The example, and a free body with two interfaces and body forces, against the engine called directly | every array bit for bit | the same |
| E2. The example in metres, inputs and outputs reversed | 1e-9 of the largest response | 1.5e-10 |
| E4. Linear tetrahedra without interfaces: static response against `mechanics.elasticity3d` | 1e-6 | met |
| E4. The same, up to 900 Hz with the first resonance, against `mechanics.harmonic3d` | 1 % of the largest response | 1.3e-9 |
| E5. The saved archives | the numbers of the run | the same |
| E6. The refusals above | code and path, no matrix factored | all |
| E7. The first three warnings, acknowledged or not | in the summary, both archives and the FMU | all |
| E8. 100 Hz, 5 kHz and 30 kHz asked | served, and not with one mode fewer | 1, 5 and 32 modes |

## Limits

- **An output far below the largest response can be wrong although the estimate is small.** The estimate is relative to the largest responses of the input and the output, not to
  the response of the pair. In the example arm without its support, an interface `root` at the left end and a limit of 1 kHz, `middle` barely answers to `tip.moment_x`, by symmetry:
  it is off by 4 % of its own largest response (1.8 % for `root.moment_x`), and the estimate is 2e-8. The reference is a model with 200 modes. For heat see the
  [engine's page](../galerkin/state_space3d.md#limits).
- The FMU gives no warning when it is used outside its range.
- The model does not contain the error of the mesh. Compare two element sizes.
- **Linear tetrahedra can be far too stiff without a warning**, up to 31 % in the cases of a review, in nearly incompressible or thick bodies; see the [engine's page](../galerkin/structural_state_space3d.md#validation).
- One component. Heat uses linear tetrahedra. Models of several vibrating parts are joined in Python with `join_state_space`; heat models cannot be joined.
- [Studio](studio_3d.md#reduced-models) sets, runs and shows both types; it does not run your own histories on a model.
