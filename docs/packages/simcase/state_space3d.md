# State-space models from documents (`thermal.state_space3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/state_space3d.md)

[Documentation home](../../README.md)

A document of this type does not solve for a field. It makes a **small model with named inputs and outputs** from the 3D
mesh, a few states instead of thousands of temperatures. A control or system tool then runs any history through it in
milliseconds. The engine is [`galerkin.state_space3d`](../galerkin/state_space3d.md); that page explains the method and
its accuracy.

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

## Keys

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

- **A name** is used once over all inputs and outputs. It has no point, and `time` is reserved.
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

## Refused before any solve

- An unknown type, boundary or region; a name used twice, with a point, or `time`; no input or no output; more than 50 or 200 of them; a point outside
  the body.
- A prescribed temperature as input, and a largest or smallest temperature as output. The message names the way around.
- Temperature-dependent conductivity, radiation, natural convection and `heat_source_window`: the model is linear with constant properties.
- A body whose steady temperature nothing sets: give a fixed temperature, a convection or an `ambient_temperature` input.
- More than 50,000 nodes (`E-MESH-COUNT`). Compact bodies cost most: a cube with 46,656 nodes took 6 minutes and 1.7 GB on one core.

## Validation

The criteria were registered before the code. Tests: `tests/simcase/test_thermal_state_space3d.py`.

| Case | Criterion | Measured |
|---|---|---|
| E1. The example, and a meshed block with every other type of entry, against the engine called directly | every array bit for bit | the same |
| E2. The example in metres, inputs and outputs reversed | 1e-9, matched by name | met |
| E3. 10 W and a coolant of 290 K from 290 K and from 330 K, against `thermal.transient3d` with 50, 99 and 197 steps | 1 % of the range at 197 steps | 0.62 % and 0.70 % |
| E5. The saved archives, and the starts in the FMU | the numbers of the run | the same |
| E6. The refusals above | code and path, no matrix factored | all |

In E3 the difference halves with the steps of the full solve, so most of it is the error of those steps.
E3 uses 2 mm elements, the others the example's 1 mm.

## Limits

- **An output far below the largest response can be wrong although the estimate is small**, and the FMU gives no warning when it is used outside its time range. Both are explained
  on the [engine's page](../galerkin/state_space3d.md#limits).
- The model does not contain the error of the mesh. Compare two element sizes.
- One component, linear tetrahedra. Joining models of several bodies is not offered for heat.
- Studio does not open this type yet.
