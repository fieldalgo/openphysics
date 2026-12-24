# State-space models: a heat problem as a small system

**English** | [한국어](../../locales/ko/pages/packages/galerkin/state_space3d.md)

`galerkin.state_space3d.reduce_heat_3d` turns the transient heat problem of a 3D mesh into a handful of ordinary differential equations with named
inputs, such as a power or an air temperature, and named outputs, such as the mean temperature of a chip. The small model answers
any history of the inputs in milliseconds.

```python
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.state_space3d import (AmbientTemperatureInput, HeatRateInput, MeanTemperatureOutput, PointTemperatureOutput,
                                    reduce_heat_3d)

box = box_mesh(0.06, 0.04, 0.02, 12, 8, 4)                     # a plate; the last third of its length is the chip
regions = (box.nodes[box.tets].mean(axis=1)[:, 0] > 0.04).astype(int)
mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, regions=regions, region_names=["plate", "chip"])
model = reduce_heat_3d(
    mesh, thermal_conductivity={"plate": 200.0, "chip": 120.0}, volumetric_heat_capacity={"plate": 2.4e6, "chip": 1.7e6},
    inputs={"power": HeatRateInput(region="chip"), "air": AmbientTemperatureInput("z0", heat_transfer_coefficient=500.0)},
    outputs={"chip": MeanTemperatureOutput(region="chip"), "corner": PointTemperatureOutput(position=(0.0, 0.0, 0.02))},
    time_range=(1.0, 1e4), initial_temperature=300.0)
print(model.order, model.estimated_relative_error.max())        # states, measured against full solves

time = np.linspace(0.0, 600.0, 601)
power = np.where(time % 200 < 100, 40.0, 0.0)                   # W
history = model.simulate(time=time, inputs={"power": power, "air": 300.0}, hold=True)
print(dict(zip(model.output_names, history.output[-1])))        # K
print(model.rebuild(history.state).max())                       # the largest nodal temperature of the whole history
```

## The model

    x' = -decay_rate x + input_matrix u,    y = output_matrix x + output_offset

- **Inputs** vary in time: `HeatRateInput` (W, over faces or a region), `HeatFluxInput` (W/m²), `HeatSourceInput` (W/m³) and `AmbientTemperatureInput` (K, with
  a constant heat transfer coefficient). Heat into the body is positive.
- **Outputs**: `PointTemperatureOutput` and `MeanTemperatureOutput` over faces or a region, in K.
- **Constant data** have the names of [`solve_transient_heat_3d`](transient_heat3d.md): `prescribed_temperature`, `heat_source_density`, `inward_heat_flux`, `convection`.
- A **prescribed temperature cannot be an input**. Use an ambient temperature with a large heat transfer coefficient.
- The **largest temperature is not a linear output** and is refused. `rebuild(state)` gives all nodal temperatures; take their maximum.

`simulate` solves the equations exactly for inputs that vary linearly between the given times, or stay constant with `hold=True`.
`frequency_response` uses the time factor exp(−iωt), as the rest of galerkin.

## Range and accuracy

`time_range` holds the shortest and longest time after a change of an input at which you need the response. States are added until the
estimated errors are at most `relative_tolerance` (default 1 %).

- `estimated_relative_error` compares the frequency response with full solves at nine frequencies. **It is measured there; it is not a bound.**
  The 1 % is relative to the response of each pair of input and output at that frequency, since fast inputs give outputs far below the steady one.
  Responses below a thousandth of the largest one are judged by that thousandth, so **such small outputs can be far off without a warning**:
  a review found one 76 % off at an estimate of 0.4 %, with the narrow range 1–1.1 s.
- `estimated_relative_error_of_start` is the difference for the decay of the initial temperature, relative to its largest value. A start with fine detail takes more states.
- The steady response is that of the full mesh, and no state can grow.
- Before the shortest time after a jump, the start included, the outputs are less accurate. These give a `StateSpaceRangeWarning`: an input that
  changes by more than half its range within the shortest time t, in any number of steps; an input with more than a tenth of its root mean square
  above 1/(2πt) Hz (for a temperature, of its change); output times so early after a start that the first inputs do not hold steady; and a
  frequency above the range. **These rules do not bound the error.**
- The error of the mesh itself is not included. Refine the mesh as for the full solve.

## Validation

The criteria were registered before the first run. "Full" is the full discrete problem with matrices assembled in the test, or
`solve_transient_heat_3d`; the other references do not use the engine. The slab has 40 cells unless stated and gives 12 states.

| Case | Reference | Measured | Criterion |
|---|---|---|---|
| Steady response, condition number 1.4e4 | full | 2e-14 | 1e-9 |
| Frequency response, 50 frequencies | full | 0.0009 % of the largest response, estimate 0.88 % by the stricter rule above | 1 %, and at most 3 times the estimate |
| The same, 20 / 40 / 80 cells | closed form (hyperbolic functions) | 0.47 / 0.23 / 0.12 % | 1 % on the finest, falling |
| Step of a flux and of the air temperature, 20 cells | all 189 eigenvectors of the full problem | 3e-7 of the range | 1 % |
| The same, 20 / 40 / 80 cells | eigenfunction series | 0.41 / 0.20 / 0.10 % | 1 % on the finest, falling |
| Decay of five starts without input: hot spot, three half waves, hot slice, uniform, noise | all 369 eigenvectors of the full problem | at most 0.20 % of the largest value | 1 %, estimate as above |
| Two blocks with a weak link, Biot number 1e-3 | two-body RC chain, closed form | 0.06 % | 1 % |
| Ramp, sine and pulses of a source | `solve_transient_heat_3d`, 2.5 s steps | 0.08 / 0.17 / 0.20 % | 1 % |
| 20 random boxes without input | stored energy | never grows | 1e-12 |
| Metres against millimetres; names in another order | itself | 6e-14, 1e-14 | 1e-9 |
| Range 1–1000 s: flux as sine of 1–100 Hz, ramp over 0.01–0.1 s, jump in 3 steps over 0.03–0.3 s | all eigenvectors of the full problem | all warn; first version 14–18, 15–17 and 0.3 % off | must warn |
| Range 1–1000 s: ramp over 1000 s; jump between times 1 s apart | the same | silent; 7e-9, 3e-5 off | silent, 2 % of the largest output |
| Range 1–1000 s: sine of 0.143 and 0.016 Hz; ramp over 5 s | the same | silent; 0.06, 0.0009 and 0.004 % off | silent, 2 % of the largest output |
| Each output of the last two rows by itself | the same | at most 0.07 % | 2 % of its largest value or of a hundredth of its steady response |
| Those three inputs on a cube heated in one corner | the same | at most 0.009 % for each output | the same |
| Error by the rule of the estimate at 50 other frequencies, ranges 1–1000 and 20–1e5 s | full | 1.0 times the estimate | 3 times |

The first version missed the criterion for the two sines and the short ramp: 8.7, 4.4 and 3.3 % off. Its error was relative to the largest response of a pair,
the steady one, and the outputs there are 25 to 80 times smaller. The rule was changed after that result, with new criteria registered before its first run. The slab
now has 20 states instead of 8 for the range 1–1000 s, and builds took 1.0 to 1.4 times as long on meshes of 3,213 to 18,081 nodes.

The full solver's error halves with its time step in the ramp, sine and pulse cases, so most of the difference there is its own.

Time on one core (reported, no criterion), 400 steps: with 3,213 nodes 0.6 s to build, then 6 ms per history against 0.6 s for the full solve; with
17,589 nodes 14 s, then 6 ms against 7.4 s. Building costs about as much as two full solves.
A solid cube is the costly shape: 46,656 nodes took 6 minutes and 1.7 GB, and 132,651 nodes were not finished after 25 minutes.

## Limits

- Linear tetrahedra and constant properties: no radiation, natural convection, thermal contact or temperature-dependent conductivity.
- Every connected part needs a prescribed temperature or convection.
- Conductivities and coefficients are fixed in the model. For sweeps over conductivities see the [reduced basis](reduced_basis.md). For the vibration modes of
  joined parts see [Craig–Bampton substructuring](substructuring3d.md): it keeps every interface node and gives frequencies, not a system with inputs and outputs.

[Files and FMUs](state_space_export.md) · [Structures](structural_state_space3d.md) · [Transient heat](transient_heat3d.md) · [Steady heat](thermal3d.md)
