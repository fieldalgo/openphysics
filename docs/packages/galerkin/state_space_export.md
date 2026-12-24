# State-space models as files and FMUs

**English** | [한국어](../../locales/ko/pages/packages/galerkin/state_space_export.md)

`galerkin.state_space_export` stores a state-space model of [heat](state_space3d.md) or of a [structure](structural_state_space3d.md) in a file, reads it back, and
exports it as a Functional Mock-up Unit (FMU) for system simulation tools.

```python
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.state_space3d import AmbientTemperatureInput, HeatFluxInput, MeanTemperatureOutput, reduce_heat_3d
from galerkin.state_space_export import export_fmu, load_state_space, save_state_space

plate = box_mesh(0.06, 0.04, 0.02, 12, 8, 4)
model = reduce_heat_3d(
    plate, thermal_conductivity=200.0, volumetric_heat_capacity=2.4e6,
    inputs={"flux": HeatFluxInput("z1"), "air": AmbientTemperatureInput("z0", heat_transfer_coefficient=500.0)},
    outputs={"top": MeanTemperatureOutput(faces="z1")}, time_range=(1.0, 1e4), initial_temperature=300.0)

save_state_space(model, "plate.npz")                              # or "plate.mat" for MATLAB
again = load_state_space("plate.npz")
print(np.array_equal(again.decay_rate, model.decay_rate))         # True: bit for bit

export_fmu(model, "plate.fmu", model_name="plate", input_start={"air": 300.0})
```

## NumPy and MATLAB files

`save_state_space` writes the arrays of the model under their own names and one JSON text `metadata` with the format, its version, the kind of model
and the names and units, with the `notes` of the model if it has any. In MATLAB, `load plate.mat` and `jsondecode(metadata)` give everything; the equations are on the page of the model.

- `load_state_space` returns the model bit for bit. It runs no code from the file, and refuses unknown formats, versions and entries, inconsistent
  contents, and files whose SHA-256 does not match. The checksum shows damage, not intent.
- **Read `.mat` files only from sources you trust.** SciPy's reader can crash Python on a damaged file before galerkin can check it. Prefer `.npz` for keeping models.
- The shapes of the mesh are not stored, so `rebuild` does not work on a loaded model.

## Functional Mock-up Units

`export_fmu` writes an FMU for **Co-Simulation, FMI 3.0 or 2.0, with C sources and no binaries**. The importing tool must be able to compile it.

- **Take 3.0, the default, when your tool reads it, else `version="2.0"`.** Both compute the same bits and refuse the same calls. The unit of 2.0 also holds `documentation/index.html` with the command that builds a
  shared library by hand; not every tool that reads FMI 2.0 compiles sources itself.

- The names of inputs and outputs are those of the model, with their units.
- **Inputs are constant over a communication step**, as in `simulate(..., hold=True)`. The step is then exact for any size, also a varying one. An input that changes
  smoothly needs steps short enough to follow it.
- A step past the stop time that the tool has set returns an error, as the standard asks; the rounding of added step sizes is allowed for.
- **The unit gives no warning when it is used outside the range of the model**, as `simulate` does. The range is in its description.
- The `notes` of a model, texts such as warnings, are part of the description too: `dataclasses.replace(model, notes=("mesh not checked",))`.
- The unit refuses inputs that are not finite numbers, and a step that does not start at the time it has reached.
- `input_start` sets inputs before the tool does. It is required for ambient temperatures, which would otherwise start at 0 K; other inputs start at 0.
- The C file needs no library beyond the C99 mathematics functions. It carries the Apache-2.0 notice of galerkin. The headers of FMI are not inside, as the
  standard asks. The signatures of the FMI functions were generated from `fmi3FunctionTypes.h` of FMI 3.0.2 or `fmi2FunctionTypes.h` of FMI 2.0.5 (2-clause BSD), whose notice is in the C file; see
  [third-party components](../../third-party.md#data-and-published-numbers).
- Errors are always logged, also when the tool has switched debug logging off.
- After a refused call or step the unit goes on from its unchanged state. After inputs that made the state infinite or not a number it needs a reset.
- Not supported: Model Exchange, saving and restoring the state of the unit, derivatives.

## Validation

The criteria were registered before the first run. Tests: `tests/galerkin/test_state_space_export.py`, for FMI 2.0 `test_state_space_export_fmi2.py`.

| Case | Measured | Criterion |
|---|---|---|
| Models of heat, a free and a clamped part, through `.npz` and `.mat` | every number bit for bit | bit for bit |
| Every number in the C text, read back in Python | equal to the model | equal |
| Compiled C against `simulate`, 200 uneven steps, relative to the range of each output | 9.2e-15 | 1e-12 |
| Compiled C, 12 single modes from rigid to heavily damped, 10 step sizes, against 40 digits | 6.9e-14 | 1e-12 |
| FMI 2.0, compiled C against `simulate`, 200 uneven steps | 4.7e-15 | 1e-12 |
| FMI 2.0 against 3.0, the same steps | the same bits | the same bits |
| Three units of each version in FMPy 0.3.32: validation | no message | no message |
| The same: simulation against `simulate`, 300 uneven steps | 9.8e-15 | 1e-9 |

- **Compiled C is not verified on Windows**, where the tests have no C compiler. They compile and run it with `cc` on Linux and macOS. So far it has run on Linux only (GCC and
  Clang); a macOS run has not been read yet.
- FMPy ran in a study, not in the tests. The XML files also pass the schemas of FMI 3.0.2 and 2.0.5. With the headers of 2.0.5 the C text
  compiles without a warning in GCC and Clang and defines exactly the 44 functions of the standard.
- The `.mat` file was read back with SciPy only, not with MATLAB.
- **No other tool was tried.** Whether Simulink, OpenModelica or others import a unit with sources only is not verified.
