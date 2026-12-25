# Sound with viscous and thermal wall losses (`acoustics.thermoviscous2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/acoustics_thermoviscous2d.md)

[Documentation home](../../README.md)

`acoustics.thermoviscous2d` computes time-harmonic sound in one gas of a `2d` or `axisymmetric` component, where friction and
heat conduction at the walls matter: slits, vents, microphones, perforated plates. It runs
[`galerkin.thermoviscous_acoustics`](../galerkin/thermoviscous_acoustics.md) once per frequency, from Python or the command line.
For lossless sound in 3D see [`acoustics.pressure3d`](acoustics3d.md).

## Examples

| File | What it is |
|---|---|
| [`thermoviscous_slit.json`](../../../examples/simcase/thermoviscous_slit.json) | a slit 0.2 mm wide and 5 mm long, half modelled, 1 Pa in, closed by ρc; transmission loss at 1, 3 and 10 kHz |
| [`thermoviscous_resonator.json`](../../../examples/simcase/thermoviscous_resonator.json) | half of a planar Helmholtz resonator with `"wall_model": "boundary_layer"`, 1 to 2 kHz |
| [`thermoviscous_microphone_gap.json`](../../../examples/simcase/thermoviscous_microphone_gap.json) | an axisymmetric air gap 2 µm high and 100 µm in radius, its floor moving at 1 mm/s, its rim open |

The slit's physics and mesh:

```json
{
  "physics": {"sound": {
    "type": "acoustics.thermoviscous2d", "ambient_temperature": "293.15 K",
    "prescribed_acoustic_pressure": {"left": "1 Pa"},
    "specific_acoustic_impedance": {"right": "413.32 Pa s/m"},
    "slip_walls": ["bottom"],
    "frequency": {"unit": "kHz", "values": [1, 3, 10]},
    "transmission": {"from": "left", "to": "right"}}},
  "mesh": {"element_size": "25 um", "controls": [
    {"select": "top", "near": "10 um", "far": "25 um", "refinement_distance": "60 um"}]}
}
```

`python -m simcase run examples/simcase/thermoviscous_slit.json` gives transmission losses of 0.363, 0.471 and 0.746 dB.

> **The microphone gap is thinner than the model likes.** At 2 µm the mean free path of air (0.067 µm) is no longer small, and
> the gas slips along the walls. First-order slip multiplies the viscous flow of a slit of height h by 1 + 6·0.067 µm/h: 1.05 at
> h = 8 µm and 1.2 at 2 µm. The model omits slip, so **at 2 µm the real damping is roughly 17 % lower than computed**, and below about
> 8 µm it is more than 5 % lower.

## A muffler: draw a round pipe as axisymmetric

[`thermoviscous_muffler.json`](../../../examples/simcase/thermoviscous_muffler.json) is a round pipe of 40 mm that opens into a chamber of 120 mm diameter and
240 mm length. **The component is `axisymmetric`**: x is the radius from 0 at the axis, y runs along the pipe, and only one side of the
axis is drawn. The same outline drawn as `2d` is a flat box between two wide plates. It has an area ratio of 3 instead of 9, and holds back far less:

| Frequency | `axisymmetric` | Formula, m = 9 | Drawn as `2d` | Formula, m = 3 |
|---:|---:|---:|---:|---:|
| 200 Hz | 11.1 dB | 11.0 dB | 3.1 dB | 3.1 dB |
| 357 Hz | 13.3 dB | 13.2 dB | 4.5 dB | 4.4 dB |
| 500 Hz | 11.7 dB | 11.5 dB | 3.7 dB | 3.4 dB |
| 714 Hz | 0.3 dB | 0.0 dB | 0.1 dB | 0.0 dB |
| 1000 Hz | 13.0 dB | 12.7 dB | 4.2 dB | 4.2 dB |

The formula is TL = 10 log₁₀(1 + ((m − 1/m)/2)² sin²(2π f L/c)) for a ratio m of the areas. Nothing warns, because a flat silencer is a real thing too.
`transmission` needs a drive at `from` and an impedance of ρc at `to`.

## Keys

| Key of `physics.<name>` | Meaning |
|---|---|
| `frequency` | required: one frequency or a tagged array of 1 to 100, each > 0 Hz and given once; or [one-third octave bands](acoustic_bands.md) |
| `ambient_temperature` | required |
| `prescribed_acoustic_pressure` | `{boundary: pressure}` |
| `outward_normal_velocity` | `{boundary: v_n}`, positive leaving the gas; a wall that moves into the gas is negative. Straight boundaries only; under one name, parallel faces each move along their own normal |
| `specific_acoustic_impedance` | `{boundary: Z > 0}`; ρc absorbs a plane wave leaving along the normal |
| `slip_walls` | boundaries without friction or heat flux (symmetry planes), parallel to an axis |
| `adiabatic_walls` | no-slip walls without heat flux |
| `wall_model` | `"resolved"` (default) or `"boundary_layer"`, see below |
| `transmission` | `{"from": driven boundary, "to": impedance boundary}` |
| `porous_regions`, `absorption` | foam or fibrous material in regions (`boundary_layer` only), and the absorption coefficient at a boundary: [porous absorbers](acoustics_porous_regions.md) |
| `perforated_plates` | plates with round holes between two regions (`boundary_layer` only): [perforated plates](acoustics_perforated_plates.md) |
| `acoustic_screens` | cloths, wire meshes and films between two regions (`boundary_layer` only): [thin screens](acoustic_screens.md) |
| `frame_mounting`, `bonded_sheets` | the walls of an absorber whose frame moves, and films glued to it: [a frame that moves](acoustics_porous_regions.md#a-frame-that-moves) |

- Every other exterior boundary is a rigid, no-slip wall at the ambient temperature (`I-DEFAULT-BOUNDARY`).
- The gas's material gives `mass_density`, `speed_of_sound`, `dynamic_viscosity`, `thermal_conductivity` and
  `specific_heat_capacity`. `bulk_viscosity` is optional (0). `isobaric_expansion_coefficient` is optional for a gas
  (1/T0) and required for a liquid.
- Drives and impedances are real and in phase. Drives are **peak** amplitudes, not rms (a pressure of 1 Pa is 1 Pa peak, 91 dB SPL), and so are the fields; powers are time averages. A boundary takes one condition, and two names may not share a part of the boundary.

## Which wall model

| | `resolved` | `boundary_layer` |
|---|---|---|
| Solves | the full linearised equations | the pressure, with the layers as a wall condition |
| Mesh | elements of half a boundary layer at every wall | set by the wavelength and the geometry |
| Holds | in ducts of any width | in wide, gently curved ducts |

The boundary layers in air are 69 µm (viscous) and 82 µm (thermal) thick at 1 kHz and fall as 1/√f.

- **`resolved`**: refine the walls with `mesh.controls` (`near`, `far`, `refinement_distance`). The mesher makes evenly shaped triangles, so a
  long wall costs many of them. After meshing and before solving, `W-BOUNDARY-LAYER-MESH` reports wall elements higher than one
  layer, or longer than one where a wall meets a driven or open end, **at the highest frequency**. It names the size to use.
  After the solve it also names a boundary whose mean velocity or end impedance is more than 1 % from the one given.
- **`boundary_layer`**: refused when two walls, or a wall's radius of curvature, are within 3 layers at the lowest frequency, and
  `W-BOUNDARY-LAYER-RANGE` within 10. In a tube the condition is 5.6 % off in the attenuation at a radius of 10 viscous layers and
  about 15 % at 3 thermal layers ([range](../galerkin/thermoviscous_acoustics.md#range-of-the-wall-condition)).

## Results

`fields.npz` holds the mesh, `edges`, `frequency` (F,) and complex `acoustic_pressure`: (F, N) at the nodes for `resolved`,
with `particle_velocity` (F, N + E, 2) and `temperature_change` (F, N + E) at the nodes and edge midpoints; (F, N + E) for
`boundary_layer`. `summary.json` gives per frequency:

- `acoustic_input_power`, `viscous_dissipation`, `thermal_dissipation` and `impedance_absorbed_power`, time averages, `_per_depth` in 2D and
  also in W when the component has a depth. The first equals the sum of the others on any mesh, so that is no check of accuracy;
- per driven or impedance boundary, `mean_acoustic_pressure`, `mean_outward_normal_velocity` and their ratio
  `specific_acoustic_impedance`, with the velocity out of the gas as in the input key. `specific_acoustic_impedance_into_gas`, its
  negative, is the impedance a drive sees looking into the gas; its real part is positive where the drive puts power in;
- with `transmission`: `pressure_transfer_ratio` = p(to)/p(from); `power_transmission_coefficient`, the power absorbed at `to`
  over that of the plane wave arriving at `from`, taken as (p − ρc v_n)/2 of the means there; and `transmission_loss` in dB. They
  assume plane waves at `from` and `to`. **`W-TRANSMISSION-END` says where that fails, at either end**: above its first cut-on, c/2 over the width in 2D, and just below it where
  sound of another shape reaches the end (its uneven part is above 5 % of the arriving wave). A duct of 100 mm that narrows to 50 mm gave 21.6, 2.4 or 1.3 dB at 1800 Hz by
  its length and its drive, for 5.9 dB by mode matching; its cut-on is 1716 Hz. The value is given all the same, and so are the band averages. An obstacle close to an end is reported
  in the same way at any frequency: a wall 10 mm behind it cost up to 1.7 dB. An end with a prescribed pressure is judged by the velocity there, without ten friction layers at
  its corners; one that is bent, or that lies in those layers as in a narrow slit, is not judged. The loss is the usual one only when `to` has Z = ρc; otherwise that end reflects and
  `W-TRANSMISSION-END` says so. It also reports a coefficient above 1, which means
  that another drive feeds `to` or that no plane wave arrives at `from`;
- the layer thicknesses and, for `resolved`, both resolution ratios per wall.

`engine_warnings` lists every warning of the engine with its frequency. The formats are `acoustics.thermoviscous2d-result-v1` with the layouts
`acoustics-thermoviscous2d-p2p2p1-v1` and `acoustics-boundary-layer2d-p2-v1`. Triangles with all three corners on no-slip or driven edges are split at
their centroid first (`split_corner_triangles`); the saved mesh is the split one.

## Refusals

Before meshing: no drive; a boundary in two keys, an unknown one or the axis; a frequency that is not positive, repeated or above
100 entries; Z ≤ 0; a missing or non-positive gas property; two gases; `transmission` ends without a drive or an impedance; `pml`,
`mode_count`, `narrow_ducts`, `element_order`, `prescribed_velocity`; plots; a study other than `single`. After meshing: a slanted slip
wall, a curved velocity boundary, two names on one edge (both are named), a duct too narrow for `boundary_layer`, more than 300,000
complex unknowns.

## Validation

The criteria were fixed before the kind was written. References are the exact mode of a slit, a transmission line and closed forms, all apart
from the solver.

| Check | Threshold | Measured |
|---|---|---|
| D1 `run` against a direct engine call, every example | identical bytes | identical |
| D2 slit input impedance against a transmission line | 2e-2 | 1.3e-3 |
| D2b slit wavenumber from two lengths, 1, 3, 10 kHz: K, Im K | 5e-3, 1e-2 | 1.5e-4, 4.5e-4 |
| D3 slit viscous and thermal loss, each | 3e-2 | 1.8e-2 |
| D4 mean pressure of the squeezed gap, 1, 10, 100 kHz | 1e-2 | 2.2e-3 |
| D5 resonator, `boundary_layer` against `resolved`: resonance, Q | 1 %, 10 % | 0.09 %, 1.5 % |
| D7 power identity | 1e-10 | 8.6e-12 |
| D8 transmission of a lossless duct: coefficient − 1 | 1e-3 | 1.6e-5 |
| D8 the same with Z = 2ρc: coefficient against 8/9 | 1e-3 | 1.2e-5 |
| D9 the same slit in µm; twice the drive | 1e-10; 1e-12 | 0; 0 |
| D10 to D12 warnings, refusals, saved files | exact | all |

- D2 and D3 keep the effect of the slit's ends, which the transmission line lacks: the flat velocity at the impedance end costs extra viscous loss. D2b compares two lengths, each with two end impedances, so the ends cancel.
- Eight registered errors put into the code each fail a check. A reversed velocity fails D4 but not D2, whose example has no velocity drive.
- `tests/simcase/test_acoustics_thermoviscous2d.py` runs D2b at two frequencies and D5 at three, on a coarser wall mesh. The registered runs are
  `document_slit` and `document_resonator` of `studies/thermoviscous_acoustics_judgement.py`.

## Limits

One gas at rest besides porous absorbers, linear sound, rigid walls without slip. No 3D, Studio for the resolved model (Studio's 2D page runs the boundary-layer model, [workspace](workspace.md#acoustics-with-boundary-layer-losses-on-the-2d-page)), complex drives, perfectly matched layer or export to other formats. macOS
and Windows are not verified.
