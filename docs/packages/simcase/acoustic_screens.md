# Thin screens in acoustic documents (`acoustic_screens`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/acoustic_screens.md)

[Documentation home](../../README.md)

`acoustic_screens` puts a cloth, a felt, a wire mesh or a film inside the gas or on a [porous absorber](acoustics_porous_regions.md). It belongs to
[`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md) (planar and axisymmetric, with `"wall_model": "boundary_layer"`) and [`acoustics.pressure3d`](acoustics3d.md). For a rigid plate with holes use [`perforated_plates`](acoustics_perforated_plates.md).

## Example

[`screen_absorber.json`](../../../examples/simcase/screen_absorber.json) is a limp cloth 50 mm before a rigid wall. The part that matters:

```json
"acoustic_screens": {"cloth": {"specific_acoustic_impedance": "400 Pa s/m", "surface_mass_density": "0.1 kg/m^2"}}
```

`python -m simcase run examples/simcase/screen_absorber.json` gives absorption coefficients of 0.0127, 0.343, 0.930 and 0.965 at 200, 500, 1000 and 1716 Hz. Held still, the same cloth would absorb 0.117, 0.484, 0.867 and 1.000: **below about 500 Hz a light cloth moves with the sound instead of braking it.**

## Keys

| Key of `acoustic_screens.<name>` | Meaning |
|---|---|
| `specific_acoustic_impedance` (Pa s/m) | the flow resistance R: pressure difference over the velocity of a steady flow through the cloth |
| `surface_mass_density` (kg/m², g/m²) | the mass per area m of a limp screen, which the sound moves |
| `between` | 3D only and required: the two regions whose common faces are the screen ([as for plates](acoustics_perforated_plates.md#three-dimensions)) |
| `frame_contact` | `bonded`, required for a cloth on an absorber whose [frame moves](acoustics_porous_regions.md#a-frame-that-moves) and refused elsewhere: the frame carries it, so it needs an R, and the impedance is R alone |
| `accept` | {code: reason} for `W-PERFORATED-PLATE-RIM` |

- At least one of the first two. **R alone is a screen that is held still, m alone an airtight limp film, both a limp cloth.**
- In 2D the entry's name is a boundary selection between two regions.
- Screens and plates may stand in one document, each in its own place.

The impedance is 1/Z = 1/R + 1/(−iωm), in exp(−iωt): cloth and gas move side by side under the same pressure difference. It is not R − iωm, which would let a heavy cloth block the flow through its own pores.

## Results

Per frequency and screen: `interior_transfer_impedance`, the complex impedance used, and the power lost, `interior_impedance_dissipation_per_depth` (W/m) or `interior_impedance_dissipation` (W). The printed power balance has the screens' share, and the saved mesh is cut open along them, as along plates.

## Warnings and refusals

- `W-POROUS-FRAME`: a screen that is a mass (−Im Z above 10 Re Z at a frequency of the document) lies on a porous region. If it is glued there, it sits on the spring of the frame, which a rigid or limp frame leaves out; for one that only rests on it there is nothing to change. The porous region's `accept` takes it.
- `W-PERFORATED-PLATE-RIM`, 3D: the screen ends inside the gas, where linear elements are inaccurate.
- Refused before meshing: neither R nor m; a value not above 0; an outer boundary of the gas, which takes `specific_acoustic_impedance` itself; a place that another screen or a plate has; `"wall_model": "resolved"`; `acoustics.modes3d`.

## Validation

The criteria were fixed before the code was written. The reference solves the motion of the screen, 50 mm before a rigid wall; it was not compared with a measurement.

| Check | Threshold | Measured |
|---|---|---|
| D1 `run` against a direct engine call, 2D and 3D | identical bytes | identical |
| D4 absorption of a cloth held still, a limp cloth and a film, four frequencies: 2D; 3D, 3 mm elements | 1e-3; 1e-2 | 3.2e-8; 4.1e-5 |
| D7 a film resting on a limp foam, 367 Hz: 0.688 | 1e-3 | met |
| D8 power balance in 2D; the loss in the cloth against its own motion | 1e-10; 1e-3 | met |
| D9 g/m² against kg/m² | 1e-10 | met |
| D10 every refusal; `W-POROUS-FRAME` just inside and just outside its limit | exact | all |
| D11 saved files; the older acoustic examples | exact; identical bytes | all |

Eleven errors put into the code each fail a check, a series sum R − iωm among them. A screen that ends in the gas and the meshloom route were not run in 3D.

## Limits

Limp and flat: no bending stiffness or tension, so a stretched membrane has no resonance here. R is the same at every frequency and level. No thickness: a felt of some millimetres is better a [porous region](acoustics_porous_regions.md). `simcase.acoustic_places(document)` lists where a 2D document can hold a plate, a screen or a glued film. In Studio, screens are added and edited on the 2D boundary-layer page ([workspace](workspace.md#acoustics-with-boundary-layer-losses-on-the-2d-page)), not in 3D. macOS and Windows are not verified.
