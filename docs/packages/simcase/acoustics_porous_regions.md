# Porous sound absorbers in acoustic documents (`porous_regions`, `absorption`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/acoustics_porous_regions.md)

[Documentation home](../../README.md)

Two keys of the physics entry of [`acoustics.pressure3d`](acoustics3d.md) (3D) and
[`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md) (planar and axisymmetric, with `"wall_model": "boundary_layer"`):

- `porous_regions` fills regions with foam or fibrous material;
- `absorption` asks for the sound absorption coefficient at a driven boundary.

The models, their equations and what they leave out are on the [engine's page](../galerkin/porous_acoustics.md).

## Examples

| File | What it is |
|---|---|
| [`porous_lined_duct.json`](../../../examples/simcase/porous_lined_duct.json) | a silencer: a duct 40 mm high with 25 mm of foam on both sides over 200 mm, half modelled; transmission loss at 250 to 2000 Hz |
| [`porous_impedance_tube.json`](../../../examples/simcase/porous_impedance_tube.json) | 24 mm of foam on the rigid end of a 3D tube; absorption at 500 to 2000 Hz |

The parts that matter:

```json
{
  "materials": {
    "foam": {"porosity": 0.9996, "airflow_resistivity": "18709 Pa s/m^2", "tortuosity": 1.001,
             "viscous_characteristic_length": "70.93 um", "thermal_characteristic_length": "159.07 um"}},
  "physics": {"sound": {
    "porous_regions": {"lining": {"model": "johnson_champoux_allard", "gas": "air"}}}}
}
```

`python -m simcase run examples/simcase/porous_lined_duct.json` gives transmission losses of 2.15, 4.37, 10.40 and 18.90 dB; the tube absorbs
0.207, 0.464 and 0.797 of the sound. The half model carries only sound that is symmetric about the centre plane, which is what a plane wave
excites: the full duct, lined on both sides, gives the same loss.

## Keys

| Key of `porous_regions.<region>` | Meaning |
|---|---|
| `model` | required: `delany_bazley_miki` or `johnson_champoux_allard` |
| `gas` | required: the material in the pores, which gives the density, the speed of sound and, for the second model, `dynamic_viscosity`, `thermal_conductivity` and `specific_heat_capacity` |
| `ambient_temperature` | `acoustics.pressure3d` with `johnson_champoux_allard`: required. `acoustics.thermoviscous2d` uses its own |

| Property of the region's material | `delany_bazley_miki` | `johnson_champoux_allard` |
|---|---|---|
| `airflow_resistivity` (Pa s/m², kPa s/m²) | required | required |
| `porosity`, `tortuosity`, `viscous_characteristic_length`, `thermal_characteristic_length` | not read | required |
| `static_thermal_permeability` (m²) | not read | optional (Lafarge) |
| `frame_mass_density`, the bulk density of the dry frame | not read | optional: a limp frame |

- A property that the model does not read is reported (`I-UNUSED-PROPERTY`), so that both models can use one material.
- `mass_density` and `speed_of_sound` are refused in a porous material: write `frame_mass_density` and `gas`.
- In `acoustics.thermoviscous2d` the background is the gas, and the walls beside a porous region are plain rigid walls.

## Results

- Per frequency `porous_dissipation` (W), the power lost in all porous regions, or `porous_dissipation_per_depth` in 2D; it is part of the 2D power balance.
- `porous_regions` in the summary: per region the model, the gas and, per frequency, the complex effective density and bulk modulus.
- With `"absorption": {"at": <boundary>}`, `sound_absorption_coefficient` = 1 − |R|², R = (z − ρc)/(z + ρc), z the mean pressure over the mean velocity into the gas. The boundary carries
  `outward_normal_velocity`, or in 2D also `prescribed_acoustic_pressure`; it is one straight or flat face on the gas, at right angles to the axis in an axisymmetric document.

**The coefficient counts every loss beyond the boundary, not only the absorber's.** 1 − |R|² is the share of the sound
that does not come back: the boundary-layer losses of no-slip walls and the sound that leaves through an open or
impedance end count too. 300 mm of empty 6 mm channel absorbs 0.131 at 500 Hz through its no-slip walls (0 with slip
walls), and a ρc end absorbs all of it (1). For the absorber's own share, make the walls between the boundary and it
slip walls and its backing rigid.

**The coefficient assumes a plane wave at that boundary**, and `W-ABSORPTION-PLANE-WAVE` guards it:

- where the pressure there differs from its mean by more than 1 % of the incident wave's amplitude |p + ρc v| / 2
  (v into the gas; not of the mean, which is near zero at a node of a plane standing wave), no number is given (null).
  A boundary driven by
  `prescribed_acoustic_pressure` has a uniform pressure by definition, so there the **normal velocity** into the gas
  (grad p / (iωρ) of the P2 pressure, at points along the boundary) is checked instead, as ρc times its spread over the same
  amplitude. That velocity is less accurate than the pressure, so a **coarse mesh** can fail this check for a plane wave too:
  refine the mesh, or drive the boundary with `outward_normal_velocity`. With `"wall_model": "resolved"` that
  velocity has the no-slip profile of the walls, so a pressure-driven boundary is not checked: the number comes with a warning
  that says so (drive it with `outward_normal_velocity` to have it checked);
- above the first cut-on of the cross-section, which the summary gives as `absorption.cut_on_frequency`, the number comes with a warning. This is the cut-on of the **modelled** section: a half model does not have the
  antisymmetric wave of the full duct, which travels from half that frequency on.

## A frame that moves

By default the frame of an absorber stands still, or drifts with the air where the material gives a `frame_mass_density`. In a planar or axisymmetric [`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md) document, and in [3D](#a-moving-frame-in-3d), it can also have stiffness: it rings, follows a vibrating wall and carries a film
([when that matters](../galerkin/porous_acoustics.md#when-the-frame-matters), [the model](../galerkin/moving_frame.md)). [`bonded_film_absorber.json`](../../../examples/simcase/bonded_film_absorber.json) is 50 mm of stiff foam with a film glued to its face:

```json
{
  "materials": {
    "foam": {"porosity": 0.97, "airflow_resistivity": "57000 Pa s/m^2", "tortuosity": 1.54,
             "viscous_characteristic_length": "24.6 um", "thermal_characteristic_length": "73.8 um",
             "frame_mass_density": "46 kg/m^3", "poisson_ratio": 0.3, "mechanical_loss_factor": 0.115,
             "frame_youngs_modulus": "214 kPa"}},
  "physics": {"sound": {
    "porous_regions": {"lining": {"model": "johnson_champoux_allard", "gas": "air", "frame": "moving"}},
    "frame_mounting": {"right": "bonded", "bottom": "sliding", "top": "sliding"},
    "bonded_sheets": {"face": {"surface_mass_density": "0.5 kg/m^2"}}}}
}
```

It absorbs 0.042, 0.962 and 0.235 of the sound at 200, 367 and 1000 Hz; without the film 0.264, 0.285 and 0.752.

| Key | Meaning |
|---|---|
| `porous_regions.<region>.frame` | `rigid`, `limp` or `moving`. Left out: limp with a `frame_mass_density`, else rigid. **`moving` is never taken from the material**: a `frame_youngs_modulus` alone changes nothing and is reported (`I-UNUSED-PROPERTY`), so one material can serve all three |
| `frame_mounting` {boundary: `bonded` or `sliding`} | how the moving frame sits on **every** wall it touches; one left out is refused by name. `bonded` is glued and follows the wall's `outward_normal_velocity`; `sliding` follows it along the normal only, as on a symmetry line. It stands beside the wall's own condition |
| `bonded_sheets.<selection>.surface_mass_density` | an airtight limp sheet glued to the frame's face towards the gas. A film that only rests on a moving frame is not modelled: draw it with a small gap, as an [`acoustic_screens`](acoustic_screens.md) entry in the gas |

- `moving` needs `frame_mass_density`, `frame_youngs_modulus`, `poisson_ratio` (0 to 0.45) and `mechanical_loss_factor` (0 to 1) of the **dry foam as a whole**, not of the solid it is made of. Outside 1 kPa to 10 MPa `frame_youngs_modulus` gives `W-MAGNITUDE`. A `youngs_modulus` in a porous material is refused.
- The results gain `frame_dissipation_per_depth`, a part of `porous_dissipation_per_depth`, and `frame_displacement` in the saved fields (nan where no frame moves).
- In an axisymmetric document the axis takes no `frame_mounting`.
- **A plate or a cloth on a moving frame** needs `frame_contact` in its own entry, in 2D and 3D. There is no default, since much hangs on it:

| Entry | `frame_contact` | Meaning |
|---|---|---|
| [`perforated_plates.<name>`](acoustics_perforated_plates.md) | `bonded` | the plate holds the frame: it is at rest and the frame's face is glued to it; the holes end in the pores |
| | `gap` | the plate is at rest, with a narrow gap, not drawn, before a free frame |
| [`acoustic_screens.<name>`](acoustic_screens.md) | `bonded` (the engine's `"carried"`) | the frame holds the cloth: it is glued on and moves with the frame; the air passes it relative to the frame |

  Glued on or with a gap, a plate gives very different results: over 50 mm of stiff foam at 367 Hz the absorption was 0.66 and 0.48. If the mounting is not known, run both; the difference is the uncertainty.
  `porous_contact` follows from `frame_contact` and is refused beside it. A cloth that stands off is drawn with its gap. An airtight sheet goes into `bonded_sheets`. A plate that vibrates or only leans on the foam, and a cloth that lies loose, are not modelled.

### A moving frame in 3D

`acoustics.pressure3d` takes the same keys. A sheet names its two regions, as [plates](acoustics_perforated_plates.md) do in 3D:

```json
"frame_mounting": {"z1": "bonded", "left": "sliding", "right": "sliding", "bottom": "sliding", "top": "sliding"},
"bonded_sheets": {"film": {"between": ["gas", "foam"], "surface_mass_density": "0.5 kg/m^2"}}
```

- A boundary may run past the frame, as the sides of a tube do: only its part beside the frame is held. A `sliding` boundary may face any way and is made of flat parts; a curved one is refused.
- **The document is then solved on ten-node tetrahedra, but saved at the vertices.** `acoustic_pressure` and `frame_displacement` in the files are linear between vertices and so coarser than the solution; the summary says so (`saved_fields`). The absorption coefficient and the powers are taken from the solution itself.
- `frame_dissipation` (W) stands beside `porous_dissipation`, of which it is a part.
- Limit: 100,000 unknowns, about 7.5 GB and four minutes **per frequency** on one core ([sizes](../galerkin/moving_frame.md#in-three-dimensions)); above it the document is refused at `mesh.element_size` with the count, the memory and the time.

## Warnings and refusals

- `W-POROUS-RANGE`: frequency / airflow_resistivity of `delany_bazley_miki` below 0.01 or above 1 m³/kg, a viscous length above the thermal one, or
  parameters that look like a wrong unit ([which](../galerkin/porous_acoustics.md#what-the-models-leave-out)). Below 0.0065 m³/kg the model's density is unphysical and the document is
  refused (`E-DOMAIN`). Every frequency of the document is checked, before meshing.
- `W-POROUS-MESH`: the longest element edge in a porous region is too long for the wave **in the material** at the highest frequency; the message gives the size to use.
- `W-POROUS-FRAME`: a nonzero `outward_normal_velocity` drives a face of a porous region. If that is a wall that vibrates, the frame moves with it and can ring, which neither the rigid nor the limp frame does ([`moving`](#a-frame-that-moves) does)
  ([how much it matters](../galerkin/porous_acoustics.md#when-the-frame-matters)). A bare stiff foam at rest can be wrong by up to 0.5 too, **without a warning**: its stiffness is not in the document.
  An [`acoustic_screens`](acoustic_screens.md) film on the region gives it too.
- Acknowledging them: a porous region takes `"accept": {code: reason}` for its `W-POROUS-RANGE`, `W-POROUS-MESH` and `W-POROUS-FRAME`, and
  `absorption` takes one for `W-ABSORPTION-PLANE-WAVE`, as a quantity's `accept` does. An acknowledged warning is listed
  with its reason, and `--strict` passes it.
- Refused before meshing: an unknown region; a region also in `narrow_ducts`; a porous material in a region without an entry; a missing or impossible parameter; a `gas` that is no gas; `"wall_model": "resolved"`;
  `acoustics.modes3d`; an absorption boundary without a drive; an absorption boundary that is not the only source (another
  boundary with a nonzero `outward_normal_velocity` or `prescribed_acoustic_pressure`: the reflected wave would carry that sound
  too, and the number would be wrong without a trace). A `prescribed_acoustic_pressure` of 0 Pa elsewhere is a boundary, not a
  source.

## Validation

The criteria were fixed before the code was written. Mode matching solves the lined duct with 18 waves in the duct and 36 in the lining and is converged to 6e-4 dB.

| Check | Threshold | Measured |
|---|---|---|
| Q1 `run` against a direct engine call, both examples | identical bytes | identical |
| Q2 transmission loss of the lined duct against mode matching, 250 to 2000 Hz | 0.1 dB | 0.002 dB |
| Q3 wavenumber in a 400 mm lining, 1000 and 2000 Hz: K, Im K | 5e-3, 1e-2 | 8.0e-5, 1.6e-4 |
| Q4 absorption in the 3D tube: both models and a limp frame | 1e-2 | 2.2e-3 |
| Q5 a layer behind air, planar and axisymmetric | 1e-3 | 2.4e-8 |
| Q6 power balance in 2D; lost over arriving power against the coefficient in 3D | 1e-10; 1e-2 | met |
| Q7 mm against m; Pa s/m² against kPa s/m²; twice the drive | 1e-10; 1e-12; 1e-12 | met |
| Q8 every refusal and warning, just inside and just outside its limit | exact | all |
| Q9 saved files; the older acoustic examples | exact; identical bytes | all |
| Q10 the full duct against its half | 1e-9 | 2.4e-13 |

- A one-mode transfer matrix, often used for lined ducts, gives 2.23, 4.55, 10.60 and 17.84 dB here: 0.1 dB off at 250 Hz and 1.1 dB at 2000 Hz.
- Ten errors put into the code each fail a check.

For the moving frame, fixed before its code was written; the reference is Biot's equations in two displacements, written separately, and no measurement was compared:

| Check | Threshold | Measured |
|---|---|---|
| D1, D13 `run` against a direct engine call: film, glued and sliding corner | identical bytes | identical |
| D5, D7 absorption bare and with the film | 1e-3 | 5.5e-7 |
| D5 sound of a wall that vibrates under the foam | 0.02 dB | 5.3e-6 dB |
| D6 `rigid` and `limp` written out against documents without `frame` | identical bytes | identical |
| D8 power balance | 1e-10 | met |
| D9 kPa, g/cm³, g/m² against Pa, kg/m³, kg/m² | 1e-10 | met |
| D10 every refusal and warning; the bound counts the displacement | exact | all |

Thirteen errors put into the code each fail a check.

A cloth and a plate on a moving frame, fixed before their code was written: absorption at 200, 367 and 1000 Hz against closed forms in planar and round documents 1e-3, measured 1.2e-4, and in 3D 5e-3, measured 5.7e-7; documents against engine calls identical bytes, met; every refusal, all.

In 3D, 50 mm of the stiff foam at 367 Hz on 5 mm elements: the document against the engine on its mesh 1e-12, met; absorption bare and with the film within 5e-3, measured 4.3e-7; sound of a wall that vibrates under the foam within 1e-2, measured 6.6e-7.

## Limits

A perforated facing is a [plate](acoustics_perforated_plates.md). No Studio screen in 3D (the 2D boundary-layer page adds and edits absorbers, also with a moving frame, [workspace](workspace.md#acoustics-with-boundary-layer-losses-on-the-2d-page)) or export to other formats. macOS and Windows are not verified.
