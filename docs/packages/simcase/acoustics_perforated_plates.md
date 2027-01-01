# Perforated plates in acoustic documents (`perforated_plates`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/acoustics_perforated_plates.md)

[Documentation home](../../README.md)

`perforated_plates` of [`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md) (planar and axisymmetric, with `"wall_model": "boundary_layer"`) puts a rigid plate with round holes
inside the gas or on a [porous absorber](acoustics_porous_regions.md). [`acoustics.pressure3d`](acoustics3d.md) takes it [too](#three-dimensions). No hole is meshed: the pressure jumps across the plate by its impedance times the velocity.
The impedance, where it comes from and what it leaves out are on the [engine's page](../galerkin/perforated_plates.md).

## Examples

| File | What it is |
|---|---|
| [`perforated_absorber.json`](../../../examples/simcase/perforated_absorber.json) | a plate with 0.3 mm holes, 50 mm before a rigid wall; absorption at 250 to 1500 Hz |
| [`perforated_lined_duct.json`](../../../examples/simcase/perforated_lined_duct.json) | the silencer of `porous_lined_duct.json` with a perforated facing that the foam touches; transmission loss at 250 to 2000 Hz |

| [`perforated_tube_3d.json`](../../../examples/simcase/perforated_tube_3d.json) | the plate of the first example in a square 3D tube |

The parts of the first that matter:

```json
{
  "geometry": {"components": {"tube": {
    "features": [{"name": "cavity", "type": "rect", "x": 50, "y": 0, "w": 50, "h": 20, "material": "air"}],
    "selections": {"plate": {"boundary": {"between": ["cavity", "background"]}}}}}},
  "physics": {"sound": {
    "perforated_plates": {"plate": {"hole_diameter": "0.3 mm", "plate_thickness": "0.5 mm", "open_area_ratio": 0.01,
                                    "hole_ends": "computed_sharp_edges"}}}}
}
```

The gas behind the plate is a feature of its own, so that a boundary selection between the two regions can name the plate. `python -m simcase run examples/simcase/perforated_absorber.json` gives absorption
coefficients of 0.225, 0.775, 0.993, 0.822 and 0.467. The silencer's transmission losses are 2.32, 4.98, 12.21 and 26.01 dB, against 2.15, 4.37, 10.40 and 18.90 dB without the facing.

## Keys

| Key of `perforated_plates.<selection>` | Meaning |
|---|---|
| `hole_diameter`, `plate_thickness` | required |
| `open_area_ratio`, or `hole_spacing` with `hole_pattern` | one of the two. The spacing b is from centre to centre; the open share is πd²/(4b²) for `square` and πd²/(2√3 b²) for `triangular`, 15 % more. The pattern has no default |
| `hole_ends` | required: `computed_sharp_edges`, or `given_factors` with `end_resistance_factor` and, if known, `end_mass_factor`: the friction and the mass at the ends of a hole ([what they are](../galerkin/perforated_plates.md#friction-at-the-hole-ends)) |
| `porous_contact` | `true` or `false`; required for a plate on a region of `porous_regions`, refused elsewhere |
| `frame_contact` | `bonded` or `gap`; required in its place where the [frame](acoustics_porous_regions.md#a-frame-that-moves) of that region moves |

- `computed_sharp_edges` is for clean, sharp edges; no measurement was compared. For rounded, burred or painted edges give factors measured on such a plate.
- **`porous_contact`** decides much: an absorber that touches the plate can multiply its resistance ([by how much](../galerkin/perforated_plates.md#an-absorber-beside-the-plate)). `false` stands for a gap of about a hole diameter or more that the drawing
  leaves out.
- The holes hold the document's gas. A document takes any number of plates; they may end in the gas, meet, or lie at an angle.

## Three dimensions

In [`acoustics.pressure3d`](acoustics3d.md) an entry has the same keys and one more, which is required:

```json
"perforated_plates": {"plate": {"between": ["air", "air_behind"], "hole_diameter": "0.3 mm", "plate_thickness": "0.5 mm",
                                "open_area_ratio": 0.01, "hole_ends": "computed_sharp_edges"}}
```

- **`between` names two regions**, and all their common faces are the plate. The entry's own name is free. A plate on a part of them needs regions of its own.
- In a stack of `layers` a region is a **material**. For the same gas on both sides, write its record twice under two names (`air`, `air_behind`) and give one of the layers the second.
- The holes hold the gas beside the plate, for an absorber the gas in its pores; it has to be the same on both sides and needs a `dynamic_viscosity`.
- **Let the plate reach the walls.** These documents solve on linear elements, which are poor where a plate ends inside the gas; `W-PERFORATED-PLATE-RIM` says so. In a stack of layers a plate always reaches the walls.
- Regions in `narrow_ducts` take no plate, and `acoustics.modes3d` takes none.

`python -m simcase run examples/simcase/perforated_tube_3d.json` gives the same absorption as the planar example, 0.225, 0.774, 0.993, 0.822 and 0.467.

## Loud sound

The model is linear. Above some velocity in the holes, jets form and the resistance grows with the level. `W-PERFORATED-PLATE-LEVEL` comes where the added resistance is estimated to be more than **10 % of the linear one; the 10 % is our choice**, no standard value.
The estimate is a fit of Temiz and others (2016) to 118 measured points of sharp-edged holes 0.3 to 1.6 mm wide:

added resistance of a hole = ρu/(2C²)/(1 + 2 Sr [1 + 0.06 e^(3.74/x)]), Sr = ωd/u, x = d√(ωρ/4η), C = 0.7,

with u the peak velocity averaged over the hole. The limit depends on the plate and the frequency; for common plates between 250 and 2000 Hz it lies between 0.65 and 3.5 m/s.

- The summary **always** gives the largest velocity in the holes and its limit, per plate and frequency (`hole_particle_velocity`, `hole_particle_velocity_limit`), also without a warning. Both are peak values.
- **The solve scales with the drive.** With a drive of 1 Pa these numbers say nothing about a louder sound: multiply the velocity by the real pressure over 1 Pa and compare it with the limit.
- The result is not corrected for the level. The measurements end at x = 8; the message says when a plate is beyond. Rounded edges make weaker jets, so the warning is early for them.

## Results

- Per frequency and plate: `interior_transfer_impedance`, the complex impedance used, with the absorber's part; `interior_impedance_dissipation_per_depth` (W/m), or `interior_impedance_dissipation` (W; axisymmetric and 3D), the power lost in the plate; and the two velocities. The printed power balance has the plates' share.
- `perforated_plates` in the summary repeats each plate with its open share and spacing; without a given pattern the spacing is that of a square one.
- The saved mesh is cut open along the plates: a node on a plate is there twice, once for each side with its own pressure. The 3D page of Studio runs such a document without controls for the plate: a probe and a cut read the side they are on, the surface shows one side at the plate and within one triangle of it.

## Warnings and refusals

- `W-PERFORATED-PLATE-RANGE`: x outside 0.3 to 30, an open share outside 0.01 to 0.04, or a plate thinner than half a hole diameter with `computed_sharp_edges`; no `end_mass_factor` with narrow holes (x below 10) or above an open share of 0.08;
  holes under 0.7 µm; a plate thicker than a tenth of the wavelength in its holes, or holes further apart than a tenth of a wavelength, at the highest frequency; holes under four viscous characteristic lengths of an absorber that touches the plate; a plate less than three
  hole distances wide.
- `W-PERFORATED-PLATE-LEVEL`: see above.
- `W-PERFORATED-PLATE-RIM`, 3D: a part of the plate's rim ends inside the gas. A plate that meets another one there does not count.
- A plate takes `"accept": {code: reason}` for these warnings, as a quantity's `accept` does; `--strict` then passes them.
- Refused before meshing: **an open share above 0.08 with `computed_sharp_edges`**, the largest it was checked at (use `given_factors`); holes that would touch; both or neither way to give the open share; a factor beside `computed_sharp_edges`; a name that is an outer boundary, which takes
  `specific_acoustic_impedance`; a selection that runs over a wall or a void; two plates in one place; a missing `porous_contact`, or `true` where the absorber changes along the plate; `"wall_model": "resolved"`; in 3D a missing `between`, one region twice, different gases on the two sides, two plates between the same regions, and, after
  meshing, regions that share no face.

## Validation

The criteria were fixed before the code was written.

| Check | Threshold | Measured |
|---|---|---|
| T1 `run` against a direct engine call, both examples | identical bytes | identical |
| T2 absorption and velocity in the holes, a plate before a cavity, against the closed form | 1e-3 | 2.1e-6 |
| T3 transmission loss of the lined duct with its facing against mode matching, in contact and with a gap | 0.1 dB | 0.0015 dB |
| T4 spacing against open share, both patterns; m against mm | 1e-12; 1e-10 | met |
| T5 the limit put back into the fit, written separately, gives 10 % | 1e-10 | met |
| T6 the warning just below and just above the limit; the velocities scale with the drive | exact; 1e-12 | met |
| T7 power balance of both examples | 1e-10 | met |
| T8 a plate across a round tube against the closed form | 1e-3 | met |
| T9 every refusal and warning, just inside and just outside its limit | exact | all |
| T10 saved files, both sides of a plate; the older acoustic examples | exact; identical bytes | all |

Ten errors put into the code each fail a check.

For 3D, fixed before its code was written:

| Check | Threshold | Measured |
|---|---|---|
| D1 `run` against a direct engine call, in the gas and on foam: pressure, impedance, loss | identical bytes | identical |
| D2 absorption of the example against the closed form, 3 mm elements; the error at 6 mm over that at 3 mm | 1e-2; at least 3 | 2.5e-4; 3.5 |
| D3 the impedance of the same plate in a planar document, foam on either side, `porous_contact` true and false | 1e-12 | met |
| D9 other units, spacing for open share | 1e-10 | met |
| D10 every refusal and warning, just inside and just outside its limit; the bound counts the doubled nodes | exact | all |
| D11 saved files, both sides of a plate; the older 3D acoustic examples | exact; identical bytes | all |
| D12 a plate that ends in the gas warns, one from wall to wall or against another plate does not | exact | yes |

Twelve errors put into the 3D code each fail a check. The meshloom route was not run with a plate.

## Limits

Flat jump across the plate, round holes, rigid plate, gas at rest, no flow along the plate, no level-dependent resistance. In Studio, plates are added and edited on the 2D boundary-layer page ([workspace](workspace.md#acoustics-with-boundary-layer-losses-on-the-2d-page)); there is no page for plates in 3D. A cloth or a film is a [screen](acoustic_screens.md). No measurement was compared. macOS and Windows are not verified.

## Sources

M. A. Temiz, J. Tournadre, I. Lopez Arteaga, A. Hirschberg, *J. Sound Vib.* **366**, 418 (2016), eqs. 2, 12, 13 and 15a, read in the authors' version (KU Leuven repository).
