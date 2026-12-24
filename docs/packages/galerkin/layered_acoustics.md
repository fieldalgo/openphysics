# Layered absorbers and walls: angles, diffuse fields, finite samples

[한국어](../../locales/ko/pages/packages/galerkin/layered_acoustics.md)

`galerkin.layered_acoustics` computes flat stacks of porous layers, gas gaps, cloths and plates without a mesh:

- absorption on a hard wall and transmission loss at any angle, and averaged over a diffuse field;
- absorption of a sample of finite size, whose edges make it absorb more than its area, often **above 1**.

Use it to size a treatment, and to see why the value from an impedance tube and the one from a reverberation room differ. For shapes that are not flat, or a frame that moves, use the
[pressure solvers](porous_acoustics.md).

## Example

A 50 mm foam at 500 Hz, and a double wall with and without wool. The test suite runs this code.

```python
import numpy as np
from galerkin.layered_acoustics import AcousticLayer, AcousticSheet, AcousticStack
from galerkin.porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard

air = dict(mass_density=1.2043, speed_of_sound=343.2)
foam = JohnsonChampouxAllard(porosity=0.9996, airflow_resistivity=18709.0, tortuosity=1.001,
                             viscous_characteristic_length=70.93e-6, thermal_characteristic_length=159.07e-6, dynamic_viscosity=1.814e-5,
                             thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
absorber = AcousticStack(layers=[AcousticLayer(thickness=0.05, material=foam)], **air)
print(f"along the normal:         {absorber.sound_absorption_coefficient(frequency=500.0, incidence_angle=0.0):.2f}")        # 0.63
print(f"diffuse, endless:         {absorber.diffuse_absorption_coefficient(frequency=500.0, incidence_angle_limit=np.pi / 2):.2f}")  # 0.69
sample = absorber.diffuse_finite_sample_absorption(frequency=500.0, width=1.0, length=1.2)
print(f"diffuse, 1.0 by 1.2 m:    {sample.sound_absorption_coefficient:.2f}")                                                # 1.65

board, wool = AcousticSheet(surface_mass_density=10.0), DelanyBazleyMiki(airflow_resistivity=10000.0)
for name, filling in (("empty", None), ("filled", wool)):
    wall = AcousticStack(layers=[board, AcousticLayer(thickness=0.1, material=filling), board], **air)
    print(f"{name}: {wall.diffuse_transmission_loss(frequency=200.0, incidence_angle_limit=np.radians(78)):.0f} dB")            # 13, 40
```

## The stack

`AcousticStack(*, layers, mass_density, speed_of_sound)` takes the gas and the layers from the side of the sound inwards:

| Layer | Meaning |
|---|---|
| `AcousticLayer(*, thickness, material=None)` | gas, or a `DelanyBazleyMiki` or `JohnsonChampouxAllard` of [porous absorbers](porous_acoustics.md) |
| `AcousticSheet(*, specific_acoustic_impedance=None, surface_mass_density=None, …)` | a cloth by its flow resistance (Pa s/m), a film or a limp plate by its mass (kg/m²), or a cloth with both |
| … with `coincidence_frequency` (Hz) and `mechanical_loss_factor` | a plate that bends: its mass is multiplied by 1 − (f/f_c)² sin⁴θ (1 − iη) |
| [`PerforatedPlate`](perforated_plates.md) | round holes; on a porous layer it needs its `porous_contact` |

| Method | Result |
|---|---|
| `surface_impedance(*, frequency, incidence_angle)` | p/v_n at the front on a hard wall (Pa s/m) |
| `sound_absorption_coefficient(*, frequency, incidence_angle)` | absorbed share of a plane wave |
| `diffuse_absorption_coefficient(*, frequency, incidence_angle_limit)` | the same in a diffuse field |
| `transmission_loss(*, frequency, incidence_angle)`, `diffuse_transmission_loss(*, frequency, incidence_angle_limit)` | through the endless stack into the same gas (dB) |
| `finite_sample_absorption(*, frequency, width, length=None, incidence_angle, azimuth_angle=None)` | a sample, or a strip without `length` |
| `diffuse_finite_sample_absorption(*, frequency, width, length)` | a sample in a diffuse field |

Angles are in radians from the normal. `incidence_angle_limit` has no default: π/2 is every direction, and tables often stop at 78°, which changes an empty double wall by many decibels. For absorption the last layer is an `AcousticLayer`, with the hard wall behind it.

## A finite sample

The sample lies flush in a hard wall and has a rigid rim. Foam of 50 mm in a diffuse field:

| Sample | f (Hz) | endless | modal value | Thomasson's estimate |
|---|---|---|---|---|
| 0.6 × 0.6 m | 250 | 0.39 | 1.03 | 1.02 |
| | 500 | 0.69 | 2.08 | 1.88 |
| | 1000 | 0.88 | 1.68 | 1.51 |
| 1.0 × 1.2 m | 250 | 0.39 | 0.98 | 0.94 |
| | 500 | 0.69 | 1.65 | 1.45 |
| | 1000 | 0.88 | 1.34 | 1.22 |
| 3.0 × 3.6 m | 250 | 0.39 | 0.83 | 0.75 |
| | 500 | 0.69 | 1.08 | 0.95 |

- `sound_absorption_coefficient` is the **modal value**: the field in the sample is a sum of the modes of a duct with rigid sides, which the radiation of the opening couples. The only choice is their number. `relative_error_estimate` is what the
  value moved by when modes and angles were raised by half, and `SampleResolutionWarning` comes above 3·10⁻³.
- `thomasson_sound_absorption_coefficient` is the **known estimate** named after Thomasson, 8 ∫ Re z / |z + z_r|² sin θ dθ, in the form later papers quote; his own papers of 1980 and 1982 were not read here. It takes the trace of the wave as the velocity on the sample. Here it is up to 12 % lower.
- Both are the absorbed power over the power that the incident wave brings to the sample's area.
- **It is not a prediction of a reverberation-room measurement.** It holds for an ideally diffuse field and a flush sample. Rooms are not ideally diffuse, laboratories differ from each other, and samples usually lie on the floor, which [a 3D mesh](acoustic_sample3d.md) can take.
- A sample of 3.0 × 3.6 m takes about 7 s at 500 Hz and a minute at 1000 Hz. Above 6,400 modes it is refused.

## The same wall on a mesh

The [pressure solvers](thermoviscous_acoustics.md) take a wave at an angle without anything new. Between hard side walls H apart, cos(πy/H) is a pair of plane waves at sin θ = π/(kH) in every layer, and an end of impedance ρc/cos θ lets it out.
`examples/galerkin/double_wall_sound.py` drives the two halves of such a duct with +1 and −1 and agrees with the closed form: two boards of 10 kg/m², 100 mm apart, at 45°

| | 100 Hz | 200 Hz | 500 Hz |
|---|---|---|---|
| empty | 10.5 dB | 31.7 dB | 58.4 dB |
| wool of 10 kPa s/m² | 19.8 dB | 42.3 dB | 65.3 dB |

This holds for flat layers. Anything uneven in the wall couples the modes, and the end would send the others back.

## Equations

Time dependence exp(−iωt). In each layer the wavenumber along the normal is q = √(ω²ρ/K − k² sin²θ), and p and v_n go through it by cos qd, −i(ωρ/q) sin qd and −i(q/ωρ) sin qd. Across a sheet p falls by Z v_n.
With cosine modes φ_m of norm N_m on the sample, z_m the impedance of the stack at the wavenumber of mode m, and G = e^{ikR}/(2πR), on a strip (i/2)H₀⁽¹⁾(kR):

(z_m N_m δ_mn − iωρ₀ ∬ φ_m G φ_n) v_n = 2 ∫ φ_m p_in.

An empty cavity without losses passes sound in very narrow ranges of angle. The averages look for these peaks first and are refused if their error stays above 10⁻⁶.

## What the model leaves out

- **Transmission is that of an endless ideal wall.** Studs, edges, leaks and flanking paths keep real double walls far below these values at middle and high frequency.
- Plates are limp or bend by the one formula above; nothing is clamped, and the finite sample has no counterpart for transmission.
- Layers are isotropic and flat, and porous frames are rigid or limp: a [moving frame](moving_frame.md) is refused. There is no sound source nearby, no flow.

## Validation

The criteria were fixed before the code was written. The references are transfer matrices, a modal code and an integral equation, all written separately.

| Check | Threshold | Measured |
|---|---|---|
| A1 double wall, foam: angles from 0 to 89°, 100 to 2000 Hz | 1e-10 | met |
| A1 averages, absorption and transmission | 1e-3 | met |
| A1 strips of 0.3 m; the rectangles above; Thomasson's estimate | 1e-3 | 2e-04 |
| A2 normal incidence against the materials' and plates' own impedances | 1e-12 | met |
| A3 a sample 40 wavelengths wide; one of 0.05 wavelengths with its static radiation impedance | 1e-2 | met |
| A4 power in a lossless stack; mass law; mass–air–mass resonance | 1e-12; 1e-12; 1e-2 | met |
| A5 a bulk-reacting strip of 1 m by a second route **without modes** | 1e-3 | 7e-5 |
| C1 double wall in the planar solver, air and wool, 0, 45, 60, 78°, 100, 200, 500 Hz | 0.05 dB | 0.004 dB |
| C2 one case in 3D; C4 with a gap and a perforated leaf on the wool | 0.1 dB; 0.05 dB | 6e-4 dB; 5e-4 dB |
| C3 order of the planar solve; C5 its power | ≥ 3; 1e-10 | 3.96; 8e-14 |
| A6 half as many modes and angles again | 3e-3 | 1e-3 |
| A7 a held-out sample (cloth, wool, gap), fixed before the code and computed by the reference after it | 1e-3 | 1.2e-4 |
| A8 seven rectangles by a second route: the pressure at the midpoints of 24 × 24 cells, without modal radiation integrals | 2e-3 | 9.5e-4 |
| Half waves that fit a side exactly, over a gas gap, against frequencies just beside | 1e-5 | met |

- A8 was written by the independent reviewer of this module, from the equation above. Like the modal code it applies the layers through a cosine transform; the radiation, the cells and the layers are its own. Six of its cases were known when the threshold was set. The seventh, 0.45 × 0.35 m at 800 Hz, was fixed before anybody ran it: 7.6e-4.
- The review found that a sample which half waves fit exactly over a gas gap gave no number. That is repaired, and the last row tests it.
- Another route for the rectangle is a [solve on a 3D mesh](acoustic_sample3d.md): a square of 0.6 m within 3.4·10⁻³ at angles and 1.5·10⁻³ in a diffuse field, and the held-out sample within 2.0·10⁻³.
- Nineteen errors put into the code each fail a check. One of them, the search for sharp peaks, did so only after a check was added: between plates of 50 kg/m² at 2000 Hz a plain adaptive quadrature gives 92 dB for 57 dB.
- No measurement was compared.
