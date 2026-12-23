# Porous sound absorbers

[한국어](../../locales/ko/pages/packages/galerkin/porous_acoustics.md)

`galerkin.porous_acoustics` describes foams and fibrous materials as equivalent fluids: a complex density and bulk modulus at each
frequency. A mesh region carries one through `porous_regions` of two pressure solvers:

- [`galerkin.acoustics3d.solve_acoustic_pressure_3d`](acoustics3d.md), in 3D;
- [`galerkin.thermoviscous_acoustics.solve_boundary_layer_acoustics`](thermoviscous_acoustics.md), planar or axisymmetric.

JSON documents use them through [`porous_regions`](../simcase/acoustics_porous_regions.md).

## Example

Foam 24 mm thick behind 26 mm of air, on a rigid wall. The test suite runs this code.

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics

gas = dict(dynamic_viscosity=1.814e-5, thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
air = dict(mass_density=1.2043, speed_of_sound=343.2)
foam = JohnsonChampouxAllard(porosity=0.9996, airflow_resistivity=18709.0, tortuosity=1.001,
                             viscous_characteristic_length=70.93e-6, thermal_characteristic_length=159.07e-6, **gas)

mesh = rectangle_mesh(50e-3, 6e-3, 25, 2)
mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
            regions=(mesh.nodes[mesh.triangles].mean(axis=1)[:, 0] > 26e-3).astype(int), region_names=["air", "foam"])
result = solve_boundary_layer_acoustics(mesh, frequency=1000.0, **air, **gas, outward_normal_velocity={"left": -1e-3},
                                        slip_walls=("bottom", "top", "right"), porous_regions={"foam": foam})
zc = air["mass_density"] * air["speed_of_sound"]
z = result.acoustic_pressure[:len(mesh.nodes)][mesh.nodes[:, 0] == 0].mean() / 1e-3
print(f"absorbed share of the sound: {1 - abs((z - zc) / (z + zc)) ** 2:.4f}")                          # 0.4651

z = DelanyBazleyMiki(airflow_resistivity=18709.0).surface_impedance(frequency=1000.0, thickness=24e-3, **air)
print(f"the same foam from its flow resistivity alone: {1 - abs((z - zc) / (z + zc)) ** 2:.4f}")         # 0.4410
```

## Materials

| Material | Parameters | For |
|---|---|---|
| `DelanyBazleyMiki` | `airflow_resistivity` σ (Pa s/m²) | a first estimate of a fibrous material |
| `JohnsonChampouxAllard` | `porosity` φ, σ, `tortuosity` α∞, `viscous_characteristic_length` Λ, `thermal_characteristic_length` Λ′ (m), and the gas's `dynamic_viscosity`, `thermal_conductivity`, `specific_heat_capacity`, `ambient_temperature` | foams and fibres with measured parameters |
| … with `static_thermal_permeability` k₀′ (m²) | the form of Lafarge; without it k₀′ = φΛ′²/8 | |
| … with `frame_mass_density` ρ₁ (kg/m³) | a limp frame, which moves with the air and has no stiffness | light, soft wools and foams |

- `effective_fluid(*, frequency, mass_density, speed_of_sound)` returns (ρ, K), with the air's density and speed of sound.
- `surface_impedance(*, …, thickness)` is the impedance at normal incidence of a layer on a rigid wall, i√(ρK) cot(kd).
- `porous_regions={region name: material}` puts the material in a mesh region. The air's `mass_density` and `speed_of_sound` are the solver's own.
- `porous_dissipation` (W) of the 3D and axisymmetric results, `porous_dissipation_per_depth` (W/m) of the planar one, is the time-averaged power lost in all porous
  regions.

## Equations

Time dependence exp(−iωt); ρ and K are per unit of the material's total area and volume, so that p and the normal velocity are continuous at its surface without a factor φ.

- Miki 1990, x = f/σ: Z = ρ₀c₀[1 + (0.070 + 0.107i) x^−0.632], k = (ω/c₀)[1 + (0.109 + 0.160i) x^−0.618], ρ = Zk/ω, K = Zω/k.
- Johnson 1987: ρ = (ρ₀α∞/φ)[1 + iσφ/(ωρ₀α∞) · √(1 − 4iα∞²ηρ₀ω/(σΛφ)²)].
- Champoux and Allard 1991, Lafarge 1997: K = (ρ₀c₀²/φ)/[γ − (γ − 1)/α′], α′ = 1 + iφη/(ωPrρ₀k₀′) · √(1 − 4ik₀′²Prρ₀ω/(ηφ²Λ′²)), with γ = 1 + c₀²/(c_p T₀).
- Limp frame: ρ_limp = (ρ_t ρ − ρ₀²)/(ρ_t + ρ − 2ρ₀), ρ_t = ρ₁ + φρ₀.

The solvers use 1/ρ and 1/K of each element. In the 2D solver a wall beside a porous region is a plain rigid wall: the losses at the pore walls are in the material, and the wall's
own boundary layer is left out. The power lost is ½ω Im(1/K)∫|p|² − Im(1/ρ)/(2ω)∫|∇p|².

## When the frame matters

Largest error of the absorption coefficient between 50 and 4000 Hz, layers of 20 and 50 mm on a hard wall, against Biot's equations for a layer (closed form, two formulations that agree within 1e-13). The materials are B, a dense fibrous one (58 kg/m³, 17 kPa),
and C, a stiff foam (46 kg/m³, 214 kPa), measured by Doutres and others (2008):

| | limp frame | rigid frame |
|---|---|---|
| B, bare | 0.01, 0.03 | 0.01, 0.04 |
| **C, bare** | **0.32, 0.49** | 0.30, 0.30 |
| B, an airtight film of 0.5 kg/m² bonded to its face | 0.66, 0.45 | 0.66, 0.46 |
| C, the same film | 0.93, 0.88 | 0.93, 0.66 |
| B on a wall that vibrates: radiated sound | 1.2, 1.2 dB | 1.3, 2.0 dB |
| C on that wall | 10, 14 dB | 11, 18 dB |

- Both formulations rest on Biot's theory and on the pore formulas above; no measurement of such a layer was compared. Materials: O. Doutres, N. Dauchez, J.-M. Génevaux, O. Dazel, *Acta Polytechnica* **48** (3), 2008, [arXiv:0810.3126](https://arxiv.org/abs/0810.3126), table 1.
- `PorousMaterialWarning` comes when `outward_normal_velocity` drives a face of a porous region, and when an interior impedance on one is a mass (−Im Z above 10 Re Z): a vibrating wall and a bonded film. [Absorbers whose frame moves](moving_frame.md) covers both, and the bare stiff foam, in planar and round meshes and on tetrahedra.
- **A bare stiff foam at rest gives no warning**, since its stiffness is not known here. `frame_resonance_frequency(*, thickness, frame_mass_density, frame_youngs_modulus, poisson_ratio)` tells where to be careful: 989 Hz for 20 mm of C, 214 Hz for B; in full they
  ring at 1033 and 222 Hz on a vibrating wall. Stiffness and loss of foams are uncertain: E 20 to 25 % off moves the absorption of C at its resonance by 0.06, and a value measured at 5 Hz is not the one at 1000 Hz.

## What the models leave out

- **A model is not the material.** The Johnson–Champoux–Allard–Lafarge form is exact for slow and for fast oscillation and interpolates between. For a single round pore the engine compares it with the exact
  solution: the attenuation is **up to 11.5 % off**, worst where the pore is 6.5 viscous layers in radius, the wavenumber up to 3 %, the bulk modulus 1.3 % and the density 5 %. That is the model's error, and no mesh reduces it.
- **Delany–Bazley–Miki** is a fit. Its density has a negative real part, which no material has, below f/σ = 0.0065 m³/kg (refused); it warns below 0.01 and above 1.
- **The frame does not ring.** A rigid frame stands still and a limp one has no stiffness; a real one can resonate, and carries what is bonded to it ([how much that matters](#when-the-frame-matters)). [`MovingFrame`](moving_frame.md) solves that with Biot's equations, in planar and round meshes and on tetrahedra.
  ρ₁ is the bulk density of the dry frame, not that of the solid it is made of.
- Isotropic, linear, at rest. Perforated facings are in [perforated plates](perforated_plates.md); `pml`, `solver="gmres"` and a region that is also in `narrow_regions` are refused in 3D.

`PorousMaterialWarning` also says when Λ > Λ′, which no pore geometry gives but published fits have; when 8ηα∞/(σφΛ²) is outside 0.03 to 30, which is 1 for round pores and 0.05 to 2.8 in the 25 published parameter sets
checked, so that a wrong unit shows; likewise when the Prandtl number of the gas is outside 0.1 to 3, or the thermal permeability is outside 0.05 to 10⁴ times the viscous one η/σ; when the frame is lighter than the gas; when a 2D material was made with another gas than the solve's; and when a region's longest edge times |k| **of the material** is above 1 (quadratic elements) or 0.3
(linear ones), with the size to use. Sound is slower in the material than in air, so a mesh made for air can be too coarse in it.

## Validation

The criteria were fixed before the code was written. The references are the papers' formulas written separately with 40 digits, transfer matrices, Biot's equations and the
[thermoviscous solver](thermoviscous_acoustics.md). Foam is the material of the example, dense has φ = 0.95, σ = 10⁵, α∞ = 1.5, Λ = 40 µm, Λ′ = 80 µm.

| Check | Threshold | Measured |
|---|---|---|
| P1 both materials against the papers' formulas | 1e-12 | met |
| P2 limits at low and high frequency | 1e-3 | met |
| P3 a round pore of 0.2 mm radius, 100 Hz to 10 kHz: ρ, K (the model's error) | 6e-2, 2e-2 | 5.0e-2, 1.2e-2 |
| P4 limp density against the momentum equations; heavy and locked frames | 1e-12; 1e-3 | met |
| P4 a layer with a soft elastic frame (Biot) approaches the limp one: E = 100, 1, 0.01 Pa | 1e-3 at the last | 4.7e-4, 4.8e-6, 4.8e-8 |
| P5 no gain in 1,000 random materials | all | all |
| P6 surface impedance in 3D, ten-node elements: foam 24 mm at 1 kHz, dense 30 mm at 500 Hz | 1e-3 | 2.8e-6, 1.5e-5 |
| P6 order of four-node elements | ≥ 1.8 | 1.99 |
| P7 the same layers, planar and axisymmetric | 1e-3 | 2.4e-5 |
| P8 foam, air, dense on a wall; limp foam; 800 Hz, 2D and 3D, against transfer matrices | 1e-3 | 3.5e-6 |
| P9 a foam block in the corner of a duct, 2 kHz: 2D against 3D; against half the element size (L2) | 1e-3 | 1.5e-4; 2.7e-4 |
| P10 power balance; power lost in the foam over the incident power against 1 − \|R\|² | 1e-10; 1e-3 | met; 5e-7 |
| P12 without `porous_regions` nothing changes | identical bytes | identical |
| P13 refusals and warnings | exact | all |
| P14 a tube and a slit solved in full, a/δ_v = 0.3, 3, 30: K and Z | 5e-3, 5e-2, 5e-3 | 1.1e-3, 3.0e-2, 1.4e-3 |
| P14 the same: attenuation (tube; slit) | 5e-3, 6e-2, 6e-2; 5e-3, 6e-2, 4e-2 | 8.2e-4, 3.3e-2, 4.6e-2; 9.0e-4, 5.3e-2, 3.2e-2 |
| P15 a material that is air: ρ, K; the solve | 1e-10; 1e-9 | met |

Ten errors put into the code (among them the conjugate time convention, a missing porosity, swapped lengths, an unweighted stiffness, an ignored frame) each fail a check.

**Against measurements, report only.** `studies/porous_foam_spectra.py` compares the absorption of two foams, 30 to 60 mm thick, with the impedance-tube spectra of the FOAM 02 data set, 200 to 1600 Hz. The rms difference is
0.007 to 0.040, against a scatter between specimens of 0.015 to 0.042. The model's parameters were identified **from these same spectra**, so this shows that the same model is implemented and predicts nothing.
The data are not in this repository; the script reads a downloaded copy.
Source: A. Caiazzo and others, *FOAM 02*, Acta Acustica 9 (50), 2025, [doi:10.1051/aacus/2025033](https://doi.org/10.1051/aacus/2025033), data at [Zenodo](https://zenodo.org/records/18242697) (its metadata says CC BY 4.0, its text Apache License 2.0).
