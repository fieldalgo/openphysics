# A finite absorber sample on a 3D mesh

[한국어](../../locales/ko/pages/packages/galerkin/acoustic_sample3d.md)

`galerkin.acoustics3d.solve_acoustic_sample_3d` gives what a sample of finite size absorbs when plane waves arrive from given directions. The sample is set flush into a hard floor **or lies on it with open edges**, and may have any shape, several
materials, cloths and [plates](perforated_plates.md). Averaged over all directions this is the absorption in an ideally diffuse field, which the edges often take **above 1**.

For a flat rectangular flush sample, [`layered_acoustics`](layered_acoustics.md#a-finite-sample) gives the same in seconds without a mesh.

## Example

A foam of 0.4 × 0.4 m and 50 mm, lying on the floor, at 250 Hz. The test suite runs this code.

```python
import numpy as np
from galerkin.acoustics3d import PMLBox, hemisphere_directions, solve_acoustic_sample_3d
from galerkin.mesh3d import Mesh3D, box_mesh, face_owners
from galerkin.porous_acoustics import JohnsonChampouxAllard
from galerkin.quadratic_mesh3d import QuadraticMesh3D

foam = JohnsonChampouxAllard(porosity=0.9996, airflow_resistivity=18709.0, tortuosity=1.001,
                             viscous_characteristic_length=70.93e-6, thermal_characteristic_length=159.07e-6, dynamic_viscosity=1.814e-5,
                             thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)

# gas over a floor of 1.6 x 1.6 m, small elements in the foam; the outer 0.4 m are the absorbing layer
half = np.array([0, 0.034, 0.067, 0.1, 0.134, 0.167, 0.2, 0.3, 0.4, 0.6, 0.8])
line, up = np.concatenate([-half[:0:-1], half]), np.array([0, 0.025, 0.05, 0.1, 0.2, 0.4, 0.6])
box = box_mesh(1, 1, 1, 20, 20, 6)
i, j, k = np.rint(box.nodes * [20, 20, 6]).astype(int).T
nodes, tets = np.column_stack([line[i], line[j], up[k]]), box.tets
x, y, z = np.abs(nodes[tets].mean(axis=1)).T
sample = (x < 0.2) & (y < 0.2) & (z < 0.05)
around = (x < 0.3) & (y < 0.3) & (z < 0.1)                       # the sample with some gas about it
faces, count = box.faces()
inner = faces[count == 2]
one, two = (face_owners(tets, len(nodes), inner)[0] // 4).T
mesh = QuadraticMesh3D(Mesh3D(nodes, tets.copy(), regions=sample.astype(int), region_names=["air", "foam"],
                              interior_faces={"around": inner[around[one] != around[two]]}))
sides = ("x0", "x1", "y0", "y1", "z1")
pml = PMLBox(lower_corner_position=(-0.4, -0.4, 0.0), upper_corner_position=(0.4, 0.4, 0.2),
             pml_thickness=dict.fromkeys(sides, 0.4), pml_absorption_rate=dict.fromkeys(sides, 2e4))

directions, weights = hemisphere_directions(floor_normal=(0, 0, 1), polar_count=6, azimuth_count=4, quarter=True)
result = solve_acoustic_sample_3d(mesh, frequency=250.0, mass_density=1.2043, speed_of_sound=343.2, direction=directions,
                                  enclosing_surface="around", pml=pml, porous_regions={"foam": foam})
print(f"absorption coefficient in a diffuse field: {weights @ result.equivalent_absorption_area / 0.4 ** 2:.2f}")
```

## The call

`solve_acoustic_sample_3d(mesh, *, frequency, mass_density, speed_of_sound, direction, enclosing_surface, pml, porous_regions=None, interior_impedances=None)`

| Argument | Meaning |
|---|---|
| `mesh` | `QuadraticMesh3D`, or `Mesh3D` with linear elements, which need to be much finer |
| `mass_density`, `speed_of_sound` | of the one gas |
| `direction` | (3,) or (D, 3), the directions in which the waves travel, towards the floor. One factorization serves all of them |
| `enclosing_surface` | a name of `interior_faces`: a surface that holds the whole sample and reaches the floor all along its rim. Outside it is only gas. For a flush sample it may be the opening itself |
| `pml` | the [absorbing layer](acoustics3d.md#api) on every side where the gas goes on |
| `porous_regions`, `interior_impedances` | as in [`solve_acoustic_pressure_3d`](acoustics3d.md), inside the surface; a layer may not touch the surface. A [moving frame](moving_frame.md) is refused |

The floor is found from the mesh: it is the hard plane that the waves meet. Other hard faces in the gas outside are taken only where every direction lies in them, as in a plane of symmetry or the side of a slab.

| Field of the result, per direction | Meaning |
|---|---|
| `equivalent_absorption_area` (m²) | absorbed power over the wave's intensity. Over S cos θ it is the coefficient at that angle |
| `equivalent_scattering_area` (m²) | what the sample sends off beside the floor's own reflection |
| `acoustic_pressure` (Pa) | the total for a wave of 1 Pa at every node, nan in the absorbing layer |

`hemisphere_directions(*, floor_normal, polar_count, azimuth_count, quarter=False)` gives directions and weights whose weighted sum of `equivalent_absorption_area`, over the sample's area, is the random-incidence coefficient. `quarter=True` takes a
quarter of them, for a sample with two planes of symmetry along the axes. For the square of 0.6 m, 6 and 4 per quarter are within 2·10⁻⁴ of 16 and 10, up to 1000 Hz. **Nothing warns when there are too few**: larger samples and higher frequencies need more, so double them and compare.

## Flush or on the floor

Reported: 50 mm of foam, 0.6 × 0.6 m, diffuse field. The values on the floor have no reference of their own; the solver on a floor is judged with a half sphere (B14 below).

| f (Hz) | flush in the floor | lying on it |
|---|---|---|
| 250 | 1.03 | 0.92 |
| 500 | 2.07 | 2.10 |
| 1000 | 1.68 | 2.13 |

At 1000 Hz the four open edges add a quarter. Between the two finest meshes the values on the floor moved by at most 1.5 % (250 Hz). **None of this predicts a measured value**: rooms are not ideally diffuse, and laboratories differ from each other.

## Mesh and cost

- Cubes up to a sixth of the wavelength in the gas, cut into tetrahedra, and 1/|k| of the absorber (`PorousMaterialWarning` says so). About 0.15 wavelengths of gas around the surface and 0.35 of absorbing layer, at least 0.1 and 0.15 m, were enough: more changed the strip's values by less than 10⁻⁴.
- A square of 0.6 m at 500 Hz has 39,000 unknowns with 60 mm elements and takes seconds. The air above 3.0 × 3.6 m at 500 Hz has 190,000 unknowns: 3 GB and half a minute for the factorization.
- A solution whose backward error is above 10⁻¹⁰ is refused.

## Warnings

`AcousticSampleWarning` says what makes the areas unreliable. The result is returned unchanged. The limits come from runs against the exact field of a half sphere on the floor.

| Sign | Ten-node | Linear elements |
|---|---|---|
| longest edge in the gas and the absorbing layer, over the wavelength | 0.3 | 0.1 |
| longest edge of the gas elements at the sample, over its largest extent; across its long axis, over its width | 0.7 | 0.7 |
| gas between the sample and the absorbing layer, over the wavelength | 0.1 | 0.1 |
| cells across the absorbing layer | 2 | 3 |
| reflection of the layer, exp(−2 rate thickness / 3c) | 10⁻³ | 10⁻³ |
| 2 rate thickness / 3c per cell across the layer | 12.5 | 4.5 |
| thickness of the layer over the wavelength (thinner was never tried) | 0.02 | 0.02 |
| absorption or scattering area below zero | any | any |

An edge is that of a tetrahedron: a cube cut into tetrahedra has a diagonal 1.7 times its side, so 0.3 needs cubes of at most 0.17 wavelengths. The width is the second largest extent of each connected piece of the sample. For a frame, a ring or an L it is the width of the bar, taken as twice the footprint's area over its perimeter. **A narrow tongue on a broad sample is not seen**: refine there yourself.

The sample is here its absorbers, its cloths and plates, and hard faces that are no part of the floor. What the signs guard against, on half spheres of absorber:

- **Gas elements too long for the wavelength**, 1000 Hz, radius 0.05 m. Elements of half a wavelength: absorption off by up to 17 %, scattering 56 times too large at 0° and 18 times at 80°. A quarter: 3 % and 17 %. A sixth: 1.4 % and 2 %.
- **Gas elements too long for a small sample**, 60 Hz, radius 0.05 m. Elements of 0.15 m, only 1/38 of the wavelength: absorption off by up to 13 %; of 0.067 m, 3.6 %; of 0.04 m, 1.2 %.
- **The same for a long, thin one**, a strip of 2 m × 60 mm × 50 mm, 60 Hz, waves across it. Elements of 0.45 m beside it: absorption 42 to 49 % too small; of 50 mm, 4 to 5 %. A frame of 1 × 1 m made of a bar 60 mm wide, elements of 0.22 m: 17 to 21 % at an angle.
- **An unfit layer**, 250 Hz, radius 0.2 m. One cell of 0.05 m: a scattering area below zero; a rate of 200 1/s in 0.5 m: scattering off by 51 to 71 %.
- **A layer in the near field of a small sample**, 60 Hz, radius 0.05 m, with fine elements at the sample. Behind 0.05 wavelengths of gas the scattering area is off by 22 to 119 %, behind 0.1 by at most 10 %. The absorption stays right.

No warning is no proof: halve the elements and compare. Too few directions, and an error of the sample's own data, give none.

## Equations

Time dependence exp(−iωt). Inside the surface the unknown is the pressure p. Outside it is the scattered field p_s, with p = p_s + p_b, where p_b is the wave and its mirror image in the floor. On the surface p and its flux (1/ρ)∂p/∂n are continuous. So with the matrices A = K − ω²M of the two sides,

(A_in + A_out) p_s = ∫ (1/ρ) ∂p_b/∂n q dS − A_in p_b,

where p_b is taken at the nodes of the surface and n points out of it. The absorbed power is −Im(p* · A_in p)/(2ω) plus the loss in the cloths and plates.

## Validation

The criteria were fixed before the runs they judge; those of B11 to B18 after reviews and before their results, except the first row of B14, whose size of error was known.

| Check | Threshold | Measured |
|---|---|---|
| B1 a strip of foam 0.3 m wide, 250, 500, 1000 Hz at 0, 45, 75°, against the modes of a separate code, which an integral equation without modes confirms | 1e-2 | 8e-4 |
| B2 a square of 0.6 m, 250 and 500 Hz, 0° and 60° at three azimuths; diffuse field | 1e-2; 2e-2 | 3.4e-3; 1.5e-3 |
| B4 power against the material's own loss | 1e-8 | met |
| B4 power through the far side, scattered field: 20 mm elements | 1e-3 | **1.5e-3, not met** |
| B4 the same with 10 mm elements, chosen after that result | 1e-3 | 4.3e-4 |
| B5 order on the strip, 50 to 25 mm | 1.8 | 1.93 |
| B5 the same, 25 to 12.5 mm | 1.8 | **1.48, not met** |
| B6 absorbing layer twice as thick; more air before it | 3e-3 | 4e-5; 2e-5 |
| B7 foam on the floor against half the element size | 1e-2 | 2.6e-3 |
| B9 surface at the opening or 50 mm above it | 1e-3 | 7e-7 |
| B10 the model moved and turned | 1e-9 | met |
| B11 two pockets, foam and an empty groove, from either side: a separate modal code for both | 1e-2 | 8e-3 |
| B12 the held-out sample: 0.90 × 0.45 m, cloth, wool, gap, 630 Hz, 50° | 1e-2 | 2.0e-3 |
| B13 twice as many directions | 3e-3 | 2e-4 |
| B14 a half sphere of foam **on the floor** against its exact series, radius 0.2 m, 500 Hz, 0, 45, 80°: absorption; scattering | 1.5e-2 | 1.4e-3; 1.1e-2 |
| B14 held out: radius 0.15 m, 700 Hz, 20 and 65°, on a mesh chosen by the warnings alone | 1.5e-2 | 1.0e-3; 2.5e-3 |
| B15 the meshes known to give wrong numbers warn, those of this table and of the example do not | all | met |
| B16 held out, a small sample: radius 0.04 m (0.012 wavelengths), 100 Hz, 20 and 65° | 3e-2; 1e-1 | 8e-3; 3.2e-2 |
| B17 held out, a strip of 1.2 m × 80 × 40 mm on the floor, 100 Hz, 20 and 65° across, 65° along it: against half the element size. Run once, not in the test suite | 3e-2; 1e-1 | 2.3e-2; 1.8e-2 |
| B18 held out, an L of 0.8 and 0.5 m, 70 mm wide and 45 mm high, 80 Hz, 45° along its diagonal: the same comparison, run once | 3e-2; 1e-1 | 2.0e-2; 1.5e-2 |

- **Registered, not met: the order B5 on the finest pair, 1.48 against 1.8.** The corner at the rim, where hard floor meets absorber, limits the order. The error there is 4·10⁻⁴.
- Registered, not met: B4 through the far side with 20 mm elements, 1.5·10⁻³ against 10⁻³. The error is that of the flux as the test takes it, from the gradient in the last elements, and falls with the square of their size.
- Registered, not met: for foam beside wool the absorption from opposite sides was to differ by more than 5 %; it differs by 0.9 %. The two pockets of B11 replaced that sample; there the two sides differ by a factor of 2.
- B14 rests on the code reviewer's reference: a half sphere on a hard floor is, with its image, a fluid sphere under the wave and its image, which has an exact series. The reviewer also found the wrong numbers without a warning that B15, B17 and B18 are about.
- Without an absorber the absorbed power is zero to rounding, which holds for any wave and is no evidence.
- Fifty-three errors put into the code each fail a check.
- No measurement was compared.
