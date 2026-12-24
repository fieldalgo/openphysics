# Perforated and microperforated plates

[한국어](../../locales/ko/pages/packages/galerkin/perforated_plates.md)

`galerkin.perforated_plates.PerforatedPlate` turns a plate with small round holes into an impedance between the gas on its two sides. `interior_impedances` of
[`solve_boundary_layer_acoustics`](thermoviscous_acoustics.md) puts it on edges inside a planar or axisymmetric mesh, and that of [`solve_acoustic_pressure_3d`](acoustics3d.md) on faces inside a tetrahedral one; no hole is meshed.

## Example

A plate with 0.8 mm holes, 50 mm before a rigid wall. The test suite runs this code.

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.perforated_plates import (PerforatedPlate, computed_sharp_edge_end_mass_factor,
                                        computed_sharp_edge_end_resistance_factor)
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics

air = dict(frequency=800.0, mass_density=1.2043, speed_of_sound=343.2, dynamic_viscosity=1.814e-5,
           thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
plate = PerforatedPlate(hole_diameter=0.8e-3, plate_thickness=0.8e-3, open_area_ratio=0.02, dynamic_viscosity=1.814e-5,
                        end_resistance_factor=computed_sharp_edge_end_resistance_factor,
                        end_mass_factor=computed_sharp_edge_end_mass_factor)

mesh = rectangle_mesh(80e-3, 10e-3, 32, 4)
column = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 30e-3))                   # the plate: the mesh line x = 30 mm
column = column[np.argsort(mesh.nodes[column, 1])]
mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, {**mesh.boundary_edges, "plate": np.stack([column[:-1], column[1:]], 1)})
result = solve_boundary_layer_acoustics(mesh, **air, outward_normal_velocity={"left": -1e-3},
                                        slip_walls=("bottom", "top", "right"), interior_impedances={"plate": plate})
zc = air["mass_density"] * air["speed_of_sound"]
z = result.acoustic_pressure[:len(result.mesh.nodes)][result.mesh.nodes[:, 0] == 0].mean() / 1e-3
print(f"absorbed share of the sound: {1 - abs((z - zc) / (z + zc)) ** 2:.3f}")                          # 0.654
```

## The plate

exp(−iωt), Z = (p₁ − p₂)/v_n, with v_n from side 1 to side 2, averaged over the plate; swapping the sides changes nothing:

φZ = −iωρh/[1 − 2J₁(b)/(b J₀(b))] + β·½√(2ηωρ) − iωρ m d, b = x√i, **x = d√(ωρ/4η)**.

d is `hole_diameter`, h `plate_thickness`, φ `open_area_ratio`. The first term is the exact impedance of a length h of a long tube. β, `end_resistance_factor`, is the friction at both ends of a hole, and m, `end_mass_factor`, the gas that moves outside them.

- `end_resistance_factor` is **required and has no default**: a number ≥ 0, or a callable that takes x as the keyword `perforation_constant`.
- `end_mass_factor` is a number ≥ 0, a callable of the keywords `perforation_constant` and `open_area_ratio`, or `None`: the literature's 0.85ψ(√φ), with ψ Fok's series for the interaction of neighbouring holes. It is too small for narrow holes: Z is then 10 % off at x = 3 and 5 % at x = 10.
- `transfer_impedance(*, frequency, mass_density)` returns Z in Pa s/m.

## Friction at the hole ends

Published values, all in the β of this page:

| Source | β | Stated for | Read in |
|---|---|---|---|
| Ingard; Maa 1998 | 1 | | Ruiz 2012 |
| Maa 1997 | 4 | | Li and others 2016 |
| Guo, Allam, Åbom 2008 | 4 rounded, 8 sharp edges | fitted to measurements | Bolton and Kim 2010, whose α = 2, 4 multiply twice the surface resistance |
| Bolton, Kim 2010, correlation | 2(14.1 h/d + 117)/√f | computed; sharp edges, d 0.10 to 0.61 mm, h 0.10 to 0.91 mm, φ 0.5 to 4 % | the paper |

`studies/perforated_plate_ends.py` **computed** β with [`solve_thermoviscous_acoustics`](thermoviscous_acoustics.md) on one hole and its cell of gas:

| x | sharp edges | edges rounded by 0.1 d |
|---|---|---|
| 0.3 | 43.4 | 34.8 |
| 1 | 13.2 | 10.6 |
| 3 | 5.4 | 4.5 |
| 10 | 3.8 | 3.1 |
| 30 | 3.5 | 2.8 |

- **No constant is right.** By a rule fixed beforehand (within 10 % at every thickness and open share run) 4 holds for sharp edges at x = 10 only, 1 and 8 nowhere. In slow flow the friction tends to 6πη/d, which no constant β gives.
- Plate thickness, 0.5 to 2 diameters, changes β by 0.4 %; the open share, 1 to 4 %, by 2 %.
- It matters for wide holes: 3 mm holes in a 1 mm plate, 5 % open, 50 mm before a wall, absorb at most 0.11 with β = 1, 0.23 with 4, 0.37 with 8 and 0.21 with the computed value. For 0.3 mm holes all give about 1.

**How to choose:** pass the computed functions for sharp, clean edges; for rounded, burred or painted edges use a value measured on the plate or on one like it.

`computed_sharp_edge_end_resistance_factor(x)` = √(3.458² + (12.788/x)²) and `computed_sharp_edge_end_mass_factor(x, φ)` = 0.85ψ + 0.4708/[1 + (x/4.117)^1.502] fit the runs within 3 % and 2 %. They warn outside x = 0.3 to 30 and φ = 1 to 4 %; the runs had h/d = 0.5 to 2.
The form registered beforehand, β∞ + c/x, was off by up to 17 % against 5 % (not met). The root form was found afterwards and then checked on six new cases (x 0.6 to 60, h/d 0.5 to 3, φ 0.5 to 8 %), where it is within 1.9 %.

**An independent computation agrees.** Bolton and Kim's figure 4 shows their flow computation for d = h = 0.1016 mm, φ = 2 %, sharp edges. Read from a figure, their flow resistance rises from about 450 to about 500 Pa s/m between 100 and 8000 Hz; the same hole here gives 450 to 504. Their fitted
correlation lies below their own computed curve for this plate, and their reactance lies above the one here (both read from a figure); the gas in their inlet and outlet channels may be the reason. **No measurement was compared.**

## Interior impedances

`interior_impedances={tag: plate or Z}`, with `tag` one of `mesh.boundary_edges` whose edges lie **inside** the mesh. Z is any complex number with Re Z ≥ 0 and Z ≠ 0; a resistive screen is a real Z, a mass per area M is −iωM.

- The solver cuts the mesh along the tag, and the result's `mesh` is the cut one: its nodes on the plate are doubled (tripled where three plates meet), once at a rim inside the gas. That mesh has coincident nodes, so the solvers do not take it as an input.
- A tag of a single edge with both ends in the gas is refused: nothing would separate its two faces.
- `interior_impedance_dissipation` (W), or `_per_depth` (W/m) in the planar case, is {tag: time-averaged power lost}, part of the power balance.
- The faces of the plate carry no boundary-layer loss of their own; β holds it. A plate counts as a wall in the warning about close walls.

## An absorber beside the plate

The gas that moves outside a hole moves inside a foam or wool that touches the plate, and that adds much resistance. For each side where one of `porous_regions` touches it, `porous_contact=True` adds to Z

−iω(ρ_absorber − ρ)·0.425ψ(√φ) d/φ − ½β·½√(2ηωρ)/φ,

with ρ_absorber the absorber's complex effective density. On a foam of 18.7 kPa s/m² this about doubles the resistance of a plate with 0.5 mm holes and 4 % open area; with 3 mm holes and 8 % it is 9 to 22 times as large.

- `porous_contact` is `True`, `False` or `None`. A plate beside a porous region needs one of the first two, since a drawing does not show a gap of a millimetre: `False` stands for a gap of about a hole diameter or more that the mesh leaves out. On a [moving frame](moving_frame.md#a-cloth-or-a-plate-on-the-face) it goes with `frame_contact`.
- `True` is refused where no porous region lies beside the plate, and where the absorbers change along it: give each part a tag of its own.
- `interior_transfer_impedance` of the result is {tag: the Z that was used}, with this part. `transfer_impedance` of the plate is without it.
- The first part is for potential flow with a uniform velocity in the mouth of the hole: a loss-free hole meshed with the foam behind it gives 5 to 8 % less. The second takes off the friction of that end, since no free gas rubs on that face.
  **Against a meshed hole with wall losses** the added resistance is 10 % too small to 16 % too large (holes 0.5 to 4 mm, φ 2 to 20 %, foams of 10 and 40 kPa s/m², 500 and 2000 Hz). The friction was taken off after a review had measured it 9 to 40 % too large with it.
  Holes about as narrow as the absorber's pores, partial contact and glued films are not covered.

## In three dimensions

`interior_impedances` of [`solve_acoustic_pressure_3d`](acoustics3d.md) takes the same values on faces inside a tetrahedral mesh. A tag is a name of
[`Mesh3D(..., interior_faces={name: (F, 3)})`](mesh3d_format.md#named-faces-inside-the-mesh) or of `interface_names`. The test suite runs this code:

```python
import numpy as np
from galerkin.acoustics3d import solve_acoustic_pressure_3d
from galerkin.mesh3d import OUTWARD_FACES, Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

box = box_mesh(80e-3, 20e-3, 20e-3, 16, 4, 4)
faces, count = box.faces()
inside = faces[count == 2]                                                     # faces between two tetrahedra
screen = inside[np.isclose(box.nodes[inside][..., 0], 30e-3).all(axis=1)]      # those in the plane x = 30 mm
mesh = Mesh3D(box.nodes, box.tets, tagged_faces=box.tagged_faces, interior_faces={"screen": screen})
result = solve_acoustic_pressure_3d(QuadraticMesh3D(mesh), frequency=800.0, mass_density=1.2043, speed_of_sound=343.2,
                                    outward_normal_velocity={"x0": -1e-3}, interior_impedances={"screen": 400.0})
one, two = result.interior_impedance_faces["screen"]
jump = result.acoustic_pressure[one] - result.acoustic_pressure[two]
print(f"{abs(jump).mean():.3f} Pa, {result.interior_impedance_dissipation['screen'] / 400e-6 * 1e6:.1f} uW/m^2")
```

- **The nodes on a layer are doubled**, corners and edge midpoints each by their own surroundings: once at a rim inside the gas, twice inside the layer and where it meets a wall, three times where three layers meet along a line, eight times where three planes cross.
  `acoustic_pressure[:N]` belongs to the given nodes and holds one side's value on a layer; the copies follow. `node_origin` is the given node behind each value, `cells` the tetrahedra in the new numbering, and `interior_impedance_faces` {tag: (side 1, side 2)} the
  faces with their nodes in the same order on both sides. Without `interior_impedances` these three are `None`.
- **Which side is side 1?** Within one tag, faces joined through an edge that exactly two of them share take one common direction, that of the first of them in the tag's list, and side 1 is the tetrahedron it points out of.
  Pieces that do not touch, or that meet only along an edge of three or more faces, each follow their own first face. Faces from `mesh.faces()` have mixed windings; without this rule a mean over side 1 would be a mean over both sides. `Mesh3D.interior_faces` keeps the windings it was given.
  A surface with one side only, such as a Möbius strip, has no common direction: the solve warns, and the sides change along it. The solution does not depend on any of this. To see which side is which, after the code above:

```python
a, b, c = QuadraticMesh3D(mesh).nodes[result.node_origin[one[:, :3]]].transpose(1, 0, 2)
normal = np.cross(b - a, c - a)                                                # one row per face, from side 1 to side 2
```

- `interior_impedance_dissipation` {tag: W} and `interior_transfer_impedance` {tag: Z} are as in 2D. The 3D result has no input power.
- `mass_density` and `speed_of_sound` may differ from region to region; the holes of a `PerforatedPlate` take those beside the plate, which must be the same on both sides, else give Z as a number. The 3D solver has no viscosity of its own, so nothing warns of a plate made with another one.
- `porous_regions` may lie on one or both sides, with `porous_contact` as above. Beside one of `narrow_regions` only a number is taken; it was checked for a layer straight across the tube.
- With `pml` every layer must lie in the inner box. `solver="gmres"`, a tag on the boundary, a tag in another condition, and gas that meets at a layer only in a point or an edge are refused.
- **On linear elements a triangle with all three corners on a rim carries no jump**: the layer is open there. That is one triangle in the corner of a patch, or none. A solve warns above 5 % of a tag's area, and refuses a piece where nothing is parted. Ten-node elements jump through the edge midpoint there.
- **A layer that ends in the gas needs small cells at its rim.** The jump dies out there like the square root of the distance, so on ten-node elements too the error falls only in proportion to the cell at the rim. For a 60 × 50 mm screen in a duct of 100 × 80 mm at 1 kHz:

| Cell at the rim | Pressure at the drive | Mean on side 1 | Mean on side 2 | Share of the power lost in the layer |
|---|---|---|---|---|
| 4 mm | 0.33 % off | 0.41 % | 0.58 % | 2.2 % |
| 2 mm | 0.17 % | 0.21 % | 0.29 % | 1.1 % |
| 1 mm | 0.08 % | 0.10 % | 0.15 % | 0.56 % |

  The lost share is the slowest: 1 % needs cells of about 1/30 of the plate's size at the rim. The rows with 4 and 2 mm miss the 1 % asked of it in check G5 below, which has 1 mm.

## Limits

Rigid plate, round holes, gas at rest, small amplitudes (no jets), no flow along the plate. `PerforatedPlateWarning` reports holes under ten mean free paths (0.7 µm), holes further apart than a tenth of a wavelength, a plate thicker than a tenth of the wavelength in its holes, and a plate made with another viscosity than the solve's.
The model has no thermal loss of its own; an adiabatic plate changed the computed friction by at most 0.1 %. The full thermoviscous model, 3D modes, 3D transient waves and `vibroacoustics3d` do not take interior impedances. JSON documents take plates by [`perforated_plates`](../simcase/acoustics_perforated_plates.md).

## Validation

The criteria were fixed before the code was written.

| Check | Threshold | Measured |
|---|---|---|
| B1 the plate's formula against one written separately, 40 digits | 1e-12 | met |
| B2 plate, air or foam and air (Z as a number on the foam), rigid wall, planar and axisymmetric, 500 and 2000 Hz, against transfer matrices | 1e-3 | 7.1e-6 |
| B3 a vanishing Z against no plate; a huge Z against a wall | 1e-7 | 7.4e-9; 2.2e-9 |
| B4 power balance; plate loss against ½ Re Z \|v\|² | 1e-10; 1e-6 | met |
| B5 a plate, as a number Z, on the lining of a duct, 250 to 2000 Hz: transmission loss against mode matching | 0.1 dB | 0.0008 dB |
| B6 a plate over half of a duct, against half the element size (L2) | 3e-3 | 9.4e-4 |
| B7 three plates that meet: balance; triangles renumbered | 1e-10; 1e-9 | met |
| B8 the plate against a hole solved in full, x = 3 and 10: end factors of a plate twice as thick; the two functions | 5e-2 | 2.9e-4; 3.9e-3 |
| B9 refusals and warnings | exact | all |
| A1 the term for an absorber in front, behind or on both sides, against one written separately; the stack against transfer matrices | 1e-12; 1e-3 | met |
| A2 a meshed loss-free hole with foam behind it, d 0.5, 1, 3 mm, φ 1, 4, 8 %, 500 and 2000 Hz: what the foam adds | 10 % | **registered, not met**: 11.5 % at worst, over 10 % in 3 of 18 cases, all at 8 % and 500 Hz |
| A4 `porous_contact` True, False and None, with and without an absorber | exact | all |
| B10 without `interior_impedances` nothing changes | identical bytes | identical |

- A2 as registered counts the spring of the gas in the hole as a part of the plate's impedance. With that spring taken out, a change made after the result was seen, all 18 cases are within 8.2 %, and the end mass of the same hole with gas behind it no longer depends on the
  frequency. The test holds this second form to 10 % and prints the first.
- The term was changed after these criteria had been judged (above); A1 follows the changed term, A2 does not see the change, having no friction.
- Eight errors put into the code, and six more in the absorber's part, each fail a check. One of them, p₁ + p₂ in place of p₁ − p₂, passed the registered checks B2 and B3, since the sound in front of a plate that parts the gas does not see the sign behind it. Checks of the pressure behind the plate were added and catch it.
- Checks of the study itself: slow flow against 6πη/d 2.4 % (threshold 5 %), halved elements 0.4 % (2 %), a rounded edge against the wall condition 4.6 % (5 %).

### Three dimensions

These too were fixed before the code was written. Ten-node elements unless said; the pressure is compared behind a layer as well as before it.

| Check | Threshold | Measured |
|---|---|---|
| G1 two layers of different Z around foam or a narrow duct's gas, and a plate behind another gas, rigid wall, 500 and 2000 Hz, against transfer matrices; order of linear elements | 1e-3; ≥ 1.8 | 5.0e-7; 2.0 |
| G2 a vanishing Z, 1e-9 and 1e-14 ρc, against no layer: across a bar, a patch that ends in the gas, a closed box of plates inside the gas; a huge Z against a wall | 1e-7 | 7.6e-10; 2.2e-9 |
| G3 power balance; no loss for an imaginary Z | 1e-10 | 1.8e-13 |
| G4 a wave 51.7° off the plate's normal, three Z: pressure at the drive, on both sides and at the end, and R and T, against the closed form | 5e-3 | 2.8e-3 |
| G5 a 60 × 50 mm screen in the corner of a duct, its rims in the gas, 1 kHz, 1 mm cells at the rim, against mode matching: pressure at the drive and the end; means on both sides and the lost share | 5e-3; 1e-2 | 1.1e-3; 7.5e-3 |
| G6 a screen on 40 mm of foam in a side cavity of a box, 1 kHz, against mode matching: pressure at the drive, means on both sides, the screen's share of the loss | 3e-3 | 1.3e-3 |
| G7a a 2D case drawn out along the third axis and turned in space, against the 2D solver: screens on two faces of a foam block, 2 kHz, 4 mm cells: pressure on the floor (L2) and the loss of each screen per depth | 1e-3 | **registered, not met**: pressure 2.1e-4, losses 6.5e-4 and 1.7e-3 |
| G7b, c the same for a screen over half of a duct, straight and tilted by 25°, 1 kHz | 3e-3 | 1.8e-3 |
| G8 a screen on the diagonal plane of a square duct, its halves driven against each other, against half of the duct with Z/2 there; linear and ten-node | 1e-10 | 6.4e-15 |
| G9 the wave of G4 turned in space, renumbered, windings reversed at random | 1e-9 | 3.7e-14 |
| G10 a plate tilted by 30° across a duct in slow flow | 1e-4 | 1.7e-5 |
| G11 copies of the nodes of a patch, three crossing planes and a plate that ends on another; three Z on three planes, balance and renumbered | exact; 1e-10; 1e-9 | exact; 1.0e-15; 1.2e-14 |
| G12 a screen before a PML, 500 to 2000 Hz: p/v before it against Z + ρc, behind it against ρc | 5e-3 | 1.6e-4 |
| G13 refusals, before any factorization, and warnings | exact | all |
| G14 without `interior_impedances` nothing changes, linear, ten-node, porous, narrow and PML | identical bytes | identical |
| G15 a plate on foam, in front, behind and on both sides, `porous_contact` True and False: Z against the 2D solver's; the stack against transfer matrices | 1e-12; 1e-3 | 4.2e-17, with shared code; 2.8e-7 |
| G16 side 1 with random windings, on a plate, a tilted plate, a closed box and two separate plates: means on both sides against those of the ordered mesh; a one-sided strip warns | 1e-12; exact | 2.5e-16; yes |

- G7a: the two screens meet at an edge in the gas, and the two engines' losses there differ by a part of the mesh error, which falls with the cells. With halved cells, a case added after the result was seen, the losses differ by 2.7e-4 and 7.1e-4. The test holds that mesh to all of it and prints the losses of the registered one.
- Mode matching was written for these tests apart from the solver (`tests/_support/plate_mode_matching3d.py`).

Twenty-one errors put into the code each fail at least one of these checks. The two solvers share the plate's own code, so the 2D checks above are the ones that test it.

Not compared with a reference: linear elements at a rim inside the gas, `narrow_regions` along a layer rather than across it, and frequencies above 3.5 kHz.

## Sources

J. S. Bolton, N. Kim, *Acoustics Australia* **38**, 134 (2010), [PDF](https://www.acoustics.asn.au/journal/2010/2010_38_3_Bolton_Kim.pdf); C. Li, B. Cazzolato, A. Zander, *J. Acoust. Soc. Am.* **139**, 93 (2016), [HAL](https://hal.archives-ouvertes.fr/hal-02345729/file/Li2016.pdf); H. Ruiz Villamil, thesis, Universidad
Politécnica de Madrid (2012), [PDF](https://oa.upm.es/14758/1/HEIDI_RUIZ_VILLAMIL_2.pdf); Fok's series: the coefficients follow from potential flow through an opening in a wall across a round tube and were computed here to nine digits; A. Javareshkian, thesis, TU Munich (2022) prints them with −0.01614 in place of −0.01641 at ξ⁸. The papers of Maa and of Guo were not available and are quoted through these.
