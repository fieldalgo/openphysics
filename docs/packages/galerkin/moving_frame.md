# Porous absorbers whose frame moves

[한국어](../../locales/ko/pages/packages/galerkin/moving_frame.md)

The [equivalent fluids](porous_acoustics.md) hold the frame of a foam still, or let it drift with the air. `galerkin.porous_acoustics.MovingFrame` gives it stiffness and mass: the frame can ring, follow a vibrating wall and
carry a film that is glued to it. It goes into `porous_regions` of [`solve_boundary_layer_acoustics`](thermoviscous_acoustics.md), beside gas and beside regions with a rigid or limp frame, in planar meshes and in round ones (r, z),
and of [`solve_acoustic_pressure_3d`](acoustics3d.md) ([in three dimensions](#in-three-dimensions)).

**When it is worth it:** for stiff foams near the frame's resonance, for films and sheets bonded to an absorber, and for panels that vibrate under one. For a bare soft wool at rest the limp frame is within 0.01 to 0.03 of it
([table](porous_acoustics.md#when-the-frame-matters)). It asks for three numbers a data sheet seldom has: Young's modulus, Poisson's ratio and loss factor of the frame.

## Example

50 mm of a stiff foam behind 10 mm of air, at 367 Hz, where its frame rings. The test suite runs this code.

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.porous_acoustics import JohnsonChampouxAllard, MovingFrame
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics

gas = dict(dynamic_viscosity=1.814e-5, thermal_conductivity=0.02587, specific_heat_capacity=1006.0, ambient_temperature=293.15)
air = dict(mass_density=1.2043, speed_of_sound=343.2)
pores = JohnsonChampouxAllard(porosity=0.97, airflow_resistivity=57e3, tortuosity=1.54, viscous_characteristic_length=24.6e-6,
                              thermal_characteristic_length=73.8e-6, **gas)
foam = MovingFrame(absorber=pores, frame_mass_density=46.0, frame_youngs_modulus=214e3, poisson_ratio=0.3, mechanical_loss_factor=0.115)

mesh = rectangle_mesh(60e-3, 6e-3, 24, 2)
centre = mesh.nodes[mesh.triangles].mean(axis=1)
sides = {f"{side}:{part}": np.array([e for e in edges.tolist() if (mesh.nodes[e, 0].mean() > 10e-3) == (part == "foam")])
         for side, edges in mesh.boundary_edges.items() if side in ("bottom", "top") for part in ("air", "foam")}
face = np.flatnonzero(np.abs(mesh.nodes[:, 0] - 10e-3) < 1e-9)
face = face[np.argsort(mesh.nodes[face, 1])]
tags = {"left": mesh.boundary_edges["left"], "right": mesh.boundary_edges["right"], **sides, "face": np.column_stack([face[:-1], face[1:]])}
mesh = Mesh(mesh.nodes, mesh.triangles, {}, tags, regions=(centre[:, 0] > 10e-3).astype(int), region_names=["air", "foam"])

zc = air["mass_density"] * air["speed_of_sound"]
for name, material, mounting in (
        ("frame at rest", pores, {}),
        ("moving frame", foam, dict(bonded_walls=("right",), sliding_walls=("bottom:foam", "top:foam"))),
        ("with a film of 0.5 kg/m^2 glued on", foam, dict(bonded_walls=("right",), sliding_walls=("bottom:foam", "top:foam"),
                                                          surface_mass_density={"face": 0.5}))):
    result = solve_boundary_layer_acoustics(mesh, frequency=367.0, **air, **gas, outward_normal_velocity={"left": -1e-3},
                                            slip_walls=("bottom:air", "top:air"), porous_regions={"foam": material}, **mounting)
    z = result.acoustic_pressure[:len(result.mesh.nodes)][result.mesh.nodes[:, 0] == 0].mean() / 1e-3
    print(f"{name}: absorbed share {1 - abs((z - zc) / (z + zc)) ** 2:.3f}")                  # 0.580, 0.285, 0.962
```

## Input

| Argument | Meaning |
|---|---|
| `MovingFrame(*, absorber, frame_mass_density, frame_youngs_modulus, poisson_ratio, mechanical_loss_factor)` | `absorber`: the `JohnsonChampouxAllard` of the pores, without a `frame_mass_density` of its own; then the bulk density of the dry frame (kg/m³), E (Pa), ν (0 to 0.45) and η (0 to 1; the moduli are E(1 − iη)). No defaults |
| `bonded_walls` (tags) | walls the frame is glued to. It follows their `outward_normal_velocity`, and does not slide |
| `sliding_walls` (tags) | the frame follows along the normal only; parallel to an axis. A symmetry line slides |
| `surface_mass_density` {tag of edges inside the mesh: kg/m²} | an airtight limp sheet glued to the face towards the gas: film, foil, thin heavy layer |

- **Every wall a moving frame touches must be in `bonded_walls` or `sliding_walls`**; one left out is refused by name. There is no default, since the mounting decides whether the frame can ring. The tags come beside whatever condition the wall has for the gas.
- Towards gas, another porous region, a pressure or an impedance the frame is free, and p and the total flow are continuous. **A rigid or limp region beside it does not hold the frame.** Two moving frames that touch are bonded to each other.
- A layer that stands off its wall is drawn with the gap.
- In a round mesh the axis needs no entry: the frame moves along it alone. `frame_displacement` is then (u_r, u_z) and the loss `frame_dissipation` in W.
- Refused: a layer of `interior_impedances` on a moving frame without a word on the contact ([below](#a-cloth-or-a-plate-on-the-face)), a sheet with anything but gas on its other side, and a frame lighter than the gas.
- `PorousMaterialWarning` comes when an edge is longer than 1/|k| of the slowest wave in the frame. That is the shear wave, far shorter than sound: at 1000 Hz 12 mm in the fibrous material below, 343 mm in air. A Young's modulus given in kPa or MPa asks for a very fine mesh, and the message says so.
- `PorousMaterialWarning` also comes when ρ₁/(1 − φ) is above 10⁴ kg/m³, more than any usual solid: `frame_mass_density` is the **bulk** density of the dry foam. With the solid's 1100 kg/m³ in place of 46 the example would absorb 0.589, not 0.285.

The result has `frame_displacement` (m, complex, on the nodes and then the edge midpoints as the pressure; nan where no frame moves) and `frame_dissipation_per_depth` (W/m), the part of `porous_dissipation_per_depth` that is lost in the frame's own stress.

## A cloth or a plate on the face

A layer of `interior_impedances` on a moving frame needs `frame_contact` {tag: how}. **There is no default: at 367 Hz a plate glued to the stiff foam sees a resistance of 1003 Pa s/m, the same plate a hair's breadth before it 323.**

| `frame_contact` | The layer | The frame's face |
|---|---|---|
| `"bonded"` | at rest: a number, or a `PerforatedPlate` with `porous_contact=True` | glued to it, so held |
| `"gap"` | at rest: a number, or a `PerforatedPlate` with `porous_contact=False` | free, behind a gap that the mesh leaves out |
| `"carried"` | a cloth: its flow resistance as a real number, and its mass, if it has one, under the same tag in `surface_mass_density` | glued to the cloth, moves with it |

The air passes a carried cloth relative to the frame, p₀ − p = −iωR (W − u)·n, and the frame carries the pressure difference and the cloth's mass. Its `interior_impedance_dissipation` is R|ω(W − u)·n|²/2 over the face.
Not modelled: a plate that itself vibrates, one that only leans on the foam (it pushes and does not pull), a cloth that lies loose.

## In three dimensions

`solve_acoustic_pressure_3d(QuadraticMesh3D(mesh), ..., porous_regions={"foam": MovingFrame(...)}, bonded_walls=..., sliding_walls=..., surface_mass_density=...)` takes the same material and the same arguments, `frame_contact` too, with these differences:

- **Ten-node tetrahedra only.** Linear ones are far too stiff for the bending and shear of a frame and are refused.
- A sliding wall is flat and **may face any way**; one tag may hold several flat parts, and a curved wall is refused. Every exterior face beside the frame needs an entry, tagged or not.
- `surface_mass_density` takes names of `interior_faces` or `interface_names`. The nodes there are doubled, as under a [plate](perforated_plates.md#in-three-dimensions).
- The result has `frame_displacement` (N, 3), and `frame_dissipation` (W), a part of `porous_dissipation`.
- Not with `solver="gmres"` or `pml`.

**It is a large solve**: four unknowns per node of the foam, factored directly on one core. Measured on a cube of foam with 50 mm sides:

| Unknowns | Mesh, divisions per side | Time | Memory |
|---|---|---|---|
| 16,898 | regular, 8 | 3 s | 0.6 GB |
| 56,450 | regular, 12 | 29 s | 2.4 GB |
| 133,122 | regular, 16 | 159 s | 7.2 GB |
| 17,314 | unstructured, 8 | 7 s | 0.8 GB |
| 44,734 | unstructured, 11 | 50 s | 2.6 GB |
| 91,390 | unstructured, 14 | 214 s | 6.6 GB |
| 89,378 | regular with nodes shifted by up to 12 %, 14 | 390 s | 8.4 GB |

Above **100,000 unknowns** it refuses, with the count, the memory and the time it would take. A 200 mm panel of 50 mm foam fits only with edges of about 12 mm, which is enough for the fibrous material below up to about 170 Hz and for the stiff foam up to about 570 Hz (`PorousMaterialWarning` says so). What helps: planes of symmetry as sliding walls (two of them leave a
quarter of the panel), a coarser mesh in the gas, or a planar or round model. The unknowns are ordered by nested dissection. Scaled from the table, the limit is about 7.5 GB and four minutes on an unstructured mesh, 5 GB and one and a half on a regular one. A solution whose backward error stays above 1e-10 after partial pivoting is not returned.

## Equations

Biot's theory for grains much stiffer than the frame, in the frame's displacement u and the pore pressure p (Atalla, Panneton and Debergue 1998), exp(−iωt):

- ∇·S(u) + ω²r u + g∇p = 0 and ∇·W + p/K = 0, with the total displacement W = ∇p/(ω²ρ) − g u;
- S the frame's stress in vacuum; ρ and K those of the same pores in a frame at rest;
- ρ₂₂ = φ²ρ, ρ₁₂ = φρ₀ − ρ₂₂, ρ₁₁ = ρ₁ − ρ₁₂; r = ρ₁₁ − ρ₁₂²/ρ₂₂ and g = φρ₁₂/ρ₂₂ − (1 − φ);
- in a round mesh the strain has the hoop part u_r / r, and u_r = 0 on the axis.

Quadratic elements for u and p. Under a sheet of mass m per area the gas, the frame and the pore air have one normal displacement, and the frame carries the pressure difference and −ω²m u.

## What the model leaves out

- **The numbers of the frame are uncertain.** For the stiff foam at its resonance, E 20 to 25 % off moves the absorption by 0.06; half or twice the loss factor by −0.07 and +0.10. E measured at 5 Hz is not E at 1000 Hz: foams stiffen with frequency. Give the values for the frequency you solve.
- Isotropic frame; glass wool and rock wool are softer across their layers. No frame bonded to an elastic solid. JSON documents take it by [`"frame": "moving"`](../simcase/acoustics_porous_regions.md#a-frame-that-moves).
- **No measurement of such a layer was compared.** The reference is Biot's older form in two displacements, written separately with none of the solver's coefficients. An error in Biot's theory or in the pore formulas, which both use, would not show. Doutres and others report that 20 mm of the two
  materials on a vibrating wall ring around 200 and 1000 Hz; the reference gives 222 and 1033 Hz.

## Validation

The criteria were fixed before the code was written. Fibrous (58 kg/m³, 17 kPa) and stiff (46 kg/m³, 214 kPa) are the materials of [Doutres and others](https://arxiv.org/abs/0810.3126), 20 and 50 mm thick, five frequencies from 100 to 3000 Hz.

| Check | Threshold | Measured |
|---|---|---|
| V1 bare layer: impedance at its face; displacement of the face, with its sign | 5e-3; 1e-2 | 1.4e-6; 1.6e-4 |
| V2 a cross mode of a duct 40 mm high, which shears the frame: its impedance | 1e-2 | 4.6e-4 |
| V3 film of 0.1 and 0.5 kg/m²: impedance; displacement; under the cross mode | 5e-3; 1e-2; 5e-3 | 3.3e-5; 2.0e-4; 3.5e-4 |
| V4 a wall that vibrates: sound power at a ρc end | 5e-3 | 6.4e-5 |
| V5 order of V2 under halving | ≥ 3 | 3.93 to 4.02 |
| V6 E × 10⁻⁶ against the limp region; ρ₁ × 10⁶ against the rigid one (foam block in a corner, 2 mm elements) | 1e-3 | 5.6e-4; 3.1e-8 |
| V7 power balance; loss in the frame against its strain energy, computed apart | 1e-10; 1e-8 | met; 6e-15 |
| V8 the foam block, 4 mm elements against half the size (L2) | 1e-2 | 5.2e-4 |
| V9 without a moving frame nothing changes | identical bytes | identical |
| V10 refusals and warnings | exact | all |

V6 on elements of 4 mm is 1.1e-3 for the stiff foam at 1000 Hz, above the threshold; the difference halves with the element size. Sixteen errors put into the code (among them the sign of g, a missing coupling mass, a wall that moves the pores only, a sheet without half its mass, a bonded wall that slides) each fail a check.
A bare layer at rest cannot show the sign of g in its impedance: the film, the vibrating wall and the displacement do.

Round meshes, the same materials. The closed form of the round mode J₀(kr) with J₁(kR) = 0 is that of the planar cross mode at the same k:

| Check | Threshold | Measured |
|---|---|---|
| A1 plane wave in a tube, bare and with a film: impedance; displacement of the face | 5e-3; 1e-2 | 1.5e-5; 5.6e-4 |
| A2 the round mode, which strains the frame around the axis: impedance; displacement | 1e-2; 1e-2 | 4.7e-4; 2.4e-3 |
| A3 order of A2 | ≥ 3 | 3.92 to 4.03 |
| A4 a thin ring, 1000 times as wide as its section, against the planar solve; glued walls | 5e-3 | 1.1e-3 |
| A5 power balance; loss in the frame against its strain energy, computed apart | 1e-10; 1e-8 | met; 1.1e-9 |
| A6 a foam plug glued to its tube, 4 mm elements against half the size (L2) | 1e-2 | 8.7e-4 |

The plane wave alone would not do: without the part (u_r / r)² of the strain energy it stays right in both materials, and without the whole of u_r / r it stays right in the fibrous one. The round mode shows both.

Tetrahedra, the same materials. The mode cos(πx/H) cos(πy/H) of a square duct has the closed form of the planar cross mode with k² = 2(π/H)²:

| Check | Threshold | Measured |
|---|---|---|
| B1 plane wave, bare and with a film: impedance; displacement of the face | 5e-3; 1e-2 | 1.2e-5; 1.8e-4 |
| B2 the mode of the square duct, H = 40 mm, 5 mm elements: bare; with a film | 1e-2 | 5.8e-3; 9.1e-3 |
| B3 order of B2 | ≥ 2.7 | 3.23 to 3.87 |
| B4 a foam block in a corner against the planar solve (L2): pressure; displacement | 5e-3; 1e-2 | 1.5e-4; 3.9e-3 |
| B5 a duct turned by 30 degrees about two axes, with and without a film | 1e-9 | 7.7e-14 |
| B6 power balance; loss in the frame against its strain energy, computed apart | 1e-10; 1e-8 | 4.8e-11; 5.8e-15 |
| B6 3D solves without a moving frame | identical bytes | identical |
| B7 against the solve without the ordering; the limit just inside and outside | 1e-9; exact | 6.1e-14; met |
| a wall that vibrates under the foam: sound power at a ρc end | 5e-3 | 6.3e-7 |

B2 was first run through 8 mm of gas and **missed 1e-2 in two of its four cases**, with 1.2e-2 and 2.3e-2 at the two lowest frequencies; the gas was shortened to 2 mm afterwards. The mode dies out along the gas, which magnifies the error of the mesh: through 8 mm, elements of 3.3 mm in place of 5 mm give 2.4e-3 and 4.7e-3, order 3.9.

Covers, in planar and round meshes and on tetrahedra: a cloth of 400 Pa s/m and 0.1 kg/m² that the frame carries, and a layer of 60 − 0.12iω Pa s/m at rest, bonded or with a gap. The closed forms are Biot's equations under each cover:

| Check | Threshold | Measured |
|---|---|---|
| C1 plane wave, six layers, planar and round: impedance; displacement of the face | 5e-3; 1e-2 | 2.1e-6; 6.7e-4 |
| C1 the cross mode and the round mode under each cover | 1e-2 | 1.1e-4 |
| C1 on tetrahedra: plane wave; the mode of a square duct | 5e-3; 1e-2 | 7.1e-7; 7.6e-3 |
| C2 R = 10¹² against the airtight film | 1e-8 | 1.7e-9 |
| C2 R = 10⁻⁵ without mass against the bare face | 1e-8 | 6.3e-9 |
| C2 E × 10⁶ against the same cloth and plate on a rigid frame | 1e-3 | 1.5e-7 |
| C3 the cloth's loss from the pressures on its two sides, computed apart; power balance | 1e-8; 1e-10 | 2.2e-16; met |

- The bare face was registered at R = 10⁻⁹: not met, with 6.5e-6. That is rounding, the same as for a layer that thin on a rigid frame.
- Fourteen errors put into the code each fail a check, one of them (a cloth without mass that does not pull the frame) only after a check was added for it.

Literature: M. A. Biot, *J. Acoust. Soc. Am.* **28**, 168, 1956; N. Atalla, R. Panneton, P. Debergue, *J. Acoust. Soc. Am.* **104**, 1444, 1998.
