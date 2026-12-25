# Duct ports for 3D sound

[한국어](../../locales/ko/pages/packages/galerkin/acoustic_ports.md)

`galerkin.acoustic_ports.solve_acoustic_ports_3d` gives the scattering matrix and the transmission loss of a silencer or any other duct part. Each open end is a **port**: a straight rigid duct of the same section goes on behind it for ever. All shapes of
sound that the duct can carry leave through it, also above the cut-on where an end of [impedance ρc](wave_cells.md#the-impedance-ρc-at-the-end-of-a-duct) sends part of them back.

## Example

A quarter of a square expansion chamber. The test suite runs this code; the losses by mode matching are 8.60, 13.75 and 1.30 dB.

```python
import numpy as np
from galerkin.acoustic_ports import solve_acoustic_ports_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

# a square chamber of 0.12 m and 0.2 m length between pipes of 0.04 m; by symmetry a quarter of it, in cells of 10 mm
box = box_mesh(0.26, 0.06, 0.06, 26, 6, 6)
x, y, z = box.nodes[box.tets].mean(axis=1).T
keep = ((x > 0.03) & (x < 0.23)) | ((y < 0.02) & (z < 0.02))
used, tets = np.unique(box.tets[keep], return_inverse=True)
nodes, tets = box.nodes[used], tets.reshape(-1, 4)
outer = Mesh3D(nodes, tets.copy()).outward_boundary_faces()
where = nodes[outer][:, :, 0]
tags = {"inlet": np.all(where < 1e-9, axis=1), "outlet": np.all(where > 0.26 - 1e-9, axis=1)}
tags["wall"] = ~(tags["inlet"] | tags["outlet"])
mesh = QuadraticMesh3D(Mesh3D(nodes, tets, tagged_faces={name: outer[on] for name, on in tags.items()}))

result = solve_acoustic_ports_3d(mesh, frequency=[700.0, 1300.0, 3200.0], mass_density=1.2, speed_of_sound=340.0, ports=("inlet", "outlet"))
for f, loss in zip(result.frequency, result.transmission_loss("inlet", "outlet")):
    print(f"{f:6.0f} Hz  {loss:5.1f} dB")
```

## The call

`solve_acoustic_ports_3d(mesh, *, frequency, mass_density, speed_of_sound, ports, incident=None, specific_acoustic_impedance=None, narrow_regions=None, porous_regions=None, interior_impedances=None)`

| Argument | Meaning |
|---|---|
| `mesh` | `QuadraticMesh3D`, or `Mesh3D` with linear elements, which need to be much finer |
| `frequency` | one, or a sequence |
| `ports` | names of exterior face tags. Each is flat, in one piece, and square to the walls beside it, or an opening in a flat wall |
| `incident` | (port, mode number): the wave whose pressure field is returned |
| the others | as in [`solve_acoustic_pressure_3d`](acoustics3d.md): [absorbers](porous_acoustics.md), [plates and cloths](perforated_plates.md), walls with an impedance. Other faces are rigid. No moving frame |

| Field of the result: F frequencies, M modes | Meaning |
|---|---|
| `scattering_matrix` (F, M, M) | [f, n, m]: outgoing mode n over incoming mode m, at the planes of the ports, scaled so that the squared modulus is power over power; nan where a mode does not travel |
| `mode_port`, `mode_number`, `cut_on_frequency` (M,) | the modes of every port that travel at the highest frequency; number 0 is the plane wave |
| `mode_group` (M,) | equal for modes of a port whose cut-ons differ by less than 10⁻³, such as the pairs of a round or square duct |
| `absorbed_power_fraction` (F, M) | what absorbers, layers and walls take, from their own loss |
| `power_balance_error` (F, M) | 1 less all of these. **It holds to rounding on any mesh and says nothing about the mesh** |
| `wave_speed_error` (F,) | the solver's estimate of the [error from the size of the cells](wave_cells.md#driven-sound) |
| `acoustic_pressure` (F, N) | for `incident`, with a mean square of 1 Pa² over its port |

`transmission_loss(inlet, outlet, number=0)` counts all the modes that leave through the outlet. `mode(port, number)` is a mode's place in M.

**The modes' basis and sign.** Of a pair with equal cut-ons any mixture is a mode, so only the power of the pair is a property of the duct. The split is made the same way for every mesh: the axes u and v are the coordinate axes that lie in the port, u the first of them; the mode that changes most along u
comes first; pairs that change alike, such as cos 2θ and sin 2θ, are turned so that the second vanishes on the u axis. A mode is positive at the port's farthest point towards u + 0.618 v.

## Limits

- **Near a cut-on** the result changes fast and a mode may be counted on the wrong side. `PortCutOnWarning` comes within 0.2 % of it, or within the estimated error of the port's mesh; within 10⁻⁶ the solve is refused.
- **Cells.** `AcousticCellsWarning` comes here from an estimated error of 3 %, since the scattering matrix holds the phase. Where it is silent the complex S can still be some per cent off, most of it in phase: 6 % at 2700 Hz with cells of 15 mm in the held-out chamber, 0.4 % in size.
  The estimate knows the speed of the waves, **not the sharp edges of a step**, where the error falls slowly with the cells: 2.6, 1.8, 1.3 % at 1500 Hz with 15, 12, 9 mm for an estimate below 0.1 %. Only a finer mesh, at the edges first, tells.
- The duct behind a port has the port's own section for ever. A change of section there is outside the model.
- **Round ports** of straight-sided triangles have slightly wrong cut-ons: 0.15 % with 40 sides for the second pair.
- A port may not touch an absorber, a narrow region, a plate or cloth, or a wall with an impedance, and has one gas without loss before it. Lined ducts need a short unlined piece at the port.
- The ports are dense blocks: 5,000 nodes on all of them together at most. Two ports of 2,000 nodes took 28 s and 1.9 GB for each frequency on one core.
- No flow, no viscous or thermal loss in the gas but in `narrow_regions`.

## Equations

Time dependence exp(−iωt), k = ω/c. The section's modes solve −∇²φₙ = κₙ²φₙ with a rigid rim, on the port's own elements, all of them, ∫φₘφₙ = A δₘₙ. With kₙ = √(k² − κₙ²), Im kₙ ≥ 0, and a wave a φₘ coming in,

(1/ρ) ∂p/∂n = Σₙ (i kₙ/ρ) pₙ φₙ − 2 (i kₘ/ρ) a φₘ.

Fields that do not travel are part of the sum, so **a port may stand right at a change of section**.

## Validation

The criteria were fixed before the code. The reference is a mode-matching code of its own with the edges' singularity in its functions; its own error, at most 4·10⁻⁴, was written down before the solver ran a case.

| Check | Threshold | Measured |
|---|---|---|
| P1 an outgoing mode in a straight duct at 1.02, 1.05, 1.2 times its cut-on, rectangle and round, four modes: what comes back | 1e-2, 5e-3, 2e-3 | 4.9e-4, 4.8e-4, 1.7e-4 |
| P1 its phase: (1,0), (1,1), first round pair | 5e-2, 2e-2, 1e-2 rad | 5.0e-3, 3.9e-3, 4.6e-3 |
| P1 its phase: second round pair | the same | 4.8e-2, **3.1e-2, 1.7e-2, not met** |
| P1m phase with the mesh's own cut-on, at 1.02, 1.05; at 1.2 | 1e-3 rad | 2.9e-4; **1.6e-3, not met** |
| P1c order of the returning wave and of the phase, quadratic; linear | 3; 1.8 | 3.6, 3.8 (**2.2 on the coarsest pair, not met**); **1.1**, 1.9 (**not met**) |
| P1n a mode at 0.98 of its cut-on dies out as it should: three modes; second round pair | 5e-3 | 3.7e-3; **4.5e-2, not met** |
| P2 a port 5 mm behind a step, where the field that does not travel is 8.8 times the plane wave, against the port 60 mm further out | 5e-3 | 8.6e-4 |
| P2c ports in the end walls of a chamber; a wide port 2 mm behind a step; at 0.3, 0.6, 0.9 of the first cut-on | 5e-3 | 2.7e-3; 2.0e-3 |
| P2d end correction of a round step, 30 to 80 mm radius, 100 Hz: 0.4185 of the radius against 0.4192 | 1e-2 | 1.6e-3 |
| P3 square, round and offset rectangular chambers, below the pipes' cut-on: S | 1e-2 | 4.6e-3 |
| P3 the same above it, 4500 to 7300 Hz | 1e-2 | **4.5e-2, 5.9e-2, 0.36, not met** |
| P3h held-out chamber, 900, 1500, 2300 Hz; 3700 Hz | 1e-2 | 3.3e-3; **3.3e-2, not met** |
| P4 pairs of a round and a square duct, mesh turned by 17° and renumbered: power of the pair; S after the turn | 1e-3; 1e-2 | 2e-6; 2.4e-4 |
| P5 chamber full of foam, and lined with 30 mm of it | 1e-2 | 2.4e-3 |
| P6, P7 power balance and S = Sᵀ, with foam and cloth too | 1e-8 | 1e-14 |

- **Registered, not met: the cases above the pipes' cut-on**, on the cells fixed beforehand (2 to 12 mm). Finer cells bring them down: 5.9 to 1.6 % with 8 mm in the square chamber, 28 to 8 to 3 % with 12, 8 and 6 mm in the round one. With 12 mm the solver warns in all three chambers. The code reviewer's own mode matching agrees with the reference in the held-out chamber.
- Registered, not met: the second round pair and P1c, from the straight rim and from meshes with three cells across.
- Karal's linear approximation for P2d, 8/(3π)·(1 − 1.25 a/b), gives 0.451: it holds for narrow pipes.
- With only the travelling modes kept in the port, as is common, the case P2 would be 2.9 % off at 5 mm.
- Errors put into the code each fail a check. No measurement was compared.
