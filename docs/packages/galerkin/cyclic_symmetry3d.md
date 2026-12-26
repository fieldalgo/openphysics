# Cyclic symmetry: a wheel from one sector

**English** | [한국어](../../locales/ko/pages/packages/galerkin/cyclic_symmetry3d.md)

`galerkin.cyclic_symmetry3d` solves a body made of N equal sectors around an axis, such as a bladed disc or a flange, on the
mesh of one sector. `solve_cyclic_elasticity_3d` gives the static displacement and stress, `solve_cyclic_modes_3d` the natural
frequencies per harmonic index and `solve_cyclic_steady_heat_3d` the steady temperature. Nothing is approximated by the symmetry: the result is that of the whole wheel meshed with N copies
of the sector. Natural frequencies and static loads also run from JSON documents: [`mechanics.cyclic_modes3d` and `mechanics.cyclic_elasticity3d`](../simcase/mechanics_cyclic3d.md).

```python
import numpy as np

from galerkin.cyclic_symmetry3d import WheelLoad3D, solve_cyclic_elasticity_3d, solve_cyclic_modes_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

# One twelfth of a steel ring, radii 0.1 m and 0.2 m, 20 mm thick: x of the box becomes the radius, y the angle.
box = box_mesh(0.1, np.pi / 6, 0.02, 4, 3, 1)
r, angle = 0.1 + box.nodes[:, 0], box.nodes[:, 1]
nodes = np.column_stack((r * np.cos(angle), r * np.sin(angle), box.nodes[:, 2]))
sector = QuadraticMesh3D(Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces))
bore = {(int(n), a): 0.0 for n in sector.boundary["x0"] for a in range(3)}
wheel = dict(cut_faces=("y0", "y1"), sector_count=12, rotation_axis=(0, 0, 1), position=(0, 0, 0),
             youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=bore)

spin = solve_cyclic_elasticity_3d(sector, angular_velocity=1000.0, mass_density=7850.0, **wheel)
print(spin.harmonic_index)                       # [0]: every sector carries the same
at_rest = solve_cyclic_elasticity_3d(sector, wheel_load=WheelLoad3D(body_force_density=(0, -7850 * 9.81, 0)), **wheel)
print(at_rest.harmonic_index)                    # [1]: the weight across the axis of a wheel that does not turn
print(at_rest.displacement.shape)                # (sector, node, xyz), global axes

modes = solve_cyclic_modes_3d(sector, mass_density=7850.0, mode_count=2, **wheel)
for n, copies, frequency in zip(modes.harmonic_index, modes.multiplicity, modes.frequency):
    print(n, copies, frequency)                  # Hz
whole = modes.wheel()                            # merged mesh of all sectors and its real modes
```

## Geometry

- `cut_faces=(low, high)` are the tags of the two cut faces. The right-hand rotation by 360°/N about `rotation_axis` through `position`
  (m) takes the low face to the high one, and the solid lies between them in that sense.
- Nodes must match within 1e-9 of the wheel's diameter, and the triangles must be the same. Other meshes are refused with the
  distance found. The faces may be curved.
- Mesh for that on purpose. The 3D mesher of this repository, meshloom, gave matching cut faces in none of the 6 sectors tried. An extruded 2D mesh whose
  two cut edges are divided alike matched in 150 of 150 random sectors, with the nodes numbered by their distance from the axis, so that the prisms are cut alike; documents do
  that. With Gmsh use `setPeriodic`, as [this example](../simcase/mechanics_cyclic3d.md#a-mesh-of-your-own-from-python) does.
- Each side may be a tuple of tags. If other exterior faces also touch the next sector, whether or not the meshes match there, they stay open like a slit, and an
  `OpenCutWarning` (`W-OPEN-CUT` in a document) names them: usually a part of the cut was left out.
- A sector may reach the axis. Every node on the axis must then belong to both cut faces.
- The mesh is a `Mesh3D` or a straight-sided `QuadraticMesh3D`. Linear tetrahedra lock in bending; the modes give a
  `LockingWarning` when they are much too stiff.

## Harmonic index

With α = 2π/N and R the rotation by α, the displacement of sector j in its own turned axes is a sum of parts w_n with

    w_n(R x) = exp(i n α) R w_n(x)

from the low to the high cut face, n = 0 … N/2. Each part is a separate problem. A cyclic load acts in index 0 only. The indices 0 and
N/2 are real; every other index stands for two wheel modes of equal frequency (`multiplicity` 2).

**The index is not always the number of nodal diameters.** Index n holds all waves with n, N − n, N + n, … periods around the wheel. With
6 sectors, index 2 also holds waves with 4 and 8 periods. `nodal_diameters()` of the modes gives the number that dominates each shape and its share; modes of
separate blades have a small share and no single number.

On the axis, index 0 leaves only the axial displacement free, index 1 only the transverse one, and higher indices nothing.

## Loads and supports

- `traction`, `body_force_density` and `prescribed_displacement` are given on the meshed sector, as for
  [`solve_elasticity_3d`](elasticity3d.md), and turn with every copy. A constant `body_force_density` is therefore **not** gravity across the axis.
- A static solve without any load gives zeros and a `NoLoadWarning`.
- `angular_velocity` (rad/s) with `mass_density` adds the centrifugal force at the undeformed positions.
- `wheel_load=WheelLoad3D(...)` adds a load that differs between sectors, in fixed global axes: one vector for all sectors (gravity), one
  per sector `(N, 3)`, or for tractions a function of the points and outward normals. **With `angular_velocity` this load turns with the wheel.** Gravity on a
  spinning wheel is fixed in space and makes it vibrate; this static solve does not cover that.
- A support on one cut face also acts on the matching node of the other, turned. Contradicting values are refused.
- Statics refuses supports that leave a rigid motion free in an index that carries load. Modes accept them: rigid motions
  come first, with frequency exactly 0, and count towards `mode_count`.

## Vibration under a preload

`solve_cyclic_modes_3d` takes `angular_velocity`, `traction`, `body_force_density` and `temperature` (K per node, with `stress_free_temperature` and
`linear_expansion_coefficient`). Their static stress stiffens or softens the wheel: with the stiffness K, the matrix K_σ of that stress, and the spin
softening K_c = Ω² (the mass across the axis),

    (K + K_σ − K_c) w = ω² M w        in every harmonic index.

```python
hot = solve_cyclic_modes_3d(sector, mass_density=7850.0, mode_count=2, angular_velocity=300.0, **wheel)
print(hot.frequency, hot.coriolis_shift, hot.relative_coriolis_size)
```

- The loads repeat in every sector and turn with it. A traction keeps its direction while the wheel vibrates. A `WheelLoad3D` is refused.
- `prestress_displacement` gives other supports, all zero, for the static state. `displacement` of the result is the static one.
- **The Coriolis force is not in the frequencies.** It splits the two waves of an index that run with and against the spin. `coriolis_shift` (Hz) is
  that change to first order, `[..., 0]` for the wave whose phase runs in the positive sense about the axis from sector to sector and `[..., 1]` for the other: add it to the frequency. Of the
  first wave, n nodal diameters run in that sense, but N − n against it. Modes close to each
  other are taken together, also with modes above those you asked for; where that is not possible the shift is nan and a warning says so. Its terms of second order grow with Ω² like K_σ and K_c; `relative_coriolis_size` is their scale, neither their value nor a bound. **For motion
  across the axis the change with Ω² is therefore wrong without them, even in its sign; for motion purely along the axis, as in a flat disc, it is right.** On a cone or a leaning blade most modes move both ways. A `CoriolisWarning` comes when
  either passes 1 %. Then use [`solve_rotating_modes_3d`](rotating_modes3d.md) on the whole wheel, `modes.wheel().mesh`.
- **Refused:** loads that have buckled the wheel in any index, also one you did not ask for; a speed above a critical speed of an index you asked for, where only the
  Coriolis terms give an answer (**other indices are not checked for critical speeds**); a spinning wheel that can move across its axis or tilt. A `NearBucklingWarning` comes when less than 10 % of a mode's elastic
  stiffness is left.
- The static displacement must be small: a `LargeStaticDeformationWarning` comes above 0.01 rad or a strain of 0.01.

## Heat conduction

`solve_cyclic_steady_heat_3d` takes linear tetrahedra (`Mesh3D`) only. `thermal_conductivity`, `prescribed_temperature`, `heat_source_density`,
`inward_heat_flux` and `convection` are those of [`solve_steady_heat_3d`](thermal3d.md) with constant values, and repeat in every sector.
`wheel_load=WheelHeatLoad3D(...)` adds fluxes and sources that differ between sectors: one value per sector, or for fluxes a function
of the points. The temperature obeys T_n(R x) = exp(i n α) T_n(x); on the axis it is zero in every index but 0. A prescribed temperature or
a positive convection must determine it.

## Results

Static fields have the leading axis sector and are in global axes. Forces at a cut-face node are those of the whole wheel. Modes are
complex amplitudes on the meshed sector with unit generalized mass of that sector; sector j moves by R^j Re(w exp(2πi n j/N)).
`wheel()` returns the merged mesh, the map from sector nodes to wheel nodes and the fields on it. Its modes are real, with unit generalized
mass of the whole wheel. Region interfaces are not copied to that mesh.

## Validation

The criteria were fixed before the runs. Tests: `tests/galerkin/test_cyclic_symmetry3d.py` and `test_cyclic_symmetry_blade3d.py`. Largest relative errors:

| Case | Criterion | Measured |
|---|---|---|
| All frequencies of rings and discs of 2, 3, 5 and 6 sectors, against the whole wheel | 1e-12 | 9.5e-15 |
| Recovered modes in the whole wheel's equations: residual / orthonormality | 1e-12 / 1e-9 | 2.1e-15 / 2.9e-15 |
| Static loads against the whole wheel: displacement / stress / reactions | 1e-9 / 1e-8 / 1e-9 | 3.7e-14 / 3.0e-14 / 1.4e-13 |
| 7 sectors with an asymmetric blade, run once: residual of index 2 / displacement under a load on one blade | 1e-9 / 1e-9 | 3.2e-16 / 9.3e-14 |
| In-plane frequencies of a ring and a disc in plane strain, closed form, indices 0 to 3 | 1e-3, order ≥ 1.7 | 2.3e-4, order ≥ 2.2 |
| Spinning disc, closed form, with and without a bore, plane strain and thin | 7e-3, order ≥ 1.7 | 5.6e-3, order ≥ 1.8 |
| Harmonic heat flux on the rim, closed form, one wave around the wheel | 1e-2, order ≥ 1.7 | 5.2e-4, order 1.75 |
| The same with two and with seven waves | 1e-2, order ≥ 1.7 | not met, see below |

On the next finer mesh the spinning disc is within 1.4e-3.

**Registered, not met:** a heat flux with two and with seven waves around the rim was to converge with order 1.7 to within 1 %. Two waves reached
0.12 % with order 1.31, seven waves 2.2 % with order 1.23. The registered meshes were refined in the plane but kept one axial cell 0.1 thick, so
their tetrahedra became more and more stretched. The whole wheel, assembled independently on the same mesh, has the same error to 6e-15, so it does not come from the
cyclic symmetry. With a thickness that falls with the cells (chosen after the result) the orders were 2.00 and 1.94 and the errors 0.05 % and 0.97 %.
**Refine through the thickness too**: a single layer of cells that stays thick while the plane is refined costs most of an order.

Modes under a preload (`tests/galerkin/test_cyclic_modes_preload3d.py`, `test_cyclic_modes_preload_blade3d.py`), largest relative errors:

| Case | Criterion | Measured |
|---|---|---|
| All ω² of spinning wheels of 2, 3, 5 and 6 sectors against the whole wheel, at a speed that changes the lowest by more than 30 % | 1e-10 | 1.1e-12 |
| Lowest 8 frequencies under an uneven temperature and under a traction, against `solve_prestressed_modes_3d` on the whole wheel | 1e-8 | 2.2e-13 |
| 7 sectors with an asymmetric blade, spinning and hot, run once: lowest 14 | 1e-9 | 3.7e-13 |
| Frequencies plus `coriolis_shift` against `solve_rotating_modes_3d`: order of the difference in Ω | ≥ 1.9 | 2.04 |
| Pairs of index 0 on a disc whose six lobes split them by 0 to 2 %: frequencies plus `coriolis_shift`, against the same | 5e-4 | 6.5e-5 |
| A pair cut by `mode_count`: shift against that with the whole pair | 1e-9 | below it |
| Thin spinning disc, 2 and 3 nodal diameters, change of ω² over Lamb and Southwell's membrane value, no nodal circle | ≥ 0.98 | 0.998 |
| The same at 8 times the bending frequency, no and one nodal circle | 0.05 | 0.038 |
| Clamped disc heated to buckling, against 14.682 D/(h R²) | 3e-2 | 1.0e-2 |

One sector of 24 took 1.8 s where the whole wheel took 9.8 s for 20 modes (8,160 nodes, one thread). Flat thin discs need narrow sectors: with 12 sectors
the buckling temperature of the last case came out 2.7 times too high, with 36 it was 5 % off, with 60 1 %.

Faults were put into the code on purpose: reversed phase in the joint, missing rotation, cut-face loads or mass counted twice, wrong treatment of the axis or of index N/2, wrong
Fourier factors, loose parts not counted. The tests caught each of them. The check for missed copies of a
frequency was never needed, even with 24 identical blocks in one sector; its test makes the search drop a copy. Reversing the phase everywhere only renames the indices and is no fault.

## Limits

- Heat conduction has constant conductivity: no radiation, natural convection or thermal contact.
- Linear elasticity, small displacements, no damping. The Coriolis force is only estimated for the modes. The static solve omits spin softening.
- `solve_cyclic_elasticity_3d` has no thermal strain; the modes take one as a preload.
- No contact, bonds or links inside a sector, no hexahedra, and no cut faces with different meshes.
- Parts of a sector that share no node are refused in modes, with the number of extra rigid motions. Two parts that share only
  nodes along a straight line form a hinge and are refused too.
- Rounding limits very slender wheels. `relative_rounding_estimate` estimates its effect on each frequency
  ([slender bodies](structural_modes3d.md#slender-bodies)): a warning above 1 %, near a rim thickness of 1/1000 of the radius, and a refusal
  above 10 %. Longer elements do not help.

[Structural modes](structural_modes3d.md) · [Elasticity](elasticity3d.md) · [Substructuring](substructuring3d.md)
