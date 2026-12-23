# Liquid-metal duct flow in a magnetic field

**English** | [한국어](../../locales/ko/pages/packages/galerkin/mhd_duct.md)

`galerkin.mhd_duct` solves the steady, laminar, fully developed flow of an electrically conducting liquid along a
straight duct in a transverse magnetic field: the velocity along the duct and the electric potential in its section.
The walls are insulating, thin and conducting, or perfectly conducting.

> **The magnetic field is the given one.** The model holds for a low magnetic Reynolds number, where the currents in the
> liquid do not change the field. It assumes that the flow is laminar and no longer changes along the duct; it does not
> check either.

## API and units

```python
from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct

mesh = rectangular_duct_mesh(width=0.1, height=0.1, hartmann_number=500, field_axis="y")
flow = solve_mhd_duct(
    mesh, dynamic_viscosity=4e-4, electrical_conductivity=3e6, mass_density=500.0,
    magnetic_flux_density=(0.0, 0.115), volumetric_flow_rate=2e-4,
    wall_sheet_conductance={"bottom": 1500.0, "top": 1500.0})        # S: 0.5 mm of a metal with 3e6 S/m
flow.pressure_drop(length=2.0), flow.friction_factor(), flow.current_density
```

| Input | Contract |
| --- | --- |
| dynamic_viscosity, electrical_conductivity | `> 0`, scalars or per region |
| magnetic_flux_density | `(Bx, By)` in T in the plane of the section, or a callback `(x, y) -> (..., 2)`. A field along the duct has no effect on this flow and is not taken |
| pressure_gradient or volumetric_flow_rate | Exactly one: `-dp/dz` in Pa/m, positive when it drives the flow along +z = x × y, or the flow rate in m³/s |
| mass_density | Only for `reynolds_number()` and `friction_factor()`, which refuse to answer without it |
| wall_sheet_conductance | `{tag: S}`: wall conductivity times wall thickness. The wall carries current along itself and round a corner into the next thin wall. 0 insulates |
| floating_electrodes | Groups of tags; each group is one perfect conductor that no net current enters |
| prescribed_electric_potential | `{tag: V}`: perfect conductors joined to a source, as in an electromagnetic pump |
| velocity_symmetry | Tags where the velocity has zero normal derivative. The electric condition of the plane is separate: none where the field crosses it, `prescribed_electric_potential` 0 where the field lies along it |

An exterior edge without an entry is an insulating wall without slip.

`reaction_current_per_depth` is positive into the liquid; `wall_sheet_current_density` is positive counterclockwise. The
friction factor is **Darcy's**, `2 D_h (-dp/dz)/(rho U²)` with `D_h` four times the area over the wetted perimeter; Fanning's
is a quarter of it. With the field along +y and the flow along +z the potential falls from left to right.

## Equations

With `b = e_z × B`, the current density is `J = sigma (w b - grad phi)` and the axial Lorentz force `-b · J`:

    -div(mu grad w) + b · J = -dp/dz,      div J = 0,      J · n = -d/ds (S dphi/ds) into a thin wall.

Both unknowns are quadratic on triangles, in one symmetric form. Its energy balance is exact: the pressure's power and the
supplied electric power equal the viscous power plus the Joule power in the liquid and in the walls. At a given pressure
gradient and without sources the computed flow rate is never above the exact one for the mesh's polygon and rises under
nested refinement (uniform field). The potential conserves charge for every nodal test function, not triangle by triangle;
`charge_imbalance` says how far the latter is off. It is
between 0.2 and 1.6 at Ha 1,000 on good and on bad meshes alike, so **it does not judge a mesh**; the layer counts do.

At high Hartmann numbers the current of the core is a small difference of two large terms. The solve therefore refines its
solution with residuals taken from the element currents, not from the assembled matrix, which would leave the energy
balance open by up to 1e-7.

## Mesh the layers

The Hartmann number is `Ha = B H sqrt(sigma/mu)`, with H half the extent along the field. Walls that the field crosses have a
Hartmann layer of thickness `H/Ha`; walls along it have a side layer of `H/sqrt(Ha)`, which carries fast jets when the
Hartmann walls conduct. At Ha 15,000 the Hartmann layer of a 10 cm duct is 3 µm thick.

`rectangular_duct_mesh` grades a rectangle into both. Any other mesh is accepted, and `MhdLayerWarning` names every wall
with **fewer than 1 cell across its Hartmann layer or fewer than 2 across its side layer**
(`hartmann_layer_cells`, `side_layer_cells`). The warning carries `layer`, `tag` and `thickness`, that of the layer in m on
the face with the fewest cells. The count looks through the layer, not only at the wall: from each wall edge a
line goes five layer thicknesses inward, and the cells on it are compared with a mesh that grows by 1.4 from cell to cell.
A jump to coarse cells inside the layer therefore lowers the count. On 84 meshes at Ha 1,000 (walls c = 0 and 0.05) every
mesh that stayed silent had its flow rate within 1 %; meshes with a jump that warned were up to 81 % low. Local values,
as in the side jets, can be further off: refine once and compare.

## Validation

The gates, references and faults below were registered before the code was written, and changed only before the judged
runs. All are met. The references solve for the induced field, not for the potential: series (`refsol.mhd_duct`),
Chebyshev collocation, and finite differences for four different walls. `c` is the wall conductance ratio `S/(sigma H)`.

| Gate | Case | Measured | Limit |
| --- | --- | --- | --- |
| A1 | Flow rate in a square duct, Ha 500 to 15,000, insulating (Shercliff) | ≤ 4.8e-5 | 1e-3 |
| A1 | The same with Hartmann walls c = 0.01 (Hunt) | 3.1e-5, 2.7e-4, 4.6e-4, 6.1e-4 at Ha 500, 5,000, 10,000, 15,000 | 1e-3 |
| A2 | Both, refined once | ≤ 3.5e-6 insulating; 2.2e-6, 3.0e-5, 6.2e-5, **9.2e-5** conducting | 1e-4 |
| A3 | Against the printed Table I of Smolentsev et al. (2015) | ≤ 5.9e-4 | 1e-3 plus half a printed digit |
| A4 | Perfectly conducting Hartmann walls or all walls, Ha 20 to 1,000, refined | ≤ 2.1e-5 | 1e-4 |
| A5 | Thin conducting walls on all sides or on the side walls, Ha 20 and 50, refined | ≤ 2.7e-6 | 1e-4 |
| A6 | Velocity on both centre lines with the side jets, Ha 500, refined | 2.8e-4 of the maximum | 1e-3 |
| A7 | Order, uniform meshes, Ha 20 | flow rate 3.97; velocity 3.03 and 2.98 | 3.7; 2.8 |
| A8 | Energy balance, all A1 and A2 cases | ≤ 3.3e-15 | 1e-9 |
| A9 | Flow rate below the exact one and rising | no violation | 1e-10 |
| A10 | No field; duct and field turned by 30° | 9.2e-7; 3e-15 | 1e-6; 1e-9 |
| A11 | Net current of the section with its walls; of floating walls | ≤ 3.8e-14 | 1e-9 |
| A12 | Warning 2 % below and above each limit, by wall | as registered | exact |
| A13 | Four different walls, Ha 20: flow rate; four wall currents | 1.2e-6; 1.5e-5 | 1e-4; 2e-3 |
| A14 | `f Re` without a field (56.908); pressure drop in SI | 9.2e-7; 4.5e-5 | 1e-5; 1e-3 |
| A15 | Potential difference between the side walls, with its sign | ≤ 2.3e-6 | 1e-3 |

A7's order of the velocity was first measured on 40 × 40 fixed points, fewer than the cells of the finest mesh, and read
2.67 and 2.65, below the limit of 2.8. The numbers in the table integrate the error over every triangle.

Twelve injected faults fail at least one gate, among them reversed signs in Ohm's law, in the force, and in both together
(only A15 sees that one), a wall that leaks instead of conducting along itself, and mT read as T.

The default tests repeat the cases up to about 10 s each; the refined meshes above Ha 500 (about 25 s each) were run once
by the study's script.

## Cost

Measured with one thread on Linux: the helper mesh at Ha 15,000 has 8.0e4 unknowns and takes 3 to 5 s; refined once,
3.2e5 unknowns, 26 s and at most 1.8 GB for the process. The direct solve refuses more than 1,000,000 unknowns.

## Limits

- No entry length, no field that changes along the duct, no bends: the benchmark cases B of Smolentsev et al. (2015), a pipe
  and a duct that leave a magnet, are not covered. They need a 3D solve with thin walls and an iterative solver; the
  [2D and 3D solvers](mhd.md) have neither.
- No turbulence: instability of the side jets starts at moderate Reynolds numbers, and nothing here warns of it.
- No heat, buoyancy, time dependence or induced field.
- Walls are sheets: a thick wall or a contact resistance between wall and liquid is not modelled.
- Straight-sided triangles: a round pipe is a polygon.
- NumPy values only, no derivatives.
