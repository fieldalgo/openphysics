# Liquid-metal duct flow in a magnetic field

**English** | [한국어](../../locales/ko/pages/packages/galerkin/mhd_duct.md)

`galerkin.mhd_duct` solves the steady, laminar, fully developed flow of an electrically conducting liquid along a
straight duct in a transverse magnetic field: the velocity along the duct and the electric potential in its section.
The walls are insulating, thin and conducting, solid and meshed, or perfectly conducting.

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
| velocity_symmetry | Tags of straight sides where the section is mirrored: the velocity has zero normal derivative. The electric condition follows from the field. Where the field crosses the side no current does, and a potential given there is refused. Where the field lies along the side, all of it has one potential, 0 if not given; give it, or let it float, where other potentials are prescribed, an electrode touches the side or several sides lie along the field. **The potential V0 of a side along the field is the mean of the two halves**: an electrode at V on the modelled half stands for one at 2 V0 − V on the other. For the same V on both halves give the side V as well; with 0 V there the other electrode is at −V. A field oblique to the side is refused, a thin wall on it too, and where the field is zero on the side a warning says that the condition is yours. A free surface is not a symmetry side: it insulates also where the field lies along it, and the solver has no key for it. Flow rate, currents and powers, given or returned, are those of the modelled section; the Hartmann number is that of the full one, mirrored across these sides, and the hydraulic diameter leaves them out of the wetted perimeter |
| solid_regions | Names of mesh regions that are solid walls: no velocity, their own `electrical_conductivity`. A `dynamic_viscosity` table may leave them out. The electric conditions then apply to the outside of the solid |

An exterior edge without an entry is an insulating wall without slip.

**Why the solver checks the electric condition of a symmetry side.** Without the check a wrong one gave a plausible result. In a square lithium duct of 10 cm
at Hartmann number 100 the quarter section without a potential on the side along the field gave a pressure gradient 7 % (insulating walls) and
25 % (walls of 7,500 S) too low; with a potential on the side that the field crosses instead it was 12 and 3.3 times too high.

**Thin or solid wall?** `wall_sheet_conductance` treats a wall as a sheet, which is exact as its thickness t goes to zero.
In a square duct at Ha 20 whose Hartmann walls have c = 0.1, the flow rate with solid walls is 1.8 % higher at t = 0.2 of the
half width, 0.5 % at 0.1 and 0.12 % at 0.05; at Ha 100 it is 5.0 %, 1.4 % and 0.4 %. Mesh a wall that is thicker, or that two ducts
share. With `solid_regions` the flow rate, mean velocity, hydraulic diameter and Hartmann number are those of the liquid,
`joule_power_per_depth` is the liquid's and `wall_joule_power_per_depth` that of all walls, thin and solid. The layer counts name
an interface `"interface with <region>"` and follow field lines through the liquid only.

**Very good conductors.** The balances hold at any conductance (tried up to c = 1e14). Above c of about 1e4 the velocity is within
2e-5 (Ha 20) and 5e-7 (Ha 1,000) of that with a perfect conductor; `floating_electrodes` says the same without a number to choose.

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

Conducting walls, registered separately before their code (W1 to W4 and W11 belong to the 2D and 3D solvers):

| Gate | Case | Measured | Limit |
| --- | --- | --- | --- |
| W5 | c = 1e-8 against no wall; c = 1e8 against floating conductors, Ha 20 | 1.8e-7; 1.7e-8 of the largest velocity | 1e-6 |
| W6 | Circular pipe with a thin wall, c = 0, 0.1, 1, Ha 20: flow rate with 128 sides; order | 6.7e-4, 5.7e-4, 4.8e-4; 2.01 to 2.05 | 2e-3; 1.8 |
| W7 | Solid Hartmann walls, t = 0.2, 0.1, 0.05 of the half width, against the exact series | ≤ 1.1e-6 | 1e-4 |
| W8 | Solid walls approach the thin wall as t falls: order in t | 1.93, 1.98 | 1.8 |
| W9 | Net current with the walls; the wall's own current against the current that enters it | ≤ 1.2e-14; ≤ 1.4e-14 | 1e-9 |
| W10 | Power balance with the walls | ≤ 4.5e-16 | 1e-8 |
| W12 | Every earlier result without solid regions | identical to the last bit | 1e-12 |

In the pipe the polygon's missing area is the largest error. Where a thin wall ends beside an insulating side the current has a
weak singularity: with c = 0.1 at Ha 20 the wall's current in the last edge is off by 3.2e-4, 5.4e-5 and 8.9e-6 of its maximum on
40 × 40, 80 × 80 and 160 × 160 cells (order 2.5 to 2.6), against an order of 3.9 to 4.0 in the middle of the wall. The flow rate keeps its
fourth order.

Twelve injected faults of the first registration and five of this one fail at least one gate, among them
reversed signs in Ohm's law, in the force, and in both together (only A15 sees that one), a wall that leaks instead of
conducting along itself, mT read as T, and a solid region that moves or has the liquid's conductivity.

The default tests repeat the cases up to about 10 s each; the refined meshes above Ha 500 (about 25 s each) were run once
by the study's script.

## Cost

Measured with one thread on Linux: the helper mesh at Ha 15,000 has 8.0e4 unknowns and takes 3 to 5 s; refined once,
3.2e5 unknowns, 26 s and at most 1.8 GB for the process. The direct solve refuses more than 1,000,000 unknowns.

## Limits

- No entry length, no field that changes along the duct, no bends: the benchmark cases B of Smolentsev et al. (2015), a pipe
  and a duct that leave a magnet, are not covered. They need a 3D solve with thin walls and an iterative solver;
  the [3D solver](mhd.md) has the walls, but only direct solves.
- No turbulence: instability of the side jets starts at moderate Reynolds numbers, and nothing here warns of it.
- No buoyancy, time dependence or induced field. The temperature in the duct is [`galerkin.duct_heat`](duct_heat.md)'s.
- No contact resistance between a wall and the liquid.
- Straight-sided triangles: a round pipe is a polygon.
- NumPy values only, no derivatives.
