# Liquid-metal flow in a magnetic field (2D and 3D)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/mhd.md)

`galerkin.mhd.solve_mhd_flow` (planar 2D) and `galerkin.mhd3d.solve_mhd_flow_3d` solve the steady laminar flow of an
electrically conducting liquid in a given magnetic field together with the current that the motion induces. For a long
straight duct use the [fully developed solver](mhd_duct.md): it is far cheaper.

> **The magnetic field is the given one** (low magnetic Reynolds number): the currents do not change it. The solver does not
> check that the field is free of divergence and curl. The flow is assumed laminar.

## API and units

```python
from galerkin.mhd import solve_mhd_flow
from galerkin.mhd3d import solve_mhd_flow_3d

channel = solve_mhd_flow(                                # field in the plane: the current flows out of the plane
    mesh, mass_density=500.0, dynamic_viscosity=4e-4, electrical_conductivity=3e6,
    magnetic_flux_density=(0.0, 0.01, 0.0),
    prescribed_velocity={"left": inlet, "bottom": (0.0, 0.0), "top": (0.0, 0.0)})
channel.velocity, channel.spanwise_electric_field, channel.current_density

duct = solve_mhd_flow_3d(
    mesh3d, mass_density=500.0, dynamic_viscosity=4e-4, electrical_conductivity=3e6,
    magnetic_flux_density=(0.0, 0.0, 0.01), prescribed_velocity=walls_and_inlet,
    floating_electrodes=(("z0",), ("z1",)))
duct.joule_power, duct.power_imbalance
```

| Input | Contract |
| --- | --- |
| mass_density, dynamic_viscosity, prescribed_velocity, traction, body_force_density, initial_velocity | As in [2D](navier_stokes.md) and [3D Navier–Stokes flow](navier_stokes3d.md). `mass_density=0` leaves out inertia. The solver adds the Lorentz force; do not add it to `body_force_density` |
| electrical_conductivity | S/m, scalar or per region, `>= 0`; for a current in the plane and in 3D positive everywhere or 0 everywhere |
| magnetic_flux_density | `(Bx, By, Bz)` in T or a callback: `(x, y) -> (..., 3)` in 2D, `(n, 3)` points in 3D. In 2D it lies **in the plane or normal to it, not both**: with both, the current would push the liquid out of the plane |
| spanwise_electric_field (2D, field in the plane) | V/m along z = x × y. None (the default) finds the one value without net current; 0 stands for side walls that are perfect conductors joined to each other |
| prescribed_electric_potential (2D with a normal field, 3D) | `{tag: V}` of perfect conductors, a number or a callback of the points |
| floating_electrodes (2D with a normal field, 3D) | Groups of tags, each one perfect conductor without net current |
| wall_sheet_conductance | `{tag: S}`: conductivity times thickness of a thin wall. It carries current along itself, round a corner into the next thin wall and into an electrode that it touches. With the field in the 2D plane it carries the spanwise current. 0 insulates, and so does a conductance below 1e-10 sigma L (the largest conductivity, the extent of the body) |

Every other part of the boundary insulates, **inlets and outlets included**.
`reaction_current` (2D: `reaction_current_per_depth`) is positive into the liquid, the current through the rims of thin walls
included. `wall_sheet_current_density` gives the current vector on every edge or face of a thin wall and
`wall_joule_power` (2D: `wall_joule_power_per_depth`) the walls' heat, which is not part of `joule_power`.

As in every Taylor–Hood flow solver here, a triangle or tetrahedron with all its vertices on boundaries of prescribed velocity is
refused, and the message says to split or flip it (in 3D, to refine). `galerkin.mesh.rectangle_mesh` makes two such triangles, in opposite corners, when
the velocity is prescribed on all sides that meet there: flip the diagonal of those two corner cells.

## Equations

    rho (u · grad) u = -grad p + div(2 mu eps(u)) + J × B + f,    div u = 0,
    J = sigma (-grad phi + u × B),                               div J = 0.

Velocity and pressure are Taylor–Hood (quadratic and linear). The current is linear in each cell with a continuous normal
component (BDM1), the potential constant in each cell with a linear trace on the faces. **Charge is conserved in every cell
and across every face to rounding**, unlike in the duct solver, whose potential is nodal. Current and potential are
eliminated cell by cell; velocity, pressure and trace are solved together, by Picard steps and then Newton. The current is
never taken from the last step: such an iteration diverges at large interaction parameters `N = Ha²/Re`.

With `(J × B) · v = -J · (v × B)`, the force enters the left side as `+ ∫ J · (v × B)`, the negative transpose of the term in
Ohm's law. The charge equation is multiplied by -1, which makes the electric part symmetric and positive semidefinite. The
power balance (work of the boundary forces and loads plus the electrodes' power, against viscous, Joule and convected
kinetic power) then closes to rounding: `power_imbalance`. The convected power is the volume integral of `rho u · (u · grad) u`.

A **thin wall** of sheet conductance `S` takes up the current that leaves the liquid and carries it along itself:

    J · n = -div_s (S grad_s phi).

Its potential is quadratic on the edges or faces of the wall and continuous over all walls that touch. The current into the
wall is conserved for every shape function of that potential, not at every point. A wall is a sheet without thickness: with
a conductance ratio `c = S/(sigma L)` held fixed, a wall of thickness `t` approaches it as `t²`
([duct solver](mhd_duct.md)). A wall that ends beside an insulating side has a weak singularity there: with c = 0.1 and 1 in a cavity,
the current into the last cell of the wall changed by 0.3 % of its largest value from 16 to 64 cells a side, less than in other cells.

In 2D with the field in the plane, the current is `sigma (E + ux By - uy Bx)` out of the plane with one unknown E.

`MhdLayerWarning` names walls at rest with too few cells through their Hartmann or side layers, as in the
[duct solver](mhd_duct.md#mesh-the-layers).

## Validation

Registered before the code, with three amendments, all written before their runs. Every gate but F2 is met. The thin walls were
registered separately (W1 to W15, with an amendment after the first run); of these only W5 in 3D misses its limit.

| Gate | Case | Measured | Limit |
| --- | --- | --- | --- |
| F1 | Manufactured flows, field strength 10, orders of velocity, pressure, current: 2D field in the plane | 2.99, 2.17, 2.99 | 2.7, 1.8, 1.8 |
| F1 | 2D field normal to the plane | 3.01, 2.25, 1.99 | 2.7, 1.8, 1.8 |
| F1 | 3D, uniform oblique field, 4 and 6 cells a side | 2.96, 2.35, 2.00 (after a correction, see below) | 2.7, 1.8, 1.8 |
| F2 | Hartmann flow, Ha 10 and 100, spanwise field found or zero: largest error of the velocity over its maximum | **1.2e-3 to 1.6e-3, NOT MET** on the registered mesh; 1.8e-4 to 3.2e-4 refined once | 1e-3 |
| F3 | Net current of a cell and jump across a face, over sigma max\|u\| max\|B\| times the largest face | ≤ 1.2e-11 | 1e-10 |
| F4 | Power balance | ≤ 3.5e-12 | 1e-8 |
| F5 | A uniform field normal to an insulated plane has no effect: order of the spurious difference, Ha 20 | 4.99 | 1.8 |
| F6 | 3D duct, Ha 20, insulating or with perfectly conducting Hartmann walls: pressure gradient against the series | 8.6e-4, 9.3e-4 | 2e-2 |
| F7 | Steps to a residual of 1e-10 at N = 100, field falling along the channel | 3 | 12 |
| F8 | No field, no conductivity or no inertia: the Stokes and Navier–Stokes solvers | ≤ 1.5e-15 | 1e-9 |
| F9 | A parabola develops into Hartmann flow, Re 100, Ha 20, after 16 half widths | 5.0e-4 | 5e-3 |

- **F1 in 3D found a defect.** The first run gave the order 2.53 for the velocity (limit 2.7), and 2.38 on a finer pair. A
  potential that varies over an electrode was interpolated at the corners of each face. It is now projected on each face; the
  finer pair (6 and 8 cells) gives 2.98.
- **F7 does not model a magnet's fringe.** Its field, By(x) alone, is not curl free; a real fringe has a component along the
  channel as well. The case tests the coupling at a large interaction parameter for a given field.
- **F2** misses because the registered mesh has cells of half a Hartmann layer at the wall, where a quadratic velocity is off
  by about 1e-3.
  Refine the mesh once where local velocities matter.
- **F5 has a limit.** The computed velocity is divergence free only on average, so a spurious current remains that grows
  with the field. It was at most 1.8e-4 of the lid speed at Ha 20 on 8 × 8 cells; larger fields were not measured.

### Thin conducting walls

| Gate | Case | Measured | Limit |
| --- | --- | --- | --- |
| W1 | Hartmann channel between conducting walls, field in the plane, Ha 20, c 0.05 and 0.5, mesh refined once: profile; spanwise field; liquid and wall currents | 2.3e-4; 2.8e-6; 1.9e-14 | 1e-3; 1e-4; 1e-9 |
| W2 | Manufactured flow in 2D, two walls that meet in a corner: orders of velocity, pressure, current | 3.00, 2.18, 2.10 | 2.7, 1.8, 1.8 |
| W3 | The same in 3D, three walls that meet in a corner | 2.96, 2.33, 2.33 | 2.7, 1.8, 1.8 |
| W4 | 3D duct, Ha 20, Hartmann walls c = 0.1, and four different walls: pressure gradient; wall currents at the middles | 1.7e-4; 1.9e-2 | 5e-3; 5e-2 |
| W5 | c = 1e8 against a floating perfect conductor, 2D and 3D | 5.3e-11, 9.5e-11 | 1e-6 |
| W5 | c = 1e-8 against no wall, 2D | 2.5e-7 | 1e-6 |
| W5 | c = 1e-8 against no wall, 3D | **2.7e-4, NOT MET** (two opposite walls 1.0e-4) | 1e-6 |
| W5b | The difference between c = 1e-8 and no wall is a mesh error: its order, 2D (8, 16, 32 cells) and 3D (2, 4, 6) | 4.4, 3.0 | 1.8 |
| W9 | Charge in cells and across faces; into all walls and electrodes; the walls' own equation | 1.0e-13; 1.0e-11; 1.1e-11 | 1e-10; 1e-9; 1e-9 |
| W10 | Power balance with the walls | 1.4e-12 | 1e-8 |
| W11 | A uniform field normal to a cavity with conducting walls has no effect: order of the spurious difference | 5.2 | 1.8 |
| W12 | F1 to F9 without a wall, against the version before | identical in every bit | 1e-12 |
| W13 | W2 turned by 30° in the plane and W3 by 30° about a skew axis: velocity, pressure, current and wall current turned back | 1.1e-12 | 1e-9 |
| W14 | c = 1.1e-10, just above the floor, against c = 1e-8, 2D and 3D | 2.5e-10, 5.9e-9 | 1e-6 |
| W15 | An electrode on two separate walls against the mirror image: flow, currents and powers; net current of the floating electrode; power | 7.1e-13; 6.1e-14; 7.0e-15 | 1e-9; 1e-9; 1e-8 |

- **W5 in 3D** misses because a very poor wall is not the same discretisation as no wall: it stops the current for each shape
  function of its potential, an insulating face stops it at every point. On 4 cells a side the current through the poor wall still
  reached 8 % of the largest current at single points; through insulating faces it was zero to rounding. The difference is a mesh error:
  from 2 to 6 cells a side it fell from 2.7e-3 to 8.1e-5 of the lid speed. Leave out a wall that insulates, or give it 0. In 2D
  the limit held on 16 cells a side, not on 8 (5e-6).
- **W4 at the corners** where the conductance jumps: the wall current of the cells there differed from the duct solver's by up to 2.5e-3 of the
  largest wall current, 1.6e-3 in the other cells (reported, no gate).
- **Very good walls** need no other treatment: charge and power balance to 1e-13 up to c = 1e16. One layout is an exception, a wall
  that joins several electrodes, one of them floating, while another potential is prescribed: its balance passes 1e-9 at c near 1e10 and the solve fails
  at 1e12. `MhdWallWarning` is given there from 1e8 on. Such a wall equals a perfect conductor within 1e-10: make the wall and the electrodes one
  group of `floating_electrodes`.

Nine faults were injected in the walls, and each fails a registered gate. One of them, a wall current that stops at the corner, fails
only W4's pressure gradient and only narrowly (6.2e-3 against 5e-3): in the registered cases the corner current is zero or passes through the
liquid beside the corner. A further test with a current that turns the corner shows it clearly (orders below 0.3).

Seven faults were injected in the liquid (signs in Ohm's law and in the force, a missing conductivity, a current without its potential, a
wrong face orientation, a lagged current, a spanwise field forced to zero); each fails a gate.

## Cost

Direct solves only, one thread, Linux: in 2D 2.9e4 unknowns took about 10 s a step. In 3D 1.9e4 unknowns (1,584
tetrahedra) took about 7 s a step, 4.0e4 unknowns (3D duct with 8 × 8 × 8 boxes) 34 to 48 s and 1.5 GB. The limits are 500,000 unknowns
in 2D and 100,000 in 3D; the largest sizes were not run.

## Limits

- Hartmann numbers of some tens in 3D: finer layers need meshes that this direct solve cannot take. The benchmark cases B of
  Smolentsev et al. (2015), a pipe and a duct leaving a magnet at Ha 6,600 and 2,900, are **not covered and were not attempted**.
- Conducting walls are sheets: no meshed solid walls and no contact resistance (the [duct solver](mhd_duct.md) can mesh a wall).
- No heat or buoyancy, no turbulence, no time dependence, no induced field.
- Straight-sided cells. NumPy values only, no derivatives.
