# Liquid-metal flow in a magnetic field (2D and 3D)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/mhd.md)

`galerkin.mhd.solve_mhd_flow` (planar 2D) and `galerkin.mhd3d.solve_mhd_flow_3d` solve the steady laminar flow of an
electrically conducting liquid in a given magnetic field together with the current that the motion induces. For a long
straight duct use the [fully developed solver](mhd_duct.md): it is far cheaper.

> **The magnetic field is the given one** (low magnetic Reynolds number): the currents do not change it. The solver does not
> check that the field is free of divergence and curl. The flow is assumed laminar.

## API and units

```python
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.mhd import solve_mhd_flow
from galerkin.mhd3d import solve_mhd_flow_3d

wall = (0.0, 0.0, 0.0)
mesh = rectangle_mesh(0.02, 0.01, 16, 16)                # a channel 20 mm long and 10 mm high
channel = solve_mhd_flow(                                # field in the plane: the current flows out of the plane
    mesh, mass_density=500.0, dynamic_viscosity=4e-4, electrical_conductivity=3e6,
    magnetic_flux_density=(0.0, 0.01, 0.0),
    prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)},
    traction={"left": (0.02, 0.0), "right": (0.0, 0.0)})         # 0.02 Pa drives the flow
channel.velocity, channel.spanwise_electric_field, channel.current_density

mesh3d = box_mesh(0.02, 0.01, 0.01, 4, 2, 12)
duct = solve_mhd_flow_3d(
    mesh3d, mass_density=500.0, dynamic_viscosity=4e-4, electrical_conductivity=3e6,
    magnetic_flux_density=(0.0, 0.0, 0.01),
    prescribed_velocity={"z0": wall, "z1": wall, "y0": (None, 0.0, None), "y1": (None, 0.0, None)},   # slip side walls
    traction={"x0": (0.02, 0.0, 0.0), "x1": (0.0, 0.0, 0.0)},
    floating_electrodes=(("z0",), ("z1",)))
duct.joule_power, duct.power_imbalance
```

| Input | Contract |
| --- | --- |
| mass_density, dynamic_viscosity, prescribed_velocity, traction, body_force_density, initial_velocity | As in [2D](navier_stokes.md) and [3D Navier–Stokes flow](navier_stokes3d.md). `mass_density=0` leaves out inertia. The solver adds the Lorentz force; do not add it to `body_force_density` |
| electrical_conductivity | S/m, scalar or per region, `>= 0`; for a current in the plane and in 3D positive everywhere or 0 everywhere |
| magnetic_flux_density | `(Bx, By, Bz)` in T or a callback: `(x, y) -> (..., 3)` in 2D, `(n, 3)` points in 3D. In 2D it lies **in the plane or normal to it, not both**: with both, the current would push the liquid out of the plane. A part of at most 1e-12 of the largest component is taken as rounding and left out |
| spanwise_electric_field (2D, field in the plane) | V/m along z = x × y. None (the default) finds the one value without net current; 0 stands for side walls that are perfect conductors joined to each other |
| prescribed_electric_potential (2D with a normal field, 3D) | `{tag: V}` of perfect conductors, a number or a callback of the points |
| floating_electrodes (2D with a normal field, 3D) | Groups of tags, each one perfect conductor without net current |
| wall_sheet_conductance | `{tag: S}`: conductivity times thickness of a thin wall. It carries current along itself, round a corner into the next thin wall and into an electrode that it touches. With the field in the 2D plane it carries the spanwise current. 0 insulates, and so does a conductance below 1e-10 sigma L (the largest conductivity, the extent of the body) |
| velocity_symmetry (3D) | Tags of symmetry planes, normal to x, y or z: no flow crosses them and no tangential traction acts. On each plane the field must be normal to it or lie along it, to 1e-6; anything else is refused. The electric condition follows from the field: where it crosses the plane no current does, and a potential given there is refused; where it lies along the plane, the plane has one uniform potential, 0 if not given. Give it, or let the plane float, where other potentials are prescribed or several planes lie along the field. **The potential V0 of a plane along the field is the mean of the two halves**: an electrode at V on the modelled half stands for one at 2 V0 − V on the other. For the same V on both halves give the plane V as well; with 0 V there the other electrode is at −V. Where the field is zero on the plane, the condition is yours and a warning says so. A face cannot also have a prescribed velocity, a traction or a thin wall. Flow rates, currents and powers are those of the modelled part |

Every other part of the boundary insulates, **inlets and outlets included**.
`reaction_current` (2D: `reaction_current_per_depth`) is positive into the liquid, the current through the rims of thin walls
included. `wall_sheet_current_density` gives the current vector on every edge or face of a thin wall and
`wall_joule_power` (2D: `wall_joule_power_per_depth`) the walls' heat, which is not part of `joule_power`.

As in every Taylor–Hood flow solver here, a triangle or tetrahedron with all its vertices on boundaries of prescribed velocity is
refused, and the message says to split or flip it (in 3D, to refine). `galerkin.mesh.rectangle_mesh` makes two such triangles, in opposite corners, when
the velocity is prescribed on all sides that meet there: flip the diagonal of those two corner cells.

**A motion that nothing holds is refused.** A uniform velocity or a rotation of the whole liquid has no viscous stress. Where the velocity conditions leave one, only
the current that it drives can resist it, and often there is none: along a uniform field, or across it between insulating walls, where a potential balances
`u × B`. The steady flow is then not unique; until 2026-12-24 it came back with an arbitrary velocity, up to 1e21 m/s. The solvers now compute the power of that
current for each such motion and raise a `ValueError` that names the motion. Electrodes or conducting walls that close the current's path hold it, however weak the field:
the velocity is then that of the balance. In a field that is not uniform, a resistance that only the mesh makes does not count. Hold the motion with
`prescribed_velocity` (a wall, an inflow or a symmetry plane).

An independent count of the unheld motions in uniform fields, on 8,400 random boxes and rectangles up to a Hartmann number of 1e6, found all 4,236 of them refused. Of 3,974 held ones 3 were
refused, thin boxes in fields so weak that the solve itself loses its digits.

**A velocity that rounding has taken is refused too.** Where the liquid is held only by a weak current, as in a box without electrodes and walls whose field
varies a little, the solve can lose its digits before the power above is zero: two such boxes came back 3 % and 23 % different in other units. Such a flow is
refused when the last refinement step of the linear solve still changes the velocity by more than 3e-4 of itself. A liquid at rest, whose velocity is rounding
itself, is not judged; 2 of 277 such liquids were refused all the same.

In 633 random boxes in fields that vary, each solved in two units, the two answers of the 581 that both returned are within 0.5 % of each other. In an
independent sample 460 of 462 were; the other two differed by 0.87 and 1.7 %. Of the 52 refused in at least one unit, 43 had differed by more than 1 %. None
should have agreed within 1e-4, but one did (0.9e-4): registered, not met. A flow close to the limit can be refused in one unit and solved in another (14 of the
52).

Inertia is not counted. **With `mass_density` above 0, a flow that only a weak current holds can have several steady states**, and the one returned can depend on rounding. Of 626 accepted flows, each solved three
times in different units, 9 such flows gave different answers or none, where all three should agree within 1e-3: registered, not met. With `mass_density=0` each of them has one answer. Compare such
a result with that one (far apart, inertia decides the velocity and the answer may be the wrong state; inertia also moves a flow that has one state), or start from another `initial_velocity`. In 3 of 541 refused flows the inertia of the fluid that leaves would have set the answer.

**Several steady states are told.** Where only a current holds the liquid as a whole, `mass_density` is above 0 and the iteration takes 5 steps or more, the
solvers solve again from −2 and −0.4 times the velocity found. With an `initial_velocity` they do so after any number of steps, since a start from a known
answer ends soon. Another answer, or a start from which the iteration does not converge, gives a
`MhdSteadyStatesWarning` (`W-MHD-ENGINE` in a document); its `other_velocity` is the largest velocity component of the other state. The answer returned stays
the same. A further solve stops once it is back
within 1 % of the first answer, and the first other state found ends the search. If a further solve runs out of memory, the answer is kept and the warning says that the question is open. Such a flow takes about 2.3 times as long, up to 8 times in the sample below; no other flow is solved again.

**About one flow in six with several steady states passes without the warning.** In 1,200 random flows, each answer of this kind was solved from 15 further
starts, and 125 of 219 had another steady state. The warning missed 20 of the 125 (16 %) and spoke up for 9 of the 94 others (9.6 %); at most 5 % was allowed
for each: registered, not met. The former rule, with starts at −1, 0.5 and 2 times the velocity, missed 18 and spoke up for 12, in 1.4 times the added time; that the new
one misses no more was registered too, not met. An independent review of the former rule, on other flows, found 22 of 125 missed and 9 of 89 false. In a sample whose
other states were sought from fewer starts it had missed 3 of 42 and named all 18 flows whose answer changes with the units alone. No warning is therefore no
proof of a single state.

Of 114 flows that gave the warning, 109 gave it again when solved from their own answer. Four did not converge from it and were refused, and one was silent.

## Equations

    rho (u · grad) u = -grad p + div(2 mu eps(u)) + J × B + f,    div u = 0,
    J = sigma (-grad phi + u × B),                               div J = 0.

Velocity and pressure are Taylor–Hood (quadratic and linear). The current is linear in each cell with a continuous normal
component (BDM1), the potential constant in each cell with a linear trace on the faces. **Charge is conserved in every cell
and across every face to rounding**, unlike in the duct solver, whose potential is nodal. Current and potential are
eliminated cell by cell; velocity, pressure and trace are solved together, by Picard steps and then Newton. The current is
never taken from the last step: such an iteration diverges at large interaction parameters `N = Ha²/Re`.

In 3D each linear system is factored in the order of nested dissection, without exchanging rows unless a pivot is exactly zero. After two to
five refinement steps **every row must have `|b - K x| <= 1e-13 (|K| |x| + |b|)`**. If not, the factorization with partial pivoting
gives the result, `MhdFactorizationWarning` says so with the residual that failed, and `factorization` in the result
tells which one answered. Above 120,000 equations that second try does not fit and the solve is refused.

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

## Mesh the layers

`MhdLayerWarning` names walls with too few cells through their Hartmann or side layers, counted and limited as in the
[duct solver](mhd_duct.md#mesh-the-layers). A wall is an exterior face whose whole velocity is prescribed and that no
liquid crosses, at rest or moving. A normal velocity up to 1e-6 of the speed on the face counts as rounding, and one
that changes sign on the face, as on a rotating polygon, still makes a wall. Inlets are not counted. H in the
thickness of a side layer is half the longest field line in the liquid at the faces of the tag, not half the extent of
the whole body; across a plane of `velocity_symmetry` the line goes on as far on the other side. With the field along a duct of length L it is still L/2, though the flow may change over less: give
such walls more cells than the limit.

The warning says only that a layer has too few cells. It does not check how much of the current or of the shear that
layer carries, with one exception: it is silent where the computed Lorentz force could change the velocity by less
than 1e-6 of it, as in a developed flow along the field. An outlet that lets such a flow spread drives a current, and
the warning stays. So it still names layers that carry nothing while a current flows elsewhere, such as the one at the
wall at rest in Couette flow without a spanwise electric field.

In 2D a **field normal to the plane** makes layers where it varies, through `G = |grad Bz|` alone: near a wall the
stream function follows `d⁶/dn⁶ = (sigma/mu) G² d²/ds²`, with n across the wall and s along the lines of equal field.
A wall that these lines cross has a layer `(mu/(sigma G²))^(1/4)`, a wall along them `(H sqrt(mu/sigma)/G)^(1/3)`.
Both are counted in `side_layer_cells`, with the limit of 2 cells. G is taken from the values of the field at the
corners of the cells at the wall, so no derivative is needed; a uniform field has no such layer and does not warn. In
a channel of 8 × 2 with `mu = sigma = 1`, driven by a traction, the flow rate was off by

| Field, T | cells: error of the flow rate |
| --- | --- |
| 500 (1 - tanh((x - 4)/0.5)) | 0.15: 200 %; 0.26: 28 %; 0.51: 2.4 %; 1.02: 0.17 %; 4.0: 0.10 % |
| 500 (1 - tanh((x - 4)/2)) | 0.26: 32 %; 0.51: 3.5 %; 1.01: 0.36 %; 2.02: 0.02 % |
| 50 (1 - tanh((x - 4)/0.5)) | 0.46: 5.3 %; 0.83: 0.36 %; 1.62: 0.008 % |
| 125 x | 0.36: 16 %; 0.72: 2.1 %; 1.43: 0.22 %; 11: 0.05 % |

**What silence meant here.** The duct solver's "within 1 %" was measured on that solver only. The table gives the
number of meshes and the largest errors of the flow rate (cavity and block: of the power that drives the flow; 3D: of
the pressure gradient) and of the Joule power, by the smallest ratio of a count to its limit over all walls. The
meshes were uniform, graded by 1.4 or 2, graded by tanh, or had a jump; Ha 10 to 1,000 where not said. The references
are exact or series solutions, the duct solver's refined solution for the Joule power in 3D, and a finer mesh for the
cavity, the block and the varying field.

| Case, no inertia | ratio ≥ 1, silent | 0.5 to 1 | below 0.5 |
| --- | --- | --- | --- |
| Hartmann channel, E found | 17: 0.06 %, 0.11 % | 11: 0.6 %, 1.5 % | 43: 97 %, 93 % |
| Hartmann channel, E = 0 | 17: 0.006 %, 0.001 % | 11: 0.04 %, 0.008 % | 43: 2.7 %, 2.7 % |
| Couette flow, E found or 0 | 34: 0.05 %, 0.19 % | 22: 0.6 %, 2.8 % | 86: 2700 %, 5600 % |
| Cavity, Ha 10 to 200 | 9: 0.09 %, 0.32 % | 17: 0.6 %, 2.6 % | 19: 500 %, 1100 % |
| Channel with a square block, Ha 10 to 200 | 4: 0.37 %, 0.32 % | 6: 0.9 %, 1.1 % | 10: 3.4 %, 5.2 % |
| Channel, varying field normal to the plane | 14: **1.6 %**, 0.87 % | 6: 8.6 %, 4.6 % | 15: 3500 %, 580 % |
| 3D duct, insulating, Ha 3 to 20 | 4: 0.06 %, 0.05 % | 6: 0.43 %, 2.4 % | 21: 12 %, 42 % |
| 3D duct, perfect Hartmann walls, Ha 3 to 20 | 4: 0.02 %, 0.07 % | 6: 0.16 %, 0.31 % | 21: 2.9 %, 5.7 % |

The current through half of a perfect Hartmann wall of the 3D duct was off by at most 0.04 % on three silent meshes
(Ha 5, 10 and 20) and 0.10 % at ratios of 0.55 to 0.60. The current through single walls was not compared in 2D.

**Silent does not mean within 1 % in general.** With a varying normal field two silent meshes were 1.3 and 1.6 % off
in the flow rate: their cells along the channel, 0.5 long, were too coarse for the field, and the count looks across
the walls only. Nor does it see the layers at open ends: in a channel with `Bz = 500 y` a silent mesh gave half of the
Joule power, 0.13 instead of 0.24 % of the pressure's work, with the flow rate within 0.2 %. Local values can be
further off, and flows with inertia were not measured. Refine once and compare.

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
  channel as well. The case tests the coupling at a large interaction parameter for a given field. For a magnet's end see
  [below](#a-duct-that-leaves-a-magnet-3d).
- **F2** misses because the registered mesh has cells of half a Hartmann layer at the wall, where a quadratic velocity is off
  by about 1e-3.
  Refine the mesh once where local velocities matter.
- **F5 has a limit.** The computed velocity is divergence free only on average, so a spurious current remains that grows
  with the field. In the unit cavity with a lid speed `16 x² (1 - x)²`, `mu = sigma = 1` and 8 × 8 cells, a uniform field
  normal to the plane changed a velocity component by at most 0.018, 0.37, 0.84 and 1.5 % of the lid speed at
  `B = 20, 200, 1000, 5000` T (the Hartmann number on the side of the cavity). Refine to reduce it; the layer warning does
  not see it.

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

Faults were injected in the liquid (signs in Ohm's law, in the force and in both, each for a spanwise current, a current in the plane and
3D; a missing conductivity, a current without its potential, a wrong face orientation, a lagged current, a spanwise field
forced to zero); each fails a gate. Both signs reversed together act as the reversed field: only F1, the electrodes' pump
and the sign of the spanwise field see that.

### A duct that leaves a magnet (3D)

A square duct `|y|, |z| <= L` along x leaves the field `B(x) e_y` that falls from `B0` to `0.01 B0` as
`tanh(0.45 x/L)`; Hartmann number `B0 L sqrt(sigma/mu)` 20, no inertia, insulating walls (c = 0) or walls of
`c = S/(sigma L) = 0.1` on all four sides. Where the field falls, the induced voltage does too, and currents close along
the duct. Their pressure drop `dp_3D` is what is left of the drop from x = -7L to 7L after the fully developed gradient of
the local field is taken off. The gates were registered before the code, and the reference, an independent finite volume solver on a
staggered grid, was written and its own error published before this solver was run on the case. A quarter section was solved.

| Gate | Case | Measured | Limit |
| --- | --- | --- | --- |
| T1 | A quarter section between symmetry planes against the whole one of the mirrored mesh, Ha 10, c 0.1: velocity, pressure, current, potential, wall current | 1.3e-12 | 1e-9 |
| T2 | Duct in a uniform field, c 0.05 on the Hartmann walls, against the duct solver: pressure gradient, Ha 20 and 50 | 3.0e-5, 8.7e-5 | 1e-3, 3e-3 |
| T2 | The largest velocity error over the maximum, Ha 20, 8 cells from the wall to the middle | 4.6e-3 | 5e-3 |
| T2 | The same at Ha 50 on the registered 10 cells | **9.1e-3, NOT MET**; 4.3e-3 with 12 cells | 5e-3 |
| T3 | The insulating duct at Ha 50, 10 cells: pressure gradient | 2.0e-4 | 3e-3 |
| T3 | Its velocity | **1.1e-2, NOT MET**; 5.1e-3 with 12 cells, 3.3e-3 with 14 | 5e-3 |
| T4 | The magnet, 8 cells, c = 0 and 0.1: pressure drop | 1.0e-4, 3.7e-5 | 1e-2 |
| T4 | The part `dp_3D` | 4.0e-4, 3.5e-5 | 5e-2 |
| T4 | Velocity on the axis at seven places, over the mean velocity | 3.3e-3, 5.4e-3 | 2e-2 |
| T5 | Order of `dp_3D` on 4, 6 and 8 cells, c = 0 and 0.1 | 7.3, 6.2 | 1.8 |
| T6 | The reversed flow has the reversed pressure | equal in every bit | 1e-9 |
| T7 | Charge in cells and across faces; into walls; current along the duct through each plane, liquid and walls | 2e-12; 3e-11; 2.9e-12 | 1e-10; 1e-9; 1e-9 |
| T8 | Power balance | 6e-11 | 1e-8 |
| T9 | Manufactured flows, ducts and walls in 3D without a symmetry plane, against the version before | identical in every bit | identical |

| In units of `sigma U B0² L` | c = 0 | c = 0.1 |
| --- | --- | --- |
| Pressure drop from -7L to 7L, this solver, 8 cells | 0.62489 | 1.13640 |
| The same, finite volumes, extrapolated | 0.62483 ± 0.0010 | 1.13636 ± 0.0013 |
| Of it by 3D currents, this solver | 0.06083 | 0.06455 |
| The same, finite volumes | 0.06081 ± 0.00005 | 0.06455 ± 0.00002 |

- **Give the solver the real field.** The case's field has one component and is not curl free. With the field free of curl and divergence
  that has the same values on the axis, `By + i Bx = b(x + iy)`, the pressure drop grew by 0.28 % (c = 0) and 0.51 % (c = 0.1),
  `dp_3D`, which still takes off the local gradient of the field on the axis, by 2.9 and 8.9 %, and the velocity on the axis changed by up
  to 3.4 % of the mean (5 and 6 cells). Nearly all of the change in pressure comes from the variation of `By` across the duct. Adding only
  the first-order part `Bx = y dB/dx` changed the pressure drop by 0.014 % at most and hides this.
- **Length.** With the ends at 16L instead of 8L the pressure drop between the same planes, up to 5.9L from the middle, changed by at most 5e-5 of it.
- **The published formula does not apply here.** Molokov, Politis and Krasnov (2025) give `dp_3D` = 0.032 for c = 0.1 in the limit of large
  Hartmann numbers; it needs c well above `Ha^(-1/2)`, 0.22 here, and the value found is twice as large.
- **T2 and T3** miss for the velocity alone, by an error two to three Hartmann layers from the wall. The registered cells grow
  by 1.4 from one a little thinner than the layer, so the third is already 1.4 layers thick; the layer warning accepts this mesh.
  Put two more cells between the wall and the middle where such velocities matter (four for the insulating duct). The pressure
  gradient is within 2.0e-4 as it is.
- **T6** follows from the linear equations without inertia and shows no error of the field.

Seven faults were injected: on the planes a no-slip condition, a potential of 0 where the field crosses, none where it lies along, and thin walls that stop
short of them (T1); a field taken at the centre of each tetrahedron (T5: order 1.2); the field's slope on the full width, and the local gradient at the
Hartmann number of the full field (T4). Each fails its gate.

**Not covered**: inertia in the fringe (allowed, not compared), Hartmann numbers above 50, and any measured duct.

### Hartmann number 100 (3D)

The same quarter section, registered separately, with cells that grow by 1.4 from the walls. The reference of the magnet is again the
finite volume solver, whose error at this Hartmann number was measured and published first.

| Gate | Case | Measured | Limit |
| --- | --- | --- | --- |
| G1 | The reordered solve against partial pivoting: 10 cases with walls, electrodes, inertia and an outlet | ≤ 2.1e-11 | 1e-10 |
| G2 | Uniform field, c 0.05 on the Hartmann walls, 16 cells from the wall to the middle: pressure gradient; largest velocity error | 5.4e-5; 3.4e-3 | 3e-3; 5e-3 |
| G3 | The insulating duct against the series, 16 cells | 1.7e-4; 4.2e-3 | 3e-3; 5e-3 |
| G4 | The magnet, 11 cells and 24 along, c = 0 and 0.1: pressure drop | 2.1e-4, 5.9e-5 | 1e-2 |
| G4 | Its part `dp_3D` | 2.0e-4, 5.3e-4 | 5e-2 |
| G4 | Velocity on the axis over the mean, c = 0 | 1.2e-2 | 2e-2 |
| G4 | The same, c = 0.1 | **3.8e-2, NOT MET**; 1.8e-2 with 36 cells along | 2e-2 |
| G5 | Memory and time of the magnet, one thread | 6.3 GB, 3.7 min | 12 GB, 15 min |
| G6 | Charge in cells; into walls; along the magnet's duct through each plane; power | 3e-12; 3e-11; 2.2e-11; 1e-10 | 1e-10; 1e-9; 1e-9; 1e-8 |
| G7 | Cavities at densities up to 1,000 and a duct with an outlet, against partial pivoting | 1.8e-13 | 1e-9 |
| G8 | Electrodes on two walls, floating electrodes beside good walls, against partial pivoting | 3.7e-14 | 1e-9 |
| G9 | Lithium and mercury in SI units against the scaled problem | 7e-12 | 1e-9 |
| G10 | 2D results against the version before | identical in every bit | identical |

- **G4's velocity at c = 0.1** misses upstream of the middle, at 1 and 2 half widths. The cells along the duct are too long there: 36 instead of 24
  along meet the limit, a finer section does not help. Use at least 36 cells along where the velocity in the fringe matters; the pressure drop
  does not need them.
- **`dp_3D` is 0.0470 (c = 0) and 0.0511 (c = 0.1)** in units of `sigma U B0² L`, against 0.0608 and 0.0646 at Hartmann number 20. It moves
  toward the published 0.032 (c = 0.1) and is still far from it.
- With the field free of curl and divergence `dp_3D` was 3.8 % and 11.8 % larger, the pressure drop 1.4 and 1.0 %.
- **G6 along the insulating duct in a uniform field** has no scale: the current along it is itself only 2e-4 there, a mesh error, and the gap
  is 2e-11.
- Where a part eliminated its pressures among its velocities, the residual test failed with a residual of 1 and partial pivoting answered.

## Cost

Direct solves only, one thread, Linux: in 2D 2.9e4 unknowns took about 10 s a step; the limit is 500,000, not run at that size. In 3D one
factorization and the peak memory were

| Unknowns | 7.3e4 | 1.5e5 | 1.9e5 | 2.3e5 | 2.7e5 | 2.9e5 |
| --- | --- | --- | --- | --- | --- | --- |
| Mesh | 10³ boxes | 13³ | 11 × 11 × 24 | 15³ | 16³ | 11 × 11 × 36 |
| Time | 33 s | 146 s | 142 s | 286 s | 189 s | 6.4 min for the whole solve |
| Memory | 1.9 GB | 5.1 GB | 6.2 GB | 9.8 GB | 8.2 GB | 11.8 GB |

The limit is 280,000, which needs about 12 GB: from 120,000 on `MhdSizeWarning` names the memory before the solve, because a machine that runs
out of it may stop the program without a message. 3.4e5 unknowns did not fit in 14.8 GB. A quarter section between symmetry planes puts the same cells across a
layer for about a quarter of the unknowns.

## Limits

- Compared up to Hartmann number 100 in 3D, on a quarter section. By the size limit and cells that satisfy the layer warning, 150 to 200 is an estimate
  of the end, not a result: finer layers need meshes that this direct solve cannot take. The benchmark cases B of
  Smolentsev et al. (2015), a pipe and a duct leaving a magnet at Ha 6,600 and 2,900, are **not covered and were not attempted**.
- The layer warning counts cells across walls, for layers of the magnetic field only. It does not judge the cells along
  the flow, layers at open ends or inside the liquid, or corners.
- Conducting walls are sheets: no meshed solid walls and no contact resistance (the [duct solver](mhd_duct.md) can mesh a wall).
- No buoyancy, no turbulence, no time dependence, no induced field. In 2D `heat_source_density()` gives the flow's heat to [conjugate heat transfer](duct_heat.md#heat-in-a-plane-flow); the 3D result has no such method.
- Straight-sided cells. NumPy values only, no derivatives.
