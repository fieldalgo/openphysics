# Liquid-metal duct in 3D (`flow.mhd3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mhd3d.md)

This document solves the steady laminar flow of a liquid metal through a straight box-shaped duct in 3D, in a uniform
magnetic field or **through the end of a magnet**, at low magnetic Reynolds number. Where the field changes along the
duct, currents run along it and cost pressure that no calculation of the section alone shows. The document gives the
pressure drop, how much of it is that of the developed flow, and how much is this 3D part between two planes.

It uses [`galerkin.mhd3d`](../galerkin/mhd.md) and, for the ends, [`galerkin.mhd_duct`](../galerkin/mhd_duct.md). In a uniform
field away from the ends [`flow.mhd_duct2d`](mhd2d.md) gives the same gradient in seconds.

```json
{
  "openphysics": "0.3",
  "name": "Liquid lithium leaves a magnet in a square duct with conducting walls (Ha 50, a quarter)",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -350, "xmax": 200, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 50},
    "background": {"material": "lithium"}}}},
  "materials": {"lithium": {
    "dynamic_viscosity": "4.5e-4 Pa s", "electrical_conductivity": "3e6 S/m", "source": "document values"}},
  "physics": {"flow": {
    "type": "flow.mhd3d", "flow_axis": "x", "volumetric_flow_rate": "1.25e-5 m^3/s", "inertia": false,
    "magnet_end": {"direction": "y", "upstream": "12.247 mT", "downstream": "0.12247 mT",
                   "transition_length": "80 mm", "center": "0 mm"},
    "wall_sheet_conductance": {"top": "7500 S", "z1": "7500 S"},
    "velocity_symmetry": ["bottom", "z0"]}},
  "study": {"type": "single"},
  "results": {"plots": false}
}
```

This is `examples/simcase/mhd_magnet_exit3d.json` without its `"grid_refinement": 0.5`: on the default grid it takes about
80 s and 6 GB by the estimate, and gives 0.05186 Pa over 450 mm, of it 0.00905 Pa as the 3D part. The shipped file
answers in 7 s with the same numbers to 0.1 % and warns about its layers. `mhd_magnet_entry3d` is a wider duct that enters a
magnet, with inertia: 25 s as shipped, 7 minutes on the default grid. The property values are of the size of those of hot
liquid lithium; they are not measured data.

## The duct

One version 1 component of dimension `3d`: a `domain` and a background material, **without features**. Its sides are `left`,
`right` (x), `bottom`, `top` (y), `z0` and `z1` (z). The two sides across `flow_axis` are the ends, the other four are
walls or symmetry sides. For any other shape make a mesh and call `galerkin.mhd3d.solve_mhd_flow_3d` in Python.

## Keys

| Key | Meaning |
| --- | --- |
| `flow_axis` | `"x"`, `"y"` or `"z"`; required |
| `volumetric_flow_rate` | m³/s through the **modelled** section; required, not 0. Negative: towards the lower end |
| `magnetic_flux_density` | `[Bx, By, Bz]`, T, uniform, without a part along the flow. This or `magnet_end` |
| `magnet_end` | The end of a magnet, see below |
| `inertia` | `true` or `false`; required. `true` needs `mass_density`, `false` takes none |
| `wall_sheet_conductance` | `{side: S}`: conductivity times thickness of a thin wall |
| `prescribed_electric_potential` | `{side: V}` |
| `floating_electrodes` | List of lists of sides, each list one perfect conductor without net current |
| `velocity_symmetry` | List of sides that are symmetry sides, not walls |
| `grid_refinement` | From 0.5 to 3, default 1: more cells in every direction |

Every side without an electric key insulates. A side is taken whole: an electrode on part of a side is refused for now.

## The end of a magnet

`magnet_end` takes `direction` (the axis of the field, across the flow), `upstream` and `downstream` (T, the field far
towards the lower and the upper end of `flow_axis`, whatever way the liquid flows), `center` (the place of the change along `flow_axis`)
and `transition_length` L. With s along the duct from the center and t along `direction` from the middle of the duct,

B_t + i B_s = b(s + i t),  b(s) = (downstream + upstream)/2 + (downstream − upstream)/2 · tanh(s/L).

This field is free of curl and divergence, as that of a magnet is outside its iron. On the axis it is b(s); away from the
axis it has a part **along** the flow. A field with the one component b(s) is not offered: it cannot exist in the duct, and in
the engine's studies it made the 3D part 3 to 12 % too low. L must be at least half the duct's extent along the field. For a field of your own use Python.

**Choosing L.** On the axis the field changes fastest at the center, by (downstream − upstream)/(2 L) per metre, and goes from 10 to 90 % of its change
over 2.2 L. Between long ideal iron poles with a gap g that width gives L ≈ g for thin plates and L ≈ 1.5 g for thick poles with square ends
(conformal mapping, no shield); the field of such poles has a longer tail outside than tanh. With a measured field take L from its own 10 to 90 % width.

The middle is that of the full duct, so a symmetry side across `direction` is at t = 0.

At both ends the flow is taken as **fully developed in the field there**, scaled to the flow rate; with inertia the downstream end is
an outlet without traction. `W-MHD-END-FIELD` says when the field at an end is still more than 1 % of its change away from
its limit: lengthen the duct.

## How long the duct must be

**The 3D part is that between the two reported planes. In a short duct it is less than that of the magnet's end.** The currents along the duct
reach about as far as the duct is wide, and with inertia the flow behind the magnet forms its profile over a far longer distance. The summary
therefore gives next to the 3D part, as `three_dimensional_beyond`, about how much more of it lies beyond the planes: at each plane the
pressure gradient above the developed one, times a decay length R. **It is a warning sign, not a correction: do not add it to the 3D part.** Where much was missing it was
mostly 1 to 4 times too large.

- R = 0.75 W for the currents, W the **larger** half width of the full duct.
- With inertia, at the outflow end, R = 1/(1/(0.0178 Re D) + Ha mu/(rho U H²)) if that is larger, with Ha of the field there: 1 m for the lithium of the
  examples at Re 561 in a 0.1 m duct.

`W-MHD-SHORT-DUCT` is given for a magnet's end

- when this part beyond the planes is above 5 % of the 3D part and 0.5 % of the total, or
- when an end lies nearer to `center` than the transition length L plus W. Behind the magnet the end of the duct cuts off currents without a trace in the
  pressure gradient.

The message gives the length to add at each end. **To begin with, let both ends lie L + 3 W from `center`, and with inertia the outflow end three times its
R.** What the numbers of this section are worth is under [Validation](#the-length-of-the-duct).

## A half or a quarter

`velocity_symmetry` models a half or a quarter of the duct, and in 3D this decides what can be solved. The flow rate given is that
of the modelled part. The summary gives powers and currents twice, as `modelled_part` and as `full_duct`; pressures, the
Hartmann number and the mean velocity are those of the full duct. The electric condition of a symmetry side follows from the
field, as in [`flow.mhd_duct2d`](mhd2d.md#keys-of-flowmhd_duct2d): no current crosses a side that the field crosses, and an electric key there is
refused; a side along the field has one potential, 0 V if no key gives another, and the key is required when another side has a
prescribed potential. **The potential V0 of a side along the field is the mean of the two halves**: an electrode at V on the modelled half stands for one at 2 V0 − V on the other. For the same V on both halves give the side V as well; with 0 V there the other electrode is at −V.

## The grid

A magnetic field makes layers of thickness `H/Ha` at walls that it crosses and `H/sqrt(Ha)` at walls along it; H is half
the full duct's extent along the field. The 3D meshers make cells of nearly equal sides and would need millions of them, so the
kind **makes its own grid** of flat boxes, each cut into six tetrahedra, and refuses `mesh.element_size` and `mesh.controls`.

- Across a wall that the field crosses: the first cell at most H/Ha; at a wall along the field: at most half of H/sqrt(Ha);
  growing by 1.4 to the middle. In an oblique field every wall takes the first rule. Ha uses the largest field in the duct.
- Along the duct: from the center of the magnet's end outwards, first cell the smaller of 0.22 H and L/10, growing by 1.1. In a
  uniform field 8 cells.

**The default grid is made for the pressure drop. Velocities near the walls are not grid-converged on it**; the summary says so too.
Raise `grid_refinement` and compare before using them.

## What fits

`galerkin.mhd3d` solves one large system at a time, up to 280,000 unknowns. The summary text prints the unknowns, the memory
and the time before the solve; a duct above the limit, or above 12 GB by the estimate, is refused. For a square duct through the end of
a magnet as long as in the example:

| Hartmann number | quarter | half | full |
| --- | --- | --- | --- |
| 20 | 8e4 unknowns | 1.6e5 | refused |
| 50 | 1.4e5 | 2.7e5 | refused |
| 100 | 1.9e5 | refused | refused |
| 200 | 2.6e5 | refused | refused |

**A full duct fits up to a Hartmann number of about 15, a quarter up to about 200.** Beyond that model a quarter with
`velocity_symmetry`, or, where the field is uniform, take `flow.mhd_duct2d`. 100,000 unknowns take about 45 s and 4 GB per step on one
thread; without inertia there is one step, with inertia about five.

## Results

`fields.npz` has the velocity, pressure, current density, potential and the sheet current of the thin walls. The summary has

- `pressure_drop` between the two planes that lie H inside the ends: `total`, the mean pressure over the one minus that over
  the other; `developed`, the integral of the developed flow's gradient in the local field on the axis; `three_dimensional`, the
  difference; `three_dimensional_beyond`, about how much more of it lies [beyond the planes](#how-long-the-duct-must-be);
- Hartmann number `B H sqrt(sigma/mu)` in the largest field and mean velocity, with inertia also the Reynolds number on the hydraulic
  diameter and the interaction number `sigma B² H/(rho v)`;
- viscous, Joule and wall powers, the power from the electrodes and their currents (positive into the liquid);
- cells across each layer, balances, estimate, and which `factorization` answered.

With an electrode on a whole wall the developed part takes every section by itself, without the current that the electrode carries
along the duct.

## Diagnostics

| Code | When |
| --- | --- |
| `W-MHD-HARTMANN-LAYER`, `W-MHD-SIDE-LAYER` | less than 1 cell across a Hartmann layer, fewer than 2 across a side layer; with the `grid_refinement` to set |
| `W-MHD-END-FIELD` | the field at an end of the duct is more than 1 % of its change away from its limit |
| `W-MHD-SHORT-DUCT` | the duct ends too near to the magnet's end; with [the length to add](#how-long-the-duct-must-be) |
| `W-MHD-TURBULENT` | as in [`flow.mhd_duct2d`](mhd2d.md#diagnostics) |
| `W-MHD-FACTORIZATION` | the fast factorization missed its residual test and a slower one answered |
| `W-MHD-MEMORY` | from 120,000 unknowns: the solve needs several GB |
| `W-MHD-WALL`, `W-MHD-ENGINE` | as in [`flow.mhd2d`](mhd2d.md#diagnostics) |

Refused before anything is meshed, by code and path: another shape; mesh keys; a part of the field along the flow; both or neither
form of the field; a transition shorter than H; a center within H of an end or outside; a duct shorter than 4 H; an unknown side, a condition on an
end, two electric conditions on one side, one on part of a side; a wrong electric condition on a symmetry side; a field oblique to
one; symmetry sides opposite each other; a missing or non-positive property; `inertia` against the density; a duct that does not fit (`E-MESH-COUNT`).

## Validation

Registered before the kind was written, except the change of the key `magnet_end`, which was recorded before any document ran. The reference
R2x is a finite volume solver of our own that shares no code with the engine; its own error was published before the comparison. One author
wrote all three. **There is no comparison with an experiment.** Every gate is met.

| Gate | Check | Measured | Limit |
| --- | --- | --- | --- |
| K1 | Both examples against hand-written engine calls on the same mesh | equal in every bit | equal |
| K2 | **Default grid**, quarter duct leaving a magnet (1 to 0.01 of the field, L = 2.2 H), Ha 20, 50 and 100, walls insulating and c = 0.1, against R2x: pressure drop; 3D part | ≤ 8.5e-5; ≤ 1.0e-3 | 1e-2; 5e-2 |
| K3 | A field that no study of the engine used: entering a magnet (0.2 to 1, L = 1.25 H), Ha 30, duct twice as wide, c = 0.05 on two walls: pressure drop; 3D part | 9.0e-5; 3.8e-4 | 1e-2; 5e-2 |
| K4 | Quarter against full duct at Ha 10, by document: pressure drop, 3D part and powers | ≤ 1.6e-4 | 5e-3 |
| K5 | Uniform field, Ha 20 and 50, against `flow.mhd_duct2d`: pressure gradient | 3.5e-4, 5.1e-5 | 3e-3 |
| K6, K10 | Refusals and warnings, among them the wrong electric conditions on symmetry sides | 36 refusals before the solve | as listed |
| K7 | The duct turned, five ways | 2.1e-13 | 1e-9 |
| K8 | The flow rate reversed, without inertia | 0 | 1e-9 |
| K9 | The same document in other units | ≤ 1e-12 | 1e-12 |
| K11 | Estimated over measured peak memory in K2 and K3 | 1.3 to 1.6 | 1 to 2 |
| K12 | Saved, repeated, and repeated in a new process | equal but for the times | equal |
| K13 | Balances: charge; power | ≤ 7.0e-14; ≤ 5.0e-12 | 1e-10; 1e-8 |

R2x's own uncertainty is up to 2.9e-3 in the pressure drop (Ha 100, insulating walls) and 9e-4 in the 3D part, so **agreement closer than
that says nothing more**. In K2 to K4 without inertia only.

Of eight registered faults five fail the gate named for them or are refused by the engine. Three do not, because the pressure drop hardly feels them: the
wrong sign of the field's part along the flow, the upstream field at both ends, and the two end profiles exchanged. Direct tests catch
these: the divergence and curl of the field, and K1.

K2 to K4 compare two solutions of ducts of the same length, so they could not show that a duct was too short. A review did.

### The length of the duct

Registered after that review and before the warning was written. T is what the 3D part of a duct misses of that of a long duct, in percent of the latter;
13 cases of 1:2 to 5:1, Ha 10 to 40, walls insulating to c = 0.3, three with inertia, one without symmetry. Five of the cases are the reviewer's.

| Gate | Check | Measured | Limit |
| --- | --- | --- | --- |
| L1 | Every duct with T ≥ 10 % that is ≥ 1 % of the total warns | 14 of 14 | all |
| L2 | No warning at T ≤ 1 % and in the long ducts | **registered, not met**: one of 13 long ducts warns, 5:1 and 1.2 m long, whose T is 0.6 % | none |
| L3 | A warned duct with the length it was told to add: quiet and T | ≤ 3.0 % for 17 ducts; **registered, not met** in two: 7.3 % (5:1), 16 % (reversed flow with inertia, whose 3D part is nearly 0: 0.14 % of the total) | 5 % |
| L4 | The part said to lie beyond the planes over what was missing, at T ≥ 5 % | 0.9 to 3.3; **registered, not met** in the two cases of L3: 0.2, and 0.5 to 58 | 0.7 to 4 |
| L5 | A short duct in a uniform field gives no warning | **registered, not met** with inertia; the warning is now given for a magnet's end only | none |
| L6 | The two examples against twice their length: T | 1.0 %, 0.5 % | 2 % |
| L7 | Total and developed pressure drop of a document as before the change | the total in every bit; **registered, not met** for the developed part, which moved by less than 1e-8 with a correction, see below | equal |

The 5:1 duct of L3 missed currents behind the magnet. The second condition of the warning is the answer to it; it was **not registered before the first
run**. It was then registered with four new cases: two ducts that end 0.7 W behind the change of the field missed 5.0 and
4.7 %, both warned, and as told they missed 0.06 %; one that ends 2.1 W behind it stayed quiet and missed 0.02 %; the 5:1 duct, as told now, missed 0.03 %.

Of the four registered faults three fail a gate: H for W, only the upstream end, no length for the inertia. The fourth, a lost sign in reversed flow, does not, for
its case misses only 6.9 %; a test of its own holds it.

The rule begins at a few percent. Between 1 and 10 % these ducts warned: T 1.4, 2.0, 3.7, 4.3 and 6.9 %; and these did not: 1.4, 1.4, 2.3, 4.3 and 9.8 %, the last
0.14 % of the total.

The check also found that the developed part was wrong in long ducts: its integral used 24 points over the whole length and missed the magnet's end, by 0.14 % of
the total in 1.4 m and 0.5 % in 5 m, which was up to a sixth of the 3D part. It is corrected, to 1e-6.

## Limits

- One straight box of one liquid with constant properties. No pipes, bends, solid walls as regions, heat, turbulence, time dependence or
  induced field.
- One end of one magnet with the profile above; no field maps.
- An electrode covers a whole side.
- No Studio page and no plots.
