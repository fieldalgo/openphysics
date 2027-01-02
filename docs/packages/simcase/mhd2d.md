# Liquid-metal documents (`flow.mhd_duct2d`, `flow.mhd2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mhd2d.md)

These documents solve the steady laminar flow of a liquid metal, or another conducting liquid, in a given uniform
magnetic field at low magnetic Reynolds number: the currents push the liquid but do not change the field.

- **`flow.mhd_duct2d`**: the component is the *section* of a long straight duct. The liquid flows along z = x × y and
  no longer changes along the duct ([`galerkin.mhd_duct`](../galerkin/mhd_duct.md)).
- **`flow.mhd2d`**: plane flow *in* the component, as in [`flow.navier_stokes2d`](flow2d.md)
  ([`galerkin.mhd`](../galerkin/mhd.md)).

The `depth` of the component changes no result: the flow rate of a duct is in m³/s, that of plane flow in m²/s, and powers and currents
are per metre. Both take one version 1 component of dimension `2d` and `study` `{"type": "single"}`. They run from the command line and
from Python; there is no Studio page and no plot (`results.plots` false).

```json
{
  "openphysics": "0.3",
  "name": "Liquid lithium in a square duct across a magnetic field",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "2d", "length_unit": "mm", "depth": "1 m",
    "domain": {"xmin": -50, "xmax": 50, "ymin": -50, "ymax": 50},
    "background": {"material": "lithium"}}}},
  "materials": {"lithium": {
    "dynamic_viscosity": "4.5e-4 Pa s", "electrical_conductivity": "3e6 S/m", "mass_density": "500 kg/m^3",
    "source": "document values"}},
  "physics": {"flow": {
    "type": "flow.mhd_duct2d", "magnetic_flux_density": ["0 T", "24.495 mT"],
    "volumetric_flow_rate": "5e-5 m^3/s",
    "wall_sheet_conductance": {"bottom": "7500 S", "top": "7500 S"}}},
  "mesh": {"element_size": "5 mm", "controls": [
    {"select": "bottom", "near": "0.25 mm", "far": "5 mm", "refinement_distance": "15 mm"},
    {"select": "top", "near": "0.25 mm", "far": "5 mm", "refinement_distance": "15 mm"},
    {"select": "left", "near": "1.2 mm", "far": "5 mm", "refinement_distance": "12 mm"},
    {"select": "right", "near": "1.2 mm", "far": "5 mm", "refinement_distance": "12 mm"}]},
  "study": {"type": "single"}
}
```

This is `examples/simcase/mhd_duct_lithium_hunt.json`, at Hartmann number 100. It takes about 3 s on one thread. The other
examples are `mhd_duct_thick_walls` (walls as regions of the section), `mhd_channel_brake2d` (a field across a channel,
with inertia) and `mhd_pump2d` (electrodes drive the liquid). The property values are of the size of those of hot liquid lithium;
they are not measured data.

## Keys of `flow.mhd_duct2d`

| Key | Meaning |
| --- | --- |
| `magnetic_flux_density` | `[Bx, By]`, T; required |
| `pressure_gradient` or `volumetric_flow_rate` | Exactly one. The gradient is -dp/dz in Pa/m, positive when it drives the liquid along +z |
| `wall_sheet_conductance` | `{boundary: S}`: conductivity times thickness of a thin wall; the current runs along it and into the next one |
| `floating_electrodes` | List of lists of boundaries: each list is one perfect conductor without net current |
| `prescribed_electric_potential` | `{boundary: V}` |
| `velocity_symmetry` | List of boundaries that are symmetry sides, not walls |
| `solid_regions` | List of regions that are solid walls: no flow, their own `electrical_conductivity` |

Every other boundary is an insulating wall without slip, and so is the border of a hole.

**A half or quarter section.** A flow rate, current or power, given or returned, is that of the *modelled* section: a quarter of
a duct takes a quarter of the flow rate. The Hartmann number is that of the full section, mirrored across the symmetry
sides, and the hydraulic diameter leaves them out of the wetted perimeter. The electric condition of a symmetry side
follows from the field: where the field crosses it no current does, and an electric key there is refused; where the field runs along it, it has
one potential, 0 V if no key gives another. With other potentials in the document the key is required. **The potential V0 of a side along the field is the mean of the two halves**: an electrode at V on the modelled half stands for one at 2 V0 − V on the other. For the same V on both halves give the side V as well; with 0 V there the other electrode is at −V.

**Solid regions.** Areas, extents, mean velocity, hydraulic diameter and Hartmann number are the liquid's. A symmetry side
may run through liquid and wall; one that touches solid regions only is refused.

## Keys of `flow.mhd2d`

| Key | Meaning |
| --- | --- |
| `magnetic_flux_density` | `[Bx, By, Bz]`, T; required; in the plane (Bz = 0) or normal to it (Bx = By = 0) |
| `inertia` | `true` or `false`; required, no default. `false` leaves out `rho (u · grad) u` and then takes no `mass_density` |
| `prescribed_velocity`, `traction`, `body_force_density` | As in [`flow.navier_stokes2d`](flow2d.md): the name written first keeps a shared corner, an inlet beside a wall carries the prescribed flow and `W-PRESCRIBED-FLOW` says when it does not, and a boundary without a condition is stress-free. **The order of the names decides the velocity at a shared corner.** Where it jumps there, as at an inlet beside a wall, the pressure at the corner has no limit under refinement, so `maximum_pressure` is not a result: in `mhd_channel_brake2d` it is 0.218 Pa, 0.152 Pa with the names in reverse order, and 0.370 and 0.250 Pa with cells half as large. The viscous loss differs by 0.4 % between the orders, then by 0.6 %, the flow rate not at all |
| `spanwise_electric_field` | V/m, for a field in the plane only. Absent: the field for which no net current leaves the plane |
| `prescribed_electric_potential`, `floating_electrodes` | For a field normal to the plane only |
| `wall_sheet_conductance` | `{boundary: S}` |

Every boundary insulates unless an electric key names it, **inlets and outlets included**.

**A boundary that neither `prescribed_velocity` nor `traction` names is open, not a wall:** it is stress-free and liquid may cross it. Give
each wall `["0 m/s", "0 m/s"]`. `I-DEFAULT-BOUNDARY` and the summary before the solve name the open ones. In `flow.mhd_duct2d` it is the
other way round: there a boundary without a key is a wall.

**A field normal to the plane brakes only through a closed circuit.** Without one a potential builds up that cancels the induced
field everywhere, no current flows, and the flow is the one without a field, whatever the Hartmann number. Conducting walls do not close a
circuit, nor does one electrode, as a single grounded wall: along a wall at rest the potential is constant. Electrodes on both sides of the flow do, as `floating_electrodes` that join two
walls or a `prescribed_electric_potential` on each. `I-MHD-FIELD-IDLE` says when no circuit is closed: thin walls only on boundaries at rest, and
no electrode or only such as lie in one piece on a wall at rest (known once the mesh is made, so said by the run). The solve still carries the two forces that cancel, and their mesh error grows with the
field: behind an inlet on a uniform 2 mm mesh the pressure drop is 0.08 % off that without a field at Hartmann number 20, and 9 % at
1,633. Set the field to 0 T for that flow.

## Materials

Every region needs a constant `electrical_conductivity`, and every liquid region a `dynamic_viscosity`. A solid region
takes none. In a duct `mass_density` is optional and read only for the Reynolds number and the friction factor: give it for
every liquid region or for none. Different liquids are averaged by area for these numbers and for the Hartmann number.

## Results

`fields.npz` has the potential, the current density and the velocity; the duct adds the sheet current of the wall edges
and `flow.mhd2d` the pressure. In `flow.mhd2d` the potential and the current density are means of each triangle. The summary has
the **Hartmann number** `B H sqrt(sigma/mu)`, the powers, the electrode currents (positive into the liquid), the cells across each layer, `velocity_recovery_share`
and the relative gap of the power balance, and

- for a duct: pressure gradient, flow rate, mean velocity, hydraulic diameter and, with the density, Reynolds number and Darcy
  friction factor;
- for plane flow: flow rates through the boundaries, `mean_pressure` of each boundary that carries a net flow, `pressure_drop` (the
  flow-weighted mean pressure of the inflow boundaries minus that of the outflow boundaries, as in
  [`thermal.conjugate2d`](conjugate_heat.md)), spanwise field, iteration steps and charge balance.

H, `hartmann_length` in the summary, is half the extent along the field, or half the shorter side of the domain for a field normal to the
plane. **With the field along the flow, H is half the length of the channel and the Hartmann number does not measure a
brake:** a field brakes only the velocity across it. `velocity_share_across_field` is that part of the velocity (root mean square, for a
field in the plane), and `I-MHD-FIELD-ALONG-FLOW` is given below 0.1.

**The pressure drop from an inlet beside a wall depends on the mesh.** The prescribed velocity jumps at the corner, the pressure there
grows as one over the distance, and its mean along the inlet grows without limit as the mesh is refined. In a channel four widths long
without a field it is 0.0122, 0.0129 and 0.0135 Pa at 2, 1 and 0.5 mm, 5 % more for each halving, while the pressure gradient in the
downstream half changes by 0.3 %. `mesh_dependent_mean_pressure` and the log name such boundaries. Take the pressure gradient of a
channel from `pressure` in `fields.npz` away from the inlet, or drive the flow by a `traction` at both ends.

## Mesh the layers

A magnetic field makes thin layers at the walls: `H/Ha` at walls that it crosses, `H/sqrt(Ha)` at walls along it. When a layer has too
few cells and the solved velocity is too coarse as well (below), `W-MHD-HARTMANN-LAYER` or `W-MHD-SIDE-LAYER` names the wall and **writes out the `mesh.controls` entry to
add**. The layer rule asks for a height of cells across the wall and `near` is an edge length; the entry sets the edge to
that height, so the cells come out about 13 % thinner than needed.

**When a thin layer is told.** A layer with few cells need not spoil the flow: at small Hartmann numbers it is as thick as the liquid is
wide. The run therefore compares the gradient of the solved velocity with its own average at the nodes. The summary's
`velocity_recovery_share` is `int |grad u - average|^2 / int |grad u|^2` over the liquid, and the two warnings are given only where it is
above 0.02. The Python warning of `galerkin` counts cells alone, and so does a document whose solve fails.

The rule was registered and judged on 420 new random documents (ducts with thin, perfect and thick walls, trapezoids and L shapes, fields at
any angle, electrodes, plane flow over steps; Hartmann number 1 to 300) against cells a quarter as large. The error is the largest
of the flow rate or pressure, the wall and electrode currents and the voltage; 285 references were settled.

| Error | Documents | Told | Told by the cell count alone |
| --- | --- | --- | --- |
| above 10 % | 11 | 11 | 11 |
| 5 to 10 % | 14 | 11 | 14 |
| within 1 % | 202 | 6 | 87 |

- **Registered, not met: at most 5 % of the documents 5 to 10 % off were to be silent; 3 of 14 were.** In all three only the largest sheet current of a thin
  wall was 5.2 to 5.9 % off, at Hartmann numbers of 3 to 5, and the flow rate, the voltage and the walls' loss were within 2.6 %. Compare the largest
  `wall_sheet_current_density` with a run on half the cells.
- A closed box whose lid drives the flow was not among the registered shapes. An independent check found one, at Hartmann number 57 with a quarter of a cell
  across the Hartmann layer, whose rms current is 6.4 % off without a word (`velocity_recovery_share` 0.011). `hartmann_layer_cells` in the summary shows such a mesh.
- Every fifth warned document was run again with the printed entries: all 11 lost the warning and came within 0.4 %.
- Not settled, and so not judged: 77 documents whose refined runs did not finish and 34 whose two refined runs differed by more than 3 %; the 34 were all
  told. 3D flow (`galerkin.mhd3d`) was not judged.

The mesher makes triangles of nearly equal sides, so a thin layer costs triangles along its whole wall. A square duct with
insulating walls, graded with the entries of the warnings, took

| Hartmann number | triangles | unknowns | time, one thread | peak memory |
| --- | --- | --- | --- | --- |
| 500 | 64,172 | 266,000 | 14 s | 1.1 GB |

and gave the flow rate within 1e-4. **So a document is good to a Hartmann number of about 500 for a duct whose sides are about
equal.** A longer wall across the field needs proportionally more. For more, use
`rectangular_duct_mesh` of [`galerkin.mhd_duct`](../galerkin/mhd_duct.md#mesh-the-layers) in Python: it grades a rectangle and reached 15,000.

## Diagnostics

| Code | When |
| --- | --- |
| `W-MHD-HARTMANN-LAYER` | less than 1 cell across a Hartmann layer, and `velocity_recovery_share` above 0.02 |
| `W-MHD-SIDE-LAYER` | fewer than 2 cells across a side layer, and `velocity_recovery_share` above 0.02 |
| `W-MHD-TURBULENT` | in a duct with a density, the Reynolds number is above the larger of 2,000 and 200 Ha, both on the hydraulic diameter: laminar flow is not certain. The range Re/Ha from 200 to 500 for transition in insulating ducts is from Smolentsev et al. (2015). Between conducting walls the flow may become unstable far earlier. `flow.mhd2d` gives no such caution |
| `W-MHD-WALL` | `flow.mhd2d`: a thin wall that joins electrodes, one of them floating, conducts so well (S above 1e8 of the liquid's conductivity times the size of the domain) that rounding spoils its current; at that wall's `wall_sheet_conductance` |
| `W-CONTACT-WITHOUT-AREA` | two conductors of a section, or two liquids of `flow.mhd2d`, meet at a point only, and the current there depends on the mesh ([what is looked at](contact_without_area_currents.md)) |
| `W-MHD-ENGINE` | any other warning of the solver |
| `I-MHD-FIELD-IDLE` | `flow.mhd2d`: a field normal to the plane that closes no circuit, so that it changes nothing |
| `I-MHD-FIELD-ALONG-FLOW` | `flow.mhd2d`: less than 0.1 of the velocity is across a field in the plane; the message gives the length of the Hartmann number |
| `I-DEFAULT-BOUNDARY` | `flow.mhd2d`: a boundary without a velocity or traction is stress-free |

Refused before the solve, by code and path: both or neither of the pressure gradient and the flow rate; a field with parts in and
normal to the plane; an electric key that the direction of the field excludes; two electric conditions on one boundary; a symmetry side
that is also a thin wall; an unknown boundary or region; no liquid left; a missing or non-positive property. Two
boundaries that share an edge, or a symmetry side at solid regions only, are seen once the mesh is made. A solve that does not converge is
`E-DOMAIN` at the physics entry.

## Validation

Registered before the kinds were judged; every gate is met.

| Gate | Check | Measured | Limit |
| --- | --- | --- | --- |
| D1 | Examples and a flow of two liquids against hand-written engine calls | equal in every bit | equal |
| D2 | Hunt's duct, Ha 100, c 0.05, against the series: flow rate; velocity on both centre lines | 1.1e-4; 1.9e-3 | 1e-3; 5e-3 |
| D3 | Insulating duct, Ha 20, flow rate given: pressure gradient | 3.5e-5 | 1e-3 |
| D4 | Walls as regions, Ha 20, against the exact series | 4.5e-5 | 1e-3 |
| D5 | Channel behind an inlet, Ha 20: pressure gradient; spanwise field, against Hartmann's flow | 4.5e-4; 1e-14 | 1e-2 |
| D6 | Without a field, against `flow.navier_stokes2d` and `flow.stokes2d` | 1.2e-15 | 1e-9 |
| D7 | The same document in other units | 0 | 1e-12 |
| D8 | Refusals | 25 cases, code and path as registered | as listed |
| D9 | The control written in a warning, pasted in, silences it | three documents | as listed |
| D10 | Saved, repeated, and repeated in a new process | equal but for the times | equal |
| D11 | Power balance of the examples | ≤ 1.0e-11 | 1e-8 |
| D13 | `W-MHD-TURBULENT` 1 % above and below its limit at Ha 0, 4 and 40 | as registered | as listed |
| D14 | Quarter section against the full one: Hartmann number and hydraulic diameter; other numbers | 2e-16; ≤ 5.2e-6 | 1e-12; 1e-3 |
| D15 | Thick and thin walls give the liquid the same Hartmann number and hydraulic diameter | 2e-16 | 1e-12 |

Ten injected faults each fail a gate, among them exchanged field components, mT read as T, conductance on the wrong walls and a
solid region treated as liquid. Reading mT as T fails D2, not D7, for which it had been registered: D7 compares two documents that would both be
wrong.

## Limits

- Uniform fields only. Constant properties, no heat (for a duct see [`thermal.mhd_duct2d`](mhd_duct_heat2d.md)), no turbulence, no time dependence, no induced field.
- A duct has no entry length. A box-shaped duct in 3D is [`flow.mhd3d`](mhd3d.md); other 3D shapes are for Python ([`galerkin.mhd3d`](../galerkin/mhd.md)).
- `flow.mhd2d` has thin walls only; `solid_regions` belongs to the duct.
- No contact resistance between a wall and the liquid.
- In `flow.mhd2d`, two liquids that meet at a point only among poorer ones get far too little current over it. Between electrodes of given potential the run [warns](contact_without_area_currents.md#currents-that-pass-through-sides-only).

## Source

S. Smolentsev et al., "An approach to verification and validation of MHD codes for fusion applications", *Fusion
Engineering and Design* (2015).
