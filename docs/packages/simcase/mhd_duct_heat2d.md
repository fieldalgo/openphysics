# Heat in liquid-metal ducts (`thermal.mhd_duct2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mhd_duct_heat2d.md)

This document gives the temperature of a liquid metal that flows along a duct in a magnetic field: how hot the walls get, how fast the
liquid warms, over what length, and what buoyancy makes of it in a vertical duct. The component is the *section* of the duct, as in
[`flow.mhd_duct2d`](mhd2d.md), and z = x × y is the direction of the duct.

What the document gives decides **which of three states** is solved. The first line of the log and `thermal_state` in the summary name it.

| State | Given | Solved |
| --- | --- | --- |
| `developed` | neither of the two below | Far from the inlet: the temperature above the bulk no longer changes ([`solve_duct_heat`](../galerkin/duct_heat.md)) |
| `entry` | `inlet_temperature` and `positions` | From the inlet on ([`solve_duct_heat_entry`](../galerkin/duct_heat.md#from-the-inlet-on)) |
| `buoyant` | `axial_gravitational_acceleration` | A vertical duct far from the inlet whose velocity the heating changes ([`solve_buoyant_mhd_duct`](../galerkin/duct_buoyancy.md)) |

**In liquid metals the developed state is often reached only after tens of diameters**, and a wall is cooler before that. If the duct may be shorter, ask for the entry.

```json
{
  "openphysics": "0.3",
  "name": "Liquid lithium warms from the inlet of a duct on",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "2d", "length_unit": "mm", "depth": "1 m",
    "domain": {"xmin": -50, "xmax": 50, "ymin": 0, "ymax": 50},
    "background": {"material": "lithium"}}}},
  "materials": {"lithium": {
    "dynamic_viscosity": "4.5e-4 Pa s", "electrical_conductivity": "3e6 S/m",
    "thermal_conductivity": "50 W/(m K)", "volumetric_heat_capacity": "2.1e6 J/(m^3 K)",
    "source": "document values"}},
  "physics": {"heat": {
    "type": "thermal.mhd_duct2d", "magnetic_flux_density": ["0 T", "4.899 mT"],
    "volumetric_flow_rate": "1.25e-4 m^3/s", "velocity_symmetry": ["bottom"],
    "inward_heat_flux": {"top": "1e4 W/m^2"}, "flow_heat": false,
    "inlet_temperature": "300 degC",
    "positions": {"unit": "m", "values": [0.2, 0.5, 1, 2, 5, 10]}}},
  "mesh": {"element_size": "6 mm", "controls": [
    {"select": "top", "near": "1.2 mm", "far": "6 mm", "refinement_distance": "16 mm"},
    {"select": "left", "near": "2.5 mm", "far": "6 mm", "refinement_distance": "10 mm"},
    {"select": "right", "near": "2.5 mm", "far": "6 mm", "refinement_distance": "10 mm"}]},
  "study": {"type": "single"}
}
```

This is `examples/simcase/mhd_duct_heat_entry.json`; it takes about 3 s. The hottest wall point is 3.4 K above the bulk at 0.2 m and 4.2 K far downstream. The
other examples are `mhd_duct_heat_side_wall` (developed, one side wall heated at Hartmann number 100) and `mhd_duct_heat_upward` (with buoyancy). Document values
of the size of those of liquid lithium, not measured data. There is no Studio page and no plot.

## Keys

All keys of [`flow.mhd_duct2d`](mhd2d.md#keys-of-flowmhd_duct2d), and

| Key | Meaning |
| --- | --- |
| `inward_heat_flux` | `{boundary: W/m²}` into the section; negative cools |
| `axially_uniform_heat` | List of `{"boundaries": [...], "heat_rate_per_depth": W/m}`: heat per metre of duct through walls that have **one temperature** round the section, as a thick or well conducting wall gives. The value is that of the whole group |
| `heat_source_density` | W/m³, one value or `{region: value}` |
| `flow_heat` | `true` or `false`, **required**: whether the flow's own Joule and viscous heat counts. With buoyancy only `false` |
| `inlet_temperature`, `positions` | Both or neither. Distances from the inlet in the direction of the flow, increasing |
| `prescribed_temperature` | `{boundary: K}`, the same all along the duct; only with an inlet |
| `axial_gravitational_acceleration` | m/s² along +z. With it give the flow rate, not a pressure gradient |

Every other boundary is insulated, and so is a symmetry side. At least one heating, a given wall temperature or `"flow_heat": true` is needed.

**Materials.** `thermal_conductivity` in every region, `volumetric_heat_capacity` in the liquid; with buoyancy also `mass_density` and `isobaric_expansion_coefficient`, one
value for all the liquid. All are constants. A property that the state does not read, as the heat capacity of a solid wall, is refused and not ignored.

**`positions` only say where the result is wanted.** The solver behind it makes its steps between the positions that it is given, so a sparse list would give wrong
numbers. The document adds places of its own, eight for a factor of ten from 1e-4 D Pe on, with D the hydraulic diameter and Pe the Peclet number; `marching_places` counts them. The files hold the asked positions only.

## The sign of gravity

Look at the section with x to the right and y upwards: **+z points out of the screen towards you**, the flow rate is positive in that direction, and
`axial_gravitational_acceleration` is counted along it too. Heating helps the flow where it runs against gravity.

| Duct | Flow rate | Gravity | Heating | Cooling |
| --- | --- | --- | --- | --- |
| upward flow | + | −9.81 m/s² | helps | hinders |
| downward flow | + | +9.81 m/s² | hinders | helps |

Both signs reversed give the same duct. Where heating hinders the flow the wall gets hotter, and from a critical heating on the developed flow is no longer
unique: warm liquid turns over from side to side. **At or beyond it the document is refused with `E-MHD-CRITICAL-HEATING`**, which says how much heating is
admissible. A half or a quarter section is judged by the limit of the *whole* duct, since its own symmetric flow would not be the one that occurs.
`critical_heating_share` and `whole_critical_heating_share` give the heating over the critical one.

**One wall heated and the other cooled by the same heat gives a share of 0, and rightly:** the liquid does not warm along the duct and nothing is amplified. The flow that the
temperature drives can still be large and run back on one side.

## Results

Developed and buoyant: `axial_temperature_gradient` of the bulk, `wall_temperature_rise` of each wall and of each interface with a solid region, `maximum_wall_temperature_rise`,
`nusselt_number` and `wall_nusselt_number`, `heat_rate_per_depth` by origin, and with buoyancy the shares above, `own_heat_share` and `relative_force_balance`. Entry: `bulk_temperature`,
`wall_temperature`, `maximum_wall_temperature` and the Nusselt numbers at the positions, `peclet_number` and `developed_length`. The flow's results are those of
`flow.mhd_duct2d`. `fields.npz` has `temperature_rise` above the bulk, or `temperature` at each position.

- **Developed and buoyant temperatures are differences to the bulk**, the mean weighted with heat capacity and velocity. Nothing can be said about freezing or boiling. Those of the entry are
  absolute, and are compared with nothing.
- A Nusselt number is `null` where it has no meaning: without net heat, at the inlet, or where the liquid has reached the wall's temperature.
- Rates and heats are those of the *modelled* section: a half takes half the flow rate.

## Diagnostics

| Code | When |
| --- | --- |
| `E-MHD-CRITICAL-HEATING` | buoyant: heating at or beyond the critical one; no result |
| `W-MHD-NEAR-CRITICAL` | buoyant: above half of it. Buoyancy enlarges a difference between two sides up to about 1/(1 − share) times: an uneven heating gives an answer that depends strongly on every input, and an even one leaves out what a real duct has of it |
| `W-MHD-NOT-DEVELOPED` | entry: the temperature still changes at the last position. With heat fluxes, a wall is more than 5 % from its final temperature above the bulk; with a given temperature, a wall's Nusselt number still changes by more than 5 % per unit of ln z, or has none there |
| `W-MHD-AXIAL-CONDUCTION` | entry: a Peclet number below 50, or a position closer to the inlet than 5 D/Pe. Conduction along the duct is left out; at that distance it raises the Nusselt number by about 5 %, at 1 D/Pe by about 17 % |
| `W-MHD-ENTRY-MESH` | entry: at the first position the heated layer at a heated wall is thinner than one cell of the mesh there; the wall with the fewest cells is named. The message gives the distance from which the mesh is good and the cell size that is needed |
| `W-MHD-HARTMANN-LAYER`, `W-MHD-SIDE-LAYER` | too few cells across a layer of the flow, with the `mesh.controls` entry to add. **The Nusselt number is then wrong too**, most of all near the inlet: 9 % at z = 1e-4 D Pe and 2.5 % at 1e-3 D Pe between plates at Hartmann number 50 on a uniform 10 mm mesh |
| `W-MHD-OWN-HEAT` | buoyant: the flow's own heat, which is left out, is above 5 % of the heating |
| `W-NON-BOUSSINESQ` | buoyant: the density changes by more than 10 % between the bulk and some point of the liquid |
| `W-CONTACT-WITHOUT-AREA`, `W-MHD-TURBULENT`, `W-MHD-ENGINE` | as in [`flow.mhd_duct2d`](mhd2d.md#diagnostics) |

## Validation

Registered before the kind was written, reviewed twice, and amended before any judged run. The references are closed forms and separate solutions of our own by the modes of the section; those of the
buoyant square were reproduced by a reviewer. **No experiment is compared.** Meshes are those of the documents, with the entries that the layer warnings write.

| Gate | Check | Measured | Limit |
| --- | --- | --- | --- |
| K1 | The examples against hand-written engine calls | equal in every bit | equal |
| K2 | Developed, Ha 0 to 100 between plates and Ha 0 and 20 in a square, equal flux and one wall temperature: Nusselt number | ≤ 1.5e-5; ≤ 3.7e-5 | 5e-3; 1e-2 |
| K3 | Entry between plates, Ha 0 to 100, z/(D Pe) from 0.001 to 0.1: Nusselt number; developed length, two cases | ≤ 9.3e-5; in the right interval | 1e-2 |
| K3b | Meshes and Hartmann numbers that the mesh warning was not fitted to, 21 runs, four of them more than 1e-2 off in the Nusselt number: how many come without a warning about the mesh | 0 | 0 |
| K3b | The same counting `W-MHD-ENTRY-MESH` alone, as first registered: **registered, not met** | 1 | 0 |
| K4 | Positions far apart against a march of about four times as many places: temperature; Nusselt number | ≤ 7.2e-5; ≤ 9.6e-5 | 2e-3; 5e-3 |
| K5 | Buoyant square, Ha 20 and 100: Nusselt number; axis velocity | ≤ 1.7e-4; ≤ 2.6e-4 | 1e-2 |
| K6 | Critical heating of the square, Ha 0 and 20; 1.02 of it refused, 0.98 and what the message admits solve | ≤ 7.9e-5; as registered | 1e-2 |
| K7 | A half and a quarter at 1.5 and 9 times the whole duct's value: refused, and 0.999 of what the message admits solves | as registered | as listed |
| K8 | Rate and gravity both reversed; one wall heated and one cooled, against the closed flow | 0; ≤ 5.7e-5 | 1e-9; 5e-3 |
| K9 | `W-MHD-NOT-DEVELOPED` in eleven documents | as registered | as listed |
| K10, K11 | Each warning on a document made for it, none on the examples; 28 refusals by code and path | as registered | as listed |
| K12 | The same documents in other units | 0 | 1e-12; 1e-9 |
| K13 | Every key and property changes a result or is refused | none ignored | none |
| K16 | The examples of `flow.mhd_duct2d` and `flow.mhd2d` as before | equal in every bit | equal |
| K17 | Heat balance over the sum of all heats | ≤ 4.4e-11 | 1e-9 |
| K14, K15 | Saved and run again; the kind stands in every list that names all kinds | as registered | as listed |
| K18 | Time added to the default tests | 47 to 56 s | 60 s |

**What K3b does not show.** Its wording was changed after the mesh warning had been fitted and before the 21 runs: a coarse mesh spoils the flow first, and then the layer warning of the flow comes. In all runs
in which `W-MHD-ENTRY-MESH` came, a layer warning came too, so K3b did not test it by itself; the fit did, on plates at Ha 0 and 20. The run that it misses alone is at Ha 50 on a uniform 10 mm mesh, 2.5 % off,
where one cell holds the whole Hartmann layer several times over.

Of the registered faults K2 does not notice when the heat of a group is counted for each of its walls, since a Nusselt number does not depend on the heat; K9 not that a missing number is taken as developed; and K3b not
that the mean cell stands in for the wall's. A test of its own covers each. K4, on the way, found that the solver gave a Nusselt number made of rounding where the liquid had reached the wall's temperature; that is corrected in the solver.

The code was then reviewed. The review found the refusal of a half section naming four times too much heating as admissible once the heating was past the half's own limit too; the number is now always that of the whole duct, and K7 was extended.

## Limits

- Constant properties, laminar flow, one direction of flow over the whole section for the entry. No turbulence.
- **No entry with buoyancy**, no inclined duct, no heating that changes along the duct: for that pass a function to
  [`solve_duct_heat_entry`](../galerkin/duct_heat.md#from-the-inlet-on) in Python.
- Whether a buoyant flow is steady is not looked at.
- No heat in [`flow.mhd3d`](mhd3d.md).
