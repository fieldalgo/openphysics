# Natural convection in 2D documents (`thermal.buoyant2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/buoyant_flow.md)

[Documentation home](../../README.md)

`thermal.buoyant2d` solves steady laminar natural convection. A fluid in material regions is moved by its own
buoyancy (Boussinesq), and solid regions conduct; the flow and the temperature are solved together, as one
system. The engine is [`galerkin.buoyant_flow`](../galerkin/buoyant_flow.md): Taylor–Hood flow on the fluid
regions, a P2 temperature on every region, Newton's method with gravity continuation. Fluid regions that share no
edge (two air gaps with a glass pane between them) are separate parts, each with its own pressure level.

The limits are the engine's: laminar, steady, Boussinesq (constant properties at the reference temperature), planar
2D. A document that asks for more is refused by name (see [Keys](#keys)).

Two examples:

- [`examples/simcase/buoyant_cavity.json`](../../../examples/simcase/buoyant_cavity.json): a square air cavity,
  50 mm, its left wall at 298.15 K and its right wall at 288.15 K, top and bottom insulated. Air's density,
  viscosity and specific heat come from physmat's dry air table at the reference temperature 293.15 K. The
  Rayleigh number on the width is about 1.3e5, and the Nusselt number is 4.90. 4 mm elements, a few seconds.
- [`examples/simcase/buoyant_double_glazing.json`](../../../examples/simcase/buoyant_double_glazing.json): two
  20 mm air gaps on either side of a 4 mm pane (physmat's fused silica), 100 mm tall, the indoor surface at
  293.15 K and the outdoor one at 273.15 K. About 10 K across each gap gives a Rayleigh number near 1e4 on its
  width, and the flow raises the heat through each gap to about 2.2 times conduction. A 12 mm gap (near 2e3) would
  be almost pure conduction. A few seconds.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/buoyant_double_glazing.json"))
s = result.summary()
s["inward_heat_rate_per_depth"]          # {"left": {"value": 2.77, "unit": "W/m"}, "right": ...}
s["nusselt_number_by_part"]              # per gap: Nusselt number and temperature difference
s["fluid_parts"]                         # [{"regions": ["inner_gap"], "enclosed": true, ...}, ...]
s["continuation"]                        # the gravity steps Newton took
```

## Keys

The geometry is a version 1 block with one `2d` component (planar, with a `depth`); region and boundary names are
those of the steady heat kinds. The fluid–solid border is a no-slip wall the kind adds by itself, named
`interface`; a document cannot use that name.

`materials.<m>`: a material that gives `dynamic_viscosity` is a fluid; every other material is a solid. A
material with `isobaric_expansion_coefficient` but no `dynamic_viscosity` is refused (`E-PROPERTY-MISSING`): a gas
whose viscosity was left out would conduct as a solid. A solid that gives `mass_density` or a heat capacity is
noted (`I-UNUSED-PROPERTY`): those are not read for a steady solid.

- A solid needs `thermal_conductivity`. It can be a local value or a physmat material by name
  (`"physmat:fused_silica"`); a constant library value is taken at physmat's own temperature, and an
  `I-LIBRARY-TEMPERATURE` note says so when that is more than 1 K from the reference temperature.
- A fluid needs `mass_density`, `dynamic_viscosity`, `thermal_conductivity`, `isobaric_expansion_coefficient`
  (beta = −(1/rho) drho/dT at constant pressure), and either `volumetric_heat_capacity` (rho c_p) or
  `specific_heat_capacity` (c_p, multiplied by `mass_density`). The table rule:
  - `mass_density`, `dynamic_viscosity` and `specific_heat_capacity` may name a physmat temperature table
    (`"physmat:dry_air_vs_temperature"`, `"physmat:liquid_water_vs_temperature"`). The table is evaluated at the
    reference temperature, linear between its points and never extrapolated. A reference temperature outside the
    table is refused (`E-OUTSIDE-VALID`), naming the table's range.
  - Every value taken, and the temperature it holds at, is in the summary's `material_values`.
- The expansion coefficient is always a number. physmat gives none for a fluid, and 1/T_ref is never assumed.
  Without it the run is refused (`E-PROPERTY-MISSING`), and the message gives the number to write for an ideal gas
  at the document's reference temperature (for example 0.00341122 1/K at 293.15 K).
- `linear_expansion_coefficient` on a fluid, and `volumetric_expansion_coefficient` (a solid's cubic expansion,
  which no physics reads) on any material, are refused, naming `isobaric_expansion_coefficient`.

`physics.<n>`:

| Key | Meaning |
|---|---|
| `type` | `thermal.buoyant2d` |
| `reference_temperature` | required, no default: T_ref of the buoyancy rho beta (T − T_ref) g and of the fluid properties |
| `gravitational_acceleration` | required, no default: `[x, y]` in m/s², such as `["0 m/s^2", "-9.80665 m/s^2"]` |
| `flow.prescribed_velocity` | `{boundary: [x, y]}`; a wall is `[0, 0] m/s`, and an inlet may be a [profile](flow2d.md#velocity-profiles). Every border of the fluid other than the fluid–solid interface needs a wall here or an open boundary in `flow.traction`; a fluid bounded by solids only (a cavity in a hollow brick) takes an empty map `{}`; a border with neither is refused by name (`E-KEY-MISSING`), never open by default |
| `flow.traction` | `{boundary: [x, y]}`, an open boundary (a zero traction is open) |
| `flow.body_force_density` | `[x, y]` in N/m³, a force besides the buoyancy |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | as a steady heat region document |
| `stabilization` | `"supg"` (default) or `"none"` |
| `load_step_count` | the largest number of gravity steps (default 8: Newton at full gravity first, then g/2^(n−1) … g) |
| `iteration_limit` | Newton iterations per gravity step (default 30) |

Refused by name (`E-CONTRACT`): `element_order` (the temperature is P2), `flow.model`, `radiation`,
`enclosure_radiation`, `natural_convection`, `turbulence`, `initial_temperature`, and material keys on the entry.

<a id="adjacent-walls"></a>Adjacent walls at different temperatures (`left` at 298.15 K and `bottom` at 288.15 K) are refused
(`E-CONTRACT`, "conflicting corner temperatures"): the corner point would hold two temperatures.

Two names on the same mesh edges (a side and a selection of it) are refused (`E-CONTRACT`), naming both:
two velocities or a velocity and a traction; two temperatures; a flux or a convection on a fixed-temperature
edge; two fluxes or two convections. A flux and a convection on one edge add, as in a steady heat document.

## Open boundaries and the reference temperature

A traction is the reduced pressure: the hydrostatic rho g · x at `reference_temperature` is left out of it. A
traction on an open boundary therefore says that the fluid outside is at `reference_temperature`. When the open
edges of a fluid part span a height dh along g, the outside fluid at its own temperature T_in has a hydrostatic
pressure difference rho beta (T_ref − T_in) |g| dh across them that the document does not give, and the flow is
wrong without any sign in the solve. This holds for two openings at different heights (the ends of a vertical
channel) and for one opening in a vertical face (the outlet of a horizontal channel).

An air channel 10 × 200 mm, open at the bottom and the top with zero tractions, 50 W/m² into both walls, air
entering at the bottom at 293.15 K, constant properties, 2 mm cells:

| `reference_temperature` | air flow | hottest air | missing pressure |
|---|---|---|---|
| 293.15 K | 1.1864e-3 m²/s | 311.6 K | 0 |
| 303.15 K | 0.6104e-3 m²/s | 324.6 K | 0.0806 Pa |

Taking T_ref at the film temperature, as textbooks advise for properties, halves the flow here.

**The rule for open channels.** `reference_temperature` is the temperature of the fluid outside, the fluid that
enters. The properties are given as numbers at the film temperature. The two collide for a physmat table: a table
is read at `reference_temperature`, so one key cannot be read at the film temperature as well. Read
`mass_density`, `dynamic_viscosity` and `specific_heat_capacity` from the table at the film temperature and write
them as numbers; `isobaric_expansion_coefficient` is a number anyway (1/T at the film temperature for an ideal
gas). A closed cavity is not affected: there T_ref changes only the pressure.

**`W-OPEN-REFERENCE`.** The run judges this on the solved flow, so an opening's direction need not be known
beforehand:

- dh is the highest minus the lowest point of all open (traction) edges of the fluid part, along g; open edges
  at one height in horizontal faces are quiet (T_ref then shifts only the pressure: two openings in the top of a
  box give the same flow at 293.15 K and 298.15 K to round-off).
- T_in is the outside fluid's temperature, since its weight is what is missing. In this order: the
  `prescribed_temperature` of the open edges where fluid enters (inflow-weighted); else that of the open edges
  whatever the direction (length-weighted: the air falls in through an open top while the bottom states the
  outside temperature); else that of the inlets with a prescribed velocity where fluid enters (inflow-weighted: the
  horizontal channel below); else the temperature of all the fluid that entered in the solution, and the message
  says to run again after the change. A fan blowing air at 350 K into a box whose openings state 293.15 K is advised
  293.15 K. An edge counts as entering once its inflow exceeds 1e-9 of the largest boundary throughput, the rule of
  `W-BACKFLOW-TEMPERATURE`.
- Openings that state temperatures differing by more than 1 % of the solved range (a warm room on one side, cold
  air on the other) have no single right reference temperature, and a mean is right for neither: the message says
  so and advises no `reference_temperature`. Where every opening is flat across g, it gives a traction per opening,
  taking each opening's outside fluid at its own temperature up to the height of the highest.
- It warns when the missing pressure exceeds 1 % of rho beta (T_max − T_min) |g| dh, the buoyancy of the part's
  solved temperature range. Where every opening is flat across g, the pressure the document's tractions already
  put between the openings counts against it; a traction difference with the fluid entering at T_ref drives the
  flow on purpose and is not judged.
- The message gives the missing pressure in Pa and what to write: `physics.<n>.reference_temperature` set to
  T_in (this also moves the temperature at which a physmat table is read, so give the properties as numbers).
  Where every opening is straight and perpendicular to g, it also gives the other fix written out, a traction on
  each lower opening, `physics.<n>.flow.traction.<name>: ["0 Pa", "0.0805554535218 Pa"]` for the channel above
  (−p n with n outward). An opening with height needs a pressure that varies along it, which one traction value
  cannot give, so only the first fix is offered there. The pressure is never added by the run.
- With a fan's pressure in the document (tractions that differ between the openings), the message states the
  column by itself, with the document's own pressure difference beside it, and the traction fix is the traction
  given plus the column, so the fan is kept: the short channel cooled with 5 W/m², 293.15 K at both ends, T_ref
  295.15 K and ±0.002 Pa on the bottom gives the flow of T_ref 293.15 K to 1e-10 with either fix (written in place
  of the fan, the column gave the flow without a fan for both signs). A document whose tractions already hold the
  column plus a fan's pressure is right as it is and can accept the warning; do not add it again: the run cannot
  tell the two apart, and after the traction fix it warns again with the same advice, which would add the column a
  second time.
- The summary keeps the numbers whether it warns or not: `open_boundary_reference`.
- Openings that are not flat across g get no credit for a column their tractions hold (one traction value cannot
  hold it along an opening with height), so such a document is warned all the same.
- A wrong reference can stop the solve before any warning: a room 60 × 100 mm with a low and a high side vent at
  293.15 K and a floor at 20 W/m², 5 mm cells, runs at T_ref 293.15 K and stops at 303.15 K at 0 g. Where the open
  boundaries span a height and those with a prescribed temperature state one other than `reference_temperature`,
  `E-CONTINUATION-STOPPED` (and `E-STEP-STOPPED` in time) is at `physics.<n>.reference_temperature` and names it
  first, with the missing column, before any other advice.
- The traction fix can stop where the reference fix runs: the channel above, 50 mm tall on 2.5 mm, at 303.15 K
  with the column (0.0201 Pa) as a traction does not start, although T_ref 293.15 K runs. The continuation ramps
  gravity but not the traction, so at its first fractions of g the traction is out of proportion. Prefer the
  reference fix.

Not judged: an opening through which nothing enters (an outlet only; its outside temperature is not in the
document), an outside fluid that is stratified, and fluid that enters at several temperatures (the mean is
advised, and no single reference temperature is exact).

## Diagnostics and errors

| Code | When |
|---|---|
| `I-CONTINUATION` | Newton did not converge at full gravity at once, so gravity was ramped; the message lists the steps (fraction of g, iterations, residual) |
| `W-NON-BOUSSINESQ` | beta · max\|T − T_ref\| over the fluid exceeds 0.1 (the engine's warning). For a gas between closed walls the message names [`thermal.low_mach_buoyant2d`](low_mach_buoyant_flow.md), which solves the case with the density of an ideal gas |
| `W-TURBULENCE-LIKELY` | a fluid region's Rayleigh estimate exceeds 1e8 (the engine's warning) |
| `W-REST-ABOVE-ONSET` | a fluid region heated from below is at rest although its Rayleigh estimate is above onset (1708): Newton found the usually unstable rest state. A document has no initial state, so no document key reaches the convective state (a 1% tilt of gravity stays at rest); the message names the Python route: `galerkin.buoyant_flow.solve_buoyant_flow` with a body force of one roll, then `initial=` |
| `W-ROUNDING-RESOLUTION` | the temperature differences are below the rounding of temperatures at their absolute level (from about 1e-7 K between walls at 300 K): the velocity can be wrong by at least about eps T0 / dT, with or without convection (measured on a side-heated air square; more with a wall heat flux or a volume source); at `prescribed_temperature` |
| `W-BACKFLOW-TEMPERATURE` | fluid enters through a boundary without a prescribed temperature: it brings what the natural condition gives, not `reference_temperature`. Judged on the names with a flow condition (a traction or a prescribed velocity), on their edges that no prescribed temperature covers: a geometry side around a fan's inlet or around two openings is judged through those selections |
| `W-INLET-TEMPERATURE`, `W-INLET-CONDUCTION` | an inlet beside a solid brings fluid at another temperature than the written one; an inlet's temperature conducts much of the heat, through a solid it also holds or upstream through the fluid. The rules, limits and remedies of [`thermal.conjugate2d`](conjugate_heat.md#inlets): an inlet on the fluid alone does not hold the points it shares with a solid. At `physics.<n>.prescribed_temperature.<name>` |
| `W-OPEN-REFERENCE` | the open boundaries of a fluid part span a height along g and the fluid enters at a temperature other than `reference_temperature`: the outside fluid's hydrostatic pressure difference between them is missing. The message gives it in Pa and the fix to write ([open boundaries](#open-boundaries-and-the-reference-temperature)); at `physics.<n>.reference_temperature` |
| `W-PRESCRIBED-FLOW` | the solved flow rate through an inlet is more than 1 % off that of its `prescribed_velocity`: its end points keep the velocity of a wall or a solid, and it has too few elements to make up for it (one element across a duct between two solids loses a third); use a smaller `mesh.element_size`. At `physics.<n>.flow.prescribed_velocity.<name>` |
| `W-ENERGY-BALANCE` | the relative energy balance exceeds 1e-2: a mesh far too coarse |
| `W-TEMPERATURE-OUTSIDE-DATA` | the temperature leaves the range of the prescribed and ambient ones by more than 1 % of its range without a source for it: a layer is not resolved (the engine's warning) |
| `I-LIBRARY-TEMPERATURE` | a constant physmat value holds more than 1 K from the reference temperature |
| `W-BUOYANT-ENGINE` | another warning of the engine, whose first words have no code here: its text is in the message, at `physics.<n>`; the run succeeds |
| `E-CONTINUATION-STOPPED` | no path reached full gravity. The message gives the largest fraction of g reached, the last residual and, with several fluid parts, the part with the largest residual; the error carries `fraction`, `residual` and `steps`. When fluid enters, at the engine's last iterate, through a border of the fluid without a prescribed temperature (by the rule of `W-BACKFLOW-TEMPERATURE`), the message names that border as the likely cause and advises a `prescribed_temperature` there or a reversed flow, instead of more steps or iterations (a through-flow reversed to enter by its open top stops; with 300 K on the top it solves). No result is written |

Each engine warning maps to exactly one code by its first words; a warning whose first words have no code of their own is kept as `W-BUOYANT-ENGINE` with the engine's text, never dropped.

## Results

The arrays are those of [`thermal.conjugate2d`](conjugate_heat.md) (node coordinates, triangles, regions, the P2
temperature with its edges, heat flux, cell Peclet number, the flow sub-mesh and its velocity and pressure), plus
`flow_node_part`, the fluid part of each flow node.

The summary holds:

- the heat entering through each boundary (`inward_heat_rate_per_depth`), `relative_energy_balance` and
  `temperature_agreement`;
- the heat carried by the fluid across each of its borders (`outward_enthalpy_flow_per_depth`, the integral of
  rho c_p T u·n, as in `thermal.conjugate2d`), `volumetric_flow_rate_per_depth`, `prescribed_flow` (the `requested` and
  the `actual` outward flow rate of each name whose prescribed velocity has a net flow, as in
  [`flow.stokes2d`](flow2d.md)), and `energy_balance` (source,
  conductive heat in, enthalpy out). With an open side, the inward heat rates do not sum to zero: the
  difference leaves with the fluid. On the cavity with an open top, in minus out is 7e-2, 7e-3 and 1.4e-4 of
  the heat in at 12.5, 6.25 and 3.125 mm;
- `open_boundary_reference`, per fluid part whose open edges span a height along g and take fluid in: the open
  boundaries, `entering_through`, `entering_temperature_from` (`source`: `opening_inflow`, `opening`, `inlet` or
  `solution`, and the boundaries), `outside_temperatures`, `several_outside_temperatures`, `entering_temperature`, `height_difference`,
  `missing_pressure_difference`, `share_of_buoyancy`, `warned` and `traction_alternative` (null where no traction
  can hold it), the numbers of `W-OPEN-REFERENCE`;
- `rayleigh_number` per fluid region, the engine's estimate g beta dT L³ / (nu alpha), with dT the region's
  temperature range and L its extent along g (its height when g is vertical, not a gap's width);
- `nusselt_number_by_part`, for layers in series across g between a hot and a cold prescribed-temperature wall:
  for each enclosed part that is a full-height layer, the heat through the unit over the conduction k ΔT H / w
  across that part (e the direction across g, w the part's width along e, H its height along g, ΔT between its two
  sides across e). It is computed only where that layout holds: the hot and cold walls must be the domain's two
  sides across g, each temperature covering its whole side, and all the heat must go from the hot wall to the
  cold one: no heat source, inward heat flux or convection anywhere, and the hot wall's intake and the cold
  wall's release within 1 % of each other. A part that is not a full-height layer, an open part, or a fluid
  heated from below is left out, and so is every part when heat enters or leaves elsewhere;
  `nusselt_number_note` says why;
- `fluid_parts` (regions, flow nodes, enclosed), `continuation` (every gravity step tried), `material_values`;
- `pressure_note`. Each enclosed part's pressure has zero mean over that part, its own zero, so the pressure levels
  of two enclosed parts cannot be compared. A part with an open boundary is not shifted. The hydrostatic
  rho g · x at T_ref is not included.

A fluid region whose walls are all at one temperature, or that has no temperature difference, has no flow. The
summary then shows a maximum speed of zero to round-off, a Rayleigh estimate of 0 for that region, and no Nusselt number (no heat
crosses; `nusselt_number_note` says so).

## Validation

[Published problems as documents](published_problems.md) compares this page's documents with published values.

`tests/simcase/test_buoyant_flow_documents.py` holds the checks, registered before the code (2026-12-23, with two
amendments the same day). Measured on Linux, 2026-12-23.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| S1 | the cavity example against a direct `solve_buoyant_flow` call on the run's mesh, inputs taken by the test from physmat | u, p, T and the continuation record bit for bit | equal (SUPG; without stabilization in the slow set) |
| S2 | the cavity in SI against the engine's nondimensional cavity at the same Ra (1.31e5) and Pr, on the run's mesh scaled by 1/L | u, T and the pressure itself, scaled, ≤ 1e-9 of the range | u 4.6e-15, p 3.0e-14, T 9.0e-15 |
| S3 | the values taken from physmat | equal to physmat's own table at T_ref to 1e-15; outside the table refused; a constant equal to physmat's; other kinds still refuse a table of these properties | as required |
| S4 | refusals by name: missing T_ref, gravity or beta; beta from physmat; a fluid's linear expansion; `element_order`, `flow.model`, radiation, turbulence; `load_step_count` 0; fluid parts touching at a point | each code at its path; the beta message names the ideal-gas number | as required |
| S5 | the codes: ten times the cavity's gravity (needs continuation); beta dT 0.25; a stable stratification with a Rayleigh estimate of 2e8 (16 × 16); `load_step_count` 1 with `iteration_limit` 2 | each code exactly where the engine warns or stops | as required; the stopped run reports fraction 0 |
| S6 | the double glazing | two enclosed parts; hot = cold within the run's balance; each part's mean pressure ≤ 1e-12 of its range | hot 2.7708 W/m, cold 2.7701 W/m, balance 2.6e-4; Nu 2.16 per gap |
| S7 | the saved results of both examples | registry quantities or structural arrays; the examples run in the smoke test | as required |
| Injections | (a) T_ref = 0 passed to the engine; (b) gravity flipped; (c) tables at 300 K; (d) the two warning codes swapped; (e) beta read as ppm/K | each caught | (a) S2 pressure 1.0e2, while u and T do not move (3e-14): only the pressure sees T_ref in a closed cavity; (b) S2 1.0; (c) S3 2.3e-2; (d) S5; (e) S2 0.7 |
| Open boundaries | `tests/simcase/test_buoyant_open_reference.py`: the vertical channel above at 303.15 K; the same with gravity reversed (air in through the top); 293.15 K stated on the bottom and 300.15 K on the top (no single reference advised); a fan blowing 350 K air into a box whose openings state 293.15 K (293.15 K advised); a 60 × 10 mm horizontal channel, air in at 20 mm/s and 293.15 K, the right side open, the floor heated with 5 W/m², 1 mm cells; quiet cases: two openings in the top face of a box, inflow at T_ref, a mismatch of 0.05 K, every shipped buoyant example. These run with the slow tests; added afterwards (not registered), the default run checks the warning and the quiet cases on the channel 50 mm tall on 2.5 mm, the horizontal channel on 2 mm and one solve of the box, in about 30 s | the warning where fluid enters away from T_ref; either advised fix returns the flow at T_ref = T_in to 1e-10 relative; the missing pressure that of the document's numbers to 1e-9; no warning in the quiet cases | vertical channel: missing 0.0805555 Pa; flow 0.6104e-3 m²/s at 303.15 K against 1.1864e-3; fix (b) against fix (a) 2.8e-13, reversed 2.8e-13; horizontal channel: largest speed 0.0311 m/s at 293.15 K (quiet) and 0.0526 at 303.15 K (warns); fan box: 293.15 K advised; two temperatures: a traction only; two top openings: flows agree to 8.2e-16; the quiet cases quiet (measured on Linux, single thread, 2026-12-24) |
| Review | a net flux into an enclosed fluid; a boundary with a temperature and a flux; a fluid heated from below at rest above onset; fluid entering through an open top without a temperature | refused (`E-CONTRACT`, naming the flux); refused; `W-REST-ABOVE-ONSET`; `W-BACKFLOW-TEMPERATURE` | as required |

Notes:

- The continuation keys are `load_step_count` and `iteration_limit`, the registry's names for the engine's
  `continuation_steps` and `newton_iterations`.
- Both examples converge at full gravity at once, so they carry no `I-CONTINUATION`.

## Limits

- The engine's: steady and laminar, Boussinesq with constant properties at the reference temperature, Taylor–Hood's
  divergence term in the energy balance, the spurious flow of a fluid at rest on a coarse mesh (see
  [buoyant flow in 2D](../galerkin/buoyant_flow.md#limits)).
- With open boundaries, the reference temperature is the entering fluid's temperature (see
  [open boundaries](#open-boundaries-and-the-reference-temperature)); a physmat table is then read there, not at
  the film temperature.
- Fluid properties are taken at the reference temperature only. A temperature-dependent viscosity or conductivity
  across the flow is not modelled.
- A thermal conductivity cannot name a physmat fluid table: physmat gives none for air or water.
- Headless: Python and the CLI only.
