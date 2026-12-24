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
noted (`I-UNUSED-PROPERTY`): those are not read for a steady solid. The material is named on the region (`"background":
{"material": "air"}`, a feature's `"material": "physmat:fused_silica"`); `materials` holds local records only, so
`"materials": {"copper": "physmat:copper"}` is refused (`E-VALUE-FORM`), naming the region's `material`.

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
  Without it the run is refused (`E-PROPERTY-MISSING`), and the message says what to write. physmat's records state
  no phase, so the kind tells a liquid from a gas by its density at the reference temperature: above 30 kg/m³ it is
  a liquid's (the densest gases at 1 atm are near 12 kg/m³, the lightest liquid, hydrogen at 20 K, is 71 kg/m³).
  For a gas the message gives the ideal gas's 1/T_ref (0.00341122 1/K at 293.15 K). For a liquid whose
  `mass_density` is a physmat table it gives −(1/rho) drho/dT of that table at the reference temperature (the
  central difference of its points, linear between them: 2.05e-4 1/K for `physmat:liquid_water_vs_temperature` at
  293.15 K); for a liquid of a document density it says to take the value from a density table of the liquid.
- A fluid with a liquid's density whose expansion coefficient is 1/T_ref (to 1e-3) is warned
  (`W-IDEAL-GAS-EXPANSION`): a liquid expands far less, so the buoyancy and the speeds would be several times too
  large (0.00341122 1/K is about 17 times the 2.05e-4 1/K of water at 293.15 K). A gas compressed above 30 kg/m³ gets the
  warning too; acknowledge it when 1/T_ref is meant.
- `linear_expansion_coefficient` on a fluid, and `volumetric_expansion_coefficient` (a solid's cubic expansion,
  which no physics reads) on any material, are refused, naming `isobaric_expansion_coefficient`.

`physics.<n>`:

| Key | Meaning |
|---|---|
| `type` | `thermal.buoyant2d` |
| `reference_temperature` | required, no default: T_ref of the buoyancy rho beta (T − T_ref) g and of the fluid properties |
| `gravitational_acceleration` | required, no default: `[x, y]` in m/s², such as `["0 m/s^2", "-9.80665 m/s^2"]` |
| `flow.prescribed_velocity` | `{boundary: [x, y]}`; a wall is `[0, 0] m/s`. Every border of the fluid other than the fluid–solid interface needs a wall here or an open boundary in `flow.traction`; a fluid bounded by solids only (a cavity in a hollow brick) takes an empty map `{}`; a border with neither is refused by name (`E-KEY-MISSING`), never open by default |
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

<a id="checked-after-meshing"></a>Some checks need the mesh, so `simcase validate` passes them and `run` refuses them
after meshing and before the solve, each with its path and code as a refusal of validate has them: a heat or flow
boundary name with no exterior mesh edge, flow data on a boundary that borders solids only, and a
`heat_source_density` region not in the mesh (`E-SELECTION-UNKNOWN`); a border of the fluid without a flow
condition (`E-KEY-MISSING`); two names on the same mesh edges (`E-CONTRACT`); and the engine's own refusals
(`E-CONTRACT` at `physics.<n>`).

## Diagnostics and errors

| Code | When |
|---|---|
| `I-CONTINUATION` | Newton did not converge at full gravity at once, so gravity was ramped; the message lists the steps (fraction of g, iterations, residual) |
| `W-NON-BOUSSINESQ` | beta · max\|T − T_ref\| over the fluid exceeds 0.1 (the engine's warning) |
| `W-TURBULENCE-LIKELY` | a fluid region's Rayleigh estimate exceeds 1e8 (the engine's warning) |
| `W-REST-ABOVE-ONSET` | a fluid region heated from below is at rest although its Rayleigh estimate is above onset (1708): Newton found the usually unstable rest state. A document has no initial state, so no document key reaches the convective state (a 1% tilt of gravity stays at rest); the message names the Python route: `galerkin.buoyant_flow.solve_buoyant_flow` with a body force of one roll, then `initial=` |
| `W-ROUNDING-RESOLUTION` | the temperature differences are below the rounding of temperatures at their absolute level (from about 1e-7 K between walls at 300 K): the velocity can be wrong by at least about eps T0 / dT, with or without convection (measured on a side-heated air square; more with a wall heat flux or a volume source); at `prescribed_temperature` |
| `W-BACKFLOW-TEMPERATURE` | fluid enters through a boundary without a prescribed temperature: it brings what the natural condition gives, not `reference_temperature` |
| `W-PRESCRIBED-FLOW` | the solved flow rate through an inlet is more than 1 % off that of its `prescribed_velocity`: its end points keep the velocity of a wall or a solid, and it has too few elements to make up for it (one element across a duct between two solids loses a third); use a smaller `mesh.element_size`. At `physics.<n>.flow.prescribed_velocity.<name>` |
| `W-ENERGY-BALANCE` | the relative energy balance exceeds 1e-2: a mesh far too coarse |
| `I-LIBRARY-TEMPERATURE` | a constant physmat value holds more than 1 K from the reference temperature |
| `W-IDEAL-GAS-EXPANSION` | a fluid with a liquid's density (above 30 kg/m³ at the reference temperature) whose `isobaric_expansion_coefficient` is the ideal gas's 1/T_ref, to 1e-3; at `materials.<m>.isobaric_expansion_coefficient`, given by validate and run |
| `W-BUOYANT-ENGINE` | another warning of the engine, whose first words have no code here: its text is in the message, at `physics.<n>`; the run succeeds |
| `E-CONTINUATION-STOPPED` | no path reached full gravity. The message gives the largest fraction of g reached, the last residual and, with several fluid parts, the part with the largest residual; the error carries `fraction`, `residual` and `steps`. When fluid enters, at the engine's last iterate, through a border of the fluid without a prescribed temperature (by the rule of `W-BACKFLOW-TEMPERATURE`), the message names that border as the likely cause and advises a `prescribed_temperature` there or a reversed flow, instead of more steps or iterations (a through-flow reversed to enter by its open top stops; with 300 K on the top it solves). The engine's advice, which names its own keywords (`continuation_steps`, `newton_iterations`, `initial=`), is replaced by the document's (`load_step_count`, `iteration_limit`). No result is written |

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
| Review | a net flux into an enclosed fluid; a boundary with a temperature and a flux; a fluid heated from below at rest above onset; fluid entering through an open top without a temperature | refused (`E-CONTRACT`, naming the flux); refused; `W-REST-ABOVE-ONSET`; `W-BACKFLOW-TEMPERATURE` | as required |

Notes:

- The continuation keys are `load_step_count` and `iteration_limit`, the registry's names for the engine's
  `continuation_steps` and `newton_iterations`.
- Both examples converge at full gravity at once, so they carry no `I-CONTINUATION`.

## Limits

- The engine's: steady and laminar, Boussinesq with constant properties at the reference temperature, Taylor–Hood's
  divergence term in the energy balance, the spurious flow of a fluid at rest on a coarse mesh (see
  [buoyant flow in 2D](../galerkin/buoyant_flow.md#limits)).
- Fluid properties are taken at the reference temperature only. A temperature-dependent viscosity or conductivity
  across the flow is not modelled.
- A thermal conductivity cannot name a physmat fluid table: physmat gives none for air or water.
- Headless: Python and the CLI only.
