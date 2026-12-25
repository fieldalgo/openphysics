# Natural convection of a gas with large temperature differences (`thermal.low_mach_buoyant2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/low_mach_buoyant_flow.md)

[Documentation home](../../README.md)

`thermal.low_mach_buoyant2d` solves steady laminar natural convection of an ideal gas in closed regions, with heat conduction in
the solids around it. The density is rho = P / (R T) at every point, so the temperatures may differ by hundreds of kelvin, where
[`thermal.buoyant2d`](buoyant_flow.md) (Boussinesq) warns `W-NON-BOUSSINESQ`. P is the thermodynamic pressure: absolute, uniform
over each closed part, and fixed by the mass of gas sealed in it. The run therefore also answers what pressure a sealed gap reaches.
The engine is [`galerkin.low_mach_buoyant_flow`](../galerkin/low_mach_buoyant_flow.md); geometry, mesh, walls, heat keys and solids
are those of `thermal.buoyant2d`.

Which kind to use: while the gas stays within about 30 K of a reference temperature near room temperature, `thermal.buoyant2d`; it
also takes liquids and open boundaries. Beyond that, for a gas in a closed space, this kind.

[`examples/simcase/low_mach_hot_wall_gap.json`](../../../examples/simcase/low_mach_hot_wall_gap.json): air sealed at 20 °C and
1 atm in a 20 mm gap, 40 mm tall, between a 500 K wall and a 3 mm glass pane held at 300 K outside. The gas reaches 137 kPa absolute and
carries 52 W per metre of depth. About 20 s.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/low_mach_hot_wall_gap.json"))
part = result.summary()["gas_parts"][0]
part["thermodynamic_pressure"]           # {"value": 136850.5, "unit": "Pa"}: absolute
part["pressure_change_from_fill"]        # {"value": 35525.5, "unit": "Pa"}: what a gauge outside at the fill pressure would show
part["radiation_left_out"]               # how much heat the run leaves out (see below)
```

## Keys

`materials.<m>`: a material that gives `dynamic_viscosity` is the gas; the others are solids and need one constant
`thermal_conductivity`. The gas gives:

| Key | Meaning |
|---|---|
| `dynamic_viscosity` | a value; a physmat table (`"physmat:dry_air_vs_temperature"`); or Sutherland's law (below). A table or law is evaluated at the solved temperature at every point, not at a reference |
| `specific_gas_constant` | R in J/(kg K), per kilogram: 287 for air, 2077 for helium |
| `specific_heat_capacity` | one constant value c_p. c_p and R that no ideal gas has together (c_p / (c_p − R) above 5/3) are refused (`E-DOMAIN`): most often a molar gas constant |
| `prandtl_number` | k = mu c_p / Pr, which follows the viscosity; 0.71 for air. Either this |
| `thermal_conductivity` | or one constant value |

`mass_density`, `volumetric_heat_capacity` and `isobaric_expansion_coefficient` on the gas are refused by name: the ideal gas gives them.

```json
"dynamic_viscosity": {"model": "sutherland", "reference_value": "1.68e-5 Pa s", "reference_temperature": "273 K",
                      "sutherland_temperature": "110.5 K", "temperature_range": ["200 K", "1000 K"]}
```

mu(T) = mu_0 (T/T_0)^(3/2) (T_0 + S)/(T + S). A table and a law are never extrapolated: a prescribed temperature outside the range is
refused (`E-OUTSIDE-VALID`).

`physics.<n>`:

| Key | Meaning |
|---|---|
| `type` | `thermal.low_mach_buoyant2d` |
| `fill_absolute_pressure`, `fill_temperature` | the state in which the gas was sealed, such as `"1 atm"` and `"20 degC"`. Both required for a sealed enclosure; nothing is assumed. Every closed part is filled at this state |
| `thermodynamic_pressure`, `reference_temperature` | instead of the fill state, for an enclosure vented by a small hole: the pressure is given, and the mass follows |
| `gravitational_acceleration` | required: `[x, y]` in m/s² |
| `flow.prescribed_velocity` | `{boundary: [0, 0] m/s}` for every outer border of the gas. A lid may move along itself; a velocity through a border is refused |
| `flow.body_force_density`, `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | as `thermal.buoyant2d` |
| `stabilization`, `load_step_count`, `iteration_limit` | as `thermal.buoyant2d` |

`flow.traction` is refused: every part of the gas is closed here.

The pressures are absolute. A gauge pressure written here by mistake is a wrong mass of gas: `"0.2 bar"` in place of `"1.2 bar"` draws
`W-MAGNITUDE` (outside 50 to 150 kPa), but `"1 bar"` gauge, which is 2 bar absolute, draws nothing. A fill that really lies outside that range
is written as `{"value": "70 bar", "accept": {"W-MAGNITUDE": "helium vessel"}}`.

## Results

The arrays are those of `thermal.buoyant2d` and `mass_density` (kg/m³) on the points of the velocity. The field `pressure` is the hydrodynamic
pressure, with zero mean over each part; it is a few pascals and is not the pressure on the walls of the box. The summary holds, besides the
heat rates, temperatures, energy balance and Rayleigh numbers:

- `gas_parts`, one entry for each closed part: `thermodynamic_pressure` (absolute), `pressure_change_from_fill`, `mass_per_depth` and
  `fill_mass_per_depth`, the smallest and largest density, `maximum_mach_number`, `hydrostatic_pressure_ratio` and `radiation_left_out`;
- `dynamic_viscosity_range` and `thermal_conductivity_range` over the solved temperatures;
- `rayleigh_number`, the engine's estimate from the height of the part along gravity and its temperature range.

There is no Nusselt number: with a conductivity that varies across the gap, it needs a reference state that is yours to choose.

<a id="radiation"></a>**Radiation is not in the result, and at these temperatures it is often larger than what the gas carries.** Every run whose
gas has a temperature difference says so (`I-RADIATION-LEFT-OUT`), with three numbers of each part:

- `black_wall_heat_flux`: sigma (T_hot⁴ − T_cold⁴) at the extreme wall temperatures; 992 W/m² between 400 and 300 K, where conduction over a
  10 mm gap carries about 260 W/m²;
- `largest_heat_rate_per_depth`: the integral of sigma (T⁴ − T_cold⁴) over all walls of the part, more than any exchange through a clear gas
  can carry;
- `heat_rate_taken_from_walls_per_depth`: what the gas takes from the walls in this solution.

Low-emissivity walls (polished metal, coated glass) make radiation small. The kind does not couple it.

## Diagnostics and errors

| Code | When |
|---|---|
| `W-LOW-MACH-HEAT-BALANCE` | the heat crossing the boundary misses more than 1e-3 of the largest heat term: the mesh is too coarse, and the pressure carries an error of that size too |
| `W-LOW-MACH-GAS-DENSITY` | P / (R T) at the fill state is outside 0.01 to 100 kg/m³: check the units of the pressure and of the gas constant, or whether the fluid is a gas |
| `W-LOW-MACH-RANGE` | (T_hot − T_cold) / (T_hot + T_cold) of a part is above 0.6, the largest compared with published solutions |
| `W-LOW-MACH-HYDROSTATIC` | the weight of the gas changes its pressure by more than 1 % over the height of a part (about 85 m of air at room temperature) |
| `W-LOW-MACH-SPEED` | the largest Mach number is above 0.1 |
| `W-TEMPERATURE-OUTSIDE-DATA` | the gas or a solid is hotter or colder than every prescribed and ambient temperature by more than 1 % of their range, and no source allows it: the mesh does not resolve a layer. The heat balance can close all the same (a 40 mm square between 500 and 300 K at `element_size` 12 mm and `stabilization` `none` has a point at 287 K) |
| `I-LIBRARY-TEMPERATURE` | the constant conductivity of a library solid holds at a temperature more than 1 K from some temperature of that solid in the solution; the text gives both |
| `I-RADIATION-LEFT-OUT` | [radiation](#radiation) between walls at different temperatures is not in the result |
| `W-TURBULENCE-LIKELY`, `W-REST-ABOVE-ONSET`, `W-ROUNDING-RESOLUTION`, `W-CONVECTION-CORNER`, `W-BUOYANT-ENGINE`, `I-CONTINUATION`, `E-CONTINUATION-STOPPED` | as [`thermal.buoyant2d`](buoyant_flow.md#diagnostics-and-errors) |

`I-CONTINUATION` is common here: at large temperature differences Newton's method often needs the gravity steps. It is no defect of the result.

## Limits

Steady, laminar, planar 2D, closed parts. No radiation, no open boundary, no change in time, no heat capacity or solid conductivity that
varies with temperature. From 300 to 800 K the heat capacity of air rises by about 9 %; take its value near the mean temperature.

## Validation

| Case | Reference | Result |
|---|---|---|
| the document against the engine on the same mesh: a gas beside a solid, and two parts with a pane | the same fields, bit for bit | equal: velocity, pressure, temperature, density, P and mass |
| published cavity, Ra 1e6, (T_hot − T_cold)/(T_hot + T_cold) = 0.6, Sutherland viscosity (Le Quéré et al. 2005, ESAIM: M2AN 39(3), 609–616, case T2) | Nu 8.6866, P/P_0 0.924487 | Nu within 1e-4 on both walls and P/P_0 within 4e-5, on 12,936 triangles (elements L/200 at the two walls, at most L/40); slow test, 12 min |
| square cavity, Ra 1e4, temperature ratio 0.005, against `thermal.buoyant2d` on the same mesh | Nu within 1e-4, velocity within 1 % | 6e-6 and 0.24 % |
| no gravity, 10 mm gap, 400 and 300 K | P = P_fill (T_h − T_c) / (T_fill ln(T_h/T_c)); mass | within 1e-6; within 1e-12 |
| no gravity, two gaps and a 2 mm pane | wall temperatures of the three resistances in series; the pressure of each gap | within 1e-6 |
| helium cavity, Ra 1e6, 1523 and 773 K, 7 MPa, Pr 0.71, against another code (Martineau et al. 2009, INL/EXT-09-15333, tables 6 and 7); run once, not in the tests | constant properties: Nu 8.788, P/P_0 0.9620; Sutherland: 8.725, 0.9751 | Nu +0.56 % and +0.82 %, P/P_0 −0.15 % and +0.13 % |
| vented at a sealed run's pressure | the sealed run's fields | within 1e-9 |

The helium row is a comparison, not a reference. The report does not give its Prandtl number; its Boussinesq values fit 2/3, not 0.71, and at 2/3
the differences in Nu are 0.17 and 0.43 %. The rest is in the report's conservative values, from a compressible model and not a low-Mach one: they fall
below its Boussinesq ones, where the published air cavities rise above them.

How far the Boussinesq kind is off, on the third case with larger differences (constant viscosity and conductivity, Ra 1e4; the same mean
temperature and fill): at a temperature ratio of 0.2 the heat rate differs by 0.04 % and the velocity by up to 9 %; at 0.6 by 0.2 % and up to
33 %, and P falls to 0.844 of the fill pressure, which the Boussinesq kind cannot give. The heat rate through a cavity is thus not where the
difference shows; velocities, local values and the pressure are. With a viscosity and conductivity that follow the temperature the heat rate
changes too; this comparison leaves that out.

The tests are in `tests/simcase/test_low_mach_buoyant_documents.py`; the engine's own, with mesh convergence, on
[its page](../galerkin/low_mach_buoyant_flow.md#validation).
