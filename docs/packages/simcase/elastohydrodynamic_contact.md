# Lubricated contact documents (`mechanics.elastohydrodynamic_contact`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/elastohydrodynamic_contact.md)

How thick is the oil film between a ball and its race, or under a roller, and is it thicker than the surfaces are rough? These documents
answer that from what a designer has: the radii of the two bodies, the load, the speeds of the surfaces and an oil at a temperature.
The solver is [`galerkin.elastohydrodynamic`](../galerkin/elastohydrodynamic_point.md) (steady, smooth surfaces; for line contacts also [with the heat of the film](#heat)). They run
from Python and the command line; there is no Studio page and no plot.

```json
{
  "openphysics": "0.3",
  "name": "Oil film between a ball and the inner race of a deep groove bearing",
  "geometry": {"contact": {"version": 1, "shape": "point", "bodies": {
    "ball": {"radius": ["6.35 mm", "6.35 mm"], "material": "steel", "rms_roughness": "0.02 um"},
    "race": {"radius": ["19.65 mm", "-6.6 mm"], "material": "steel", "rms_roughness": "0.05 um"}}}},
  "materials": {
    "steel": {"youngs_modulus": "207 GPa", "poisson_ratio": 0.3},
    "oil": {"data_sheet": {"temperature": ["40 degC", "100 degC"], "kinematic_viscosity": ["46 mm^2/s", "6.8 mm^2/s"],
                           "mass_density": "870 kg/m^3", "density_temperature": "15 degC",
                           "isobaric_expansion_coefficient": "7e-4 1/K"},
            "pressure_viscosity_coefficient": "2e-8 1/Pa"}},
  "physics": {"contact": {
    "type": "mechanics.elastohydrodynamic_contact", "lubricant": "oil", "temperature": "70 degC",
    "force": "200 N", "wall_velocity": {"ball": "5 m/s", "race": "5 m/s"}}}
}
```

This is `examples/simcase/ehl_ball_on_race.json`. It gives a smallest film of 0.258 µm, 4.8 times the combined roughness, under a Hertz
pressure of 1.12 GPa. `ehl_roller_on_flat` is a line contact, `ehl_sliding_rollers` one with heat. The oils are document values, not a product's data.

## The bodies

`geometry.contact` names two bodies. Nothing is meshed, and a `mesh` block is refused.

- `radius` is `[along the motion, across the motion]`, the radii of curvature at the contact. **A hollow side is negative, a flat side is
  `"flat"`.** Picture the ball in its race: along the rolling direction the inner race is a cylinder that bulges towards the ball, 19.65 mm; across
  it, the race is a groove that wraps around the ball, so its radius is −6.6 mm. The groove must be wider than the ball (6.6 against 6.35 mm);
  a tighter one is refused, because the bodies would not touch at one place.
- `shape` `"line"` is for rollers and gear teeth: one radius each, and `length`, the length of the roller.
- `material` gives `youngs_modulus` and `poisson_ratio`. `rms_roughness` is optional.

## The oil

Give the lubricant in one of two ways, never both:

- **`data_sheet`**, as the supplier prints it: `kinematic_viscosity` at two values of `temperature` (1 cSt = 1 mm²/s), `mass_density` at
  `density_temperature`, and `isobaric_expansion_coefficient` (about 6e-4 to 8e-4 1/K for mineral oils). The viscosity at the contact's temperature follows from
  the Walther equation, `log10 log10(v + 0.7) = A − B log10 T` with v in mm²/s and T in K. Outside the two temperatures it is extrapolated and
  `W-OIL-EXTRAPOLATED` says so. Below 2 mm²/s the equation does not hold and the document is refused.
- **`dynamic_viscosity`** at the temperature of the contact, with `mass_density` if you want the kinematic viscosity in the summary.

`pressure_viscosity_coefficient` is always needed, at the temperature of the contact. Data sheets seldom have it; ask the supplier. No value
is assumed, because the film grows about as its square root. The lubricants of NASA TN D-7736 have 1.4e-8 to 4.5e-8 1/Pa at 38 °C.

## Keys of the physics entry

| Key | Meaning |
|---|---|
| `lubricant`, `temperature` | the oil's material and the temperature of the contact |
| `force` | the total load that presses the bodies together, in both shapes |
| `wall_velocity` | the speed of each body's surface *relative to the contact*, positive in one common direction: at a rolling contact both are nearly equal |
| `viscosity_law` | `"roelands"` (default) or `"barus"`, which overstates the viscosity above a few hundred MPa |
| `compressibility` | `"dowson-higginson"` (default) or `"none"` |
| `heat` | `true` includes the heat of the film; line contacts only, see [heat](#heat) |
| `inlet_length` | how far ahead of the contact the oil fills the gap; leave it out if there is plenty of oil |
| `node_count` | nodes each way: 129 (point, odd) or 800 (line) by default |

A document is one operating point. For a study over temperature or load, run documents from Python, or use `simcase optimize` and `simcase uncertainty`.

## Results

The summary has the smallest and the central film (`smallest_gap`, `central_gap`), the largest and the Hertz pressure, the oil's viscosity and density at the
temperature, the reduced radii, Moes' parameters M and L, the friction force and coefficient of each body, the sliding over the mean speed and the numbers behind the warnings. `fields.npz` has the pressure, the gap and the
film fraction on the grid.

`smallest_film_parameter` is the *smallest* film over the combined roughness `sqrt(s1² + s2²)`, given when both roughnesses are. Some
handbooks divide the central film instead, which gives a larger number.

## Heat

With `"heat": true` a line contact also gives the temperature of the oil and of both surfaces, and the film and friction of the warm oil. **Use it whenever the surfaces slide or roll fast**: without heat the friction of measured steel disks came out 12 to 176 times too high, with heat 0.8 to 2.0 times the measured one, and the film
at 9 to 28 m/s 1.3 to 3.5 times too thick, with heat 1.2 to 1.5 times ([measured disks](#measured-disks)). The friction with heat missed the measured one on both sides, so do not take it as a safe upper or lower limit in a design. A contact takes 5 to 20 s, one with a thick oil and a sharp pressure spike up to 3 minutes. One that does not settle may take 7 minutes until it says so.

It needs, and never guesses:

| Material | Data |
|---|---|
| the lubricant | `thermal_conductivity` (mineral oils about 0.13 to 0.15 W/(m K)), `specific_heat_capacity` (about 2000 J/(kg K)) |
| the lubricant without a `data_sheet` | also `mass_density`, `temperature_viscosity_coefficient` (−d ln µ/dT, positive) and `isobaric_expansion_coefficient`, all at the contact's temperature |
| both bodies | `thermal_conductivity`, `mass_density`, `specific_heat_capacity` |

With a data sheet the slope of the viscosity follows from it. `temperature` is that of the oil that enters and of the bodies far from the contact; how warm they get in service is yours to know. A surface that stands still relative to the contact is refused, because it would never cool.
If all the data are there and `heat` is not set, `I-EHL-HEAT-UNUSED` says so. If the solution does not settle, the run ends with an error that says how much of the heat it reached.

The summary adds `maximum_temperature_rise` and `hottest_position`, `maximum_surface_temperature_rise` of each body, and `heat_rate`: made by `shear` and `compression`, taken by the `bodies` and the `oil`. `fields.npz` adds `temperature_rise`, `velocity` and `dynamic_viscosity` on (`column_position`, `layer_position`) and
`surface_temperature_rise`. The method and its limits are on the [solver's page](../galerkin/thermal_elastohydrodynamic.md).

## Friction without heat

Without `heat` the oil keeps one temperature and never thins or yields under shear. A real oil does all three.

- **`film_friction_force` is usually too high, and with sliding under a high pressure absurdly so.** Against a measured contact (N3 below) it was 1.2, 1.7 and 3 times too high at 0.5 GPa with 7, 18 and 51 % sliding, and 35 to 261 times at 1.2 GPa. Use it only where `W-EHL-FRICTION` does not
  appear, and with care there.
- `W-EHL-FRICTION` has two reasons: the surfaces slide by more than 1 % of their mean speed, or the film would carry more than 0.1 of the load as shear. Measured traction seldom exceeds that, and a thick oil passes it here at less than 1 % sliding.
- Where the surfaces touch, their own friction comes on top. The warning says so when the smallest film is below 3 times the roughness.
- **The film is estimated too thick**, which is the unsafe side: heat at the inlet makes it thinner. Sliding does this, and fast rolling too. The document has no heat data and cannot see it, so it does not warn about fast rolling; every summary says so in `heat_note`. With little sliding the thinner film can make the true
  friction higher than this number. No measurement of fast rolling with all its inputs was found, so nothing here tests that case.

`film_friction_coefficient` is the force of the film on a body over the load, positive along a positive `wall_velocity`. The two bodies' values are not opposite, because the pressure gradient pushes on both. Sliding is the difference of the two speeds over their mean.

## Diagnostics

| Code | When |
|---|---|
| `W-EHL-FILM-GRID` | the film's estimated error is above 3 %, or could not be estimated: raise `node_count` |
| `W-EHL-ROUGHNESS` | the smallest film is below 3 times the combined roughness; below 1 the surfaces touch and a smooth film does not describe the contact |
| `W-EHL-FRICTION` | the surfaces slide by more than 1 % of their mean speed, or the film would carry more than 0.1 of the load as shear: the friction is not that of a real oil, see [friction](#friction-without-heat); with `heat` the oil still does not thin or yield |
| `W-EHL-HEAT` | with `heat`: a Péclet number below 10 (heat runs along a slow surface), a rise above 100 K, or a largest rise at a pressure spike the grid does not resolve |
| `W-EHL-STARVED` | the `inlet_length` given is too short, or oil outside the grid would carry load |
| `W-EHL-RANGE` | gap slope, contact width, viscosity law or a film below 1 nm outside the [range of the solver](../galerkin/elastohydrodynamic_point.md#when-the-result-cannot-be-trusted) |
| `W-EHL-GRID-EDGE` | the grid ends inside the contact |
| `W-OIL-EXTRAPOLATED` | the temperature, or with `heat` the hottest oil, lies outside the two of the data sheet |
| `I-EHL-HEAT-UNUSED` | a line contact has all the heat data and `heat` is not set |
| `I-EHL-SPIKE` | the grid sets the height of the pressure spike; the film is hardly affected |

`accept` in the physics entry acknowledges them, and `--strict` counts the warnings.

## Limits

No shear thinning, no heat in point contacts (what that means for the numbers: [friction](#friction-without-heat)), no oil supply, no rough surfaces in the solver, no transient loads. The document knows a contact, not a bearing: the load on the most
loaded ball and the surface speeds are yours to work out.

## Validation

Registered before they were run (`tests/simcase/test_elastohydrodynamic_contact.py`):

| Gate | Against | Bound | Result |
|---|---|---|---|
| K1 | the engine called directly with SI numbers formed by hand; point (circular, elliptic) and line | 1e-12 | met |
| K2 | the Walther equation from 100 and 210 °F to 300 °F, 13 oils of NASA TN D-7736, Table I | 10 % for at least 11 | met, by exactly 11: traction fluid −13.8 %, fluorinated polyether +10.8 %; the others within 6.9 % |
| K3 | the density, same oils and temperatures | 1.5 % | met, at most 0.8 % |
| K4 | dynamic viscosity at the two temperatures given | 1e-9 | met |
| K5 | the same contact in other units | 1e-12 | met |
| K6 | reduced radii by hand; bodies swapped, motion reversed | 1e-14; 1e-9 | met |
| K7 | case 9 of Hamrock and Dowson as a document, 257 nodes | the engine's value, 1e-9 | met |
| K8, K9, K10 | each code on both sides of its limit; refusals; saving, and a film that falls from 40 to 100 °C | all | met |
| N1, N1b | the words of `W-EHL-FRICTION` on both sides of 1 % sliding, of 3 times the roughness and of 0.1 of the load | exact | met |
| N2 | friction coefficients against the engine's force; bodies swapped | 1e-12 | met |
| N2b | the sum of both forces in pure rolling against −∫ h ∂p/∂x from the saved fields | 5 % | met: 4.6 % line, below 1e-9 point |
| N3 | friction not below the measured one, 6 points of Wedeven, NASA TM X-71584 | ratio at least 1 | met: 1.19, 1.74, 3.0 at 0.50 GPa; 35, 73, 261 at 1.23 GPa |
| N6 | the central film measured there in rolling, 0.592 and 0.562 µm | 20 % | met: 0.557 and 0.522 µm, 6 and 7 % thinner |
| N4 | both examples before and after the move to the present version | 1e-9 | the same numbers |

K2: 300 °F is 50 K above the higher temperature given, so the error between the two temperatures should be smaller (not tested). The two oils that miss are not mineral oils. `W-EHL-GRID-EDGE` cannot be
reached by a document; its test cuts the solver's grid.

With `heat` (`tests/simcase/test_elastohydrodynamic_contact_heat.py`):

| Gate | Against | Bound | Result |
|---|---|---|---|
| H1 | the solver called directly with SI numbers formed by hand, both forms of the oil | 1e-12 | met, all fields |
| H2 | the slope of the viscosity against a difference of density times viscosity, 13 oils, 38 to 99 °C | 1e-6 | met |
| H3 | the viscosity 50 K above, by the slope at 99 °C and Roelands' law, against the 13 measured oils | 15 % for at least 9 | met by 12: traction fluid −15.7 %, the others within 8.4 % |
| H4 | without slope and expansion, the contact without heat | 1e-6 | met |
| H5 | other units; bodies swapped; motion reversed | 1e-12; 1e-9; 1e-9 | met |
| H6 | heat made and taken; the shear heat from the saved fields | 1e-6; 3 % | met |
| H7 | documents without heat | the same numbers | met |
| H8 | each code on both sides of its limit, refusals, saving | all | met |

### Measured disks

T. A. Dow, J. W. Kannel and R. D. Stockwell (NASA CR-159428) measured film and traction between two steel disks of 36 mm, one crowned, with a synthetic paraffinic oil at 9 to 28 m/s and 0.75 to 1.4 GPa. The document takes a line contact with the same radius along the motion and the same Hertz pressure. The gates were registered, and
reviewed, before the solver was run on these contacts.

| Gate | Bound | Result |
|---|---|---|
| M1, smallest film with heat over the measured one, rolling, 1.0 GPa, 65 and 90 °C, three speeds | 0.6 to 1.4 at all 6 | **registered, not met**: 1.24, 1.52, 1.36; 1.17, 1.32, 1.25 |
| M2, growth of the film from 9 to 28 m/s over the measured growth, three pressures, two temperatures | 0.7 to 1.3 for at least 4 of 6, and for none without heat | met: 0.93, 1.10, 0.75, 1.17, 1.07 and 1.67; without heat 1.62 to 2.64 |
| M3, sliding part of the friction with heat, 8 points, 3.5 to 12 % sliding | not below the measured one at any | **registered, not met**: 1.38 to 2.03 at 90 °C; the solver stopped at the four points at 65 °C |

**So fast rolling is not confirmed by the registered gates.** What the numbers show: without heat the smallest film is 1.65, 2.91, 3.54 and 1.32, 1.83, 2.14 times the measured one. It more than doubles with the speed, where the measured one grows by 0 to 33 %, and falls at 90 °C and 1.4 GPa. With heat it is too thick by 17 to 52 %.

**After the registered run** the solver was changed: it now starts on few nodes, and brings in the sliding last where it must. The six films stayed the same to four digits, and the eight friction points all came out: 1.20, 0.80, 1.33, 1.53 at 65 °C and 1.65, 1.45, 2.03, 1.38 at 90 °C, against 12 to 176 without heat. M3 is missed by this run too, at 0.80.
Following the registered rule, the words "usually too high" are gone from documents with heat.

- **What this cannot decide:** a starved inlet or disks warmer than measured would also hold the film down. The contact was an ellipse about six times as long as wide; published formulas put its central film at 0.87 to 0.91 of a line's, which would bring the ratios of M1 down. The film was measured with X-rays, which see its thinnest place.
- **Assumed:** the oil's conductivity, 0.15 W/(m K). With 0.13 and 0.17 the film changes by up to 5 % and the verdicts of M1 and M3 stay.
- A friction near the measured one does not mean that the oil is Newtonian: heat thins it here where shear also thins a real one.

Seven faults put into the heat of the document each fail a gate. Fifteen faults put into the rest of the code on purpose each fail a gate.

N3 and N6 were registered with the measured values, and the inputs read from the report's tables, before the solver was run on them. The pressure-viscosity coefficient at the test's 24 °C is carried on in a straight line from 99 and 38 °C, and the forces are read off a printed curve to about 0.03 N, 12 % of the smallest. An estimate by hand had shown before the run that five of the six points of N3 would be met; only the one at 1.19 was open. A reviewer had put the data of N6 into the Hamrock–Dowson formula and found about 0.59 and 0.56 µm. K1, K5, K6 and one row of K8 were moved to smaller grids to save time, with the same bounds.

Three keys are written differently from the registration; what they hold is the same but for the last:

| Registered | In the document |
|---|---|
| `viscosity_grade {at, kinematic_viscosity}` and `mass_density {at, value}` | one record `data_sheet {temperature, kinematic_viscosity, mass_density, density_temperature, ...}` |
| `volumetric_thermal_expansion` | `isobaric_expansion_coefficient`, the registry's name for fluids |
| `node_count` as in the engine, one or two numbers | one number |

Source: W. R. Jones, R. L. Johnson, W. O. Winer, D. M. Sanborn, *Pressure-viscosity measurements for several lubricants to 5.5×10⁸ N/m² and 149 °C*, NASA TN D-7736, 1974. L. D. Wedeven, *Traction and film thickness measurements under starved elastohydrodynamic conditions*, NASA TM X-71584, 1974 (its flooded points). T. A. Dow, J. W. Kannel, R. D. Stockwell, NASA CR-159428 (NTRS 19790006214), Tables 1, 2 and C-1. The limit of 0.1: S. Bair, W. O. Winer, final report of NASA grant NSG-3106, 1978: "traction in EHD contacts seldom exceeds one tenth of the average pressure".
