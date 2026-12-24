# Lubricated contact documents (`mechanics.elastohydrodynamic_contact`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/elastohydrodynamic_contact.md)

How thick is the oil film between a ball and its race, or under a roller, and is it thicker than the surfaces are rough? These documents
answer that from what a designer has: the radii of the two bodies, the load, the speeds of the surfaces and an oil at a temperature.
The solver is [`galerkin.elastohydrodynamic`](../galerkin/elastohydrodynamic_point.md) (steady, one temperature, smooth surfaces). They run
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
pressure of 1.12 GPa. `ehl_roller_on_flat` is a line contact. The oils are document values, not a product's data.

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
| `inlet_length` | how far ahead of the contact the oil fills the gap; leave it out if there is plenty of oil |
| `node_count` | nodes each way: 129 (point, odd) or 800 (line) by default |

A document is one operating point. For a study over temperature or load, run documents from Python, or use `simcase optimize` and `simcase uncertainty`.

## Results

The summary has the smallest and the central film (`smallest_gap`, `central_gap`), the largest and the Hertz pressure, the oil's viscosity and density at the
temperature, the reduced radii, Moes' parameters M and L, the friction force and coefficient of each body, the sliding over the mean speed and the numbers behind the warnings. `fields.npz` has the pressure, the gap and the
film fraction on the grid.

`smallest_film_parameter` is the *smallest* film over the combined roughness `sqrt(s1² + s2²)`, given when both roughnesses are. Some
handbooks divide the central film instead, which gives a larger number.

## Friction and heat

The oil here keeps one temperature and never thins or yields under shear. A real oil does all three.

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
| `W-EHL-FRICTION` | the surfaces slide by more than 1 % of their mean speed, or the film would carry more than 0.1 of the load as shear: the friction is not that of a real oil, see [friction and heat](#friction-and-heat) |
| `W-EHL-STARVED` | the `inlet_length` given is too short, or oil outside the grid would carry load |
| `W-EHL-RANGE` | gap slope, contact width, viscosity law or a film below 1 nm outside the [range of the solver](../galerkin/elastohydrodynamic_point.md#when-the-result-cannot-be-trusted) |
| `W-EHL-GRID-EDGE` | the grid ends inside the contact |
| `W-OIL-EXTRAPOLATED` | the temperature lies outside the two of the data sheet |
| `I-EHL-SPIKE` | the grid sets the height of the pressure spike; the film is hardly affected |

`accept` in the physics entry acknowledges them, and `--strict` counts the warnings.

## Limits

No heating, no shear thinning (what that means for the numbers: [friction and heat](#friction-and-heat)), no oil supply, no rough surfaces in the solver, no transient loads. The document knows a contact, not a bearing: the load on the most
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
reached by a document; its test cuts the solver's grid. Fifteen faults put into the code on purpose each fail a gate.

N3 and N6 were registered with the measured values, and the inputs read from the report's tables, before the solver was run on them. The pressure-viscosity coefficient at the test's 24 °C is carried on in a straight line from 99 and 38 °C, and the forces are read off a printed curve to about 0.03 N, 12 % of the smallest. An estimate by hand had shown before the run that five of the six points of N3 would be met; only the one at 1.19 was open. A reviewer had put the data of N6 into the Hamrock–Dowson formula and found about 0.59 and 0.56 µm. K1, K5, K6 and one row of K8 were moved to smaller grids to save time, with the same bounds.

Three keys are written differently from the registration; what they hold is the same but for the last:

| Registered | In the document |
|---|---|
| `viscosity_grade {at, kinematic_viscosity}` and `mass_density {at, value}` | one record `data_sheet {temperature, kinematic_viscosity, mass_density, density_temperature, ...}` |
| `volumetric_thermal_expansion` | `isobaric_expansion_coefficient`, the registry's name for fluids |
| `node_count` as in the engine, one or two numbers | one number |

Source: W. R. Jones, R. L. Johnson, W. O. Winer, D. M. Sanborn, *Pressure-viscosity measurements for several lubricants to 5.5×10⁸ N/m² and 149 °C*, NASA TN D-7736, 1974. L. D. Wedeven, *Traction and film thickness measurements under starved elastohydrodynamic conditions*, NASA TM X-71584, 1974 (its flooded points). The limit of 0.1: S. Bair, W. O. Winer, final report of NASA grant NSG-3106, 1978: "traction in EHD contacts seldom exceeds one tenth of the average pressure".
