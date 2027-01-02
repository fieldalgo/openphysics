# Elastohydrodynamic lubrication: the line contact with heat

**English** | [한국어](../../locales/ko/pages/packages/galerkin/thermal_elastohydrodynamic.md)

`galerkin.elastohydrodynamic.solve_thermal_line_contact` computes the oil film between two cylinders as the [line contact](elastohydrodynamic.md) does, and with it the temperature of the oil. Shear and compression heat the oil, warm oil is thinner, and the film, the friction and the temperature follow from
each other. Use it when the walls slide on each other, as in gear teeth and cams, or roll fast. SI units.

```python
from galerkin.elastohydrodynamic import BodyHeat, OilHeat, RoelandsViscosity, solve_thermal_line_contact

steel = BodyHeat(thermal_conductivity=47.0, mass_density=7850.0, specific_heat_capacity=450.0)
oil = OilHeat(temperature=353.0, temperature_viscosity_coefficient=0.0476, mass_density=850.0, thermal_conductivity=0.15,
              specific_heat_capacity=2300.0, isobaric_expansion_coefficient=4.5e-4)
r = solve_thermal_line_contact(reduced_radius=0.01, force_per_depth=1e5, wall_velocity=(2.25, 2.75),        # 100 N per mm, sliding at 0.5 m/s
                               youngs_modulus=(2.1e11, 2.1e11), poisson_ratio=(0.3, 0.3), oil_heat=oil, body_heat=(steel, steel),
                               dynamic_viscosity=RoelandsViscosity(dynamic_viscosity=0.01, pressure_viscosity_coefficient=17.34e-9))
r.contact.smallest_gap, r.maximum_temperature_rise, r.friction_coefficient["lower"]
```

This contact warms by 6.6 K. Its smallest film is 0.170 µm, against 0.176 µm without heat, and its friction coefficient 0.035 against 0.058.

**The friction of a sliding contact is an estimate, and no safe side.** The oil here is Newtonian. A real oil also thins under shear and yields, and both lower the friction and the heat. Every sliding contact warns of it. Beside measured disks the largest friction was 0.34 to 2.0 times the measured one, and at small slip and 1.4 GPa up to 5.5 times ([below](#a-thinning-oil-tried-and-left-out)).

## Equations

`x` runs along the motion, `z` across the film from the lower wall, `T` is the temperature and `T0` that of the oil that enters:

| | |
|---|---|
| Velocity | `d/dz(mu du/dz) = dp/dx`, with the viscosity `mu(p, T)` of every layer |
| Film | the same mass flow `int rho u dz` at every `x` up to the outlet, `p >= 0`; gap, load and outlet as for the [line contact](elastohydrodynamic.md#equations) |
| Oil | `rho c (u dT/dx + w dT/dz) = k d2T/dz2 + mu (du/dz)^2 + beta T u dp/dx` |
| Walls | `T_wall(x) = T0 + (pi k_s rho_s c_s u_s)^(-1/2) int q(s) (x - s)^(-1/2) ds`: a half-space that moves under the heat `q` it takes up (Carslaw and Jaeger) |
| `BarusViscosity` | `mu0 exp(alpha p - gamma (T - T0))` |
| `RoelandsViscosity` | `ln mu = (ln mu0 + 9.67)(1 + p/p0)^z ((T - 138)/(T0 - 138))^(-S0) - 9.67`, `S0 = gamma (T0 - 138)/(ln mu0 + 9.67)` |
| Density | that of the line contact times `1 - beta (T - T0)` |

`gamma` is the slope `-d ln(mu)/dT` at `T0` in both laws. Oil enters at `T0`. Where it leaves, at the outlet and where it flows back out of the inlet, it leaves with its own temperature.

## Inputs

- `reduced_radius`, `force_per_depth`, `wall_velocity`, `dynamic_viscosity`, `youngs_modulus`, `poisson_ratio`, `compressibility`, `inlet_length`, `node_count`: as for the [line contact](elastohydrodynamic.md#inputs). The viscosity is that of the oil that enters.
- `oil_heat`: an `OilHeat`. `temperature` is in kelvin. `temperature_viscosity_coefficient` is `gamma`, 0.02 to 0.06 1/K for most oils: from a data sheet, `ln(mu1/mu2)/(T2 - T1)` around `T0`. `density_follows_temperature=False` leaves the density a function of the pressure alone.
- `body_heat`: two `BodyHeat`, of the lower and the upper cylinder.
  Heat data outside the range of any oil or solid are refused, because they are usually in another unit, such as kJ or g/cm^3.
- `layer_count`: layers across the film, 32 by default.

A wall that stands still relative to the contact is refused: in this model it never cools and has no steady temperature.

## Results

- `contact`: the [result of the line contact](elastohydrodynamic.md#results), for the warm oil.
- `position`, `layer_position`: the columns from the inlet to the outlet, and the middles of the layers as a share of the gap.
- `temperature_rise`, `velocity`, `dynamic_viscosity`: one value for each column and layer. `wall_temperature_rise`: both walls. All rises are above `T0`.
- `maximum_temperature_rise`; `friction_coefficient` of both walls, the friction force over the load.
- `heat_rate_per_depth`: the heat made by `shear` and `compression` and taken by the `lower` wall, the `upper` wall and the oil (`carried`), in W/m.

If the calculation stops, `ElastohydrodynamicConvergenceError` says with what share of the heat. No unfinished answer is returned.

## When the result cannot be trusted

The warnings of the [line contact](elastohydrodynamic.md#when-the-result-cannot-be-trusted) hold here too, and there are three more:

| Number in `validity` | Limit | Why |
|---|---|---|
| `smallest_peclet_number`, `u a rho_s c_s/k_s` of the slower or better conducting cylinder, `a` Hertz's half width | below 10 | heat then also runs along the surface, which is left out. For an evenly heated band the rise at 10 is about 2 % too low in the middle and 13 % too high at the outlet end; at 100 it is 0.2 % and 4 % |
| `maximum_temperature_rise` | above 100 K | the constants were given for the oil that enters |
| `slide_to_roll_ratio`, the sliding over the mean speed | above 0.01 | a Newtonian oil gives too much friction and heat |

**The largest rise at an unresolved pressure spike may be off by a factor of 2.** Compression heats the oil at the spike. Where the nodes do not resolve it, the call warns and names `maximum_temperature_rise`. In one such contact (G below at `U` = 10e-11) 400, 600 and 800 nodes gave 54, 57 and 37 K; a shorter
inlet, which leaves more nodes to the spike, gave 72 and 64 K on 400 and 800. The smallest film changed by 1 %. Away from the spike the temperature does not move.

A contact takes 5 to 20 s on the default grid. A thick oil with a sharp spike takes up to 3 minutes; start with 400 nodes there.

## Method

The Newton solver of the line contact gets two more factors at every node: how much more a pressure gradient and the walls move through the gap because the oil is warm. The temperature is found on layers that are thinner at both walls, by finite volumes that keep the heat, first-order upstream along the film; both walls are
solved with it. The two parts are repeated in turn, each turn mixed with the earlier ones, and then by a Newton–GMRES method on the temperature, until a turn changes no temperature by more than 1e-9 of the largest rise, or by more than 1e-7 of it where rounding stops the changes above 1e-9. The start is the film without heat on 200 nodes. The heat is raised to its value in steps; where that stops, the contact is solved rolling first and the sliding is raised. Then the answer is carried to all the nodes, and the nodes follow the pressure.

## Limits

- One line contact, steady, with plenty of oil and smooth walls. No point contact with heat yet.
- No shear thinning and no limiting shear stress. A thinning law was tried against measured friction and [left out](#a-thinning-oil-tried-and-left-out).
- The cylinders are half-spaces to the heat, and the oil's conductivity and heat capacity are constant. Heat does not run along the film in the oil.
- The document [`mechanics.elastohydrodynamic_contact`](../simcase/elastohydrodynamic_contact.md#heat) uses this solver.

COMSOL's users couple the thin-film flow, heat and deformation interfaces for the same problem, with shear thinning. Its documentation was not read for this comparison.

## Validation

Gates T1 to T11 were registered on 2026-12-24, before anything was computed, and reviewed. Seven are met in full. **T4, T5, T6 and T7 are met in part**; the rows that are missed are listed below. No bound was changed. Tests: `tests/galerkin/test_thermal_elastohydrodynamic.py`. The checks of T6 and T7,
`tests/galerkin/thermal_ehl_checks.py`, share no code with the solver: they start from the returned temperature, pressure and gap.

The two references were computed by others. **G** is Ghosh and Hamrock, NASA TM 83424 (1983), by finite differences, Barus' law with temperature, 8 rolling speeds. **A** is Ajeeb, Polajnar and Kalin, Lubricants 14 (2026) 417 (CC BY), the Navier–Stokes equations in a commercial code with 12 cells across the film, its Newtonian case with Roelands' law.
`S` is the slide-to-roll ratio.

| Gate | Reference | Bound | Measured |
|---|---|---|---|
| T1 no heating, (5, 6), (20, 5), (100, 4), both laws | `solve_line_contact` | 1e-6 | the same numbers |
| T2 plane Couette flow with exponential viscosity, `gamma mu0 u^2/k` = 0.1 to 100 | exact | 0.5 % | 0.26 % in the rise, 0.21 % in the stress |
| T3 an evenly heated band on the moving half-space, a numerical check only | exact in the same model | 0.5 % | 0.25 % in the middle, 0.12 % at the end |
| T4 warm over cold smallest film, `U`/1e-11 = 1, 2, 3, 7.575, 10 | G, 1.0000, 0.9773, 0.9756, 0.9452, 0.9259 | 0.02 | 0.9967, 0.9920, 0.9861, 0.9488, 0.9229 |
| T5a rolling at 2.5 m/s: central and smallest film | A, 207 and 175 nm | 5 % | 204.6 and 173.9 nm |
| T5b 2.5 m/s, `S` = 1.5: central and smallest film | A, 170 and 146 nm | 5 % | 175.9 and 141.1 nm |
| T5c 0.5 m/s, `S` = 1.5: central and smallest film; friction | A, 63 and 52 nm; 0.050 | 5 %; 10 % | 64.6 and 50.7 nm; 0.051 |
| T5e 2.5 m/s, `S` = 0.25: friction; both walls | A, 0.036; 357 K | 10 %; 1 K | 0.038; 357.5 and 357.8 K |
| T6 heat made and heat lost: the solver's own sums; separate code, the four contacts of A | — | 1e-6; 1 % | 1e-15; 0.02 to 0.81 % |
| T7 momentum and energy in the contact, separate code, the four contacts of A | — | 2 % of the largest term | 0.6 %; velocity 0.14 % |
| T8 200 to 1600 nodes, 16 to 64 layers, T5b: smallest film, rise, friction | — | order 0.8 along, 1.5 across; default 1, 2, 2 % | order 2.0 to 2.1 and 2.0 to 3.3; 0.05 % |
| T9 cylinders swapped, motion reversed, other units | — | 1e-8 | 1e-14 |
| T10 warnings and refusals | see the tests | each on both sides | met |

T11 repeats the tests with the instruction sets of an older processor.

### Registered criteria not met

| Gate | Bound | Result |
|---|---|---|
| T4, `U`/1e-11 = 5, 13.466 and 20: 0.9516, 0.9108, 0.8810 | 0.02 | **registered, not met**: 0.9716, 0.8827, 0.8030 |
| T5b, 2.5 m/s, `S` = 1.5: largest rise 23.74 K, friction 0.022 | 10 % | **registered, not met**: 38.7 K, 0.029 |
| T5c, 0.5 m/s, `S` = 1.5: largest rise 12.60 K | 10 % | **registered, not met**: 21.2 K |
| T5d, across the film at the largest pressure, 2.5 m/s, `S` = 1.5: 364, 376.5, 373.5 K | 2 K | **registered, not met**: 369.8, 391.4, 385.4 K |
| T5e, 2.5 m/s, `S` = 0.25: hottest layer 360 K | 1 K | **registered, not met**: 361.5 K |
| T6, separate code, the contacts of G at `U`/1e-11 = 3 and above | 1 % | **registered, not met**: 1.1 to 2.6 % |
| T7, separate code, energy at the pressure spike, the contacts of G | 2 % of the largest term | **registered, not met**: 3.8 to 37 %; 4 to 34 % after the change named below |

- **T4:** the miss at 5 is 0.02003. After the way to the solution was changed it is 0.01976, just inside the bound; the first judged run counts. At 13.466 and 20 this solver loses 3 and 8 points more film than the paper. The values do not come from the grid: 400 and 800 nodes and 16, 32 and 64 layers agree within 0.003. The paper's films without heat are 4 to 7 % thicker than these at 10 to 20. No explanation was
found; an inlet cut off at four half widths would give 0.926 and 0.882, but would starve the film without heat. Two published formulas give 0.877 and 0.704 at 20.
- **T5, temperatures and friction at `S` = 1.5:** the paper disagrees with its own equations there. The viscosities it prints at 0.6 GPa, 3.3, 0.3 and 0.50 Pa s, are a half to an eighth of what its viscosity law gives at its own temperatures, about 7.7, 2.3 and 2.9 Pa s. At 0.5 m/s its friction makes about 3750 W/m, which
warms the walls by about 20 K in its own wall model, not by 12.6 K. The slower cylinder's Péclet number is 4.9 and 1.0 in these contacts, below the limit of the warning. The films agree within 4 %.
- **A reviewer's own solver**, without the film calculation and without this code, took the paper's film and Hertz's pressure and gave rises of 40.7, 21.8 and 9.2 K for T5b, T5c and T5e, against 38.7, 21.2 and 8.6 K here and 23.7, 12.6 and 7 K in the paper. A second one, for the inlet of the contacts of T4, loses still
more film than this solver at every speed, and its loss keeps growing where the paper's flattens. It overstates the heat near the contact, so it is a lower side and no proof.
- **T5e, hottest layer:** the walls agree within 1 K. The miss was predicted: 1 K is tight between two calculations.
- **T6:** in fast rolling much of the heat is made far upstream, 31 % of it more than ten half widths away at 20, where the columns are wide apart. From four half widths upstream to the outlet the balance closes within 0.6 % there. The solver's own sums, over its own cells, close to 1e-15.
- **T7:** the spike of a Barus oil is a few columns wide, and the check takes differences across it. At 13.466 8 of 490 columns are above the bound. A finer grid at the spike is what this needs; the film does not depend on it.

### A thinning oil: tried and left out

On 2026-12-25 a law for an oil that thins under shear was built into a copy of this solver and judged once against measured friction. It missed every friction gate, so **the solver offers no such option**. The rule was written before the runs: with the curve's gate missed, the option stays only if every check of the solver is met, and one was not.

The law is `eta = mu (1 + (tau/G)^2)^((1 - 1/n)/2)` with `G` = 3.8 MPa and `n` = 0.54, measured in viscometers near 25 °C on a liquid of the same grade as the test oils (Bair, Vergne and Querry, arXiv 0704.1798, PAO-40, which is SHF403). Nothing was fitted to friction. The friction is that of two steel disks at 65 and 90 °C, 1.0 to 1.5 GPa (Dow, Kannel and Stockwell, NASA CR-159428). The 12 points of F4 were chosen and kept by a reviewer until the results were stored; the data of F1 to F3 had been seen before. "Rms" is that of ln(calculated/measured).

| Gate | Without thinning | Bound | With thinning |
|---|---|---|---|
| F4, 12 unseen points: how many within 0.5 to 1.5 of the measured friction; rms | 11; 0.39 | 9; 0.39 | **registered, not met**: 8; 0.63 |
| F1, a second oil, 11 points: the same | 9; 0.41 | 9; 0.41 | **registered, not met**: 7; 0.73 |
| F2, friction against slip, 10 points: the same | 7; 0.71 | 8; 0.35 | **registered, not met**: 9; 0.41 |
| F3, friction at 0.5 % slip over that at 5 %, 1.4 GPa, measured 0.47 | 2.03 | 0.25 to 0.75 | **registered, not met**: 0.97 |
| S2, flow between plates against quadrature, the limit of 16, 32 and 64 layers, 8 cases | | 1e-6 | **registered, not met**: 1.4e-6 in one case, `n` = 0.3 |

- **What thinning mends:** the shape of the curve, in part. At 1.4 GPa and 0.5 % slip the friction without thinning is 5.5 times the measured one, with it 1.8 times.
- **What it breaks:** the height. On the unseen points the friction falls from 0.86 to 0.58 of the measured one on average.
- **Another measurement speaks against the law for this oil.** In a capillary at 38 °C and 1 to 4.8 MPa (Jakobsen, thesis, Georgia Tech 1973) heat alone matches the stress better, with an rms of 0.13 to 0.19, than heat and thinning, 0.17 to 0.23. The flow at the ends of that short tube is not settled, so this is a report and no gate.
- **S2:** the miss lies in the extrapolation of the check. With 32, 64 and 128 layers the same case gives 9e-8.
- The gates judge the law together with Roelands' pressure law, on smooth disks; the disks of F4 were ground, which raises the measured friction. Falling-sphere data of a like oil (Nakamura et al., Tribology Online 11, 2016, 444), read from a figure, put Roelands' law within about a third up to 0.9 GPa at 70 to 150 °C.

**What this says about the solver as it is.** On the 12 unseen points the friction of the Newtonian oil was 0.34 to 1.33 times the measured one. It is no upper estimate there, and at small slip and high pressure it is several times too high.

**What the evidence is worth.** The films agree with two independent calculations where the heat costs up to 20 % of the film, except at the two highest rolling speeds. The temperatures in strong sliding disagree with the published reference and agree within 7 % with the reviewer's solver, which has the same model of the oil and the walls.
Measured disks at 9 to 28 m/s were compared through the simcase document: with heat the smallest film is 1.2 to 1.5 times the measured one, without heat 1.3 to 3.5 times, and one of the six points is outside its registered bound ([measured disks](../simcase/elastohydrodynamic_contact.md#measured-disks)).

Nine registered faults were planted, from halved shear heat to swapped wall speeds, and each is caught. One, a density that grows with the temperature, was seen by none of the registered gates; a check that the same mass flows through every column was added for it. It holds within 0.3 %, and the fault gives 2.8 %.

**Decided after a result was seen:** the way to the solution, which began on all the nodes and stopped for thick oils that slide (found by the comparison with the measured disks; every gate was run again, and only the numbers named above moved); the warning about the rise at a spike and the ranges of the heat data, after the review; the control volume and the wall heat of the separate check of T6. The first version took the pressure slope at the first column one-sided, and the wall heat from a slope that is of first order only; with it pure rolling was 3 to 26 % off. The check now starts at the second column and takes the wall heat from the wall's temperature.
