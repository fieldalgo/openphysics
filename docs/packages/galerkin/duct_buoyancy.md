# Liquid-metal flow in a heated vertical duct

**English** | [한국어](../../locales/ko/pages/packages/galerkin/duct_buoyancy.md)

`galerkin.duct_buoyancy` gives the velocity and the temperature far from the inlet of a long vertical duct in a magnetic field when
**the heating changes the flow**. Warm liquid near a heated wall is lighter. In heated upward flow it runs ahead there and cools the wall
better; in heated downward flow it is held back, and from a certain heating on the flow turns over from side to side. For the example below the wall is
3.0 K above the liquid instead of the 6.9 K that [`solve_duct_heat`](duct_heat.md) gives without buoyancy, and the same duct downwards is refused.

> **Only the developed state, and only whether it is unique.** Whether the flow is steady is not looked at: heated upward flow with a jet at the
> wall is often not. The thermal entry with buoyancy, in which the velocity changes along the duct, is not covered.

## API and units

```python
from galerkin.duct_buoyancy import solve_buoyant_mhd_duct
from galerkin.mhd_duct import rectangular_duct_mesh

mesh = rectangular_duct_mesh(width=0.1, height=0.1, hartmann_number=100, field_axis="y")
duct = solve_buoyant_mhd_duct(
    mesh, dynamic_viscosity=4.5e-4, electrical_conductivity=3e6, magnetic_flux_density=(0.0, 0.0245),
    volumetric_flow_rate=5e-4, mass_density=500.0, isobaric_expansion_coefficient=2e-4,
    axial_gravitational_acceleration=-9.81,                                   # +z points upwards
    thermal_conductivity=50.0, volumetric_heat_capacity=2.1e6, inward_heat_flux={"right": 1e4})
duct.heat.maximum_wall_temperature_rise, duct.flow.axial_velocity, duct.critical_heating_share
```

| Input | Contract |
| --- | --- |
| volumetric_flow_rate | m³/s along +z, not 0. A pressure gradient cannot be given instead: what gauges at two heights read holds the weight of the liquid column, whose size depends on the temperature it is taken at |
| axial_gravitational_acceleration | m/s² along +z: −9.81 where +z points upwards, +9.81 where it points downwards |
| mass_density, isobaric_expansion_coefficient, volumetric_heat_capacity | rho > 0, beta ≥ 0 and rho c > 0, one value each in the liquid |
| the rest | As in [`solve_mhd_duct`](mhd_duct.md) (walls, electrodes, symmetry sides, solid regions) and [`solve_duct_heat`](duct_heat.md) (heatings) |

The result holds `flow`, an `MhdDuctResult`, and `heat`, a `DuctHeatResult` of that flow. `flow.pressure_gradient` is −dp/dz **without the weight of
liquid at the bulk temperature**; counted so, the buoyancy does no net work and pressure times flow rate is what is lost. Then `critical_heating_share`, `whole_critical_heating_share`, `own_heat_share`,
`relative_force_balance` and `iteration_count`.

## When heating holds the flow back

In heated downward or cooled upward flow the developed solution is unique up to a critical heating only. There a second flow without net flow rate becomes
possible: liquid rises on one side of the duct and sinks on the other. Beyond it no steady developed answer is what flows, so **the solver refuses it and says how
much heating is admissible**. `critical_heating_share` is the given heating over the critical one, 0 where heating helps the flow.

**Well below it the answer is already delicate.** Buoyancy enlarges a difference between two sides up to about 1/(1 − share) times in the temperature, and the flow with it. Between plates
60 mm apart at Ha 15 with one wall heated, that wall is 11 K above the bulk at a share of 0.3, 106 K at 0.7 and 1,140 K at 0.9, where the liquid runs up and down at 18 times its mean velocity: the
equations are solved, but no real duct is known so exactly. `NearCriticalHeatingWarning` gives the factor above a share of 0.5 of the whole duct, for evenly heated ducts too: their calm answer
leaves out the small unevenness that a real one has.

**A half or a quarter with symmetry sides does not hold the flow that turns over from side to side** and would allow four to six times more heating. The solver therefore
also looks for the flows that are odd about each symmetry side. `whole_critical_heating_share` is that of the whole duct, and `SymmetricOnlyWarning` appears above 1: the
solved flow is then not the one that occurs.

Between plates at y = ±a with equal heat flux q, L = rho g beta q a³/(k mu U), positive for heated upward flow:

| Ha | critical L, whole width | half width (even flows only) |
| --- | --- | --- |
| 0 | −31.285 | −237.72 |
| 10 | −312.16 | −1,338.3 |
| 20 | −1,100.4 | −4,483.3 |
| large | −(π/2)² Ha² | −π² Ha² |

A field makes the flow far more tolerant of heating. For a square duct of side 2a with all walls heated the critical L is −22.12, −43.42 and −151.6 at Ha 0, 20 and 100.

## Model

T = G z + T'(x, y), G from the heating and the flow rate, and in the liquid

    div(mu grad w) + Lorentz force - rho beta g_z (T' - T'_bulk) = dp/dz,      rho c w G - div(k grad T') = Q,

with the density constant except in the weight (Boussinesq). The flow's own Joule and viscous heat is **not** in Q; `own_heat_share` compares it with the
heating, and `OwnHeatWarning` names it above 5 %. The system is linear. It is solved for the temperature by GMRES, with one symmetric factorization for flow and
potential and one for the temperature, in 4 to 20 steps. The square duct above takes about 7 s on one thread. The critical heating is an eigenvalue of the
same operator.

Between plates crossed by the field `w'''' − Ha² w'' + L w = 0` in half distances. For a strong field with k² = L/Ha² fixed the Nusselt number tends to
8 sinh²k/(sinh(2k)/(2k) − 1), 12 without buoyancy.

## Validation

Registered before the code, returned once by a reviewer (the first version knew the even flows only) and approved. References: the closed solution between plates, and a
Chebyshev solution of the square duct in velocity, induced field and temperature, whose table a reviewer reproduced with a program of their own in velocity, potential
and temperature. **There is no comparison with an experiment.** Every gate of the duct is met; Nu is on the hydraulic diameter, "axis" the velocity there over the mean.

| Gate | Check | Measured | Limit |
| --- | --- | --- | --- |
| B1 | Plates, Ha 10 and 20, L 1e3, 1e4 and half the critical value: Nu; axis | ≤ 1.7e-4; ≤ 1.4e-3 | 2e-3; 5e-3 |
| B2 | Critical L between plates, whole and half width | ≤ 1.6e-5 | 1e-3 |
| B8 | Square duct, Ha 0, 20 and 100, L 10, 1,000 and half the critical value; quarter ducts beyond the whole duct's value, which warn: Nu; axis | ≤ 6.9e-4; ≤ 2.2e-3 | 1e-2 |
| B11 | Plates without a field, L 10 to 1e4 and −15.6: Nu; axis; critical L | ≤ 1.7e-3; ≤ 7.9e-4; ≤ 6.0e-5 | 2e-3; 5e-3; 1e-3 |
| B12 | Plates, Ha 50 to 200, k² = 10 and −2: Nu; ratio of the gaps to the strong-field limit at twice the field | ≤ 3.2e-6; 1.85 to 1.96 | 5e-3; 1.7 to 2.3 |
| B13 | Critical L of the square, whole and quarter | ≤ 2.3e-4 | 5e-3 |
| B14 | Beyond the critical value refused; 0.99 of it, and what the message admits, solve; halves and quarters warn between the two values | as registered | as listed |
| B15 | Force and heat balance | ≤ 1e-12 | 1e-9 |
| B16 | Without gravity: the forced flow of the other solvers | 0 | 1e-10 |

Not registered: the pressure gradient between plates is within 3e-5 of the closed form. It was added because of the injected faults: a buoyancy measured from
another temperature than the bulk's passes B15 and every other gate and changes the pressure gradient only. The other registered faults of the duct each fail their gate: the sign of beta, the critical
value without the field, and that of a half used for the whole.

## Limits

- Fully developed, laminar, Boussinesq, constant properties, one liquid. No entry length, no statement on steadiness.
- The field lies in the section. An inclined duct is not covered: gravity across the axis drives a flow in the section.
- The odd flows of a half or a quarter take a floating electrode, or a group of walls of one temperature, that does not touch the symmetry side as separate from its mirror
  image.
- Up to 1,000,000 unknowns of velocity and potential, as in `solve_mhd_duct`.
