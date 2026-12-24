# Heat in liquid-metal flow

**English** | [한국어](../../locales/ko/pages/packages/galerkin/duct_heat.md)

`galerkin.duct_heat` gives the temperature in a long straight duct with a [liquid-metal flow](mhd_duct.md): the wall
temperature above the liquid's, the Nusselt number, and how fast the liquid warms along the duct. The flow's own Joule and
viscous heat, solid walls and any other heat source count. The same own heat is also there for
[plane flows](mhd.md) and [conjugate heat transfer](conjugate_heat.md), see [below](#heat-in-a-plane-flow).

> **The flow is not changed by the heat.** `solve_duct_heat` gives the fully developed temperature. In liquid metals the thermal
> entry length is often tens of diameters, longer than many ducts, and a wall is cooler there:
> [`solve_duct_heat_entry`](#from-the-inlet-on) follows the temperature from the inlet. No turbulence, and no buoyancy, which in vertical ducts can change the
> flow completely: [`galerkin.duct_buoyancy`](duct_buoyancy.md) solves both together.

## API and units

```python
from galerkin.duct_heat import solve_duct_heat
from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct

mesh = rectangular_duct_mesh(width=0.1, height=0.1, hartmann_number=100, field_axis="y")
flow = solve_mhd_duct(mesh, dynamic_viscosity=4.5e-4, electrical_conductivity=3e6, magnetic_flux_density=(0.0, 0.0245),
                      volumetric_flow_rate=5e-4, wall_sheet_conductance={"bottom": 7500.0, "top": 7500.0})
heat = solve_duct_heat(flow, thermal_conductivity=50.0, volumetric_heat_capacity=2.1e6,
                       inward_heat_flux={"right": 1e4})                                      # W/m^2, one side wall
heat.maximum_wall_temperature_rise, heat.axial_temperature_gradient, heat.wall_nusselt_number["right"]
```

| Input | Contract |
| --- | --- |
| flow | The `MhdDuctResult` of `solve_mhd_duct`, with a net flow rate |
| thermal_conductivity | W/(m K), `> 0`, scalar or per region, solid walls included |
| volumetric_heat_capacity | `rho c` in J/(m³ K), `> 0`, scalar or per region; that of a solid region is not used and may be 0 or left out |
| inward_heat_flux | `{tag: W/m²}`, the same at every point of the tag; negative cools |
| axially_uniform_heat | `{tag or tuple of tags: W/m}` per metre of duct, through walls that share **one temperature** round the section, as a thick or well conducting wall gives. Groups may not touch |
| heat_source_density | W/m³ besides the flow's own heat: a scalar, a region table, a callback of `(Q, 2)` positions, or the array of a flow's `heat_source_density()` ([below](#heat-in-a-plane-flow)), with `joule_heating` and `viscous_heating` off if it is this flow's own |
| joule_heating, viscous_heating | `True` by default; the heat of thin and solid walls is Joule heat |

Tags may share edges: each keeps all of its own, but two tags with a thermal condition may not share one, except within one group of `axially_uniform_heat`, where an edge counts once. Every other exterior edge is insulated, and so is a symmetry side of the flow. A wall kept at one temperature **along** the duct
is a different problem, in which the profile decays: `solve_duct_heat_entry` takes it.

The result has `temperature_rise` at the nodes and edge midpoints, **above the bulk temperature**, the mean over the section weighted with
`rho c u`. The bulk temperature itself grows by `axial_temperature_gradient` per metre from whatever it is at the inlet. Then
`wall_temperature_rise` (mean per wall, and per interface of liquid and solid), `maximum_wall_temperature_rise`,
`maximum_temperature_rise`, `nusselt_number` and `wall_nusselt_number`, `heat_rate_per_depth` (W per metre of duct, by origin) and
`relative_energy_balance`.

**Nusselt number.** `q D/(k dT)` with the hydraulic diameter D of the flow, the heat flux q into the liquid and the wall's mean temperature
above the bulk. Volume heat warms the wall as well, so with much Joule heat the number says little; use the temperatures. It is `None` where the walls let no net heat into the liquid.

## Model

Far from the inlet and with a heat input that does not change along the duct, `T = G z + T'(x, y)` and

    rho c u G - div(k grad T') = Q,      G = (heat of the walls + volume heat) per metre / (rho c · flow rate).

T' is quadratic on the flow's triangles. Q is taken from the current and the shear at the quadrature points, not from the mean of a
triangle: the square of a mean is too small. The heat of a flow therefore equals the power that drives it, the pressure's and the electrodes', to
rounding.

Between two plates with equal, uniform heat flux and without volume heat, `Nu = 4/∫F²` on the hydraulic diameter, with F the integral of the
velocity over its mean from the middle to the wall. A strong field flattens the profile: 8.235 without a field, 10.98 at Ha 20, 11.77 at Ha
100, 12 at most.

## From the inlet on

```python
from galerkin.duct_heat import solve_duct_heat_entry

entry = solve_duct_heat_entry(
    flow, positions=[0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0], inlet_temperature=600.0,                   # m, K
    thermal_conductivity=50.0, volumetric_heat_capacity=2.1e6,
    inward_heat_flux={"right": lambda z: 1e4 if z < 1.0 else 0.0})                                    # heated on the first metre
entry.maximum_wall_temperature, entry.bulk_temperature, entry.wall_nusselt_number["right"], entry.developed_length
```

This solves `rho c u dT/dz = div(k grad T) + Q` step by step downstream, with the same section, flow and properties. Heat may change
along the duct, and a wall may have a given temperature.

| Input | Contract |
| --- | --- |
| positions | Increasing distances from the inlet in m, in the direction of the net flow; the result is given there and **they set the steps** |
| inlet_temperature | K, uniform |
| inward_heat_flux, axially_uniform_heat | As above, or a callback of z for each |
| prescribed_temperature | `{tag: K or callback of z}` |
| heat_source_density | As above, but a callback takes `(positions (Q, 2), z)` |
| steps_per_interval | 4: equal steps between two positions; twice as many growing ones behind the inlet and behind a jump of the heating |

**Choose the positions.** Give them in a geometric row, about six for a factor of ten, from well before the first place that matters, and **one at every
jump of the heating**; a callback is never asked at a position itself. With only three positions, a factor of ten apart, the Nusselt number between plates was
off by up to 0.7 %.

- **Smooth peaks need positions too**, at least four across their width. Each step asks a callback twice, so a peak between two positions is
  missed or counted too much, and `relative_energy_balance`, which knows only the heat that was asked for, stays at rounding level.
  `HeatingSamplingWarning` compares the steps with the callback itself, integrated at 64 points an interval, and names the interval where they differ by more than 1 % of
  the whole; for the size that it gives, the callback is integrated more finely around jumps and narrow peaks. A source is compared over the section, so one that moves from one side to the other at the same total is named too. A peak narrower than about a fiftieth of an interval passes unseen.
- **Walls of given temperature**: the difference between wall and bulk falls exponentially, and long even intervals get it wrong, with 0.2 D Pe between the
  positions even in sign, while the Nusselt number is still right to 0.5 %; further on it goes too (8 % at z = 0.6 D Pe, Ha 100). Keep the row geometric and look at
  the difference only while it is well above zero. Where two such walls meet in a corner, the one named last has the corner.
- **Very near the inlet**, below about 1e-4 D Pe, the heated layer is thinner than the wall cells of `rectangular_duct_mesh`: at Ha 20 the review of this solver
  found the Nusselt number 10 % off at 1e-5 and 2.8 times too large at 1e-6. Refine the mesh at the wall there.

The result has `temperature` at every position, `bulk_temperature`, `wall_temperature`, `maximum_wall_temperature`, `maximum_temperature`, local
`nusselt_number` and `wall_nusselt_number`, `peclet_number` and `developed_length`: the first position from which on the mean
temperature above the bulk of **every heated wall**, and that of the hottest wall point, stay within 5 % of their developed values. One heated wall of
four takes far longer than all four: 0.19 to 0.31 D Pe in a square duct at Ha 20 and 100, against 0.014 D Pe between two plates heated alike.

**Conduction along the duct is left out**, in the liquid and in solid walls. It matters near the inlet, near jumps of the heating and at small Péclet
numbers `Pe = rho c U D/k`; `AxialConductionWarning` names a Péclet number below 50 and a jump of a heating, of a given temperature or of the source. How much it is, in a plane channel at Ha 20
heated from z = 0 or from the middle on, in per cent of the developed wall temperature above the bulk:

| Pe | wall above bulk, more than one D from the inlet or jump | the same within one D | wall temperature itself, more than one D away |
| --- | --- | --- | --- |
| 20 | 0.05 | 10; 32 at a jump | 11 |
| 50 | 0.29 | 5; 20 at a jump | 1.8 |
| 200 | 0.03 | 1.3; 9 at a jump | 0.12 |

The last column falls like 44/Pe²: heat that creeps upstream warms the liquid before it reaches the heated part, and that stays. The
column "within one D" counts from 0.006 D on; right at the inlet and at a jump the difference is larger. Well-conducting solid walls carry more heat along the
duct than the liquid: with walls that conduct 20 times better, 0.1 D thick, at Pe 200, the review found the wall 35 % off at 0.05 D from the inlet and 2 % beyond one D.

**A flow that runs backward somewhere is refused**, because the temperature there comes from downstream. Between perfectly conducting walls across the field
(floating conductors) the liquid does run back beside the side jets, by 0.2 % of the largest speed at Ha 100 and 4 % at Ha 1,000. With insulating or thin
conducting walls (c up to 0.1, Ha up to 1,000) none was found.

## Heat in a plane flow

```python
source = flow.heat_source_density()                   # of a solve_mhd_flow result; joule=False or viscous=False leaves one out
heat = solve_conjugate_heat(mesh, prescribed_velocity=flow, heat_source_density=source, element_order=2, ...)
```

`MhdFlowResult` and `MhdDuctResult` have `heat_source_density()`: W/m³ in an array of (triangles, quadrature points), the points at which
`solve_conjugate_heat` integrates. A result of a flow in a field given as a callback keeps the field's values for this, 768 bytes a triangle for a duct.
The array does not know its mesh: another mesh with as many triangles would take it without a word, so use it on the
flow's own. For a flow on a `region_submesh` put its rows at the kept triangles of the whole mesh, zero elsewhere. The heat of thin
walls is not in it; give it as `inward_heat_flux` from `wall_joule_power_per_depth`.

## Validation

Registered before the code was written; every gate is met. For sections the reference is a spectral solution of flow and heat of our own that shares
no code with the engine, with its own error (at most 1.5e-4) published first; it was checked against a double series, finite differences and the
plates. One author wrote both. **There is no comparison with an experiment.**

| Gate | Check | Measured | Limit |
| --- | --- | --- | --- |
| H1 | The flow's own heat integrated, against its powers, plane and duct | 2.2e-15 | 1e-12 |
| H2 | Plates, Ha 10 to 100: Nusselt number; temperature profile | ≤ 1.1e-5; ≤ 1.1e-4 | 1e-3; 2e-3 |
| H3 | Plates with Joule and viscous heat (95 and 98 % of all heat), c = 0 and 0.1, Ha 20: wall; profile; gradient | 4.1e-5; 1.5e-3; 6.3e-5 | 2e-3 |
| H4 | Order of the temperature, two conductivities | 2.99, 2.99 | 2.8 |
| H5 | Square duct, Ha 0, 20 and 100, c = 0 and 0.1, one wall temperature or uniform flux: Nusselt number | ≤ 3.2e-5 | 5e-3 |
| H6 | 2:1 duct, field at 30°, Ha 30, one heated wall: Nusselt number | 1.6e-6 | 1e-2 |
| H7 | Plane channel, Ha 20, developed: Nusselt number; bulk gradient | ≤ 1.0e-4; 1.3e-5 | 5e-3; 2e-3 |
| H8 | Solid walls with Joule heat, one heated outside: four wall temperatures | ≤ 3.6e-6 | 2e-3 |
| H9 | Heat balance; the flow's heat against pressure and electric power | 1.4e-13; 2.0e-15 | 1e-10 |
| H10 | Quarter against full section; heat doubled; flow reversed | 1.4e-13; 0; 0 | 1e-9 |
| H11 | Results of existing calls | identical to the last bit | equal |

Five injected faults each fail the gate registered for them: the square of the mean current, a gradient without the volume heat, the
area mean for the bulk, solid walls without heat, and a flux in place of one wall temperature.

### The entry

Registered separately, before its code, with a modal solution of our own as reference (exact along the duct, own error at most 1.2e-4). `z* = z/(D Pe)`.

| Gate | Check | Measured | Limit |
| --- | --- | --- | --- |
| E1 | Plates, Ha 0, 20, 100, uniform flux: Nusselt number at z* = 1e-3; 1e-2; 1e-1 | ≤ 6.2e-5; 7.9e-5; 6.7e-6 | 1e-2; 5e-3; 2e-3 |
| E2 | The same with walls of constant temperature | ≤ 2.2e-4; 2.2e-4; 6.6e-6 | 1e-2; 5e-3; 2e-3 |
| E3 | Far downstream against `solve_duct_heat`: temperature; gradient | 3.8e-8; 9.4e-12 | 1e-6; 1e-8 |
| E4 | Order along the duct | 2.05, 2.05, 2.09 | 1.9 |
| E5 | Square duct, c = 0.1, Ha 20 and 100, one side heated: Nusselt number and hottest wall | ≤ 8.7e-5 | 1e-2 |
| E6 | 2:1 duct, field at 30°, heated on a part of its length: hottest wall at five places | ≤ 7.6e-5 | 1e-2 |
| E7 | Heat balance | 1.0e-12 | 1e-10 |
| E8 | Solid walls far downstream | 7.3e-13 | 1e-6 |
| E9 | Conduction along the duct, wall above bulk beyond one D, Pe 50 | 2.9e-3 | 2e-2 |
| E9 | The same falls as Pe grows from 20 over 50 to 200: **registered, not met** | 5.4e-4, 2.9e-3, 2.6e-4 | falling |
| E11 | Results of `solve_duct_heat` | identical to the last bit | equal |
| S1 | `HeatingSamplingWarning` against the true error of the heat put in, nine heatings: there above 2 %, silent below 0.5 %, right interval | no exception | none |
| S2 | The size that the warning gives: smooth peaks | ≤ 1e-7 of the heating | 2e-3 |
| S2 | The same for a pulse a seventeenth of an interval long | 3.5e-5 (209 % said and true) | 2e-3 |
| S3 | The same peaks with positions as advised: largest wall temperature | ≤ 9.5e-5, no warning | 2e-2 |
| S4 | `developed_length`, seven heatings of plates, square and 2:1 ducts | the first position behind the exact length | that or the next |

S1 to S4 were registered after a review had found that missed heating went unnoticed and that `developed_length` took the mean over all walls. The size in S2 is the difference
of two integrals. At first both used 64 fixed points, which missed the gate for the short pulse (183 % said); the parts that hold a jump are now halved until the integral is known.

E9's second part was a wrong expectation: at Pe 20 the temperature is already developed one diameter behind the inlet, and conduction along the duct does not
change a developed profile; at Pe 50 it is still developing there. The wall temperature itself does fall, 11 %, 1.8 % and 0.12 %.

Of ten injected faults nine fail the gate registered for them; leaving the hottest point out of `developed_length` passes S4, because the heated wall's mean
settles later in all seven cases. The first six are Crank–Nicolson steps, the mean velocity for the profile, heating taken at the start of a step, an area mean,
solid walls that carry heat, and a callback of the wrong argument; the others are the warning compared with the asked heat, an interval off by one, and the mean over all walls.

Nusselt numbers of the square duct, all walls heated, for reference (spectral values):

| Ha | walls across the field | one wall temperature | uniform flux |
| --- | --- | --- | --- |
| 0 | | 3.6080 | 3.0874 |
| 20 | insulating | 5.0631 | 4.2207 |
| 20 | c = 0.1 | 5.5318 | 4.6203 |
| 100 | insulating | 6.0616 | 5.0577 |
| 100 | c = 0.1 | 8.2560 | 6.4642 |

## Limits

- No conduction along the duct, and a developed flow from the inlet on: where the liquid enters the magnet, the flow develops too.
- No buoyancy, turbulence or time dependence; constant properties.
- No thermoelectric currents. Between lithium and a steel wall they can be as large as the induced ones where the wall temperature varies.
- NumPy values only, no derivatives.
