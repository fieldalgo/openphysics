# Conjugate heat transfer in a laminar flow (`thermal.conjugate2d`, `thermal.conjugate3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/conjugate_heat.md)

[Documentation home](../../README.md)

`thermal.conjugate2d` and `thermal.conjugate3d` solve steady heat transfer through solids and a fluid that flows
past them. One document holds both: its `flow` block is a laminar Stokes or Navier–Stokes solve on the fluid regions
(the keys of [`flow.navier_stokes2d`](flow2d.md) and [`flow.navier_stokes3d`](flow3d.md)), and that velocity then carries heat
through the fluid while the solids conduct. The coupling is one way: the flow does not depend on the temperature.
The heat solve is [`galerkin.conjugate_heat`](../galerkin/conjugate_heat.md) in 2D and
[`galerkin.conjugate_heat3d`](../galerkin/conjugate_heat3d.md) in 3D, on one mesh of every region, with the
temperature continuous across each fluid–solid interface.

The limits are the engines': constant properties, laminar flow, no buoyancy, steady. A document that asks for more
is refused by name (see [Keys](#keys)).

Two examples:

- [`examples/simcase/conjugate_chip_channel.json`](../../../examples/simcase/conjugate_chip_channel.json) (2D): a
  silicon chip 3 × 1 mm on the floor of a 20 × 3 mm water channel, 1e7 W/m³ in the chip, water entering on the
  left at 5 mm/s and 300 K. 0.25 mm elements, P2, about 6 s. Studio's 2D physics page opens, edits and runs it
  ([Studio 2D physics](workspace.md#conjugate-heat-on-the-2d-page)).
- [`examples/simcase/conjugate_block_duct3d.json`](../../../examples/simcase/conjugate_block_duct3d.json) (3D): a
  copper block 2 × 2 × 0.6 mm on the floor of a 10 × 2 × 2 mm water duct, 1e8 W/m³ in the block, water entering
  at 10 mm/s and 300 K. 0.4 mm elements on the meshloom route (5,489 tetrahedra), P2, under a minute; its `accept` gives
  the size of the two warnings this mesh raises. Studio's 3D model page opens and runs it ([Studio 3D](studio_3d.md#conjugate-heat)).

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/conjugate_chip_channel.json"))
s = result.summary()
s["temperature_by_region"]["chip"]["maximum"]      # {"value": ..., "unit": "K"}
s["mixing_cup_temperature"]                        # per outflow boundary
s["energy_balance"]["relative_energy_balance"]
```

## Keys

The geometry is a version 1 block with one component: `2d` (planar, with a `depth`) for `thermal.conjugate2d`;
`3d` for `thermal.conjugate3d` (the layered and extruded routes of `thermal.steady3d` and the meshloom route
with named selections). Region and boundary names are those of the steady heat kinds.

A side of a geometry feature is named differently in the two: a 3D document writes a box's face directly
(`"water.x0"`), while a 2D document names a rect's side through a selection,
`"selections": {"w_in": {"boundary": "water.left"}}`, and then writes `"w_in"`; a bare `"water.left"` in a 2D
`physics` key is refused with that form in the message.

`materials.<m>` gives `thermal_conductivity` for every region. A material that also gives `dynamic_viscosity` is a
fluid: it needs `volumetric_heat_capacity` (ρc_p, J/(m³ K)) and, for Navier–Stokes, `mass_density`. Every property
is one constant; a temperature table or a model is refused at its path. A fluid with
`linear_expansion_coefficient` is refused (buoyancy is not modelled). A document needs at least one fluid region and
one solid region.

`physics.<n>`:

| Key | Meaning |
|---|---|
| `type` | `thermal.conjugate2d` or `thermal.conjugate3d` |
| `flow.model` | `flow.navier_stokes2d`/`3d` (default) or `flow.stokes2d`/`3d` |
| `flow.prescribed_velocity` | required: `{boundary: [x, y(, z)]}`, the inlets and any moving or no-slip walls of the fluid; in 2D an inlet may be a [profile](flow2d.md#velocity-profiles) |
| `flow.traction` | `{boundary: [x, y(, z)]}`, the outlets (a zero traction is an open outlet) |
| `flow.body_force_density` | `[x, y(, z)]` in N/m³, constant |
| `prescribed_temperature` | `{boundary: T}` |
| `inward_heat_flux` | `{boundary: q}` in W/m². Names that share edges may not both have one, nor both a `convection`; where a temperature is prescribed neither is taken |
| `convection` | `{boundary: {heat_transfer_coefficient, ambient_temperature}}` |
| `heat_source_density` | a value for every region, or `{region: value}` in W/m³ |
| `element_order` | 1 or 2 (default 2: P2 temperature, Taylor–Hood flow) |
| `stabilization` | `supg` (default) or `none` |

Names that share mesh edges must give them the same velocity, and a traction on edges with a prescribed velocity is refused.
A point that two names share, where an inlet meets a wall, takes the smaller velocity, so a wall keeps its points at
rest. The order of the keys does not matter (in the flow kinds the name written first keeps the point).
Every fluid face without a `flow.prescribed_velocity` or a `flow.traction` is a no-slip wall, also the rest of a side
that a selection names in part; `I-DEFAULT-BOUNDARY` names these boundaries. It keeps the points it shares with a named
boundary at rest. Only a `flow.traction` opens a face, so an inlet without one is refused (`E-CONTRACT` at
`physics.<n>.flow.traction`). This differs from [`flow.navier_stokes2d`](flow2d.md) and [`3d`](flow3d.md), where such a
face is stress-free. Before 2026-12-24 the runs left it open too, against this rule: a document that relied on it needs
a zero `flow.traction` there, and gives the earlier result with it. The fluid–solid
interface is always no-slip (the name `interface` is reserved). Every outer face without a heat condition is
insulated. The flow's corner rule is the flow kinds' (a fluid element with all its vertices on walls is split;
an inlet beside a wall carries the flow rate it prescribes).

A boundary through which fluid enters needs a `prescribed_temperature`, under its own name or that of a selection which holds it; a document whose inlet has none is refused
before meshing (`E-CONTRACT` at `physics.<n>.prescribed_temperature`, naming the boundary). If the solved flow also
enters through an outlet (backflow), the run warns `W-BACKFLOW-TEMPERATURE` with that boundary's share of the
inflow, and the mixing-cup temperature is taken on the net flow. It is judged on the names the document gives a flow
condition (a traction or a prescribed velocity), on their edges that no prescribed temperature covers: a geometry side
around an inlet's selection is judged through that selection, not as an outlet of its own (in 3D a name is judged as
a whole).

### Inlets

The temperature of an inlet is that of the entering fluid. Where a solid ends at the same place, name only the
fluid's part of the side:

- 2D: draw the duct as a feature and select its side, `"selections": {"entry": {"boundary": "duct.left"}}`.
- 3D, a lone `layers` feature: `<feature>.<layer>.domain.<x0|x1|y0|y1>` is the side of one layer, such as
  `stack.channel.domain.x0`. The names `left`, `right`, `bottom` and `top` hold the whole side, every layer included.
- 3D, the meshloom route: the same names, or a named selection.

An inlet on the fluid alone does not hold the points it shares with a solid: no fluid enters there. (Until 2026-12-24
it did, and that line alone took 80 % of the heat out of a heated copper plate, on every mesh from 1 to 0.06 mm.) A
temperature written for the solid's end holds these points. In the elements beside the solid the fluid then enters
partly at the solid's temperature, and beside a heated solid the results are too warm on a coarse mesh.
`W-INLET-TEMPERATURE` says so when the heat brought by the inlet's elements, summed without sign, is off by more than
1 % of the run's largest heat rate. **Start the duct before the solid.** Smaller elements do not replace that: they bring the
outlet to the heat balance, but a heated solid that conducts much better than the fluid gets colder with every finer mesh,
and its temperature does not settle ([how far off](multiphysics_document.md#a-cooled-part-in-2d)). For 2 mm of water at 20 mm/s over
a 1 mm copper plate heated by 2e4 W/m², where the outlet's rise is 1.196 K by the heat balance:

| Element (2D) | Outlet rise | Largest rise |
|---|---|---|
| 0.5 mm | 1.425 K | 14.88 K |
| 0.25 mm | 1.296 K | 13.39 K |
| 0.125 mm | 1.233 K | 12.57 K |
| 0.0625 mm | 1.208 K | 12.38 K |

`W-INLET-CONDUCTION`: the `prescribed_temperature` of an inlet conducts much of the heat. The warning gives the heat rate.

- It also holds a solid, as `left` does over a plate and a channel, and at least 1 % of the largest heat rate of the
  run goes through that end. In the example the plate loses 174 of 200 W/m there and its largest rise is 2.2 K. Name the
  fluid's part, or give both parts their temperature if the end is held in reality.
- At least 5 % goes upstream through the fluid, whether or not the inlet also holds a solid: 10 % at 2 mm/s in the example. Start the
  duct before the solid.

`W-PRESCRIBED-FLOW`: the solved flow rate through an inlet is more than 1 % off that of its
`prescribed_velocity`. Its end points keep the velocity of a wall or a solid, and it has too few elements to make up for it
(one element across a 2D duct loses a third, a 3D duct up to 43 %). Use a smaller `mesh.element_size`. The summary's `prescribed_flow` gives the
`requested` and the `actual` outward flow rate, as in [`flow.stokes2d`](flow2d.md) and [`flow.stokes3d`](flow3d.md).

`W-LAMINAR-LIMIT` (2D): the kind solves laminar flow only. When the fluid is one straight channel of one fluid with a
mass density (the whole fluid one rectangle, as [`flow.navier_stokes2d`](flow2d.md#reynolds-number-of-a-pipe-or-channel)
finds it, its walls the interface and the borders at rest), the summary gives `duct_flow`, and above a Reynolds number
ρ v D_h / μ of 2300, on the solved mean speed through the inflow end, the run warns at `physics.<name>`, with either
flow model. 2300 is the pipe's number; flow between plates usually turns turbulent at a higher one, so the warning errs
on the early side for a channel. The check and the summary entry are those of
[`thermal.transient_conjugate2d`](transient_conjugate_heat.md). A fluid of another shape gets no Reynolds number and
no warning, also where its flow is not laminar (see [Limitations](#limitations)).

`W-LAMINAR-LIMIT` (3D): the same for a fluid that is one straight round or rectangular duct, as
[`flow.navier_stokes3d`](flow3d.md#reynolds-number-of-a-straight-duct) finds it. A Navier–Stokes flow that does not converge there above 2300 is
refused with its Reynolds number in the text. Half and quarter models, whose symmetry plane is no wall of the fluid, get neither.

Refused by name (`E-CONTRACT`): `radiation`, `enclosure_radiation`, `natural_convection`, `buoyancy`,
`turbulence`, `initial_temperature`, and `thermal_conductivity` or `volumetric_heat_capacity` on the entry (they
come from `materials`). An axisymmetric component and `results.plots` are refused. The study is
`{"type": "single"}`. A 3D mesh with more than 300,000 temperature unknowns is refused before the solve
(`E-MESH-COUNT`), as is a flow above the flow kinds' bound.

## Results

`summary.json`:

- `temperature_by_region`: per region, the minimum and maximum over its temperature unknowns and the
  area- (2D) or volume-weighted (3D) mean.
- `inward_heat_rate`: the heat entering through each named boundary (W in 3D). In 2D every heat rate and flow rate
  is per metre of depth, and its key ends in `_per_depth` (`inward_heat_rate_per_depth` and so on). The heat of a point
  that two names fix is divided between them by the length (in 3D the area) of their edges there. It counted for the
  name written first until 2026-12-23: two 1.5 mm pads at 320 K side by side in the flow read 80.9 and 48.6 W/m in one
  order and 78.8 and 50.7 W/m in the other, and read 79.9 and 49.7 W/m in both now. The sum has not changed.
- `solid_to_fluid_heat_rate` and `solid_balance`: per solid region, the heat it gives the fluid and its own balance
  (source + heat in through its outer faces − heat to the fluid, relative to the largest term).
- `outward_enthalpy_flow`, `volumetric_flow_rate`, `mean_pressure` per flow boundary; `pressure_drop` (the
  flow-weighted mean pressure of the inflow boundaries minus that of the outflow boundaries);
  `mixing_cup_temperature` per outflow boundary.
- `mesh_dependent_mean_pressure`: the flow boundaries whose mean pressure has no limit as the mesh is refined, with the
  change of each halving. See [below](#the-pressure-drop-at-an-inlet-beside-a-wall).
- `energy_balance`: source, conductive and advective terms, the engine's two heat-rate identities and
  `relative_energy_balance`.
- `interface_by_solid`: per solid region that touches a fluid, its interface `length_per_depth` (2D) or `area`
  (3D), `mean_wall_temperature`, the heat rate to the fluid, two `reference_temperatures` (`inlet`: the mixing-cup
  temperature of all entering flow; `bulk_mean`: the mean of that and the mixing-cup temperature of all leaving
  flow) and `heat_transfer_coefficient_against_inlet` and `_against_bulk_mean`, Q / (A (T_w − T_ref)). Both are
  averages over that interface and depend on its length, the one against the inlet strongly, and on the heat other
  solids give the same fluid upstream; on a wall the fluid nearly reaches, the arithmetic bulk mean gives less than the local coefficient (a channel at the isothermal-wall
  limit: Nu 3.87 against the local 4.86). A coefficient is null, with `heat_transfer_coefficient_note`, when the
  flow enters at more than one temperature (two inlets at different temperatures, or flow coming back in through an
  outlet: the cup of all entering flow is then no temperature the wall sees), when the heat rate to the fluid is at
  rounding level, when the wall is warmer than the inlet in part and cooler in part, when the difference is at rounding level or of the other
  sign than the heat rate, or without entering flow.
- `temperature_beyond_given`: `below_coldest` and `above_hottest`, each with the coldest or hottest given
  temperature (prescribed and ambient), the solution's extreme, the `amount` beyond it, its `share_of_range`, the
  region and the place, and `warned` (the share exceeds the 1 % of `W-TEMPERATURE-OUTSIDE-DATA`); or `judged:
  false` with the reason when a heat source or flux allows such a temperature (a zero value counts as absent).
- `maximum_cell_peclet_number` (overall and per region), the flow model, element order and stabilization, the
  corner split, and `warnings`.
- `duct_flow` when the fluid is one straight channel (3D: round or rectangular duct) of one fluid with a mass density: shape, hydraulic
  diameter, the solved mean speed, the Reynolds number ρ v D_h / μ and the laminar limit; otherwise `null`. A water
  channel 30 × 9 mm at 2350/18000 m/s reads D_h 0.018 m and Re 2350.

The engine's documented Péclet limits give two warnings: `W-CELL-PECLET-UNSTABILIZED` (cell Péclet number above 1
with `stabilization: none`) and `W-CELL-PECLET-P1-SUPG` (above 1 with P1 SUPG, which loses an order where the
temperature has curvature). `W-ENERGY-BALANCE` (at `mesh.element_size`) is raised when `relative_energy_balance`
exceeds 1e-2, with the value: the mesh is too coarse for the flow, and the run should be repeated on a finer mesh and
compared. The limit was fixed before measuring; the 3D example at 1.6 mm (0.232) raises it, the 2D example (2.2e-3)
and the 3D example at its own 0.4 mm (5.25e-3) do not.
The balance's scale has a floor of 1e-9 of the enthalpy the flow carries through its boundaries (the summary's
`rounding_floor`): water at one temperature everywhere (no source) has only rounding in every term, and until
2026-12-25 it raised the warning with a relative balance of 1.0.
`W-TEMPERATURE-OUTSIDE-DATA` (at `mesh.element_size`) is raised when the temperature falls more than 1 % of its range below every
prescribed and ambient temperature without a heat sink, or rises above them without a heat source: the mesh does not resolve a layer. The 2D
example at 1 mm (299.84 K beside a 300 K inlet) and the 3D example at its own size (299.11 K) raise it. The 3D example is kept as
an example of the warning: at 0.3 mm the temperature falls to 298.64 K, so a slightly
finer mesh does not remove it. The 2D example at its own size does not raise the warning. See the engine's [Limits](../galerkin/conjugate_heat.md#limits).

### The pressure drop at an inlet beside a wall

A prescribed velocity jumps where the inlet meets a wall, and the pressure there goes as one over the distance r to the
corner: 2.1409 μU/r at a right angle, for a jump U along the wall. The mean pressure of the inlet therefore grows with the
logarithm of the element size, and so does `pressure_drop`. Halving the mesh between two walls a distance H apart adds
2.968 μU/H, every time; the sum has no limit, so a finer mesh does not settle it. A slot in a flat wall has 2/π = 0.6366 instead
of 2.1409.

`slow_flow_change_per_halving` is this change for the document's velocities and angles. It holds for a slow flow and is a
lower estimate where `cell_reynolds_number`, U h/ν with the inlet's edge length h at the corner, is above about 1.
`W-PRESSURE-DROP-MESH` (at `physics.<n>.flow.prescribed_velocity`) is raised when the change, times 1 + U h/(8ν) for the
inertia (not for `flow.stokes*`), exceeds 2 % of the pressure drop. Take the pressure gradient from `pressure` in `fields.npz` away
from the inlet. A flow driven by a `traction` at both ends has a limit, but the pressure approaches it slowly: it still changed by
1.1 % between 16 and 32 elements across.

Measured in a 2 × 10 mm water channel on uniform meshes, as shares of the predicted change (registered 2026-12-24):

| Case | Elements across | Change of the inlet's mean pressure per halving / predicted |
|---|---|---|
| Stokes, two walls | 8, 16, 32, 64 | 0.980, 0.991, 0.996 |
| Stokes, one wall and a lid | 8, 16, 32, 64 | 0.980, 0.991, 0.996 |
| Stokes, one wall rising at 30° | 12, 24, 48 | 0.973, 0.988 |
| Re 100 | 8, 16, 32, 64 | 1.56, 1.15, 1.03 |
| Stokes, 2 × 2 mm duct in 3D | 4, 8, 10 | 0.80, 0.98 |

The mesher does not halve every edge exactly, so single refinements of a document scatter around this: 1.5, 0.5 and 1.5 of it in the
first case.

`fields.npz` holds the region mesh, `temperature`, `heat_flux` and `cell_peclet_number` per element, and the
flow on its sub-mesh: `flow_triangles` (2D) or `flow_tetrahedra` (3D), `flow_edges`, `flow_node_to_node` (each flow
node's index in the region mesh, so its coordinates are `node_coordinates[flow_node_to_node]`), `velocity` (at the
flow nodes, then the edge midpoints) and `pressure` (at the flow nodes).
`simcase.solve_conjugate_heat3d(doc, mesh)` solves a 3D document on an existing mesh, and
`simcase.check_conjugate_heat3d(doc, mesh)` refuses as `run` does before the solve.

## Validation

[Published problems as documents](published_problems.md) compares this page's documents with published values.

**Interface coefficients and the temperature beyond the data (`tests/simcase/test_conjugate_heat_to_stress.py`,
registered 2026-12-24 before the code).** A laminar channel (Pe 100, Re 14) heated through a thin strip after an
insulated entry of 5 D_h, against an independent finite-difference solution of the same problem: at
k_s t_s / (k_f D_h) = 0.01 (heated 100 D_h; the reference's local Nu at the end is 5.384, uniform flux 5.385) Nu_Dh
against the bulk mean is 5.4290 (reference 5.4292) and against the inlet 0.84446 (0.84446); at 1e5 (heated 20 D_h;
local 4.867, isothermal wall 4.861) 3.8668 (3.8674) and 2.1805 (2.1807). h A (T_w − T_ref) = Q within 1e-12 in
2D and 3D. Of the cases fixed beforehand, the 2D example with P1, no stabilization and 20 times the inflow warns
(35 % of the range) and the flux-limit channel does not (6e-8); the 3D example warns at its own size (0.77 K, 4.4 %),
as above.

`tests/simcase/test_conjugate_heat.py` and `tests/simcase/test_studio_conjugate3d.py` hold the checks, registered
before implementation (2026-12-22). The closed form is plane Couette flow of height H over a solid layer of
thickness t, the fluid heated through the solid's floor by a flux q and leaving through an insulated top wall:
T = A x + f(y) + C with A = 2q/(ρc U H), f = q y³/(3 k_f H²) − q y/k_f in the fluid and slope −q/k_s in the solid
(L = 60 mm, H = 2 mm, t = 1 mm, U = 1 mm/s, k_f = 0.6, k_s = 2 W/(m K), ρc = 4.18e6 J/(m³ K), q = 2000 W/m²; the
Couette flow is driven by end tractions ∓μU/H). The error is the largest deviation over the nodes with
0.4 L ≤ x ≤ 0.6 L, C fitted, relative to the span of f. Measured on Linux, 2026-12-22:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| K1 | `run` against the flow solve on the fluid sub-mesh and then `solve_conjugate_heat[_3d]` called with the test's own arguments; 2D and 3D, P1 and P2 | SHA-256 of temperature, velocity and pressure identical | 4 of 4 identical |
| K2 | 2D closed form, unstructured h = 1, 0.5, 0.25 mm (H/2, H/4, H/8) | P2 (SUPG and none) ≤ 1e-3 at H/8 and observed order ≥ 1.8 over the last pair; P1 reported | P2 SUPG 6.64e-4, 1.93e-4, 2.55e-5 (orders 1.78, 2.92); P2 none 8.42e-4, 1.64e-4, 2.22e-5 (2.36, 2.88); Navier–Stokes equals Stokes. P1 SUPG 1.27e-2, 7.85e-3, 2.42e-3 (0.69, 1.70); P1 none 1.31e-2, 5.44e-3, 1.70e-3 (1.27, 1.68) |
| K3 | 3D closed form on layers in z, h = 1.5, 0.75, 0.375 mm (see below) | P2 SUPG ≤ 3e-3 at the finest and order ≥ 1.5 over the last pair; P1 reported | P2 3.39e-3, 7.83e-4, 1.29e-4 (orders 2.12, 2.61; 111 s at the finest). P1 3.78e-2, 1.68e-2, 5.16e-3 |
| K4 | the engine's two heat-rate identities, every run of K1–K3 and the examples | ≤ 1e-10 of the absolute sums | ≤ 2.1e-13 |
| K4 | `relative_energy_balance`, the closed forms (2D at 1, 0.5, 0.25 mm; 3D at 1.5, 0.75 mm), P1 and P2 | P1 ≤ 1e-6; P2 ≤ 1e-3 on the finest mesh | ≤ 6.3e-14 |
| K4 | `relative_energy_balance`, 2D example at 0.125 mm (P2) | ≤ 1e-3 | 1.10e-4 |
| K4 | `relative_energy_balance`, 3D example at 0.4 mm (P2), the finest of its registered ladder | ≤ 1e-3 | 5.25e-3: registered, not met |
| K5 | 2D example at 0.5, 0.25, 0.125 mm: the outlet mixing-cup rise | successive differences shrink by a ratio ≥ 2 | 0.4896, 0.4796, 0.4784 K (ratio 8.63) |
| K5 | 2D example at 0.5, 0.25, 0.125 mm: the chip's largest temperature rise | ratio ≥ 2 | 4.6143, 4.6176, 4.6247 K (ratio 0.47): registered, not met since the inlet carries the flow rate it prescribes (see below) |
| K5 | 3D example at 1.6, 0.8, 0.4 mm, the same two values | ratio ≥ 2 | rise 16.161, 14.812, 16.830 K (ratio 0.67); mixing cup 2.766, 2.022, 1.585 K (ratio 1.70): registered, not met |
| K6 | refusals: each key beyond the limits, a fluid expansion coefficient, a temperature table, an inlet without a temperature, no fluid or no ρc, an axisymmetric component, plots, a 3D mesh above the temperature bound | code and path | all |
| K6 | warnings: `W-CELL-PECLET-UNSTABILIZED`, `W-CELL-PECLET-P1-SUPG`, `W-BACKFLOW-TEMPERATURE` | raised where the case asks, not on the example | all three; backflow share 0.3 to 0.7 of the inflow |
| K7 | injections: (b) the interface not a wall; (c) the corner split skipped; (d) the pressure drop with inlet and outlet swapped; (e) the solid's source moved into the fluid | caught by K1–K6 | (b) refused as no-slip; (c) refused (`E-CONTRACT`); (d) differs from the independent pressure drop; (e) the chip's balance 0.957 against 1.2e-12 |
| K7 | injection (a): the fluid's ρc given to the solid | caught by K1–K6 | not caught: the temperature is identical bit for bit, since ρc multiplies u = 0 in a solid. Registered, not met |
| Studio | the 3D example at 0.8 mm through Studio's 3D route | SHA-256 of every array equal to `solve_conjugate_heat3d` on the kept mesh and to `simcase.run`; record equal to the direct one; surface fields against numpy rel ≤ 1e-6 | 12 of 12 arrays identical; record equal; 4.8e-8 and 2.9e-8 |
| Examples | each on this machine (4 cores) | ≤ 2 min | 2D 5.5 s, 3D 48.6 s; the 3D one opens and runs in Studio (37 s, both fields drawn) |

Departures from the registration, recorded as found:

- K3 used 1.5, 0.75 and 0.375 mm: H/8 = 0.25 mm gives 496,701 flow unknowns, above the flow kinds' bound of
  300,000, and 0.375 mm is the finest halving ladder under it.
- The registration named the fluid's expansion key `thermal_expansion_coefficient`; the materials registry's key is
  `linear_expansion_coefficient`, and that is what a fluid is refused for (corrected after the registration).
- The 2D example test also compares the mixing-cup temperature with ρc-weighted hand sums of the outlet flux. They
  agree within twice the relative energy balance; this tolerance was set after measuring (post hoc).

Post hoc, after the 3D example missed K5 and K4: the same example at 0.8, 0.4 and 0.2 mm (31,281 tetrahedra at
0.2 mm, 18 minutes). The block's rise is 14.812, 16.830, 17.207 K (ratio 5.36) and the mixing-cup rise 2.022, 1.585,
1.510 K (ratio 5.85), so the example converges once the coarsest level resolves the duct; `relative_energy_balance`
is 2.23e-3 at 0.2 mm, still above 1e-3 (heat-rate identities 1.7e-12). These runs do not change the registered
verdicts above.

The chip's rise of the 2D example met K5 (4.6786, 4.6493, 4.6405 K, ratio 3.31) while the inlet lost part of its flow
in the elements beside the walls: 4.2 % at 0.5 mm, halved with h. That first-order loss set the differences. The inlet
now carries the prescribed flow on every mesh, as in the 2D flow kinds, and the outlet's rise is much closer to its
limit. What is left in the chip's rise is small and not yet in its asymptotic range at 0.5 mm: at 0.0625 mm (post hoc)
it is 4.6289 K, so 0.25 mm is within 0.3 % of it. The last two differences, 0.0071 and 0.0042 K, have the ratio 1.68.

Why the other K4, K5 and K7(a) items above fail, and what follows: the 1.6 mm level has under two
elements across the 2 mm duct, too coarse for the flow, and the P2 balance follows the flow's discrete divergence,
which shrinks slowly with h. Judge a 3D result by its energy balance and a second, finer mesh. The kind reads ρc only
for fluid regions and u = 0 in a solid, so injection (a) changes nothing that a check could see; no check is added
for it.

## Going on to thermal stress

In 3D, a multiphysics document carries the solved temperature of the solids to a `mechanics.thermoelastic3d` entry with one
coupling: [a part that a fluid cools](multiphysics_document.md#a-part-that-a-fluid-cools). The structure is the solid part of
this mesh. A second coupling carries [the force of the fluid](multiphysics_document.md#the-force-of-the-fluid-on-the-part), its
pressure and friction. The heat source may itself come from a current that an `electric.steady3d`
entry solves in the conductors: [a part that a current heats and a fluid
cools](multiphysics_document.md#a-part-that-a-current-heats-and-a-fluid-cools). The conductors' temperature can go back to the
[conductivity of that current](multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature).

Two other ways: the summary's `interface_by_solid` gives a heat-transfer coefficient and its reference
temperature, which can be written as `convection` of [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)
for the same heated length and flow; and in Python the solved temperature of a solid goes to the elastic solve
directly, as the coupling does it:

```python
import numpy as np
from galerkin.conjugate_heat3d import region_submesh_3d
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

r = simcase.run(doc)                                   # a thermal.conjugate3d document
block = list(r.mesh.region_names).index("block")
kept = np.unique(np.asarray(r.mesh.tets)[np.asarray(r.mesh.regions) == block])
solid = region_submesh_3d(r.mesh, ["block"])           # its nodes are r.mesh.nodes[kept]
stress = solve_thermoelasticity_3d(solid, temperature=np.asarray(r.heat.temperature)[kept],
                                   stress_free_temperature=300.0, linear_expansion_coefficient=17e-6,
                                   youngs_modulus=110e9, poisson_ratio=0.34, prescribed_displacement=supports)
```

In 2D, `thermal.conjugate2d` gives the temperature of its solids to `mechanics.thermoelastic2d` the same way, without the force and without a current:
[a cooled part in 2D](multiphysics_document.md#a-cooled-part-in-2d). In Python that is `galerkin.conjugate_heat.region_submesh` and
`galerkin.thermoelasticity.solve_thermoelasticity`.

What does not join: `thermal.transient_conjugate2d` takes no part in a multiphysics document.

## Limitations

- **Solids that meet along an edge or at a point only** pass heat that depends on the mesh. `thermal.conjugate3d` [tells of it](thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point), `W-CONTACT-WITHOUT-AREA`; the 2D documents do not.
- Constant properties, laminar flow, no buoyancy, steady, one way: the flow does not see the temperature.
- The chip's rise of the 2D example changes by 0.15 % per halving of the mesh, without the registered ratio (K5).
- The 3D example does not converge in its registered ladder (K5) and its energy balance at 0.4 mm is 5.25e-3
  (K4). The 2 mm duct with 1.6 mm elements is too coarse to resolve the flow, and the balance follows the P2 flow's
  discrete divergence. Use the balance and a second mesh to judge a 3D result.
- The fluid's ρc in a solid has no effect (K7a), so no check can detect a solid given a fluid's heat capacity; the
  kind reads ρc only for fluid regions.
- `W-LAMINAR-LIMIT` reads only a fluid that is one whole rectangle. A heat sink with two channels, or a bent channel,
  gets no `duct_flow` and no warning, here and in `thermal.transient_conjugate2d`, even at a Reynolds number of 5000 on
  one channel's hydraulic diameter: water 30 × 9 mm split by a 20 mm fin into two 4 mm channels at 0.625 m/s, and a
  5 mm channel bent by 90° at 0.5 m/s, were both silent in both kinds (`flow.stokes2d`). Judge the Reynolds number of
  such a fluid yourself. In 3D the fluid must be one whole round or rectangular duct, in the same way.
- A 3D mesh is bounded by 300,000 temperature unknowns and by the flow kinds' bound of 300,000 flow unknowns.
- Studio's 3D page shows and runs a 3D document but does not edit its keys. Studio's 2D physics page edits a 2D
  document's values (not its shapes) and runs it, with a mesh of at most 20,000 triangles.
