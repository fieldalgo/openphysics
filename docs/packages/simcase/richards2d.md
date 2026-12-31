# 2D variably saturated flow in soils (`flow.richards2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/richards2d.md)

[Documentation home](../../README.md)

One document type solves water flow through a variably saturated soil (the Richards equation) in 2D, per metre of
depth, from a JSON file, on [`galerkin.richards`](../galerkin/richards.md):

| Study | Engine |
|---|---|
| `{"type": "transient", "time": ...}` | `solve_richards`: backward Euler, modified Picard or Newton, steps halved on failure |
| `{"type": "single"}` | `solve_steady_richards`: Newton with continuation in the boundary data |

The type is headless: it runs from Python (`simcase.run`) and the command line, not in Studio. The examples are
`richards_rain_ditch` (`python -m simcase example richards_rain_ditch`): rain on a block of sand above a water table,
draining to an empty ditch (the largest outflow into the ditch is that of the first step and grows as the step shrinks, +11 % at half the
step and +32 % at an eighth, because the ditch is empty from the first instant; the outflow summed over the run changes by 0.4 %); and
[`richards_dam_rain.json`](../../../examples/simcase/richards_dam_rain.json): a loam dam between a pool and a tailwater, with rain and then
evaporation on its crest and its sloped downstream face ([below](#atmospheric-boundary-and-water-level)).

## Geometry and mesh

| Form | Geometry | Mesh | Soil written in |
|---|---|---|---|
| rectangle | the flat block, or a version 1 `2d` component with no features and no background material | `mesh.subdivision_count [nx, ny]` (`galerkin.rectangle_mesh`, sides `left`, `right`, `bottom`, `top`; at most 400,000 triangles) | the physics entry (`soil_model`, `specific_storage`) |
| regions | one version 1 `2d` component: background material, features with materials, voids, `boundary_tags`, boundary selections | `mesh.element_size` and mesh controls (the region mesher) | `materials.<m>` |

- The rectangle grid is non-obtuse, where the engine's lumped scheme is monotone; the region mesher's triangles are not
  guaranteed to be.
- A void feature is impermeable; its border is the boundary name `outer`.
- **Per metre of depth only.** Every integrated output is per metre of depth. A `depth` other than `null` is refused
  (`E-CONTRACT` at `geometry.depth` or `geometry.components.<c>.depth`). An axisymmetric or 3D component, or more than
  one component, is refused.

## Keys

### Soils

```json
"soil_model": {"type": "van_genuchten_mualem", "residual_water_content": 0.102, "saturated_water_content": 0.368,
               "van_genuchten_alpha": "3.35 1/m", "van_genuchten_exponent": 2, "pore_connectivity": 0.5,
               "saturated_hydraulic_conductivity": "9.22e-5 m/s"},
"specific_storage": "1e-4 1/m"
```

| `soil_model.type` | Required | Optional |
|---|---|---|
| `van_genuchten_mualem` | `residual_water_content`, `saturated_water_content`, `van_genuchten_alpha` (1/m or 1/cm), `van_genuchten_exponent` (> 1), `saturated_hydraulic_conductivity` (`m/s`, `mm/day`, `cm/day` or `m/day`) | `pore_connectivity` (absent: 0.5, Mualem) |
| `exponential_gardner` | `residual_water_content`, `saturated_water_content`, `gardner_alpha` (1/m or 1/cm), `saturated_hydraulic_conductivity` | none |

- A missing parameter of the law is `E-PROPERTY-MISSING`; a parameter of the other law is `E-UNREAD`;
  `residual_water_content >= saturated_water_content` is `E-DOMAIN`. The registry checks each value's unit and domain.
- `specific_storage` (1/m, `>= 0`) is not part of either law; absent, it is 0. A steady study has no storage: a given
  value is checked and noted (`I-UNUSED-PROPERTY`).
- Regions that name the same material get one soil. Library materials (`physmat:`) are refused.

### Gravity

`gravity_direction` is **required**: two bare numbers, the unit vector along gravity (`[0, -1]` when y is up), or
`[0, 0]` for no gravity. It must have unit length to 1e-12 or be zero (`E-DOMAIN`). `gravitational_acceleration` is
refused by name: the magnitude of g does not enter the head form.

### Boundaries

| Key | Value | Notes |
|---|---|---|
| `prescribed_pressure_head {name: value}` | `m` or `cm`, a constant or (transient) a time table | held at the name's nodes at the end of every step |
| `inward_volumetric_flux {name: value}` | `m/s`, `mm/day`, `cm/day` or `m/day`, positive into the body; constant or time table | each step takes the table's mean over the step |
| `rainfall_rate {name: value}` | `mm/h`, `mm/day`, `cm/day`, `m/day` or `m/s`, `>= 0`; constant or time table | rain falling along `gravity_direction` (below) |
| `free_drainage [names]` | boundary names | outflow `K(h) g_hat · n`; an edge facing against gravity is refused |
| `seepage_face [names]` | boundary names | `h = 0` while seeping, no flow otherwise (the engine's node-by-node rule) |
| `atmospheric_boundary {name: entry}` | `rainfall_rate`, `potential_outward_volumetric_flux` (each `mm/h`, `mm/day`, `cm/day`, `m/day` or `m/s`, `>= 0`; constant or time table), `critical_pressure_head`, `ponding_pressure_head` (`m` or `cm`) | the engine's switching rain and evaporation surface ([below](#atmospheric-boundary-and-water-level)) |
| `water_level_elevation {name: value}` | `m` or `cm`, a constant or (transient) a time table | a free water surface: held below it, a seepage face above it ([below](#atmospheric-boundary-and-water-level)) |

- A time table is `{"waveform": "table", "time": ..., "values": ...}`: linear between its points and held at both
  ends, at least two points, increasing times. A steady study refuses tables (`E-VALUE-FORM`).
- **Each boundary name takes one condition.** A name under two keys, or listed twice, is refused at the second path.
  Two names that hold the same edges with different heads are refused at the second name; two names that hold the
  same edges under flux, rain, drainage or seepage keys are refused by the engine (`E-CONTRACT` at the physics entry,
  naming both).
- **Untagged boundaries carry no flow** (an impermeable boundary or a water divide): each side or tag that no key
  names gets `I-DEFAULT-BOUNDARY` at `physics.<n>.<side>`, part by part where a selection covers part of it. The
  summary says `"other_boundaries": "no flow"`.
- Refused by name (`E-KEY-UNKNOWN`): `rain` (write `rainfall_rate`), `outward_volumetric_flux`,
  `prescribed_pore_pressure`, `prescribed_pressure` and `initial_pore_pressure` (a Richards document is in pressure
  head), `water_level` and `water_level_height` (write `water_level_elevation`); in an `atmospheric_boundary` entry `evaporation_rate` and
  `potential_evaporation_rate` (write `potential_outward_volumetric_flux`), `ponding_depth` (write
  `ponding_pressure_head`) and `runoff` (a result).

**What rain means.** Rain is a non-negative rate of water falling along `g_hat`, per unit horizontal area (what a rain
gauge reads). On an edge with outward normal `n` it enters as `q = R max(0, −g_hat · n)`: a flat top takes `R`
exactly, a slope takes `R` times its horizontal extent, a vertical edge nothing (`I-RICHARDS-RAIN-SIDEWAYS` at the
name says how many of its edges lie along gravity; give `inward_volumetric_flux` for water entering a side). An edge that faces along gravity (an
overhang) is refused after meshing, and rain with `gravity_direction [0, 0]` before. A time table of a flux or of rain
is passed to the engine as an object with the table's exact integral, so each step takes the mean of the table over
the step and the cumulative inflow is the water the table delivers (the example's step from 120 to 125 min, where the
rain falls from 10 to 0 mm/h, takes 5 mm/h). Heads are read at the end of each step.

### Atmospheric boundary and water level

```json
"atmospheric_boundary": {
  "crest": {"rainfall_rate": {"waveform": "table", "time": {"unit": "h", "values": [0, 2, 2.01]},
                              "values": {"unit": "mm/h", "values": [10, 10, 0]}},
            "potential_outward_volumetric_flux": {"waveform": "table", "time": {"unit": "h", "values": [0, 2, 2.01]},
                                                  "values": {"unit": "mm/h", "values": [0, 0, 0.3]}},
            "critical_pressure_head": "-150 m", "ponding_pressure_head": "0 m"}},
"water_level_elevation": {"left": "1.8 m", "right": "0.3 m"}
```

**An atmospheric entry** gives `rainfall_rate`, `potential_outward_volumetric_flux` (the potential evaporation) or
both; an absent one is 0. Its potential is `R(t) − E(t)` and the engine applies it while the soil can take or give it
(the engine's [atmospheric boundary](../galerkin/richards.md#atmospheric-boundary-and-water-level)): a node that would
rise above `ponding_pressure_head` (default 0 m, at most 0.1 m) is held there and the rest runs off at once, and where
`R − E < 0` a node that would fall below `critical_pressure_head` (default −150 m, at least −1e4 m) is held there and
the evaporation it cannot supply is the deficit. There is no surface storage and no run-on: runoff is removed and
reported, not routed downslope.

**What the two rates mean** (post hoc, review: one key, one meaning):

| Key | Per | On an edge of outward normal `n` |
|---|---|---|
| `rainfall_rate` | horizontal area, as a rain gauge gives it (the same meaning as the top-level `rainfall_rate`) | `R max(0, −g_hat · n)` per surface length: a flat top takes `R`, a 30° slope `R cos 30°`, a vertical side nothing (`I-RICHARDS-RAIN-SIDEWAYS`); an edge facing down is refused |
| `potential_outward_volumetric_flux` | area of the surface, as its name says | `E` per surface length on every edge, sloped or vertical, not projected |

The example gives its crest and its 1:1 slope the same 10 mm/h of rain and 0.3 mm/h of evaporation; the slope takes
10 × cos 45° = 7.071 mm/h of rain per surface length without the document writing it. A table of either rate is passed with the exact integral of `R − E`, so each step takes
the potential's mean over the step; a step inside which `R − E` changes sign sees only that mean, raises
`W-RICHARDS-SIGN-CHANGE` at the name, and the summary says so in one line (`atmospheric_sign_change_note`, naming the
name and the steps).

**What a step does not see** (post hoc, review). A rate table enters each step as its mean over the step, and a level
or head table is read at each step's end. A storm of 60 mm/h for one hour on a loam of `K_s` 10.4 mm/h ran off
19.2 mm on fine steps (an independent solver 20.3 mm) and 0.0 mm on daily or 6 h steps, with nothing said. Before the
solve the document now raises:
- `W-RICHARDS-STEP-PEAK` at a rain or inward-flux table (top level or atmospheric) whose part above the saturated
  conductivity `K` of the soil at the name that the steps' means hide is more than 1 % of the table's total:
  `H = Σ_e L_e Σ_k [∫ max(f_e R − K_e, 0) dt − Δt max(f_e R̄_k − K_e, 0)] > 0.01 Σ_e L_e f_e ∫ R dt`, edge by
  edge with its length `L_e`, its rain projection `f_e` (1 for a flux) and the `K_s` of its element's soil `K_e`
  (so a name over two soils is judged on each), the integral exact for the table (registered after the re-check, before the code; it replaced a
  rule of 2 times the step's mean, which missed 20 mm/h for 13 h in a daily step, 0.0 against 64.5 mm of runoff,
  and warned the same rain on hourly steps, whose hidden part is 0.02 mm);
- `W-RICHARDS-STEP-PEAK` at a water-level or head table that goes beyond both its step-end values inside a step by
  more than 0.1 of the table's range (a level that rises and falls back inside a step was lost: an inflow of
  3.6e-12 m² against 0.108 m² on the review's case);
- `W-RICHARDS-SIGN-CHANGE` at an atmospheric name whose `R − E` takes both signs over a step with a table time
  inside it.

Each names the hidden amount and its share (or the excursion), the step that hides most with its peak and mean, and
the table's times inside those steps as the study times to add; the study's times are the document's and are not changed. Both are late warnings: `--strict` exits 3
unless `accept` names them with a reason. An evaporation table is not judged this way.

**The evaporation limit and the mesh** (post hoc, review). Where evaporation is held at the critical head, the
evaporated amount depends on the height of the surface elements, at first order: the top element dries as a whole
before the limit holds, while the true drying layer is thin. On the review's loam column (6 mm/day for 10 days,
`h_crit` −150 m) the run evaporated 25.0, 20.5, 17.1 and 15.8 mm on 0.1, 0.05, 0.02 and 0.01 m elements against
14.4 mm. The measured rule: each time a surface node dries to its critical head, the run evaporates about
`d (θ_wet − θ(h_crit))` per unit length too much, `d` the height of the elements over the surface and `θ_wet` the
node's largest water content since the start or its previous limited step. On 256 one-dimensional cases (1 m
columns of Carsel–Parrish sand, loam, silt loam and clay loam from −1 and −0.3 m, 6 and 2 mm/day for 10 and 30
days, `h_crit` −150 and −10 m, hourly steps, top elements 0.01 to 0.1 m, against a reference extrapolated from
0.000625 and 0.0003125 m) the true excess was 0 to 1.76 times this estimate:

| Soil | `h_crit` | true excess at 0.1 / 0.05 / 0.02 / 0.01 m (from −1 m, 6 mm/day, 10 days) | reference | true / estimate, the soil's 32 runs at this `h_crit` |
|---|---|---|---|---|
| sand | −150 m | +1385 % / +777 % / +346 % / +189 % | 0.03 mm | 1.00 to 1.76 |
| sand | −10 m | +778 % / +478 % / +235 % / +130 % | 0.03 mm | 0.57 to 1.40 |
| loam | −150 m | +157 % / +86 % / +37 % / +19 % | 10.12 mm | 0.04 to 1.30 |
| loam | −10 m | +75 % / +38 % / +15 % / +6 % | 9.96 mm | 0.06 to 0.81 |
| silt loam | −150 m | +106 % / +58 % / +25 % / +13 % | 19.41 mm | 0.00 to 1.23 |
| silt loam | −10 m | +41 % / +20 % / +6 % / +2 % | 18.71 mm | 0.00 to 0.70 |
| clay loam | −150 m | +121 % / +66 % / +28 % / +14 % | 13.77 mm | 0.03 to 1.17 |
| clay loam | −10 m | +43 % / +20 % / +6 % / +2 % | 12.98 mm | 0.07 to 0.64 |

The ratio is below 1 where the true run barely reaches its limit (a wet start, a weak potential) and above 1 on sand,
whose excess falls more slowly than first order. After the run, each atmospheric name with a node that dried to its
critical head gets the estimate, its bound (1.76 times it) and the bound against the amount less the bound:
`W-RICHARDS-EVAPORATION-RESOLUTION` above 10 %, with the element height that brings the bound to about 10 %, else
`I-RICHARDS-EVAPORATION-RESOLUTION` with the size. The warning can come where the true excess is smaller (loam at
`h_crit` −10 m on 0.01 m elements: +6 %, bound 24 %); the amount is never corrected. `resolution_check` compares the
evaporated amount on the refined run. A steady run is not judged this way.

That rule starts only where a surface node reaches the critical head; on a thick surface element it often never does
while a resolved surface would be limited (the re-check: 12.0 mm against 7.5 mm on 0.2 m elements, no node
limited). Registered after the re-check, before the code: at each step that a node ends in the flux state with an
evaporation demand `E` (per area of the surface), `Z = ∫_{h_crit}^{h} dh / (γ + E/K(h))` is the height over which a
steady upward flux `E` takes the node's head `h` to `h_crit` (`γ` the gravity component along the surface's normal;
64-point Gauss–Legendre in `log |h|`, within 7.6e-7 of 128 points). Where `Z` is less than half the element height
`d`, a resolved surface would be at its limit within the element: that node-step's evaporation `l E Δt` is at risk.
The warning takes the at-risk amount and the bound above together against the amount less both.

**A water level** is the elevation of a free water surface along `−gravity_direction` from the coordinate origin, in
`m` or `cm`, a constant or (transient) a table read at the end of each step. The name's nodes at or below it are held at
`h = z_w − z`; the others follow the seepage rule, so the face above a tailwater is a seepage face and the face above
a pool carries no flow while `h < 0`. A level outside the body's height range (the smallest and largest node elevation,
inclusive) is `E-DOMAIN` at the value, naming the range. The base quantity is the signed `elevation`, so a level
may lie at or below the coordinate origin (post hoc, review: the first build took `height`, whose domain `> 0` refused
it). With `y = 0` at the ground surface, a water table 1.2 m deep is written `"water_level_elevation": {"left": "-1.2 m"}`.
`water_level_height` is refused with the key to write. `W-RICHARDS-HEAD-NOT-LEVEL` is never raised for a water level.

**Rules.** Each name takes one condition (a name under `atmospheric_boundary` or `water_level_elevation` and another key
is `E-CONTRACT` at the second path); `gravity_direction [0, 0]` is refused with either key; a steady study refuses
tables (`E-VALUE-FORM`) and accepts an atmospheric or water-level name as its level. The engine's corner rules (an
atmospheric node shared with a seepage or water-level node needs `ponding_pressure_head` 0; two atmospheric names at a
node need equal limits) are `E-CONTRACT` at the physics entry before the first step.

### Initial state and studies

- Transient: `initial_pressure_head` (`m` or `cm`) or `initial_water_table` (a point `[x, y]` on a hydrostatic water table,
  `h0 = g_hat · (x − p)` at the nodes); one of them is required, both are refused. A start saturated everywhere with
  no storage and no head or seepage name is refused after meshing.
- `study.time`: at least two increasing instants, at most 20,001; each interval is one backward-Euler step. Times
  (here and in time tables) take the `time` menu, `day` (86400 s) included; the symbol `d` is refused with "write
  day".
- Steady: the initial state, if given, is the engine's Newton guess; without one the engine chooses it (where only
  free drainage sets the level, the unit-gradient state: [the engine](../galerkin/richards.md#free-drainage-default-guess)). A steady document needs a prescribed head,
  seepage face, free drainage, atmospheric or water-level name (`E-CONTRACT` at the physics entry).
- **Steady evaporation near its limit** (post hoc, review 6): a soil can lift only a limited flux from a water
  table, and above it the solve is refused with a sentence that the soil may not supply it. Near that limit the head at
  the top is very sensitive to the mesh: 1 mm/day out of a 1 m silt column gives −3.17 m with 10 cells, −4.79 m with 50
  and −5.10 m with 200, against −5.126 m from the 1D ODE (an independent review measured −2.190, −2.507 and −2.529 m on
  its own soil).

### Solver options

Passed to the engine only when the document gives them; the summary's `engine_options` records every option as used
(the document's value, else the engine function's own default).

| Key | Study | Engine default |
|---|---|---|
| `nonlinear_solver` (`picard`, `newton`) | transient | `newton` (from the engine's amendment 3) |
| `head_tolerance` (`m` or `cm`), `residual_tolerance` | both | `null` (1e-8 m), 1e-10 |
| `iteration_limit` | both | 100 |
| `step_halvings` | transient | 8 |
| `seepage_passes` | both | 20 |
| `continuation_steps` | steady | 4 |

`accept` (`{code: reason}`) on the physics entry acknowledges `W-RICHARDS-PONDING`, `W-RICHARDS-HEAD-NOT-LEVEL`,
`W-RICHARDS-RESOLUTION`, `W-RICHARDS-STEP-PEAK`, `W-RICHARDS-SIGN-CHANGE`, `W-RICHARDS-EVAPORATION-RESOLUTION`,
`W-RICHARDS-FRONT-RESOLUTION`, `W-RICHARDS-RUNOFF-NOT-JUDGED` and `W-RICHARDS-STEP-ERROR`.
These warnings are raised during the run, and `simcase run --strict` exits 3 while one is
unacknowledged. The results are still written.

`element_order` (P1 only), `time_integration` (backward Euler only), `mass` (lumped storage only) and
`fluid_source_density` (no source term) are refused (`E-CONTRACT`); so is `results.plots: true`.

### Step check

**`step_check: true`** (transient only, opt-in) estimates the time-step error of the run: the engine's
[step check](../galerkin/richards.md#step-check-step_check). The document is solved at its study instants and again with every
interval halved, and **the results are those of the halved run**: the summary, the fields and the plots carry the
midpoints. Without `step_check` the same document gives a different answer, that of the instants as written. It takes
about three times the work of the run.

- An estimate above 3 % raises `W-RICHARDS-STEP-ERROR` at `physics.<n>.step_check` (a late warning; `accept`
  acknowledges it, and `simcase run --strict` exits 3 while it is unacknowledged). It names the quantity, the estimate
  and about how many steps would bring it near 1.5 %; the check then halves those steps again. It also says that the
  estimate is not a bound: where drainage offsets the added water, the error of the added water's depth can be several
  times its estimate. It says "estimated
  error", never "wrong": on the development runs it fired on about 16 % of good runs (13 of 80).
- The quantities are the stored water of each region, the cumulative inflow of each name and the depth of the added
  water. The heads are not judged.
- An estimate above 3 % warns whatever else holds (the warning first). A quantity estimated at or below 3 % has no
  verdict where its change is below its floor, where fewer than 4 steps are asked for, or where more than 5 % of its
  change falls in steps
  that the run at the asked-for steps halved itself as far as the check (the two runs then take the same steps there);
  one `I-RICHARDS-STEP-NOT-JUDGED` at `physics.<n>.step_check` gives their names, the most common reason and one
  advice (compare with a run on smaller fixed steps), beside the warning if there is one. In runs that halve some steps this takes most quantities that do not warn.
- Where the check cannot compare at all (the run at the asked-for steps was refused, fewer than 4 steps are asked
  for and nothing warns, every quantity has no verdict, or that run halved every step itself as far as the check), the same info says
  why.
- Without the key, a transient run carries `I-RICHARDS-STEP-NOT-JUDGED` at `physics.<n>`: its time-step error is not
  judged.
- Refused (`E-CONTRACT`) in a steady study and with a solute block; a value other than `true` or `false` is refused.

### Solutes

An optional `solute` block on a transient entry transports dissolved, non-volatile solutes on the flow with
[`galerkin.richards_solute`](../galerkin/richards_solute.md): the flow's summary and fields are unchanged, and the block
adds a `solute` summary row per species and a `concentration` field with one component per species. The example
[`richards_column_salt.json`](../../../examples/simcase/richards_column_salt.json) leaches a salty column of the Celia
sand with clean rain for two days and then salts it again for ten days of evaporation over a water table.

```json
"solute": {
  "species": {"salt": {"diffusion_coefficient": "2e-9 m^2/s", "longitudinal_dispersivity": "5 cm",
                       "transverse_dispersivity": "5 mm", "distribution_coefficient": "0 cm^3/g",
                       "liquid_first_order_rate_constant": "0 1/s", "sorbed_first_order_rate_constant": "0 1/s"}},
  "initial_concentration": {"salt": "2 mol/m^3"},
  "inflow_concentration": {"top": {"salt": "0 mol/m^3"}, "bottom": {"salt": "1 mol/m^3"}},
  "prescribed_concentration": {},
  "advection": "upwind"
}
```

- `species` is keyed by name. `diffusion_coefficient` is optional: left out, the species has no molecular diffusion
  and its summary says `"molecular_diffusion": "none (diffusion_coefficient not given)"`; 0 is refused. A
  `distribution_coefficient` above 0 needs the physics entry's `bulk_mass_density` (kg/m³, one value).
- `inflow_concentration` is the concentration of the water entering through a name, a constant or a time table. It is
  required, for every species, on each prescribed-head and water-level name, each name with rain, and each
  inward-flux name whose value is a table or above 0 (give 0 for clean water); a seepage or drainage name is refused.
  A table is passed with its exact integral, and each step takes its exact mean (post hoc, review: a 3-point rule
  missed a pulse between its points); the solute entering in a step is that mean times the step's water, so a
  concentration pulse and a rain pulse inside one step are averaged separately. `W-RICHARDS-STEP-PEAK` names a concentration table whose step means hide more than 1 % of the solute
  load `∫ c q dt` (the sum over the steps of `|∫ c q dt − Δt c̄ q̄|`, `q` the name's water table); with a constant
  water inflow nothing is hidden, since the means are exact. A concentration is `>= 0` (`E-DOMAIN`).
- On an atmospheric name the kind passes the rain part of the potential separately (its projected `rainfall_rate`),
  so rain and evaporation in one step keep all the rain's salt; evaporation carries none. Rain on a node drier than
  `critical_pressure_head` is kept as a deposit (`deposited_species_amount`) and dissolves with the first water.
- Water leaving through any name leaves at the resident concentration; an outward `inward_volumetric_flux` is a
  withdrawal, named by `I-RICHARDS-SOLUTE-WITHDRAWAL`.
- Diagnostics: `I-RICHARDS-SOLUTE-SUBSTEPS` (a step took more than one transport substep at the Courant limit 1),
  `W-RICHARDS-SOLUTE-DISPERSION` (the ratio of numerical to physical dispersion along the flow where the concentration varies, or across it
  where it varies across the flow, above 0.22, with the number, the direction and the width it adds; and at the
  species, upwind's longitudinal ratio above 0.1 where salt has built up under an evaporating surface, which may then
  be up to about 50 `r` % low:
  [the engine](../galerkin/richards_solute.md#results-and-warnings)), `W-RICHARDS-SOLUTE-RANGE` (at the species: the
  concentration leaves the range of its initial, inflow and prescribed values where nothing can raise or lower it, as
  central advection does at a sharp front) and `W-RICHARDS-SOLUTE-NEGATIVE` (a concentration below −1e-3 of its
  largest value; nothing is clipped). Only names that bring rain need an `inflow_concentration`.
- Refused: the block in a steady study; an unknown key or species or name; `retardation_factor`, `dispersivity`,
  `tortuosity`, `decay_rate` and `porosity` by name with the keys to write; a name under both concentration maps for
  one species; an amount concentration in `kg/m^3` (`E-UNIT-DIMENSION`) or in litre units (`E-UNIT-UNKNOWN`: the
  registry reads `mol/m^3` and `mmol/cm^3`). The transport's Courant limit is the engine's default 1; it is not a
  document key.

Gates (`tests/simcase/test_richards2d_solute.py`, default, 1.4 s on one thread): SK1 the example against a
hand-written `solve_richards_solute` (within 1e-12 of the largest concentration), SK2 units in identical bytes, SK4
the summary rows against the engine's arrays (SM1 and SM2 within 1e-11), SK5 and SK10 the refusals with their codes
and paths, SK7 each diagnostic present exactly when its rule holds, SK9 a document without the block unchanged, and
the step-peak rule on a concentration table. Not yet covered: SK3 (an inflow table's exact integral: the kind passes
the table's interpolant), SK6 (a stored check of the example) and SK8 (a bulk density per region).

## Results

`summary.json` (SI, per metre of depth) holds the envelope, the field maps, the mesh and regions and:

| Key | Content |
|---|---|
| `time`, `steps`, `substep_count`, `iteration_count`, `seepage_passes` | the instants and the counts per interval (iterations reported, never gated) |
| `fluid_volume_per_depth` | the stored water `sum_i m_i W_i(h_i)`, m² |
| `outward_volumetric_flow_rate_per_depth` | `{name: series}` m²/s, positive leaving; a flux or rain name gives its step mean |
| `cumulative_inflow_per_depth` | `{name: series}` m², positive entering |
| `fluid_balance_residual`, `fluid_balance_step_residual` | each step's `(ΔW − dt × net inflow)` over the run's largest step scale, and over its own |
| `maximum_pressure_head` | `{name: series}` the largest nodal head on each flux and rain name |
| `seepage` | `{name: {nodes, active_nodes, first_active_time}}` |
| `ponding`, `engine_warnings` | the warnings below and their numbers |
| `front_resolution`, `front_conductivity_ratio`, `front_resolution_judged`, `front_resolution_note` | the engine's two front measures (reported, not judged); `front_resolution_judged` is `true` only after the resolution check; the note is there when water enters unsaturated soil |
| `estimated_infiltration_error` | `{name: value}`, the estimated relative error of the infiltrated amount of each boundary with a given head at the last instant |
| `resolution_check` | with `resolution_check: true`: `{applicable, coarse, refined, relative_change, evaporated_coarse, evaporated_refined, evaporated_relative_change, runoff, head_change, head_scale, compared, changes, not_judged, quantity, resolved, refined_nodes, refined_steps}` (the quantities compared, by name; `runoff` is `{name: {coarse, refined, relative_change}}`, post hoc, review R1), or `{applicable: false, reason}` |
| `step_check` | with `step_check: true`: `{steps_asked, steps_solved, note, estimates, largest_estimate, limit, advised_steps, not_judged, intervals_halved_as_far_by_the_run, same_step_shares}` ([step check](#step-check)); the note says that the results are those of the halved run |
| `engine_options` | the options as used |
| `atmospheric` | with `atmospheric_boundary`: `{name: {nodes, ponded_nodes, limited_nodes, potential_inward_volumetric_flow_rate_per_depth, runoff_volumetric_flow_rate_per_depth, unmet_evaporation_volumetric_flow_rate_per_depth, runoff_fluid_volume_per_depth}}`: the counts per instant, the potential inflow, the runoff and the evaporation deficit (m²/s) and the cumulative runoff (m²); the name's outward rate is minus its actual inflow, potential − runoff + deficit |
| `water_level` | with `water_level_elevation`: `{name: {held_nodes, seepage_nodes, seepage_volumetric_flow_rate_per_depth, active_nodes}}`, the seepage part of the name's outflow |
| `atmospheric_sign_change_note` | a table's `R − E` changes sign inside a step: the names and the steps |

A steady summary has the same keys without the time axis, with `balance_residual`. The four water-balance rows are the
engine's arrays, unchanged. Fields (`fields.npz`): `node_coordinates`, `triangles`, `triangle_regions` (regions),
`time`, `pressure_head`, `hydraulic_head`, `water_content`, `degree_of_saturation` (θ/θ_s, not the effective saturation),
`darcy_velocity` (`−K_e (∇h − g_hat)` at the centroids), `seepage_active` and, with `atmospheric_boundary`,
`atmospheric_state` (int8: 0 flux, 1 ponded, −1 limited). The atmospheric and water-level rows are the engine's
arrays, unchanged. `hydraulic_head` (m) is `h + z`, with the elevation `z = −g_hat · x` counted along
`−gravity_direction` from the document's coordinate origin: not from the water table and not from the ground surface.
It is the level `water_level_elevation` counts from, so on a name held under a water level `hydraulic_head` equals that
level. With `gravity_direction` `[0, 0]` it equals `pressure_head`. Result format
`flow.richards2d-result-v1`; layouts `flow.richards2d-p1-v1` and `flow.richards2d-steady-p1-v1`. Runs whose fields
would exceed 2 GiB are refused before the solve.

## Diagnostics

| Code | When | Path |
|---|---|---|
| `I-DEFAULT-BOUNDARY` | a side or tag no key names | `physics.<n>.<side>` |
| `W-RICHARDS-PONDING` | infiltration through a rain or flux name raises the head on its upward-facing edges above `10 × head_tolerance` (the engine's rule; never for a zero flux, an injection from below or a well wall) | `physics.<n>.rainfall_rate.<name>` or `….inward_volumetric_flux.<name>` |
| `W-RICHARDS-RESOLUTION` | with `resolution_check: true`, the infiltrated or the evaporated amount, the runoff of an atmospheric name (post hoc, review R1), or (steady) the pressure head, changes by more than 5 % on the refined run | `physics.<n>.resolution_check` |
| `W-RICHARDS-STEP-ERROR` | with `step_check: true`, a quantity's estimated time-step error exceeds 3 %: the quantity, the estimate and the advised steps ([step check](#step-check)) | `physics.<n>.step_check` |
| `I-RICHARDS-STEP-NOT-JUDGED` | a transient run without `step_check` (its time-step error is not judged), or with it: each quantity without a verdict and why, or why the check cannot compare at all | `physics.<n>`, or `physics.<n>.step_check` |
| `W-RICHARDS-HEAD-NOT-LEVEL` | a prescribed head on a name whose height along `g_hat` spans more than `10 × head_tolerance`: one value over a height is not a pool or a water table | `physics.<n>.prescribed_pressure_head.<name>` |
| `I-RICHARDS-SUBSTEPS` | some step was solved in substeps | `physics.<n>` |
| `W-RICHARDS-FRONT-RESOLUTION` | the infiltrated amount of a boundary with a given head is estimated more than 5 % off (*Is the wetting front resolved?*) | `physics.<n>.prescribed_pressure_head.<name>` or `….water_level_elevation.<name>` |
| `I-RICHARDS-FRONT-NOT-JUDGED` | water enters unsaturated soil where nothing is estimated (a given flux, an atmospheric name, a steady run) or a soil that the front has passed leaves the estimate unsure, and `resolution_check` is not set (post hoc, review 4) | `physics.<n>` |
| `I-RICHARDS-RAIN-SIDEWAYS` | some edges of a rain name lie along gravity (`|g_hat · n| ≤ 1e-12`) and take no rain (post hoc, review 4) | `physics.<n>.rainfall_rate.<name>` |
| `W-RICHARDS-RUNOFF-NOT-JUDGED` | post hoc (review R1): an atmospheric name ran off and `resolution_check` is not set: the statement of `I-RICHARDS-ATMOSPHERIC-LIMIT`, the runoff's share of the rain, the measured errors on coarse surface elements and what to do (smaller surface elements, or `resolution_check: true`) | `physics.<n>.atmospheric_boundary.<name>` |
| `I-RICHARDS-ATMOSPHERIC-LIMIT` | a node of an atmospheric name was ponded or limited at some step (the steady state): the counts, and the cumulative runoff (steady: the runoff rate); with runoff and without `resolution_check` it is `W-RICHARDS-RUNOFF-NOT-JUDGED` | `physics.<n>.atmospheric_boundary.<name>` |
| `W-RICHARDS-STEP-PEAK` | a table peaks inside a step well above what the step takes (post hoc, review; *What a step does not see*) | the table's path |
| `W-RICHARDS-SIGN-CHANGE` | an atmospheric name's `R − E` changes sign inside a step with a table time inside it (post hoc, review) | `physics.<n>.atmospheric_boundary.<name>` |
| `W-RICHARDS-EVAPORATION-RESOLUTION` | a name dried to its critical head and the measured rule estimates its evaporated amount more than 10 % too high (post hoc, review; *The evaporation limit and the mesh*) | `physics.<n>.atmospheric_boundary.<name>` |
| `I-RICHARDS-EVAPORATION-RESOLUTION` | the same with the estimate at 10 % or less: its size | `physics.<n>.atmospheric_boundary.<name>` |
| `I-RICHARDS-LEVEL-START` | a water level at the first time holds its nodes at a head other than the initial one by more than `10 × head_tolerance` (post hoc, review) | `physics.<n>.water_level_elevation.<name>` |

`W-RICHARDS-PONDING` is never raised for an atmospheric name, whose ponding is modelled, nor
`W-RICHARDS-HEAD-NOT-LEVEL` for a water level.

**Is the wetting front resolved?** Where a given head or a water level lets the water in (transient), each run estimates how far off the
infiltrated amount is, without a second solve (`estimated_infiltration_error` in the summary). Above 5 % it warns with
**`W-RICHARDS-FRONT-RESOLUTION`** at that boundary, with the error, the depth of the wet soil in elements, and the element height and
steps that should bring it to about 3 %. To check the warning itself set `resolution_check: true`: in a review it cleared 10 of 11 needless ones. The water balance does not show this error: it closes to 4e-15 in a run 43 % too high.

- The element at the front lets the water run ahead by a part `c` of its height `dz`. The amount is then off by `c dz/d`, mostly too
  high, with `d` the depth of the wet soil: twice the mean distance of the gained water from the boundary.
- `c` is at least 0.2. It is a polynomial, fitted to 1,054 finer runs, in the logarithms of `dz/L`, of `K₀/K_wet` and of `|h₀|/dz`. `L` = ∫K dh/(K_wet − K₀)
  is the capillary length between the initial head `h₀` and the head at the boundary.
- Where the boundary ends on a straight side the flux is singular: 0.2 `dz` over the boundary's length is added for each such end. Few
  steps count as 0.12 over their number, where that is more than the elements' part.
- **Where the head changes within the steps**, more is added. A step takes the head at its end, so a head that rises lets the water in too early: with three
  steps a rise from −22 m to 0 let 45 to 56 % too much in. The part is √D − 1, D the sum of F over the ends of the steps, times their lengths, over the integral of F
  in time, F = ∫K dh from `h₀` to the head. The message says how many times shorter the steps should be there.
- Water that flowed out again, after the head fell, adds 0.3 times its share of what stayed.
- **A soil that the front has passed** keeps the error of its own elements: a crust of one or two elements lets too much water in while the front crosses it, and the amount never makes up for it.
  Each passed soil is judged as above with its thickness for `d`, times its share: the larger of its part of the resistance to the flow (thickness over K at the highest head that its near side has had) and its part of the total head lost down to the front. The largest of this, the front's part and the steps' part counts.
  Where only that share keeps the estimate below 5 %, the run says with `I-RICHARDS-FRONT-NOT-JUDGED` that it cannot tell.
- For a water level, only the edges that were under water at some study time count, and the water line is not taken for a free end.
- The estimate is for the last instant. Earlier, with the front less deep, the amount was further off.
- **A given flux or rain** fixes the amount. A coarse mesh then moves the water: on 160 columns with elements of 0.04 to 0.6 of the wet
  depth, that depth was off by at most 5 %, but the depth at which the pressure head is halfway by up to 56 %. Read the water
  content for the front, or compare with a mesh refined once across it. `I-RICHARDS-FRONT-NOT-JUDGED` says this at the physics entry.
- Atmospheric boundaries and steady runs are not estimated and keep that info with its older text. Compare with a mesh refined once and
  half the steps, or set `resolution_check`; where that compares the amount it takes the place of the estimate.

Judged on 368 new documents (2026-12-24): 200 columns of random soils, 56 of two layers, 112 strips of water on dry ground. The reference
is a mesh 3 to 5 times finer with 3 to 4 times the steps, extrapolated:

| Criterion, registered first | Result |
|---|---|
| no document more than 10 % off passes | none of 68: met |
| at most 5 % of those 5 to 10 % off pass | **registered, not met**: 5 of 66 |
| at most 10 % of those within 2 % are warned | **registered, not met**: 42 of 155 |
| the estimate is within a factor of 2 in 80 %, and of 3 in 95 %, of those more than 5 % off | **registered, not met** for the first: 77 %; 96 %, met |
| the named height and steps leave at most 5 % in 90 % of the documents | 193 of 198: met |

This is the third form. The first judgement, on 293 documents, let 3 of 65 pass above 10 %; the free ends, the count of steps and the
reading of `h₀` above a water table were changed after it (post hoc).

**After a review** found changing heads and water levels off by up to 41 % without a word, the last three points of the list were added (post hoc) and judged on
new documents, criteria first; constant heads on the top keep their estimate:

| Criterion | 198 columns whose head rises, jumps or falls on the way | 126 with a water level on a side |
|---|---|---|
| more than 10 % off: passed without a warning | 0 of 99: met | 0 of 51: met |
| 5 to 10 % off: passed, at most 5 % | **registered, not met**: 3 of 51 | 1 of 32: met |
| within 2 %: warned, at most 10 % | **registered, not met**: 15 of 23 | **registered, not met**: 13 of 20 |
| within a factor of 2 in 80 %, of 3 in 95 %, of those over 5 % | 90 and 98 %: met | 86 and 98 %: met |
| the named height and steps leave at most 5 % in 90 % | 134 of 136: met | 84 of 85: met |

- Two more columns got no estimate, since nearly all the water had flowed out again: they carry `I-RICHARDS-FRONT-NOT-JUDGED`.
- The review's own sample, constant heads on finer reference meshes: 3 of 179 above 10 % passed, two of them water levels, and **14 of 46 between 5 and
  10 %**; 11 of 142 within 2 % were warned.

**A second review** found thin crusts, one or two elements thick, that let 14 to 27 % too much in without a word, and one of two layers 218 %. The point on passed soils was added (post hoc), changed once after a first judgement missed one document (43 % off), and judged again on
new documents, criteria first: crusts of 3 to 25 cm, about one to eight elements thick, over another soil, a quarter with a rising head, and two layers at any depth. The crusts' reference is a mesh 10 times finer with 5 times the steps, extrapolated:

| Criterion | 146 crusts | 99 of two layers | 141 crusts of a third review |
|---|---|---|---|
| more than 10 % off: passed without a warning | **registered, not met**: 2 of 41 | 0 of 4: met | **registered, not met**: 3 of 36 |
| 5 to 10 % off: passed, at most 5 % | 1 of 25: met | **registered, not met**: 1 of 16 | **registered, not met**: 4 of 23 |
| within 2 %: warned, at most 10 % | **registered, not met**: 20 of 54 | **registered, not met**: 12 of 64 | **registered, not met**: 7 of 43 |
| within a factor of 2 in 80 %, of 3 in 95 %, of those over 5 % | **registered, not met**: 74 and 89 % | 80 %: met; **registered, not met** for the second: 90 % | not judged |
| the named height and steps leave at most 5 % in 90 % | 93 of 95: met | 40 of 41: met | not judged |

- **The warning is therefore not complete for crusts.** The four that passed (13, 14, 6.4 and 6.5 % off) all rest on the share, so the sentence that this is not judged was added after the judgement (post hoc). On the same documents it is given to all four, to 26 of the 118 within 2 % and to 9 between 2 and 5 %; in the third review's crusts all seven that passed got it too.
- **The share is read too small where the soil dries below the crust**: it takes the conductivity at the wettest head of the crust's upper side, but its lower side may conduct only 10 to 18 % of that. The three over 10 % off that got only the info (36, 24 and 14 %) were estimated at 4.9, 3.8 and 2.9 %.
- A single soil keeps its estimate. Soils whose van Genuchten exponent is below 1.18 were left out of the crusts: their refined runs often did not converge.

The engine's
[two earlier measures](../galerkin/richards.md#amendment-3-after-the-second-independent-review) failed because the depth of the front was not in them.

**`resolution_check: true`** (opt-in, the engine's amendment 4) solves the document a second time with the mesh refined
once and the time steps halved:
- the refinement doubles `subdivision_count` on a rectangle and halves `element_size` on a region document;
- each interval's midpoint is inserted into the study instants.

The check compares the infiltrated amount: the cumulative inflow, at the last instant, of the prescribed-head names that
take water in (steady: their inward rates). It reports `resolution_check: {coarse, refined, relative_change}`.
- A flux or rain prescribes its inflow, so it is not compared. A transient run whose inflow is all prescribed is
  not judged ("not judged: the infiltrated amount is fixed by the given flux ...") and solves once. The check cannot
  see a front under a prescribed flux, where the error is in where the water goes, not how much enters: the water
  content's shift between the meshes was measured for it and does not separate (at 10 cells it changed by 2.9 %
  and 1.9 % while the error was 54 % and 31 %), so nothing is compared there. The reason says what to do instead:
  compare the depth of the front on three meshes, each refined once, or put the rain on an `atmospheric_boundary`,
  whose runoff and hidden rain (`W-RICHARDS-STEP-PEAK`) are judged.
- A steady run with one prescribed-head name and no free drainage or seepage face does not compare the amount
  (post hoc, review 6): that name's inflow equals the given fluxes on any mesh. Before this rule, steady evaporation
  near its limit reported a change of 3.5e-14 while the top head was 38 % off (see *Steady evaporation near its
  limit* above).
- **A steady run also watches the pressure head** (registered before the code): the largest change of the head at the run's nodes (the
  refined field interpolated there; on a doubled rectangle they are refined nodes), over the refined head's range
  there, at least 1e-3 of its largest `|h|` (uniform flow, which the elements hold exactly, is then not judged). The
  verdict is the shared one of [comparing two meshes](comparing_two_meshes.md): a quantity that changes by less than
  1e-9 is not judged, and the one that changes most decides, against the same 5 %. On the development cases (silt
  and loam over water tables, two layered columns, unit-gradient drainage, a region mesh) the head's error was 1.3
  to 3.8 times its change; the 5 % warns every mesh more than 10 % off and none within 5 %. On six held-out cases,
  with verdicts written before they ran, it holds: evaporation through two soils (error 0.7 %), a dam between two
  levels (0.4 %), sand over loam (5.0 %) and a clay lens (0.5 %) are silent, the hydrostatic column is not judged,
  and clay loam evaporating from 2 m is warned at a change of 100 % (its reference eight times finer has no steady
  state, so its error is not known). The 38 %-off steady evaporation is now warned. A transient run does not watch
  the head: a moving front is nearly a jump in `h`, so its head changes by about 0.6 of the range on every mesh
  (loam from −3 m at 5 to 80 cells), resolved or not.
- A refined mesh that is not finer (fewer than 1.5 times the nodes, when the geometry sets the mesh) is refused with
  `E-DOMAIN` at the key.
- Post hoc (review): the names whose inflow the solution sets are the prescribed heads, the water levels and the
  atmospheric names (a ponding surface takes what the soil takes: 120.8 mm on 0.1 m elements against 117.3 mm on the
  review's case, which was reported `not applicable`). The check also compares the evaporated amount (the sum of each
  step's outflow) of the atmospheric names held at their critical head; `relative_change` is the infiltrated
  amount's where it is compared, `evaporated_relative_change` the other, and the warning takes the larger.
  `I-RICHARDS-FRONT-NOT-JUDGED` is raised unless the check compared the infiltrated amount.
- Post hoc (review R1): the check also compares the cumulative runoff (steady: the runoff rate) of each atmospheric
  name that ran off, relative to the larger of the refined runoff and 5 % of the name's rain (`runoff: {name:
  {coarse, refined, relative_change}}`); the warning names every amount above 5 % and, for a runoff, advises smaller
  surface elements. Without `resolution_check`, an atmospheric name that ran off raises
  `W-RICHARDS-RUNOFF-NOT-JUDGED` in the place of `I-RICHARDS-ATMOSPHERIC-LIMIT` (a late warning; the example accepts
  it with its reason). The runoff on a mesh coarse at the surface is too low, and neither the infiltrated amount nor
  the water balance shows it: on sandy loam at 0.05 m the infiltrated amount changed by 4.5 % (silent) while the
  runoff was 31 % low. Measured on 1 m columns from −3 m with free drainage and 1 min steps (the reference is the
  reviewer's one-dimensional finite volume, whose 150 and 600 cells agree to 0.1 %):

  | Surface elements | Clay loam, 15 mm/h for 2 h (19.80 mm) | Sandy loam, 90 mm/h for 0.5 h (11.27 mm) | Loam, 40 mm/h for 1 h (18.61 mm) |
  |---|---|---|---|
  | 0.1 m | 9.69 mm (−51 %), change 32.5 % | 4.47 mm (−60 %), 42.8 % | 6.26 mm (−66 %), 47.5 % |
  | 0.05 m | 14.35 mm (−28 %), 16.5 % | 7.81 mm (−31 %), 18.3 % | 11.92 mm (−36 %), 23.0 % |
  | 0.025 m | 17.19 mm (−13 %), 8.0 % | 9.56 mm (−15 %), 9.1 % | 15.48 mm (−17 %), 10.6 % |
  | 0.0125 m | 18.68 mm (−5.6 %), 3.5 % | 10.52 mm (−6.7 %), 4.2 % | 17.31 mm (−7.0 %), 4.5 % |
  | 0.00625 m | 19.36 mm (−2.2 %), 1.4 % | 10.98 mm (−2.6 %), 1.8 % | 18.12 mm (−2.6 %), 1.8 % |

  The change is the runoff's at one refinement with the steps kept; the error was 1.6 to 1.8 times it, so a change
  just below 5 % (0.0125 m) still leaves the runoff 6 to 7 % low.
- These two rules came after the first run (post hoc). Before them, a narrow layered column compared a run with
  itself, and a wetting bulb under a flux compared its prescribed inflow. A change above 5 %
raises `W-RICHARDS-RESOLUTION` at `physics.<n>.resolution_check` (a late warning; `accept` acknowledges it). The summary
text says "the change stayed below 5 %" or "the change exceeds 5 %", with the change, and both say "the run on this
mesh may be off by about 2 to 3 times this change" (`resolution_check.meaning` in the summary). The check never
says that a front is resolved.
- The 5 % is stated, not tuned. Post hoc (review 5): on the loam columns the change was only 0.38 to 0.51 of the true
  error (loam from −3 m: errors +10 % and +8.5 % at a change of 3.8 %, below the limit and silent), so a change
  below 5 % can still mean an error of 10 %.
- Measured on the review's silt column from −5 m, which the earlier warning left silent at +78, +37, +44 and +19 %,
  the changes are 26, 16, 19 and 11 % at 10/4, 20/4, 20/20 and 40/20 cells/steps, so all four are warned.
- On held-out columns (480 steps, 12 h), silt from −1 m is warned at 5–20 cells (errors +57 to +14 %) and silent at
  40–160 (+7.0 to +1.2 %).
- Loam from −3 m is warned at 5 and 10 cells (+34, +19 %) and silent from 20 cells. At 20 cells it is +11.3 % off with
  a change of 4.5 %: **registered, not met**. Loam converges at an order near 0.7 there, so the change is only about
  0.4 of the error.
- A layered column (loam over silt) at 10 and 20 cells per metre is within the band.
- A run with no infiltration into unsaturated soil reports `not applicable` and solves once.
- The second solve has about 4 times the elements and twice the steps, so it costs about 8 times the run.

The ponding warning says plainly that the flux is still forced in, so the head there is not physical (it is not a
ponding depth), and that the water that could not have entered is not estimated: that needs a second solve with a
head condition on the surface.

A solve that does not converge (`RichardsConvergenceError`) is `E-DOMAIN` at the physics entry, with the engine's words
(under Picard they add that `nonlinear_solver "newton"` may converge); any other engine refusal is `E-CONTRACT` there.
An outward flux that drives its edges below −150 m (evaporation the soil cannot supply) is `E-DOMAIN` at that flux name;
its message suggests `atmospheric_boundary`, which holds the surface at `critical_pressure_head` instead.
A failed run writes nothing.

## Validation

`tests/simcase/test_richards2d.py` (default, 17 s on one thread; no test over 8 s). The gates were registered
before the code; every one below is met, and no bound was changed. One test setup changed after its first run (K9c,
below). Iteration counts are reported, never asserted.

| Gate | Check | Bound | Measured |
|---|---|---|---|
| K1a | the example against a hand-written `solve_richards` on the same mesh | identical bytes, else 1e-12 of the largest magnitude | identical bytes (every array) |
| K1b | a region document with every key against the engine on the test's own region mesh | as K1a | identical bytes |
| K1c | the steady FD strip against `solve_steady_richards` | as K1a | identical bytes |
| K2a | rain R on a flat top against `inward_volumetric_flux` R | identical bytes | identical bytes |
| K2b | rain on a sloped top (a void cutting the corner): each name takes R times its horizontal extent | 1e-12 relative | 2.2e-16 on `top` and on `outer`, steady and over one step |
| K2c | rain in mm/h against the same rain in m/s | identical bytes | identical bytes |
| K3a | FD steady, nz = 10 and 40: `h = ln 0.5`; outflow = inflow | 1e-10 m; 1e-12 | 4.7e-15 and 2.8e-14 m; 5.1e-15 and 2.2e-14 |
| K3b | FDT transient, nz = 40 | 1e-6 m; outflow/inflow − 1 ≤ 1e-6 | 2.4e-14 m; 1.7e-14 |
| K4a, K4b | LAY and LAY-W through the region route at element_size 0.025 m | 1e-4 m; 1e-4 relative (measured on structured strips only; a miss is recorded with its numbers and not asserted) | 3.7e-5 m (8.7e-5 m at 0.05 m; order 1.26, reported); 1.8e-5 |
| K5a | the summary's water balance read back against the engine | identical doubles | identical doubles and ints |
| K5b | the step identity from the summary alone | 1e-12 | 0 (the same doubles) |
| K5c | M1 and M2 on every transient document (10 runs) | 1e-9 | M1 ≤ 6.8e-12 (the example), M2 ≤ 1.8e-12 |
| K5d | the signs of the example's cumulative inflows | at every instant | hold |
| K6 | the example in cm, s and m/s | identical bytes and summary values | identical |
| K7 | every refusal R1–R50 with its code and path | — | all, the engine not called before the solve; a `RichardsConvergenceError` is `E-DOMAIN` and any other engine `ValueError` `E-CONTRACT` |
| K8 | the example's stored check (`tests/simcase/richards2d_example_values.json`, written once by `tests/simcase/richards2d_example_values.py --write`) | its rules | holds; also under `OPENBLAS_CORETYPE` Haswell and SkylakeX |
| K8e | the example's cumulative rain: 0.04 m² at 120 min, 49/1200 m² from 125 min on | 1e-12 relative | 3.3e-16; 3.3e-16 |
| K9a | `I-DEFAULT-BOUNDARY` on the example | exactly left and bottom | exactly left and bottom |
| K9b | `W-RICHARDS-PONDING` on rain at 2 Ks into a closed column; silent on the example and on an upward flux through the bottom | fires at its path; silent | fires on 8 of its steps (largest head 0.455 m) and says that the flux is still forced in, so the head there is not physical, and that nothing is estimated; silent on both |
| K9c | `I-RICHARDS-SUBSTEPS` present exactly when its rule holds, and the front note in the summary text exactly when water enters unsaturated soil, on every transient document and on VG2D-D | presence ⇔ the rule | holds: the front note is on the coarse dry column and on the example; no `W-RICHARDS-FRONT`; VG2D-D (3651 triangles) halves its first step into 4 substeps and carries the substeps note |
| FN, RS (post hoc, review 4) | `I-RICHARDS-FRONT-NOT-JUDGED` on the example and absent on a column at rest, whose `fluid_balance_residual` reads at most 1e-6 (it read −1.0 before the engine's scale floor); `I-RICHARDS-RAIN-SIDEWAYS` on rain on `left` | present ⇔ the rule; at the name | holds |
| RC12, CV1 (post hoc, review 6) | steady evaporation with `resolution_check`; a round lens and a round void with the water table at the bottom, steady from `h = 0` and transient from `h = −y` | the amount not compared (until the two-mesh head: not applicable, no warning; now warned by the head, a change of 18 %); `max |h + y|` ≤ 1e-8 m, no node in the void | holds; 1.0e-15 and 1.1e-16 m |
| G | the example and K1b twice in a process and in a fresh one | identical | identical |

The example takes 72 steps of 300 s with no step halved; 5 seepage nodes on `right` start active, then 2, then 1
from 25 min on; the largest `|fluid_balance_residual|` is 6.8e-12. **K9c, post hoc:** its front case first took 24
steps of 1 h, the setup the engine's WF gate dropped after its own first run (the column fills within the first hour
and leaves no front: `front_resolution` measured 0.0 and the note did not fire). It now is the engine's WF case,
15 steps of 60 s, and measures 0.572. From the engine's amendment 3 no front warning is raised (`W-RICHARDS-FRONT`
is withdrawn) and the summary carries the front note instead. The gates of that amendment that go through the document are:
- ST: `--strict` exits 3 on the ponding column, and 0 with `accept`, whose reason is carried;
- `W-RICHARDS-HEAD-NOT-LEVEL`: fires on a side that spans a height (1 m, and 0.5 m with gravity along −x), and is
  silent on a level side and without gravity;
- EV: 5 mm/day out of a silt column is `E-DOMAIN` at its flux name.

VG2D-D now names Picard, which the engine's default was when it was registered.

### Fault injections (K10)

Each fault was applied in a scratch copy of the kind and its target gates were run.

| Id | Fault | Must fail | Result |
|---|---|---|---|
| F1 | rain factor `+(g_hat · n)` instead of `−(g_hat · n)` | K2a, K1a, K8e | caught by all three: K1a's heads differ by 0.38 of their largest magnitude (bound 1e-12); no rain enters (K8e: 0 against 0.04 m²); K2a's bytes differ |
| F2 | a time table as a one-parameter `table(t)` | K1a | caught: K1a stops with the engine's refusal of a one-parameter flux callback (`E-CONTRACT`); K1b's head table fails on the points the engine passes |
| F3 | the soils of two materials exchanged | K1b, K4a | caught: K1b's heads differ by 0.34 m; K4a 0.315 m (3.1e3 times its bound) and K4b 3.8e-3 (38 times) exceed their bounds |
| F4 | `gravity_direction` reversed in the call | K3a, K4a | caught: K3a is refused (the free-drainage bottom faces against the reversed gravity); K4a 3.58 m, K4b 0.61 |
| F5 | `cumulative_inflow_per_depth` with the sign reversed | K5a, K5d | caught by both |
| F6 | `fluid_volume_per_depth` from the `water_content` field | K5a, K4b | K5a: caught (the bytes differ in the last bits); **K4b: not caught**, 1.8e-5 as without the fault. At an interface node `water_content` is the area-weighted mean over its soils, so the field's lumped sum equals the engine's stored water to rounding when no specific storage is given |
| F7 | `seepage_face` names dropped from the call | K1a, K8 | caught: K1a's heads differ by 0.55 m; K8 finds no `right` entry |
| F8 | `initial_water_table` as `g_hat · (p − x)` | K1a, K8 | caught: K1a 1.2 m; K8 differs in every series and in the active-node counts |
| F9 | `I-DEFAULT-BOUNDARY` not emitted | K9a | caught |
| F10 | rain without the projection | K2b | caught: `outer` takes 0.414 too much (sqrt 2 − 1), steady and over one step |

### Atmospheric boundary and water level (AK1–AK9)

`tests/simcase/test_richards2d_atmospheric.py` (default, 7.6 s on one thread). The gates are those of the engine's
atmospheric registration (8.8), with its amendment 1. Post hoc (review): amendment 1 made both rates per unit length
of the boundary with no projection (16.8 (2)); the review withdrew that for the rain, since one key would then mean two
things (a silent 30 % on a 45° slope), so rain is per horizontal area and projected everywhere, and AK2, AK4, F-A10
changed again and AK11 was added. Iteration counts are reported, never
asserted.

| Gate | Check | Bound | Measured |
|---|---|---|---|
| AK1 | the example `richards_dam_rain` against a hand-written `solve_richards` on the same region mesh | identical bytes, else 1e-12 of the largest magnitude | identical bytes (every array) |
| AK2 | a flat (`top`, 0.5 m), a sloped (`outer`, 0.5 √2 m) and a vertical (`right`, 0.5 m) name: rain 1e-6 m/s takes the horizontal extent (0.5, 0.5 and 0 m; `I-RICHARDS-RAIN-SIDEWAYS` on `right`), evaporation 1e-8 m/s the length | 1e-12 relative | ≤ 2.2e-16, steady and over one step; `right` 0 |
| AK3 | the example's rates in mm/h and in m/s, its limits and levels in m and in cm | identical bytes | identical |
| AK4 | the example's cumulative potential against the exact integrals: rain times the name's horizontal extent minus evaporation times its length | 1e-12 relative | 1.1e-15 (`crest`), 1.6e-15 (`slope`) |
| AK11 (post hoc, review) | AK2's top and slope with rain 1e-6 m/s under the top-level `rainfall_rate` and under `atmospheric_boundary`, nothing ponded, 10 min | heads and rates to 1e-12 | identical (0) |
| AK5 | the summary's `atmospheric` and `water_level` rows and the `atmospheric_state` field against the engine's arrays; M1 and M2 (with the runoff and the deficit in the scale) | identical doubles; ≤ 1e-9 | identical; M1 2.2e-14, M2 2.3e-15 (the example, post hoc: 49 steps), 6.0e-15 and 8.2e-15 (AK2 over one step) |
| AK6 | every refusal R51–R61 with its code and path, the engine not called before the solve | — | all; R60 (a ponding head at the corner of the slope and the tailwater level) is the engine's `E-CONTRACT` |
| AK7 | the example's stored check (`tests/simcase/richards2d_dam_rain_values.json`, written once by `tests/simcase/richards2d_dam_rain_values.py --write`) | the rules of the type's registration 12.2 | holds |
| AK8 | `I-RICHARDS-ATMOSPHERIC-LIMIT` exactly when a node of the name was ponded or limited; `W-RICHARDS-PONDING` never on an atmospheric name; `W-RICHARDS-HEAD-NOT-LEVEL` never on a water level; no warning on the example (post hoc, review: a study time at its tables' switch) but `W-RICHARDS-RUNOFF-NOT-JUDGED`, which it accepts (post hoc, review R1: in the info's place on both names, which run off) | presence ⇔ the rule | holds: on both names of the example, absent on AK2; before the study time the line named step 5 of both names |
| AK9 | the existing documents and their stored check | unchanged | `test_richards2d.py` and `test_richards2d_resolution.py` pass; a document without the new keys has no new summary key or field |

The example (1552 nodes, 49 steps: 30 min, with one of 36 s at its tables' switch from rain to evaporation, post hoc,
review; none halved) starts from a water table at 1.8 m. Its slope exfiltrates
from the start (14 of its 19 nodes ponded, then all 19), the crest ponds in the second to fourth steps of the rain (38
of its 39 nodes, and 27 in the 36 s step), and the cumulative runoff is 0.0260 m² per m on the crest and 0.0128 m² per m on the slope; up to 11
seepage nodes on `right` are active above the tailwater; the largest `|fluid_balance_residual|` is 2.2e-14 (M2
2.3e-15). Its tailwater level starts 1.5 m above the initial water table (`I-RICHARDS-LEVEL-START`). No node is limited within the day.

**Review gates** (post hoc, review; `tests/simcase/test_richards2d_review_atmospheric.py`, default, 3.2 s on one
thread; the review's cases are 1 m loam columns from −1 m with free drainage, 0.1 m elements unless said):

| Gate | Check | Bound | Measured |
|---|---|---|---|
| AK12 | a storm of 60 mm/h from hour 12 to 13 as a table (`K_s` 10.4 mm/h), one daily step | `W-RICHARDS-STEP-PEAK` at the table, naming step 1, peak, mean, `K_s` and the four table times; none with those study times, nor for a 5 mm/h storm; `--strict` exits 3, 0 when accepted | holds; runoff 0.0 mm daily, 33.5 mm with the advised times |
| AK13 | `R − E` from rain to evaporation at 1 to 1.01 h inside a 2 h step; a level that rises from 0.1 to 0.6 m and back inside a 4 h step (F1) | `W-RICHARDS-SIGN-CHANGE` at the name and the summary line, none with the times; `W-RICHARDS-STEP-PEAK` at the level, by 0.5 m | holds |
| AK14 | the storm on 15 min steps with `resolution_check` (B2); evaporation 6 mm/day for 5 days with it; a flux on a side with it | the infiltrated amount (and, post hoc, review R1, the runoff) compared and no `I-RICHARDS-FRONT-NOT-JUDGED`; the evaporated amount compared, change above 5 % warned; not applicable and the info kept | holds: changes 18.7 % and 40.4 % |
| AK15 | the review's evaporation case (B3), daily steps (the rule was measured on hourly ones): 0.1, 0.05, 0.02, 0.01 and 0.0025 m elements | the warning on the first four, the info on the last; true / estimate in the rule's range | holds: true / estimate 1.05 (0.1 m) and 1.53 (0.0025 m) |
| AK16 | a level of 0.3 m on a column from −1 m (F3); the same from a water table at 0.3 m | `I-RICHARDS-LEVEL-START` at the level, up to 1.3 m; none | holds |
| AK22 (post hoc, review R1) | clay loam on 0.1 and 0.05 m surface elements, sandy loam and loam on 0.05 m (the table above) | without `resolution_check`: `W-RICHARDS-RUNOFF-NOT-JUDGED` and no info; with it: `W-RICHARDS-RESOLUTION` naming the runoff; on 0.00625 m with it: silent and the runoff within 3 % of the reference | holds: runoff 28 to 51 % low and changes 16.1 to 32.2 % on the coarse meshes; on 0.00625 m changes 1.3 to 1.7 % and errors −2.2 to −2.6 % |

**Re-check gates** (registered before the code; the cases are `tests/simcase/richards2d_recheck_cases.py`, their references
`richards2d_recheck_references.json`, recomputed by the slow `test_richards2d_recheck_references.py`):

| Gate | Cases | Criteria | Measured |
|---|---|---|---|
| AK17 | C1–C10: the storm, 20 mm/h for 13 h on daily and hourly steps, 30 mm/h for 30 min and two 10 min bursts in 6 h steps, 14 mm/h on the 45° hill, a forced 50 mm/h pulse, sand over loam, loam over clay loam, and (addendum 1, the rule edge by edge) one rain name over loam and clay loam side by side on 0.05 m elements (on 0.1 m its 6 min reference stalls in the engine) | (a) each case whose runoff differs from 6 min steps by more than 1 % of the rain (or whose ponding warning differs) is warned; (b) the hourly case is silent | (b) holds (error 0.33 %). (a) holds on C1, C2, C7 and C10 (errors 53 %, 40 %, the ponding warning, 12 %; C10 was silent under the largest `K_s` of the name); **registered, not met** on C6 and C9: errors 14.5 % and 15.4 %, silent (a body that fills during the step takes less than `K_s`, which no table part hides; C9 was predicted). C4 and C5 are warned with no runoff even on fine steps (the early infiltration capacity is above `K_s`) |
| AK18 | E1–E9: the review's soil (`θ_r` 0.05 and `θ_s` 0.43 assumed: the review gave none) on 0.2 and 0.1 m elements, sandy loam, the review's soil on 0.01 m, loam over a water table, silt loam, clay loam, sand over loam and loam over sand | (a) each case whose evaporated amount is more than 10 % above the reference is warned; (b) at most two warnings on cases within 2 % | holds: errors +60 %, +28 % (both meshes), +235 %, +22 % (0.01 m), +103 % and +1674 % all warned; one false warning (silt loam from −0.3 m, error 0, at risk 28 %); the water table and loam over sand silent or the info |

**Fault injections** (each in a scratch copy of the kind):

| Id | Fault | Must fail | Result |
|---|---|---|---|
| F-A10 | the atmospheric rain not projected (post hoc, the fault reversed with the review's rule) | AK2 | caught: `outer` takes 0.414 too much (√2 − 1) |
| F-A11 | the level's elevation with its sign reversed (`z = g_hat · x`) | AK1, AK7 | caught: both refuse the example, whose levels fall outside the reversed height range [−2, 0] m |

**Departures from the registered text.** A negative `potential_outward_volumetric_flux` is refused when the document
is validated, not when it is read: the registry's `volumetric_flux` has no domain (a negative `rainfall_rate` is
refused at read, as registered). A level outside the body's height range is refused after meshing (the range needs the
mesh), before the solve. Post hoc: a level written in a unit that is not a length is refused by the reader with its own
code (`E-UNIT-DIMENSION`), as every quantity is; the registered `E-VALUE-FORM` and `E-DOMAIN` apply to the other
forms (a list, a boolean, a table of one point; a value that is not finite). The evaporation key is
`potential_outward_volumetric_flux` and the level key `water_level_elevation` (the registry names of amendment 1, 16.8
(14), and of the registry step); the summary's rates are `potential_inward_`, `runoff_`, `unmet_evaporation_` and
`seepage_volumetric_flow_rate_per_depth` and the cumulative runoff `runoff_fluid_volume_per_depth`. The example's two
names are `crest` and `slope`, tagged by `boundary_tags`.

## Limitations

The engine's ([limits](../galerkin/richards.md#limits)): 2D planar, isotropic scalar `K`, no hysteresis or air entry;
elastic storage only where `h > 0`; arithmetic-mean element `K`; monotone on non-obtuse meshes in the tested regime;
no ponding; node-by-node seepage; backward Euler, first order in time (its error is estimated only with `step_check`, and the heads not at all; the estimate is not a bound, and where drainage offsets the added water the error of the added water's depth can be several times its estimate); modified Picard can fail for a strong flux into
dry soil, and the clay with `n = 1.09` can be refused under Newton (the engine's amendment 3; since the engine's
near-saturation step the review's clay runs complete). The type's own: rain is
a prescribed flux under `rainfall_rate`; an outward flux is refused below −150 m (`atmospheric_boundary` is the
switching form); no sources; a prescribed head is one value along its name (`water_level_elevation` is the water-level
form); per metre of depth; headless. Atmospheric names: no surface storage and no run-on; rain is per horizontal area
and projected onto each edge, the evaporation potential per area of the surface; evaporation is a
potential with a fixed limiting head (no vapour flow, heat or humidity-driven limit); ponding, limiting and exit points
are node by node and mesh dependent; a potential that changes sign inside a step is seen through its mean only
(warned); the evaporated amount at the critical head is first order in the surface elements' height (estimated and
warned, not corrected); an evaporation table's peaks inside a step are not judged; a rain below the surface soil's
`K_s` on a body that fills, or over a less permeable layer, is not judged by the step rule (AK17, C6 and C9: a peak hidden inside a step at a nearly saturated surface; take
steps no longer than the table's intervals there). A water level is a signed
elevation along −gravity from the coordinate origin.

[Published problems as documents](published_problems.md) compares this page's documents with published values.
