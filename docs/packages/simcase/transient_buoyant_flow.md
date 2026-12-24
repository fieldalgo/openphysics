# Natural convection in time in 2D documents (`thermal.transient_buoyant2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/transient_buoyant_flow.md)

[Documentation home](../../README.md)

`thermal.transient_buoyant2d` solves the start-up and the time history of laminar natural convection. A fluid in
material regions is moved by its own buoyancy (Boussinesq), solid regions conduct, and the flow and the temperature
are solved together at every step. The document is that of the steady kind
[`thermal.buoyant2d`](buoyant_flow.md) with a transient study and an initial temperature; the engine is
[`galerkin.transient_buoyant_flow`](../galerkin/transient_buoyant_flow.md): Taylor–Hood P2/P1 flow on the fluid
regions, a P2 temperature on every region, SUPG by default, backward Euler in the first step and BDF2 after, on
uniform steps, from rest.

The limits are the engine's and are listed under [Limits](#limits): uniform steps, rest as the only initial
velocity, the flux, convection, velocities, traction and body force constant in time. A document that asks for
more is refused by name.

Two examples:

- [`examples/simcase/transient_buoyant_cavity.json`](../../../examples/simcase/transient_buoyant_cavity.json): a
  square air cavity, 20 mm, its left wall at 298.15 K and its right wall at 288.15 K, from rest at 293.15 K. 30 steps
  of 0.1 s on 2.5 mm elements take it to the start of the circulation; the fields are saved at 0, 1.5 and 3 s and
  two probes (`hot_side` at (2, 10) mm, `centre` at (10, 10) mm) are sampled at every step. At 3 s the hot wall
  takes in 0.542464 W/m and the largest speed is 0.01869 m/s. About 6 s.
- [`examples/simcase/transient_buoyant_glazing_warmup.json`](../../../examples/simcase/transient_buoyant_glazing_warmup.json):
  the double glazing of the steady kind (two 20 mm air gaps and a 4 mm fused silica pane, 100 mm tall), uniform at
  283.15 K. Its inner side is ramped by a table, one value per study time, to 293.15 K over 20 s (16 steps of
  1.25 s), the outer side stays at 283.15 K, and the fields are saved at 0, 5, 10 and 20 s. The pane stores heat
  (physmat's density and specific heat of fused silica, 1.70 MJ/(m³ K)), so at 20 s it is still within 0.11 K of
  283.15 K and the outer side releases 0.0012 W/m. At 20 s the inner side takes in 2.85092 W/m and the largest speed
  is 0.05691 m/s. About 8 s.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/transient_buoyant_cavity.json"))
result.output_times                       # [0, 1.5, 3] s
result.field("velocity")                  # (3, n_f + e_f, 2) m/s at those instants
s = result.summary()
s["series"]["inward_heat_rate_per_depth"]["left"]   # per step, W/m
s["series"]["probes"]["centre"]["temperature"]      # at every instant, K
s["last_instant"]["maximum_speed"]                  # {"value": 0.01869, "unit": "m/s"}
```

## Keys

The geometry, the materials and every key of the steady kind's `physics.<n>` are those of
[`thermal.buoyant2d`](buoyant_flow.md#keys), with its refusals and its review rules (a fluid border without a flow
condition, two names on the same edges, a gas without `dynamic_viscosity`, a net flux into an enclosed fluid,
adjacent walls at different temperatures, the Nusselt layout). The changes:

| Key | Meaning |
|---|---|
| `type` | `thermal.transient_buoyant2d` |
| `initial_temperature` | required, no default. A temperature (`"293.15 K"`); the affine object of [`thermal.transient2d`](thermal_transient2d.md) (`{"type": "affine", "reference_temperature": ..., "temperature_gradient": {"unit": "K/m", "values": [gx, gy]}}`, from the lower-left corner of the component); or `{region: K}`, one value per region of the mesh, every region given, a node shared by regions taking the mean of their values. The velocity starts at rest |
| `prescribed_temperature.<tag>` | as the steady kind, or a tagged array `{"unit": "K", "values": [...]}` with one value per study time, linear in time between instants. Its first value must equal the initial temperature on that boundary, to 1e-12 relative (the engine's rule for two temperatures of one degree of freedom); a constant may differ from the initial temperature (a step at the start) |
| `inward_heat_flux`, `convection` | as the steady kind, but no prescribed-temperature or positive-convection anchor is needed: a domain whose sides are all flux or insulated is well posed in time, its level set by the initial temperature and the heat stored (a sealed box heated through a wall: the heat put in is the heat stored, to 5.6e-5 on 8 × 8 over 12 steps). The steady kind keeps its refusal |
| `heat_source_density` | as the steady kind, or a tagged array in W/m³ with one value per study time, linear in time between instants |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`: at least two instants, strictly increasing and uniformly spaced by the engine's rule (steps equal to 1e-12 relative, or within the rounding of the instants: 4 eps max\|t\| and 1e-9 of a step) |
| `results.output_times` | optional tagged array of instants, each a study time (to 1e-9 of a step); another instant is refused naming the nearest study time. Default: the first and the last. Fields are saved at these instants only |
| `results.probes` | optional `{name: [x, y]}` in the geometry's length unit: velocity, temperature and pressure at every step. A point outside the mesh is refused |
| `results.save_fields` | as every kind |
| `quasi_static_solids` | optional list of solid materials that store no heat (heat capacity 0, conduction only). A fluid, a material no region uses, or a local material that gives a heat capacity of its own is refused at its entry (`E-CONTRACT`, `E-SELECTION-UNKNOWN`) |

Solids store heat. A solid's material gives `volumetric_heat_capacity`, or `specific_heat_capacity` with its
`mass_density` (ρc = ρ c_p, the rule of a fluid of the steady kind; either may name a physmat temperature table,
evaluated at `reference_temperature`). A library material (`"physmat:fused_silica"`) takes its density and specific
heat from physmat. A solid without them is refused by name, `E-PROPERTY-MISSING` at
`materials.<m>.volumetric_heat_capacity` (at `materials.<m>.mass_density` when only the specific heat is given);
both forms together are `E-CONTRACT`. Its heat capacity is 0 only when `quasi_static_solids` names it. The steady
kind does not read a solid's heat capacity.

Refused by name (`E-CONTRACT`): `load_step_count` and `iteration_limit` (the steady kind's continuation; the message
names `study.time`), `initial_velocity` (rest is the only initial velocity), `restart` and `initial` (no restart
from an earlier run), `density_model` (non-Boussinesq), `turbulence`, `radiation`, `enclosure_radiation`,
`natural_convection`, `element_order`, `flow.model`; an `inward_heat_flux`, a `convection` value, a
`flow.prescribed_velocity`, a `flow.traction` or a `flow.body_force_density` given per time (the engine takes them
constant); any `study` key but `type` and `time` (no adaptive or non-uniform steps). Non-uniform instants are
refused at `study.time`, naming the engine's limit. A table whose length is not that of `study.time` is
`E-VALUE-FORM` at its path; a region of `initial_temperature` that is not a region of the mesh is
`E-SELECTION-UNKNOWN` at its path, and a region left out is `E-KEY-MISSING`.

## The solve

The run is solved in chunks that end at the output instants (and at the last instant), each continuing BDF2 from
the last two levels of the one before (`initial=` of the engine, bit for bit an unbroken run: check U2). Memory
holds two levels, the saved instants and the series.

Before the solve the kind states its estimate (`I-RUN-ESTIMATE` at `study.time`): the unknowns N (velocity,
pressure and temperature), the steps, the wall time 2.2 s × (N / 29,475)^1.5 per step and the peak memory
0.56 GB × (N / 29,475)^1.25 plus 8 bytes × 4 N per saved instant. The model comes from single-thread measurements of
the engine: 2.2, 5.0 and 17.6 s per BDF2 step and 0.56, 1.1 and 3.2 GB at 29,475, 52,603 and 118,827 unknowns
(graded and uniform 8:1 meshes, two Newton solves a step). A run estimated beyond 24 h or 8 GB is refused before any
solve (`E-RUN-ESTIMATE`), the message giving both estimates and the bound: such a study belongs in a script on the
engine. On small documents set-up dominates and the estimate is low (the cavity example: 0.98 s estimated, about
6 s measured); on a 32 × 32 cavity of 50 steps it was about 3 times low (see U11).

A step that does not converge is `E-STEP-STOPPED` at `study.time`, naming the step, its time and the engine's
reason. The instants reached before it and the series up to the last converged step are kept with the error
(`error.partial`): their summary says `"complete": false` with `stopped_at_step` (the step, its time and the
reason), and `simcase run` saves them and exits 2. When fluid enters, at the last level computed, through a border of
the fluid without a prescribed temperature (the rule of `W-BACKFLOW-TEMPERATURE`), the message names that border as
the likely cause and advises a `prescribed_temperature` there or a reversed flow; otherwise it advises a smaller
step. A step up to the third also gets the advice to ramp the prescribed temperature over the first
steps (as the glazing warm-up example does) or to take a shorter step: the glazing warm-up with its pane at
293.15 K from the start stops in step 1 with steps of 40 s and runs with steps of 3 s.

## Open boundaries and the reference temperature

The steady kind's rule holds in time, and the run checks it the same way
([open boundaries](buoyant_flow.md#open-boundaries-and-the-reference-temperature)): a traction says that the
fluid outside is at `reference_temperature`, so with open edges across a height along g and fluid entering at
another temperature, the outside fluid's hydrostatic pressure difference is missing. For an open channel,
`reference_temperature` is the temperature of the fluid that enters, and the properties are numbers at the film
temperature (a physmat table is read at `reference_temperature`). `W-OPEN-REFERENCE` is judged at every output
instant after the first (the run starts at rest), with the steady kind's rule; the message lists the instants and
gives the numbers and the fixes of the last. The vertical channel of the steady page from rest at 293.15 K, on
2.5 mm, 4 steps of 0.25 s: at T_ref 303.15 K it warns at 0.5 and 1 s, and either advised fix gives the flow at
T_ref 293.15 K to 1e-10 relative. Air entering at a temperature that changes in time has no single reference
temperature; the advice is that of the last instant. A step that stops where the openings state a temperature
other than `reference_temperature` names it first (`E-STEP-STOPPED` at `physics.<n>.reference_temperature`).

## Diagnostics and errors

| Code | When | Path |
|---|---|---|
| `I-RUN-ESTIMATE` | always, before the solve: the unknowns, the steps, the estimated wall time and peak memory | `study.time` |
| `E-RUN-ESTIMATE` | the estimate exceeds 24 h of wall time or 8 GB of memory; nothing is solved | `study.time` |
| `W-NON-BOUSSINESQ` | the engine's `non-Boussinesq` warning: beta · max\|T − T_ref\| over the fluid above 0.1, at the step where it is largest | `physics.<n>.reference_temperature` |
| `W-TURBULENCE-LIKELY` | the engine's `turbulence likely` warning: a Rayleigh estimate above 1e8 | `physics.<n>.gravitational_acceleration` |
| `W-ROUNDING-RESOLUTION` | the engine's `rounding limits the resolution` warning | `physics.<n>.prescribed_temperature` |
| `W-INPUT-JUMP` | the engine's `time-dependent inputs jump` warning: an input discontinuous in time makes BDF2 first order from there (a table is linear between instants, so it has kinks, not jumps) | `physics.<n>.prescribed_temperature` (`heat_source_density` when the source is the only table) |
| `W-HEAT-DEFECT` | the engine's `heat balance` warning: at some step the heat crossing the boundary and stored misses more than 1e-3 of the largest heat term (the divergence heat defect −∫ρc T div u and Newton's residual) | `study.time` |
| `W-NEWTON-RESIDUAL` | the engine's `Newton's residual` warning: the free temperature rows leave more than 1e-3 of the largest heat term | `study.time` |
| `W-BUOYANT-ENGINE` | another warning of the engine, whose first words have no code here; its text is in the message and the run succeeds | `physics.<n>` |
| `W-PRESCRIBED-FLOW` | at the last output instant after the first: the solved flow rate through an inlet is more than 1 % off that of its `prescribed_velocity`, because it has too few elements beside a wall or a solid ([as in the steady kind](buoyant_flow.md#diagnostics-and-errors)) | `physics.<n>.flow.prescribed_velocity.<name>` |
| `W-BACKFLOW-TEMPERATURE` | fluid enters through a boundary without a prescribed temperature (judged on the names with a flow condition, as the steady kind), judged at every output instant (the message lists them) | `physics.<n>.flow` |
| `W-INLET-TEMPERATURE`, `W-INLET-CONDUCTION` | as in [`thermal.buoyant2d`](buoyant_flow.md#diagnostics-and-errors), judged at the last output instant | `physics.<n>.prescribed_temperature.<name>` |
| `W-OPEN-REFERENCE` | the open boundaries of a fluid part span a height along g and the fluid enters at a temperature other than `reference_temperature`, judged at every output instant (the message lists them; [open boundaries](#open-boundaries-and-the-reference-temperature)) | `physics.<n>.reference_temperature` |
| `I-LIBRARY-TEMPERATURE` | as the steady kind (also for a library solid's density and specific heat) | `materials.<m>` |
| `I-UNUSED-PROPERTY` | a solid's material gives keys its heat capacity is not taken from (`mass_density` beside `volumetric_heat_capacity`, or `mass_density` on a solid in `quasi_static_solids`) | `materials.<m>` |
| `E-PROPERTY-MISSING` | a solid gives no heat capacity and `quasi_static_solids` does not name it | `materials.<m>.volumetric_heat_capacity` (or `.mass_density`) |
| `E-STEP-STOPPED` | a step does not converge; the instants before it are kept, marked incomplete | `study.time` |

Each chunk is one engine call. A warning given in one chunk is the engine's text, its step numbers counted from the
start of the run. One given in several chunks (the same text once its step references are taken out, other figures
aside) is one warning of its code and path: the text without its step references, from the last chunk that gave it,
naming the steps of the chunks that gave it, as in `(in time steps 1–3 and 7–12)`, and, when the figures differ
between them, whose figures they are (`; the figures are those of time steps 7–12`).

## Results

Fields at the output instants (`fields.npz`, with `output_times`): `temperature` (F, N + E) K at the P2 dofs of the
mesh (nodes, then the midpoints of `edges`), `velocity` (F, n_f + e_f, 2) m/s at the flow sub-mesh's P2 dofs,
`pressure` (F, n_f) Pa at its nodes (zero mean per enclosed part; NaN at the first instant, where the run starts
without one), `flow_node_part`, and the mesh arrays of the steady kind.

The summary holds:

- `series` at every step: `time`, `stored_heat_per_depth` and `kinetic_energy_per_depth` (S+1 values),
  `inward_heat_rate_per_depth` per prescribed-temperature tag (the engine's reactions, mass term included),
  `inward_flux_heat_rate_per_depth`, `inward_convective_heat_rate_per_depth`, `generated_heat_rate_per_depth`,
  `heat_storage_rate_per_depth`, `prescribed_heat_rate_per_depth`, `advective_heat_rate_per_depth`,
  `residual_heat_rate_per_depth`, `outward_enthalpy_flow_per_depth`, `relative_energy_balance`,
  `relative_heat_defect`, `newton_solves` (S values, each at the instant its step reaches), and `probes` (velocity
  and temperature at every instant, pressure per step);
- `last_instant`: the steady kind's summary at the last saved instant: the time, `maximum_speed`,
  `temperature_by_region`, `inward_heat_rate_per_depth`, `nusselt_number_by_part` with its layout rules and
  `nusselt_number_note` (while the run is not stationary the hot wall's intake and the cold wall's release differ,
  and the number is left out), `outward_enthalpy_flow_per_depth`, `volumetric_flow_rate_per_depth` and,
  after the first instant, `prescribed_flow` (the `requested` and the `actual` flow rate of each inlet), and
  `open_boundary_reference` (the numbers of `W-OPEN-REFERENCE` at that instant, as in the steady kind);
- `rayleigh_number` per fluid region, the largest over the steps; `fluid_parts`, `material_values`,
  `pressure_note`;
- `time_step`, `step_count`, `steps_computed`, `saved_times`, `largest_relative_heat_defect` (its value, step and
  time), `run_estimate`, `complete` and, for a partial result, `stopped_at_step`;
- `warnings`.

## Validation

`tests/simcase/test_transient_buoyant_flow_documents.py` holds the checks, with their thresholds fixed before the
code (2026-12-23, with one amendment the same day). Measured on Linux, single thread, 2026-12-23. Unless named, the
case is the example cavity on 5 mm elements, 12 steps of 0.1 s, fields at 0, 0.6 and 1.2 s.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| U1 | the run against one direct `solve_transient_buoyant_flow` call on the run's mesh, inputs taken by the test (physmat at T_ref, walls as constants), `field_interval=1` | bit for bit at every output instant and in every series and probe | equal |
| U2 | output at every 5th instant (four chunks) against output at the last only (one chunk) | bit for bit at the common instants and in every series | equal |
| U3 | the SI document (Ra 8.39e3, Pr 0.710) against the engine's nondimensional cavity on the mesh scaled by 1/L, t* = t alpha / L² | u, p, T ≤ 1e-9 of the range | u 2.0e-14, p 1.2e-13, T 5.7e-14 |
| U4 | the example cavity from rest, 120 steps of 10 s, against `thermal.buoyant2d` on the same mesh (slow) | last step's change ≤ 1e-9 of the range; u, p, T ≤ 1e-8 of the range; heat rates ≤ 1e-8 relative | change u 4.6e-16, p 6.3e-16, T 5.7e-15; u 9.1e-12, p 1.1e-11, T 1.6e-12; heat rates 2.8e-12 |
| U5 | the physmat tables | at `reference_temperature` to 1e-15 relative | as required |
| U6 | 17 refusals: the keys not in scope, non-uniform time, an output time that is no study time, a table of the wrong length, a first table value against the initial temperature, `load_step_count` and `iteration_limit`, a region that is not in the mesh | each code at its path | as required |
| U7 | the six engine prefixes and a made-up one, added to the engine's result; a heat-balance warning added in the first and the last of three chunks (steps 1–3, 4–6, 7–12) and a Newton warning with different figures in the first two | each code at its path; the made-up one `W-BUOYANT-ENGINE`, the run succeeds; one warning each, naming "time steps 1–3 and 7–12" and "time steps 1–6" (the figures of 4–6) | as required |
| U8 | the left wall ramped by a table, 293.15 to 298.15 K, against the direct call with the same piecewise-linear callback | bit for bit | equal |
| U9 | the stored heat change over the run, 3/2 H_S − 1/2 H_{S−1} − 1/2 H_1 − 1/2 H_0 (backward Euler, then BDF2), against dt times the summed net heat rate, from the saved series | 1e-10 of the largest term | 4.6e-13 of 0.676 J/m (the heat through each wall over the run; post hoc: the first version took the net prescribed rate, which this centro-symmetric cavity makes rounding) |
| U10 | the cavity at 10 K levels (walls 15 and 5 K, constant air properties) against the same shifted by 300 K | u and T − 300 K ≤ 1e-12 of the range, no `W-ROUNDING-RESOLUTION` | u 9.1e-15, T 3.2e-14; no warning |
| U11 | the estimate: a document beyond 24 h (3000 steps on 0.25 mm) and one beyond 8 GB (1500 saved instants) are refused before any solve; on a 32 × 32 cavity of 50 steps the estimate against the measured time (slow) | refused before the engine is called; within a factor of 3 | refused as required; registered, not met: measured 305 s and 295 s against 96.8 s estimated (ratios 3.15 and 3.05), and 242 s in a third run (2.50); recorded here, not asserted (the slow test asserts the estimate's form and records the measured time) |
| U12 | a step made to fail at t = 0.8 s, against the same run stopped at 0.7 s; and through `simcase run` | the instants before it bit for bit, `"complete": false`, a non-zero exit | equal at 0, 0.3, 0.6 s and in every series; exit 2 |
| U13 | solids store heat: two solid slabs in series (8 mm each: k 1 and 0.25 W/(m K), ρc 2e6 J/(m³ K) given and 1000 kg/m³ × 500 J/(kg K)) and a 4 mm liquid layer at rest (gravity along x towards the cold side, stable; \|u\| about 1e-11 m/s), 20 × 2 mm, the face x = 0 stepped from 300 to 310 K, x = 20 mm held at 300 K; against 1D finite volumes with a node on each interface, integrated exactly in time (eigenvectors), Richardson-extrapolated from 40 and 80 cells per mm (it moves the interface by 1.7e-9 K from 20 and 40). The a-b interface temperature and the stored heat change at 5 and 10 s | 1 mm, 40 steps of 0.25 s: interface within 2e-3 K, stored heat within 4e-4 relative (post hoc: about 2.5 times the measured error, BDF2's); orders: steps of 1, 0.5, 0.25 s at least 1.8; meshes 2, 1, 0.5 mm (differences, slow) at least 2.5 | interface 8.0e-4 and 3.0e-4 K, stored heat 1.6e-4 and 4.1e-5; time orders: stored heat 2.01, 1.89 (5 s) and 1.94, 1.90 (10 s), interface 2.31, 2.04 (10 s), registered, not met: the interface at 5 s, 1.69 and 1.74; mesh orders 4.16, 4.06 (interface) and 4.70, 4.10 (stored heat) |
| Open boundaries | `tests/simcase/test_buoyant_open_reference.py`: the vertical open channel above; the 60 × 10 mm horizontal channel of the steady page, 2 steps of 0.1 s | warns where fluid enters away from T_ref; either advised fix returns the flow at T_ref = T_in to 1e-10 relative; quiet at T_ref = T_in | as required (Linux, single thread, 2026-12-24) |

Injections, each run through its check:

| Injection | Check | Measured |
|---|---|---|
| time read in ms | U3 | u 0.50 |
| the initial temperature in °C taken as K | U3; U10 | U3: T 27; U10 does not see it (registered, not met): both documents move by the same 273.15 K, 9.3e-16 and 1.7e-15 |
| output instants off by one level | U1 | the fields at 0 and 0.6 s differ |
| a table held stepwise instead of linear | U8 | the fields at 0.6 s differ |
| chunks restarted with backward Euler | U2 | T 5.9e-2 K |
| beta read in ppm/K | U3 | p 0.65 |
| a warning code swapped | U7 | caught |
| the solids' heat capacity taken as 0 (the kind before U13) | U13 | interface 8.07 and 7.93 K off, stored heat 0.97 and 0.95 relative |
| the probes in mm taken as m | U1 | the points fall outside the cavity and the run is refused (`E-SELECTION-UNKNOWN`) |

Notes:

- The default tests of this page take about 21 s single-thread (46 tests, each below 3.5 s); U4 (12 to 14 s), U13's
  mesh orders (11 s), U11's cavity (240 to 300 s) and the two examples (4.9 s and 9.4 s, each below 10 s) are in the
  slow set. Since a review (2026-12-23), with the galerkin page's default tests the piece took 97 s here against a
  budget of about 45 s, so U2's injection (1.5 s), U8's table (1.7 s), U10's injection (1.8 s), U11's two refusals
  before any solve (1.9 s and 1.6 s), U12 (1.5 s) and U13's order in dt (2.4 s) are in the slow set too (post hoc). The examples' 10 s bound is measured as CPU time of a child process with one BLAS and
  OpenMP thread, not as wall time: changed after registration, because a loaded machine stretched the glazing
  warm-up's wall time to about 11 s (8.0 to 9.3 s idle). On an idle machine the two agree (4.9 and 9.4 s both).
- U13's time order at 5 s is not met for the interface temperature (1.69 and 1.74): 5 to 20 steps after the face is
  stepped the error has not settled to its order; at 10 s it has (2.31 and 2.04), and the stored heat meets it at
  both instants.
- U11's factor is not met: the 32 × 32 cavity took about 6 s per step, three times the model's 1.9 s. The model was
  measured with two Newton solves a step. The factor is recorded on this page and in the register of criteria not
  met, and not asserted: the slow test on that cavity asserts the estimate's form (the model above, stated before the
  solve) and that the measured time is recorded in the result and its summary. The model is not changed by this
  record.

## Limits

- Constant in time: the inward heat flux, the convection, the velocities, the traction and the body force; only
  prescribed temperatures and the source may follow a table.
- With open boundaries, the reference temperature is the entering fluid's temperature; a physmat table is then
  read there, not at the film temperature.
- A warm channel started from rest can stop early, and at the right reference temperature. The vertical open
  channel of the steady page from rest at 293.15 K on 2.5 mm with `reference_temperature` 293.15 K (the entering
  air's): steps of 0.5 s and of 0.25 s both stop at t = 1.5 s (`E-STEP-STOPPED`, Newton not converging), while
  the same channel at 303.15 K runs on to 2 s with either step. 4 steps of 0.25 s, to 1 s, run. The outputs reached
  before the stop are kept.
- Uniform steps, no adaptivity; rest is the only initial velocity; no restart from a saved run.
- The engine's limits: laminar, Boussinesq with constant properties at the reference temperature, planar 2D, per
  metre of depth (see [transient buoyant flow in 2D](../galerkin/transient_buoyant_flow.md)).
- The run estimate is a model of the engine on one machine; on small documents it is low (set-up dominates).
- Headless: Python and the CLI only.
