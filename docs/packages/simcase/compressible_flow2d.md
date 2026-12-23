# Compressible flow documents (`flow.compressible2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/compressible_flow2d.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) · [Document format 0.3](document_format.md)

The type solves the 2D Euler equations of one calorically perfect ideal gas through
[`galerkin.compressible_flow`](../galerkin/compressible_flow.md): cell-centred finite volumes on triangles, one value
per triangle, explicit time stepping, in SI units, per metre of depth. Its key rules: **every boundary carries exactly
one condition** (there is no default wall), and **a misuse of an inflow or outflow condition is reported by name**:
an error before the first step when the document alone proves it, a warning from the engine's counts when it depends
on the flow.

```python
from simcase import Document, run, examples

wedge = run(Document.from_dict(examples.EXAMPLES["compressible_wedge_oblique_shock"]))
wedge.solved.pressure[-1]                 # (T,) Pa per triangle at the end time
wedge.summary()["step_ratio"]             # measured over predicted steps
```

Shipped example: [`compressible_wedge_oblique_shock.json`](../../../examples/simcase/compressible_wedge_oblique_shock.json),
Mach 2 air (100 kPa, 300 K) onto a 10° wedge, the engine page's W1 in SI: a 0.8 m × 1 m domain, the wedge a void
polygon from x = 0.1 m to the right side, element size 25 mm, marched to 3.456 ms. The exact oblique shock has
β = 39.31° and p2/p1 = 1.7066.

The viscous form (no-slip walls, constant or Sutherland transport) is a second step: it needs the engine's viscous
stage. Until then `no_slip_wall`, `transport` and `transport_model` in the physics entry, and `dynamic_viscosity` or
`thermal_conductivity` in the gas record, are refused by name (`E-CONTRACT`, "needs the engine's viscous stage").

## Geometry, mesh and gas

- A version 1 block with one `2d` component, meshed by `mesh.element_size` on the region route of
  [`flow.stokes2d`](flow2d.md). An axisymmetric component is refused. A void feature is an obstacle; its border is
  the boundary `outer`.
- One gas: every region's material is the same local record with `heat_capacity_ratio` (a bare number, > 1) and
  `specific_gas_constant` (J/(kg K) or kJ/(kg K)). A `physmat:` reference, a second material and a missing property
  are refused.
- The regions matter only for `initial_per_region` (a shock tube's two halves).

## Physics keys

```json
"physics": {"gas": {
  "type": "flow.compressible2d",
  "initial": {"mass_density": "1.1614 kg/m^3", "velocity": ["694.4 m/s", "0 m/s"], "pressure": "100 kPa"},
  "supersonic_inflow": {"left": {"mass_density": "1.1614 kg/m^3", "prescribed_velocity": ["694.4 m/s", "0 m/s"],
                                 "pressure": "100 kPa"}},
  "supersonic_outflow": ["right"],
  "subsonic_inflow": {"<b>": {"total_pressure": "...", "total_temperature": "...", "flow_direction": [1, 0]}},
  "subsonic_outflow": {"<b>": {"pressure": "..."}},
  "slip_wall": ["bottom", "outer"],
  "periodic": [{"tags": ["bottom", "top"], "translation": ["0 m", "1 m"]}],
  "scheme": {"courant_number": 0.5, "riemann_solver": "hllc", "carbuncle_remedy": true,
             "reconstruction": "linear", "limiter": "venkatakrishnan"},
  "end_time": "3.456 ms"}}
```

- `initial` is one state (`mass_density`, `velocity`, `pressure`), or `initial_per_region: {region: state}` gives one
  state per material region (every region, once). Constants only. Density and pressure must be > 0 (`E-DOMAIN`).
- **Every boundary** (the domain sides, `outer` when the component has a void, and the `boundary_tags` names) is in
  exactly one map. A missing boundary is `E-KEY-MISSING` at `physics.<name>`, naming it; a boundary in two maps is
  `E-CONTRACT` at the second; an unknown name is `E-SELECTION-UNKNOWN`. A boundary selection is refused: give the
  conditions to sides and tags. A domain side that the mesh has no edge on (bordered by a void only) is left out of
  the engine's conditions.

| Map | Engine condition | Quantities |
|---|---|---|
| `supersonic_inflow` | `SupersonicInflow(mass_density, prescribed_velocity, pressure)` | kg/m^3, m/s, Pa |
| `supersonic_outflow` | `SupersonicOutflow()` | — |
| `subsonic_inflow` | `SubsonicInflow(total_pressure, total_temperature, flow_direction)` | Pa, K, a direction (bare numbers) |
| `subsonic_outflow` | `SubsonicOutflow(pressure)` | Pa |
| `slip_wall` | `SlipWall()` | — |
| `periodic` | `Periodic(tags=(a, b), translation)` under both tags | m |

- **Units.** The document is SI throughout, and other menu units are read to SI before the engine is called:
  pressures in Pa, kPa (also MPa, bar, psi); `total_temperature` in K, mK or degC (absolute); `translation` in mm or
  m; `end_time` and study times in us, ms or s; `specific_gas_constant` in J/(kg K) or kJ/(kg K). `density` is refused
  as an alias of `mass_density`.
- `scheme`: the engine's keys and defaults, echoed in `defaults_applied`. `courant_number` lies in (0, 1].
- **Study.** `{"type": "single"}` is the steady use: march to the entry's `end_time` and keep the last state.
  `{"type": "transient", "time": ...}` keeps the state at each study time (at most 20,001), the last being the end
  time; `end_time` is then refused. The result also holds t = 0.
- `max_steps`: the engine's step limit, by default 3 × the predicted steps, 6 × when a region starts at rest (an
  expansion into gas at rest can raise |u| + c towards 5 c0). Reaching it is `E-SOLVE-STOPPED`.
- `maximum_cell_steps` (default 2e9) and `accept: {code: reason}` (warnings acknowledged by name).

## Misuse of the in- and outflow conditions

A misuse that the document alone proves is an error, before meshing on a straight domain side, or after meshing and
before the first step on any boundary (with the state of the cell next to each edge). A misuse that depends on the
evolving flow is a warning from the engine's counts per boundary tag, which `accept` can acknowledge. Each count
that grew in the last output interval is also listed in `summary.misuse_in_last_interval`.

| Code | When | Path |
|---|---|---|
| `E-INFLOW-DIRECTION` | `flow_direction` does not point into the domain at some edge | `physics.<n>.subsonic_inflow.<b>.flow_direction` |
| `E-INFLOW-SUBSONIC` | a `supersonic_inflow` state with \|u\| < c; the words give that state's total pressure and temperature for a `subsonic_inflow` | `physics.<n>.supersonic_inflow.<b>` |
| `W-INFLOW-SUBSONIC-EDGES` | the state enters some edges at a normal speed between 1e-3 c and c (validate: domain sides; run: every edge). A state along the boundary (a far-field side) or leaving it is not warned | same |
| `E-EXTRAPOLATED-INFLOW` | the initial state enters a `supersonic_outflow` at a normal Mach number ≥ 1 | `physics.<n>.supersonic_outflow[i]` |
| `W-EXTRAPOLATED-INFLOW` | validate: the initial state enters a `supersonic_outflow` side at 1e-3 c to c; run: `extrapolated_inflow_edge_stages` > 0 | same |
| `W-OUTFLOW-PRESSURE-IGNORED` | validate: the initial state leaves a `subsonic_outflow` side supersonically with a pressure not above its normal-shock pressure; run: `ignored_outflow_pressure_edge_stages` > 0 | `physics.<n>.subsonic_outflow.<b>.pressure` |
| `W-OUTFLOW-BACKFLOW` | validate: the initial state enters a `subsonic_outflow` side; run: `outflow_backflow_edge_stages` > 0 | `physics.<n>.subsonic_outflow.<b>` |
| `W-INFLOW-CLIPPED` | run: `clipped_inflow_edge_stages` > 0 | `physics.<n>.subsonic_inflow.<b>` |
| `W-LOW-MACH` | the largest inflow Mach number is below 0.2 (a `supersonic_inflow`'s \|u\|/c; a `subsonic_inflow`'s isentropic M from its total pressure and the lowest `subsonic_outflow` pressure); at run, the engine's own low-Mach warning. Not raised without an inflow | `physics.<n>` |
| `W-SHORT-END-TIME` | a single study whose `end_time` is shorter than one transit of the domain's longer side at the inflow speed (without an inflow, at the largest initial \|u\| + c) | `physics.<n>.end_time` |
| `W-WEAK-SHOCK-LIMITER` | the default limiter, and two different initial states, or a `supersonic_inflow` state and the initial state, with a pressure ratio below 1.3 | `physics.<n>.scheme.limiter` |

Also: `E-UNIT-DIMENSION`, `E-DOMAIN` (γ ≤ 1, a Courant number outside (0, 1], a non-positive initial density or
pressure), `E-KEY-UNKNOWN`, `E-VALUE` (another engine refusal, in the engine's words) and `E-SOLVE-STOPPED` (a
density or pressure at or below zero, with the time, step, stage and cell centroid, or `max_steps` reached; no
partial result).

## Cost

After meshing and before the first step the kind predicts the steps: per output interval, the interval over
dt0 = C · min r_in / (|u| + c), with r_in the inscribed radius of each triangle and |u| + c the initial state's, and
the boundary states' (a supersonic inflow's |u| + c, a subsonic inflow's estimated speed plus its sound speed) on the
smallest cell. The prediction is `I-EXPLICIT-COST` (at `study.time`, or at `physics.<n>.end_time` in a single study)
with the work in cell-steps and a time at 4.8e-6 s per cell-step (the engine page's R1). `W-EXPLICIT-COST` above
2e5 predicted steps or 2e8 cell-steps; `E-EXPLICIT-COST` above `maximum_cell_steps`, naming the value that would let
the run start. The summary gives the measured over predicted step ratio and the measured seconds per cell-step.

## Results

`flow.compressible2d-result-v1`, field layout `compressible2d-p0-v1`.

- `fields.npz`: `node_coordinates`, `triangles`, `triangle_regions`, `centroid` (T, 2), `time` (K,), and per triangle
  at every kept instant `mass_density`, `pressure`, `temperature`, `mach_number` (K, T) and `velocity` (K, T, 2);
  `density_residual` (steps,), the area-weighted RMS of d ρ/dt at the start of each step. The arrays carry their
  registry names: the engine's `density` and `cell_centroids` are saved as `mass_density` and `centroid`.
- Summary: `step_count`, `predicted_step_count`, `step_ratio`, `max_steps`, `seconds_per_cell_step`,
  `first_order_cell_stages`, `first_order_cells`, the four misuse counts and `misuse_edge_stages_by_tag`,
  `misuse_in_last_interval`, `boundary_impulse_per_depth` per tag (N s/m), `minimum_mass_density`,
  `minimum_pressure`, `maximum_mach_number` and `density_residual_drop` (last over first; reported, not judged).
- Ports: the pressure and temperature per triangle (outputs only).

## Validation

Registered before the code (gates fixed then, with one amendment before any code). Tests:
`tests/simcase/test_compressible_flow2d.py`; the default selection (56 tests) took 41–50 s at one thread with other
jobs on the machine; the wedge tests and three injections are slow tests. Linux, Python 3.12.

| Id | Case | Gate | Measured |
|---|---|---|---|
| K1 | A channel and a periodic box in SI and in kPa, degC, kJ/(kg K), mm and ms; a total pressure in K; `density` | the same SI engine inputs and results to 1e-12 relative; `E-UNIT-DIMENSION` at the path; the alias refused | met |
| K2 | The document against a direct engine call, written by hand from the tables above, on the kind's mesh: (a) the wedge, (b) Sod in two regions, (c) a Mach 0.5 channel with subsonic in- and outflow and slip walls, (d) a periodic pair | bit-identical ρ, u, v, p, counts, impulse and step count | met |
| K3 | Sod in SI (1 / 0.125 kg/m^3, 100 / 10 kPa, at rest) on a 1 m × 0.05 m strip, h = 10 mm, 0.632 ms, against the exact Riemann solution | L1 rel(ρ) ≤ 2.0e-2 | 6.5e-3: met |
| K4 | The wedge example on its document mesh (4,713 triangles), the engine page's measures | p2/p1 plateau within 0.3 % of 1.7066; shock angle within 1.0° of 39.31°; the four counts 0; no warning | −2.5e-4; 39.82°; 0; none: met |
| K5 | Load-time refusals, no mesh and no engine call: the three `E-` codes above; a missing, doubled or unknown boundary; an unknown key; two gases; a library gas; axisymmetric; γ = 1; Courant 0 and 1.5; the viscous keys | refused by code and path | met |
| K6 | One document each: a supersonic outflow on an inflow side entered subsonically, a subsonic outflow at a supersonic exit at the free-stream pressure, a subsonic outflow entered by the gas, a subsonic inflow pushed back, a supersonic inflow entering some edges subsonically | the matching warning in run (and in validate where the table says so); none on the wedge, the channel of K2(c) and Sod | met |
| K7 | `W-LOW-MACH` | a Mach 0.15 channel warns; Mach 0.25 and Sod do not | met |
| K8 | Cost | `I-EXPLICIT-COST` on every gate document; `E-EXPLICIT-COST` at a set `maximum_cell_steps`; `max_steps` reached is `E-SOLVE-STOPPED`; ratios reported | met. Step ratios: wedge 0.960 (predicted 0.9–1.1), Sod 1.77 (1.5–1.8), channel 1.00, periodic box 1.04. Rate on the wedge 5.9e-6 s per cell-step |
| K9 | Fields and summary | the saved arrays equal the result's; the summary's counts equal the engine's | met |
| K10 | Determinism | two runs bit-identical | met |
| K11 | The wedge example alone, one thread | ≤ 60 s | 66.4–68.7 s in four runs, its CPU time equal to its wall time (the engine call alone 59.0 s): **registered, not met** |
| K12 | Injected defects in the kind's mapping: (a) the static pressure passed as `total_pressure`, (b) degC read as K, (c) the maps exchanged, (d) a count dropped from the summary, (e) the region order reversed | each detected by its gate | (a) K2(c) not bit-identical, inlet Mach 0.413 against 0.500; (b) K1's SI inputs differ; (c) Sod not bit-identical, and the wedge refused before its first step (a subsonic inflow along the top side points out of the domain); (d) no run-time `W-OUTFLOW-BACKFLOW`; (e) Sod L1 0.99: all detected |

**K11, not met.** The registration estimated 2,420 triangles (2A/h²) and 12–27 s. The document mesher makes 4,713
triangles at h = 25 mm, and the run took 2,405 steps at 5.9e-6 s per cell-step (the registration's rate 4.8e-6), so
the wedge takes about 67 s on this machine, with other jobs running on its other cores. The example keeps the
registered element size and end time.

**Decisions where the registration left the choice open** (no gate changed):

- Saved arrays use registry names (`mass_density`, `centroid`); `density` is a refused alias in the registry.
- A dimensionless value is a bare JSON number in documents (`"heat_capacity_ratio": 1.4`, `"courant_number": 0.5`).
- `W-INFLOW-SUBSONIC-EDGES` warns where the state enters at a normal speed between 1e-3 c and c; a supersonic state
  along a far-field side (the wedge's top) is not warned, as on the engine page.
- `W-SHORT-END-TIME` is a single-study warning (a transient study ends where its author chose), and the length is the
  domain's longer side.
- The list maps' paths are `physics.<n>.supersonic_outflow[i]` and `physics.<n>.slip_wall[i]`.
- `misuse_in_last_interval`: a single study is one interval; in a transient study a non-zero count is compared with a
  second run to the previous study time (the same run up to it).
- The cost diagnostics are at `physics.<n>.end_time` in a single study, which has no `study.time`.
- Ports: the pressure and temperature per triangle (the provider table needs at least one port).

## Limits

- Inviscid, one calorically perfect ideal gas, planar 2D, one component; constant initial and boundary values.
- Explicit time stepping with a global step: steady states by time marching only.
- The engine's limits hold: the subsonic conditions reflect sound, `SupersonicOutflow` is not exact where gas enters,
  the default limiter leaves oscillations at weak shocks, there is no low-Mach correction
  ([engine limits](../galerkin/compressible_flow.md#limitations)).
- Headless (Python and the command line; Studio does not run it).
