# Compressible flow documents (`flow.compressible2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/compressible_flow2d.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) · [Document format 0.3](document_format.md)

The type solves the 2D Euler equations of one calorically perfect ideal gas through
[`galerkin.compressible_flow`](../galerkin/compressible_flow.md): cell-centred finite volumes on triangles, one value
per triangle, explicit time stepping, in SI units, per metre of depth, or over the full revolution with an axisymmetric component
(below). Its key rules: **every boundary carries exactly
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
polygon from x = 0.1 m to the right side, element size 25 mm, marched to 3.456 ms. That is 3.6 acoustic transits, too short for a steady verdict, so the example accepts `W-NOT-STEADY` with its reason. The exact oblique shock has
β = 39.31° and p2/p1 = 1.7066.

Two axisymmetric examples, **coarse meshes to see the shape, not accuracy checks** (each runs in under a minute on
one thread; the accuracy is the study's, on finer meshes, on the [engine page](../galerkin/compressible_flow.md#axisymmetric-flow)):
- [`compressible_cone_taylor_maccoll.json`](../../../examples/simcase/compressible_cone_taylor_maccoll.json): Mach 2 air
  (100 kPa, 300 K) onto a 15° cone (a void polygon on the axis, 1 m long) in a [0, 1] × [0, 1.2] m domain, 50 mm
  elements, 10.5 acoustic transits; 45 s, settled, no warning. On this mesh the cone pressure is 2.2 % below the
  Taylor–Maccoll value (1.5663 p∞) and the shock about 1.4° below 33.91°; on R_base/40 the study measures −0.45 %
  and −0.13°.
- [`compressible_conical_nozzle.json`](../../../examples/simcase/compressible_conical_nozzle.json): a conical
  converging–diverging nozzle (inlet radius 0.15 m, throat 0.10 m, exit 0.15 m), 5 bar and 300 K in, a supersonic
  exit, **started from 1 bar at rest** (from nearly the total pressure a nozzle starts slowly: see the engine page),
  30 mm elements, 14.63 ms (10.3 acoustic transits); 45 s, settled. Its mass flow is 36.34 kg/s against the choked
  36.65 kg/s (−0.86 %) and its exit Mach number 2.31 against 2.33. It reports two `I-STARTUP-MISUSE` (gas entered
  through the supersonic outflow and the inflow was clipped while the nozzle started, both before the last tenth):
  information, not warnings, and expected for a start-up. The study measured the 291 s and 2,589 s of its first,
  finer forms against a registered limit of 60 s (registered, not met), and this coarser form was chosen after that.

The viscous form (no-slip walls, constant or Sutherland transport) is a second step: it needs the engine's viscous
stage. Until then `no_slip_wall`, `transport` and `transport_model` in the physics entry, and `dynamic_viscosity` or
`thermal_conductivity` in the gas record, are refused by name (`E-CONTRACT`, "needs the engine's viscous stage").

## Geometry, mesh and gas

- A version 1 block with one `2d` or `axisymmetric` component, meshed by `mesh.element_size` on the region route
  of [`flow.stokes2d`](flow2d.md). A void feature is an obstacle; its border is the boundary `outer`.
- **Axisymmetric** ((r, z) = (x, y), no swirl): the engine's `coordinate_system="axisymmetric"`
  ([axisymmetric form](../galerkin/compressible_flow.md#axisymmetric-flow)). Vectors are [r, z].
  - A domain from r = 0 has the side `axis` in place of `left`: the symmetry axis, through which no flux passes.
    It takes no condition, and naming it is refused. A domain from r > 0 (an annulus) keeps `left` as a boundary.
  - Refused, because gas would cross the axis: a `supersonic_inflow` velocity or a `subsonic_inflow` direction with
    a radial component on `bottom` or `top` when the domain starts at r = 0. A `periodic` pair translates along z
    only.
  - The totals are over the full revolution (below); the steady-state measures use them unchanged.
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
- **Pressures are absolute**, not gauge: the initial pressure, a `supersonic_inflow` pressure, a `subsonic_outflow`
  back pressure and a `total_pressure` at or below 0 Pa are `E-DOMAIN` at their own path.
- **Every boundary** (the domain sides, `outer` when the component has a void, and the `boundary_tags` names) is in
  exactly one map. A missing boundary is `E-KEY-MISSING` at `physics.<name>`, naming it; a boundary in two maps is
  `E-CONTRACT` at the second; an unknown name is `E-SELECTION-UNKNOWN`. A boundary selection is refused: give the
  conditions to sides and tags. A domain side that the mesh has no edge on (bordered by a void only) is left out of
  the engine's conditions. A side whose every edge a `boundary_tags` entry retags is not a boundary of its own: give
  the condition to the tag; a condition on the side as well is `E-CONTRACT` at its path, as one edge under two
  names is (it would reach no edge).

| Map | Engine condition | Quantities |
|---|---|---|
| `supersonic_inflow` | `SupersonicInflow(mass_density, prescribed_velocity, pressure)` | kg/m^3, m/s, Pa |
| `supersonic_outflow` | `SupersonicOutflow()` | — |
| `subsonic_inflow` | `SubsonicInflow(total_pressure, total_temperature, flow_direction)` | Pa, K, a direction (bare numbers) |
| `subsonic_outflow` | `SubsonicOutflow(pressure)` | Pa |
| `slip_wall` | `SlipWall()` | — |
| `periodic` | `Periodic(tags=(a, b), translation)` under both tags | m |

- **Units.** The document is SI throughout, and other menu units are read to SI before the engine is called:
  pressures, `total_pressure` included, in Pa, kPa (also MPa, bar, psi); `total_temperature` in K, mK or degC (absolute); `translation` in mm or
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
that grew in the judged part is also listed in `summary.misuse_in_last_interval`, and `summary.misuse_last_time` gives
when each count last grew at each tag.

**A steady (single) study is judged by its last tenth.** A count that last grew at or before 0.9 × `end_time` is the
start of the run: it is the information `I-STARTUP-MISUSE` at the same path, with the time of its last growth, and
`run --strict` passes. A count that grew in the last tenth keeps its warning, which says so. A subsonic duct started
from rest typically clips its inflow and lets gas back through its outflow for a while; that is start-up. A transient
study keeps the rule of the last output interval, and every warning gives the time of its last growth.

| Code | When | Path |
|---|---|---|
| `E-INFLOW-DIRECTION` | `flow_direction` does not point into the domain at some edge | `physics.<n>.subsonic_inflow.<b>.flow_direction` |
| `E-INFLOW-DIRECTION` | a `supersonic_inflow` state enters at no edge of its boundary and leaves at some (by more than 1e-3 c; a wrong sign of the velocity). Validate on a domain side; run, before the first step, on every boundary | `physics.<n>.supersonic_inflow.<b>.prescribed_velocity` |
| `E-INFLOW-SUBSONIC` | a `supersonic_inflow` state with \|u\| < c; the words give that state's total pressure and temperature for a `subsonic_inflow` | `physics.<n>.supersonic_inflow.<b>` |
| `W-INFLOW-SUBSONIC-EDGES` | the state enters some edges at a normal speed between 1e-3 c and c (validate: domain sides; run: every edge). A state along the boundary (a far-field side) or leaving it is not warned | same |
| `E-EXTRAPOLATED-INFLOW` | the initial state enters a `supersonic_outflow` at a normal Mach number ≥ 1 | `physics.<n>.supersonic_outflow[i]` |
| `W-EXTRAPOLATED-INFLOW` | validate: the initial state enters a `supersonic_outflow` side at 1e-3 c to c; run: `extrapolated_inflow_edge_stages` > 0 | same |
| `W-OUTFLOW-PRESSURE-IGNORED` | validate: the initial state leaves a `subsonic_outflow` side supersonically with a pressure not above its normal-shock pressure, or, with the carbuncle remedy on, within 1.03 times it (the held band below); run: `ignored_outflow_pressure_edge_stages` > 0 | `physics.<n>.subsonic_outflow.<b>.pressure` |
| `W-OUTFLOW-BACKFLOW` | validate: the initial state enters a `subsonic_outflow` side; run: `outflow_backflow_edge_stages` > 0 | `physics.<n>.subsonic_outflow.<b>` |
| `W-FLOW-BROKE-UP` | run: the engine found the flow broken up at some step (its entropy or total enthalpy outside what the initial state and the inflows give) and it came back inside those bounds by the end, with no gas flowing in on the whole through a subsonic outflow over the last tenth (such a run is refused with E-SOLVE-STOPPED); the words give the time and the rule: solve again with a smaller `scheme.courant_number` and compare | `physics.<n>` |
| `W-OUTFLOW-SHOCK-HELD` | run: the engine warns at the end that a shock driven by the outflow's pressure may be held at the exit by the mesh (gas within four cells still supersonic toward it, and the shock the pressure drives into that gas should have moved more than two cells upstream by the end); `accept` acknowledges it, and `run --strict` then exits 0 | `physics.<n>.subsonic_outflow.<b>.pressure` |
| `W-INFLOW-CLIPPED` | run: `clipped_inflow_edge_stages` > 0 | `physics.<n>.subsonic_inflow.<b>` |
| `W-INFLOW-SHOCKED` | run: `shocked_inflow_edge_stages` > 0, a shock reached a `supersonic_inflow` (below). The words give how many of the side's supersonically entering edges fail at the end and the side's mass flow over the judged window against the prescribed state's | `physics.<n>.supersonic_inflow.<b>` |
| `E-DOMAIN` | no inflow is possible: every `subsonic_inflow` total pressure is at most the lowest `subsonic_outflow` pressure, there is no `supersonic_inflow` and the initial state is at rest (single study; refused before meshing). With a supersonic exit (`supersonic_outflow` only) the rule does not apply | `physics.<n>.subsonic_inflow.<b>.total_pressure` |
| `I-STARTUP-MISUSE` | single study: a misuse count that last grew at or before 0.9 × `end_time` | the count's path above |
| `W-NOT-STEADY` | single study: the flow at the boundaries has not settled over the last tenth (below), or the density inside still changes: the largest `density_residual` of the last eighth of the steps, times one transit of the domain's longer side at the last speed, is above 3 % of the last density, area-weighted RMS each ([when is it steady](#when-is-it-steady)). One warning says both | `physics.<n>.end_time` |
| `W-LOW-MACH` | the largest inflow Mach number is below 0.2 (a `supersonic_inflow`'s \|u\|/c; a `subsonic_inflow`'s isentropic M from its total pressure and the lowest `subsonic_outflow` pressure); at run, the engine's own low-Mach warning (more than half of the cells at Mach 1e-8 to 0.2 at the end). The pressure error of the scheme grows as the Mach number falls. Not raised without an inflow. In a transient study with no possible inflow its words name that cause | `physics.<n>` |
| `W-SHORT-END-TIME` | a single study whose `end_time` is shorter than one transit of the domain's longer side at the inflow speed (without an inflow, at the largest initial \|u\| + c) | `physics.<n>.end_time` |
| `W-WEAK-SHOCK-LIMITER` | the default limiter and a weak shock: two initial regions whose pressures differ with a ratio below 1.3 (equal pressures are a contact, not warned), or a `supersonic_inflow` whose normal shock into the initial state next to it (the exact Riemann problem along the inflow's direction) has a pressure ratio below 1.3. A strong inflow, as Mach 2 into gas at rest, is not warned. With `initial_per_region` the inflow is checked on the mesh | `physics.<n>.scheme.limiter` |

Also: `E-UNIT-DIMENSION`, `E-DOMAIN` (γ ≤ 1, a Courant number outside (0, 1], a non-positive density or
pressure), `E-KEY-UNKNOWN`, `E-VALUE` (another engine refusal, in the engine's words, at the path of the boundary it
names: a periodic pair whose edges do not match under its translation is refused at
`physics.<n>.periodic[i].translation`) and `E-SOLVE-STOPPED` (a density or pressure at or below zero, with the time,
step, stage and cell centroid; `max_steps` reached; or a flow that has broken up; no partial result). A refusal after meshing reads
`<path>: <message> (<code>)`, as `simcase run` prints it. The warnings a run raises that validate did not are printed
after the run, and `simcase run --strict` exits 3 for any unacknowledged one, with the results written.

**A shock that reaches a supersonic inflow.** A `supersonic_inflow` fixes every quantity, which is right only while the
gas next to it enters supersonically. When a duct cannot swallow its inflow (a throat below what the inflow can pass)
or a back pressure drives a shock upstream, the shock reaches the inflow; the edge's Riemann problem then puts the
shock outside the domain, the gas next to the inflow turns subsonic and the flow settles at a smaller mass flow, which
is not the flow of the given inflow. The engine counts every edge-stage where the prescribed state enters at a normal
Mach number of at least 1 and the state inside does not, and the run warns `W-INFLOW-SHOCKED`, with the rules above
(start-up only: `I-STARTUP-MISUSE`). Example: a 1 m × 0.3 m duct at Mach 1.6 whose top wall narrows to an 80 % throat
settles with its inlet cells at Mach 0.55 and 0.916 of the inflow's mass flow, and warns. Start the domain far enough
upstream that the shock can stand inside it. As a rule of thumb a duct swallows a normal shock (starts) when its
throat is above the Kantrowitz limit (0.893 of the inlet at Mach 1.6), and passes a started flow above the isentropic
limit A*/A (0.80 at Mach 1.6). **Not covered:** a `supersonic_inflow` that the stream crosses at a normal Mach number
below 1 (a side inclined to the stream, or a far-field top that a shock reaches) also has its whole state fixed, and
nothing is counted there. **Untested:** a duct that only converges to its exit (the throat at the outlet): the
registered case, a 70 % taper at Mach 1.6, stopped before its end with a zero density next to the exit
(`E-SOLVE-STOPPED`), so the warning was not observed on such a duct.

**A flow that has broken up is refused.** A subsonic channel with a tall bump near its outlet came back with a Mach number of 115 and a pressure of
3.5e8 Pa. The wake had reached the `subsonic_outflow`, gas entered there, and that boundary fixes its pressure alone. Such a run now stops with `E-SOLVE-STOPPED` at that
boundary and says what broke, when and where. The remedy is a longer channel behind the body, or an outflow pressure at which the gas leaves everywhere. The rule
(entropy and total enthalpy against what the initial state and the inflows give, not the pressure) is on the [engine page](../galerkin/compressible_flow.md#formulation). Such runs used to return a result.

Of 1,304 random right flows (shock tubes, blasts, wedges, steps, corners, pistons, streams into gas of another density) the rule refused
none. Of 120 subsonic channels with tall bumps near the outlet it refused 66 and 52 came back. None of those should have held a cell above
twice the given total enthalpy, but two did (registered, not met), in 0.1 and 0.3 % of the mass; in an earlier sample of 54 it was three,
and the highest pressure of one was 4.4 times the supply. They had broken up earlier and calmed down, and only a few hot cells were left,
too little gas for the rule. All five carry `W-OUTFLOW-BACKFLOW` and `W-NOT-STEADY`: with both warnings, do not use the result.

**The back pressure of a supersonic exit.** A `subsonic_outflow` that supersonic gas leaves applies its pressure only
above the normal-shock pressure of the state inside, `p (1 + 2 γ/(γ + 1) (M_n² − 1))`; at or below it the pressure is
ignored (`W-OUTFLOW-PRESSURE-IGNORED`, from the document and from the engine's count). Above it the engine drives a
normal shock upstream at its own speed: a Mach 2 tube (100 kPa, 300 K, 1 m × 0.25 m, h = 50 mm) at 6 bar, 1.33
times the normal-shock pressure of 4.5 bar, has its shock at x = 0.791 m after 2 ms (exact 0.792 m) and no warning.
**With the carbuncle remedy on, up to about 1.03 times the normal-shock pressure the remedy's HLLE holds the shock at
the exit and the engine counts nothing** (the engine page's Limitations); validate warns of that band from the
initial state, and the advice is a pressure above 1.03 times the normal-shock pressure, or
`scheme.carbuncle_remedy` false.

## Cost

After meshing and before the first step the kind predicts the steps: per output interval, the interval over
dt0 = C · min r_in / (|u| + c), with r_in the inscribed radius of each triangle and |u| + c the initial state's, and
the boundary states' (a supersonic inflow's |u| + c, a subsonic inflow's estimated speed plus its sound speed) on the
smallest cell. The prediction is `I-EXPLICIT-COST` (at `study.time`, or at `physics.<n>.end_time` in a single study)
with the work in cell-steps and a time at 4.8e-6 s per cell-step (the engine page's R1). `W-EXPLICIT-COST` above
2e5 predicted steps or 2e8 cell-steps; `E-EXPLICIT-COST` above `maximum_cell_steps`, naming the value that would let
the run start. The summary gives the measured over predicted step ratio and the measured seconds per cell-step.

## Steady state

A single study marches to `end_time` and keeps the last state. Whether that state is steady is measured from the
engine's per-step mass flow, momentum flux and pressure integral at each boundary, over the windows
W1 = (T − 2w, T − w] and W2 = (T − w, T], with w = max(T/10, 2 t_a) (at least one acoustic round trip; T =
`end_time`). If the two windows cover more than half of the run, it is not judged. **Each boundary is measured
against its own scale:** its force against its own pressure integral ∫p ds over W2, its mass flow against its own
mean mass flow (with a floor of 1e-6 ρ0 c0 times the open boundaries' length, below which flows are rounding); the
imbalance is against the largest open mass flow. A short wall or a small body is therefore judged on its own forces,
not on the longest wall's. The range is per force component, so a lift oscillation counts.

| Measure | Definition | Limit |
|---|---|---|
| `mass_flow_drift` | the largest change of an open boundary's mean mass flow from W1 to W2, over its own (floored) mean | 1e-2 |
| `mass_imbalance` | the net mass flow out in W2 over the largest open mean (the rate at which the domain still stores mass) | 1e-2 |
| `mass_flow_amplitude` | the largest range (max − min) of an open boundary's mass flow inside W2, over its own (floored) mean | 2e-2 |
| `force_drift` | the largest change of a boundary's mean force, over its own pressure integral | 1e-2 |
| `force_amplitude` | the largest range of a force component of a boundary inside W2, over its own pressure integral | 2e-2 |

**A run shorter than 10 acoustic transits is not judged.** With t_a = L / (|u| + a)_max (L the domain's longer
side; the largest |u| + a of the initial and inflow states), a single study needs `end_time` ≥ 10 t_a (five acoustic
round trips) before the measures decide; a shorter one is `W-NOT-STEADY` "not judged … march to at least …", with
the measures reported and `steady_state.settled` null. `steady_state.signal_speed_ratio` compares the run's largest
|u| + c with the assumed one; above 2 the words say that t_a was too long by that factor. The rule was added after
a closed shock tube ended at 0.28 t_a, before its waves had reached the end walls, gave no warning.

**Limits.** A closed domain sloshes without damping, and so does a duct closed at one end: **an outlet with a given
pressure sends sound waves back** (a reflection of −1), so a pressure wave in a tube with a wall at one end and a
`subsonic_outflow` at the other never dies away, however long the run, and `W-NOT-STEADY` is then right. Only an
inflow or outflow that lets waves leave (as both ends of a through-flow channel largely do) damps the start-up.

Any measure above its limit is `W-NOT-STEADY`: march longer, or the flow is unsteady (a slow resonance whose window
means agree is caught by the ranges). The mass measures count only the boundaries gas can cross, and are null in a
closed domain; with fewer than two steps in either window the measures are null and the warning says so.
`summary.steady_state` gives the five values, the windows (`windows`, each `from` and `to`, and `window_length`), `inflow_shocked` (a `W-INFLOW-SHOCKED` in the judged
tenth) and a line "the mass flow and the force on the boundaries have settled to 1e-2 over the judged windows; the
flow inside is not judged" or "not settled (…)"; with a shocked inflow the line adds "but a supersonic inflow is
shocked (W-INFLOW-SHOCKED): this is not the flow of the given inflow". These are measures of settling, not of
accuracy: a settled run on a coarse mesh still has the mesh's error.

**What these measures do not judge: the flow inside.** They see the boundaries only. `W-NOT-STEADY` also looks at how fast
the density still changes over the whole domain ([when is it steady](#when-is-it-steady)), which a small region hardly moves. A slow recirculation that the
boundaries hardly feel (a cavity beside a duct, a wake, a dead corner) can still be spinning up when they have
settled: in a review, the gas in a 0.2 m × 0.4 m cavity beside a 1 m duct at Mach 0.4 moved at 35.5 m/s on average at
30 transits, when the boundaries were settled, and at 48.4 m/s at 60. Where such a region matters, march longer and
compare.

**Two checks of the state at the end (single studies).**
- **`W-STAGNATION-LOW`:** the stagnation point of a wall that the supersonic stream meets blunt (head on, or a nose
  blunter than the attached-shock limit) is more than 3 % off Rayleigh's pitot pressure of the inflow (5 % at the
  corner with the axis or a symmetry wall, 8 % at a tilted nose), above or below, or it could not be checked on this
  mesh. In
  front of a blunt face the solve can settle in a wrong state that never changes, so `W-NOT-STEADY` cannot see it: a
  bubble that reads low, or a jet along the axis that reads high. The words name the cell and say not to use the
  pressure. They do not promise that a finer mesh helps.
- **`W-INFLOW-SHOCKED` at the end:** the pressure next to a `supersonic_inflow` differs from the prescribed one by a
  ratio above 1.2, such as a side along the stream that a body's shock has reached. The words name the most upstream
  point; the values downstream of it are not those of the given inflow.
- **What was judged:** both checks, and what they miss, on the
  [engine page](../galerkin/compressible_flow.md#axisymmetric-flow).
  - Up to about 4 % may go unsaid.
  - Faces shadowed by another body, and flows that passed an oblique shock first, are not judged.
  - Refining does not always remove the wrong state.

## Results

`flow.compressible2d-result-v1`, field layout `compressible2d-p0-v1` (planar) or `compressible-axisymmetric-p0-v1`
(axisymmetric; `coordinate_system` in the summary says which).

**Axisymmetric totals.** With an axisymmetric component every boundary total is **over the full revolution**:
`boundary_mass_flow` (kg/s), `boundary_force` (N; its r component is zero, because the radial momentum flux cancels
over a turn) and `boundary_impulse` (N s) take the place of the `_per_depth` keys below; the mean pressure and Mach
number of a boundary are weighted by the area of revolution 2π r ds; the field components are [r, z].

**Per boundary** (summary), over the judged window (`boundary_window`: the last tenth of a single study, the last
output interval of a transient one):
- `boundary_mass_flow_per_depth` (kg/(s m), out of the domain positive): the mean over the window and the last step;
- `boundary_force_per_depth` (N/m): the mean momentum flux out (on a slip wall the pressure force on it);
- `boundary_mean_pressure` (Pa) and `boundary_mean_mach_number`, for the boundaries gas can cross, at the last kept
  instant: the edge-length-weighted mean of the boundary cells' values (the cell next to each edge, not the face
  state).

- `fields.npz`: `node_coordinates`, `triangles`, `triangle_regions`, `centroid` (T, 2), `time` (K,), and per triangle
  at every kept instant `mass_density`, `pressure`, `temperature`, `mach_number` (K, T) and `velocity` (K, T, 2);
  `density_residual` (steps,), the area-weighted RMS of d ρ/dt at the start of each step. The arrays carry their
  registry names: the engine's `density` and `cell_centroids` are saved as `mass_density` and `centroid`.
- Summary: `step_count`, `predicted_step_count`, `step_ratio`, `max_steps`, `seconds_per_cell_step`,
  `first_order_cell_stages`, `first_order_cells`, the four misuse counts and `misuse_edge_stages_by_tag`,
  `misuse_in_last_interval`, `misuse_judged_part`, `misuse_last_time`, `steady_state`, the per-boundary keys above,
  `boundary_impulse_per_depth` per tag (N s/m, the integral over the whole run), `minimum_mass_density`,
  `minimum_pressure`, `maximum_mach_number` and `density_residual_drop` (last over first; reported, not judged).
- `boundary_impulse_per_depth` of a tag is `[x, y]`, the time integral over the run of the momentum flux through its
  edges along their **outward** normal: the momentum the gas carried out of the domain there. It is positive along a
  direction in which momentum leaves (at a supersonic exit on the right, x > 0) and negative where it enters (at an
  inflow on the left, x < 0); on a slip wall it is the impulse of the pressure force the gas exerts on the wall (on
  the bottom wall, y < 0), the wall's force on the gas being its negative.
- Ports: the pressure and temperature per triangle (outputs only).

### When is it steady

A single study returns the state at `end_time` as it is. A subsonic channel fed from a total pressure rings and speeds up slowly: with an `end_time`
of about two transits its mass flux was 8 to 13 % off without a word, 1 to 4 % with twice that time and below 0.2 % with four times. Besides the measures at the boundaries above, the run looks at how
fast the density still changes inside at the end, and `W-NOT-STEADY` says so. That second look alone was judged: in 144 random
subsonic and supersonic runs compared with runs at least 2.5 times longer, it named 50 of the 52 that were more than 5 % off (the other two were 6 % off) and spoke up for 3 of the 77 within 1 %.
Where the flow does settle, a longer `end_time` ends the warning. In ten of the 62 it named the flow had not settled in the longer run either: such a flow has no steady answer to read.

- The message says how far the wall that moved most did so in the last transit: its mean pressure and the gas's force on it, before and now, and the larger
  change as a share of the pressure (for the force, of the pressure times the wall's length). A 35.5° wedge in place of the shipped
  10° one stops with the pressure on the floor up from 2.3e5 to 3.6e5 Pa and still rising.
- It says whether to look, not how far off the state is. In 120 further runs it named all 33 whose fields, wall pressure or wall force were more than 5 % off, and 1 of the 66 within 1 %. The error
  left on the walls was mostly 0.4 to 4 times the change it gave, and far more in one flow that broke up later. Compare with a longer `end_time`.
- A gas at rest (RMS Mach number up to 1e-6) is not judged. A flow on its way to rest, such as a tank that empties, crosses the domain ever more slowly and can warn at any `end_time`.
- A flow that sheds vortices or oscillates never becomes steady and can warn at any `end_time`. A shock tube or another flow that is meant to be
  seen at one instant warns too: use a transient study, which is not judged, or `"accept": {"W-NOT-STEADY": "<reason>"}`.
- **Behind the corner of an expansion the Mach number in the cells next to the wall stays too low on any mesh** (a numerical entropy layer that starts at the corner). On 60
  random corners of 4 to 25 degrees with 12 to 30 cells along the domain it was up to 15 % low, and half the cell size left 12.8 of 14.7 % and 11.8 of 11.5 %. The wall
  pressure is up to 9 % off and does converge (8.8 to 2.7 %, 7.2 to 1.3 %). Read the pressure there, or the Mach number a few cells away from the wall.

## Validation

Registered before the code (gates fixed then, with one amendment before any code). Tests:
`tests/simcase/test_compressible_flow2d.py`; the default selection (75 tests) took 42 s at one thread beside one
other one-thread run (2026-12-23); the wedge tests, three injections and, moved there *post hoc* to keep the default
selection under 60 s, the held-shock and back-pressure review runs, K10's two runs, K12a and the --strict run are
slow tests. Units, refusals and the comparisons with direct engine calls stay in the default selection. Linux, Python 3.12.

| Id | Case | Gate | Measured |
|---|---|---|---|
| K1 | A channel and a periodic box in SI and in kPa, degC, kJ/(kg K), mm and ms; a total pressure in K; `density` | the same SI engine inputs and results to 1e-12 relative; `E-UNIT-DIMENSION` at the path; the alias refused | met |
| K2 | The document against a direct engine call, written by hand from the tables above, on the kind's mesh: (a) the wedge, (b) Sod in two regions, (c) a Mach 0.5 channel with subsonic in- and outflow and slip walls, (d) a periodic pair | bit-identical ρ, u, v, p, counts, impulse and step count | met |
| K3 | Sod in SI (1 / 0.125 kg/m^3, 100 / 10 kPa, at rest) on a 1 m × 0.05 m strip, h = 10 mm, 0.632 ms, against the exact Riemann solution | L1 rel(ρ) ≤ 2.0e-2 | 6.5e-3: met |
| K4 | The wedge example on its document mesh (4,713 triangles), the engine page's measures | p2/p1 plateau within 0.3 % of 1.7066; shock angle within 1.0° of 39.31°; the four counts 0; no warning | −2.5e-4; 39.82°; 0; none: met |
| K5 | Load-time refusals, no mesh and no engine call: the three `E-` codes above; a missing, doubled or unknown boundary; an unknown key; two gases; a library gas; axisymmetric (until the axisymmetric component; now a `3d` component); γ = 1; Courant 0 and 1.5; the viscous keys | refused by code and path | met |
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

**The review of step 1** (before release; each test fails on the code before its fix): K5 gains the refusals of a
`supersonic_inflow` leaving its side or a tag (`E-INFLOW-DIRECTION`), of pressures at or below 0 Pa at their paths,
of a side retagged whole that also has a condition, and `total_pressure` in bar; `test_review_*` check that the weak-shock
warning needs a weak shock (Mach 2 into gas at rest: none; into gas at Mach 1.9: warned; a contact of equal pressures:
none), the band of back pressure the carbuncle remedy holds (warned at 1.00 and 1.02 times the normal-shock pressure,
not at 1.05 or without the remedy), the Mach 2 tube at 6 bar (shock at 0.791 m against 0.792 m after 2 ms, within one
cell of 50 mm; no warning), a wrong periodic translation refused at its path with its code on the command line, and
`--strict` exiting 3 for `W-INFLOW-CLIPPED`, which only the run raises. A6 checks that the engine runs once.

**Decisions where the registration left the choice open** (no gate changed):

- Saved arrays use registry names (`mass_density`, `centroid`); `density` is a refused alias in the registry.
- A dimensionless value is a bare JSON number in documents (`"heat_capacity_ratio": 1.4`, `"courant_number": 0.5`).
- `W-INFLOW-SUBSONIC-EDGES` warns where the state enters at a normal speed between 1e-3 c and c; a supersonic state
  along a far-field side (the wedge's top) is not warned, as on the engine page.
- `W-SHORT-END-TIME` is a single-study warning (a transient study ends where its author chose), and the length is the
  domain's longer side.
- The list maps' paths are `physics.<n>.supersonic_outflow[i]` and `physics.<n>.slip_wall[i]`.
- `misuse_in_last_interval`: the engine's per-tag counts at the last two kept instants
  (`misuse_edge_stages_by_tag_at_times`), summed over the tags; a single study is one interval. There is no second
  run (the registration's second run to the previous study time was replaced before release).
- The cost diagnostics are at `physics.<n>.end_time` in a single study, which has no `study.time`.
- Ports: the pressure and temperature per triangle (the provider table needs at least one port).

## Limits

- Inviscid, one calorically perfect ideal gas, planar 2D or axisymmetric without swirl, one component; constant
  initial and boundary values.
- Explicit time stepping with a global step: steady states by time marching only.
- The engine's limits hold: the subsonic conditions reflect sound, `SupersonicOutflow` is not exact where gas enters,
  the default limiter leaves oscillations at weak shocks, there is no low-Mach correction, and with the carbuncle
  remedy on a back pressure up to about 1.03 times the normal-shock pressure of a supersonic exit is held at the exit
  ([engine limits](../galerkin/compressible_flow.md#limitations)).
- Headless (Python and the command line; Studio does not run it).
