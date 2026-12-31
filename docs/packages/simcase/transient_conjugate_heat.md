# Transient conjugate heat transfer in a laminar flow (`thermal.transient_conjugate2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/transient_conjugate_heat.md)

[Documentation home](../../README.md)

`thermal.transient_conjugate2d` solves heat through solids and a fluid in time. The document is that of
[`thermal.conjugate2d`](conjugate_heat.md) with a transient study. Its `flow` block is solved once, steady, on the
fluid regions, exactly as the steady kind solves it. That velocity then carries heat through the fluid while every
region conducts and stores heat. The heat solve is
[`galerkin.transient_conjugate_heat`](../galerkin/transient_conjugate_heat.md) on one mesh of every region, at the
study times.

The limits are the engine's and the steady kind's: constant properties, laminar flow that does not change in time,
no buoyancy, boundary data constant in time, planar 2D. A document that asks for more is refused by name.

The example [`examples/simcase/transient_conjugate_channel.json`](../../../examples/simcase/transient_conjugate_channel.json):
water 2 mm high between two 1 mm aluminium walls, 20 mm long. Water at 310 K enters on the left at 5 mm/s, 2e4 W/m²
enters the lower wall, and everything starts at 310 K. Outputs at 0, 5, 20 and 60 s; 0.25 mm elements, P2, about
16 s.

```json
{
  "openphysics": "0.3",
  "name": "Water channel between two aluminium walls, heated from below",
  "geometry": {"version": 1, "components": {"channel": {
    "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
    "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4}, "background": {"material": "water"},
    "features": [{"name": "lower", "type": "rect", "x": 0, "y": 0, "w": 20, "h": 1, "material": "aluminium"},
                 {"name": "upper", "type": "rect", "x": 0, "y": 3, "w": 20, "h": 1, "material": "aluminium"}]}}},
  "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                          "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"},
                "aluminium": {"thermal_conductivity": "237 W/(m K)", "volumetric_heat_capacity": "2.42e6 J/(m^3 K)"}},
  "physics": {"cooling": {"type": "thermal.transient_conjugate2d",
    "flow": {"prescribed_velocity": {"left": ["5 mm/s", "0 m/s"]}, "traction": {"right": ["0 Pa", "0 Pa"]}},
    "prescribed_temperature": {"left": "310 K"}, "inward_heat_flux": {"bottom": "2e4 W/m^2"},
    "initial_temperature": "310 K"}},
  "mesh": {"element_size": "0.25 mm"},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 5, 20, 60]}},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/transient_conjugate_channel.json"))
s = result.summary()
s["temperature_by_region"][-1]["lower"]["maximum"]    # at the last study time, {"value": ..., "unit": "K"}
s["energy"]["intervals_per_depth"]                    # heat stored, brought and carried away per interval
```

## Keys

The keys of [`thermal.conjugate2d`](conjugate_heat.md#keys), with these differences:

| Key | Meaning |
| --- | --- |
| `study` | `{"type": "transient", "time": [...]}`: the output times, at least two, increasing. `{"type": "single"}` is refused: that is `thermal.conjugate2d`. |
| `initial_temperature` | Required. One temperature, the affine object of `thermal.transient2d` (`type`, `reference_temperature`, `temperature_gradient`), or one temperature per region (a node shared by regions takes the mean of their values). |
| `time_stepping` | `"adaptive"` (the default: error-controlled TR-BDF2 steps that land on every study time, each at most 1/8 of its output interval) or `"fixed"` (one TR-BDF2 step per study interval). |
| `relative_tolerance`, `temperature_tolerance` | The engine's error tolerances of an adaptive step; absent, the engine's defaults. |
| `materials.<m>.volumetric_heat_capacity` | Required of every material, solids too: every region stores heat here. |

The boundary data are one value each, constant in time; a table in time is refused. Refused by name as well: a flow
given as a result (`transient_flow`, `flow_result`), `breakpoint_times` and `time_step_limit` (the steps are the
engine's), `restart`, and the steady kind's refusals (radiation, natural convection, buoyancy, turbulence).

No key order of the document decides anything. A point that two velocity names share takes the smaller velocity, as
in the steady kind, so a wall keeps its points at rest, and an inlet beside a wall keeps the flow it asks for through the midpoint correction of the
flow kinds (the edge at the corner carries 5/4 of its velocity along the normal). Two inlets with different non-zero
velocities that meet at a point are refused, naming both, and so are two prescribed temperatures with different
values; the way out is one name, the same value, or one of them ending a cell before the other. The heat maps are read
in name order.

A fluid region is required; solids are not. An initial temperature that differs from a prescribed one at the first
study time is taken: the prescribed value holds from the start, the free nodes keep the initial field, and
`I-INITIAL-JUMP` at `physics.<name>.initial_temperature` names the largest difference, since the first steps then
carry the run's largest error.

## Results

`run` returns a `TransientConjugateRunResult`: `flow` is the steady flow result on the fluid sub-mesh, `heat` the
engine's `TransientConjugateHeatResult`. Its summary gives, besides the steady kind's flow values:

- `study`: the times, the stepping, and the accepted, rejected and probe-cut steps;
- `temperature_by_region`: one entry per study time, the minimum, maximum and area-weighted mean of each region;
- `temperature_extremes_by_region`: each region's largest and smallest temperature over every accepted step (and the
  outputs), with their times: a peak between two outputs is here even when no output shows it. A dof on an
  interface counts to both regions, so a solid beside a hot one shows the interface's temperature;
- `energy`: the run totals (heat stored, generated, injected by the prescribed temperatures, leaving by flux, by
  convection, `advective_heat` = ∫ρc u·∇T, the operator's own term, and `exterior_enthalpy_outflow_heat`, the net
  enthalpy that leaves through the exterior with the flow), the solve's closure on the first six, the same totals
  per output interval, and `relative_energy_balance` (below);
- `temperature_excursion` and `maximum_cell_peclet_number`;
- `warnings`: the codes of every warning the run recorded, the engine's included, once each in the order recorded,
  and `acknowledged_warnings` those that `accept` acknowledges (their reasons are in `diagnostics`);
- `duct_flow` when the fluid is one straight channel of one fluid with a mass density (as `flow.navier_stokes2d`
  finds it, its walls the interface and the borders at rest): shape, hydraulic diameter, the solved mean speed, the
  Reynolds number ρ v D_h / μ and the laminar limit; otherwise `null`.

`fields.npz` holds the temperature at every study time (`time`, `temperature` of shape (times, dofs)), the velocity
and pressure of the flow, and the cell Peclet number.

## Warnings

The steady kind's `W-CELL-PECLET-UNSTABILIZED`, `W-CELL-PECLET-P1-SUPG`, `W-BACKFLOW-TEMPERATURE`,
`W-PRESCRIBED-FLOW`, `W-PRESSURE-UNCERTAIN` and `W-PRESSURE-DROP-MESH` apply as there (the flow is the steady kind's,
solved once), and `W-CONVECTION-CORNER` is judged on the last output's temperature. Before 2026-12-31 the last three
were not given here, and the pressure drop of a channel 20, 6 or 3 mm long that the steady kind warns of was silent.

An inlet named on the fluid alone leaves its points on a solid free, as in the steady kind: a temperature held there
would take the solid's heat out through a line. Before 2026-12-24 it did here, and the plate of the steady kind's page
(1 mm of copper under 2 mm of water at 20 mm/s, 2e4 W/m² from below) rose by 2.8 K instead of 14.9 K on a 0.5 mm mesh.
The steady kind's `W-INLET-TEMPERATURE` and `W-INLET-CONDUCTION` are judged at every output time after the first, with
that time's temperature and the reactions of the step that ends there, against one scale for the run: the largest of
the steps' source, storage and enthalpy outflow and of the walls' heat by boundary name at the output times. The
message names the time of the largest share. A start that brings hot water into cold water conducts at the inlet in
its first steps; against the run's scale that stays below the limits (0.4 % at 0.05 s in the test's channel).
A start away from the inlet's temperature fills the run's scale with its heating or cooling (5.5e4 W/m from 330 K
against 400 W/m from 310 K for a liquid metal at 20 mm/s), which hid an inlet that was off once the run had settled.
So each output is also judged against the scale of the step that ends there (the same largest rate, of that step and
that time) where that step has settled: its storage is at most `SETTLED_SHARE` (5 %) of that scale. While the run heats
up or cools down, or relaxes to the inlet's temperature as every rate goes to 0, a step's heat is mostly storage and
is not judged so. The message says which scale its share is of. On three documents from five starts (310, 311, 312,
330 and 293.15 K) and four more from three, 13 % to 53 % off at the end, every run warns; eleven runs within 1 % of
their end (fast inflows, runs that relax to the inlet, hot and cold starts of a plate) warn as before.
A run that ends before it settles is not judged so at all: the same three documents from 330 and 293.15 K, ended where
the last step is about 10 %, 30 % and 60 % storage, are 54 % to 2441 % off at the end (of the rise over the inlet),
and 17 of the 18 are silent; a larger `SETTLED_SHARE` does not close them (at 0.6, four of the about-60 % runs stay
silent). Where fluid enters through a prescribed temperature, the step that ends at the last output is more than
`SETTLED_SHARE` storage and that inlet was given no inlet warning, `I-INLET-UNSETTLED` at
`physics.<name>.prescribed_temperature.<tag>` says so for that inlet, with that share: an inlet that is off may be silent there, and a
later end time, or the same channel behind an unheated duct, judges it. All 18 runs carry it, as do five more ends
of the same documents (metal from 311 K at 3 s and from 330 and 293.15 K at 7 s, water from 330 K at 600 s and from
293.15 K at 800 s; 14 % to 310 % off at the end). It also comes where the inlet is right and the run has not settled,
as in four of the eleven runs above (fast inflows from 330 and 293.15 K).
A run without a source that relaxes to the inlet's temperature ends at rest, where every heat rate is round-off:
about 1e-10 W/m against the run's 1e2 to 1e5 W/m. Its last step can count as settled, and an inlet's round-off share
of that step's round-off scale gave `W-INLET-CONDUCTION` (5 of 15 such runs of the shipped channel without its floor
flux, walls of 1, 15 and 237 W/(m K), from 311, 312, 330, 293.15 and 300 K to 1000 s; 1.4 % to 12 %). So a step whose
scale is at most `BALANCE_FLOOR` (1e-6, the energy balance's floor) of the run's is not judged against it, and a run
whose last step is so is not told `I-INLET-UNSETTLED`: none of the 15 is. With a floor flux of 2 W/m² (5e-3 K
across the channel at the end) the last step is 2e-5 of the run's scale from 330 K and the inlet warns at 5.1 %, as
from 310 K.
As in the steady kind, the heat that an inlet's temperature conducts has two parts, each against its own limit: into
the solid it also holds (1 % of the run's scale) and through the entering fluid (5 %). At a point on the solid alone
the solid part is the reaction of the step; at a point shared with the fluid, the solids' own residual plus the solid
elements' stored heat over the step that ends at the output, their mass times the step's temperature change over its
size (the engine's `step_start_temperature_at_output` and `step_size_at_output`), so the parts do not depend on how
far apart the outputs are (sparse and dense outputs agree to 7e-5 of the scale at 50 s). Before 2026-12-31
only the solid part was judged where the boundary also held a solid: an inlet heated through the fluid, 7.6 % to 30 %
too cold in the highest temperature (11 % to 42 % in the regions' means) against the same channel behind an unheated
duct, was silent. On the shipped example and 18 copper plates under water the inlet warnings are the steady kind's.
With a heated wall the solid part warns at 1 %
also where the temperature rise is within 0.1 % of that behind an unheated duct: the steady kind's rule, which tells
that the inlet's temperature holds the end of the wall.

With `time_stepping` `"fixed"` (TR-BDF2) the steps are one per output interval and nothing controls their error.
When the steps' embedded error estimates add up to more than 2.5 % of the run's temperature range at the outputs,
`W-TIME-STEP` says that some outputs, most likely the first ones after a change, may be off by up to about that sum,
and advises `"adaptive"` (the default), which lands on every output time; `fixed_step_error_share` in the
summary is that sum over the range. The sum is an indicator, not a bound: it can warn where every output is within
2.5 %, and the end of a run can be right while its first outputs are not. Adaptive runs are not judged (their steps
are the error control), nor backward Euler (it has no embedded estimate), nor a run whose range is zero.

The kind solves laminar flow only. Above a Reynolds number of 2300 it returns the result with `W-LAMINAR-LIMIT`
(either flow model). 2300 is the pipe's number; flow between plates usually turns turbulent at a higher one, so the
warning errs on the early side for a channel. A fluid that is not one straight channel (a block, a step) gets no
Reynolds number and no warning, also where its flow is not laminar.

`W-ENERGY-BALANCE` is the steady kind's: |source + conductive in − enthalpy out − stored| over the largest of those,
above 1e-2. The enthalpy is the net `∫ρc T u·n` that leaves through the exterior; `∫ρc u·∇T` differs from it by the
velocity divergence of the discrete flow, which is what the balance measures, and the solve's own closure cannot see
it. The balance is judged over the whole run (against the largest sum of a term's step amounts) and at every step
whose largest term is above 1e-6 of the run's largest rate and 1e-10 of the step's gross scale (the gross enthalpy
through the exterior or the stored heat at absolute temperature, whichever is larger): the net terms are
differences of absolute enthalpies, rounded at about 1e-15 of them. With no step judged (water at rest at one
temperature) the balance is `null` and nothing warns. `relative_energy_balance` gives `run`, `largest_step` with
the end time of its step, `last_step`, and the counts of judged and all steps. Before 2026-12-24 the kind took
`∫ρc u·∇T` for the heat leaving with the flow and reported a closure of 5e-12 where the steady kind warned. The engine's warnings have codes of their own at `physics.<name>`:
`W-HEAT-CAPACITY-RANGE` (a volumetric heat capacity outside 1e2 to 1e7 J/(m³ K)), `W-TEMPERATURE-EXCURSION` (a
temperature at an output time outside the range the data allow, likely an oscillation; with a heat source that range is widened by all the heat the source could give, on both sides, so an undershoot that has nothing to do with the source can go unwarned: a hot inlet's 1.4 K undershoot below 300 K, warned without the source, was silent with a heated block in a review case), `W-LOAD-RESOLUTION` and
`W-ADVECTED-REGIONS`. A document's loads are constant in time and its flow is zero in the solids, so the last two come
only from direct engine calls. A warning of a class no table knows arrives as `W-ENGINE` with its class name. `run
--strict` fails on each; `physics.<name>.accept` acknowledges each.

## Validation

Registered before the kind was written (2026-12-24); each test failed before its code. K1 to K7 were judged against
that text; amendment 1 (after the review) added K1b, K9, the tolerances of K2, the refusals of K4, the `W-ENGINE`
case of K5 and the largest total of K6, registered after K1 to K7 had been run and before its own cases were.

| Criterion | Gate | Measured |
| --- | --- | --- |
| K1 the run is the engine: temperatures at every output, the K1 channel, P1 and P2, against `solve_transient_conjugate_heat` called with arguments written in the test | bit for bit | bit for bit |
| K1b a document in mm, °C, minutes and W/cm³, flow driven by a traction, against the engine called with SI numbers written in the test (flow solved by the test too) | bit for bit; mean velocity above 1 mm/s | bit for bit |
| K2 a long run (t_end = 20 L²/α_min = 557.3 s, L = 2 mm the water gap, α_min water's) ends at `thermal.conjugate2d` on the same document, P2, at relative tolerances 1e-4 and 1e-6 | max \|ΔT\| ≤ 1e-3 of the steady rise | 4.10e-11 and 4.02e-11 of 11.0 K |
| K3 a fluid border no flow key names is a wall | \|u\| ≤ 1e-12 max \|u\| on it; inlet = outlet to 1e-9; `I-DEFAULT-BOUNDARY` | met |
| K4 every order of an inlet and two walls, with two orders of the heat maps | inlet flow = requested to 1e-9 (with the midpoint correction); temperatures bit for bit | met; with the steady kind's written order the temperatures differ by up to 2e-5 K |
| K4 two inlets at different velocities, two temperatures at different values, meeting at a point | refused, naming both, in every key order | met |
| K5 each engine warning has its code, `accept` acknowledges it | a document per code where one exists | `W-HEAT-CAPACITY-RANGE`, `W-TEMPERATURE-EXCURSION` from documents; the other two by their table entries |
| K6 the run totals close and add up by interval | closure ≤ 1e-9 of the largest total | 4.7e-11 (the test's 0.5 mm mesh); 5.7e-11 of 2.2e5 J/m on the K2 run, whose stored heat is 651 J/m |
| K7 refused keys, a steady study, a missing initial temperature or heat capacity (naming the material) | refused by name | met |
| TC1 the plate of the steady kind's inlet tests, 0.5 mm, P2, run until the last step stores ≤ 1e-6 of the run's largest rate (registered after the review, with its amendment) | largest rise = `thermal.conjugate2d`'s to 1e-3 of it; the engine holds the steady kind's held temperatures; the inlet's points on the solid take < 1 % of the 200 W/m | 14.880934 K both (3.6e-11); dof for dof; 0 W/m; 2.80 K before the repair |
| TC1 the steady kind's inlet documents (`left` held, two plates, U bend, 2 mm/s at 0.125 mm), settled | the same `W-INLET-*` and `W-BACKFLOW-TEMPERATURE` codes at the same paths | met; the 2 mm/s inlet conducts 0.1003 of the scale in both kinds |
| TC1 hot start: 320 K water into the block channel at 300 K, block heated or not, outputs 0.05 to 30 s | no `W-INLET-*` | met; largest share 0.0037 at 0.05 s of 1.5e3 W/m |
| TC2 the review's channel (9 mm of water over copper and plastic, 1e5 W/m² into the floor, Navier–Stokes, P2) at 0.3 m/s on 0.5 mm and 0.05 m/s on 0.75 mm, settled (registered after the review, with two amendments) | the last step's balance = the steady kind's `relative_energy_balance` to 2 % of it; both warn | 0.097795 and 0.058871, the steady kind's to 4e-11; both warn (0.0505 on the base before the inlet repair) |
| TC2 K2's document | no `W-ENERGY-BALANCE` in either kind | met |
| TC2 a plug flow (both walls moving with the water, div u = 0), insulated, 320 K into 300 K, outputs while the front leaves, P2, 0.5 mm | every step: \|defect\| ≤ 1e-9 of its largest term + 1e-13 of its gross scale; the run ≤ 1e-9 | met; run 5.3e-13 |
| TC2 the same, as first registered | every judged step ≤ 1e-9 of its largest term | **registered, not met**: 7.4e-8 at 2.81 s and 6.2e-9 at 2.69 s, where the net terms are 1.2e-3 and 1.2e-2 W/m against 1.3e4 W/m of gross enthalpy (the gap 7e-11 W/m is rounding) |
| TC2 the review's channel with 1 W/m² (net terms about 1e-8 of the gross) | still warns | met |
| TC2 water at rest at one temperature | nothing judged, `null`, no warning | met |
| TC8 K9's slab in one fixed step to 10 s (own); the review's plate in fixed steps of 100 s (post hoc); the K1 channel in fixed steps (own) | the fixed runs warn `W-TIME-STEP`; the same documents with adaptive steps do not, and the slab is within 2.5 % of the 20 K step of the series at 10 s | met: the slab's sum 132 % of its range, 12.3 % off the series, adaptive 2.6e-5; the plate's sum 114 %, 23.97 K for 21.44 K at 100 s; the K1 channel's sum 26 %, its worst output 11.8 % of the range off the adaptive run |
| TC7 the review's hot plate with outputs 0 and 20 s against 0, 0.5, 1, 2, 5, 10, 20 s (post hoc); a fixed run with an output at every step (own) | the peaks over the steps agree to 1 % of the rise and lie above the outputs' largest; with every step an output, the extremes are those of the outputs bit for bit | met: the plastic blocks 392.585 and 392.673 K at 1 ms (392.586 and 392.672 K), the outputs 301.4 and 304.8 K; bit for bit |
| TC6 the review's hot plate with 1 W/m² into the floor (post hoc); the engine's coarse front with ±1 W/m² and ±1e6 W/m³ (own) | the side a flux cannot explain is judged as without it, to 1e-3; an inward flux excuses the side above, an outward the side below | met: 4.277595 and 4.277596 K below, warned (silent before); the front's sides as registered |
| TC4 the review's hot plate (copper at 400 K under water at 300 K, outputs 0 and 0.1 s), accepted or not; a heat capacity typed in kJ with P1 (registered after the review, with its change) | the engine's `W-TEMPERATURE-EXCURSION` and `W-HEAT-CAPACITY-RANGE` in `warnings` with the kind's own; accepted, in `acknowledged_warnings` only | met; before, `warnings` held the kind's notes only |
| TC3 the review's channel at 0.3 and 1 m/s, a water channel at Re 2250 and 2350 and at 5 mm/s, the K3 block, water alone against `flow.navier_stokes2d` (registered after the review, with its changes) | `W-LAMINAR-LIMIT` above 2300 only; Re = ρ v D_h / μ of the solved mean speed to 1e-9; no duct for the block; the flow kind's duct to 1e-12 | met: Re 5400 and 18000 (D_h 18 mm), 2250 (none) and 2350 (warns), 90; the block `null`; equal to 1e-12 |
| K9 water at rest, 20 × 2 mm, its floor set from 300 to 320 K, against the series of the insulated slab, P2, 0.25 mm | ≤ 1e-2 of the step at 2, 5 and 10 s, every node; no node below 300 K by more than that | 1.3e-4, 1.0e-4, 2.1e-5; minimum 300.0 K |

The relative closure divides by the largest run total. When every total is at rounding level (nothing is exchanged)
it compares rounding with rounding: read the absolute `balance_closure_per_depth` then.

Not checked: mesh convergence beyond the engine's page; loads that change in time (documents hold constants); a
solid that moves with the flow; Studio, which does not open these documents.
