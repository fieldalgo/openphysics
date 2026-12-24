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

No key order of the document decides anything. A point that two velocity names share takes the value of the names at
rest (the walls) first and then the others, each group in name order; the heat maps are read in name order. The steady
kind keeps the order written (its page says so).

## Results

`run` returns a `TransientConjugateRunResult`: `flow` is the steady flow result on the fluid sub-mesh, `heat` the
engine's `TransientConjugateHeatResult`. Its summary gives, besides the steady kind's flow values:

- `study`: the times, the stepping, and the accepted, rejected and probe-cut steps;
- `temperature_by_region`: one entry per study time, the minimum, maximum and area-weighted mean of each region;
- `energy`: the run totals (heat stored, generated, injected by the prescribed temperatures, leaving by flux, by
  convection and with the flow), their closure, and the same totals per output interval;
- `temperature_excursion` and `maximum_cell_peclet_number`.

`fields.npz` holds the temperature at every study time (`time`, `temperature` of shape (times, dofs)), the velocity
and pressure of the flow, and the cell Peclet number.

## Warnings

The steady kind's `W-CELL-PECLET-UNSTABILIZED`, `W-CELL-PECLET-P1-SUPG`, `W-BACKFLOW-TEMPERATURE` and
`W-PRESCRIBED-FLOW` apply as there. The engine's warnings have codes of their own at `physics.<name>`:
`W-HEAT-CAPACITY-RANGE` (a volumetric heat capacity outside 1e2 to 1e7 J/(m³ K)), `W-TEMPERATURE-EXCURSION` (a
temperature at an output time outside the range the data allow, likely an oscillation), `W-LOAD-RESOLUTION` and
`W-ADVECTED-REGIONS`. A document's loads are constant in time and its flow is zero in the solids, so the last two come
only from direct engine calls. `run --strict` fails on each; `physics.<name>.accept` acknowledges each.

## Validation

Registered before the kind was written (2026-12-24); each test failed before its code.

| Criterion | Gate | Measured |
| --- | --- | --- |
| K1 the run is the engine: temperatures at every output, the K1 channel, P1 and P2, against `solve_transient_conjugate_heat` called with arguments written in the test | bit for bit | bit for bit |
| K2 a long run (t_end = 20 L²/α_min, L = 2 mm, water) ends at `thermal.conjugate2d` on the same document, P2 | max \|ΔT\| ≤ 1e-3 of the steady rise | 4.0e-11 of 11.0 K |
| K3 a fluid border no flow key names is a wall | \|u\| ≤ 1e-12 max \|u\| on it; inlet = outlet to 1e-9; `I-DEFAULT-BOUNDARY` | met |
| K4 every order of an inlet and two walls, with two orders of the heat maps | inlet flow = requested to 1e-9; temperatures bit for bit | met; with the steady kind's written order the temperatures differ by up to 2e-5 K |
| K5 each engine warning has its code, `accept` acknowledges it | a document per code where one exists | `W-HEAT-CAPACITY-RANGE`, `W-TEMPERATURE-EXCURSION` from documents; the other two by their table entries |
| K6 the run totals close and add up by interval | closure ≤ 1e-9 of the largest total | 4.7e-11 (the test's 0.5 mm mesh) |
| K7 refused keys, a steady study, a missing initial temperature or heat capacity | refused by name | met |

Not checked: mesh convergence beyond the engine's page; loads that change in time (documents hold constants); a
solid that moves with the flow; Studio, which does not open these documents.
