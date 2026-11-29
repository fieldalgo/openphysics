# Transient Joule heating on a 3D component (`joule.transient3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/joule_transient3d.md)

[Documentation home](../../README.md)

`joule.transient3d` solves transient heat conduction, C ∂T/∂t − ∇·(k∇T) = J·E, heated by DC
conduction −∇·(σ(T)∇V) = 0, on one `3d` component of a version 1 geometry block, in format 0.3
documents. The electrical conductivity may depend on the temperature (the `linear_resistivity`
model of [`joule.temperature2d`](electric_joule.md#material-regions-temperature-dependent-joule-heating)),
and each interval is solved implicitly: galerkin's
[`solve_transient_joule_heat_3d`](../galerkin/transient_joule_heat3d.md) repeats one electric
solve and one heat step by Picard iteration until the interval-end temperature and σ settle.
The geometry, mesh routes, boundary names and electric keys are those of
[`joule.steady3d`](joule_steady3d.md); the study and the heat history are those of
`thermal.transient3d`. Studio does not open the kind yet.

```json
{
  "openphysics": "0.3",
  "name": "Insulated temperature-dependent bar",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.2},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "rod", "thickness": 0.2, "material": "rod"}]}]}}},
  "materials": {"rod": {
    "electrical_conductivity": {"model": "linear_resistivity", "reference_conductivity": "10 S/m",
                                "reference_temperature": "300 K",
                                "resistivity_temperature_coefficient": "0.25 1/K",
                                "valid": {"temperature": ["298 K", "320 K"]}},
    "thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}},
  "physics": {"joule": {
    "type": "joule.transient3d",
    "prescribed_electric_potential": {"z0": "2 V", "z1": "0 V"},
    "initial_temperature": "300 K",
    "electric_potential_window": ["0 s", "1 s"],
    "iteration": {"temperature_tolerance": "1e-10 K"}}},
  "mesh": {"element_size": "0.025 m"},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.25, 0.5, 0.75, 1, 1.5, 2]}}
}
```

```python
from simcase import Document, run
result = run(Document.load("heater3d.json"))
result.time, result.temperature          # (S,) s and (S, N) K
result.inward_current()["z0"]            # (S-1,) A, one value per interval, positive into the model
result.totals()["relative_energy_residual"]
result.save("out/")
```

`simcase.solve_joule3d(doc, mesh)` solves a `joule.transient3d` document on
`build_joule3d_mesh`'s mesh as for the steady kind.

## Keys

Everything of [`joule.steady3d`](joule_steady3d.md#keys), and:

| Key | Meaning |
|---|---|
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`: at least two increasing times |
| `physics.<name>.initial_temperature` | one uniform temperature in K at the first study time; required |
| `physics.<name>.electric_potential_window` | `["t_on", "t_off"]`, both study times. An interval whose midpoint lies in the window takes `prescribed_electric_potential`; every other interval holds every fixed-potential face at 0 V (no current, no Joule heat). Absent: on for every interval. |
| `physics.<name>.iteration` | required: `temperature_tolerance` (K, required), `relaxation_factor` (0.5), `relative_tolerance` (1e-10), `iteration_limit` (100), as `joule.temperature2d`; Picard only |
| `materials.<m>.electrical_conductivity` | a constant, or `{"model": "linear_resistivity", "reference_conductivity", "reference_temperature", "resistivity_temperature_coefficient", "valid": {"temperature": [lo, hi]}}`: σ(T) = σ_ref / (1 + α (T − T_ref)) |
| `materials.<m>.volumetric_heat_capacity` | in J/(m³ K), for every region; required |

A fully insulated body is allowed (no prescribed temperature or convection is required).
Refused by name, besides the refusals of `joule.steady3d`: a window end that is not a study time,
a fixed temperature other than `initial_temperature` (the run starts uniform), an
`initial_temperature` outside a model's `valid.temperature`, a material without
`volumetric_heat_capacity`, `iteration.method`, a study other than `transient`, and a
fixed-potential name and a different heat flux or convection name on overlapping faces (both
fields are solved on one mesh, where each face carries one name). A model's checks are those of `joule.temperature2d` (`E-OUTSIDE-VALID` for
a reference temperature outside its range).

## Results

`summary.json` has `result_format` `joule.transient3d-result-v1` and `field_layout`
`joule3d-p1-node-tet-regions-history-v1`. The heat history uses `thermal.transient3d`'s keys and
shapes, so one reader serves both kinds:

- per study time (S values): `time`, `minimum_temperature`, `maximum_temperature`, `stored_heat`,
  and `minimum_temperature_location` / `maximum_temperature_location` (a list of
  `{"node", "position", "regions"}`);
- per interval (S − 1 values, W, at the interval end): `generated_heat_rate`,
  `heat_storage_rate`, `outward_heat_rate`, `outward_heat_rate_by_boundary` (per
  `prescribed_temperature`, `inward_heat_flux` and `convection` name), `outward_reaction_heat_rate`,
  `outward_prescribed_heat_rate`, `outward_convective_heat_rate`, `heat_rate_imbalance` and
  `relative_conservation_residual`;
- `insulated`, `prescribed_nodes`, `reaction_sign`, `outward_sign`, `balance_equation`,
  `stored_heat_definition`, `save_fields`.

The electric additions are in `balance`, one value per interval: `electric_on` (1 or 0),
`inward_current` per fixed-potential name (A, positive into the model), `inward_electric_power`
and `joule_power` (W), `iteration_count`, and with exactly two names `interval_index` (the on
intervals) with `potential_difference` (V) and `resistance` (Ω) on those intervals.
`totals` holds `stored_heat_change`, `joule_energy` and `outward_heat` (J, summed over the
intervals), `energy_imbalance` and `relative_energy_residual`, and the temperature extremes of the
whole history.

`fields.npz`:

| Array | Shape | Unit | Location, time axis |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m, —, — | mesh |
| `time` | (S,) | s | study times |
| `temperature` | (S, N) | K | nodes, `time` |
| `stored_heat` | (S,) | J | domain, `time` |
| `generated_heat_rate`, `reaction_heat_rate`, `heat_storage_rate`, `residual_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | (S−1, N) | W | nodes, `time[1:]` |
| `electric_potential` | (S−1, N) | V | nodes, `time[1:]` |
| `current_density` | (S−1, T, 3) | A/m² | tetrahedron centroids, `time[1:]` |
| `electrical_conductivity`, `joule_power_density` | (S−1, T) | S/m, W/m³ | tetrahedron centroids, `time[1:]` |
| `iteration_count`, `electric_on` | (S−1,) | — | intervals |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | (P,) | —, V | fixed-potential nodes (the on values) |
| `prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | fixed-temperature nodes |

`simcase export` does not take this layout yet; read `fields.npz`.

## Validation

Pre-registered check JH7 (`tests/simcase/test_joule_transient3d.py`), measured on Linux
(2026-11-29) at the first measurement:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| JH7 insulated σ(T) bar | the document above without the window: 0.05 × 0.05 × 0.2 m, 2 V, σ = 10 S/m / (1 + 0.25 (T − 300 K)), k = 2 W/(m K), C = 1000 J/(m³ K), h = 0.025 m, 8, 16 and 32 intervals over 2 s, against θ + βθ²/2 = P₀t/(C·Vol) ([reference](../galerkin/temperature_dependent_heater_3d.md#independent-insulated-reference)) | largest nodal error at 32 intervals < 0.02 K; each error ratio > 1.8 | 2.96e-2, 1.51e-2, 7.59e-3 K; ratios 1.97, 1.98 |

Also checked (no pre-registered threshold): the current falls as the bar heats; the energy
residual of each JH7 run ≤ 1e-9 (measured ≤ 3.6e-14); with the window `["0 s", "1 s"]` the
last four of eight intervals carry no current and no Joule power and the insulated bar's stored
heat stays constant; a bar fixed at 300 K on `z0` and convecting on `z1` balances its energy and
its per-boundary outward rates sum to the total.

Measured only: a two-layer bar (10 S/m and an oxide layer, 0.1 m each, h = 0.025 m, four intervals)
runs at conductivity ratios up to 1e21 (the largest measured) with the current equal to the series
formula to 1e-14, with the oxide at the far end from the datum terminal; with the oxide next to it,
the run fails from a ratio of about 1e5 on the measured rod (10 S/m, 0.1 m), refused by name: with the
ratio words from 1e6 up, and with the power-balance words below that. Where it runs, its energy residual grows as the
Joule power shrinks against the 300 K stored heat (4.8e-13 at 1e-2 S/m, 1.3e-8 at 1e-5 S/m, 2.2e-4
at 1e-10 S/m, 6.4e-2 at 1e-12 S/m, and 1.0 from 1e-15 S/m, where the Joule energy is lost in the
roundoff of the stored heat). When galerkin's balance checks do fail, the run is refused with the
named words of [`joule.steady3d`](joule_steady3d.md#validation); any other galerkin error is
galerkin's own `ValueError`, naming the physics entry.

### Independent reference: scikit-fem on the same mesh

`tests/simcase/test_crosscheck_skfem_joule3d_transient.py` compares this kind, run through
`simcase.run`, with scikit-fem on the same mesh. Its checks were fixed before measuring.
scikit-fem assembles the electric operator and the heat operators (consistent capacity,
stiffness, convection facet terms). The test runs backward Euler, the window by interval
midpoint, and its own undamped Picard to |ΔT| ≤ 1e-12 K and a relative σ change ≤ 1e-13. The
engine runs at the document's tolerances (1e-10 K, 1e-10). Coefficients come from the document,
and faces are found by coordinate. These are code-to-code checks, not convergence evidence.

| Case | Gated (1e-9) | Result |
|---|---|---|
| XJT1: card 2 at 0.1 m, σ 100 / 1 S/m constant, z0 at 300 K, z1 convecting, window [0, 0.5] s with two off intervals | T history; V and the Joule density per interval; terminal currents; stored heat; generated, convective and reaction heat rates | passed (≤ 2.7e-10) |
| XJT2: the insulated σ(T) bar at the top of this page | the same | passed (≤ 2.0e-11) |

The largest gated value, the XJT1 reaction rate (2.7e-10 of the generated heat), is the
difference of the capacity terms M/dt · T at 300 K: they sum to 3.7e8 W at the fixed nodes
against 31.75 W of Joule heat, which raises the card by only 2.2e-5 K. Round-off in those
terms alone allows up to about 2.5e-9 of the generated heat, so a 1e-9 gate on that ratio sat
below the quantity's own floor. By a decision after that result, the reaction gate of a case
with a fixed-temperature face is |ΔR| ≤ max(1e-9 · max generated, 10 ε S) per interval. Here
S is the sum of the absolute values of the residual's terms on the fixed nodes' rows, from the
reference's matrices. XJT1 uses 7.4e-3 of that allowance; the old ratio is still reported. The other XJT1 values are ≤ 1.4e-13. Reported only: the history difference
relative to the largest rise (2.7e-7 for XJT1, which is the same round-off on that small rise;
1.7e-11 for XJT2), each tool's stored σ against the model at its own end temperature (engine
2.2e-11, within its relative tolerance; scikit-fem 8.5e-14), and the Picard iterations (engine
14 to 31 with its default relaxation 0.5; scikit-fem 2 to 11). A two-layer σ(T) case with
convection was registered only if the tests of this kind defined one; they do not, so it was not
run.

## Limits

- One uniform initial temperature, and every fixed temperature equal to it.
- The voltage is constant on each interval (taken at its midpoint); include the switch times
  in `study.time`. The window switches every fixed potential together.
- σ(T) is the `linear_resistivity` model only; the coupling is Picard (no Newton).
- **An insulator next to a conductor (measured, no threshold):** the two-layer bar of the
  validation section runs at conductivity ratios up to 1e21 with the current equal to the series
  formula to 1e-14, with the oxide at the far end from the datum terminal; with the oxide next to
  it, the run fails from a ratio of about 1e5 on the measured rod (10 S/m, 0.1 m), refused by name:
  with the ratio words from 1e6 up, and with the power-balance words below that. Where it runs,
  its energy residual grows as the Joule power shrinks against the stored heat: 4.8e-13 at 1e-2
  S/m, 1.3e-8 at 1e-5 S/m, 2.2e-4 at 1e-10 S/m, 6.4e-2 at 1e-12 S/m and 1.0 from 1e-15 S/m. Read
  the energy balance of such a run as limited by roundoff of the stored heat; below about 1e-11
  S/m it carries no information, and the run is not refused. The steady kind's "about 1e6" was
  measured on its three-layer stack and does not carry over. The datum terminal is the one
  holding the lowest-numbered fixed-potential node, not a choice of the user.
- The limits of [`joule.steady3d`](joule_steady3d.md#limits) apply. Studio does not open the kind,
  and `simcase export` refuses the layout.
