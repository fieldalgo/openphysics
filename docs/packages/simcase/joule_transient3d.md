# Transient Joule heating on a 3D component (`joule.transient3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/joule_transient3d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](joule3d_tutorial.md).

`joule.transient3d` solves transient heat conduction, C ∂T/∂t − ∇·(k∇T) = J·E, heated by DC
conduction −∇·(σ(T)∇V) = 0, on one `3d` component of a version 1 geometry block, in format 0.3
documents. The electrical conductivity may depend on the temperature (the `linear_resistivity`
model of [`joule.temperature2d`](electric_joule.md#material-regions-temperature-dependent-joule-heating),
or a physmat table such as `"physmat:copper_vs_temperature"`, read as there),
and each interval is solved implicitly: galerkin's
[`solve_transient_joule_heat_3d`](../galerkin/transient_joule_heat3d.md) repeats one electric
solve and one heat step by Picard iteration until the interval-end temperature and σ settle.
The geometry, mesh routes, boundary names and electric keys are those of
[`joule.steady3d`](joule_steady3d.md); the study and the heat history are those of
`thermal.transient3d`. Studio does not open the kind yet.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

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
| `physics.<name>.iteration` | required: `temperature_tolerance` (K, required), `relaxation_factor` (1, undamped; from 0.01 to 1), `relative_tolerance` (1e-10), `iteration_limit` (100; a whole number from 1 to 1000), as `joule.temperature2d`; Picard only. A value outside its range is refused at validation (`E-DOMAIN`): `relaxation_factor is 1.5; joule.transient3d takes a value from 0.01 to 1.` The wider rule every `relaxation_factor` shares answers first for a value at or below 0 or at or above 2: `relaxation_factor must be > 0 and < 2.` |
| `physics.<name>.accept` | `{"W-TIME-STEP": "reason"}`: acknowledges the warning about [long steps](#limits), so that `run --strict` passes it; `W-CONTACT-WITHOUT-AREA` likewise |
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

Also refused at validation: a model whose `valid.temperature` is not two temperatures
(`E-VALUE-FORM`). Refused at the run, by name: a model temperature that leaves `valid.temperature`
during the run (`E-OUTSIDE-VALID` at `materials.<m>.electrical_conductivity.valid.temperature`,
naming the interval and the temperature reached), and two names on the same faces (`E-CONTRACT`:
`pad.z0 and z0 name the same faces; …: give the fixed potential and the heat condition under one
name.`) or on overlapping ones.

Also refused before any solve: more than 200 study times (`E-CONTRACT` at `study.time`), and a
run whose history would hold more than 2e6 interval values, intervals × nodes (`E-MESH-ESTIMATE`
at `study.time`, after meshing). The bound keeps the history near 0.8e9 B, inside the 1.1e9 B
`thermal.transient3d` allows. Measured in fresh processes over `run`, `summary` and `save` on an
11,849-node bar (Linux x86-64, 2026-11-29, before the heat solver grouped step sizes): about 410 B per (interval, node) above a baseline of
308 to 346 MiB, and a peak of 1076 to 1091 MiB at 1.99e6 values when every interval has the same
length. The heat solver groups interval lengths that differ only in their last digits and factors
each group once, as for `thermal.transient3d`: 135 evenly spaced intervals with a temperature-
dependent conductivity (1.6e6 values) peaked at 964 MiB (2026-12-04). A temperature-dependent conductivity that does not converge
within `iteration.iteration_limit` is refused at `physics.<name>.iteration.relaxation_factor`
(`E-LOOP-DIVERGED`): `The temperature-dependent conductivity did not converge on interval 0
(midpoint 0.125 s) within iteration_limit 100 (…); lower iteration.relaxation_factor (now 1), for
example to 0.5, or shorten the time step.` At the smallest relaxation factor, 0.01, it advises a
shorter time step only. A result is checked before it is returned, and refused at `study.time`: a temperature that is not
finite (`E-DOMAIN`) or at or below 0 K (`E-TEMPERATURE-NONPOSITIVE`), named by the first study time
and the place: `The solved temperature is at or below 0 K at t = … s (… K at (…) m); a temperature
at or below 0 K is not physical. Use shorter intervals between study times, or check the heat
flowing out of the body.`; or a `relative_conservation_residual` above 1e-6 (`E-CONTRACT`), named
by the first such interval: `The heat balance of interval 0 (0 to 1e+13 s) is off by … of the run's
largest heat rate, more than 1e-06: the interval is too long for the solve to keep its digits. Use
shorter intervals.` A solve that has lost every digit ends in one of these or in `E-OUTSIDE-VALID`
for a conductivity model; which one depends on the CPU's arithmetic kernels. With constant conductivities each interval takes one pass. A run ends at
the first interval that does not converge, so the most work a document can ask for is 199
intervals × 1000 passes, each pass one electric and one heat solve. Measured on one 4-core Intel Xeon
at 2.1 GHz with one thread (Linux x86-64, 2026-12-01, before the heat solver grouped step sizes): on the 11,849-node bar above, one interval
that used all 1000 passes took 936 s (0.94 s per pass, so the 199-interval worst case is about 52 h)
and peaked at 0.32 GiB; at h = 2.5 mm (88,209 nodes) one interval with a temperature-dependent
conductivity took about 89 s per pass and peaked at 4.7 GiB, and with a constant conductivity
2.8 GiB. Nothing caps the time: `iteration.iteration_limit`, the number of study times and
`mesh.element_count_limit` bound it, and a smaller limit or a coarser mesh is the way to shorten it.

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
  `relative_conservation_residual`, defined as in
  [`thermal.transient3d`](thermal_transient3d.md#results): |imbalance_k| over the run's largest
  gross heat rate D, the sum over nodes of the five terms' magnitudes maximised over the intervals,
  reported as `largest_gross_heat_rate` (W).
  The tested documents read at most 3.8e-15, also after the window with the body insulated (five
  CPU settings, 2026-11-29), and an accepted run reads at most 1e-6 on every interval (above it the
  run is refused, below). An interval far longer than the time the body takes to store its heat
  loses digits, and the key shows it. An observation, on one insulated interval of the 0.2 m bar
  (Linux x86-64, 2026-12-01): 5.9e-10 at 1e6 s, 4.7e-7 at 1e9 s, 1.1e-4 at 1e11 s and 0.02 at
  1e13 s with OpenBLAS's SkylakeX kernels; 2.5e-10, 4.6e-7, 1.5e-5 and 0.015 with its Haswell
  kernels. The digits a long interval loses depend on the kernels. An interval whose own flows
  are small reads against the run's largest flow, so a large relative error of that interval can
  read small;
- `insulated`, `prescribed_nodes`, `reaction_sign`, `outward_sign`, `balance_equation`,
  `stored_heat_definition`, `save_fields`.

The electric additions are in `balance`, one value per interval: `electric_on` (1 or 0),
`inward_current` per fixed-potential name (A, positive into the model), `inward_electric_power`
and `joule_power` (W), `iteration_count`, and with exactly two names `interval_index` (the on
intervals) with `potential_difference` (V) and `resistance` (Ω) on those intervals (no
`resistance` when the two potentials are equal).
`totals` holds `stored_heat_change`, `joule_energy` and `outward_heat` (J, summed over the
intervals: `stored_heat_change` is the sum of dt × `heat_storage_rate`, not the difference of the
absolute stored heats, whose roundoff can exceed a small Joule energy), `energy_imbalance` and
`relative_energy_residual`, and the temperature extremes of the whole history.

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

Pre-registered check JH7, measured on Linux
(2026-11-29) at the first measurement:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| JH7 insulated σ(T) bar | the document above without the window: 0.05 × 0.05 × 0.2 m, 2 V, σ = 10 S/m / (1 + 0.25 (T − 300 K)), k = 2 W/(m K), C = 1000 J/(m³ K), h = 0.025 m, 8, 16 and 32 intervals over 2 s, against θ + βθ²/2 = P₀t/(C·Vol) ([reference](../galerkin/temperature_dependent_heater_3d.md#independent-insulated-reference)) | largest nodal error at 32 intervals < 0.02 K; each error ratio > 1.8 | 2.96e-2, 1.51e-2, 7.59e-3 K; ratios 1.97, 1.98 |

Also checked (no pre-registered threshold): the current falls as the bar heats; the energy
residual of each JH7 run ≤ 1e-9 (measured ≤ 9.6e-16); with the window `["0 s", "1 s"]` the
last four of eight intervals carry no current and no Joule power and the insulated bar's stored
heat stays constant; a bar fixed at 300 K on `z0` and convecting on `z1` balances its energy and
its per-boundary outward rates sum to the total.

Measured only: a two-layer bar (10 S/m and an oxide layer, 0.1 m each, h = 0.025 m, four intervals)
runs with the current equal to the series formula to 1e-14 at conductivity ratios up to 1e17 with
the oxide next to the datum terminal (1e19 was refused until 2026-12-24, and 1e21 runs since) and up to 1e23 with the oxide away from it;
the rows of [`joule.steady3d`](joule_steady3d.md#validation) give the steady measurement and the
gated range (to 1e14). Where it runs, its energy residual is ≤ 1.3e-15 at every oxide conductivity
measured, 1e-2 to 1e-20 S/m (the Joule energy 2e-3 to 2e-21 J against 150 J of stored heat). When
galerkin's balance checks do fail, the run is refused as [`joule.steady3d`](joule_steady3d.md#validation)
refuses it, in the words of its class (`E-DOMAIN` at `physics.<n>`). Every other error of the solve is
refused with a code and a path too: a temperature that falls to 0 K or below inside the solve at
`study.time` (`E-TEMPERATURE-NONPOSITIVE`, `The solved temperature is at or below 0 K by t = 2 s; …`,
the end of the interval the solve was on); and any other as the 3D heat kinds refuse it, at
`physics.<n>` (`E-DOMAIN` in the words of its class, or `E-CONTRACT`, `physics.<n>: the
joule.transient3d solve cannot use these inputs (…).`).

### Independent reference: scikit-fem on the same mesh

`tests/simcase/test_crosscheck_skfem_joule3d_transient.py` compares this kind, run through
`simcase.run`, with scikit-fem on the same mesh. Its checks were fixed before measuring.
scikit-fem assembles the electric operator and the heat operators (consistent capacity,
stiffness, convection facet terms). The test runs backward Euler, the window by interval
midpoint, and its own undamped Picard to |ΔT| ≤ 1e-12 K and a relative σ change ≤ 1e-13. The
engine runs at the document's tolerances (1e-10 K, 1e-10). Coefficients come from the document,
and faces are found by coordinate. These are code-to-code checks, not convergence evidence.

| Case | Quantities (relative tolerance 1e-9 except for the reaction floor below) | Result |
|---|---|---|
| XJT1: card 2 at 0.1 m, σ 100 / 1 S/m constant, z0 at 300 K, z1 convecting, window [0, 0.5] s with two off intervals | T history; V and the Joule density per interval; terminal currents; stored heat; generated, convective and reaction heat rates | passed (reaction: 0.0074 of allowance) |
| XJT2: the insulated σ(T) bar at the top of this page | the same | passed (≤ 2.0e-11) |

The original XJT1 reaction-rate difference (2.7e-10 of the generated heat) comes from the
difference of the capacity terms M/dt · T at 300 K: they sum to 3.7e8 W at the fixed nodes
against 31.75 W of Joule heat, which raises the card by only 2.2e-5 K. Round-off in those
terms alone allows up to about 2.5e-9 of the generated heat, so a 1e-9 gate on that ratio sat
below the quantity's own floor. By a decision after that result, the reaction gate of a case
with a fixed-temperature face is |ΔR| ≤ max(1e-9 · max generated, 10 ε S) per interval. Here
S is the sum of the absolute values of the residual's terms on the fixed nodes' rows, from the
reference's matrices. XJT1 uses 7.4e-3 of that allowance; the old ratio is still reported. The other XJT1 values are ≤ 1.5e-13. Reported only: the history difference
relative to the largest rise (2.75e-7 for XJT1, which is the same round-off on that small rise;
4.85e-12 for XJT2), each tool's stored σ against the model at its own end temperature (engine
2.2e-11, within its relative tolerance; scikit-fem 8.5e-14), and the Picard iterations (engine
1 to 9 with its default relaxation factor 1; scikit-fem 2 to 11). A two-layer σ(T) case with
convection was registered only if the tests of this kind defined one; they do not, so it was not
run.

## Limits

- One uniform initial temperature, and every fixed temperature equal to it.
- A separate body with no fixed temperature and no convection is solved (`joule.steady3d` refuses it):
  its Joule heat stays in it. The same test file checks it against T0 + σ E² t / C to 1e-10 of the rise.
- **Too long a step.** The run estimates its time error from neighbouring steps and warns `W-TIME-STEP` above 2.5 % of the
  temperature range ([method](thermal_transient2d.md#time-error-of-long-steps), [what it was judged on](thermoelectric3d.md#long-steps)).
  It starts again at both ends of `electric_potential_window`.
- The voltage is constant on each interval (taken at its midpoint); include the switch times
  in `study.time`. The window switches every fixed potential together.
- σ(T) is the `linear_resistivity` model only; the coupling is Picard (no Newton).
- **Conductors that meet along an edge or at a point only** let a current through that depends on the mesh; `W-CONTACT-WITHOUT-AREA`
  [tells of it](electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point), once for the whole run, and [of heat](thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point) that passes so.
- **An insulator next to a conductor:** the limits of `joule.steady3d` apply: ratios to 1e14 are
  checked to run with the series current, and the two-layer bar runs beyond (to 1e17 with the
  oxide next to the datum terminal, to 1e23 away from it). Where it runs, its energy residual is at
  roundoff (≤ 1.3e-15 from 1e-2 to 1e-20 S/m). The datum terminal is the one holding the
  lowest-numbered fixed-potential node, not a choice of the user.
- The limits of [`joule.steady3d`](joule_steady3d.md#limits) apply. Studio does not open the kind,
  and `simcase export` refuses the layout.
