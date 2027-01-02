# Transient heat on a 3D component (`thermal.transient3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_transient3d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](thermal_transient3d_tutorial.md).

`thermal.transient3d` solves transient heat conduction, C ∂T/∂t − ∇·(k∇T) = Q, on one `3d`
component of a version 1 geometry block ([geometry document](geometry_document.md)), in format
0.3 documents. It meshes the component on the routes of
[`thermal.steady3d`](thermal_steady3d.md) and resolves boundary names by the same selector
rules. It then solves with `galerkin.transient_heat3d.solve_transient_heat_3d`
([transient heat in 3D](../galerkin/transient_heat3d.md)), which uses P1 tetrahedra, a consistent
heat capacity and backward Euler. Studio's 3D view runs it too ([3D view](studio_3d.md)).

```json
{
  "openphysics": "0.3",
  "name": "Heater pulse in a bar",
  "materials": {"bar": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}},
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.2},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "rod", "thickness": 0.2, "material": "bar"}]}]}}},
  "physics": {"heat": {
    "type": "thermal.transient3d",
    "initial_temperature": "300 K",
    "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
    "heat_source_density": "1000 W/m^3",
    "heat_source_window": ["1 s", "3 s"]}},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.5, 1, 2, 3, 4, 5, 7]}},
  "mesh": {"element_size": "0.025 m"}
}
```

```python
from simcase import Document, run
result = run(Document.load("bar3d.json"))
result.time, result.temperature, result.stored_heat   # (S,) s, (S, N) K, (S,) J
result.save("out/")                                   # summary.json, fields.npz, model.json, log.txt
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.thermal_conductivity` | required for every meshed region's material, W/(m K): one value, three [along the material axes](thermal_steady3d.md#conductivity-along-the-material-axes) (then without `radiation` or a table), or a [temperature table](thermal_conductivity_table.md) (k(T), Newton on each interval) |
| `materials.<m>.volumetric_heat_capacity` | required for every meshed region's material, J/(m³ K) |
| `physics.<name>.material_axes` | the [axes](thermal_steady3d.md#conductivity-along-the-material-axes) of regions with three conductivities; absent: the global axes |
| `physics.<name>.initial_temperature` | required; one temperature for every node, such as `"300 K"` |
| `physics.<name>.prescribed_temperature` | `{boundary name: temperature}`, constant in time; it must equal `initial_temperature`. Default `{}` |
| `physics.<name>.heat_source_density` | W/m³; the keys of [thermal.steady3d](thermal_steady3d.md#keys) |
| `physics.<name>.heat_source_window` | `["t_on", "t_off"]`, such as `["1 s", "3 s"]`, with t_on < t_off. Both ends must be study times. The source is on in the intervals inside the window and off elsewhere. Absent: always on |
| `physics.<name>.accept` | `{code: reason}`: acknowledges the `W-TIME-STEP`, `W-TRANSIENT-OVERSHOOT` and `W-CONTACT-WITHOUT-AREA` warnings of the run, so that `run --strict` passes them |
| `physics.<name>.inward_heat_flux` | `{boundary name: flux}`, W/m², positive into the body, constant |
| `physics.<name>.convection` | `{boundary name: {"heat_transfer_coefficient": h, "ambient_temperature": T_a}}`, h ≥ 0, constant |
| `physics.<name>.radiation` | `{boundary name: {"emissivity": ε, "ambient_temperature": T_∞}}`, ε a bare number in [0, 1], T_∞ > 0 K, constant: the faces lose ε σ (T⁴ − T_∞⁴) per area ([radiation](#radiation)) |
| `physics.<name>.check_resolution` | `true` (default) or `false`: whether the [mesh check at the last time](#mesh-check-at-the-last-time) is made; `false` leaves one `I-HEAT-RESOLUTION-SKIPPED` line |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`: at least two and at most 200 nonnegative times, strictly increasing ([2D form](thermal_transient2d.md)) |
| `mesh.element_size` | required; also the other mesh keys of [`thermal.steady3d`](thermal_steady3d.md#keys) |

A boundary name in the four condition maps follows the rules of
[`thermal.steady3d`](thermal_steady3d.md#keys):

- on the extrude route, one of `z0`, `z1`, `left`, `right`, `bottom`, `top`;
- on the meshloom route, a tag, a named boundary selection, a provenance name or a feature id;
- on the builder route, a tag, an exterior part or a feature id.

A flux or convection name that is not a mesh tag of exactly its faces is solved on a copy of the
mesh, retagged as `joule.steady3d` does: its faces move from their tag to the name, and every other
face keeps its tag. So `domain.z1`, or a selection of it, gives the histories of the same document
written with `z1`, bit for bit. One name in both maps adds its flux and its convection on the same
faces, as a tag does.

A separate body with no fixed temperature and no convection is solved, not refused (the steady
kinds refuse it): its capacity sets its temperature from the initial one, and its sources heat it
alone. `tests/simcase/test_thermal3d_separate_bodies.py` checks a body 0.5 mm from the held one
against the exact uniform rise T0 + q t / C, to 1e-10 of the rise at h = 0.5 and 0.25 mm (measured
0 on 2026-12-07), and its stored heat against q V t.

Every exterior face without a condition is insulated. Each default tag left unnamed is
reported once as `I-DEFAULT-BOUNDARY`. The source sees each interval at its midpoint, as galerkin
does. Because both ends of the window are study times, no interval is partly on. When the study
times have more than one distinct step size, the reader reports once `I-STEP-SIZES` at `study.time`:
`<n> distinct step sizes (sizes that differ only by rounding count as one); the solve builds up to
<m> factorizations and keeps at most <h> at a time`. The three counts are those of
`galerkin.transient_heat3d.transient_heat_3d_factorization_plan` on the study times, the grouping
galerkin's [3D transient heat](../galerkin/transient_heat3d.md) solve applies, so `linspace(0, 1, 11)`,
whose float64 differences take four values, is one step size and is not reported. Before a mesh
exists the reader cannot tell whether any node is free, so it says "up to"; a run with every node
fixed factors nothing. The counts are those of the heat solve; a kind whose solver iterates within
an interval does not quote them.
The mesh's diagnostics are those of [`thermal.steady3d`](thermal_steady3d.md#keys): `I-MESH-ESTIMATE` and
`I-SURFACE-SAMPLED` from a `build_mesh3d` result, and `I-THIN-LAYER` on the meshloom and extrude routes.

Refused, with code and path:

| Case | Code, path | Message |
|---|---|---|
| a fixed temperature that differs from the initial one | `E-CONTRACT`, `physics.<n>.prescribed_temperature.<name>` | `Initial temperature 300 K differs from Fixed temperature 301 K on z1; at t = 0 they must agree.` |
| a window end that is not a study time | `E-CONTRACT`, `physics.<n>.heat_source_window[i]` | `Source window end 0.3 s is not a study time; add it to study.time.` |
| a material without `volumetric_heat_capacity` (or `thermal_conductivity`) | `E-PROPERTY-MISSING`, `materials.<m>.volumetric_heat_capacity` | `Volumetric heat capacity is missing for <m>; thermal.transient3d needs it.` (the region follows the material when its name differs: `for Cu (region via)`) |
| times that do not increase | `E-CONTRACT`, `study.time.values[i]` | `study.time step[i]: expected increasing times` |
| more than 200 times | `E-CONTRACT`, `study.time` | `study.time: 201 times; thermal.transient3d takes at most 200` |
| more than 20,000,000 temperature values (times × nodes), checked after meshing and before solving | `E-MESH-ESTIMATE`, `study.time` | `200 times × 105,633 nodes = 21,126,600 temperature values; the limit is 20,000,000. Use fewer study times or a larger mesh.element_size.` |
| a solved temperature that is not finite, checked after solving | `E-CONTRACT`, `physics.<n>` | `physics.heat: the solved temperature is not finite at t = … s, at (…) m; use shorter intervals between study times or check the inputs.` |
| a solved temperature at or below 0 K, checked after solving | `E-TEMPERATURE-NONPOSITIVE`, `physics.<n>` | `the solved temperature falls to -4733.27 K at t = 1000 s, at (…) m; check the heat leaving the body; with no heat sink, use shorter intervals between study times.` |
| an interval whose energy imbalance moves the temperature level by more than 1e-6 of the run's largest temperature, checked after solving | `E-CONTRACT`, `study.time` | `study.time: on the interval from 0 s to 1e+12 s the energy balance leaves an error of the temperature level of … K, more than the limit of … K (1e-06 of the largest temperature); the solve cannot keep its digits on this interval. Use shorter intervals between study times, or check the material values (thermal conductivity, heat capacity).` |

The following are also refused:

- a fixed temperature, flux or convection on an interior face (`Fixed temperature needs an outer
  face; <name> is inside.`, with `Heat flux` or `Convection` for the other two);
- a flux or convection on a name that also has a fixed temperature;
- after meshing, with `E-CONTRACT` at the name's path: a flux or convection on faces that a fixed
  temperature holds under another name (`<path>: domain.z1 names faces that z1 holds at a fixed
  temperature; a heat flux cannot act on a fully prescribed-temperature face`), and two flux or
  convection names on shared faces (`domain.z1 and z1 share faces; give each outer face one heat flux
  or convection key.`, at the later name).
  The held refusal names the first fixed-temperature name, in document order, that holds one of the
  faces.
  The shared refusal names the first name read before it, heat-flux names in document order and then
  convection names, so a document that lists convection first still gets the flux name.
- a name that selects no face (`E-SELECTION-UNKNOWN`);
- a source key that is unknown, that is both a region and a different feature's id, that selects only part of a region (`'<key>' selects part of region '<r>' (feature '<key>' shares it with '<other>'); a heat source key names whole regions`), that selects no meshed cell, or that selects a region another key already selects (`E-SELECTION-UNKNOWN`, at the key). Region keys and boundary keys are reported the same way: an engine refusal of the name keeps its words, with `E-SELECTION-UNKNOWN` at the key. Off the meshloom route a named selection as a key is refused naming the route;
- `thermal_conductivity` or `volumetric_heat_capacity` on the physics entry, since both come from
  `materials`;
- an initial temperature that is an object (only a uniform value is taken);
- a `2d` or axisymmetric component, or more than one component;
- a solve that cannot use the document's values, at `physics.<n>`: `E-CONTRACT`
  (`physics.<n>: the thermal.transient3d solve cannot use these inputs (<galerkin's sentence>).`).
  That includes galerkin's `transient heat solve failed the free residual tolerance on interval <i>`.
  It used to be `E-DOMAIN`, but galerkin now floors that test's scale at the smallest normal double,
  and no input a test can find reaches it any more (the 1e-300 W/m³ source that did now runs).
  A flux or convection name whose every face has its three nodes fixed through neighbouring fixed
  faces (a side face of a bar one cell long) is refused by the solve this way (`E-CONTRACT`). A name
  with only some such faces (a corner triangle where two fixed faces meet it) is solved: those faces
  enter the reactions.
- `results.plots`.

The size limit holds the histories in check. galerkin returns temperature (S, N) and six nodal
rate histories (S − 1, N), all float64, whatever the document saves. So 2e7 temperature values
bound about 7 × 8 B × 2e7 = 1.12 GB of histories, 56 B per temperature value. Observed on Linux
x86-64 (Python 3.12.3, 2026-12-01), one fresh process per run, the peak RSS after the run minus
before it, on the heater bar at h = 0.004 m (N = 14,739 nodes, steps of 1/16 s, no source window):
157.3, 166.4, 205.0 and 295.8 MiB at S = 2, 51, 101 and 200 times (a second series: 155.5, 166.9,
205.4, 296.1 MiB). The least-squares slope over the four points is 52 B per temperature value
(52.6 B in the second series); between S = 101 and 200 it is 65 B. This is an observation, not a
bound. The sparse factorization comes on top; only `mesh.element_count_limit` bounds it, on every
mesh route, not the time limit.

## Mesh check at the last time

After the run, the heat of its **last step** is solved again on the same mesh with quadratic elements, and
`W-HEAT-RESOLUTION` of [`thermal.steady3d`](thermal_steady3d.md#mesh-check) compares the two, with the same limits and
sentence: the highest and lowest temperature of the whole component and of each region. The run is backward Euler, so
its last step solves M (T_N − T_{N−1}) / Δt + K T_N = f_N. The check solves K₂ T = f_N + s with quadratic elements, where
s = −ρc (T_N − T_{N−1}) / Δt is the heat the run stored over that step, linear inside each tetrahedron as the run has it.
The initial temperature counts among the given ones, so a part still warming is judged against its rise. The sentence
begins "at the last time only (t = … s; earlier times are not checked)". The result is unchanged, bit for bit.

- It judges the mesh, never the time step: s is the run's own discrete rate, and W-TIME-STEP speaks of the step. The
  mesh error gathered before the last step is inside s and is not seen. The rate comes from the coarse run itself, so
  the check sees less than the whole error of the last state: what it misses lies towards silence. With a large step
  s is small, and the check is the steady check of the last state.
- `W-SOURCE-RESOLUTION` is not made for this kind: it does not read a source per tetrahedron or per vertex.
- It is not made, and `I-HEAT-RESOLUTION-SKIPPED` says why, for a conductivity table, radiation or conductivity along
  material axes, with `check_resolution: false`, and for a source that a multiphysics coupling brings in. Above 90,000
  tetrahedra it leaves `W-CHECK-FAILED`. `mechanics.transient_thermoelastic3d`, which solves the same heat, does not
  make it.
- Judged on 160 random plates with fins, chips on plates and layer stacks (seed 140, 2027-01-02), against the same
  document and times on meshes refined twice and four times, at the last time: 0 of the 57 wrong runs of the judged
  sample (more than 5 % off) are silent, 20 of them still warming. An independent review's 45 documents, after the
  judging, held 2 silent of 18 wrong: a plate with fins 6.4 % high and a chip 5.1 % off. Of 20 runs more than 5 % off whose source was switched off for
  their last step, none is silent. Result arrays were the same bits in all 200.
- A warning on a run judged right is registered, not met: 1 of 38.
- A warning on a run judged within 1 % is registered, not met: 1 of 30.
- That run is a stack of thin layers heated in a 0.06 mm one. Its closed form puts an interface 6.5 % of the rise
  below the run, and the check's quadratic solve gives it; the meshes refined twice and four times still had one
  element through each thin layer and were off the same way (found after the judging).
- The cost is judged on the code as it lands, measured alone after a review found the last-step solve factored at every
  size: a median 15 % of the run, at most 112 MB, on that sample of at most about 3,000 tetrahedra. The first
  measurement, on the factored solve, gave a median of 15 % and a maximum of 1.82.
- The time limit of 1.5 times the run is registered, not met: 1.57 on a layer stack whose run takes 0.09 s.
- On a large mesh with few steps the check can take about five times the run: on layer stacks of 50,076 and 67,368
  tetrahedra with 4 steps it took 4.6 and 6.7 s beside runs of 1.07 and 1.45 s, with a peak memory of 402 and 492 MB
  against 204 and 231 MB. It adds at most 31 s to the default tests.

## Radiation

`radiation` takes the form of [`thermal.steady3d`](thermal_steady3d.md#keys), constants only, and
passes it to galerkin's [transient 3D radiation](../galerkin/thermal_radiation.md#transient-3d)
unchanged: every backward-Euler interval is solved by Newton's method on the exact tangent from
the previous state.

```json
"radiation": {"z1": {"emissivity": 0.8, "ambient_temperature": "250 K"},
              "left": {"emissivity": 0.4, "ambient_temperature": "320 K"}}
```

- A radiation name follows the same selector rules and refusals as a convection name, and is retagged
  the same way. One name in `convection` and `radiation` takes both on the same faces.
- An empty object is the same as an absent key: no face radiates and the result keeps its format.
- A nonempty `radiation` makes the result `thermal.transient3d-result-v3`: v2 plus the echoed
  `radiation` inputs, `outward_radiative_heat_rate` per interval (summary total and (S − 1, N) field),
  the radiative term in `outward_heat_rate`, `heat_rate_imbalance`, the gross rate D and
  `balance_equation`, and each radiation name in `outward_heat_rate_by_boundary`
  (ε σ (∫T⁴ dA − T_∞⁴ A) at the interval end, the face's linear interpolant integrated exactly).
- An interval whose Newton solve does not converge is refused with `E-DOMAIN` at `physics.<n>`,
  naming galerkin's reason and the iterations made.
- The emissivity and ambient temperature are constant. galerkin's time-dependent ambient
  (`callback(time)`) has no document form.
- Not taken by this kind (`E-KEY-UNKNOWN`): `natural_convection`. Not offered: a
  temperature-dependent conductivity together with radiation (galerkin refuses it in transient 3D),
  radiation exchanged between faces (`enclosure_radiation`, steady only), and radiation in
  `thermal.transient2d`. `simcase export` does not take its layout.

Refused, with code and path: radiation on a fixed-temperature name (`E-CONTRACT`, `… a radiation cannot
act on a fully prescribed-temperature face`), a name that selects no face (`E-SELECTION-UNKNOWN`), an
emissivity outside [0, 1] or an ambient temperature at or below 0 K (`E-DOMAIN`, at the value), and an
ambient temperature that is not a quantity (`E-UNIT-UNKNOWN`).

Checks fixed before measuring (`tests/simcase/test_thermal_transient3d_radiation.py`,
`tests/simcase/test_crosscheck_skfem_thermal_transient3d_radiation.py`; Linux x86-64, Python 3.12,
2026-12-15). The measured column is an observation; each gate is its threshold.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| S1 | E1 (extrude; radiation on `z1` and `left`, convection on `z1`) and card 1 (meshloom; radiation on `z1` and `x1`) through `simcase.run` against `build_thermal3d_mesh` + `solve_transient_heat_3d` called directly | temperature, radiative rate and Newton records bit for bit | the same, on both routes |
| S2 | six documents without `radiation` (E1, E1 with flux and convection only, E1 with `convection: {}`, card 1 with a window, card 1 with flux, convection and window, the Studio run-record fixture) against the base commit | `summary.json` (but its timing), every `fields.npz` array, `model.json` byte for byte | identical, all still v2 |
| S3 | a 1 cm cube, k = 1e6 W/(m K), ρc = 1e6 J/(m³ K), ε = 0.8 on all six faces to 300 K, 1000 K to the exact 500 K, against the implicit closed form t(T) with A/V = 6/side, 25, 50, 100 and 199 equal steps (a document holds at most 200 times) | end error ≤ 2e-3 of the drop at 199 steps; order ≥ 0.9 per pair, ln(e_a/e_b)/ln(b/a); first-order Richardson on the last pair (r = 199/100) ≤ 2e-4 | 1.525e-2, 7.744e-3, 3.904e-3, 1.970e-3 of the drop; orders 0.978, 0.988, 0.994; Richardson 1.7e-5 |
| S4 | E1 with the core source always on, 40 geometric steps to 1e7 s, against the `thermal.steady3d` document with the same boundaries | max \|T − T_steady\| / max T_steady ≤ 1e-8 | 3.7e-16 (1.1e-13 K) |
| S5 | E1 as in S1 | `relative_conservation_residual` ≤ 1e-10 on every interval | 5.5e-16 |
| S6 | two boxes (k 2 and 20 W/(m K)) on the meshloom route at 1 mm: fixed `x0`, radiation on `x1` and `y1`, convection on `x1`, a flux on `z0`, a source, five steps, against scikit-fem's own P1 forms and Newton loop on the same mesh | temperature and radiative-rate histories 1e-9 relative | 1.0e-14 and 3.9e-14 |
| S7 (reported) | a 4 mm cube, `left` fixed at 1000 K, radiation (0.9, 300 K) on `right` and `top`, 20 s, h = 1, 0.5, 0.25 mm with 10, 40, 160 steps (Δt ∝ h²) | none | stored heat at 20 s 118.018, 117.783, 117.722 J (order 1.96 from the three); temperature at (4, 4, 2) mm 827.608, 825.698, 825.237 K (order 2.05); radiated energy 21.598, 21.610, 21.606 J, not monotone (differences 1.1e-2 then −3.6e-3 J, 5e-4 relative), so no order is read from it |
| S8 | the refusals above, and `natural_convection` | a code and the value's path | as stated |

Added with the code, not pre-registered: the radiation names of `outward_heat_rate_by_boundary` add up
to the nodal radiative total within 1e-12; `radiation: {}` gives the run without the key.

## On an existing mesh

`simcase.solve_transient_thermal3d(doc, mesh, verbose=True)` solves a `thermal.transient3d`
document on `simcase.build_thermal3d_mesh(document)`'s result, or on that mesh read back by
`simcase.mesh3d_from_arrays`. The result is the one `simcase.run` returns, bit for bit, with no
mesh time. `run` is the mesh step followed by this same solve. A mesh of the other route is
refused (`E-CONTRACT`), as for [`solve_thermal3d`](thermal_steady3d.md#on-an-existing-mesh), and so is a mesh
of another body than the component's
([what is compared](thermal_steady3d.md#what-is-compared-with-the-document)).

## Results

`summary.json` has `result_format` `thermal.transient3d-result-v2` (v1 before shared edges were split;
v3 with a nonempty [`radiation`](#radiation)) and `field_layout`
`thermal3d-transient-p1-node-tet-regions-v1`. It carries the shared envelope of format 0.3
results, `mesh_route`, the regions (material, tetrahedra, volume), the materials, the mesh counts
and tags, and the echoed inputs. Its own keys:

| Key | Per | Meaning |
|---|---|---|
| `time` | time | `{"unit": "s", "values": [...]}`, the study times |
| `minimum_temperature`, `maximum_temperature` | time | K |
| `minimum_temperature_location`, `maximum_temperature_location` | time | `{"node", "position" (m), "regions"}`. The lowest node index wins a tie. `regions` lists, sorted, the regions of the tetrahedra holding the node, so a node on an interface names both |
| `stored_heat` | time | J, 1ᵀ M T with the consistent capacity matrix, zero at 0 K |
| `generated_heat_rate` | interval | W, from the source, positive into the body |
| `heat_storage_rate` | interval | W |
| `outward_heat_rate` | interval | W through the boundary: `outward_prescribed_heat_rate + outward_convective_heat_rate − Σ reaction` |
| `outward_heat_rate_by_boundary` | interval | `{name: W}` for each name of the condition maps: minus the reaction on a fixed name's nodes (names that share an edge split it as in [3D steady heat](thermal_steady3d.md#heat-rate-per-fixed-temperature-name)), −q A on a flux name, h(∫T dA − T_a A) on a convection name, ε σ (∫T⁴ dA − T_∞⁴ A) on a radiation name (a name in two maps adds both) |
| `outward_reaction_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | interval | W, the totals |
| `heat_rate_imbalance` | interval | W, the ledger residual: storage − generated − reaction + prescribed + convective |
| `relative_conservation_residual` | interval | \|imbalance\| over the run's largest gross heat rate D (below) |
| `largest_gross_heat_rate` | — | W, D (below) |
| `insulated` | — | the sorted exterior names with no condition |

Rates are sampled at the interval end, as galerkin samples them. The change in `stored_heat` over
an interval is its duration times `heat_storage_rate`.

**The relative residual.**
- D_k is the interval's gross heat rate: the sum over nodes of \|storage\| + \|generated\| +
  \|reaction\| + \|prescribed\| + \|convective\|. It is summed over nodes, not over boundaries,
  because flows of opposite sign inside one face would cancel in a boundary's total.
- The key is \|imbalance_k\| / D, where D = max_k D_k is the run's largest gross heat rate, reported
  as `largest_gross_heat_rate` (W). It is 0 on every interval when D is 0, because then every term,
  and so the imbalance, is 0. A D that is not finite (rates near the limits of a double, which no
  document reaches) is refused with a `ValueError`.
- On a correct solve the imbalance is the rounding of the conduction terms, about 1e-14 to 3e-14 W on
  card 1 whatever the steps. A body held by convection only is the exception since galerkin splits each
  interval's increment by region (2026-12-06): the settling run below reads 1e-19 to 4e-16 W, and its
  largest key no longer grows with the step (5.1e-15, 7.2e-15, 1.1e-13, 1.1e-14 and 5.9e-12 on its five
  test grids on CI's Linux runner). D depends on the study times: the settling run below has D = 7.73e-2 W
  with a 1 ms first step and 8.10e-5 W with 100 s steps.
- Measured on card 1 with the test study times (Linux x86-64, Python 3.12.3, default kernels,
  2026-12-01), all at most 1e-9:
  - a body settling at 400 K from 300 K through convection on `z1`, 60 times to 200 s: 3.2e-13 (5.1e-15
    since 2026-12-06, above);
  - a wall between convection ambients of 300 K on `z0` and 400 K on `z1`: 1.5e-13;
  - a flux of +1e3 W/m² on `z1` and −1e3 W/m² on `z0`: 3.1e-15 on card 1 and 1.1e-14 on the
    extrude stack;
  - the insulated card with its source on from 0.25 to 1 s: 1.3e-12, its largest, on 0.75–1 s with
    the source on; 8.2e-13 and 7.0e-13 after the window;
  - a 1 ms pulse, then cooling back to the ambient by 20 s: 4.3e-15 on the pulse interval and at
    most 2.7e-15 while cooling.
- A storage error of 1 % of the run's largest generated rate reads 5.0e-3 whether its interval has
  flow or not.
- An idle convection entry (h = 0) leaves the key's bytes unchanged.
- The solve's own check is galerkin's free residual, which every interval must pass. No threshold is
  applied to this key: it is reported, not checked.

**What the run-level scale hides.**
- A correct run reads larger with long steps or slow heating, because D falls while the imbalance
  stays at rounding. The settling body on five grids (the same
  machine and date):

  | Study times | D (W) | Largest key |
  |---|---|---|
  | 60 intervals to 200 s | 7.73e-2 | 3.2e-13 |
  | 2 intervals to 200 s | 8.10e-5 | 3.5e-10 |
  | 2 intervals to 2000 s | 8.11e-6 | 1.4e-9 |
  | 2 intervals to 20000 s | 8.11e-7 | 2.6e-8 |
  | 1 interval to 100000 s | 8.11e-8 | 4.0e-7 |

  The insulated card heated uniformly by 3 K from 0.25 s to 10,000 s (times 0, 0.25, 0.75, 1, 1.5, 2
  and 10,000 s) reads 4.4e-8, with max \|T − T_exact\| = 2.7e-7 K. These values move with the BLAS
  kernel. With OpenBLAS's Haswell or Zen kernels the last row reads 3.2e-7 (2026-12-01).
- An interval whose own flows are small is measured against the run's largest flow, so a large
  relative error of that interval can read small. On the cooling run, the first interval whose gross
  rate is at most 1e-6 of D is interval 30 (1.489 to 1.885 s, D_k / D = 2.77e-7). There, an error of
  1 % of that interval's own gross rate reads 2.77e-9.
- So the key checks the run's balance at the scale of its largest flows, not each interval's own
  accuracy. To judge an interval on its own, read `heat_rate_imbalance` (W) against its boundary rates
  in `outward_heat_rate_by_boundary`.

`fields.npz` holds:

| Array | Shape | Unit | Location |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | nodes |
| `tetrahedra` | (T, 4) | — | tetrahedron connectivity |
| `tetrahedron_regions` | (T,) | — | index into `region_names` |
| `time` | (S,) | s | study times |
| `temperature` | (S, N) | K | nodes |
| `stored_heat` | (S,) | J | domain |
| `generated_heat_rate`, `reaction_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate`, `heat_storage_rate`, `residual_heat_rate` | (S − 1, N) | W | nodes, per interval |
| `prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | prescribed nodes |
| `outward_radiative_heat_rate` | (S − 1, N) | W | nodes, per interval; with `radiation` only |

`results.save_fields: false` saves no `fields.npz`. `simcase export` does not take this layout yet.

## Validation

Measured on Linux (2026-11-29), `tests/simcase/test_thermal_transient3d.py` (pull requests) and
`tests/simcase/test_thermal_transient3d_main.py` (main pushes and manual dispatch, job
`geometry3d-full`). That file also checks its reference on every run: the series with the source
always on tends to the exact steady profile Q z (L − z)/(2k), within 1e-9 of its peak. Card 1 is the Studio card document "Via in a layer stack (3D heat)" at
40 µm without its via mesh control, as the test loads it (1,551 nodes, 6,774 tetrahedra on the meshloom route). The test adds capacities of
1.66e6 (Si), 1.75e6 (SiO2) and 3.45e6 (Cu) J/(m³ K). The measured column is an observation on Linux
x86-64 with the pinned environment (2026-11-29); each check's gate is its threshold.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| TH1 | E1 (three slab layers, extrude) and card 1 (meshloom) through `simcase.run` against `build_thermal3d_mesh` + `solve_transient_heat_3d` called directly, and through `solve_transient_thermal3d` on the `mesh3d_from_arrays` read-back | the same SHA-256 of nodes, tetrahedra, temperature (S × N) and stored heat | the same, on both routes and on the read-back |
| TH2 | card 1, every face insulated, Q_r = 4 K/s × C_r on 0.25–1 s, times 0, 0.25, 0.75, 1, 1.5, 2 s, against the exact uniform rise | max \|T − T_exact\| ≤ 1e-10 K; stored-heat increments ≤ 1e-9 relative | 6.8e-12 K; 2.6e-12 |
| TH3 (main) | the bar above, h = 0.05, 0.025, 0.0125 m, Δt = 1/16 s to 7 s, against the Fourier series of [the heater pulse](../galerkin/transient_heater_3d.md#independent-slab-solution) | full-history error ≤ 6 % of the peak at 0.0125 m (gated), and decreasing | 2.3955 %, 0.4508 %, 0.7437 %: the 6 % clause passes; the decreasing clause **failed** on the first measurement and stays recorded as failed |
| TH3t (main) | the bar at h = 0.0125 m with the pulse on 0.5–2.5 s, on [0, 3.5] s at Δt = 1/8, 1/16, 1/32 s (29, 57, 113 times), against the same series | the full-history error decreases with Δt; observed order from 1/16 to 1/32 s ≥ 0.8 | 1.6599 %, 0.7437 %, 0.2778 % of the peak; order 1.42 |
| TH4 | card 1, source always on, 200 geometric times to 10 s, against `thermal.steady3d` on the same document | max \|T(10 s) − T_steady\| ≤ 1e-6 K (reasoned, not measured) | 3.3e-12 K (T_steady up to 1127.33 K) |
| TH5 | every interval of card 1 (fixed `z0`, a flux on `x0`, convection on `z1`, a window) and of the bar at 0.025 m | \|ΔH − Δt Σ(generated + reaction − outward)\| ≤ 1e-9 Δt Σ\|terms\| | 8.9e-13 and 5.5e-12; the bar's 16 intervals before the window have no flow and a zero defect |
| NK1 | card 1, a flux of 1e6 W/m² or convection (1e4 W/(m² K), 400 K) on `domain.z1` and on a selection of it, against the same document on `z1` | the same SHA-256 of nodes, tetrahedra, temperature and stored heat; equal boundary rates | the same, in all four cases |
| NK2 | no plain tag: `via.top` of card 2 (builder) and `tz.right` of a trapezoid extrude in a void background (meshloom), otherwise insulated, no source. A flux q against H(t) − H(0) = q A t, A the summed area of the exterior triangles found from the geometry. Convection from 300 K to 400 K at k = 1e4 W/(m K) against the lumped backward-Euler history | flux: 1e-9 relative. Convection: max \|T − T_lumped\| ≤ (h L / k)(T_a − T_0), L the domain diagonal | flux 4.3e-15 and 8.1e-14; convection 2.2e-3 K (bound 3.0e-2 K) and 1.1e-2 K (bound 1.4e-1 K) |
| NK3 | four names on faces that a fixed temperature or another name holds; one name in both maps | the code, path and words; the both-maps run equals the same run on `z1` | as stated |
| TH8 | the six refusals above | the words, code and path | as stated; the size refusal is checked before solving on the bar at 2.1 mm (105,633 nodes) |
| `I-STEP-SIZES` | times `linspace(0, 1, 11)` and i/16 s; a cycle of 0.02, 0.035 and 0.05 s (99 steps); [0, 1/16, 2/16, 4/16] s; 0 and 49 geometric times from 1e-3 to 4 s | none, none; then exactly one diagnostic whose counts equal galerkin's plan: (3, 3, 3), (2, 2, 2), (49, 49, 4); a run of the cycle factors 3 times | as stated |

TH3's "decreasing" clause failed on its first measurement, and it stays recorded as failed
(2026-11-29; TH3t was fixed before measuring). The test prints the three
values and gates only the 6 % clause, which holds at 0.74 %. At Δt = 1/16 s the backward-Euler lag
leaves about 0.7 % at switch-off. At 0.025 m the opposite-signed spatial error partly cancels it.
A fixed time step in a space-refinement check cannot separate the two. Spatial convergence rests on TH1
(the kind equals galerkin bit for bit) and on galerkin's own
[heater-pulse gate](../galerkin/transient_heater_3d.md#independent-slab-solution).

TH3t was registered after TH3 and moved the pulse to 0.5–2.5 s, so that no step size had been
measured on it. The bar starts at rest, and 0.5 s is a whole number of steps at every Δt in the set.
The discrete and the exact solutions therefore only shift in time, so TH3t's 1/16 s value equals
TH3's 0.0125 m value (0.7437 %). Its 1/8 and 1/32 s values had not been seen before the run.

## What an accepted result guarantees

Before a result is returned, `simcase.transient_checks.check_transient_result` refuses it when
1. a solved temperature is not finite (`E-CONTRACT` at `physics.<n>`);
2. a solved temperature is at or below 0 K (`E-TEMPERATURE-NONPOSITIVE` at `physics.<n>`);
3. an interval's energy imbalance makes a temperature-level error above 1e-6 of the run's largest
   temperature (`E-CONTRACT` at `study.time`, naming the interval, the error and the limit in K).

The level error of interval k is e_k = |imbalance_k| / S_k (K): the uniform shift of every free node
that the interval's imbalance would pay for. S_k is the heat rate that raises every free node by 1 K
over the interval, free capacity / Δt_k + convection among free nodes + conduction to fixed nodes,
from `galerkin.transient_heat3d.uniform_shift_terms`. With no heat sink S_k is the capacity over the
step, so a long step's imbalance weighs heavily. A fixed temperature or a convection face holds the
level, so S_k stays at least their conductance. The reported keys and the result format do not change.

Measured e/T_max (Linux x86-64, 2026-12-01; default kernels, with OpenBLAS's Haswell kernel in brackets),
the heater bar insulated but for 1e3 W/m² into `z0`, one interval [0, t]:

| t | no heat sink | relative error of the stored heat | with convection on `z1` (h = 20 W/(m² K)) |
|---|---|---|---|
| 1e3 s | 1.3e-12 (8.1e-14) | 1.4e-12 | 4.2e-15 |
| 1e6 s | 1.2e-9 (5.0e-10) | 1.2e-9 | 6.6e-15 |
| 1e9 s | 9.4e-7 (9.3e-7) | 9.4e-7 | 0 |
| 1e12 s | 1.0e-3 (2.4e-3), refused | 1.0e-3 | 2.5e-15 |
| 1e13 s | 3.8e-2 (2.9e-2), refused | 4.0e-2 | 9.6e-15 |
| 1e15 s | refused (below 0 K, or 0.92 with Haswell) | 1.8 | 5.2e-15 |

Without a heat sink the measure equals the relative error of the stored heat over one interval, so
each interval of an accepted result has lost at most about 1e-6 of the level in this way; the losses
of the intervals add. Measured on Linux x86-64, Python 3.12.3, 2026-12-01: the heater bar (h =
0.025 m) with no source, 1e3 W/m² into `z0` and out of `z1` and no heat sink, over 199 intervals of
1e10 s, is accepted with a largest e/T_max of 9.6e-7 per interval, while its mean temperature has
moved 0.0116 K from the exact 300 K, 3.3e-5 of T_max (350.0 K). With OpenBLAS's Haswell kernel the same
run is refused at the interval from 1.48e12 s to 1.49e12 s. Over the 52 results of `test_thermal_transient3d.py` and
`test_thermal_transient3d_main.py` (Linux x86-64, Python 3.12.3, 2026-12-01) the largest value is
9.4e-13 with the default kernels and with numpy's baseline, and 1.9e-12 with OpenBLAS's Haswell
kernel. The long intervals of `test_transient_checks.py`, chosen to approach the bound, reach 1.2e-9
(5.0e-10 with Haswell). Known gap: the measure sees only a uniform shift. A part of the body weakly tied to the
sink or to the fixed temperatures can lose more than it shows, so this is a guard against the lost
level, not an accuracy guarantee.

## Limitations

- **The samples with layers used a reference refined by element size**, which can leave one element through a thin
  layer. Re-read afterwards against a one-dimensional solution, 4 of the 85 one-dimensional stacks of the earlier
  samples changed class, none to a silent wrong run. The 32 of the transient sample gave 10 wrong, all warned, and 20
  right, none warned. 39 stacks held or cooled on a side are not one-dimensional and were not re-read.
- Bodies that meet along an edge or at a point only let heat through that depends on the mesh; `W-CONTACT-WITHOUT-AREA`
  [tells of it](thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point), once for the run.
- A refusal of the solve quotes galerkin's sentence as galerkin gives it. That sentence may name
  the solver's arguments and regions rather than the document's paths and materials (for example
  `electrical_conductivity['background']` for the material of the component's background).
- **The balance check guards the temperature level, per interval, not every change.** It refuses
  when an interval's energy imbalance equals a uniform temperature error above 1e-6 of the run's
  largest temperature. A change smaller than that is not seen. Observed on Linux x86-64, 2026-12-01
  (default kernels and OpenBLAS's Haswell kernel alike): the heater bar insulated all round, heated by
  1000 W/m³ (an exact rise of 1 K/s), with a thermal conductivity of 1e300 W/(m K) and one interval of
  1e-9 s, returns 300 K where the exact answer is 300.000000001 K. This happens when the capacity
  term over the interval is below the rounding of the conductance term and the body has no fixed
  temperature or convection. The same body over 0.5 s loses its 0.5 K rise and is refused. Errors
  below the bound in each interval can also add up over many intervals.
- **A long interval with no heat sink loses digits of the temperature level.** With no fixed
  temperature and no convection, nothing holds the level, and one backward-Euler interval far longer
  than the time the body takes to store heat solves a nearly singular system. Measured on the heater
  bar (0.05 × 0.05 × 0.2 m, k = 2 W/(m K), C = 1000 J/(m³ K), storage time L²C/k = 20 s), insulated but
  for 1e3 W/m² into `z0`, one interval [0, t], Linux x86-64, 2026-11-29: the relative error of the
  stored heat is 1.4e-12 at t = 1e3 s, 1.2e-9 at 1e6 s, 9.4e-7 at 1e9 s, 1.0e-3 at 1e12 s and 4.0e-2
  at 1e13 s. At 1e15 s the level is lost: the default kernels return about -3.8e15 K and OpenBLAS's
  Haswell kernel about +6.0e16 K. A level error above 1e-6 of the largest temperature is refused (see
  [What an accepted result guarantees](#what-an-accepted-result-guarantees)); below it, up to about
  that fraction is lost unreported. With convection on `z1` the same intervals are correct to rounding.
- **A part weakly tied to the fixed temperature or the heat sink can lose more than the check shows.**
  The check sees a uniform shift of every free node only. Measured on Linux x86-64, Python 3.12.3,
  2026-12-01: three layers in a 0.05 m square, 0.1 m (k = 400 W/(m K), C = 1e6 J/(m³ K)), 0.1 m
  (k = 4e-6 W/(m K), C = 1e3 J/(m³ K)) and 0.1 m as the first, h = 0.025 m, `z0` held at 300 K,
  1e3 W/m³ throughout, one interval of 1e12 s. It is accepted at e/T_max = 3.6e-15, while the solved
  temperature differs from the exact solution of that backward-Euler step by 5.1e-7 of T_max
  (4.4e-7 with OpenBLAS's Haswell kernel). With the middle layer at k = 4e-10 W/(m K) over 1 mm the
  difference is 1.6e-5 of T_max (7.1e-6). No other measure is applied.
- **One fixed-temperature value per document in v1.** galerkin requires the initial temperature
  to equal every fixed temperature at t = 0, and the initial temperature is uniform. So every
  `prescribed_temperature` in a document has the same value.
- **No heat-flux history.** galerkin's transient 3D solver returns temperatures and nodal heat
  rates, not the flux in each tetrahedron, so `fields.npz` has no `heat_flux`.
- **Too short a step.** A step too short for heat to cross an element gives temperatures below or above every given one; the
  run warns `W-TRANSIENT-OVERSHOOT` ([2D page](thermal_transient2d.md#boundary-samples-and-initial-agreement)).
- **Too long a step.** The run estimates its time error from neighbouring steps and warns `W-TIME-STEP` above 2.5 % of the
  temperature range ([2D page](thermal_transient2d.md#time-error-of-long-steps)).
- **Uniform initial temperature only.** There is no affine or nodal initial field.
- **One factorization per step size.** galerkin factors each distinct step size, counting sizes
  that differ only by rounding as one, and holds a bounded number of factorizations at a time.
  `linspace` times are one step size; geometric times are as many sizes as steps. `I-STEP-SIZES`
  reports the counts. Observed on 2026-12-01 on one machine (Linux x86_64, Intel Xeon at 2.10 GHz,
  Python 3.12.3, one BLAS thread): card 1 with 200 geometric times (TH4: 1,551 nodes, 199 step
  sizes, 199 factorizations, at most 4 held) peaked at 130.1 MiB RSS, 31.6 MiB above the process
  before the run. Memory and time are not asserted by any test and vary by machine.
- Fixed temperatures, fluxes, convection and properties are constant in time; the source switches
  once, on its window. Radiation to the surroundings only ([radiation](#radiation)); no radiation
  between faces and no natural convection. A current heats it, and it feeds a thermal stress, in a
  [transient study of a multiphysics document](multiphysics_document.md#a-current-switched-on-and-off). `simcase export` refuses its layout as unsupported.
