# Phase change in 3D (`thermal.phase_change3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_phase_change3d.md)

**At a glance**

- **What it does:** runs [galerkin's 3D enthalpy-method phase change](../galerkin/phase_change3d.md) from a format 0.3
  document with one `3d` component. Each region is a melting material (solid and liquid k and c, a volumetric latent
  heat, a melting temperature or a mushy range) or an inert solid. The results are temperature, liquid fraction and
  enthalpy at the nodes, the heat flux per tetrahedron, the engine's heat rates, the stored heat and, per region, its
  latent and sensible parts and the melted volume.
- **Geometry and boundaries:** those of [`thermal.transient3d`](thermal_transient3d.md): the `meshine.extrude` route
  for a lone slab `layers` component, otherwise `build_mesh3d`, and the same boundary names.
- **Headless:** Python and the CLI. Studio refuses the document with *Studio unsupported: thermal.phase_change3d is
  headless Python/CLI only*.
- **Limits:** P1 only; constant flux, convection, radiation and source; the engine is validated only on `box_mesh`
  and mapped-octant meshes; its heavy tier has not been run ([Limitations](#limitations)).

```json
{"openphysics": "0.3", "name": "k1_core_in_block",
 "geometry": {"version": 1, "components": {"c": {"dimension": "3d", "length_unit": "mm",
   "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
   "background": {"material": "block"},
   "features": [{"name": "core", "type": "box", "xmin": 3, "xmax": 7, "ymin": 3, "ymax": 7, "zmin": 3, "zmax": 7,
                 "material": "pcm"}]}}},
 "materials": {
   "block": {"thermal_conductivity": "20 W/(m K)", "volumetric_heat_capacity": "2.4e6 J/(m^3 K)"},
   "pcm": {"source": "illustrative values for the test (not a material)", "phase_change": {
     "solid": {"thermal_conductivity": "0.4 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"},
     "liquid": {"thermal_conductivity": "0.2 W/(m K)", "volumetric_heat_capacity": "2.2e6 J/(m^3 K)"},
     "volumetric_latent_heat": "1.5e8 J/m^3", "melting_temperature": "310 K"}}},
 "physics": {"pc": {"type": "thermal.phase_change3d",
   "initial_temperature": {"background": "305 K", "core": "300 K"},
   "prescribed_temperature": {"x0": {"unit": "K", "values": [305.0, 308.25, 312.0, 316.25, 321.0, 326.25, 332.0,
                                                              338.25, 345.0, 352.25, 360.0]}},
   "convection": {"x1": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "290 K"}},
   "radiation": {"z1": {"emissivity": 0.8, "ambient_temperature": "280 K"}},
   "inward_heat_flux": {"y0": "2e4 W/m^2"},
   "heat_source_density": "2e5 W/m^3"}},
 "study": {"type": "transient", "time": {"unit": "s", "values": [0, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200]}},
 "mesh": {"element_size": "2 mm"}}
```

This is K1 of the [validation](#validation): a melting core in an inert block, on the `build_mesh3d` route (369
nodes, 1,260 tetrahedra), with a wall temperature per study time, convection, radiation, a flux and a source. It runs
in about a second on one thread (`python -m simcase run k1.json`).

```python
from simcase import Document, run
result = run(Document.load("k1.json"))
a = result.arrays()                 # the fields.npz arrays: a["temperature"] (Nt, N) K, a["melted_volume"] (Nt, R) m^3
result.save("out/")                 # summary.json, fields.npz, model.json, log.txt
```

## Document

| Key | Contract |
|---|---|
| `geometry` | One version 1 `3d` component, as [`thermal.transient3d`](thermal_transient3d.md#keys) takes it: a lone slab `layers` feature takes `meshine.extrude` (tags `left`, `right`, `bottom`, `top`, `z0`, `z1`); any other component takes `build_mesh3d` (tags `x0`–`z1`, part names, feature ids and selections). A `2d` or axisymmetric component is refused (*is three-dimensional: give one 3d component*). |
| `mesh.element_size` | Required. `mesh.element_order` 2 is refused: the engine is P1. |
| `materials.<m>` | Each region's material is a **phase-change record** (`phase_change` with `solid` and `liquid` k and c, `volumetric_latent_heat` ≥ 0 and either `melting_temperature` or `solidus_temperature` < `liquidus_temperature`, and the record's `source`), as [`thermal.phase_change2d`](thermal_phase_change2d.md#document) takes it, or an **inert record** (`thermal_conductivity`, a constant or a [temperature table](thermal_conductivity_table.md), and `volumetric_heat_capacity`). The record is handed to the engine as the 2D region form's material. |
| `physics.<n>.initial_temperature` | A uniform K, or `{region: K}` naming every region. With one value per region each node starts at the mixture enthalpy of its regions' own values, as the engine takes it. |
| `physics.<n>.prescribed_temperature` | `{boundary: value}`: a constant, or one value per study time (`{"unit": "K", "values": [...]}`). The engine asks for it at the study times only; at any other time the kind's callback raises. |
| `physics.<n>.inward_heat_flux`, `convection`, `radiation` | Constants per boundary, as `thermal.transient3d` takes them (`radiation`: `emissivity` in [0, 1], `ambient_temperature` > 0 K). Every other exterior face is insulated. |
| `physics.<n>.heat_source_density` | One constant W/m³. |
| `physics.<n>.mass` | `"lumped"` (default) or `"consistent"`; consistent only without latent heat and without a melting range in every region. |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, at most 200 times (`MAXIMUM_TIMES`). Every time is stored. |

The engine's `preconditioner`, `monitor` and `stored_steps` are not exposed: the engine's defaults are used.

**Refused**, each as a `DocumentError` with a path and a code:

- by name, before the slots (`E-CONTRACT`): `heat_source_window`, `natural_convection` and `enclosure_radiation`; an
  `initial_temperature` with a `type`; a `2d` or axisymmetric component; `thermal_conductivity` or
  `volumetric_heat_capacity` on the entry; `heat_source_density` as an object (*one constant*); `results.plots: true`;
  `mesh.element_order` 2. A format other than 0.3 is `E-FORMAT`.
- by value, before meshing (`E-CONTRACT` unless the shared reader refuses first): a phase-change record with neither
  or both melting forms, or `solidus_temperature` ≥ `liquidus_temperature`; a region material of neither form, or
  missing a property (in `thermal.transient3d`'s words); `mass: "consistent"` with latent heat or a melting range
  (at `physics.<n>.mass`); a prescribed value equal to an isothermal melting temperature (at that boundary); an
  `initial_temperature` by region naming an unknown region or missing one; more than 200 times. The reader's
  quantity ranges refuse a negative `volumetric_latent_heat`, an `emissivity` outside [0, 1] and an ambient or initial
  temperature at or below 0 K first, with `E-DOMAIN`.
- after meshing, before the solve (`E-CONTRACT`): a boundary name that selects no face; more than 20,000,000 saved
  values, counted as times × (nodes + 3 × tetrahedra) (the temperature history and the heat flux); a temperature at or
  below 0 K on a radiating node. Any other `ValueError` of the engine (an interior prescribed node, a temperature
  leaving a k(T) table) is `E-CONTRACT` at `physics.<n>`, the engine's text kept.
- during the solve: a step that does not converge (`PhaseChange3DConvergenceError`) is `E-SOLVE` at `study.time`,
  naming the time index, the time and the engine's reason.

## Results

`thermal.phase_change3d-result-v1`, layout `thermal-phase-change3d-p1-node-tet-regions-v1`, saved as `summary.json`,
`fields.npz`, `model.json` and `log.txt`.

- Structure: `node_coordinates` (N, 3) m, `tetrahedra`, `tetrahedron_regions` (in the summary's `mesh.regions`
  order) and `time`.
- At every time: `temperature`, `liquid_fraction` and `volumetric_enthalpy` at the nodes; `heat_flux` (Nt, T, 3) W/m²
  at the tetrahedron centroids, the engine's `heat_flux(i)`.
- Nodal step rates (Nt − 1, N) W: `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate`,
  `heat_storage_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate` and
  `outward_radiative_heat_rate` (zero without radiation).
- Per step: `heat_rate_imbalance` (the engine's `heat_imbalance`) = Σ storage − Σ generated − Σ reaction + Σ outward
  prescribed + Σ outward convective + Σ outward radiative, and `heat_rate_magnitude`, the sum of the absolute nodal
  values of those six rates; `iteration_count`, `linear_iterations` and `inexact_directions`.
- Per time: `stored_heat` J. Per time and region (Nt, R): `latent_heat` = Σᵢ wᵢʳ L_r f_r,ᵢ (wʳ the lumped nodal
  volumes V/4 of region r's tetrahedra), `sensible_heat` = the region's stored heat minus that, and `melted_volume`
  = Σᵢ wᵢʳ f_r,ᵢ m³ (0 for an inert region). Their sum over regions is `stored_heat`.
- The enthalpy datum is the engine's: H = 0 at a melting region's solidus (its melting temperature when
  isothermal), solid, and at an inert region's own initial temperature.
- The summary gives the region table (material, `phase_change` or `inert`, volume, the last time's latent and
  sensible heat and melted volume), the per-step totals, the balance equation and the latent and melted definitions
  in words, and `insulated`, the boundaries without a condition.

**Warnings and notes.**

- `W-PHASE-STEP`, as in the 2D kind: more than `PHASE_STEP_SHARE` = 0.05 of the melting regions' nodes go from fully
  solid to fully liquid, or back, within one step. Exactly 0.05 gives no warning.
- `W-PHASE-INEXACT`: some step took an inexact Newton direction (an iterative solve that was not accepted, above the
  engine's `DIRECT_FALLBACK_NODES` free nodes). It names the count and the steps.
- `I-DEFAULT-BOUNDARY` for each insulated boundary and `I-STEP-SIZES` for more than one step size, as
  `thermal.transient3d` gives them.

## Validation

Criteria registered before the kind's code, with one amendment, on 2026-12-24; tests in
`tests/simcase/test_phase_change3d_kind.py`. Linux, Python 3.12, one thread, OpenBLAS SkylakeX and Haswell: a
criterion is met only when it is met under both. The two kernels give the same verdicts; where the measured values
differ, both are given (SkylakeX first).

| Criterion | Case | Threshold | Measured | Verdict |
|---|---|---|---|---|
| K1 identity | the document above, and the same block and core both inert with `mass: "consistent"`, against `solve_phase_change_heat_3d` on the same nodes and tetrahedra with faces found from the planes | every array bit for bit | 24 arrays equal in both runs | met |
| K2 (a), (b), (c) | insulated 10 mm box, extrude route, 39 nodes, Q = 1e5 W/m³, 290 K to liquid in 40 steps; isothermal and 1 K range | stored heat gained ≤ 1e-11 of V Q t; start ≤ 1e-12; mean T ≤ 1e-9 K of the inverse graph | 1.0e-15; 5.3e-16; 0 and 1.7e-13 K | met |
| K2 latent + sensible | as K2 | = stored, rel ≤ 1e-12 | 0 | met |
| K2 liquid fraction, 1 K range | as K2 | mean f within 1e-9 of f(H̄) | 0 | met |
| K2 liquid fraction, isothermal | as K2 | mean f within 1e-9 of f(H̄) | 0.179 and 0.333 at t = 1200 s, where H̄ = L exactly | **registered, not met** (see Limitations) |
| K3 (a) | two-phase Neumann bar 0.1 × 0.005 × 0.005 m, extrude route, n = 64 (1,625 nodes, 6,144 tetrahedra), 151 times; λ = 0.446973 by brentq; semi-infinite share 3.4e-10 | e_s ≤ 3e-2 at 275, 488.9, 763.9 and 1100 s | 1.27e-2 | met |
| K3 (b) | as (a), n = 128 | e_s ≤ 1.5e-2 | refused before the solve: 151 × (10,449 + 3 × 49,152) = 23,843,655 saved values, over the 20,000,000 limit | **registered, not met**: not runnable |
| K3 (c) | as (b) | temperature L2 at 1100 s ≤ 1e-2 of (T_w − T_m) | refused, as (b) | **registered, not met**: not runnable |
| K3 (e) | (a) and (b) | e_s(128) < e_s(64) | refused, as (b) | **registered, not met**: not runnable |
| K3 (f) | the bar as a box on the `build_mesh3d` route, 1.5625 mm (1,862 nodes, 5,924 tetrahedra) | e_s ≤ 3e-2 | 1.02e-2 | met |
| K4 (i), (ii), cumulative | K1, K2 (both) and K3 (a), from the saved rates | (i) ≤ 1e-12, (ii) ≤ 1e-10 of `heat_rate_magnitude` per step; cumulative ≤ 1e-10 | at most 2.5e-17; 2.3e-13; 6.3e-14 | met |
| K5 regions | K1 | inert latent heat and melted volume 0, f = 0 at inert-only nodes; Σ_r (latent + sensible) = stored and region volumes ≤ 1e-12 | 0, 0, 0; 9.9e-17 and 2.0e-16; 0 | met |
| K6 saved files | K1 through `python -m simcase run` | the four files; `fields.npz` = the result bit for bit; every array a registry quantity or structural | met | met |
| K7 refusals | each item of "Refused"; the engine's interior-node and table refusals; a one-iteration cap | path and code; `E-CONTRACT` at the entry; `E-SOLVE` with the time index | met (the codes as listed above) | met |
| K8 warnings | a one-step melt; K3 (a); 4, 5 and 6 of 100 nodes flipping; inexact directions forced; K1's insulated faces | `W-PHASE-STEP` there and not in K3 (a), share > 0.05; `W-PHASE-INEXACT` only when forced; `I-DEFAULT-BOUNDARY` on y1 and z0 | met | met |
| K9 repository | the slot table, the units and registry tests, the rules and preflight checks | pass | pass | met |

**K3 (b), (c) and (e) post hoc.** With the value limit lifted in a scratch run (not a test), the n = 128 bar gives
e_s = 9.45e-3, a temperature L2 of 2.22e-3 of (T_w − T_m), and e_s(128) < e_s(64) = 1.27e-2, on both kernels, in
about 70 s on one thread. These numbers are reported only: the registered limit counts the heat flux, so the
registered case is over it.

**Injections.** Each was put into the kind once, by hand, and the whole fast tier run:

| # | Injected error | Registered | Failed under it |
|---|---|---|---|
| 1 | solid and liquid k swapped | K3 (a), K1 | K1, K3 (a) |
| 2 | latent heat divided by a density of 1000 | K2, K1 | K1, K2, K3 (a) |
| 3 | per-time wall values shifted by one study time | K1 | K1 |
| 4 | convection ambient taken from the initial temperature | K1, K4 | K1 (K4 not) |
| 5 | radiation faces dropped | K1, K4 | K1 (K4 not) |
| 6 | region order of the per-region arrays reversed | K5 | K5, K1 |
| 7 | `heat_flux` sign flipped | K1 | K1 |
| 8 | outward radiative rate left out of the saved rates | K4 | K4, K1 |
| 9 | `W-PHASE-STEP` share at 0.5 | K8 | K8 |
| 10 | `mass: "consistent"` passed as lumped | K1 (consistent run) | K1 (consistent run) |
| 11 | time 0 dropped from the nodal fields | K6, K2 | K6, K2, K1 |
| 12 | per-region initial temperature given to the other region | K1 | K1, K4, K5, K6 |
| 13 | the convergence error caught as a plain `ValueError` | K7 | K7 |
| 14 | the time and value limits off by one | K7 | K7 |
| 15 | `W-PHASE-INEXACT` never raised | K8 | K8 |
| 16 | `heat_flux` left out of the value count | K7 | K7 |

Injections 4 and 5 change the inputs, not the balance of the saved rates, so K4 still holds; K1 catches both.

## Limitations

- The engine is validated only on `box_mesh` and mapped-octant meshes ([its limitations](../galerkin/phase_change3d.md#limitations)).
  K3 (f) is this kind's one check on an unstructured `build_mesh3d` mesh.
- The engine's own gates include items it records as **registered, not met** (G1 and injection (d) among them, see
  [its gates](../galerkin/phase_change3d.md#gates)), and its heavy tier (meshes of 74,000 to 1,000,000 nodes) has
  [not been run yet](../galerkin/phase_change3d.md#not-run-yet).
- **Registered, not met: K2's liquid fraction in the isothermal box.** At t = 1200 s the mean enthalpy is exactly
  the latent heat. Some nodes (7 of 39 with SkylakeX, 13 with Haswell) end the step 1.5e-8 J/m³ above the plateau;
  their temperature rounds to the melting temperature, and the engine then reports their liquid fraction as 0 instead
  of 1, so the mean is off by 0.179 and 0.333. Their enthalpy, temperature and stored heat are right (K2 (a)–(c)
  met), and so is every other time.
- The value limit counts the heat flux: at 151 times a mesh holds at most about 132,000 values per time
  (nodes + 3 × tetrahedra), so K3's n = 128 bar is refused.
- One temperature per node at an interface; constant flux, convection, radiation and source; one source for the whole
  body; no natural convection in the melt, density change or supercooling; no Studio page.
