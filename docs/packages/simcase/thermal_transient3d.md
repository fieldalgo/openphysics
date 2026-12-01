# Transient heat on a 3D component (`thermal.transient3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_transient3d.md)

[Documentation home](../../README.md)

`thermal.transient3d` solves transient heat conduction, C ∂T/∂t − ∇·(k∇T) = Q, on one `3d`
component of a version 1 geometry block ([geometry document](geometry_document.md)), in format
0.3 documents. It meshes the component on the routes of
[`thermal.steady3d`](thermal_steady3d.md) and resolves boundary names by the same selector
rules. It then solves with `galerkin.transient_heat3d.solve_transient_heat_3d`
([transient heat in 3D](../galerkin/transient_heat3d.md)), which uses P1 tetrahedra, a consistent
heat capacity and backward Euler. The kind is headless; Studio does not open it yet.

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
| `materials.<m>.thermal_conductivity` | required for every meshed region's material, W/(m K) |
| `materials.<m>.volumetric_heat_capacity` | required for every meshed region's material, J/(m³ K) |
| `physics.<name>.initial_temperature` | required; one temperature for every node, such as `"300 K"` |
| `physics.<name>.prescribed_temperature` | `{boundary name: temperature}`, constant in time; it must equal `initial_temperature`. Default `{}` |
| `physics.<name>.heat_source_density` | one value, or `{region: value}` over the meshed regions, W/m³; absent: no source |
| `physics.<name>.heat_source_window` | `["t_on", "t_off"]`, such as `["1 s", "3 s"]`, with t_on < t_off. Both ends must be study times. The source is on in the intervals inside the window and off elsewhere. Absent: always on |
| `physics.<name>.inward_heat_flux` | `{boundary name: flux}`, W/m², positive into the body, constant |
| `physics.<name>.convection` | `{boundary name: {"heat_transfer_coefficient": h, "ambient_temperature": T_a}}`, h ≥ 0, constant |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`: at least two and at most 200 nonnegative times, strictly increasing ([2D form](thermal_transient2d.md)) |
| `mesh.element_size` | required; also the other mesh keys of [`thermal.steady3d`](thermal_steady3d.md#keys) |

A boundary name in the three condition maps follows the rules of
[`thermal.steady3d`](thermal_steady3d.md#keys):

- on the extrude route, one of `z0`, `z1`, `left`, `right`, `bottom`, `top`;
- on the meshloom route, a tag, a named boundary selection, a provenance name or a feature id;
- on the builder route, a tag, an exterior part or a feature id.

A flux or convection name that is not a mesh tag of exactly its faces is solved on a copy of the
mesh, retagged as `joule.steady3d` does: its faces move from their tag to the name, and every other
face keeps its tag. So `domain.z1`, or a selection of it, gives the histories of the same document
written with `z1`, bit for bit. One name in both maps adds its flux and its convection on the same
faces, as a tag does.

Every exterior face without a condition is insulated. Each default tag left unnamed is
reported once as `I-DEFAULT-BOUNDARY`. The source sees each interval at its midpoint, as galerkin
does. Because both ends of the window are study times, no interval is partly on. When the study
times have more than one distinct step size (the float64 values of their differences, so steps
that differ only in the last bits count), the reader reports once `I-STEP-SIZES` at `study.time`:
`<n> distinct step sizes; each of up to 8 keeps its own factorization`.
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
- a name that selects no face (`E-SELECTION-UNKNOWN`), and a source on a region that is not meshed;
- `thermal_conductivity` or `volumetric_heat_capacity` on the physics entry, since both come from
  `materials`;
- an initial temperature that is an object (only a uniform value is taken);
- a `2d` or axisymmetric component, or more than one component;
- a solve that cannot use the document's values, at `physics.<n>`: `E-DOMAIN` when galerkin's
  sentence says an interval's residual was not met (`the thermal.transient3d solve does not balance within
  its tolerance with these values (transient heat solve failed the free residual tolerance on interval
  0); check the material and boundary values for numbers far apart in size.`), and `E-CONTRACT` for any other refusal of the solve (`physics.<n>: the thermal.transient3d solve cannot use these
  inputs (<galerkin's sentence>).`).
  A flux or convection face whose three nodes are all fixed through neighbouring fixed faces (a
  corner triangle, or a side face of a bar one cell long) is refused by the solve this way
  (`E-CONTRACT`).
- `results.plots`.

The size limit holds the histories in check. galerkin returns temperature (S, N) and six nodal
rate histories (S − 1, N), all float64, whatever the document saves. So 2e7 temperature values
bound about 7 × 8 B × 2e7 = 1.12 GB of histories. The measured slope is 61 B per value: peak RSS
grew 106, 117, 161 and 247 MB at S = 2, 51, 101 and 201 on a bar of N = 14,739 nodes with exact
1/16 s steps. The sparse factorization comes on top; only `mesh.element_count_limit` bounds it, on every
mesh route, not the time limit.

## On an existing mesh

`simcase.solve_transient_thermal3d(doc, mesh, verbose=True)` solves a `thermal.transient3d`
document on `simcase.build_thermal3d_mesh(document)`'s result, or on that mesh read back by
`simcase.mesh3d_from_arrays`. The result is the one `simcase.run` returns, bit for bit, with no
mesh time. `run` is the mesh step followed by this same solve. A mesh of the other route or of
another component is refused (`E-CONTRACT`), as for [`solve_thermal3d`](thermal_steady3d.md#on-an-existing-mesh).

## Results

`summary.json` has `result_format` `thermal.transient3d-result-v1` and `field_layout`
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
| `outward_heat_rate_by_boundary` | interval | `{name: W}` for each name of the three condition maps: minus the reaction on a fixed name's nodes (a node fixed by two names counts under the first), −q A on a flux name, h(∫T dA − T_a A) on a convection name |
| `outward_reaction_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | interval | W, the totals |
| `heat_rate_imbalance` | interval | W, the ledger residual: storage − generated − reaction + prescribed + convective |
| `relative_conservation_residual` | interval | \|imbalance\| over the sum of the five terms' magnitudes; on an interval whose net totals are all exactly 0, \|imbalance\| over C·Θ/Δt (below) |
| `conservation_scale` | — | J, C·Θ: the total heat capacity C = 1ᵀ M 1 times the run's temperature span Θ |
| `insulated` | — | the sorted exterior names with no condition |

Rates are sampled at the interval end, as galerkin samples them. The change in `stored_heat` over
an interval is its duration times `heat_storage_rate`.

**The relative residual on an interval with no flow.**
- *No flow* means that the net generated, reaction, prescribed and convective totals are all exactly 0: a
  source window that is off, and no fixed temperature or convection exchanging heat. The test is
  exact equality, with no threshold.
- Then the storage is the imbalance itself, and it is rounding. Dividing it by the interval's terms
  would read 1. Instead the key divides it by C·Θ/Δt, where:
  - C = 1ᵀ M 1 is the total heat capacity in J/K;
  - Θ is the run's temperature span in K: max − min over every nodal temperature at every time, the
    fixed temperatures and the convection ambients;
  - Δt is the interval.
- The key then measures the spurious temperature change in that step as a fraction of the run's span,
  not against that interval's flows. It reads 0 when the imbalance or C·Θ is 0.
- `conservation_scale` reports C·Θ.
- Every interval with flow keeps |imbalance| over the sum of the five terms' magnitudes.
- Measured: card 1 insulated, with the source on from 0.25 to 1 s, read 1 on its two later intervals
  before this rule and reads 1.1e-12 and 9.4e-13 with it. A storage error of 1 % of the run's largest
  generated rate on such an interval reads 6.7e-3.

**What the key does not measure.** The key divides the imbalance by the magnitudes of the interval's
net totals (generated, reaction, prescribed, convective, storage), not by the heat that crosses each
boundary. So on a correct solve it reads about 1 whenever those totals cancel, or have decayed to
rounding. Measured on card 1:
- a body settling at an ambient that is not its initial temperature (convection on `z1`, 300 K → 400 K,
  no source): largest key 1.000, on 25 intervals above 1e-9, with |imbalance| at most 2.5e-14 W;
- a wall between two convection ambients (300 K on `z0`, 400 K on `z1`) at steady state, with
  1.917e-2 W passing through: key 1.000 on 28 of 60 intervals, while |imbalance| over the gross
  boundary flow is 2.962e-13;
- a flux of +1e3 W/m² on `z1` and −1e3 W/m² on `z0`: key 0.991 on 6 of 6 intervals.

The no-flow branch tests the net totals. On the extrude stack the same ± flux is classed as an
interval with no flow, because its totals cancel exactly, even though 0.1 W passes through the
body. In these cases the key is not a pass/fail measure of the solve. The solve's own check is
galerkin's free residual, which every interval must pass. Read `heat_rate_imbalance` (W) against
the boundary rates in `outward_heat_rate_by_boundary`. A benign case also exists: card 1 with a
1 ms source and convection at h = 1e4 W/(m² K) to 300 K, by 20 s. There the convective rate fell
to 2e-18 W and the imbalance to 6e-29 W, and the key stayed at most 1.6e-11, because the storage
rate is formed from the temperature step and its rounding shrinks with it.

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

`results.save_fields: false` saves no `fields.npz`. `simcase export` does not take this layout yet.

## Validation

Measured on Linux (2026-11-29), `tests/simcase/test_thermal_transient3d.py` (pull requests) and
`tests/simcase/test_thermal_transient3d_main.py` (main pushes and manual dispatch, job
`geometry3d-full`). That file also checks its reference on every run: the series with the source
always on tends to the exact steady profile Q z (L − z)/(2k), within 1e-9 of its peak. Card 1 is the Studio card document "Via in a layer stack (3D heat)" at
40 µm (1,551 nodes, 6,774 tetrahedra on the meshloom route). The test adds capacities of
1.66e6 (Si), 1.75e6 (SiO2) and 3.45e6 (Cu) J/(m³ K).

| Check | Case | Threshold | Measured |
|---|---|---|---|
| TH1 | E1 (three slab layers, extrude) and card 1 (meshloom) through `simcase.run` against `build_thermal3d_mesh` + `solve_transient_heat_3d` called directly, and through `solve_transient_thermal3d` on the `mesh3d_from_arrays` read-back | the same SHA-256 of nodes, tetrahedra, temperature (S × N) and stored heat | the same, on both routes and on the read-back |
| TH2 | card 1, every face insulated, Q_r = 4 K/s × C_r on 0.25–1 s, times 0, 0.25, 0.75, 1, 1.5, 2 s, against the exact uniform rise | max \|T − T_exact\| ≤ 1e-10 K; stored-heat increments ≤ 1e-9 relative | 6.8e-12 K; 2.6e-12 |
| TH3 (main) | the bar above, h = 0.05, 0.025, 0.0125 m, Δt = 1/16 s to 7 s, against the Fourier series of [the heater pulse](../galerkin/transient_heater_3d.md#independent-slab-solution) | full-history error ≤ 6 % of the peak at 0.0125 m (gated), and decreasing | 2.3955 %, 0.4508 %, 0.7437 %: the 6 % clause passes; the decreasing clause **failed** on the first measurement and stays recorded as failed |
| TH3t (main) | the bar at h = 0.0125 m with the pulse on 0.5–2.5 s, on [0, 3.5] s at Δt = 1/8, 1/16, 1/32 s (29, 57, 113 times), against the same series | the full-history error decreases with Δt; observed order from 1/16 to 1/32 s ≥ 0.8 | 1.6599 %, 0.7437 %, 0.2778 % of the peak; order 1.42 |
| TH4 | card 1, source always on, 200 geometric times to 10 s, against `thermal.steady3d` on the same document | max \|T(10 s) − T_steady\| ≤ 1e-6 K (reasoned, not measured) | 8.9e-12 K (T_steady up to 1127.33 K) |
| TH5 | every interval of card 1 (fixed `z0`, a flux on `x0`, convection on `z1`, a window) and of the bar at 0.025 m | \|ΔH − Δt Σ(generated + reaction − outward)\| ≤ 1e-9 Δt Σ\|terms\| | 8.9e-13 and 5.5e-12; the bar's 16 intervals before the window have no flow and a zero defect |
| NK1 | card 1, a flux of 1e6 W/m² or convection (1e4 W/(m² K), 400 K) on `domain.z1` and on a selection of it, against the same document on `z1` | the same SHA-256 of nodes, tetrahedra, temperature and stored heat; equal boundary rates | the same, in all four cases |
| NK2 | no plain tag: `via.top` of card 2 (builder) and `tz.right` of a trapezoid extrude in a void background (meshloom), otherwise insulated, no source. A flux q against H(t) − H(0) = q A t, A the summed area of the exterior triangles found from the geometry. Convection from 300 K to 400 K at k = 1e4 W/(m K) against the lumped backward-Euler history | flux: 1e-9 relative. Convection: max \|T − T_lumped\| ≤ (h L / k)(T_a − T_0), L the domain diagonal | flux 4.3e-15 and 8.1e-14; convection 2.2e-3 K (bound 3.0e-2 K) and 1.1e-2 K (bound 1.4e-1 K) |
| NK3 | four names on faces that a fixed temperature or another name holds; one name in both maps | the code, path and words; the both-maps run equals the same run on `z1` | as stated |
| TH8 | the six refusals above | the words, code and path | as stated; the size refusal is checked before solving on the bar at 2.1 mm (105,633 nodes) |
| `I-STEP-SIZES` | times `linspace(0, 1, 11)` and times i/16 s | exactly one diagnostic with the distinct count, and none | as stated |

TH3's "decreasing" clause failed on its first measurement, and it stays recorded as failed (HQ
decision 2026-11-29-openphysics-thermal-transient3d-th3-after-result). The test prints the three
values and gates only the 6 % clause, which holds at 0.74 %. At Δt = 1/16 s the backward-Euler lag
leaves about 0.7 % at switch-off. At 0.025 m the opposite-signed spatial error partly cancels it.
A fixed time step in a space-refinement check cannot separate the two. At Δt = 1/64 s the same sizes
give 3.24 %, 0.72 % and 0.13 %, a measurement outside the check. Spatial convergence rests on TH1
(the kind equals galerkin bit for bit) and on galerkin's own
[heater-pulse gate](../galerkin/transient_heater_3d.md#independent-slab-solution).

TH3t was registered after TH3 and moved the pulse to 0.5–2.5 s, so that no step size had been
measured on it. The bar starts at rest, and 0.5 s is a whole number of steps at every Δt in the set.
The discrete and the exact solutions therefore only shift in time, so TH3t's 1/16 s value equals
TH3's 0.0125 m value (0.7437 %). Its 1/8 and 1/32 s values had not been seen before the run.

## Limitations

- A refusal of the solve quotes galerkin's sentence as galerkin gives it. That sentence may name
  the solver's arguments and regions rather than the document's paths and materials (for example
  `electrical_conductivity['background']` for the material of the component's background).
- **One fixed-temperature value per document in v1.** galerkin requires the initial temperature
  to equal every fixed temperature at t = 0, and the initial temperature is uniform. So every
  `prescribed_temperature` in a document has the same value.
- **No heat-flux history.** galerkin's transient 3D solver returns temperatures and nodal heat
  rates, not the flux in each tetrahedron, so `fields.npz` has no `heat_flux`.
- **Uniform initial temperature only.** There is no affine or nodal initial field.
- **One factorization per step size.** galerkin keeps up to eight sparse factorizations, one for
  each distinct step size. Times such as `linspace` or geometric steps, whose steps differ, hold
  up to eight; equal steps that are exact in binary hold one. `I-STEP-SIZES` reports the count. On
  card 1 with 200 geometric times (TH4: 1,551 nodes, 199 step sizes) the peak RSS was 143 MB, 39 MB
  above the process before the run.
- Fixed temperatures, fluxes, convection and properties are constant in time; the source switches
  once, on its window. No radiation or coupling. Studio does not open the kind, and
  `simcase export` refuses its layout as unsupported.
