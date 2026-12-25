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
- **Time steps:** a [second solve with other steps](#the-time-step-check) judges them. Silence is not a pass: a
  changed region fewer than 25 cells deep (a small box, a thin layer), or too few study times while it changes, gets
  no verdict, said by `I-TIME-STEP-NO-VERDICT` in the run's output; after a sudden wall the estimate is low (a pass
  at 2 % can mean about 3 %, and freezing was read at 0.6 to 0.9 of the error).
- **Limits:** P1 only; constant flux, convection, radiation and source; the engine is validated only on `box_mesh`
  and mapped-octant meshes; this kind does not rerun its heavy tier ([Limitations](#limitations)).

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
in about a second on one thread (`python -m simcase run k1.json`). The summary's `mesh_route` names the route:
`"extrude"`, or `"meshloom"` for the `build_mesh3d` route.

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
| `physics.<n>.prescribed_temperature` | `{boundary: value}`: a constant, or one value per study time (`{"unit": "K", "values": [...]}`). A constant must equal the initial temperature of every region the boundary touches; a hot wall is written per study time, starting at the initial temperature, so that it steps up in the first step. The engine asks for the values at the study times only; at any other time the kind's callback raises. |
| `physics.<n>.inward_heat_flux`, `convection`, `radiation` | Constants per boundary, as `thermal.transient3d` takes them (`radiation`: `emissivity` in [0, 1], `ambient_temperature` > 0 K). Every other exterior face is insulated. |
| `physics.<n>.heat_source_density` | One constant W/m³. |
| `physics.<n>.mass` | `"lumped"` (default) or `"consistent"`; consistent only without latent heat and without a melting range in every region. |
| `physics.<n>.time_step_check` | `true` or `false`. The [time-step check](#the-time-step-check) runs by default; `false` turns it off. A sweep, fit, optimization or uncertainty point skips it unless the document gives `true`. |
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
  (at `physics.<n>.mass`); an `initial_temperature` by region naming an unknown region or missing one; more than
  200 times. The reader's
  quantity ranges refuse a negative `volumetric_latent_heat`, an `emissivity` outside [0, 1] and an ambient or initial
  temperature at or below 0 K first, with `E-DOMAIN`.
- after meshing, before the solve (`E-CONTRACT`): a boundary name that selects no face; more than 20,000,000 saved
  values, counted as times × (nodes + 3 × tetrahedra) (the temperature history and the heat flux); a temperature at or
  below 0 K on a radiating node; a constant `prescribed_temperature` that differs (beyond 32 eps) from the initial
  temperature of a region its boundary touches, with the array to write instead (*initial t0 mismatch*); a prescribed
  value equal to the isothermal melting temperature of a material whose region the boundary touches (a wall on
  aluminium at the wax's melting point is taken while it touches no wax node). The mesher's own limits
  (`mesh.element_count_limit`) are refused with their code at the component. Any other `ValueError` of the engine (an interior prescribed node, a temperature
  leaving a k(T) table) is `E-CONTRACT` at `physics.<n>`, the engine's text kept.
- during the solve: a step that does not converge (`PhaseChange3DConvergenceError`) is `E-SOLVE` at `study.time`,
  naming the time index, the time and the engine's reason.

On the command line, `simcase run` prints a refusal raised during the run as it prints those found before it: the
code and path (`error E-CONTRACT at physics.<n>.prescribed_temperature.<b>`), then the message; the exit status is 1.

## Range warnings

Three slips in a phase-change record would otherwise pass in silence. Each one is a warning, never a refusal, so
a real exotic value is acknowledged on the value, as for any `W-MAGNITUDE`:
`{"value": "2e5 J/m^3", "accept": {"W-MAGNITUDE": "<reason>"}}`.
Each slip is caught at its own path, in this kind,
[`thermal.phase_change2d`](thermal_phase_change2d.md#range-warnings) and its region form, because they share the record check:

| Value | Warning | When |
|---|---|---|
| `phase_change.solid.volumetric_heat_capacity`, `phase_change.liquid.volumetric_heat_capacity` | `W-MAGNITUDE` | outside 1e5 to 1e7 J/(m³ K). The message suggests multiplying a value per mass by the density (ρ c_p) |
| `phase_change.volumetric_latent_heat` | `W-MAGNITUDE` | outside 2e6 to 2e10 J/m³; 0 (no latent heat) passes. The message suggests ρ L |
| every absolute temperature written in K or mK: the melting, solidus and liquidus temperatures, the initial temperature (uniform or per region), each prescribed value (a constant, or each value of a list per study time) and the ambient temperatures of convection and radiation | `W-CELSIUS-AS-KELVIN` | below 150 K, whatever the other temperatures are. The message says that the value is cryogenic and asks to check that it was not meant in °C |

Inert regions are not checked: an inert region may be a gas. Only one `W-CELSIUS-AS-KELVIN` is given per path. The
document-wide rule (a value below 150 K beside another of at least 250 K) adds none where this one warned; elsewhere it
applies as in the other kinds, to lists too, such as a k(T) table's temperature axis
([lists](document_format.md#celsius-written-as-kelvin-in-lists)). Where the shared band of `volumetric_heat_capacity` (1e3 to 1e7) already warns, that
warning stands alone. An `accept` in the physics entry does not acknowledge these warnings, as it does not for the
reader's: it is noted with `I-ACCEPT-UNUSED`. Under `--strict` an open one gives exit code 3.

Why these bounds, by order of magnitude rather than from one source:

- The heat capacities of solids and liquids lie between about 4.4e5 J/(m³ K) (caesium, the lowest metal) and
  4.2e6 J/(m³ K) (water). A value per mass, J/(kg K), is below 2e4. The shared band starts at 1e3 to admit gases,
  so wax at 2000 J/(m³ K) passed it.
- The latent heats of melting per volume lie between about 3e7 J/m³ (caesium) and about 1e10 J/m³ (boron). Waxes and
  salts lie between 1e8 and 1e9, and ice is at 3.1e8. Two real uses lie between 2e6 and 1e7: moist ground with a few
  per cent ice by volume, and solid hydrogen. That is why the lower bound is 2e6 and not 1e7. A latent heat per mass
  is below 2e6 for wax, ice, lithium, LiF and silicon.

What still passes, and is not caught:

- a document written in Celsius throughout whose values all lie between 150 and 250, or that has none below 150. For
  example, a salt started at 180 and melting at 307, both written as K;
- boron's latent heat per mass, about 4.6e6 J/kg, which lies inside the range per volume.

The criteria were registered before the code. They are checked in `tests/simcase/test_phase_change_ranges.py`:

- R1: every physmat material with a density and a specific heat, over the temperatures its tables cover. Its 23
  solids and liquids give 1.62e6 (tin) to 4.20e6 (water), with 0 outside. Dry air, a gas, is listed and not counted.
- R1b: a table of 17 real materials, each value with its source, and a second where one was found:
  - the materials are caesium, mercury, lithium, potassium, gallium, a paraffin wax, ice and water, NaNO3, LiF,
    silicon, tungsten, boron, nitrogen, argon, hydrogen, moist ground with 2 % ice by volume, and a wallboard with
    10 % wax by mass;
  - per volume, they give 0 warnings;
  - written per mass in the volumetric slots, every value warns, except boron's latent heat.

  One value is not tabulated in the sources found: the heat capacity of solid hydrogen at its triple point. The test
  uses the Debye T³ law with θ = 122 K, a lower bound, which gives 1.2e5 J/(m³ K).
- R2: every phase-change document of the repository was validated. The only new warnings are the latent heat of
  10 J/m³ of two nondimensional benchmarks, the Neumann strip and the contact-melting document of the region form,
  set on purpose. Each is accepted on the value, in the shipped example and in the tests.
- R3: the slips are caught in both kinds, each side of each bound included:
  - wax at 2000 J/(m³ K);
  - a latent heat of 2e5 J/m³;
  - a melting point of 50 K with the rest in Celsius;
  - a solder melting at 183 that starts at 25, with a heater at 220, all written as K. The start warns, though no
    value reaches 250 K;
  - exactly one warning at a path that both rules hit.
- R4: an accept on the value acknowledges each code, and `validate --strict` then exits 0; without it, 3. The cases
  are a latent heat and a correct nitrogen document (melting at 63.151 K, a start at 60 K).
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
- Per time: `heat_gained` = `stored_heat` − `stored_heat` at the first time (also in `final`), and `melted_share`,
  the melted volume of the melting regions over their volume (also per melting region, in its `regions` entry). The
  share falls in a freezing run.
- `heat_step_share`: `{"share", "step", "time"}`, the heat-step share S of a run with phase change, the step that
  carries it and that step's end time ([reading S](#reading-s)); null in a run without phase change.
- The summary gives the region table (material, `phase_change` or `inert`, volume, the last time's latent and
  sensible heat and melted volume), the per-step totals, the balance equation and the latent and melted definitions
  in words, and `insulated`, the boundaries without a condition.
- When the engine gives it, the summary also has `temperature_bounds`: the engine's `lower`, `upper` (K, the range of
  the start, prescribed and ambient temperatures), `lower_checked`, `upper_checked`, `minimum`, `maximum` and `causes`
  (a list), with `minimum_at` and `maximum_at` as `{"node", "time_index", "time"}` (time in s, `time[time_index]`). A
  float that is not finite is written as `null`. `fields.npz` and the result format are unchanged.

**Warnings and notes.**

- `W-PHASE-BOUNDS` at `physics.<n>`, one for each `PhaseChange3DBoundWarning` of the engine, with its text: a solved
  temperature left the range of the start, prescribed and ambient temperatures on a side where no source or flux adds
  or removes heat. The text names the causes that apply (`obtuse` dihedral angles, `convection` with h dx/k > 1, the
  `consistent mass`). It is a warning, not a refusal, and it can appear on ordinary runs: the meshes of both routes
  are not the engine's Kuhn `box_mesh`, and their obtuse angles alone can push a temperature past its bound. The
  engine's warning is not passed on as a Python warning; any other warning of the solve is. `run --strict` exits 3
  on it unless the entry's `accept` names `W-PHASE-BOUNDS`.
- `W-PHASE-INEXACT`: some step took an inexact Newton direction (an iterative solve that was not accepted, above the
  engine's `DIRECT_FALLBACK_NODES` free nodes). It names the count and the steps.
- `I-PHASE-CONDUCTION-ONLY` at `physics.<n>` when a region is melted at some time ([below](#conduction-only)).
- `I-PHASE-HEAT-STEP` at `study.time` in a run with phase change (some node of a melting region changes its liquid
  fraction): S, its step and end time, and what S is, with no limit and no verdict ([reading S](#reading-s)). The
  same line is in the log.
- `I-PHASE-NOT-REACHED` at `physics.<n>` for each melting region none of whose nodes changes its liquid fraction
  during the run: it names the region's highest nodal temperature against its solidus (or, for a region that starts
  liquid, its lowest against its liquidus). A region that starts inside its melting range and does not move is told
  that it stays partly molten, with its liquid fraction and temperatures.
- `I-DEFAULT-BOUNDARY` for each insulated boundary and `I-STEP-SIZES` for more than one step size, as
  `thermal.transient3d` gives them.
- `W-TIME-STEP`, `I-TIME-STEP-NO-VERDICT` and `I-TIME-STEP-CHECK-OFF` at `study.time` (the last at
  `physics.<n>.time_step_check`), from the [time-step check](#the-time-step-check).
- An `accept` in the physics entry acknowledges a warning of the run, under `--strict` as well. This kind has no
  `W-PHASE-STEP` (the 2D kind's share of nodes that melt within a step): an `accept` of it gives `I-ACCEPT-UNUSED`.

**Stored heat and heat gained.** `stored_heat` is measured from the engine's enthalpy datum (H = 0 at a melting
region's solidus, solid, and at an inert region's own start), so it is not the energy put in: a store that starts
below its solidus has a negative stored heat. The heat put in since the first time is `heat_gained`. On the wax cube
below, the last `stored_heat` is 755 J and `heat_gained` 4,211 J. A wall prescribed from the start at its hot value
is written as one value per study time, starting at the initial temperature; the wall nodes' heat is then counted
from the first step.

<a id="conduction-only"></a>**Conduction only.** The melt is modelled by conduction alone: the liquid does not flow.
A melt heated from the side or from below can melt several times faster by natural convection than the result says;
a melt heated from above stays at rest and is described well. The materials give no viscosity or expansion
coefficient, so the kind forms no Rayleigh number; `I-PHASE-CONDUCTION-ONLY` says this on every run in which some
region melts.

<a id="reading-s"></a>**Reading S.** The heat moved at the nodes in step n is dq_n = Σᵢ wᵢ |Hᵢ[n] − Hᵢ[n−1]|, with wᵢ
the lumped nodal volumes and H the volumetric enthalpy; S = max_n dq_n / Σ_n dq_n, the largest step's share. S is
1.00 when one step moves all the heat, and the larger S, the more the first steps decide the answer. S is **not an
error estimate**: a run in which few cells melt has a large S whatever its steps, and a run driven by a flux or a
ramp can be wrong with a small S. The steps are judged by the [time-step check](#the-time-step-check) instead.
The table below gives S for each of its runs; it was measured after the criteria of this part were registered, to
help read S, and is no threshold. The total stored heat is not used: an insulated block keeps it constant while heat
moves inside it.

**Choosing steps and cells.** A share of nodes that melt within one step tracks the mesh rather than the time error,
so it is not used; the [time-step check](#the-time-step-check) compares a second solve instead. Choose the step short against the first output time you read,
at least about twenty steps before it, and the cells several per melt depth: on a wax bar of an independent reading,
8 mm cells gave −10 % on the front, 4 mm −4.5 %, 2 mm −2.6 % and 1.5 mm −1.7 %. The melted volume includes, from the
first step, the half cell next to a wall held above melting. Measured on a 160 × 40 × 40 mm wax store (wall at 343 K
on a 40 × 40 mm end from the first step, h = 5 W/(m² K) on the other faces, from 295 K; value limit lifted for the
measurement), melted volume in m³:

| cells | step | 1 h | 3 h | 10 h | S of the run |
|---|---|---|---|---|---|
| 4 mm (5,329 nodes) | 3600 s | 6.571e-6 | 9.684e-6 | 1.0404e-5 | 0.652 |
| 4 mm | 90 s (to 3 h) / 200 s | 8.262e-6 / 8.189e-6 | 1.0141e-5 / 1.0127e-5 | – / 1.0411e-5 | 0.209 / 0.242 |
| 2 mm (33,022 nodes) | 3600 s | 6.197e-6 | 9.481e-6 | 1.0434e-5 | 0.636 |
| 2 mm | 90 s (to 3 h) / 200 s | 8.095e-6 / 8.016e-6 | 1.0124e-5 / 1.0105e-5 | – / 1.0441e-5 | 0.151 / 0.196 |

At 4 mm against 90 s steps at 1 h: one step of 1 h gives −20.5 % (S = 1.00), ten steps of 360 s −2.2 % (8.080e-6 m³, S = 0.368), 18
steps of 200 s −0.9 % (S = 0.312). S is that of each run, to its last time; the S column was measured after the
criteria were registered, for reading S, and is no threshold. A constant-flux store was not measured. At fixed 90 s steps, halving the cells changes the 1 h volume by −2.0 %. The 20 % is the first long
step, in which the solid warms instead of melting, not the mesh.

**Solve time** (one thread, a rough guide; nodes × steps): the K1 document above, 369 × 10, about 1 s; the K3 (a)
bar, 1,625 × 150, about 3 s; the K10 (a) bar, 861 × 10, under 1 s; a 40 mm wax cube heated on one face at 2.5 mm,
5,082 × 120, about 66 s. The time-step check adds its second solve to these: about half of them with joined steps
and about as much again with split steps (below).

## The time-step check

Every run with more than one step is solved a second time with other steps, on the same mesh, and the volume that
changed phase is compared (`simcase.phase_time_check`; the same check runs in
[`thermal.phase_change2d`](thermal_phase_change2d.md#the-time-step-check), on the melted area).

- **The second solve.** With an even number of steps whose neighbouring pairs are within a factor of 1.5 of each
  other, every two neighbouring steps are joined (the study times of indices 0, 2, 4, …); the error of the run is
  then about d = |V_N − V_half|. Otherwise every step is split in two, the middle holding the step's end value (what
  backward Euler reads for the whole step), and d = 2 |V_N − V_2N|: when the number of steps is odd (the last step
  would stay unjoined), when a pair differs by more than 1.5 times (a short step joined to a long one is almost the
  long one, so the comparison would see nothing), or when a prescribed list has a value at a skipped time that
  differs from its value at the end of the joined step (a ramp, a cycle). A sudden wall, written as a list that steps
  at the first time, skips no value. The summary's `split_reason` says which (`odd`, `uneven` or `list`).
- **The measure.** V(t) = Σᵢ Wᵢ |fᵢ(t) − fᵢ(t₀)|, the volume that changed phase since the first time, melted or frozen,
  with W the lumped nodal volumes of the melting regions and f the liquid fraction. M is the largest V over the run,
  of both solves, and e = max over the common times of d(t) / M.
- **The depth.** D = (melting nodes whose liquid fraction crossed 0.5) / (the largest number of front nodes at one
  stored time), about the changed region's depth in cells; a front node is on the far side of f = 0.5 from an edge
  neighbour, on the side that changed. Below D = 25 there is no verdict: the check would mostly see the cells.
- **`W-TIME-STEP`** at `study.time` when e > 2 %. It names e, the time of the largest d / M and a number of uniform
  steps over the same span: N (e / 2 %)² when that time is in the first quarter of the span (after a sudden change at
  the start the estimate falls only about as 1/√N there), N e / 2 % otherwise. It estimates the time error alone, on
  this mesh. An `accept` of `W-TIME-STEP` in the physics entry acknowledges it.
- **`I-TIME-STEP-NO-VERDICT`** at `study.time`, with its reason: one step only; nothing changed phase in either solve;
  M below 1 % of the melting regions' volume; fewer than three compared times with a changed volume between 5 % and
  95 % of M (the comparison would see too little of the change, as in a uniform run of 2 or 4 steps, or one molten
  through before its second time); D < 25 (with D). When the estimate is above 2 % the note gives it too and says
  not to trust the steps: in an independent reader's runs most such runs were more than 5 % wrong.
- **`I-TIME-STEP-CHECK-OFF`** at `physics.<n>.time_step_check` when `time_step_check` is `false`, or when a sweep, fit,
  optimization or uncertainty point skips the check (the note names `time_step_check: true`).
- **The cost.** Before the second solve the log says what it is and about how long it adds (its steps over the run's,
  times the run's solve time). Measured as Newton iterations × unknowns over the run's, on the M case below at
  n = 256 and 32 steps: 0.88 with joined steps (longer steps take more Newton iterations); on the ramp, 1.28 with
  split steps.
- **The summary's `time_step_check`**: `method` (`joined` or `split`), `split_reason`, `steps`, `second_steps`,
  `largest_changed_volume` (M, m³), `estimate` (e), `estimate_time`, `depth_in_cells` (D), `limit` (0.02), `verdict`
  (`pass`, `warning` or `none`; `{"verdict": "off"}` alone when off), `reason`, `advised_steps`, `table` (per common
  time: both changed volumes, d, d / M and d / V_N(t), the last as information), `cost` (both solves' Newton
  iterations × unknowns and their ratio), `seconds` and `limits`.

**Its limits.** After a sudden wall the estimate is low: in an independent reader's 813 runs of the 2D kind by a
median factor of 1.3 to 1.4 and up to 2.2, and on the freezing case F below at 0.6 to 0.9 of the error, so a pass at
2 % can mean about 3 %. It reads the changed volume, not the largest temperature. With joined steps it compares every second
study time. It measures the time error on this mesh; the mesh error is apart. A prescribed list is held as the run
holds it, so the error of a coarse list itself is not seen.

**Validation of the check** (registered 2026-12-24, with changes on review before any run and an addition before
scoring; first scored 2026-12-25, then rescored under amendment 1 of the same day, post hoc: an independent reader's
813 random runs of the 2D kind found passes up to 30 % wrong where the joined steps compared nothing, and the split
and the pass-only rule above came from them; tests of the reading in `tests/simcase/test_phase_change_time_check.py`; the cases were run outside the test suite, each against
a reference on the same mesh with 640 graded steps plus the run's own times, E = max |V_N − V_ref| / M_ref). Bars of
the K3 material (k 0.1 and 1 W/(m K), c 1e6 J/(m³ K), L 1e7 J/m³, melting at 273.15 K), 0.1 m, one cell across, on
the extrude route; N = 2 to 64 uniform steps. Calibration: M (melting from 263.15 K, wall 283.15 K, 1100 s), F
(freezing from 283.15 K, wall 263.15 K, 4400 s) and A (from 273.149 K, wall 283.15 K, 1100 s). Held out: 4 a flux of
500 W/m², 1500 s; 5 a wall ramp 268.15 → 303.15 K; 6 a wall cycling 288.15 / 258.15 K every 250 s; 7 a 20 mm bar
melted from both ends, 300 s; 8 2N − 1 steps to 700 s and one to 1500 s; 9 a made-up paraffin-like material
(c ΔT / L ≈ 0.13), 7200 s; 10 the 2D kind's strip, (a) isothermal and (b) with a 2 K melting range; 11 the insulated
aluminium-and-wax box. Added by the amendment, before its runs: 12 the strip of 10 (a) and 13 the bar of case 8, each
with k equal steps to a tenth of the span and one to the end (k = 3, 5, 11, 21, 41), steps growing by 1.25 (5 to 25
steps) and odd uniform steps (3 to 31). A run is bad when E > 5 % and good when E ≤ 2 %. OpenBLAS SkylakeX and Haswell give the same
verdicts, classes and advice (e within 9e-16). The table is the amended scoring; the first gave the same verdicts on
cases 1 to 11 (H2 3 of 61, H3 1 of 30), except that it judged the 2- and 4-step runs the amendment now leaves without
a verdict when they pass.

| Criterion | Threshold | Measured | Verdict |
|---|---|---|---|
| H1 misses | bad held-out runs with a verdict and no warning: at most a tenth, 0 under 10 | 2 bad runs (10 (b), N = 2, both meshes), both warned | met |
| H2 false alarms | good held-out runs with a verdict and the warning: at most a tenth | 3 of 90 (ramp n = 128 N = 8, e 2.07 %, E 1.45 %; cycles n = 256 N = 8 and 64) | met |
| H3 the mesh | pairs bad or good at both meshes with a different warning: at most one in ten | 1 of 44 (ramp, N = 8) | met |
| H4 the advice | on a bad run of case 4 or 5, of case 8 and of case 9, the advised uniform steps give no warning and E ≤ 5 % | no bad run in cases 4, 5, 8 or 9 (their largest E is 4.8 %, 3.4 %, 0.6 % and 4.6 %) | **registered, not met**: not decidable |
| H5 the reading | the summary's fields; `false` gives one solve and its note; each no-verdict reason; `accept` and `run --strict` 0 / 3; the amendment's tests (21 short steps and one long split and warn; a strip molten through before its first compared time gives no verdict; 4 uniform steps keep their warning) | as registered | met |
| H6 cost | Newton iterations × unknowns over the run's ≤ 0.75 joined (M, n = 256, N = 32) and ≤ 2.25 split (ramp, same) | 0.877 and 1.28 | **registered, not met**: joined 0.877 |
| H7 no harm | the phase-change test files pass; shipped examples that warn listed with E | they pass; no shipped phase-change example warns (the Neumann strip passes, e 0.89 %; the paraffin-in-aluminium and the freezing square give no verdict, D 1.3 and 11) | met |
| H8 the depth | D within 1.5 × of the closed-form front in cells at the end time, cases M and 9 | 0.96 to 1.00 (M: 37–38 against 37.95 at n = 128; 9: 26–27 against 27.04 at n = 256) | met |
| H9 the warning goes away | e(2N) ≤ e(N) + 0.25 / D for N = 16, 32; once silent at N ≥ 16, silent after (runs within 0.25 / D of 2 % left out) | one miss: cycles n = 256, e 2.42, 1.66, 2.33 % at N = 16, 32, 64 (the rise 0.67 % against 0.55 %); left out: M n = 128 N = 32, F n = 512 N = 64, cycles n = 256 N = 16–64, case 9 n = 256 N = 16 | **registered, not met**: cycles n = 256 |
| H10 the size | 0.5 ≤ e / E ≤ 2 on the bad runs of cases 5 and 6 | no bad run in cases 5 and 6 | met (no run to judge) |

Injected errors, each caught: e over V_N(t) instead of M (H2, 9 alarms); the D floor left out (H5); a list solved with
joined steps (H2, 7 alarms); d multiplied by N (H9, 21 misses); "nothing changed" read from the run alone (H5); the
pass-only rule left out (H5, the strip molten through early) and turned round (H5, the 4-step strip). Three are caught
by the tests and not by their registered catcher: the second solve on the same steps (H1 had it under the first
scoring; under the amendment its zero estimate leaves the two bad runs without a verdict, and the tests that a run
warns fail); the ratio rule left out (H1 on cases 12 and 13 has no bad run: the uneven strip is at 4.9 to 5.0 %; the
joined estimate falls to 0.2 to 0.7 % there, and the uneven test fails); and, with no run for H4 and H10, the advice
without its division by 2 % and the split steps without their factor 2 (a unit test of the advice and the factor).

e / E per run, in % (N = 2, 4, 8, 16, 32, 64), and the N with `W-TIME-STEP`:

| Case | Cells | D | e / E | Warned at N | No verdict at N |
|---|---|---|---|---|---|
| M | 128 | 37–38 | 4.5/5.8 2.7/3.5 2.5/2.6 1.1/2.6 1.6/1.2 0.93/0.97 | 2, 4, 8 | – |
| M | 256 | 73–76 | 4.0/5.3 2.1/4.4 2.2/2.9 1.3/1.7 1.2/1.3 0.58/1.3 | 2, 4, 8 | – |
| F | 256 | 23–27 | 27/21 12/16 7.7/11 5.0/8.7 3.7/6.5 3.7/4.6 | 4 to 64 | 2 |
| F | 512 | 45–54 | 25/22 12/16 7.8/12 5.7/8.1 3.7/5.6 2.4/4.3 | 2 to 64 | – |
| A | 128 | 53–55 | 2.7/4.4 2.0/3.0 1.4/2.2 1.0/1.5 0.71/1.0 0.49/0.75 | 2 | 4 |
| A | 256 | 106–109 | 2.8/4.3 2.0/3.1 1.4/2.2 1.0/1.5 0.73/1.1 0.51/0.75 | 2, 4 | – |
| 4 flux | 128 | 45–47 | 4.6/4.8 2.5/2.2 1.4/1.3 0.65/0.71 0.36/0.38 0.27/0.19 | 2, 4 | – |
| 4 flux | 256 | 89–93 | 4.6/4.7 2.5/2.1 1.2/0.98 0.62/0.60 0.35/0.30 0.17/0.23 | 2, 4 | – |
| 5 ramp | 128 | 54–69 | 2.9/3.0 2.9/2.4 2.1/1.4 1.1/1.1 0.79/0.63 0.60/0.38 | 2, 4, 8 | – |
| 5 ramp | 256 | 107–138 | 3.2/3.4 1.6/2.3 1.6/1.6 1.2/0.96 0.65/0.58 0.41/0.33 | 2 | – |
| 6 cycles | 128 | 22 | 2.9/3.3 4.1/3.4 2.3/1.9 4.4/2.2 1.7/1.6 2.7/1.7 | – | all |
| 6 cycles | 256 | 43–46 | 2.6/2.9 4.4/3.1 2.4/1.7 2.4/2.1 1.7/1.4 2.3/1.2 | 2, 4, 8, 16, 64 | – |
| 7 melt-through | 50 | 26 (255 at N = 2) | 0/0 0/2.6 1.3/1.3 0.71/1.6 0.72/0.95 0.46/0.69 | – | 2 to 16 |
| 7 melt-through | 100 | 50 (505 at N = 2) | 0/0 0/2.4 1.2/1.9 0.81/1.6 0.63/0.98 0.48/0.81 | – | 2 to 16 |
| 8 late long step (split, uneven) | 128 | 61 | 0.12/0.33 0.30/0.24 0.24/0.18 0.31/0.19 0.21/0.17 0.17/0.08 | – | – |
| 8 late long step (split, uneven) | 256 | 121 | 0.26/0.56 0.31/0.56 0.30/0.56 0.30/0.56 0.30/0.56 0.30/0.56 | – | – |
| 9 low Stefan | 256 | 26–27 | 2.0/4.6 1.8/3.5 1.5/2.3 1.2/1.1 0.42/0.93 0.35/0.68 | 2 | 4 |
| 9 low Stefan | 512 | 52–54 | 2.6/4.6 1.9/3.0 1.2/2.3 0.91/1.8 0.75/1.1 0.58/0.56 | 2 | 4 |
| 10 (a) 2D | 256 | 103–107 | 2.1/3.7 1.8/2.6 0.95/1.9 0.95/1.1 0.59/1.0 0.81/0.77 | 2 | 4 |
| 10 (a) 2D | 512 | 206–213 | 1.9/3.8 1.4/2.8 1.0/1.8 0.87/1.3 0.47/0.94 0.47/0.54 | – | 2, 4 |
| 10 (b) 2D, 2 K range | 256 | 101–106 | 3.3/5.7 2.3/4.0 1.6/2.8 1.1/2.0 0.75/1.4 0.56/0.94 | 2, 4 | – |
| 10 (b) 2D, 2 K range | 512 | 201–211 | 3.3/5.7 2.3/4.0 1.6/2.8 1.1/2.0 0.77/1.4 0.55/0.97 | 2, 4 | – |
| 11 box | 2.5 mm | 4–5 | 6.3/9.1 3.9/5.4 2.5/3.0 1.4/1.7 0.82/0.92 0.48/0.49 | – | all |
| 11 box | 1.25 mm | 6–10 | 6.1/9.2 4.0/5.3 2.3/3.0 1.4/1.7 0.80/0.89 0.45/0.47 | – | all |

Under the amendment a pass on fewer than three compared times inside the change gives no verdict (the last column:
A n = 128 N = 4, case 9 N = 4 at both meshes, 10 (a) N = 4 and n = 512 N = 2, the melt-through bar up to 16 steps).
Cases 12 and 13, e / E in %, `W` where warned and `·` without a verdict:

| Case | Cells | k steps then one long (k = 3, 5, 11, 21, 41) | growing by 1.25 (N = 5, 9, 15, 25) | uniform, odd (N = 3, 7, 15, 31) |
|---|---|---|---|---|
| 12 strip | 256 | 4.2/4.9 W, 4.2/4.9 W, 4.2/4.9 W, 4.2/5.0 W, 4.2/5.0 W | 1.9/1.9, 1.9/1.6, 1.5/1.2, 1.2/1.1 | 2.7/3.1 W, 1.5/2.0, 1.5/1.5, 0.92/0.81 |
| 12 strip | 512 | 3.9/4.9 W in each | 1.8/2.0, 1.6/1.5, 1.1/1.1, 1.1/1.1 | 2.5/3.0 W, 1.7/2.1, 1.2/1.4, 0.94/0.87 |
| 13 bar | 128 | 0.16/0.08, 0.16/0.13, 0.21/0.09, 0.20/0.16, 0.21/0.14 | 0.17/0.34, 0.24/0.22, 0.30/0.29, 0.25/0.16 | 0.20/0.28 ·, 0.35/0.38, 0.30/0.25, 0.28/0.27 |
| 13 bar | 256 | 0.09 to 0.13 / 0.56 | 0.31/0.45, 0.26/0.34, 0.24/0.30, 0.21/0.27 | 0.21/0.56 ·, 0.42/0.43, 0.33/0.31, 0.22/0.18 |

Reading the tables: the held-out set held only two bad runs, so H1 rests on them; most warned runs lie between 2 % and
5 %, which the criteria do not judge. The strip with short steps and one long one now warns at 4 % against a true
4.9 %; joined, as before the amendment, it passed at 0.2 to 0.7 %. In the melt-through bar up to 16 steps too few
compared times lie inside the change, so there is no verdict (at 2 and 4 steps e is 0 while E is 2.6 %). The box is too few cells deep for a verdict at both meshes. On F the estimate is
about 0.6 to 0.9 of E: freezing from a sudden wall is under-read.

**Post hoc, the advice on the bad runs there are** (measured after the criteria were scored; no threshold): the
advised uniform steps gave E ≤ 5 % on 6 of 7 bad runs (10 (b) N = 2 → 4 steps, E 4.0 % at both meshes; M N = 2 →
5 and 4 steps, 3.5 % and 4.4 %; F n = 256 N = 8 → 120 steps, 2.2 %; F n = 512 N = 16 → 129 steps, 3.1 %) and 5.6 %
on F n = 512 N = 4 → 25 steps. The warning stayed on 5 of the 7. The advice reaches about
the 5 % that must not pass unseen, not the 2 % the message names.

## Validation

Criteria registered before the kind's code, with one amendment, on 2026-12-24; tests in
`tests/simcase/test_phase_change3d_kind.py`. Linux, Python 3.12, one thread, OpenBLAS SkylakeX and Haswell: a
criterion is met only when it is met under both. The two kernels give the same verdicts; where the measured values
differ, both are given (SkylakeX first). A criterion that is met is asserted at its registered threshold; one listed
in the register of missed criteria is computed, printed and recorded by its test (slow), which asserts what was
measured, not the threshold.

| Criterion | Case | Threshold | Measured | Verdict |
|---|---|---|---|---|
| K1 identity | the document above, and the same block and core both inert with `mass: "consistent"`, against `solve_phase_change_heat_3d` on the same nodes and tetrahedra with faces found from the planes | every array bit for bit | 24 arrays equal in both runs | met |
| K2 (a), (b), (c) | insulated 10 mm box, extrude route, 39 nodes, Q = 1e5 W/m³, 290 K to liquid in 40 steps; isothermal and 1 K range | stored heat gained ≤ 1e-11 of V Q t; start ≤ 1e-12; mean T ≤ 1e-9 K of the inverse graph | 1.0e-15; 5.3e-16; 0 and 1.7e-13 K | met |
| K2 latent + sensible | as K2 | = stored, rel ≤ 1e-12 | 0 | met |
| K2 liquid fraction, 1 K range | as K2 | mean f within 1e-9 of f(H̄) | 0 | met |
| K2 liquid fraction, isothermal | as K2 | mean f within 1e-9 of f(H̄) | 3.3e-16 at engine `3bc187cb6`; at `7590188d35` it was 0.179 and 0.333 at t = 1200 s, where H̄ = L exactly: the engine rounded f off the isothermal plateau, since fixed in the engine (f read from H) | met |
| K3 (a) | two-phase Neumann bar 0.1 × 0.005 × 0.005 m, extrude route, n = 64 (1,625 nodes, 6,144 tetrahedra), 151 times; λ = 0.446973 by brentq; semi-infinite share 3.4e-10 | e_s ≤ 3e-2 at 275, 488.9, 763.9 and 1100 s | 1.27e-2 | met |
| K3 (b) | as (a), n = 128 | e_s ≤ 1.5e-2 | refused before the solve: 151 × (10,449 + 3 × 49,152) = 23,843,655 saved values, over the 20,000,000 limit | **registered, not met**: not runnable |
| K3 (c) | as (b) | temperature L2 at 1100 s ≤ 1e-2 of (T_w − T_m) | refused, as (b) | **registered, not met**: not runnable |
| K3 (e) | (a) and (b) | e_s(128) < e_s(64) | refused, as (b) | **registered, not met**: not runnable |
| K3 (f) | the bar as a box on the `build_mesh3d` route, 1.5625 mm (1,862 nodes, 5,924 tetrahedra) | e_s ≤ 3e-2 | 1.02e-2 | met |
| K4 (i), (ii), cumulative | K1, K2 (both) and K3 (a), from the saved rates | (i) ≤ 1e-12, (ii) ≤ 1e-10 of `heat_rate_magnitude` per step; cumulative ≤ 1e-10 | at most 2.5e-17; 2.3e-13; 6.3e-14 | met |
| K5 regions | K1 | inert latent heat and melted volume 0, f = 0 at inert-only nodes; Σ_r (latent + sensible) = stored and region volumes ≤ 1e-12 | 0, 0, 0; 9.9e-17 and 2.0e-16; 0 | met |
| K6 saved files | K1 through `python -m simcase run` | the four files; `fields.npz` = the result bit for bit; every array a registry quantity or structural | met | met |
| K7 refusals | each item of "Refused"; the engine's interior-node and table refusals; a one-iteration cap; after meshing: the value limit, the mesher's tetrahedron limit, a selection with no faces, an engine `ValueError`, a convergence error, a constant wall unlike the start; `simcase run` on that wall; an error with a partial result; a wall at the wax's melting point on aluminium, and the same wall touching wax | path and code; `E-CONTRACT` at the entry; `E-SOLVE` with the time index; each after-meshing refusal coded at its path; the CLI prints `error E-CONTRACT at physics.pc.prescribed_temperature.x0` and exits 1; the partial-result output unchanged; the wall on aluminium accepted, on wax refused | met (the codes as listed above) | met |
| K8 warnings | inexact directions forced; K1's insulated faces | `W-PHASE-INEXACT` only when forced; `I-DEFAULT-BOUNDARY` on y1 and z0 | met | met |
| K10 (a) bound warning | the engine's case W6 as a document: 8 × 8 × 40 mm bar, extrude route, 2 mm, k 0.55 W/(m K), c 4e6 J/(m³ K), 293.15 K, z0 held at 293.15 K, convection 5000 W/(m² K) to 393.15 K on `top` (the engine's y1), times 0, 1, …, 10 s | every `W-PHASE-BOUNDS` with the engine's text; `temperature_bounds` = the engine's (floats bitwise), times = `time[time index]`; `causes` has `convection`, maximum > upper = 393.15 K | as registered: texts equal, floats bitwise, times right; causes `obtuse` and `convection`; 28.48 K above | met |
| K10 (a) count | as above | exactly one `W-PHASE-BOUNDS`, on the upper side | two: the upper side (28.48 K above) and the lower side (5.9e-3 K below 293.15 K at time index 5), as the engine itself warns on this mesh | **registered, not met** (see Limitations) |
| K10 (b) | K1 (both runs), K2 (both), K3 (a) | the kind's count = the direct engine call's count, expected 0 | 0 = 0 in every case | met |
| K10 (c) | K10 (a), and a patched engine that also issues a `UserWarning` | no `PhaseChange3DBoundWarning` escapes `run()`; the foreign warning escapes with its category, text and file | none escapes; the foreign one does | met |
| K10 (d) | K10 (a) through `simcase run --strict` | exit 3; with `accept` for `W-PHASE-BOUNDS` exit 0 | 3; 0 | met |
| K6 for K10 (a) | the K10 (a) run saved | `summary.json` parses with `json.loads` and has `temperature_bounds` | met | met |
| K16 melting range never reached | the K3 bar with its melting temperature at 600 K; K3 (a) | `I-PHASE-NOT-REACHED` once at `physics.pc`, naming the highest temperature and 600 K; absent in K3 (a) | once (283.15 K against 600 K); absent | met |
| K17 heat-step share | K1, K2, K3 (a), the wax cube, K10; a one-step K2; an insulated block of aluminium at 400 K beside wax at 326 K, 1800 s in 1, 3, 5 and 10 steps; the K3 bar heated then cooled (40 steps, the wall back to 263.15 K from the 21st time) | S, its step and time = those from `fields.npz` (`volumetric_enthalpy` and the lumped volumes), exactly; the note once where phase changes, absent and null in K10; S = 1.0 for one step; S defined in the insulated block; S ≤ 1 when the run heats then cools | equal in every run; K1 0.125 (step 10), K2 0.025, K3 (a) 0.030, the cube 0.175 (step 1), once each; K10 none, null; 1.0; block 1.0, 0.665, 0.546, 0.416 (its stored heat moves by 1e-14 J); heated then cooled 0.138 | met |
| K11 no step-size warning | every run of the tests, the 40 mm wax cube heated on one face (5,082 nodes, 120 steps of 90 s) and the 160 mm store with 1 h steps included; an `accept` of `W-PHASE-STEP`; the store table | no `W-PHASE-STEP`; `I-ACCEPT-UNUSED`; the table on the page in both languages | none (the cube gave 8.85 % before this change, its 450 wall nodes of 5,082); `I-ACCEPT-UNUSED` at `physics.pc.accept.W-PHASE-STEP`; the table is on both pages | met |
| K12 heat gained | the wax cube; also K1 | `heat_gained` = Σ Δt × (generated + reaction − outward) within 1e-10 of Σ Δt × `heat_rate_magnitude`, and = stored_heat[−1] − stored_heat[0] exactly | cube: 4,211.08 J (stored heat 755.08 J), 3.8e-16, exact; K1: 144.28 J, 6.3e-14, exact | met |
| K13 melted share | K1 (an inert block and a melting core), K2 | = the melted volume over the melting regions' volume, exactly, in total and per region; 1 at K2's last time; 0 at its first | equal; no share for the inert region; 1.0 and 0.0 | met |
| K14 conduction only | the wax cube, K3 (a); a box that never reaches its solidus; the inert consistent-mass K1 | `I-PHASE-CONDUCTION-ONLY` once at `physics.pc` in the first two, absent in the others | once, once; absent, absent | met |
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
| 9 | `W-PHASE-STEP` share at 0.5 | K8 | fell away with the rule: the kind raises no `W-PHASE-STEP` (K11) |
| 10 | `mass: "consistent"` passed as lumped | K1 (consistent run) | K1 (consistent run) |
| 11 | time 0 dropped from the nodal fields | K6, K2 | K6, K2, K1 |
| 12 | per-region initial temperature given to the other region | K1 | K1, K4, K5, K6 |
| 13 | the convergence error caught as a plain `ValueError` | K7 | K7 |
| 14 | the time and value limits off by one | K7 | K7 |
| 15 | `W-PHASE-INEXACT` never raised | K8 | K8 |
| 16 | `heat_flux` left out of the value count | K7 | K7 |
| 17 | the bound warning dropped | K10 (a) | K10 (a), (c), (d) |
| 18 | every warning of the solve swallowed | K10 (c) | K10 (c), (a), (d) |
| 19 | `minimum_at`'s time taken as `time[i + 1]` | K10 (a) | K10 (a) |
| 20 | `--strict` ignoring `W-PHASE-BOUNDS` (simulated: the kind writes the diagnostic as already acknowledged, since `--strict` has no list of its own to leave the code out of) | K10 (d) | K10 (d) |

| 21 | the old `W-PHASE-STEP` rule left in | K11 (the wax cube) | K11 |
| 24 | the CLI prints the message without the code | K7 CLI test | K7 CLI test |
| 25 | the wall mismatch left to the engine | K7 (code and path) | K7 |
| 26 | `heat_gained` taken as stored_heat[−1] | K12 | K12 |
| 27 | `melted_share` over all regions, not the melting ones | K13 (K1's two regions) | K13 |
| 28 | the note raised for an inert-only run | K14 | K14 |
| 29 | the melting-temperature rule over every boundary | K7 (the wall on aluminium) | K7 |

| 34 | `I-PHASE-NOT-REACHED` for a region that melts | K16 (K3 (a)) | K16 |
| 35 | S over the steps after the first only | K17 (one step) | K17 |
| 36 | S from signed sums | K17 (heated then cooled) | K17: its S against `fields.npz` (0.345 signed against 0.138); the S ≤ 1 check alone does not catch it on that run |
| 37 | S from the body's total stored heat | K17 (insulated block) | K17 |

Injections 30–33 were registered for a step warning that was withdrawn, and fell away with it.
Injections 22 and 23 were registered against a step-share rule that this kind no longer has, and fell away with it.
Injections 4 and 5 change the inputs, not the balance of the saved rates, so K4 still holds; K1 catches both.

## Limitations

- The engine is validated only on `box_mesh` and mapped-octant meshes ([its limitations](../galerkin/phase_change3d.md#limitations)).
  K3 (f) is this kind's one check on an unstructured `build_mesh3d` mesh.
- The engine's own gates include items it records as **registered, not met** (G1 and injection (d) among them, see
  [its gates](../galerkin/phase_change3d.md#gates)), and its [heavy tier](../galerkin/phase_change3d.md#heavy-tier) (meshes of 36,000 to 1,000,000 nodes)
  is the engine's; this kind's tests do not rerun it.
- **Registered, not met: K10 (a)'s count.** The engine's case W6 warns once, on the upper side, on its own
  `box_mesh`. Rebuilt as a document on the extrude route, the engine warns twice on the kind's mesh: the upper side
  (28.48 K above the ambient, convection named) and the lower side (5.9e-3 K below the start, at time index 5),
  with `obtuse` named too. The kind passes on both, as registered; only the expected count differs.
- The value limit counts the heat flux: at 151 times a mesh holds at most about 132,000 values per time
  (nodes + 3 × tetrahedra), so K3's n = 128 bar is refused.
- **Registered, not met: the time-step check's H4, H6 and H9** ([above](#the-time-step-check)): no bad run to try
  the advice on in cases 4, 5, 8 or 9; the joined second solve costs 0.877 of the run against 0.75; on the cycling
  wall at n = 256 the estimate rises by 0.67 % from 32 to 64 steps against a quarter cell's 0.55 %.
- One temperature per node at an interface; constant flux, convection, radiation and source; one source for the whole
  body; no natural convection in the melt, density change or supercooling; no Studio page.
