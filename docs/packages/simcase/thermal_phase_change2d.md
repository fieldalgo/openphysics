# Phase change (`thermal.phase_change2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_phase_change2d.md)

**At a glance**

- **What it does:** runs [galerkin's enthalpy-method phase change](../galerkin/phase_change.md) from a
  document. One material melts or freezes on one rectangle: solid and liquid conductivity and heat capacity, a
  volumetric latent heat, and a melting temperature or a mushy range. The results are temperature, liquid fraction,
  enthalpy, the latent and sensible parts of the stored heat, the melted area and each step's heat balance.
- **Material regions:** a version 1 component with a background material and features runs several regions, each a
  melting material or an inert solid ([Material regions](#material-regions)): a paraffin slab inside an aluminium
  wall, for example.
- **Headless:** Python and the CLI. Studio refuses the document with *Studio unsupported: thermal.phase_change2d is
  headless Python/CLI only*.
- **Time steps:** a [second solve with other steps](#the-time-step-check) judges them. Silence is not a pass: a
  changed region fewer than 25 cells deep (a small box, a thin layer), or too few study times while it changes, gets
  no verdict, said by `I-TIME-STEP-NO-VERDICT` in the run's output; after a sudden wall the estimate is low (a pass
  at 2 % can mean about 3 %, and freezing was read at 0.6 to 0.9 of the error).
- **Limits:** planar 2D, constant flux, convection and source, no radiation; the engine's registered, not met
  items apply (below, [front error](#front-error-mesh-and-time-step)).

```json
{"openphysics": "0.3", "name": "Melting of a strip, Neumann's solution",
 "geometry": {"length_unit": "m", "depth": null, "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 0.01}},
 "materials": {"pcm": {"source": "the two-phase Neumann problem's nondimensional values (not a material)",
   "phase_change": {
     "solid":  {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": {"value": "1.5 J/(m^3 K)", "accept": {"W-MAGNITUDE": "nondimensional benchmark values"}}},
     "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": {"value": "1 J/(m^3 K)", "accept": {"W-MAGNITUDE": "nondimensional benchmark values"}}},
     "volumetric_latent_heat": {"value": "10 J/m^3", "accept": {"W-MAGNITUDE": "nondimensional benchmark values"}}, "melting_temperature": "273.15 K"}}},
 "physics": {"pc": {"type": "thermal.phase_change2d", "material": "pcm", "initial_temperature": "263.15 K",
   "prescribed_temperature": {"left": {"unit": "K", "values": [263.15, 283.15, 283.15, "..."]}}}},
 "mesh": {"subdivision_count": [400, 1]},
 "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.0003125, "..."]}}}
```

This is the shipped example `phase_change_neumann_strip` (`python -m simcase example phase_change_neumann_strip`):
the two-phase Neumann problem, 400 cells and 800 steps to 0.25 s.

## Document

| Key | Contract |
|---|---|
| `geometry` | One homogeneous rectangle: the flat block, or a version 1 `2d` component with no material and no features. A component with a background material or features is the [region form](#material-regions). An axisymmetric component is refused. |
| `mesh.subdivision_count` | `[nx, ny]`, the structured `galerkin.rectangle_mesh` the engine was validated on (a 1D problem is a strip with `ny = 1`) |
| `materials.<m>.phase_change` | `solid` and `liquid`, each with `thermal_conductivity` and `volumetric_heat_capacity`; `volumetric_latent_heat` (≥ 0); and either `melting_temperature` (isothermal) or `solidus_temperature` and `liquidus_temperature` (solidus < liquidus). Read by this kind only. |
| `materials.<m>.source` | Required: physmat has no phase-change record, so the author gives the values and their source. A `physmat:` name is refused. |
| `physics.<n>.material` | The local material. The [region form](#material-regions) takes its materials from `background.material` and the feature materials instead; this key is refused there. |
| `physics.<n>.initial_temperature` | Uniform |
| `physics.<n>.prescribed_temperature` | Per side: a constant, or one value per study time (`{"unit": "K", "values": [...]}`) |
| `physics.<n>.inward_heat_flux`, `convection` | Per side, constant (`convection`: `heat_transfer_coefficient`, `ambient_temperature`) |
| `physics.<n>.heat_source_density` | Constant |
| `physics.<n>.mass` | `"lumped"` (default) or `"consistent"`. The consistent mass oscillates at a sharp front. |
| `physics.<n>.time_step_check` | `true` or `false`: the [time-step check](#the-time-step-check), on by default (off by default in a sweep, fit, optimization or uncertainty point) |
| `study` | `{"type": "transient", "time": ...}` |

Unnamed sides are insulated. Refused by name, before the solve:
- radiation;
- k or c on the physics entry;
- a flux or convection on a side that holds a temperature;
- an initial or prescribed temperature equal to an isothermal melting temperature. The engine would start such a
  node solid, or could not fix its enthalpy.

**An initial temperature that differs from a constant wall temperature** is refused, as `thermal.transient2d` refuses
it ("initial t0 mismatch (32 eps bound); no projection"). The message gives the array to write instead, built from
the study times, for example *write "left": {"unit": "K", "values": [263.15, 283.15, 283.15]} (one value per study
time)*. The wall then steps at t = 0.

A step that does not converge is refused at `physics.<n>` (`E-DOMAIN`), with the step's end time, its index and the
engine's reason.

## Range warnings

Three slips in a phase-change record would otherwise pass in silence. Each one is a warning, never a refusal, so
a real exotic value is acknowledged on the value, as for any `W-MAGNITUDE`:
`{"value": "2e5 J/m^3", "accept": {"W-MAGNITUDE": "<reason>"}}`.
Each slip is caught at its own path, in this kind, its region form and
[`thermal.phase_change3d`](thermal_phase_change3d.md#range-warnings), because they share the record check:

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

`thermal.phase_change2d-result-v1`, saved as `summary.json`, `fields.npz`, `model.json` and `log.txt`.

- Per time: `temperature`, `liquid_fraction` and `volumetric_enthalpy` at the nodes; `heat_flux` per triangle.
- `stored_heat_per_depth` (1ᵀ M H), split as `latent_heat_per_depth` = Σ wᵢ fᵢ L (w the lumped nodal weights) and
  `sensible_heat_per_depth` = the rest.
- `melted_area` = Σ wᵢ fᵢ (m²) and `melted_length` = that area divided by the height. The melted length is the
  front's position only for a straight front parallel to the y sides; elsewhere it is a mean.
- Per step:
  - the engine's heat rates;
  - `heat_rate_imbalance_per_depth` = storage − generated − reaction + outward prescribed + outward convective. The
    summary gives its largest value relative to the step's largest summed rate.
- `iteration_count` per step.
- The summary's material block is keyed by region, with the one region `domain`.

**W-PHASE-STEP.** When more than 5 % of the nodes go from fully solid to fully liquid (or back) within one step, the
result carries one warning at `study.time`. It names the worst step's end time and share, and how many steps are over
5 %, for example *in the step ending at 36000 s, 100 % of the nodes went from solid to liquid (or back) within the
step (1 such step over 5 %); the front position is resolved by the steps, not inside them; take smaller steps*. The
heat is still kept (D8 below); the front between two saved times is not.

The same warning is given when more than 10 % of the melting material melts or freezes within one step. Many nodes can then each melt a part, so none
crosses the whole range: a layer behind a wall melted from 4 to 40 % in one step, 57 % in the result, without a word. The summary's `phase_step` gives both shares.
Registered on 719 random strips and layered walls against separately written finite volumes: all 4 melted shares more than 10 % off were
warned, and 29 of the 30 more than 5 % off (gate: at most 10 % missed).
The share is of the whole material, so a thin layer that has just begun to melt can be wrong without a word: in an independent review 10 of the 20
runs whose front was more than 10 % off had no warning, the worst 43 % off. For the early front, halve the first steps and compare.

**The temperature of a heated wall lags.** A wall under a flux, a convection or a source stays at the melting temperature until its first node is fully melted,
while the real wall warms from the start. The lag is up to about q h/(2 k), k that of the new phase and h the element: 12.7 K with 2 mm
elements in a 20 mm paraffin slab under 2 kW/m² (k = 0.15 W/(m K)), 6.3 K with 1 mm and 3.0 K with 0.5 mm. It fades as the front moves on (0.1 K at the
end of that run), and nothing warns of it. Where the wall's temperature matters early, make the elements there thin enough for q h/(2 k).

### The time-step check

Every run with more than one step is solved a second time, with every two neighbouring steps joined or, when the
number of steps is odd, a pair of steps differs by more than 1.5 times or a prescribed list would skip a value, with
every step split in two, and the area that changed phase is compared. This is
the check of [`thermal.phase_change3d`](thermal_phase_change3d.md#the-time-step-check), with the area per metre of
depth in place of the volume and the triangles in place of the tetrahedra, in both forms. `W-TIME-STEP` warns at
`study.time` when the estimate e exceeds 2 % of the largest changed area and names a number of uniform steps;
`I-TIME-STEP-NO-VERDICT` gives its reason (one step, nothing changed, less than 1 % of the melting area, fewer than
three compared times while it changes, a changed region fewer than 25 cells deep), and, when the estimate is above 2 %, the estimate and that the steps are not to be trusted; `time_step_check: false` turns it off with `I-TIME-STEP-CHECK-OFF`. The summary
gains `time_step_check`, and the log says before the second solve what it adds. `W-PHASE-STEP` stays as it was. Its
validation is the 3D page's, whose case 10 is this kind's strip at 256 and 512 cells.

## Front error: mesh and time step

The enthalpy method on a fixed grid moves the front in steps of cells. The error depends on where the front lies
inside a cell when the result is compared, so it does **not** fall monotonically with h. galerkin registered these
convergence orders and did not meet them (see [its validation](../galerkin/phase_change.md#validation)):

| Engine check | What it found | What it means here |
|---|---|---|
| P1, P2: one- and two-phase Neumann, refining h and dt together | every magnitude passes; pairwise orders 0.789 (melted length) and 0.789 or −0.15 (temperature L2) miss 0.8 | halving h may not halve the front error: compare two meshes, not one |
| P3: dt alone at fixed h | first order, clean (0.98, 1.00) | refine dt to settle the time error at a fixed mesh |
| P6: a mushy range | a width of 0.4 K moves the melted length by 1.32e-2 | keep a mushy width at or below about 2 % of the driving temperature difference if 1 % of front position matters |
| P7: a distorted mesh | melted-length order −0.242 | on a non-uniform mesh, check the front on two meshes |

Measured with this kind (D2 below, the shipped problem, h and dt halved together, compared at 0.25 s):

| cells n (h) | steps | melted length error | temperature error, L2 | nodal maximum | wall heat |
|---|---|---|---|---|---|
| 100 (40 mm) | 200 | 4.84e-3 | 1.88e-3 | 9.18e-3 | 1.61e-3 |
| 200 (20 mm) | 400 | 1.20e-2 | 5.95e-4 | 3.11e-3 | 8.41e-4 |
| 400 (10 mm) | 800 | 5.19e-3 | 3.18e-4 | 2.33e-3 | 4.41e-4 |

The melted length's error rises from 100 to 200 cells and falls again at 400, as P1 and P2 warn. The temperature and
wall-heat errors fall. At early times the wall's jump at t = 0 dominates: at 400 cells the melted length's error is
1.22e-3, 9.57e-3 and 5.19e-3 at 0.05, 0.1 and 0.25 s.

## Validation (2026-12-22)

[Published problems as documents](published_problems.md) compares this page's documents with published values.

Registered before the implementation (registration and amendments 1 and 2), with amendment 3 post hoc; tests in
`tests/simcase/test_thermal_phase_change2d.py`.

| Check | Gate | Measured | |
|---|---|---|---|
| D1 document = engine, with four different k and c, isothermal and mushy | ≤ 1e-12 relative | 0.0 (bit for bit on Linux) | met |
| D1 fault injections: solid and liquid swapped, k and c swapped | D1 fails | fails | met |
| D2 two-phase Neumann, 400 cells, 800 steps, at 0.25 s | melted length ≤ 1e-2, L2 ≤ 5e-3, max ≤ 2e-2, wall heat ≤ 1e-2 | 5.19e-3, 3.18e-4, 2.33e-3, 4.41e-4 | met |
| D3 the same problem in mm, degC, ms, W/(cm K) and MJ | ≤ 1e-12 relative; save and load equal | met | met |
| D4 heat: each step's imbalance, the cumulative balance, latent + sensible = stored | ≤ 1e-12 | largest step imbalance 7.7e-14 | met |
| D5 L = 0, equal phases, consistent mass, against `thermal.transient2d` | ≤ 1e-10 | met | met |
| D6 refusals by name before the solve; a non-converging step named | as listed | met | met |
| D7 slot table, Studio's headless refusal | as listed | met | met |
| D8 flux-heated strip from 10 K below to 10 K above the melting range, 200 steps (isothermal) | heat kept ≤ 1e-12; latent = L × area; no W-PHASE-STEP | met | met |
| D8 the same in ONE step (isothermal and mushy) | latent = L × area; W-PHASE-STEP | met (latent 1.2e-15) | met |
| D8 one-step heat kept | ≤ 1e-12 | 1.45e-11 (isothermal) and 1.77e-11 (mushy) on the engine it was registered on; 6.6e-14 with the engine's edge-form conduction (post hoc) | **registered, not met** on the registered engine; met post hoc |
| D8 mushy strip in 200 steps | runs | with galerkin's cap of 50 iterations the step ending at 1980 s stopped; with the cap raised (post hoc) it converges (at most 173 iterations in a step) and keeps its heat to 2.3e-13 | **registered, not met** with the registered engine; met post hoc |

The one-step energy error was the rounding of the engine's conduction term K1 u, with u of about 2000 W/m here, not
its Newton stopping test. galerkin now evaluates that term edge by edge, which keeps the one-step runs to 6.6e-14 on
both OpenBLAS kernels. The engine adopted it post hoc, after the registered remedies failed (see
[the engine page](../galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)).

The mushy 200-step strip stopped at galerkin's cap of 50 Newton iterations while the step was still converging. Near
the front the line search took short steps, and the residual fell about 1 % per iteration. An independent review
found the same cap stopping an ordinary ice block. galerkin now allows 1000 iterations plus 8 per free node (post hoc,
after this check had been recorded as unmet). The strip converges and keeps its heat to 2.3e-13. The earlier
explanation, that nearly every node crosses the melting range in one step, was wrong for the converged steps. It
holds only for the trial Newton steps inside an iteration
([the engine page](../galerkin/phase_change.md#the-conduction-sum-and-the-newton-failures)).

Amendment 3 records two post hoc changes, made after a first run:
- D3 uses MJ instead of kJ, which the registry does not accept for these quantities.
- The D8 strip is 0.1 m by 10 mm with k = 200 W/(m K) in both phases. The first choice, k_l = 0.5 W/(m K) on a 1 mm
  strip, never melted its far end and did not converge in one step.

## Material regions

A version 1 `2d` component with a `background.material` and features with materials is the region form. It runs
[`solve_phase_change_heat_regions`](../galerkin/phase_change.md) on the region mesher's mesh. Each region is a
melting material or an inert solid.

```json
{"openphysics": "0.3", "name": "Paraffin melting in an aluminium wall",
 "geometry": {"version": 1, "components": {"wall": {
   "dimension": "2d", "length_unit": "m", "depth": null,
   "domain": {"xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.01},
   "background": {"material": "aluminium"},
   "features": [{"name": "paraffin", "type": "rect", "x": 0.005, "y": 0.002, "w": 0.02, "h": 0.006,
                 "material": "paraffin"}]}}},
 "materials": {
   "aluminium": {"thermal_conductivity": "200 W/(m K)", "volumetric_heat_capacity": "2.4e6 J/(m^3 K)",
                 "source": "illustrative values for an aluminium alloy (not measured data)"},
   "paraffin": {"source": "illustrative values for a paraffin wax (not measured data)", "phase_change": {
     "solid":  {"thermal_conductivity": "0.24 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"},
     "liquid": {"thermal_conductivity": "0.15 W/(m K)", "volumetric_heat_capacity": "1.9e6 J/(m^3 K)"},
     "volumetric_latent_heat": "1.9e8 J/m^3", "solidus_temperature": "300 K", "liquidus_temperature": "302 K"}}},
 "physics": {"pc": {"type": "thermal.phase_change2d", "initial_temperature": "295 K",
                    "inward_heat_flux": {"left": "2000.0 W/m^2"}}},
 "mesh": {"element_size": "0.001 m"},
 "study": {"type": "transient", "time": {"unit": "s", "values": [0, 2.5, 5, "..."]}}}
```

This is the shipped example `phase_change_paraffin_in_aluminium`: a 20 mm by 6 mm paraffin slab inside a 30 mm by
10 mm aluminium wall, heated on the left by 2 kW/m² from 295 K. It runs 240 steps of 2.5 s to 600 s. The values are
illustrative, not measured data. About 34 % of the slab melts, and the run takes about 3 s on one thread.

### Document

| Key | Contract |
|---|---|
| `geometry` | Exactly one version 1 `2d` component. `background.material` names a material; a void background is refused. Every area feature needs a material; a void feature is refused. The feature types and finalize modes are those the region mesher compiles; `length_unit` and `depth` as in the other 2D kinds. |
| `mesh` | `element_size`, `minimum_angle`, `controls` and per-feature `mesh_size`, as `thermal.transient2d` takes them. `mesh.subdivision_count` is refused. |
| `materials.<m>` | Either a **phase-change record** (`phase_change` and `source`, as in the rectangle form; k is one constant per phase, and a table of k by phase is refused) or an **inert record** (`thermal_conductivity` and `volumetric_heat_capacity`). An inert k may be a `temperature_table`: the engine integrates it exactly and refuses a temperature outside it. A record with both forms, or an inert record without c, is refused. |
| `physics.<n>.material` | Refused: the regions' materials come from geometry. The refusal is at this key and at the component's `background.material`. |
| `physics.<n>.initial_temperature` | Uniform, or one value per region: `{"background": ..., "<feature name>": ...}`, every region named. |
| `physics.<n>.prescribed_temperature` | On exterior boundary names (domain sides, exterior tags such as `outer`, exterior selections): a constant, or one value per study time. A node on two of these boundaries (a corner, a side and a selection of it) takes their value when the two agree at every study time; otherwise the document is refused (*already carries another temperature*). |
| `physics.<n>.inward_heat_flux`, `convection` | Constants on exterior boundary names. |
| `physics.<n>.heat_source_density` | One constant for the whole domain; a value per region is refused. |
| `physics.<n>.mass` | `"lumped"` (default) or `"consistent"`. Consistent mass is refused at `physics.<n>.mass` with the engine's reason when a node shared by regions belongs to a region with latent heat. |
| `physics.<n>.time_step_check` | As in the rectangle form: the [time-step check](#the-time-step-check) over the melting regions |

**The start by region.** With one value per region, each node's unknown is set directly to
H̄ᵢ = Σ_r wᵢʳ H_r(T_r) / wᵢ. Here wᵢʳ is the node's lumped weight from region r's triangles, and each region is at
its own temperature. The node's value is not set from a temperature, so a node shared by regions can start partly
melted on an isothermal plateau. The result's temperature and liquid fraction at the first time are the node law's
values for that H̄. An inert region's H is c (T − T_ref), with T_ref its own initial temperature. A region's value
exactly at its own isothermal melting temperature is refused, with the region named. A region's own initial heat can
be checked only on the nodes it does not share: at a shared node all regions have one temperature, so the start
moves some heat between regions there, and only the total is kept.

**A wall at the start.** At the first time, a prescribed value must agree, within 32 eps, with the start of every
region that touches the boundary's nodes. Otherwise the document is refused before the solve. When those regions
start at one temperature, the message gives the per-time array to write. When they start apart, it asks for one
start.

**A wall at a melting temperature.** A wall held, at any study time, at the isothermal melting temperature of a region
that touches its nodes is refused before the solve, with the region named: a fixed node there has no single enthalpy.
Regions the wall does not touch are not asked, so a wall on aluminium may sit at the melting temperature of a wax
inside it.

Refused by name, before the solve: an axisymmetric or 3D component, or more than one component; a boundary name that
lies on an interface between two regions (*lies on an interface between two regions*: interface data is not taken);
an unknown boundary name; boundary data on a name without mesh edges, such as `outer` without a void border or an
optional selection that selects nothing (*no mesh edge lies on*); a flux or convection on a boundary that holds a
temperature; two names in one group on
the same mesh edges, such as a side and a selection of all or part of it (*share mesh edges*: the flux or convection
would act twice); a flux or convection on edges that another name holds at a temperature (*shares mesh edges with the
prescribed-temperature boundary*); an initial temperature per
region that leaves a region out or names an unknown one; radiation, an affine initial temperature, a time-dependent
flux, convection or source; `results.plots`. Each refusal of the rectangle form applies too.

The refusals that need the mesh (a wall at a melting temperature, names that share edges, a name without edges) are
made by `run`, after meshing. `simcase validate` cannot see them; it notes the first two with `I-CHECKED-AT-RUN` at the
key and still exits 0.

### Results

`thermal.phase_change2d-regions-result-v1` (layout `thermal-phase-change2d-regions-p1-nodes-v1`), saved as
`summary.json`, `fields.npz`, `model.json` and `log.txt`.

- Per time: `temperature`, `liquid_fraction` and `volumetric_enthalpy` at the nodes; `heat_flux` per triangle. At a
  node shared by regions they are the mixture values: all regions there share one temperature.
- `triangle_regions`: each triangle's region index, in the order of the summary's `mesh.regions` (the feature names,
  then `background`).
- Per time and region (one column per region): `latent_heat_per_depth` = Σᵢ wᵢʳ L_r f_r,ᵢ,
  `sensible_heat_per_depth` = the region's stored heat minus that, and `melted_area` = Σᵢ wᵢʳ f_r,ᵢ. Their sum is
  the region's stored heat; `stored_heat_per_depth` is the total over regions.
- The summary's `regions` block is keyed by region name: material, `kind` (`phase_change` or `inert`), the last
  time's latent and sensible heat and melted area, and the phase-change values.
- The step rates, `heat_rate_imbalance_per_depth` and `iteration_count`, as in the rectangle form. The summary's
  largest relative step imbalance divides by the step's largest summed rate or region storage rate. Heat flowing
  from one region into another in an insulated document leaves every summed rate at rounding level. This
  scale was chosen after the K2b balance check first failed with it: post hoc.
- W-PHASE-STEP as in the rectangle form, counted over the nodes and the material of the melting regions.

### Validation of the region form (2026-12-23)

Registered before the region code of the kind (registration and its amendment 1); tests in
`tests/simcase/test_thermal_phase_change2d_regions.py`. One thread, OpenBLAS Haswell, SkylakeX and the no-AVX-512
mode.

| Check | Gate | Measured | |
|---|---|---|---|
| K1 the shipped example = the engine with the test's own values, on the document's mesh | ≤ 1e-12 relative | 0.0 (bit for bit on Linux) | met |
| K2 contact melting (substrate k 4, c 2 at 300 K; PCM k_s 2, c_s 1.5, k_l 1, c_l 1, L 10, T_m 273.15 K at 263.15 K), element 0.015 m on a 12 m by 0.03 m strip, 800 steps to 0.25 s, start by region | front ≤ 1e-2, T_c ≤ 1e-2, L2 ≤ 5e-3, max ≤ 2e-2 | 3.80e-3, 4.97e-5, 6.09e-5, 5.78e-4 (4105 nodes, 11 s) | met |
| K2 coarse: element 0.06 m on a 0.06 m high strip, 200 steps | front ≤ 5e-2, T_c ≤ 2e-2, L2 ≤ 1e-2, max ≤ 5e-2 | 1.24e-2, 1.14e-4, 1.86e-4, 1.44e-3 (769 nodes, 0.6 s) | met |
| K2b (i) a shared node's start against H̄ by hand; the initial stored heat against Σ_r Σᵢ wᵢʳ H_r(T_r) | ≤ 1e-12 | met | met |
| K2b (ii) a shared node started half melted (fraction 0.5, the PCM start chosen from H̄ alone): H̄, the initial heat, one step's balance, each region's heat on its unshared nodes | ≤ 1e-12 | met; 6.18e-3 J/m moved from the substrate to the PCM at shared nodes (reported) | met |
| K2b injection: the same start rebuilt from the nodal temperatures alone | fails the total-heat gate | fails | met |
| K3 per region, latent + sensible = stored = Σᵢ wᵢʳ H_r(Tᵢ) written in the test; regions sum to the total; step balance | ≤ 1e-12 | largest step imbalance 6.4e-15; regions against the total 1.0e-15 | met |
| K4 K1's document in mm, degC, ms, W/(cm K) and MJ; save, load and re-run | ≤ 1e-12 relative | 0.0 (bit for bit) | met |
| K5 the rectangle form unchanged: D1–D8 pass unchanged, the rectangle example's arrays before and after | bit-identical | identical; result format v1 | met |
| K6 refusals with code and path before the solve, with the two wall tests of amendment A2 | as listed | met | met |
| K7 the shipped example on one thread | < 60 s; melted area monotone; K3 | 3.2 s; monotone; heat put in kept to 1.5e-15 | met |
| K7b slot table, units closure, Studio's headless refusal, capability table, provider manifest | their tests pass | met | met |
| K8 every new test in the three kernel modes | the same verdicts | the same verdicts; SkylakeX differs from the other two from the 13th significant digit (K2's front 3.799856775338807e-3 against …659e-3) | met |

Not registered and added with the tests: a fault injection (the two regions' materials swapped) that makes K1 fail,
and a second document checked against the engine like K1. That document has a wall temperature per time, convection,
a source, a start by region and a tabled k, with a 306 K wall. With galerkin's earlier cap of 50 Newton iterations
that wall failed to converge, and a 299 K wall was used. With the cap raised the 306 K wall converges (at most 63
iterations in a step), and it is the one tested.

**The example's settings were chosen after failed runs that were the iteration cap.** With galerkin's earlier cap
of 50 Newton iterations, the first draft (20 kW/m², 10 s steps) stopped in the step ending at 20 s. At 2 kW/m² on a
1 mm mesh, 10 s steps stopped at 160 s, and a 0.5 mm mesh with 5 s steps stopped at 155 s. With the cap raised, every
one of these runs converges: at most 130, 82 and 131 iterations in a step. The 20 kW/m² draft melts the whole slab,
so the shipped example keeps 2 kW/m², with 2.5 s steps at most 17 iterations.

### Limits of the region form

- One temperature per node at an interface: no contact resistance, and a node's region shares are mixed.
- Boundary data on exterior names only; one source for the whole domain; constant k per phase in a phase-change
  record.
- A step near an isothermal front can need many Newton iterations, more on finer meshes. A step that reaches the
  engine's cap (1000 plus 8 per free node) is refused by name.
- A feature fully covered by later features has no triangles. The run log names it (*shapes fully covered by later
  shapes*), as the other region kinds do; there is no warning diagnostic.
- No Studio screens, no axisymmetric form, and no physmat phase-change records. The 3D form is
  [`thermal.phase_change3d`](thermal_phase_change3d.md).

## Limits

- The rectangle form takes one material on one rectangle; several materials take the [region form](#material-regions).
- Planar only. Constant flux, convection and source; the prescribed temperature may be sampled per study time.
- No radiation, density change, flow in the melt, supercooling, or a partly melted initial state.
- The front error is not monotone in h (above). The consistent mass oscillates at sharp fronts.
- Steps are the requested ones; there is no adaptive stepping.
