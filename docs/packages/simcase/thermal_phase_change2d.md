# Phase change on a rectangle (`thermal.phase_change2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/thermal_phase_change2d.md)

**At a glance**

- **What it does:** runs [galerkin's enthalpy-method phase change](../galerkin/phase_change.md) from a
  document. One material melts or freezes on one rectangle: solid and liquid conductivity and heat capacity, a
  volumetric latent heat, and a melting temperature or a mushy range. The results are temperature, liquid fraction,
  enthalpy, the latent and sensible parts of the stored heat, the melted area and each step's heat balance.
- **Headless:** Python and the CLI. Studio refuses the document with *Studio unsupported: thermal.phase_change2d is
  headless Python/CLI only*.
- **Limits:** one material, planar 2D, constant flux, convection and source, no radiation; the engine's
  registered, not met items apply (below, [front error](#front-error-mesh-and-time-step)).

```json
{"openphysics": "0.3", "name": "neumann_strip",
 "geometry": {"length_unit": "m", "depth": null, "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 0.01}},
 "materials": {"pcm": {"source": "the two-phase Neumann problem's nondimensional values (not a material)",
   "phase_change": {
     "solid":  {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1.5 J/(m^3 K)"},
     "liquid": {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1 J/(m^3 K)"},
     "volumetric_latent_heat": "10 J/m^3", "melting_temperature": "273.15 K"}}},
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
| `geometry` | One homogeneous rectangle: the flat block, or a version 1 `2d` component with no material and no features. A component with a background material or features is refused: *thermal.phase_change2d takes one material on a homogeneous rectangle, named by physics.<n>.material; region documents with several materials need an engine with region tables*. An axisymmetric component is refused. |
| `mesh.subdivision_count` | `[nx, ny]`, the structured `galerkin.rectangle_mesh` the engine was validated on (a 1D problem is a strip with `ny = 1`) |
| `materials.<m>.phase_change` | `solid` and `liquid`, each with `thermal_conductivity` and `volumetric_heat_capacity`; `volumetric_latent_heat` (≥ 0); and either `melting_temperature` (isothermal) or `solidus_temperature` and `liquidus_temperature` (solidus < liquidus). Read by this kind only. |
| `materials.<m>.source` | Required: physmat has no phase-change record, so the author gives the values and their source. A `physmat:` name is refused. |
| `physics.<n>.material` | The local material. A later version with several materials will take the version 1 region form, with `background.material` and feature materials, beside this rectangle form, as `thermal.transient2d` has both; this key does not carry over to it. |
| `physics.<n>.initial_temperature` | Uniform |
| `physics.<n>.prescribed_temperature` | Per side: a constant, or one value per study time (`{"unit": "K", "values": [...]}`) |
| `physics.<n>.inward_heat_flux`, `convection` | Per side, constant (`convection`: `heat_transfer_coefficient`, `ambient_temperature`) |
| `physics.<n>.heat_source_density` | Constant |
| `physics.<n>.mass` | `"lumped"` (default) or `"consistent"`. The consistent mass oscillates at a sharp front. |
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

## Limits

- One material on one rectangle. A phase-change material beside ordinary solids (a container, fins) needs several
  regions. galerkin now solves that (`solve_phase_change_heat_regions`), but this kind does not take regions yet.
- Planar only. Constant flux, convection and source; the prescribed temperature may be sampled per study time.
- No radiation, density change, flow in the melt, supercooling, or a partly melted initial state.
- The front error is not monotone in h (above). The consistent mass oscillates at sharp fronts.
- Steps are the requested ones; there is no adaptive stepping.
