# Phase-field brittle fracture of a 3D component (`mechanics.phase_field_fracture3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_phase_field_fracture3d.md)

[Documentation home](../../README.md)

`mechanics.phase_field_fracture3d` follows a brittle crack through one `3d` component of a version 1 geometry
block along a path of load factors. The crack path is not given: a damage field d (0 intact, 1 broken) grows where
the regularised Griffith energy says it should. The solve is
[`galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d`](../galerkin/phase_field_fracture3d.md) on linear
tetrahedra. It is the kind `phase_field_fracture3d`, the 3D counterpart of
[`mechanics.phase_field_fracture2d`](mechanics_phase_field_fracture2d.md), whose key names it keeps wherever the
meaning is the same. Geometry, the 3D mesh routes, boundary names, `supports`, `prescribed_displacement` and
`traction` are those of the 3D mechanics kinds ([`mechanics.elasticity3d`](mechanics_elasticity3d.md) and
[`mechanics.plasticity3d`](mechanics_plasticity3d.md)). Before the solve the kind estimates the size of the saved
results and the run cost. Studio does not open this kind.

```json
{
  "openphysics": "0.3",
  "name": "Edge-cracked glass slab pulled below its crack's onset",
  "geometry": {"version": 1, "components": {"slab": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 0.1},
    "background": {"material": null},
    "features": [{"name": "slab", "type": "layers", "z0": 0,
                  "layers": [{"name": "glass", "thickness": 0.1, "material": "glass"}]}]}}},
  "materials": {"glass": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.22,
                          "critical_energy_release_rate": "8 N/m"}},
  "physics": {"crack": {"type": "mechanics.phase_field_fracture3d",
    "crack_density": "AT2", "split": "volumetric-deviatoric", "length_scale": "0.2 mm",
    "supports": {"bottom": "fixed", "z0": "roller", "z1": "roller"},
    "prescribed_displacement": {"top": {"y": "20 nm"}},
    "initial_cracks": [{"polygon": [["0 mm", "0 mm", "0 mm"], ["0.3 mm", "0 mm", "0 mm"],
                                    ["0.3 mm", "0 mm", "0.1 mm"], ["0 mm", "0 mm", "0.1 mm"]]}],
    "load_factors": {"values": [0.5, 1.0]},
    "save_history": "damage"}},
  "mesh": {"element_size": "0.07 mm"}
}
```

This is `examples/simcase/phase_field_edge_crack3d.json`. A 1 × 2 × 0.1 mm glass slab with an edge crack of
0.3 mm through its thickness is held on its bottom face and in z on both faces (plane strain) and its top is raised
in two steps, both far below the load at which the crack runs (the Griffith displacement of the sharp notch
is 0.68 µm). The slab takes the extrude route (one `layers`
feature): a uniform mesh of 12,288 tetrahedra and 3,219 nodes whose longest edge is 0.40 l, so the run gives no
warning. It takes 3 and 2 staggered iterations and about 10 s on one thread.

```python
from simcase import Document, run
result = run(Document.load("phase_field_edge_crack3d.json"))
result.damage, result.displacement                          # at the end of the path: (N,), (N, 3) m
result.solid.damage_history                                 # (K, N): every load factor
result.reaction_by_boundary()["top"]                        # (K, 3) N: the reaction curve
result.summary()["steps"]                                   # per factor: iterations, solver, reactions, energies
result.storage, result.cost                                 # the estimates made before the solve
result.save("out/")                                         # summary.json, fields.npz, model.json, log.txt
```

`simcase.check_phase_field_fracture3d(document, mesh)` makes every check of the run before the solve and returns
the estimates and the diagnostics without solving; `simcase.solve_phase_field_fracture3d(document, mesh)` solves on
an existing mesh (`simcase.mechanics_fracture3d.fracture3d_mesh(document)` builds it).

## Keys

None of the regularisation keys has a default: the length scale, the crack density, the split and the toughness
decide the answer, so a document states them.

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | as the 3D mechanics kinds |
| `materials.<m>.critical_energy_release_rate` | required, > 0: the Griffith toughness Gc (`N/m`, `kN/m` or `kJ/m^2`) |
| `physics.<name>.crack_density` | required: `"AT1"` (an elastic stage, then damage) or `"AT2"` (damage from the first load) |
| `physics.<name>.split` | required: `"none"`, `"volumetric-deviatoric"` or `"spectral"`. The run warns at this path: `W-CRACK-CLOSING` when a crack is pressed shut or sheared and `"none"` or `"volumetric-deviatoric"` drops at least 1 % of the strain energy within 3 l of the broken band as lost contact (where it is pressed shut the reaction is too low: on the engine page's pressed edge crack 0.67 and 0.73 of the intact reaction, spectral 0.97; with `"none"` it also comes where the band slides, a flat edge crack sheared along itself, an opened and slid crack, a through crack slid along itself, and the reaction may then be right); `W-BAND-LOCKING`, with any split, when the band carries a traction a frictionless crack cannot, at least 1 % of that energy (the reaction is too large: spectral 12.3 times the intact normal force on a through crack sheared 100 nm and pressed 1 nm), and also, where no crack is closed, when the energy at the given loads of `"volumetric-deviatoric"` or `"spectral"` differs by more than 5 % from split `"none"` with the same damage (D = (Π_s − Π_n) / max(E_s, E_n), Π the strain energy less the work of the loads; near 5 % this can differ from a force comparison; spectral 1.6 % on the example slab at l = 0.36 mm, silent; a through crack pulled open is silent, see the engine page) |
| `physics.<name>.length_scale` | required, > 0: the regularisation length l, the width of the damage band |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`, the 3D mechanics kinds' rule |
| `physics.<name>.prescribed_displacement` | `{boundary: {"x"?: L, "y"?: L, "z"?: L}}` at load factor 1, as `mechanics.plasticity3d`; supports and prescribed displacements together hold every rigid motion |
| `physics.<name>.traction` | `{boundary: [tx, ty, tz]}` at load factor 1, a fixed global vector |
| `physics.<name>.load_factors` | required: 1 to 500 finite numbers; every prescribed displacement and traction is multiplied by each in turn (it may fall: unloading) |
| `physics.<name>.initial_cracks` | 0 to 20 planar convex polygons `{"polygon": [[x, y, z], ...]}` of 3 to 16 vertices (lengths with units) |
| `physics.<name>.residual_stiffness` | k in [0, 0.01], absent 1e-6 |
| `physics.<name>.damage_tolerance`, `energy_tolerance` | the staggered stopping rule, absent 1e-4 and 1e-8 (the 3D engine's defaults) |
| `physics.<name>.staggered_iteration_limit` | at least 1, absent 2000: the iterations of one load step |
| `physics.<name>.linear_solver` | `"auto"` (absent: SuperLU up to 60,000 free displacement unknowns, AMG-CG above), `"direct"` or `"amg-cg"` (needs PyAMG, `galerkin[amg]`) |
| `physics.<name>.save_history` | `"damage"` (absent), `"all"` or `"none"`: the per-step fields `fields.npz` keeps |
| `physics.<name>.maximum_saved_bytes` | at least 1, absent 1 GiB: the largest `fields.npz` (uncompressed) |
| `physics.<name>.accept` | `{code: reason}`: acknowledges a warning for `--strict`, which refuses every warning the run adds (`W-RESOLUTION`, `W-LENGTH-SCALE`, `W-LOAD-STEP`, `W-CRACK-CLOSING`, `W-BAND-LOCKING`, `W-STRENGTH`, `W-POISSON`, `W-PHASE-FIELD-STORAGE`, `W-PHASE-FIELD-COST`; `W-PHASE-FIELD-ENGINE` by `{class or text: reason}`); every physics entry takes it |
| `mesh.element_size`, `mesh.controls` | the 3D routes; refine where a crack may run (a box feature of the same material with its own `element_size`) |

The component has one material (void features are holes). A second material, `plane`, `gauge_pressure`, a body
force, gravity, heat keys, `element_order`, `staggered_scheme` (the 3D engine has alternate minimisation only) and
the material constants on the physics entry are refused by name. Absent optional keys are listed in
`defaults_applied`.

## Initial cracks

A polygon becomes held damage. Before meshing, each polygon is checked: 3 to 16 vertices inside the domain's box,
an area, its vertices within 1e-9 of its size of one plane, and convex in the order given (`E-DOMAIN` at
`physics.<name>.initial_cracks[i].polygon`). After meshing, every tetrahedron whose section by the polygon's plane
overlaps the polygon in a positive area is found, and its longest edge r is taken (the largest over the crossed
tetrahedra). The hold reaches r past the polygon, so each edge that lies inside the body is first moved in by r,
within the crack's plane: the held crack is as large as written. An edge on the body's boundary stays, and so does
an edge on another initial crack (a joint: a crack written in two pieces holds like one). The damage is held at 1,
from the first load factor, on every node within r of that polygon, so every tetrahedron the held part crosses is
broken on all its nodes; the tetrahedra between it and the written edge are not. A polygon that the moved edges
leave no area of is refused (`E-DOMAIN` at `physics.<name>.initial_cracks[i]`; the message names the size it
needs, more than r in from each such edge), as is one that leaves the meshed body (it crosses a void or runs
outside); its edges may lie on the boundary.

The band is one to two elements on each side of the polygon. Its energy is reported, not hidden: per crack the
summary gives `hold_radius`, `held_nodes`, `crossed_tetrahedra`, `inner_edges_moved` and `held_band_toughness`, the surface energy per
area of a band of half-width r with the optimal profile outside it, Gc (1 + 2 r / (c_w l)) (c_w = 2 for AT2, 8/3
for AT1). In the example r = 0.080 mm and the band's toughness is 11.2 N/m against Gc = 8 N/m (1.40 times).
`fields.npz` holds the `initial_damage` (1 on the held nodes).

## Size and cost before the solve

The run meshes once (the 3D mesh estimate `E-MESH-ESTIMATE` at `mesh.element_count_limit` comes first, as in
every 3D kind) and then, before any solve:

- refuses a mesh of more than 200,000 tetrahedra (`E-DOMAIN` at `mesh.element_size`). The engine API,
  `galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d`, accepts up to 600,000 tetrahedra (its
  `MAX_TETS`) for anyone who calls it directly;
- refuses more free displacement unknowns than the engine's `MAX_FREE_DOFS` (300,000; `E-DOMAIN` at `mesh`) and a
  forced `"direct"` above its `DIRECT_FORCED_LIMIT` (120,000; `E-DOMAIN` at `physics.<name>.linear_solver`);
- builds the supports and prescribed displacements, checks the rigid motions and the loads, and the held damage;
- estimates the saved size: `I-PHASE-FIELD-STORAGE` at `physics.<name>.save_history` gives the bytes of
  `fields.npz` (uncompressed: the node coordinates, tetrahedra, regions, the last displacement, damage and stress,
  the initial damage and the histories `save_history` asks for, counted exactly, and the summary metadata,
  estimated) for each `save_history`, the node and step counts, and the engine's in-memory histories (load factors
  × nodes × 7 × 8 bytes). Above a quarter of `maximum_saved_bytes` it warns `W-PHASE-FIELD-STORAGE`; above it,
  `E-PHASE-FIELD-STORAGE` names the three ways down (fewer `load_factors`, `save_history` `"damage"` or `"none"`, a
  coarser `mesh.element_size`) and the key to raise. Histories above the engine's `HISTORY_LIMIT_BYTES` (2 GiB in
  memory) are `E-PHASE-FIELD-STORAGE` at `physics.<name>.load_factors`, with the engine's figure;
- estimates the cost: `I-PHASE-FIELD-COST` at `mesh` gives the tetrahedra, the free unknowns, the solver `"auto"`
  takes, the seconds per staggered iteration, a step below a crack's onset (10 iterations) and a step in which a
  crack starts (up to 2,000, the iteration limit), and the peak memory with the histories; it adds that on small
  meshes (below about 10,000 tetrahedra) the estimate is a lower bound (the summary's `estimates` says so too, with
  `lower_bound`). It warns
  `W-PHASE-FIELD-COST` above 50,000 tetrahedra (the engine page's practical size) or when the onset step is
  estimated above one hour; there is no refusal by time;
- warns `W-RESOLUTION` at `mesh` when the longest tetrahedron edge exceeds l/2, with the ratio.

The cost estimate interpolates the engine page's measured table ([cost and practical
size](../galerkin/phase_field_fracture3d.md#cost-and-practical-size), one thread): seconds per staggered
iteration through 48,000 tetrahedra at 10.1 s and 196,608 at 178.8 s for the direct solve, and 196,608 at 19.0 s
and 511,104 at 120 s for AMG-CG, linear in log-log between a solver's two points and extended by that segment
beyond them; a split other than `"none"` multiplies it by the table's spectral ratio, 30.2 / 19.0 (both splits
assemble their stiffness at every Newton iteration). The memory is 0.8 GB × tetrahedra / 48,000 in the direct
range and 2.1 GB × tetrahedra / 196,608 in the AMG-CG range, plus the histories. Every estimated time is based on
the machine that measured the engine's cost table; it is a guide, not a promise, and the log reports the measured
time per iteration beside it.

## Run

The runner calls `solve_phase_field_fracture_3d` with E, ν, Gc, l, the model and split, the prescribed
displacements and tractions at factor 1, the load factors, the held damage, `linear_solver` and the optional keys.
A document run and this direct call give byte-identical arrays.

Every warning the engine raises becomes a diagnostic, one per code and load step:
- `PhaseFieldResolutionWarning` (steps that leave a damaged tetrahedron, or one with the largest driving force,
  longer than l/2; the engine gives it once per run, also when the path stops, with `step_indices` and
  `load_factors`) → `W-RESOLUTION` at `physics.<name>.load_factors`, one per step it names (counted from 0);
- `PhaseFieldLoadStepWarning` (steps that grew the crack by more than (2 l)² while raising the load by more than
  10 %; once per run, with its steps) → one `W-LOAD-STEP` at `physics.<name>.load_factors` naming the steps, as
  [`mechanics.phase_field_fracture2d`](mechanics_phase_field_fracture2d.md) gives it;
- `PhaseFieldCrackClosureWarning` (the planar class; a crack pressed shut or sheared with `"none"` or
  `"volumetric-deviatoric"`, once per run) → one `W-CRACK-CLOSING` at `physics.<name>.split` naming its steps;
- `PhaseFieldBandLockingWarning` (the planar class; a band that carries a traction a frictionless crack cannot, any
  split, once per run) → one `W-BAND-LOCKING` at `physics.<name>.split` naming its steps; the constants and the
  measured reactions are on the [engine page](../galerkin/phase_field_fracture3d.md#limits);
- the length-scale warning (l above a quarter of the body's middle extent) → `W-LENGTH-SCALE` at
  `physics.<name>.length_scale`;
- `PhaseFieldStrengthWarning` (the mean largest principal stress of the intact tetrahedra above 0.8 of the uniform
  strength) → `W-STRENGTH` at `physics.<name>.length_scale`, with the ratio;
- the near-incompressible warning (ν above 0.49) → `W-POISSON` at `materials.<m>.poisson_ratio`;
- any other → `W-PHASE-FIELD-ENGINE` at `physics.<name>`: its class, then the engine's message. Like `W-ENGINE`,
  its `accept` names each warning, by its class or a part of its text:
  `{"W-PHASE-FIELD-ENGINE": {"<class or text>": "<reason>"}}`.

Refusals of the solve:
- the engine's coarse-mesh refusal (no tetrahedron with a longest edge of at most l/2) → `E-DOMAIN` at
  `physics.<name>.length_scale`;
- a load step that does not converge (galerkin's `PhaseFieldConvergenceError`) → **`E-PATH-STOPPED`** at
  `physics.<name>.load_factors`, with the advice of the 2D kind: "raise staggered_iteration_limit or lower the load
  step" at the staggered iteration limit; for a failure inside a subproblem (an active-set cycle, a KKT residual,
  the displacement Newton limit, an unaccepted AMG-CG solve) it says that raising the limit does not help; when the
  body separated under a traction it says to prescribe a displacement. The converged steps are kept as the error's
  `partial` result (solved again: the same arithmetic, so the same arrays), saved by `simcase run` with
  `complete: false` and `stopped`. A path that stops at its first factor keeps nothing;
- `"amg-cg"` (or `"auto"` above 60,000 free unknowns) without PyAMG → `E-CONTRACT` at
  `physics.<name>.linear_solver`, naming `galerkin[amg]`;
- a result that is not finite → `E-DOMAIN`; any other `ValueError` of the engine → `E-CONTRACT` at
  `physics.<name>`.

## Results

`mechanics.phase_field_fracture3d-result-v1`, layout `phase-field-fracture3d-p1-node-tet-regions-v1`.

| Array | Shape | Unit | |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m | the mesh |
| `load_factor` | (K,) | 1 | the converged factors |
| `displacement`, `damage` | (N, 3), (N,) | m, 1 | at the last factor |
| `stress` | (T, 3, 3) | Pa | at the last factor: the degraded stress g(d) σ⁺ + σ⁻ |
| `initial_damage` | (N,) | 1 | 1 on the nodes the initial cracks hold, 0 elsewhere |
| `damage_history` | (K, N) | 1 | every factor; `save_history` `"damage"` (8 N bytes per step) or `"all"` |
| `displacement_history` | (K, N, 3) | m | every factor; `save_history` `"all"` (with the damage, 32 N bytes per step) |

The summary adds the regularisation (`crack_density`, `split`, `length_scale` and the optional keys),
`linear_solver` (given and used), `save_history`, `uniform_strength`, `estimates` (the saved and in-memory bytes,
the estimated and the measured seconds per staggered iteration and the estimated step times), `initial_cracks`,
`load_factors`, `complete` and `steps`: per converged factor its value, the staggered iterations, the last damage
change, the largest damage, the linear solver and its conjugate-gradient iterations, the reaction of each support
and prescribed displacement (`reaction_force`, N; a (node, component) two names hold is split by the consistent
boundary traction, as the 3D mechanics kinds read it), and the strain energy, fracture energy and external work (J).

## Validation

Criteria were registered before the implementation (2026-12-23). Tests:
`tests/simcase/test_mechanics_phase_field_fracture3d.py`.

| | Check | Criterion | Measured |
|---|---|---|---|
| S1 | the example against `solve_phase_field_fracture_3d` called by the test with its own arguments: held nodes found another way (the tetrahedra containing a grid of 2,562 points just above and below the polygon, and the rectangle's own distance formula), supports and loads by boundary tag; also on the mesh read back from `fields.npz` | SHA-256 of every array equal | equal; every tetrahedron the held part crosses d = 1 at every step |
| S2 | the same body in mm and in m (3,072 tetrahedra, one factor) | ≤ 1e-10 relative (damage absolute) | identical tetrahedra; nodes, displacements, damage and reactions within 1e-10 |
| S3 | the homogeneous bar of the engine's T2 as a document (AT1 and AT2, ν = 0, k = 0, rollers on three faces), 70 factors with unloading and reloading: the stress from the reaction on `right` | ≤ 1e-8 relative (the engine's floor near zero stress) | met; `W-LENGTH-SCALE` and `W-STRENGTH` reported (the bar is smaller than 4 l and passes its strength) |
| S4 | the edge-cracked slab (1 × 2 × 0.1 mm, a = 0.3 mm, l = 0.06 mm, l/a = 0.2, uz = 0 on both faces; meshloom route, 0.02 mm in a box 0.12 mm tall along the crack line, 0.1 mm elsewhere: 16,178 tetrahedra) in one step to 0.8 and 1.3 of the Griffith displacement U_c = U √(Gc / J(U)) of a sharp notch on the 2D section (`galerkin.fracture.crack_tip_integrals`, 100 × 200 grid, U_c = 0.6845 µm), split `"none"`; front = the largest x of a node with d ≥ 0.9 outside the held band | advance < 2 l at 0.8, ≥ 2 l at 1.3, both models | AT2: −4.68 l at 0.8 (one such node, at the crack mouth: x = 0.019 mm, y = 0.042 mm on z = 0), 11.67 l at 1.3 (through the ligament); AT1: 0 at 0.8 (no such node), 11.67 l at 1.3; 296 s in all (slow-marked) |
| S5 | refusals and warnings by code and path, before the solve where stated (the engine replaced by a function that fails if called); the 200,000-tetrahedra refusal (245,760 tetrahedra) and the cost warning (98,304) by `check_phase_field_fracture3d` without a solve; the storage warning and refusal forced by `maximum_saved_bytes`; the engine's limits; each engine warning as its diagnostic, once per code and step; a stopped path; a confined compressed cube with the spectral split | as registered | met; the cube's damage is 0 with the spectral split and ≥ 1e-6 with `"none"` |
| S6 | the four files, the result format, the unit of every saved field from the registry; the per-boundary reactions sum to the engine's; `fields.npz` uncompressed against `I-PHASE-FIELD-STORAGE` for each `save_history` (12 steps, 3,072 tetrahedra) | exact; ≤ 1e-12 of the reactions; within 1 % + 64 kB | met: 595,444 bytes against the estimate 559,264 (`"damage"`), 919,396 against 882,400 (`"all"`), 487,136 against 451,552 (`"none"`); the arrays are counted exactly and the 36 to 37 kB left are the summary metadata |
| S6 | the cost estimate against the measured time per staggered iteration | within a factor 3 | the example (12,288 tetrahedra, volumetric–deviatoric) 1.9 to 2.2 times the estimate; the S4 slab (16,178, `"none"`) 1.7 to 2.6 times: met. The small meshes the other tests solve: 3,072 tetrahedra (the 0.1 mm mesh) 4.8 times in one step (2.8 over 12 steps; over the two steps of the default run, 3.60 times, above the factor 3: a recorded measurement, not the registered case), 768 tetrahedra 5.6 to 7.9 times, the 192-tetrahedron bar 25 times: **registered, not met** for these. Not a test case: the example with the spectral split, 8.3 times |
| S7 | the slot table and registry tests, the units scan, `test_conventions.py`, `test_layers.py`, the API scans, the document-format checks | pass; no allowlist growth beyond the new kind's names | met: 2,196 tests pass (registry, slots, providers, result types, Studio units, the physmat units and API scans, the galerkin API units scan, `test_conventions.py`, `test_layers.py`, the reader and example tables, the simcase-galerkin import rule); `python tools/check_rules.py` passes; the allowlists gain only this kind's names (its registry rows, the slot table and the capability row) |

Fault injections, each applied to the module and reverted, against the pull-request selection of the test file:
(I1) l read in the component unit without conversion: 7 tests fail (S1, S2, S3, the coarse-mesh refusal, the
stopped path); (I2) the hold radius halved: 1 (S1 against the engine; the direct check that every tetrahedron the
held part crosses has d = 1 still passes on the example's structured mesh; measured before the review A repair); (I3) the load factors applied twice: 5 (S1, S3,
the engine-warning steps, the stopped path); (I4) the convergence error swallowed: 1 (the stopped path); (I5) the
history bytes counted for one step: 3 (S6 for `"damage"` and `"all"`, the table check); (I6) the split ignored: 2
(S1 and the confined cube); (I7) the cost warning threshold read as 500,000: 1 (the 50,000-tetrahedra warning).
These counts were measured on the selection before the slow moves below.

**Default and slow selection (2026-12-24).** The shipped example's solve (about 11 s, shared by its tests) and the
longer document runs are slow-marked and listed in `tools/shards/added/simcase-phase-field-fracture3d.json`, so the
default selection (`-m "not slow"`) and the pull-request tier leave them out; full runs of `main` run them. Slow: every
test of the shipped 0.07 mm example (S1 against the engine, every crossed tetrahedron broken, the read-back mesh, the
example without a warning, S6's files, reactions and cost, review A's hold), S4, S5's stopped path and
near-incompressible material, S6's three saved sizes and review A's two-mesh reaction. The default selection checks
S1 (the same SHA-256 equality of every array with the engine, both steps, and every crossed tetrahedron broken at
every step) and S6's files and reactions on the 0.1 mm
mesh at l = 0.3 mm of S2, and review A's hold on the shipped mesh through `crack_hold`, without the solve (no held
node past the written front, the hold reaching it, one edge moved). With the engine's tests, the default selection
of the 3D phase-field tests takes 48 to 53 s on one thread (132 tests; 39 slow), 129 s before.

**S6's cost row is a recorded measurement (2026-12-24).** The time per staggered iteration depends on the machine:
the factor-3 criterion was met here (the ratios in the table), and a slower run of the same test measured 3.5 times.
So the test no longer asserts the time. It asserts the counts the estimate rests on, which hold on any machine: the
estimate's tetrahedra are the mesh's, its free displacement unknowns are 3 N less the components the test's own
supports hold, its solver is the one the engine took (direct), its time per iteration is the engine page's table at
those counts, and no step of the run takes more staggered iterations than the estimate gives a step below a crack's
onset (10; the example takes 3 and 2). It checks this on the shipped example (slow) and on the 0.1 mm mesh (default),
and prints the measured ratio (2.66 on the example; 3.60 on the 0.1 mm mesh, above the factor 3, a recorded
measurement, not the registered case: the criterion was registered on the shipped example). The criterion and the ratios recorded in the table are unchanged.

The cost misses are where the table's extension below its smallest point (48,000 tetrahedra) runs out: on a few
thousand tetrahedra the time per iteration is set by the per-iteration work outside the linear solve, which the
table does not measure, so the estimate there is too small; the spectral split with a fully broken band takes
more Newton solves per staggered iteration than the table's case without a crack (on the example 69 linear solves in
5 staggered iterations, against 18 with the volumetric–deviatoric split and 7 with `"none"`). The table is the engine page's, so the estimate is reported as it is and not fitted to these
meshes; it is meant for the meshes the warning is about, above 50,000 tetrahedra.

### Review A: the initial crack held as large as written

Before this repair every node within r of the written polygon was held, so the held crack reached r past its edge
inside the body. On the shipped example with split `"none"` and the top raised 2 nm in one step, the review
measured (front written at 0.3 mm):

| Element size | Held to x, before → after | Top reaction, before → after | After / nothing held past the front (review) |
|---|---|---|---|
| 0.09 mm (6,144 tetrahedra) | 0.375 → 0.298 mm | 4.15 → 4.82 mN | 4.82 / 4.82 mN |
| 0.07 mm (12,288, shipped) | 0.344 → 0.289 mm | 4.37 → 4.85 mN | 4.85 / 4.85 mN |
| 0.05 mm (24,576) | 0.344 → 0.289 mm | 4.41 → 4.88 mN | 4.88 / 4.80 mN |

The reaction was 14, 10 and 8 % low; the coarse and the shipped mesh now agree within 0.5 % (5 % before). The
gate, coarse within 2 % of the shipped mesh, was set after the review's measurement (post hoc) and is met
(`test_a_the_reaction_of_the_held_crack_agrees_on_two_meshes`). Also checked: no held node past the written front
and a held node within r of it; the crack written as two pieces (x = 0 to 0.15 mm and 0.15 to 0.3 mm) holds the
same nodes as one, its joint edge not moved; a crack 0.05 mm long on the shipped mesh is refused by the size it
needs.

The stored values this moves (old → new): the S4 slab's onset steps 55 → 61 staggered iterations (AT2 at 1.3) and
46 → 50 (AT1 at 1.3), so the practical-size note's "46 to 55" is now "50 to 61"; its held nodes 454 → 398; the example's held nodes 90 → 75. S4's
fronts (AT2 −4.68 l at 0.8 and 11.67 l at 1.3; AT1 0 and 11.67 l), the example's r = 0.080 mm and band toughness
11.2 N/m, its mesh, the S6 sizes and the cost ratios (the example 2.0, the slab 1.7 to 2.1) are unchanged.

## Limitations

- The engine's limits apply ([3D phase-field fracture](../galerkin/phase_field_fracture3d.md)): quasi-static, small
  strain, P1 tetrahedra, alternate minimisation only (no over-relaxed scheme), no adaptive refinement; the open
  items of its validation (T1, T5, T7(b)) stay open here.
- At most 200,000 tetrahedra in a document. A step in which a crack starts can take hundreds to thousands of
  staggered iterations (the engine page; the S4 slab's took 50 to 61), so at 50,000 to 200,000 tetrahedra it can
  take hours on one thread.
- One material per component; planar convex initial cracks only (a disc as a polygon of up to 16 vertices; no
  curved or branched cracks); loads proportional to one load factor (no moving boundary field); no history-field
  irreversibility.
- A crack band held on a mesh is one to two elements wide on each side, so the initial crack's energy is above Gc
  times its area (1.40 times in the example); refine where the crack lies.
- No `refine near initial_cracks` mesh key: refine with a box feature of the same material along the expected path
  and its own `element_size` (meshloom route), or a finer `mesh.element_size` on the extrude route.
- The cost estimate is the engine page's table; small meshes run slower per tetrahedron than the table's
  extension says (see Validation), and the spectral split with a held band takes more Newton solves per iteration.
- Not in Studio.
