# Phase-field brittle fracture of a 2D component (`mechanics.phase_field_fracture2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_phase_field_fracture2d.md)

[Documentation home](../../README.md)

`mechanics.phase_field_fracture2d` follows a brittle crack through one `2d` component of a version 1 geometry
block along a path of load factors. The crack path is not given: a damage field d (0 intact, 1 broken) grows where
the regularised Griffith energy says it should. The solve is
[`galerkin.phase_field_fracture2d.solve_phase_field_fracture_2d`](../galerkin/phase_field_fracture2d.md) on linear
triangles, per metre of depth. It is the kind `phase_field_fracture2d`. Geometry, the region mesh route, boundary
names and the displacement and traction rules are those of
[`mechanics.elasticity2d` regions](mechanics2d.md). Studio does not open this kind.

```json
{
  "openphysics": "0.3",
  "name": "Edge-cracked steel plate pulled until the crack runs",
  "geometry": {"version": 1, "components": {"plate": {
    "dimension": "2d", "length_unit": "mm", "depth": null,
    "domain": {"xmin": 0, "xmax": 1, "ymin": -0.5, "ymax": 0.5},
    "background": {"material": "steel"},
    "features": [{"name": "path", "type": "segment", "points": [[0, 0], [1, 0]]}]}}},
  "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3,
                          "critical_energy_release_rate": "2.7 kJ/m^2"}},
  "physics": {"crack": {"type": "mechanics.phase_field_fracture2d", "plane": "strain",
    "crack_density": "AT2", "split": "volumetric-deviatoric", "length_scale": "0.1 mm",
    "prescribed_displacement": {"bottom": {"x": "0 mm", "y": "0 mm"}, "top": {"y": "2.5 um"}},
    "initial_cracks": [{"from": ["0 mm", "0 mm"], "to": ["0.3 mm", "0 mm"]}],
    "load_factors": {"values": [0.4, 0.8, 1.2, 1.6, 1.8, 2.0, 2.1, 2.2, 2.3, 2.4]}}},
  "mesh": {"element_size": "0.045 mm",
           "controls": [{"select": {"provenance": "path.line"}, "near": "0.02 mm", "far": "0.045 mm",
                         "refinement_distance": "0.25 mm"}]}
}
```

This is `examples/simcase/phase_field_edge_crack.json`. A 1 × 1 mm plate with an edge crack of 0.3 mm is pulled
apart. The `segment` feature along y = 0 puts mesh edges on the crack line, and its `mesh.controls` grading
refines the mesh to 0.02 mm (l/5) along it, growing to 0.045 mm (longest edge 0.45 l) beyond 0.25 mm: every
triangle is below l/2, so the run gives no warning (1,709 nodes, 3,280 triangles; about 35 s on one thread). The
top reaction rises to its peak of 534 kN/m at factor 2.0 (163, 309, 426, 504, 526 and 534 kN/m at 0.4 to 2.0)
while the crack stays put, and eases to 530 kN/m at 2.1. The crack then runs: to x = 0.38 mm at 2.2 (473 kN/m),
to 0.61 mm at 2.3 (288 kN/m), and through the ligament at 2.4 (6.8 kN/m). The length scale acts as a material
constant, not a mesh setting: the stiffness before the crack runs and the largest load the plate carries change
with l. With l = 0.06 mm (the example's length scale before 2026-12-23) the top reaction at factor 0.8 is 333 kN/m, against
309 kN/m at l = 0.1 mm; choose l for the material (with Gc it sets the strength) and then the mesh for l.

Until 2026-12-24 the example was a 1 × 2 mm plate pulled 5 µm at factor 1, meshed at 0.01 mm along the path
(7,534 triangles, about 6 minutes on one thread; its peak was 471 kN/m at factor 1.4). The half-height plate,
graded from 0.02 mm, keeps every triangle below l/2 and shows the same peak, run and broken ligament in about a
tenth of the time.

```python
from simcase import Document, run
result = run(Document.load("phase_field_edge_crack.json"))
result.damage, result.displacement                          # at the end of the path: (N,), (N, 2) m
result.solid.damage_history                                 # (K, N): every load factor
result.reaction_by_boundary()["top"]                        # (K, 2) N/m: the reaction curve
result.summary()["steps"]                                   # per factor: iterations, reactions, energies
result.save("out/")                                         # summary.json, fields.npz, model.json, log.txt
```

## Keys

None of the regularisation keys has a default: the length scale, the crack density, the split and the toughness
decide the answer, so a document states them.

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | as `mechanics.elasticity2d` regions |
| `materials.<m>.critical_energy_release_rate` | required, > 0: the Griffith toughness Gc (`N/m`, `kN/m` or `kJ/m^2`) |
| `physics.<name>.plane` | required: `"strain"` or `"stress"` |
| `physics.<name>.crack_density` | required: `"AT1"` (an elastic stage, then damage) or `"AT2"` (damage from the first load) |
| `physics.<name>.split` | required: `"none"`, `"volumetric-deviatoric"` or `"spectral"`; the last two in plane strain only |
| `physics.<name>.length_scale` | required, > 0: the regularisation length l, the width of the damage band |
| `physics.<name>.prescribed_displacement` | required: `{boundary: {"x"?: L, "y"?: L}}` at load factor 1, the names and rules of `mechanics.elasticity2d` regions; x and y must both be held somewhere |
| `physics.<name>.traction` | `{boundary: [tx, ty]}` at load factor 1, a fixed global vector |
| `physics.<name>.load_factors` | required: 1 to 500 finite numbers; every prescribed displacement and traction is multiplied by each in turn (it may fall: unloading) |
| `physics.<name>.initial_cracks` | 0 to 20 straight segments `{"from": [x, y], "to": [x, y]}` (lengths with units) |
| `physics.<name>.residual_stiffness` | k in [0, 0.01], absent 1e-6: a broken element keeps k times its stiffness |
| `physics.<name>.damage_tolerance`, `energy_tolerance` | the staggered stopping rule, absent 1e-5 and 1e-8 (the engine's over-relaxed scheme, its default) |
| `physics.<name>.staggered_iteration_limit` | at least 1, absent 2000: the iterations of one load step |
| `physics.<name>.accept` | `{code: reason}`: acknowledges this kind's warnings (`W-RESOLUTION`, `W-LOAD-STEP`, `W-LENGTH-SCALE`, `W-CRACK-CLOSING`, `W-BAND-LOCKING`) for `--strict` |
| `mesh.element_size`, `mesh.controls`, `mesh.minimum_angle` | the region route; refine where a crack may run (a `segment` feature on the path with a distance grading, or a region with its own `element_size`) |

The component has one material (void features are holes). A second material, `supports`, `gauge_pressure`, a
body force, gravity, heat keys and the material constants on the physics entry are refused by name. Absent
optional keys are listed in `defaults_applied`.

## Initial cracks

A segment becomes held damage. Every triangle the segment crosses along a positive length is found, and its
longest edge r is taken (the largest over the crossed triangles). The damage is held at 1, from the first load
factor, on every node within r of the segment, with each end that lies inside the body moved in by r. Without that,
the hold would reach r past the tip and the crack would be r longer than written. On a uniform 0.045 mm mesh that
made the example's reaction 7 % low. An end on the body's boundary is not moved, nor an end on another initial
crack (a joint, a T or an X), so a crack written in pieces holds the same nodes as one piece. A crack not longer
than r times its number of inner ends is refused (E-DOMAIN). Along the held part, a node of a crossed triangle lies within that triangle's
longest edge of the crossing point, so the triangles crossed by the shortened segment are broken on all their
nodes. The band is one to two elements on each side of the segment. The summary reports per crack its
`hold_radius`, `held_nodes`, `crossed_triangles` and `inner_ends_moved`, and `fields.npz` the `initial_damage`
(1 on the held nodes).

Since the ends are moved in (2026-12-24), the numbers of the example as it then was (the 1 × 2 mm plate meshed
at 0.01 mm along the path) changed. Old and new values:
- top reaction at factors 0.4 to 1.6: 174 → 176, 327 → 332, 440 → 447, 458 → 465, 463 → 471, 235 → 240 and
  1.7 → 1.8 kN/m;
- l = 0.06 mm at factor 0.8: 347 → 355 kN/m (350 rerun before the change);
- a uniform 0.04 mm mesh at 0.8: 304 → 327 kN/m;
- the initial crack's energy: 1.31 → 1.27 times Gc a.

The coarse mesh now comes within 1.3 % of the fine one (173.8 against 176.1 kN/m at factor 0.4, against 7 %
before). The rest is mesh convergence: 173.8, 174.4 and 174.8 kN/m at uniform 0.045, 0.03 and 0.02 mm.

A segment's ends may lie on the boundary of the domain (the closed domain counts as inside). Refused with
`E-DOMAIN` at `physics.<name>.initial_cracks[i]`:
- before meshing: an end outside the domain's box, or a segment of no length;
- after meshing, before the solve: a segment that leaves the meshed body (it crosses a void feature), and a
  segment that runs along a region boundary or the body's boundary (a mesh edge between two regions, or one with a
  single triangle). A crack lies inside one region.

The held band raises the energy of the initial crack above Gc times its length: in the example, the band's
fracture energy at the first factor is 1.11 J/m against Gc a = 0.81 J/m, 1.37 times (1.27 times on the
0.01 mm path mesh the example had before 2026-12-24).

## Mesh resolution

The engine resolves the damage band only on triangles whose longest edge h_e is at most l/2, and the document
uses that bound and no other (the band rule of [phase-field fracture](../galerkin/phase_field_fracture2d.md)):
h_e ≤ l/2 wherever a crack starts or may run. Coarser meshes give these, by code and path:
- no triangle at all with h_e ≤ l/2: the engine's refusal, `E-DOMAIN` at `physics.<name>.length_scale`;
- before the solve, the longest edge of the mesh above l/2: `W-RESOLUTION` at `mesh`, with the ratio. A mesh fine
  only along the expected path gives it too; it is a reminder, not a refusal;
- after the solve, a load step that leaves a damaged triangle (d ≥ 0.5 at a node) longer than l/2: `W-RESOLUTION`
  at `physics.<name>.load_factors`, naming the steps (counted from 0) and the largest ratio. This one says the
  crack ran where the mesh is too coarse, so the fields there are not resolved.

The shipped example meshes the whole plate below l/2 and gives neither warning. With l = 0.06 mm and a control
grading the triangles from 0.012 mm along the path to 0.1 mm beyond 0.3 mm from it (the example before
2026-12-23), the run gives both:

```text
W-RESOLUTION at mesh: the longest triangle edge is 1.51 length_scale (above 0.5): ...
W-RESOLUTION at physics.crack.load_factors: load steps [2] leave damaged triangles (damage >= 0.5 at a node)
  longer than 0.5 length_scale (largest 0.533); ...
```

At its last factor (1.6, step 2) that crack reaches triangles of 0.533 l at the edge of the graded zone. To trust
the fields there, raise the control's `refinement_distance` or lower its `far` size until the second warning goes: with
`refinement_distance` 0.6 mm it goes and only the first remains (40 s on one thread).

## Run

The runner meshes once and, before any solve:
- refuses a mesh of more than 200,000 triangles (`E-DOMAIN` at `mesh.element_size`);
- bounds the history: the load factors × (damage N + displacement 2N + reaction 2N) × 8 bytes must be at most
  400 MB (`E-DOMAIN` at `physics.<name>.load_factors`, with the size);
- builds the prescribed displacements (sorted by node and component; a node two names hold with different values,
  and a part of the body free to move rigidly, are refused by name) and the held damage;
- warns `W-RESOLUTION` at `mesh` when the longest triangle edge exceeds l/2, with the ratio. A graded mesh warns
  too when it is fine only along the crack path; the warning says so.

The engine's warnings during the solve become diagnostics, each once: `W-RESOLUTION` at
`physics.<name>.load_factors` for the steps that leave coarse damaged triangles or whose largest damage driving
forces lie in coarse triangles (a coarse crack tip carries a larger load), `W-LOAD-STEP` there for the steps in
which the crack grew by more than 2 l while the load rose by more than 10 % (the crack path and length then depend
on the step), `W-LENGTH-SCALE` at `physics.<name>.length_scale` when l is above a quarter of the body's smaller extent, and
`W-CRACK-CLOSING` at `physics.<name>.split` when a crack is pressed shut or sheared and split `"none"` or
`"volumetric-deviatoric"` drops at least 1 % of the strain energy near it as lost contact. Where it is pressed
shut the reaction there is too low. With `"none"` it also comes where the crack is not pressed shut but sheared (a flat edge crack with the top moved along it, an opened and slid crack, a through crack slid along itself): a band that slides can trip it, and the reaction may then be right. Use `"spectral"`, with `residual_stiffness` 1e-4 if its displacement solve does not converge. Spectral has
no error estimate of its own on open oblique or sheared cracks, where it is 5 to 27 % too stiff, except through
`W-BAND-LOCKING` below.

`W-BAND-LOCKING`, at the same path, comes in two cases:
- the broken band carries a traction a frictionless crack cannot (shear, or a traction across an open band; split
  `"spectral"` under sliding);
- no crack is closed, and the reaction differs by more than 5 % from split `"none"` with the same damage.

The reaction is then too large, and no split of the engine models that contact.

These cases stay silent and are recorded on the engine page as not met:
- spectral 11 to 19 % low on a pressed half-width, pressed and sheared, or pressed oblique crack (the last warns
  locking);
- volumetric-deviatoric with a small pressing force (−46 against 23 N/m) across an opened and slid crack;
- volumetric-deviatoric 23 % and 8 % low on a pressed oblique and a pressed and sheared edge crack, when "closed" is
  read over the band (not used).

Against a sharp crack, split "none" itself is 11 to 29 % softer. They are kept also when the path stops,
and `simcase run --strict` refuses a run that raised any of them unacknowledged. `physics.<name>.accept`,
`{code: reason}`, acknowledges them with the reason, for example
`"accept": {"W-RESOLUTION": "the far field is coarse on purpose"}`; an acknowledged warning is still printed and
saved, and `--strict` passes it.

It then calls `solve_phase_field_fracture_2d` with E, ν, plane, Gc, l, the model and split, the displacements and
tractions at factor 1, the load factors, the held damage and the optional keys. A document run and this direct
call give byte-identical arrays.

After the solve, each load step that leaves a damaged triangle (d ≥ 0.5 at a node) longer than l/2 is reported
once as `W-RESOLUTION` at `physics.<name>.load_factors`, naming the steps (the engine's
`PhaseFieldResolutionWarning`).

### A crack that runs between two load factors

The run stores the reaction at the load factors of the document only. A crack grows between two of them, where the reaction peaks, so the largest
stored reaction can be far below the peak: with 2 or 3 factors by more than 5 % in 17 of 22 documents of the last sample below. The stored values are right.

`I-CRACK-RUN` at `physics.<name>.load_factors`, an information that `--strict` does not count, names the two factors, the largest stored reaction and a bound of the
peak. It is given for a step when both hold:

- the step breaks (d ≥ 0.9) a node farther than 2 l from all that was broken before, or the reaction over the load factor falls by 30 % or more;
- the bound is more than 5 % above the largest stored reaction.

The bound holds for every reaction, of each prescribed boundary and component, on the whole path. Damage never heals, so the reaction over the load factor never grows, and between factors a and b it stays below its value at a times b/a, with a the last factor of the same sign (a crack that closes makes the body stiffer).
Without such a factor, as in the first step, the reaction of the unbroken body takes its place, from one more solve at a thousandth of the factor, made only when something new broke. Where a traction acts besides the prescribed
displacement, or that solve does not converge, no bound is given. The example's ten factors are close enough to give no notice; with 0.4, 1.6 and 2.4 alone
it names 1.6 and 2.4: 504 kN/m stored, at most 755 kN/m, where the ten show a peak of 534 kN/m. Add load factors between the two to find the peak.

Criteria registered before the runs, on random plates with 2 to 20 load factors; the true peak is that of the same document in up to 32 times the steps. The first sample (60 plates) judged the length of 2 l alone, the second (80, uneven factors) added the fall of 30 %, chosen on the first, and the
third (80, some factors of changing sign) the first step and the sign. In all, 14 plates stopped before the end and are left out:

| Check | Threshold | First | Second | Third, the rule as it is |
|---|---|---|---|---|
| P1 told where the true peak is more than 5 % above the stored one | all | 20 of 20 | 35 of 35 | 43 of 43 |
| P2 true peak over the bound | ≤ 1.01 | at most 0.97 in 42 | 8.7 in 1 of 51 | at most 0.99 in 58 |
| P3 told where no crack runs 2 l in small steps | none | 1 of 14 | 3 of 21 | 5 of 17: **registered, not met** |
| P3b told where nothing breaks in small steps | none | — | — | 0 of 10 |
| P4 told with a bound although the true peak is within 1 % of the stored one | ≤ 20 % | 9 of 42, 21 % | 7 of 51, 14 % | 7 of 58, 12 % |

P3 names the wrong plates: in the five of the third sample two cracks join over a short ligament, and the peak was 7 to 67 % above the stored one, so the notice is right there. Next: read P3b in its place.
P4 missed its threshold in the first sample and P2 in the second, before the rule had its present form. The bound that the second sample broke belonged to a later step; the crack had grown in the first one, which was not looked at then. The message says that the peak may lie above the stored value, not that it does: a crack that runs just after a stored
factor leaves no trace of it. An independent review found that growth over less than 2 l can hide a peak too, 16 and 17 % in 2 of 59 plates; the fall of the reaction was added for it.

**Several displacements.** With more than one prescribed displacement that is not zero, the bound is an estimate: what never grows then is their work over the squared factor, not each reaction. An independent review found four plates pulled in two directions whose peak was
1.17 to 1.90 times a bound of the largest stored reaction alone, so all of them are bounded now. A fourth sample, 40 plates pulled up and sideways or at two sides, 39 decided, registered before its run:

| Check | Threshold | Measured |
|---|---|---|
| D1 told where the true peak of all reactions is more than 5 % above the stored one | all | 24 of 24 |
| D2 true peak over the bound | ≤ 1.01 | at most 0.89 in 36 |
| D4 told with a bound although the true peak is within 1 % of the stored one | ≤ 20 % | 8 of 36, 22 %: **registered, not met** |

In D4 the message says no more than that the peak may be higher. Next: solve again with load factors between the two that are named.

A first step that softens the body by damage below 0.9 alone (`"AT2"`) is not looked at: the review found one plate of 112 whose peak, 12 % above the stored one, is not told for that reason.

Refusals of the solve:
- the engine's coarse-mesh refusal (no triangle with a longest edge of at most l/2) → `E-DOMAIN` at
  `physics.<name>.length_scale`;
- a load step that does not converge (the staggered iteration limit, an active-set cycle or a KKT residual,
  galerkin's `PhaseFieldConvergenceError`) → **`E-PATH-STOPPED`** at `physics.<name>.load_factors`. The message names
  the step, the engine's reason and the advice: "raise staggered_iteration_limit or lower the load step" at the
  staggered iteration limit; for a failure inside a subproblem (an active-set cycle, a KKT residual, the
  displacement Newton limit) it says that raising the limit does not help and asks for the document; when the
  body separated under a traction (the engine's separation check) it says to prescribe a displacement. The
  converged steps are kept as the error's `partial` result: the runner solves them again (the same arithmetic,
  so the same arrays), and `simcase run` saves them with `summary.json` `complete: false` and
  `stopped: {at_load_factor, target, reason}`, as [finite-strain plasticity](mechanics_finite_plasticity3d.md)
  does. A path that stops at its first factor keeps nothing;
- a result that is not finite → `E-DOMAIN`; any other `ValueError` of the engine → `E-CONTRACT` at
  `physics.<name>`.

## Results

`mechanics.phase_field_fracture2d-result-v1`, layout `phase-field-fracture2d-p1-node-cell-regions-v1`.

| Array | Shape | Unit | |
|---|---|---|---|
| `node_coordinates`, `triangles`, `triangle_regions` | (N, 2), (T, 3), (T,) | m | the mesh |
| `load_factor` | (K,) | 1 | the converged factors |
| `displacement` | (K, N, 2) | m | at every factor (time axis `load_factor`) |
| `damage` | (K, N) | 1 | at every factor |
| `reaction_force_per_depth` | (K, N, 2) | N/m | at every factor, zero off the prescribed components |
| `stress` | (T, 3) | Pa | xx, yy, xy at the end: the degraded stress g(d) σ⁺ + σ⁻ |
| `initial_damage` | (N,) | 1 | the damage the path starts from: 1 on the nodes the initial cracks hold, 0 elsewhere |

The summary adds the regularisation (`plane`, `crack_density`, `split`, `length_scale` and the optional keys),
`initial_cracks`, `load_factors`, `complete` and `steps`: per converged factor its value, the staggered
iterations, the last damage change, the largest damage, the reaction of each prescribed boundary
(`reaction_force_per_depth`; a (node, component) two names hold counts for the first name), and the strain energy,
fracture energy and external work per depth. With a component `depth` each per-depth value is followed by its
total (`reaction_force` in N, `fracture_energy` in J, …).

The example: 1,709 nodes, 3,280 triangles; 5, 5, 5, 7, 8, 13, 18, 173, 215 and 49 staggered iterations (the steps
at 2.2 and 2.3, where the crack runs, take most of them); 34.5 s on one thread with no other job running.

## Validation

Criteria were registered before the implementation (2026-12-22). Tests:
`tests/simcase/test_mechanics_phase_field_fracture2d.py` (49 tests; at one thread the 46 not marked `slow` take
about 40 s, and the three that run the shipped example about 75 s).

| | Check | Criterion | Measured |
|---|---|---|---|
| S1 | the example against `solve_phase_field_fracture_2d` called by the test with its own arguments: held nodes found another way (the triangles containing 4,001 points of the segment), displacements per node, constants; also on the mesh read back from `fields.npz` | SHA-256 of every array equal | equal; every triangle the held crack crosses d = 1 at every step |
| S2 | the same body in mm and in m (one factor) | ≤ 1e-10 relative (damage absolute) | identical meshes and arrays |
| S3 | the homogeneous bar of the engine's G1 as a document (AT1 and AT2, plane stress, ν = 0, k = 0), 70 factors with unloading and reloading: the stress from the reaction on `right` | ≤ 1e-8 relative (the engine's floor near zero stress) | met |
| S4 | the edge-cracked plate (a = 0.3 of the width, l/a = 0.2, the mesh graded from 0.012 mm along the crack line to 0.1 mm, the shipped example before 2026-12-23) in one step to 0.8 and 1.3 of the Griffith displacement U_c = U √(Gc / J(U)) of a sharp notch (`galerkin.fracture.crack_tip_integrals`, 100 × 200 grid, U_c = 7.066 µm), split `"none"`; tip = the largest x of a node with d ≥ 0.9 outside the held band | advance < 2 l at 0.8, ≥ 2 l at 1.3, both models | AT2 and AT1: 0 at 0.8 (no such node), 11.7 l at 1.3 (through the ligament) |
| S5 | refusals and warnings by code and path; before the solve where stated (the engine replaced by a function that fails if called); W-RESOLUTION on a mesh between l/2 and l; the coarse-mesh refusal; a stopped path; an oedometric body with the spectral split | as registered | met |
| S6 | the four files, the result format, the unit of every saved field from the registry; the per-boundary reactions sum to the engine's | exact; ≤ 1e-12 of the reactions | met |

Fault injections, each applied to the module and reverted: l read in the component unit without conversion
(13 tests fail, S2, S3 and S4 among them); the hold radius halved (2: S1 and the crossed triangles); the load factor
applied twice (5: S1 and S3); the convergence error swallowed and the last step saved (1: the stopped path);
the W-RESOLUTION threshold l instead of l/2 (1); the split ignored (3: S1 and the oedometric body).

Measured, not gated: the toughness the document's crack shows on that mesh. Bisecting the one-step load at which
the tip first advances 2 l gives 1.003 to 1.005 (AT2) and 0.970 to 0.972 (AT1) of U_c, a toughness of 1.01
and 0.94 Gc (the square). The held band does not raise the toughness of growth: the new crack forms its own band. The engine's own measures of the effective toughness and of
initiation against the J-integral are in its [validation](../galerkin/phase_field_fracture2d.md#validation).

The oedometric body: ψ⁺ is zero in exact arithmetic, and the unstructured mesh leaves a damage of 2.6e-32 (the
test asserts ≤ 1e-20; the same body with split `"none"` damages everywhere, ≥ 1e-6).

## Limitations

- The engine's limits apply ([phase-field fracture](../galerkin/phase_field_fracture2d.md)): quasi-static, small
  strain, P1, no adaptive refinement, alternate minimisation that slows near a critical load.
- The load at which a crack runs is not Griffith's: 10 % below to 28 % above in edge-cracked plates, by parts that are
  [known](../galerkin/phase_field_fracture2d.md#against-griffiths-load). `"AT1"` and a small `length_scale` come nearest.
- One material per component; straight initial cracks only (no curved or branched cracks); loads proportional to
  one load factor (no moving boundary field); no history-field irreversibility; plane stress takes split
  `"none"` only.
- A crack band held on an unstructured mesh is one to two elements wide on each side, so the initial crack's
  energy is above Gc a (1.37 times in the example); refine where the crack lies.
- h ≤ l/2 resolves the damage band; it is not an accuracy limit. With l = 0.1 mm a uniform 0.04 mm mesh (0.45 l)
  gives a reaction 0.9 % below the graded mesh at factor 0.8 (306 against 309 kN/m; on the 1 × 2 mm plate of
  before 2026-12-24, 1.3 %: 327 against 332 kN/m). Before the inner crack end was moved in by the hold radius it
  was 7 % on that plate (304 against 327 kN/m), the crack's extra length, not the mesh. Refine further along the
  crack path when the load matters.
- No `refine near initial_cracks` mesh key: refine with a `segment` feature on the expected path and its distance
  grading, or a region with its own `element_size`.
- Not in Studio.
