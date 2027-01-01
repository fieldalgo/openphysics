# Fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`)

[한국어](../../locales/ko/pages/packages/simcase/fsi2d.md)

`fsi.steady2d` and `fsi.transient2d` solve the interaction of an incompressible viscous fluid with an elastic solid,
in one version 1 component of dimension `2d`, per metre of depth. The solves are galerkin's
[`solve_fsi_steady_2d` and `solve_transient_fsi_2d`](../galerkin/fsi.md):
- the solid is St. Venant–Kirchhoff in plane strain, on P2 triangles;
- the fluid is Navier–Stokes on Taylor–Hood P2–P1 triangles, on a fluid mesh that follows the solid (arbitrary
  Lagrangian–Eulerian);
- the two are coupled by partitioned iterations, Aitken relaxation when steady and IQN-ILS (or Aitken) when
  transient.

The documents use the region route of the steady flow kinds ([`flow.navier_stokes2d`](flow2d.md)). The physics entry
names the solid regions, and every other material region is fluid.

```json
{
  "openphysics": "0.3",
  "name": "Flexible flap clamped to the floor of a channel (2D steady fluid-structure interaction)",
  "geometry": {"version": 1, "components": {"channel": {
    "dimension": "2d", "length_unit": "m", "depth": null,
    "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 0.5},
    "background": {"material": "fluid"},
    "features": [{"name": "flap", "type": "rect", "x": 0.5, "y": 0, "w": 0.04, "h": 0.2, "material": "rubber"}]}}},
  "materials": {
    "fluid": {"mass_density": "1 kg/m^3", "dynamic_viscosity": "0.05 Pa s"},
    "rubber": {"youngs_modulus": {"value": "2 kPa", "accept": {"W-MAGNITUDE": "a model soft solid"}},
               "poisson_ratio": 0.3}},
  "physics": {"fsi": {
    "type": "fsi.steady2d",
    "solid_regions": ["flap"],
    "prescribed_velocity": {"bottom": ["0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s"],
                            "left": ["0.1 m/s", "0 m/s"]},
    "prescribed_displacement": {"bottom": ["0 m", "0 m"]},
    "displacement_probes": {"tip": ["0.52 m", "0.2 m"]},
    "force_boundaries": {"flap": ["interface"]}}},
  "mesh": {"element_size": "0.05 m", "controls": [{"select": "flap", "element_size": "0.02 m"}]},
  "study": {"type": "single"}
}
```

This is `examples/simcase/fsi_flap_steady.json`. It takes about 3 s on one thread: 1,659 fluid and 84 solid
triangles, and 8 coupling iterations. The tip moves 15.8 mm downstream.

`examples/simcase/fsi_flap_startup.json` is the same flap with the solid's density (10 kg/m³), as
`fsi.transient2d`. Its inflow rises from rest to 0.1 m/s over 0.2 s, by a time table, and the run takes 20 steps of
0.02 s, about 35 s on one thread. The tip probe and the force histories of the flap and the floor show the start-up.
It raises `W-FSI-INTERFACE-POWER` (see [the interface-power check](#the-interface-power-check)).

## Input

- **Geometry and mesh:** one `2d` component on the region route of `flow.navier_stokes2d`, with the same mesh
  settings (`mesh.element_size`, `mesh.controls`). A void feature is an obstacle, and its border is the boundary
  `outer`.
- **`solid_regions`:** a list of region names (feature names, or `background`). Every other material region is
  fluid; nothing is inferred from the materials. Refused:
  - a missing or empty list (`E-KEY-MISSING`);
  - a name that is not a material region, such as a void (`E-SELECTION-UNKNOWN`);
  - every region solid (`E-CONTRACT`).
- **One material per role:** the fluid regions name one material and the solid regions another, because the
  engines take one set of constants per role. Otherwise `E-CONTRACT` at `materials`.
- **Materials:**
  - the fluid gives `mass_density` (kg/m³) and `dynamic_viscosity` (Pa s), as numbers. physmat's fluid records are
    temperature tables and the engines take constants, so a `physmat:` fluid is refused by name;
  - the solid gives `youngs_modulus`, `poisson_ratio` (in (−1, 0.5)) and, in `fsi.transient2d`, `mass_density`. It
    may be a `physmat:` record with those properties (room temperature);
  - a missing property is `E-PROPERTY-MISSING`; nothing is guessed.
- **Fluid boundaries:** `prescribed_velocity {name: vector}`. In `fsi.transient2d` a component may be a time table, in
  the form of the [transient flow kinds](transient_flow.md). It may also be a [profile](flow2d.md#velocity-profiles), such
  as a developed inflow. A point that two names hold takes the value of the name
  written first. With the walls written before the inlet, as in the examples, both inlet corners take the walls'
  zero. The points beside them carry what the corners lose, so the inflow is U H at every time, in both types, as in
  the [flow kinds](transient_flow.md). Where a prescribed velocity meets the solid, the
  interface's no-slip value wins, so a flexible wall may start at an inlet side; the summary counts these points under
  `interface`, and the inlet keeps its flow rate as beside any wall ([flow rate and Reynolds
  number](#flow-rate-and-reynolds-number)). The solid must be held there by a displacement of zero: a moving inlet
  corner contradicts the fixed velocity beside it, and is refused before the solve in both types (`E-CONTRACT` at
  `prescribed_velocity.<name>`). A steady solid may slide along a wall at rest, since both are at rest; a transient one
  is refused there too. Every other fluid edge is stress free. The
  note (`I-DEFAULT-BOUNDARY`) is decided from the meshed fluid edges that no prescribed velocity covers, so a side
  that only `prescribed_displacement` names, or that a selection covers in part, is stated. The interface is a moving
  no-slip wall. `traction` is refused by name: the engines take none.
- **Solid boundaries:** `prescribed_displacement {name: vector}`, constants. At least one is required, and every
  connected solid part needs one: a part that no prescribed displacement holds would float (`E-CONTRACT`). More than
  one part is accepted; the engine takes them as one system.
- **A name on both sides:** a boundary name such as `outer` can touch both fluid and solid triangles. Each key acts
  on its own side's edges only: `prescribed_velocity` on the fluid edges of the name and `prescribed_displacement`
  on the solid edges. A name with no edges on its key's side is refused (`E-SELECTION-UNKNOWN`). The summary lists
  the edge count each key received (`boundary_edges_used`).
- **Two names on the same edges:** a side and a selection on it may both be written, under either key, if they give
  the shared edges the same value (compared in SI units). Different values are refused at the later name, naming
  both (`E-CONTRACT`); the order of the names does not decide. A single shared point keeps the rule above.
- **The name `interface`:** the kind tags the fluid–solid edges `interface` itself, so a selection or a
  `boundary_tags` tag of that name is refused at its geometry path (`E-CONTRACT`); rename it.
- **Solid body force:** `body_force_density` (N/m³ per reference volume), a constant vector, in `fsi.transient2d`
  only; the steady engine takes none, so `fsi.steady2d` refuses it by name.
- **Start:** a transient document starts at rest. `initial_velocity`, `initial_displacement` and
  `initial_solid_velocity` are refused by name.
- **An enclosed fluid:** a fluid whose every exterior edge carries a prescribed velocity has no pressure level, so
  the solid's load would be arbitrary; in `fsi.transient2d` it also has no solution once the interface moves. Both
  kinds refuse it before the solve (`E-CONTRACT` at `prescribed_velocity`). Leave one boundary stress free.
- **Not taken:** `fluid_region`, `solid_region`, `element_order` and `coordinate_system` are refused by name, as are
  material constants written on the physics entry.

### Solver settings

The keys are the engines' own, with the engines' defaults:

| Key | `fsi.steady2d` | `fsi.transient2d` |
|---|---|---|
| `relative_tolerance` | 1e-8 | 1e-6 |
| `iteration_limit` | 50 | 100 |
| `mesh_stiffness` | `"area"` or `"uniform"` | the same |
| `coupling` | refused (Aitken only) | `"iqn-ils"` (default) or `"aitken"` |
| `reuse_steps`, `restarts` | refused | 8, 2 |
| `spectral_radius` | refused | absent: the engine's default (Newmark's average acceleration); a number in [0, 1]: generalized-α |
| `consistent_start` | refused | absent: the engine's default; `true` or `false` |
| `save_every` | refused | 1 |
| `check_time_step` | refused | `true` (default): [the time-step check](#the-time-step-check); `false` turns it off |

`spectral_radius` and `consistent_start` are passed to the engine only when the document gives them, so a later
change of the engine's defaults changes such a document's result. The summary's `engine_options` records the values
used, and `"engine default (absent)"` where the document gave none.

- **`fsi.transient2d` study:** `{"type": "transient", "time": [...]}`, uniformly spaced (the engine's rule), at most
  20,001 instants. `fsi.steady2d` takes `{"type": "single"}`.

## Outputs

- **`displacement_probes {name: [x, y]}`:** points of the solid's reference configuration, such as the tip of a flap.
  The summary gives their displacement, once (steady) or at every instant (transient). A point outside the solid is
  refused before the solve.
- **`force_boundaries {name: [tags]}`:** the force the fluid exerts on the union of the tags, per metre of depth
  (N/m). The solid's wetted boundary is the tag `interface`, so the drag and lift of a clamped body are
  `["outer", "interface"]`. The force comes from the engine's consistent residual (`fluid_boundary_force` and
  `fluid_boundary_force_history`), by the engine's definition of its interface force: at the nodes the tags share
  with a face of prescribed velocity that is not in the list (the interface's included), that face's discrete
  traction is taken out, F = −Σ(R − B). So the force on `["interface"]` is the sum of the coupling's
  `interface_force`. The transient force has no body-force term, and no fluid body force is offered. Row k of a
  transient force belongs to `time[k + 1]`.
- **Steady summary:** `coupling_iterations`, `coupling_history` and `interface_force_per_depth` (the net force on
  the interface).
- **Transient summary:**
  - per step: `coupling_iterations`, `coupling_restarts` and `coupling_last_change`;
  - at every instant: `fluid_kinetic_energy_per_depth`, `viscous_dissipation_per_depth`,
    `outflow_kinetic_energy_flux_per_depth` and `interface_power_per_depth` (`solid` and `fluid`);
  - `interface_work_mismatch`, the number E of the check below;
  - `load_power_per_depth` (W/m, at every instant) and `energy_excess` of [the energy check](#the-energy-check).
- **Both:** `prescribed_flow` and, in a channel, `duct_flow` ([below](#flow-rate-and-reynolds-number)).
- **Fields (`fields.npz`),** named as the registry names them:
  - `node_coordinates`: the vertices of the whole reference mesh. `fluid_node_map` and `solid_node_map` give each
    side's vertices in it, and `fluid_triangles`, `fluid_edges`, `solid_triangles` and `solid_edges` are local to
    each side's vertices;
  - fluid: `velocity` (P2: the side's vertices, then its edge midpoints) and `pressure` (vertices);
  - solid: `displacement` (P2, on the reference mesh);
  - `position`: the moved fluid vertices, on which the fluid fields live (once when steady, at every kept instant
    when transient);
  - transient: `time`, `kept_time_index` and `solid_velocity`.
- **Keeping fields (`fsi.transient2d`):** `save_every` N keeps the fields at `time[0]`, every N-th instant and the
  last. The histories are kept at every instant. The summary and the log say "M of S instants keep fields (every
  N)". The pressure has no value at `time[0]`, so `pressure` holds the kept instants after the first.
- **Size:** the kept fields are estimated before the solve. Above 2 GiB the run is refused, `E-DOMAIN` at
  `physics.<name>`, with the estimate: raise `save_every`, take fewer study times or a coarser mesh.

### Flow rate and Reynolds number

- **`prescribed_flow {name: {...}}`:** the outward flow rate (m²/s per metre of depth) that each prescribed velocity asks
  for (`requested`) and that the solution carries (`actual`), once when steady and at `time[1:]` when transient. An inlet
  edge that ends at a wall or at the solid loses flow to the corner at rest, so its midpoint velocity is raised to carry
  the flow, as in [`flow.navier_stokes2d`](flow2d.md) (`corrected_points`). An inlet of a single edge is left as it is
  (`uncorrected_points`). A flow rate more than 1 % off adds `W-PRESCRIBED-FLOW` at `prescribed_velocity.<name>`.
- **`duct_flow`:** the Reynolds number ρ v D_h / μ of a plane channel. With the hydraulic diameter D_h = 2H and the mean
  speed v = q / H it is 2ρq/μ, whatever the height, so it holds along the channel, also where the solid has moved its
  wall. q is the largest flow rate through an end, over all times when transient; openings that a wall
  separates at one end count together, and H is then the whole height of the fluid there. **Above 2300 the run adds
  `W-LAMINAR-LIMIT`** at `physics.<name>`: the real flow is usually turbulent there, so the load on the solid and its
  displacement may not be the real ones. Nothing is refused.
- A channel is a rectangle whose two opposite sides are walls over their whole length: fluid edges at [0, 0], or a solid.
  Fluid must be able to cross both other sides. Unlike in `flow.navier_stokes2d`, solids and voids inside it do not
  matter: the number is that of the channel they stand in.

## Meshing and the interface

- The region mesh is relabelled to the engines' two regions, `fluid` and `solid`. The interface is the set of edges
  that a fluid and a solid triangle share; a solid region that shares no edge with the fluid is refused.
- A fluid triangle whose three vertices lie on prescribed-velocity edges or on the interface is split at its centroid,
  as flow2d does for prescribed-velocity corners: Taylor–Hood needs a velocity node off the fluid's Dirichlet
  boundary in every triangle. The summary gives the count.
- A solid region one triangle thick (no vertex inside it) is stated, not refused: `I-FSI-THIN-SOLID` at its feature.
  A P2 triangle carries a quadratic displacement across the thickness, so bending is represented, too stiffly in a nearly incompressible or long and thin
  cell, and stresses across it are coarse. The [mesh check](#the-mesh-check) judges a steady run.
- Before the solve the kind prints the unknowns of both fields and the order of the work: for a transient run,
  steps × about 4 coupling iterations (IQN-ILS in the engine's runs), each one fluid and one solid factorization.

## Failures

A coupling that does not converge, a solid or fluid Newton failure or a moved fluid mesh that inverts a triangle is refused,
`E-DOMAIN` at `physics.<name>`, in the engine's words: the iteration count and last change (steady), or the step,
the time, the cause and the restarts used (transient). A failed run writes nothing and reports no partial history.

A flow that is too fast for a steady solution started from rest, or that is not steady at all, fails in the fluid
iteration, and the refusal says what a document can change. Of nine flaps in a channel that failed at Reynolds numbers
of 66 to 144 on the channel height, eight converged at 0.4 times the inlet velocity, and all nine ran 20 steps of a start in
`fsi.transient2d`. Halving every cell helped one. At a Reynolds number of 200, 0.4 times the velocity was enough for 7 of 10 others, and 0.2 times
for all 7 that were tried.

## The mesh check

After a steady solve the run compares its own solution with a smoother one, the strain averaged at the vertices, without
solving again. The summary's `mesh_check` holds their numbers, and two warnings at `mesh.element_size` read them:

| Code | When | What to do |
|---|---|---|
| `W-FSI-SOLID-CELLS` | the strain of the solid jumps between cells by more than 2 % of its elastic energy (`solid_recovery_share`) | at least two cells through the thickness of the solid |
| `W-FSI-FLUID-CELLS` | the same share of the flow's dissipation (`fluid_recovery_share`), times how strongly inertia outweighs viscosity (`fluid_inertia_ratio`), is above 0.35 | half the cell size in the fluid, first in the gaps and beside the solid |

They tell of two errors that the documents used to make in silence. A thin, nearly incompressible solid with less than one
cell through its thickness came out up to 18 % too stiff. A fast flow through a narrow gap on coarse cells gave up to 36 % too
much drag. A slow flow on the same cells is right, and the second warning leaves it alone.

The limits were chosen on 150 random documents and judged on 200 others: clamped roofs, flaps, and a plate behind a cylinder,
a shape they were not chosen on. The reference is the same document on cells of a quarter of the size. In 56 documents that
reference was not settled within 3 %, or could not be solved, and 13 did not converge; 131 were judged.

| Error of the displacement or the drag | Documents | Told |
|---|---|---|
| above 20 % | 4 | 4 |
| 10 to 20 % | 2 | 1 |
| 5 to 10 % | 14 | 14 |
| 1 to 5 % | 73 | 11 |
| below 1 % | 38 | 2 |

| Criterion, registered before the code | Measured |
|---|---|
| of the documents more than 10 % off, at most 10 % silent; none above 20 % | **registered, not met**: 1 of 6 silent, 11 % off; none of the 4 above 20 % |
| of the documents within 1 %, at most 5 % told | **registered, not met**: 2 of 38, 5.3 % |
| halving every cell lowers the estimate in at least 90 % | 53 of 55 |
| the fields are unchanged, and the example is silent | equal in every bit |
| the same numbers in another length unit | within 1e-9 |

- **What it missed** is the plate behind the cylinder: its drag was right within 0.2 %, but it moves sideways by the small difference
  of the pressures on its two sides. **A review found that this can be large:** see [loads that cancel](#loads-that-cancel).
- **The two false alarms** were fluids at 0.41 and 0.38, just above the limit of 0.35.
- `fsi.transient2d` has no such check. Its time steps were tried on 16 starts of a flap, at 9 to 53 steps per natural period:
  the largest error was 5 %. Its mesh was not tried.
- Neither warning says that the steady solution exists. Three fast flows gave an answer on the document's cells and did not
  converge on cells of half the size.

### Loads that cancel

A plate along the flow is pushed from both sides, and its displacement is the small difference of the two loads. The mesh check does not see
an error in it. The run then adds **`I-FSI-BALANCED-LOAD`** at `physics.<name>`, a note and not a warning: halve the cells of the solid and of
the fluid beside it, and compare the displacement, even where the drag is settled.

It is read from the solution: `interface_work_ratio` of `mesh_check` is below 0.8. It is |Σ F·u| / Σ |F·u|, F the forces on the interface and u the
displacement of the solid, once with these forces and once with the forces less their mean pressure; the larger counts. It is near 1 where the
load pushes one way. The mean pressure is taken out because a pressure common to all sides does work in and out: it grows with the length of the
channel behind the solid, and says nothing of the load that bends it.

An independent review of the mesh check drew other shapes, with the same reference and the same condition that it is settled:

| Shape | Judged | More than 10 % off | Of these warned |
|---|---|---|---|
| Short thick blocks | 43 | 5 | 5 |
| A channel between two elastic walls | 17 | 2 | 2 |
| Slender plates that hang from the top | 27 | 1 | 1 |
| Plates behind a cylinder, off the middle | 78 | 6 | **1: registered, not met** (at most 10 % silent) |

The displacements of the five silent plates were 11 to 27 % off; the drag of one was 19 % off, that of the others about 1 % or less. None of the 35 documents within
1 % was warned. The first note compared the forces as they are with a limit of 0.4, chosen on these 165. **A second review found it wrong both ways**: it fired on 10 of 79
shapes that are pushed one way, flaps far from the outlet among them, and missed plates 26 and 18 % off behind a cylinder. The rule above and its
limit are that review's; it was judged on new documents:

| Criterion, registered before the code | Measured |
|---|---|
| at least 90 % of the documents more than 10 % off without a warning get the note | **4 of 6: registered, not met.** The two without it are plates behind a cylinder, 19 and 13 % off. The review's own documents: 3 of 5 |
| at most 5 % of the shapes that are pushed one way get it | 0 of 83: met |
| the ratio of a flap changes by at most 0.1 for a channel of 30 to 600 mm behind it | 0.01 for each of three flaps: met |
| the fields are unchanged, and the shipped example gets none | equal in every bit |

- **The note does not say that the answer is wrong.** Of 54 new plates behind a cylinder 52 get it, and 47 of the 54 are right within 5 %. No combination of the three numbers above and
  the ratio told the wrong ones from the right ones (rank correlation with the error at most 0.38), which is why it is not a warning.

## The interface-power check

With Newmark's rule the solid's acceleration alternates from step to step, and the fluid's interface velocity, a
difference of positions, does not follow it. The [engine page](../galerkin/fsi.md) records the resulting energy
defect of the interface transfer, whose cause is not established. A run can look plausible while the work the two
sides exchange parts, so every transient result is checked. With W_s and W_f the two stored interface powers (the
same fluid force times the solid velocity, and times the mesh velocity the fluid used) and the trapezoid rule on the
instants, the interface work mismatch is

E = max over t of |∫₀ᵗ (W_s − W_f) dt| / max(∫ |W_s| dt, ∫ |W_f| dt), the two integrals over the whole run.

An alternation that cancels from one step to the next does not count; a drift of the work exchanged does.
`W-FSI-INTERFACE-POWER` (at `physics.<name>`) is raised when E > 5e-2. The summary gives E as
`interface_work_mismatch`. This measure replaced the registered one after the runs below (post hoc, see
[the post-registration changes](#post-registration-changes)).

E compares two powers built from the same fluid force, so it cannot see a wrong traction sign or a force scaled on
both sides. A unit test (K7) recomputes the fluid's interface power from the stored states, as the reaction of the
discrete momentum residual on the interface degrees of freedom, and compares it with the stored power. On K3 they
agree to 1.6e-16 of the largest.

Until the engine's interface transfer is fixed, a smaller time step can make a run worse. On the flap it did not
(halving the step lowered E from 4.76e-3 to 2.11e-3), but do not take a smaller step as a check by itself.

What it measured (2026-12-23, one thread, post hoc):

| Run | E | Warns |
|---|---|---|
| `fsi_flap_startup.json` (20 steps) | 4.76e-3 | no |
| the same, `spectral_radius` 0.8 | 4.68e-3 | no |
| the same, `consistent_start` true | 4.79e-3 | no |
| the same, both | 4.91e-3 | no |
| the same, `relative_tolerance` 1e-9 | 4.76e-3 | no |
| the same, half the time step (40 steps) | 2.11e-3 | no |
| the same, `relative_tolerance` 1e-2 | 0.21 | yes |
| K3's plate cavity (below) | 1.16e-2 | no |
| K3, `relative_tolerance` 1e-2 | 3.45e-2 | no |
| K3, `relative_tolerance` 1e-1 | 1.48 | yes |
| the engine's case M at p = 0.7 (energy growth) | 0.853 | yes |

The tip displacement of the flap agrees across the sound runs to 3e-4 of its value in x and 1 % in y. Read the
warning as a reason to tighten `relative_tolerance` and to compare the probes across a time step and a
`spectral_radius` before relying on the energies.

## The energy check

The engine checks the coupled energy of every transient run ([the engine page](../galerkin/fsi.md#the-energy-check)):
the solid's and the fluid's energy, with the dissipation and the outflow, against the start energy, or against the
work of the given loads in a run driven from rest. When energy enters that no load gave, the run warns
`W-FSI-ENERGY` (at `physics.<name>`), naming the likely cause; `--strict` stops on it and `accept` acknowledges it,
as for the kind's other run warnings. The summary gives `energy_excess` and `load_power_per_depth`. A document starts
from rest, so the start mechanisms the engine page describes need a start shape, which a document cannot give; what
a document can meet is the transfer's growth below a critical time step. The shipped start-up example does not warn
(`energy_excess` 4.7e-3 against its bound 2e-2, the interface transfer's share); the engine's case M, whose energy grows, does.
The balance counts the kinetic energy that an inflow carries in (`inflow_kinetic_flux` of the engine); before it did,
the start-up example started at 0.5 m/s warned at Δt 0.05 and 0.025 with forces within 0.03 %, and now it is silent.
An inflow from rest at a coarse step can still warn for the interface transfer: on the engine page's plate an inflow
ramped from rest warns at step 10 of Δt 0.02, and the text names half the step, which removes it and brings the
largest deflection from −24 % to −8.7 % of Δt 0.0025's ([Limits](../galerkin/fsi.md#limits)). Below a critical
step the transfer's growth is the other case, and then the text names a larger step.

## The time-step check

A coarse time step can make an inflow-driven run 10 to 60 % off in its largest deflection, and no other check says
so: the run is stable, its energy closes and its forces look reasonable. So every `fsi.transient2d` run solves the
document once more with every other instant of `study.time` (twice the step; with an odd number of steps the last
instant is left out of both) and compares the largest displacement of the solid's interface over the run.

- More than 4 % apart: `W-FSI-TIME-STEP` (at `physics.<name>`). The error at the step is at least of this order,
  unless the structure rings faster than the steps. The message gives a step to use: the step split into 2^k parts,
  k the smallest whole number with the change over 2^k at most 1.5 %, and at least 1; if the run at that step warns
  again, halve once more. If a run at a smaller step reports `W-FSI-ENERGY` or fails, go back to the smallest step that did not; if that run still reports
  `W-FSI-TIME-STEP`, no time step may get within 5 % for the case: give the inflow a slower, smooth rise or refine
  the interface mesh.
- **It judges only the largest deflection**, not the forces and not the late times of the run. When it warns, its
  text also gives, for information, how much the last 10 % of the steps (the RMS of the largest interface
  displacement there) and the largest force on the interface change at twice the step; those numbers never decide
  the warning.
- An inflow or moving wall that starts suddenly (at the first instant a prescribed velocity differs from the fluid at
  rest by more than 5 % of its largest value) cannot be checked by comparing steps: `W-FSI-TIME-STEP-UNCHECKED`. Give
  it a rise.
- If the check itself fails, the run keeps its result and reports `W-CHECK-FAILED` at `physics.<name>`: compare a
  run at half the time step yourself. The information-only numbers are left out when they cannot be measured; they
  never change the verdict.
- The run at twice the step failing or growing (its largest displacement more than twice this run's) is also
  `W-FSI-TIME-STEP-UNCHECKED`; the result is kept, but nothing confirms it.
- When the solid's first period without fluid has fewer than 4 steps, `I-FSI-TIME-STEP-RINGING`: ringing at that
  period is not visible to the comparison; no problem if the inflow rises much more slowly than that period. The fluid
  only lengthens the real period. A silent comparison is not a proof.
- Fewer than 4 steps are not checked (`I-FSI-TIME-STEP-NOT-CHECKED`).

**Cost.** The second run has half the steps and keeps no fields. Measured on 235 pairs of runs of plates and the
flap example (one thread, 2.1 GHz): it adds a median of 54 % of the run's time, and at most 84 %. On 187 later runs (2D, 3D and documents) it added
50.4 % of their total time, and at most 95 % to a single run. The shipped
start-up example takes about 61 to 73 % longer. Peak memory is the same with the check on and off (262 MiB
for the start-up example on one process): the second run's fields are dropped once its largest displacement is
read. In long runs the peak can grow by about the coarse run's history, since the run's own fields stay in memory
while the coarse run is solved. **To turn it off,** give `"check_time_step": false` in the physics entry;
the run then reports `I-FSI-TIME-STEP-NOT-CHECKED`. The result's arrays are the same, bit for bit, either way.

**A short pulse.** Comparing two steps cannot see an error that both steps make alike. On a 3D plate driven by a
half-sine inflow pulse of 0.05 s, Δt 0.04 was 55 % low in the largest deflection and silent: the runs at 0.04 and
0.08 both missed the same peak (d 1.9 %). If the inflow or the load has a short pulse, take a step that is a small
fraction of the pulse's width (at most a fifth), whatever the check says.

**Guidance.** On the plates of the survey behind the check, the error of the largest deflection came mostly from two
causes, not from the time integration's damping (Newmark and generalized-α at ρ∞ 0.8 and 0.5 agreed within 4 points):
an inflow that rises over few steps (runs within 5 % had at least 8 steps in the rise) and too few steps per period
of the plate (about 15 or more). A slower, smooth rise cut the error at Δt 0.02 from about −24 % to −3 to −8 % on
plates resolved in time; a plate with under 2 steps per period stayed about −31 % off whatever the rise.

The engine functions `galerkin.fsi.check_time_step_2d` and `galerkin.fsi3d_transient.check_time_step_3d` run the
same rule on a run of the engines; called directly, the engines do not check.

## Cost

On one thread of a 4-vCPU Xeon at 2.1 GHz: the steady example (1,743 triangles) about 3 s; the transient example
(20 steps) about 35 s, that is 1.7 s per step at 4.6 coupling iterations per step. The steady FSI1 benchmark on a
5,333-triangle document mesh takes about 20 s. Short transients of a few dozen steps on coarse meshes run in
minutes. FSI2 and FSI3 do not: the engine's records put FSI3 on its coarsest mesh (1.5 s at Δt = 0.002) at hours.
The kind does not refuse a long run; it prints what it will cost.

## Validation

The gates were registered before the code on 2026-12-22, with an amendment the same day. The tests are in
`tests/simcase/test_fsi2d.py`; K2, K8's solve and K7 on case M are slow.

| Case | Criterion | Measured |
|---|---|---|
| K1: both examples (the transient one shortened to 3 steps, with `spectral_radius` 0.8, `consistent_start` and `save_every` 2) against hand-written engine calls on the test's own mesh | every array and history identical bytes, else within 1e-12 | pass |
| K2: FSI1 (Turek, Hron, Razzaq, Wobker and Schäfer 2010, Table 2) on a document mesh of B1 size (2,096 triangles; the bar finer than B1's), the parabolic inflow given to the engine | u_y(A) within 3 %, u_x(A) within 5 %, drag within 1.0 %, lift within 5 % | u_x −0.62 %, drag −0.08 %, lift −1.35 %; u_y +5.88 %, **registered, not met** (see below for the earlier −8.56 %) |
| K3: the engine's plate-in-a-cavity case E (geometry and materials) as a document, at rest, with a uniform inflow through the top ramped from 0 to 0.1 m/s over 0.1 s, 10 steps | energy defect max \|δ\| / E_ref ≤ 2e-2 | 1.2e-4 |
| K4: the refusals of the sections above, those before the solve with the engine replaced by a stub that fails | each with its code and path | pass |
| K5: the steady example in mm, mm/s, g/cm³ and MPa against SI | identical bytes | pass |
| K6: six faults injected in the kind (E and ν exchanged, the interface left out of a force, probes at deformed points, `spectral_radius` dropped, one kept instant fewer, the roles swapped) | each fails a gate | each caught (K1, K2, the summary test or K4) |
| K7: the warning on built histories and on the engine's case M at p = 0.7 | fires on M; silent on K3 | fires on M (D 0.87, A 0.74); on K3 it fires (D 5.6e-2, A 0.80): **registered, not met**. The post hoc measure E fires on M (0.853) and is silent on K3 (1.16e-2) |
| K8: on the Turek–Hron document (5,333 triangles) the name `outer` borders both sides | the fluid engine gets its 59 fluid edges and the solid engine its 5 clamp edges; the clamp does not move and the fluid velocity is 0 on the 59 edges | pass |
| G: determinism, twice in a process and in a fresh process | identical bytes | pass |
| Post hoc (2026-12-23): `force_boundaries` of `["interface"]` on the steady example against the sum of `interface_force`; on the 3-step start-up of K1, against the coupling's step force rebuilt from the stored states | within 1e-12 of the force | equal to rounding. Before the fix the steady example gave (0.126052, −0.024504) N/m against (0.126051, −0.021741) N/m, F_y 12.7 % apart, and the start-up's last F_y −0.053324 N/m against −0.041388 N/m |

The channel checks were registered on 2026-12-23, before the changes they judge, and are in
`tests/simcase/test_fsi2d_channel.py`. The channel is 2 m long and 0.5 m high, with an elastic floor layer 0.1 m thick.

| Check | Criterion | Measured |
|---|---|---|
| Reynolds number of that channel, against 2ρUH/μ by hand and against `flow.navier_stokes2d` on the fluid's rectangle | within 1e-6 | met |
| `W-LAMINAR-LIMIT` | silent at Re 2,200, raised at 2,400 and 5,000 | met. With a flap on the floor raised at 2,400; at 5,000 the steady flow past a flap 0.05 or 0.1 m high does not converge, each on two meshes: **registered, not met** |
| The largest Reynolds number of a transient inflow that rises and falls | within 1e-6 of the largest inflow's | met with a stiff floor (200 GPa). With a soft one (200 kPa) 1.4e-4 above, **registered, not met**: the moving floor pushes fluid out, and the outlet carries more than the inlet |
| Flow rate of an inlet beside the held layer, on 4, 8 and 16 edges (registered as 3, 5 and 10, which the mesher does not give) | within 1e-9 of U H; without the correction 1/(6n) is missing | met |
| An inlet of one edge | `W-PRESCRIBED-FLOW` | met: 16.7 % off |
| The layer held at its bottom only, or by a displacement that is not zero | refused before the solve, at the inlet's name | met |
| The flap example, and a solid that slides along a wall at rest | the same bytes as before the change | met |

- **FSI1 as a document.** Since 2026-12-23 the inflow can be written: `"left": {"profile": "fully_developed",
  "mean_velocity": ["0.2 m/s", "0 m/s"]}` ([velocity profiles](flow2d.md#velocity-profiles)). On the 5,333-triangle mesh the
  document gives u_x −0.16 %, u_y +1.33 %, drag −0.01 % and lift +0.35 % of the published values, inside K2's bounds
  (registered before the run, the values known from the engine), and the engine's answer to the same parabola within 1e-12.
- **K2 was made before a document could write FSI1's inflow.** Its test builds the document's mesh, arguments and outputs with the kind and gives the
  engine the parabola. On the registration's finer mesh (5,333 triangles; post hoc, not a gate) all four quantities are
  inside their bounds: u_x −0.16 %, u_y +1.33 %, drag −0.01 %, lift +0.35 %. So the u_y miss on the B1-size mesh is a
  resolution effect of the coarser cylinder and channel. The errors fall when all three element sizes of K2 are scaled
  together:

  | Scale | Triangles | u_x | u_y | Drag | Lift |
  |---|---|---|---|---|---|
  | 1 (K2) | 2,096 | −0.62 % | +5.88 % | −0.08 % | −1.35 % |
  | 0.7 | 3,032 | −0.65 % | +5.72 % | −0.03 % | −0.17 % |
  | 0.5 | 5,745 | −0.35 % | +2.78 % | +0.02 % | −0.09 % |

  Until 2026-12-23 K2 gave u_y −8.56 %, then −4.21 % for a short time: both were partly the coarse cylinder, a 16-sided polygon,
  because the `element_size` that the document's `mesh.controls` puts on the void cylinder had been ignored. Drag (−0.6 to
  −0.9 %) and lift (+3.1, +6.1, −2.8 %) did not converge then.
- **K3's balance** adds to the engine's histories the power of the inflow: minus the fluid's force on the top times
  its velocity, plus the kinetic energy carried in. The ramp is linear over the whole run, chosen after a first form
  with a kink at 0.05 s gave 9.4e-2. That value is a one-instant spike, at the step after the kink, of the BDF2
  inertia in the boundary force; it cancels at the next step (the balance is 1e-6 of the energy there).
- **K7 on K3** is recorded as not met, with the registered measure's D (the largest |W_s − W_f| over the largest
  |W|) and A (its share alternating from step to step). The registered measure read the instantaneous powers, whose
  alternation cancels over steps. It warned when D > 1e-2 and A > 0.5, or when D > 5e-2, and fired on every row of
  the flap (D 5.4e-2 to 6.1e-2) while K3's energy closed to 1.2e-4.

## Post-registration changes

- `save_every` is a key of the physics entry, not of `results` (registered as `results.save_every`): the `results`
  keys are shared by every kind.
- The corner split uses the prescribed-velocity names and the interface (the registration's rule), not every boundary
  tag as the engine's test meshes do.
- The warning's text follows the engine page as it stands: it no longer says that `spectral_radius` 0.8 damps the
  alternation, since on the flap it does not.
- The interface-power check reads the work exchanged (E > 5e-2), not the registered D and A, after K7 was not met on
  K3. The new measure, its threshold and the table above are post hoc. The summary's `interface_power_mismatch` and
  `interface_power_alternation` became `interface_work_mismatch`.
- The fluid pressure is the kind's port, per vertex of the fluid's reference mesh.

## Limits

- One fluid and one solid material; constant properties; plane strain; per metre of depth.
- The documents start at rest. An inflow may vary along its boundary ([velocity
  profiles](flow2d.md#velocity-profiles)).
- No numerical damping with Newmark's rule (the default), and the interface powers alternate as described above.
- `prescribed_velocity: {}` is accepted. With no prescribed velocity (and, in `fsi.transient2d`, no body force) nothing
  drives the fluid, and every field is zero.
- A `depth` written on the component has no effect: every result is per metre of depth.
- Partitioned coupling has an added-mass limit: a solid much lighter than the fluid it moves needs many coupling
  iterations, or does not converge.
- The [mesh check](#the-mesh-check) covers steady runs only and does not see an error in a small difference of large forces, which
  a note tells of ([loads that cancel](#loads-that-cancel)).
- The engine's own limits apply: see [galerkin.fsi](../galerkin/fsi.md).
