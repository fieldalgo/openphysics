# Species transport documents (`species.transport2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/species_transport2d.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) · [Document format 0.3](document_format.md)

The type solves the transport of diluted species with mass-action reactions on material regions through
[`galerkin.species_transport`](../galerkin/species_transport.md), on P1 triangles, per metre of depth, steady or in
time. Its key rule: **a rate constant's unit must match its reaction's order**, and a document whose unit does not is
refused before anything is meshed.

```python
from simcase import Document, run, examples

reactor = run(Document.from_dict(examples.EXAMPLES["species_tubular_reactor"]))
reactor.concentration["C"]                     # (N,) mol/m^3 at the nodes
reactor.summary()["balance"]["A"]["closure"]   # the species balance, per metre of depth
```

Shipped example: [`species_tubular_reactor.json`](../../../examples/simcase/species_tubular_reactor.json), the series
reactions A → B → C in a 100 mm × 5 mm tube at 1 mm/s, with a Danckwerts inlet (a mass transfer with k_m = u and the
feed's bulk concentrations) and a natural outlet.
Second example: [`species_channel_stokes_reactor.json`](../../../examples/simcase/species_channel_stokes_reactor.json),
A + B → C in a 20 mm × 2 mm channel whose Stokes flow the document solves (the `flow` block below).

## Geometry and mesh

A version 1 block with one `2d` component, meshed by `mesh.element_size` on the region route of
[`flow.stokes2d`](flow2d.md). The background needs a material: a local record that only names the medium (it may hold
just its `source`). A void feature is a hole, and its border is the boundary `outer`. An axisymmetric component is
refused by name: the engine has no axisymmetric form.

## Physics keys

- `species: {name: {...}}`, each with `diffusion_coefficient` (one value) or `diffusion_coefficient_per_region`
  (`{region: value}`, every material region), and optional `elements: {element: count}`. With elements given for
  every species, a reaction (volume or surface) that does not conserve them is refused.
- `reactions: [ ... ]` and `surface_reactions: {boundary: [ ... ]}`, each reaction with:
  - `stoichiometry: {species: ν}`, ν < 0 for reactants;
  - `forward_rate_constant`, or `forward_arrhenius: {pre_exponential_factor, activation_energy}`;
  - optional `reverse_rate_constant` or `reverse_arrhenius`;
  - optional `forward_orders` and `reverse_orders` (`{species: whole number}`); they may name any species,
    catalysts and products included;
  - optional `reaction_enthalpy`, on volume reactions only (the result then carries the reaction heat
    `heat_source_density`); on a surface reaction it is refused.
- `advection_velocity: [x, y]`, a constant vector; without it (and without `flow`) the transport is diffusion only.
- `flow: {...}`, a flow the document solves (see [The flow block](#the-flow-block)); not together with
  `advection_velocity`.
- `temperature`: required by an Arrhenius rate, otherwise reported as unused (`I-UNUSED-PROPERTY`).
- Boundary maps, each keyed `{boundary: {species: ...}}`; a species–boundary pair is in at most one:
  - `prescribed_concentration`;
  - `inward_species_flux` (the diffusive flux n·D∇c with n the outward normal, positive inward);
  - `mass_transfer`, `{mass_transfer_coefficient, bulk_concentration}`: the inward flux k_m (c_b − c).

  A boundary no map names has zero diffusive flux (outflow or symmetry; `I-DEFAULT-BOUNDARY`).
- `stabilization`: `"none"` (the default) or `"supg"`.
- In a transient study (`{"type": "transient", "time": ...}`): `initial_concentration` for every species,
  `time_stepping` (`"adaptive"`, the default, or `"fixed"`), `relative_tolerance` and `concentration_tolerance`.

## Rate constants and reaction orders

For each direction of a reaction, n is the sum of its orders: the orders the document gives, or the default |ν| of
the reactants (forward) or products (reverse). The constant is then read as the registry quantity of that n and place:

| n | Volume reaction | Surface reaction |
|---|---|---|
| 0 | `zeroth_order_rate_constant`, mol/(m^3 s), mmol/(cm^3 s) | `surface_zeroth_order_rate_constant`, mol/(m^2 s), mol/(cm^2 s) |
| 1 | `first_order_rate_constant`, 1/s, 1/min | `surface_first_order_rate_constant`, m/s, cm/s |
| 2 | `second_order_rate_constant`, m^3/(mol s), cm^3/(mol s) | `surface_second_order_rate_constant`, m^4/(mol s), cm^4/(mol s) |
| 3 | `third_order_rate_constant`, m^6/(mol^2 s), cm^6/(mol^2 s) | `surface_third_order_rate_constant`, m^7/(mol^2 s), cm^7/(mol^2 s) |

A unit of another dimension is refused before meshing, at the constant's path, with physmat's code. For 2A → B with
an m^3/(mol s) constant and `forward_orders: {"A": 1}` (so n = 1), the refusal reads:

```text
physics.s.reactions[0].forward_rate_constant: the forward rate of reactions[0] has total order n = 1 (its orders as given), so its constant is a first_order_rate_constant in 1/s (volume reaction); '3 m^3/(mol s)' does not read as one (E-UNIT-DIMENSION). With n = 1 the constant's SI unit is 1/s (E-UNIT-DIMENSION)
```

Without the orders, n is the default 2 and the same constant is accepted. An Arrhenius `pre_exponential_factor`
follows the same rule. Orders above 3 in total, non-integer orders and an Arrhenius `temperature_exponent` other than
0 are refused in documents; the Python API keeps them.

## The flow block

`flow` takes the keys and meanings of [`flow.stokes2d` and `flow.navier_stokes2d`](flow2d.md), as
[`thermal.conjugate2d`](conjugate_heat.md) does:

- `model`: `"flow.navier_stokes2d"` (the default) or `"flow.stokes2d"`;
- `prescribed_velocity` (at least one boundary; a wall is `[0, 0] m/s`; an inlet may be a [developed flow or a
  table](flow2d.md#velocity-profiles)), `traction` and `body_force_density`.
  A point two names share keeps the value of the name written first, so write the walls before an inlet;
- a boundary no flow key names is stress-free (`I-DEFAULT-BOUNDARY` at `physics.<name>.flow.traction.<side>`).

Every region's material gives `dynamic_viscosity` and, for Navier–Stokes, `mass_density`, each one constant.

**The coupling is one way.** The concentration changes neither the density nor the viscosity. The flow is solved
once, steady, before the species steps, also in a transient study. The region mesh is first split by flow2d's corner
rule (a triangle whose three vertices carry a prescribed velocity is split at its centroid); the flow and the species
are then solved on that same mesh.

**The velocity at the outlet.** The transport uses the flow's own P2 velocity everywhere, also on the boundary: on an
edge, u·n is quadratic between the two vertex values and the midpoint value. At a stress-free outlet this is the
velocity the flow solve gives there; the species kind imposes none.

**How far the discrete flow is from divergence-free.** Taylor–Hood P2/P1 makes div u_h orthogonal to the P1 pressure
space, not zero in each element. The summary reports `flow.maximum_divergence_ratio`, the largest over the triangles
of |div u_h| · h_T / U (|div u_h| at the edge midpoints, h_T the longest edge, U the largest |u_h|; U is global so
that a no-slip wall does not divide by zero). The effect on the species: the equation is in the advective form, so
the balance carries the term `divergence_term` = ∫ c div u_h dA, a false source or sink. The concentration is P1 on
the pressure's mesh, so this integral vanishes to round-off, and the balance closure is unaffected; the local error
does not vanish: each node's equation sees ∫ w c div u_h dA, which shrinks with the mesh. `flow.divergence_term_share`
gives the term over the largest advective boundary flow, per species, and `flow.maximum_divergence_ratio_at` the
centroid (x, y) of the triangle where the largest ratio sits. When the share is large, the flow's mass error matters
for the species: refine the mesh near that place (the document's mesh controls there, or a smaller `element_size`), where
the flow changes fastest, typically a corner where an inlet meets a wall.

Further reports, not gates: the largest cell Péclet number (`maximum_cell_peclet_number`, on the solved flow), the
outward volume flow per boundary, the net volume flow through the whole boundary `flow.net_volume_flow_per_depth` (each edge once) and its share of the largest boundary
flow, the pressure range and gauge, the split triangles, and for Navier–Stokes the Newton residuals and iterations.

Refusals of the flow are at `physics.<name>.flow`: a Navier–Stokes iteration that does not converge (`E-DOMAIN`,
with its steps), a refusal of the flow solver, an unknown key or model, a boundary name. The flow's own Python
warnings pass through unchanged.

The shipped channel at 0.25 mm (2332 triangles, measured on 2026-12-22): the largest |div u_h|·h/U is 0.099, the net
volume flow 3.5e-16 of the inlet flow, the divergence term 1.5e-16 to 2.8e-16 of the largest advective flow, the
largest cell Péclet number 17 (SUPG), C below zero at 2 nodes (minimum −9.1e-5 mol/m^3). The largest ratio sits at
(0.065, 1.86) mm, beside the corner where the inlet meets the top wall. The run takes 0.9 s on one thread
(mesh, flow and species).

**A steady level that nothing fixes** is refused before meshing, at `physics.<name>.species.<species>`. The rule
is the engine's (`undetermined_levels`): a species with no sink, or a combination that every reaction conserves and
no boundary holds. A velocity does not hold a level (the entering fluid brings the unknown level with it): a
species carried by `advection_velocity` or a flow block still needs a prescribed concentration or a mass transfer
(a Danckwerts inlet) somewhere, or a reaction that consumes it. A consumption of order 0 in the species does not
count: it runs at a fixed rate whatever the level, so it fixes none. The engine's closure check after the solve stays as a second guard.

**A side and a selection on its edges** may not both give one species a condition, nor both carry surface
reactions: after meshing, the second name is refused at its path (`physics.<name>.<map>.<boundary>.<species>`).
Before this check, a flux written on both counted twice. An unused selection on a side adds nothing to the
advective inflow and raises no `W-INFLOW-NO-INLET`. The same holds in the `flow` block: two names of
`prescribed_velocity` and `traction` on the same edges are refused at the second one's path (before, the first name
written won on the shared points, or the traction was dropped), and the net volume flow counts each exterior edge
once.

## Mesh once, solve on it (Python)

`simcase.species_transport2d_mesh(doc)` returns `(mesh, {region: material})`, the region mesh `run` meshes (before a
`flow` block's corner split), and `simcase.solve_species_transport2d(doc, meshed)` solves on it: the `flow` block's
corner split and flow solve when there is one, galerkin's species solve and the result, equal to `run`'s arrays bit
for bit (`tests/simcase/test_species_transport2d_exports.py`: steady with and without a `flow` block, and transient);
the summary, diagnostics included, differs only in its wall times. A boundary name without mesh edges is refused by
both, as by `run`, and another kind is refused at its type.

`simcase.solve_species_transport2d(doc, meshed, progress=...)` passes `progress` to galerkin's solve
([API](../galerkin/species_transport.md#api)): in a study in time, `progress(t, accepted, rejected)` is called after
each accepted step with the time reached (s) and the step counts so far; a steady study never calls it. It only
reads: the arrays and the summary (but for the wall times) are the same with or without it. `run` takes no callback.

`simcase.species_transport2d_least_steps(doc)` gives the fewest time steps that solve takes for the document's study
in time: with `time_stepping: "adaptive"` (the default) 1 / galerkin's `MAX_STEP_SHARE` per output interval (8: every
adaptive step is at most that share of its interval), with `"fixed"` one per interval; rejected steps, breakpoints
and the error control only add steps. A steady study gives 0. It reads galerkin's constant, so the count follows it
(`test_species_transport2d_exports.py`: a run takes at least that many steps, a fixed run exactly that many).

## Results

`species.transport2d-result-v1`, field layout `species-transport2d-p1-v1` (with a `flow` block
`species-transport2d-p1-taylor-hood-flow-v1`). `fields.npz` holds the mesh,
`concentration` (species × nodes; in a transient run, times × species × nodes, the first the initial state),
`reaction_rate_density` (reactions × nodes, mol/(m^3 s), of the last state) and, with an enthalpy,
`heat_source_density` (W/m^3). The summary gives, per species, the engine's balance (diffusive and advective inflow
per boundary, production, accumulation and the closure, per metre of depth; of a transient run also `first_instant_inflow`, the part of
`diffusive_inflow` that the prescribed boundaries take up at the first time where the initial concentration differs), the minimum concentration and the count
of negative nodes, the largest cell Péclet number, and the Newton iterations or the accepted and rejected steps.
With a `flow` block, `fields.npz` also holds `edges`, the flow's `velocity` at the P2 degrees of freedom (nodes, then
edge midpoints) and its `pressure` at the nodes, and the summary has a `flow` block with the reports above, so the
flow that carried the species can be checked.

**`W-INFLOW-NO-INLET`.** Where the velocity enters a boundary (u·n < 0) and a species has neither a prescribed
concentration nor a mass transfer there, the document gets this warning at the boundary's
`prescribed_concentration` path: in `simcase validate` for the domain sides, and in `simcase run` for every tagged
boundary. The advective form needs an inlet value there, or Newton can stall. When the solve then fails, its
`E-DOMAIN` names the sides the flow enters without an inlet value and their species (for example after the inlet
velocity's sign is reversed), in place of the advice to refine or stabilize.

**`W-PRESCRIBED-FLOW`.** The solved flow rate through an inlet of the `flow` block is more than 1 % off that of its
`prescribed_velocity`: its end points keep the velocity of a wall written before it, and it has too few elements to make
up for it (one element across a channel loses a third). Use a smaller `mesh.element_size`. The summary's
`flow.prescribed_flow` gives the `requested` and the `actual` outward flow rate, as in [`flow.stokes2d`](flow2d.md).

**`W-LAMINAR-LIMIT`.** The `flow` block's flow is laminar. In a straight plane channel of one fluid with a
`mass_density` its Reynolds number ρ v D_h / μ (the solved mean speed, D_h = 2H) is in the summary's `flow.duct_flow`,
and above 2300 the warning says, at `physics.<name>.flow`, that the real flow is usually turbulent and the species it
carries may then not be the ones solved: as [`flow.navier_stokes2d`](flow2d.md#reynolds-number-of-a-pipe-or-channel)
judges it, with the same number. A channel whose fluid gives no density says `"judged": false` and why in `duct_flow`.
Other shapes are not judged ([what the laminar limit does not judge](flow2d.md#what-the-laminar-limit-does-not-judge)). If the check itself fails, `W-CHECK-FAILED` at the flow block says so and the result stands.

**`W-CREEPING-INERTIA`.** A `flow.stokes2d` block leaves out inertia, and the block is judged as a
[`flow.stokes2d`](flow2d.md#inertia-that-creeping-flow-leaves-out) document is, with the same number (summary
`flow.inertia_check`): above 0.0447 the warning says, at `physics.<name>.flow`, that the flow's pressure drop or flow
rate is likely off by more than about 1 %, and to take `"model": "flow.navier_stokes2d"`. The number judges the flow,
not the species. In the shipped absorbing channel (the warning starts between Re 86, at 0.0446, and Re 100) the Stokes and Navier–Stokes blocks
differ as follows (Reynolds number of the channel, then the wall uptake and what leaves through the outlet):

| Re | Wall uptake | Outlet outflow |
|---|---|---|
| 86 | 0.08 % | 1.7 % |
| 200 | 0.18 % | 4.0 % |
| 600 | 0.47 % | 11 % |
| 2000 | 1.1 % | 32 % |

The wall uptake stays within about 1 %, but the outflow does not (1.7 % off already at Re 86). When only the wall
uptake matters, the warning can be accepted (`accept`, with that reason); when an outflow matters, take
`"model": "flow.navier_stokes2d"` (the default). A block whose fluid gives no density is not judged, and
`inertia_check` says why.

**`W-NEGATIVE-CONCENTRATION`.** When the solved concentration of a species falls below zero by more than the
engine's tolerance (`1e-3` of the largest |c|), in a steady result or at any output time, the document gets this
warning at `physics.<name>.species.<species>`, with the lowest value and that species' own largest |c|. It is in
`summary.json`, and `simcase run --strict` then exits 3 (the results are written). Acknowledge it with
`"accept": {"W-NEGATIVE-CONCENTRATION": "<reason>"}` in the physics block.

The message says where the lowest value is (the output time in a transient run, the node's position) and the cell
Peclet number there, and names the likely cause by it. Above 1 it is a front that the mesh does not resolve: refine
the mesh there; in a transient run smaller time steps do not remove it. Below 1, in a transient run whose diffusion layer
there, √(D t), is thinner than two cells (h the longest edge at the node), it is a change thinner than the mesh: a
held value that jumps at the start, which the consistent mass undershoots beside; refine the mesh there, smaller
time steps do not remove it. A step longer than about h²/(6 D) can hide the dip without resolving the layer; it is
not advised. t counts from the start of the run, also for a source or a flow that is switched on. Otherwise it is a
change the mesh does not resolve. With a rate that is nonlinear in a concentration it also says that the reaction
may have a second, negative solution. A species in no reaction that rises above the largest value given for it is
told too, unless `W-CONCENTRATION-RANGE` tells that rise: then this text says only the negative part (one
finding, one warning). The shipped Stokes channel (`species_channel_stokes_reactor`) run in time from empty at 1 mm falls to
−0.308 mol/m³ at 1 s on its wall, near the inlet, at a cell Peclet number of 17; relative tolerance 1e-6 instead of
1e-3 gives −0.3077, while the mesh gives −0.165 at 0.5 mm, −0.086 at 0.25 mm and −0.025 at 0.125 mm, about in
proportion to the cell size: refine the mesh, not the steps. Refining is costly here: the run to 4 s took 162 steps
and 22 minutes at 0.125 mm, against about 4 s at 1 mm. The undershoot rides the front along the no-slip walls and is
gone once the front has passed (from 20 s on the lowest value is +0.08 mol/m³).

**Prescribed concentrations that meet at a corner.** A node of two boundaries with different
`prescribed_concentration` values takes that of the boundary through which the more fluid enters beside it, whatever
is written first, so an inlet beside a wall carries the concentration it prescribes
([the rule](../galerkin/species_transport.md#formulation)). Without inflow there, the boundary written last sets the
value. The summary has `corner_nodes_taken_from`, `{species: {boundary: {the boundary whose value it holds: nodes}}}`,
and `prescribed_inflow`, the requested and the actual advective inflow `∫ c max(0, −u·n) ds` (mol/(m s)) of each inlet
with a prescribed concentration; what leaves through the same boundary is not subtracted.

Keeping the inflow makes the jump at the corner sharper for a document that had the inlet written first: the largest
concentration beside it rises, for an inlet at 1 mol/m^3, from 1.081 to 1.096
in the channel above at 0.5 mm, and at a cell Péclet number of 63 (8 elements across, D = 10⁻³ u H) from 1.017 to 1.182
with `supg` and from 1.019 to 1.457 without. These are the values the
same document always gave with the walls first, and the excess falls with the mesh: 1.182, 1.165, 1.136 and 1.088 with 8, 16, 32 and 64
elements across.

**`W-PRESCRIBED-INFLOW`.** Two inlets that meet with different concentrations cannot both be kept. The one with the
smaller inflow gets this warning when its actual inflow is off by more than 1 % of the largest one prescribed for the
species. The difference falls in proportion to the element size.

**`W-CONCENTRATION-JUMP`.** Where two boundaries prescribe different concentrations and meet with no gap, an inlet
beside an absorbing wall among them, the diffusive flux beside the corner is D Δc/(θ r) for an angle θ. The
`diffusive_inflow` of one grows, and that of the other falls, by (D Δc/θ) ln 2 at every halving of the element
(2 D Δc/π · ln 2 at a right angle): each is a value of the mesh. Their sum, the advective inflow and the concentrations
away from the corner are not affected. Use the sum, or leave a gap between the two boundaries.

**`W-CONCENTRATION-LAYER`.** A fast reaction confines the change of a concentration to a layer of thickness sqrt(D/k), and a flow against a
held value to one of D/u. A linear element as thick as the layer is straight where the concentration bends, so concentrations and the total
rate are wrong although the solve converges and the balance closes: 2 A → B with D = 1e-8 m²/s and k = 0.1 m³/(mol s) below 1 mol/m³
consumes 29 % too much with 10 elements over 10 mm, 4 % with 40 and 1 % with 80. A steady run now estimates the bend that each element
leaves out, |u·∇c − R| h²/(8 D) (h/(2 |u|) in place of h²/(8 D) where the flow is the faster; for one first-order reaction and no flow this
is (h √(k/D))²/8 of c), and warns above 6.5 % of the largest concentration. The warning is at `physics.<name>.species.<species>` and names the place and an element size.

- The estimate decides whether to look, not how far off the values are.
- A transient run is not judged.
- All species share one scale, the largest concentration. One that is thin beside the others can be off by more of its own size without a word.

**`W-CONCENTRATION-RANGE`.** Diffusion, flow and consumption give no concentration above the highest of the prescribed, bulk and initial ones,
and diffusion, flow and production none below the lowest. A solution that leaves this range by more than 1 % of the span, on a side where no reaction or inward flux
makes (or uses) the species, gets this warning at the species, at any output time. It catches overshoots beside an outflow layer, which `"supg"`
lessens but does not exclude, and a step too short for the mesh. More than 0.1 % of its largest value below zero, `W-NEGATIVE-CONCENTRATION` speaks instead. Both warnings are
acknowledged with `accept`, as above; neither changes the solution.

**`W-TIME-STEP`.** With `"time_stepping": "fixed"` the run takes one step between two study times, however far apart they are. It adds up the
error that the integrator estimates for each step and warns at `study.time` when the sum exceeds 4 % of a species' largest concentration. A front carried past a point
in two steps was 49 % off there without a word. The cure is `"adaptive"`, the default, which gives the results at the same times. More fixed steps help slowly after a
sudden start. An adaptive run is not judged. Accept the code as above.

In 396 random documents compared with steps 32 times shorter, it named all 242 that were more than 5 % off, and `"adaptive"` brought 62 of the 63 that were run again within 1 %, all without the warning.
It also spoke up for 5 of the 72 documents within 1 % (6.9 %, errors 0.5 to 0.9 %), where the criterion was at most 5 %: registered, not met. The step estimates are added without their signs, so
the sum can be larger than the error.

## Validation

[Published problems as documents](published_problems.md) compares this page's documents with published values.

The criteria were registered before the code ([engine validation](../galerkin/species_transport.md#validation) for
the solver). The tests are `tests/simcase/test_species_transport2d.py`. Measured on 2026-12-22:

| Id | Case | Gate | Measured |
|---|---|---|---|
| K1 | For n = 0 to 3, volume and surface, given and default orders, both directions: every (n, unit of order m) pair | m = n runs, the constant reaches the engine in SI; m ≠ n refused before meshing with the expected unit | 120 cases: met; Arrhenius A, the 2A → B case above: met |
| K2 | The document run against a direct engine call on the kind's mesh: (a) Danckwerts, (b) Robertson transient, (c) mass transfer and a surface reaction, with and without SUPG | bitwise equal concentrations, rates and balances | equal: met |
| K3 | The Robertson document in mmol/cm^3, cm^2/s, 1/min, cm^3/(mol s) and minutes; an Arrhenius case in kJ/mol | the same SI results to 1e-12 | met |
| K4 | The Danckwerts reactor (Pe = 1, Da = 1) at element sizes 2, 1, 0.5 mm, against `refsol.reacting_species` | exit ratio ≤ 1e-3; L2 order in [1.85, 2.15] | 2.1e-7; 1.92: met |
| K5 | Unknown species, element imbalance, a temperature exponent, Arrhenius without temperature, an unknown boundary, a pair in two maps, volume sources, transient keys in a steady study, axisymmetric | refused by name | met |
| K6 | An inflow side without an inlet value | `W-INFLOW-NO-INLET` in validate and run; none with inlet values | met |

The `flow` block was added by amendment 1 (registered before its first run):

| Id | Case | Gate | Measured |
|---|---|---|---|
| K2(d) | The channel: Stokes at 0.25 mm and at 1 mm (corner triangles split), Navier–Stokes at 0.25 mm | the flow bitwise equal to a `flow.stokes2d` / `flow.navier_stokes2d` run; the species bitwise equal to a direct engine call with that flow result | equal: met |
| K5 | An unknown model or key, `flow` with `advection_velocity`, a missing viscosity or density, an unknown boundary, a boundary in two flow maps, no prescribed velocity | refused by name with its path | met |
| Diagnostics | `I-DEFAULT-BOUNDARY` of the flow; a Navier–Stokes iteration that does not converge; an inlet without an inlet value | at `physics.<name>.flow…`; `E-DOMAIN` at `physics.<name>.flow`; `W-INFLOW-NO-INLET` in validate and run | met |
| Fields | velocity, pressure and edges saved | equal to the flow result | met |
| Example | The shipped channel | closure ≤ 1e-10 of the largest balance term | at most 2.6e-15 (A, B, C): met since 2026-12-24, when the engine began to take one Newton step more for an open balance; 1.95e-10 and 2.46e-10 before |

Prescribed concentrations that meet at a corner (criteria registered before the code, 2026-12-23; tests
`tests/simcase/test_species_transport2d_corners.py` and `tests/galerkin/test_species_transport_corners.py`):

| Case | Gate | Measured |
|---|---|---|
| A 2 mm channel, inlet 1 and walls 0 mol/m^3, the boundaries in three orders: constant velocity and `flow` block at 0.5, 0.25 and 0.125 mm; transient at 0.5 mm | the inlet's advective inflow within 1e-10 of c u H; the same concentrations bit for bit in every order | to rounding; equal: met. Before the change an inlet written first lost 20.8 % (0.5 mm) to 5.2 % (0.125 mm) with the `flow` block |
| The walls written first, and the shipped examples | concentrations bitwise as before the change; the sum of the diffusive inflows within 1e-12 | equal; 3e-17: met |
| Two inlets at a corner | the loss within 1e-10 of \|Δc\| u h/2, in either order; a warning above 1 % | met |

The laminar limit of the `flow` block (registered before the code, 2027-01-02;
`tests/simcase/test_laminar_limit_carried_flows.py`):

| Id | Case | Gate | Measured |
|---|---|---|---|
| L1 | The absorbing channel with its viscosity divided by 1, 43, 50, 1150, 2400 and 5000 (Re 2 to 10,000), Stokes and Navier–Stokes blocks, against the same flow as a `flow.stokes2d` / `flow.navier_stokes2d` document | the same code and the same Reynolds number; none silent above 2300 | the same, bit for bit; `W-LAMINAR-LIMIT` at Re 4800 and 10,000 and not at 2300.0: met |
| L1 | The shipped examples and the existing tests | no new warning; result arrays bit-identical | 0 new warnings in the species tests; arrays identical in both shipped examples with a `flow` block: met |
| L1 | A block whose fluid gives no density (the shipped reactor) | no warning, and the summary says why | met |
| L1 | Added time | below 1 % of the run | 76 ms of the absorbing channel's 10.3 s (0.74 %): met |
| L1i | The creeping-flow inertia of a `flow.stokes2d` block, judged as `flow.stokes2d` judges it | the same number and code as `flow.stokes2d` at viscosities / 1, 43, 50, 1150 and 5000 | bit for bit: met |
| L1i | The creeping-flow inertia of a `flow.stokes2d` block: its cost | added time below 1 % of the run | 415 ms of 10.3 s (4.0 %; about 290 ms of 11.5 s, 2.5 %, after the numbering below): **registered, not met**. Shipped all the same, a departure from the registration's "not met, not shipped": the check costs 0.05 to 0.4 s a run, and without it a Stokes block returns outflows up to 32 % off with no word. The P2 numbering is read from the solve's edges instead of being built again (the same integers) |

### The mesh warnings (2026-12-24)

Registered before the code, with one amendment; random documents (1 to 3 species; no, first-, second-order, chained and surface
reactions; cell Péclet numbers to 150) against separately written 1D finite volumes. The error is the larger of the concentration's and the total
rate's. No threshold was changed. Tests: `tests/simcase/test_species_resolution.py`.

| Id | Criterion | First sample (19,286) | After the amendment, new sample (14,092) |
|---|---|---|---|
| R1 | above 5 % without any warning: at most 0.5 %; above 10 %: none | 6 of 5,167, the largest 7.2 % | 3 of 3,648, the largest 6.2 %: met |
| R2 | `W-CONCENTRATION-LAYER` below 1 %: at most 2 % | 73 of 11,891 | 65 of 8,841: met |
| R3 | solved again with the advised size: the warning gone in 90 %, at most 5 % off in 95 % | gone in 752 of 837: not met; 24 above 5 % | gone in 631 of 633; none above 5 %: met |
| R4 | `W-CONCENTRATION-RANGE` exactly where the solution leaves the range by 1 %, and the reference does not | rounding of uniform concentrations was reported: not met | 479, none missed: met |

The amendment, after the first sample: the advised size also respects D/u, and a departure below 1e-6 of the concentration is rounding.

## Limits

- Constant values only: no position or time callbacks, no volume sources.
- Integer orders up to 3 in total; Arrhenius with exponent 0.
- The engine's limits hold: with `stabilization` `"none"` and a cell Péclet number above 1 a run raises
  `W-CELL-PECLET-UNSTABILIZED` (the engine's `CellPecletWarning`); a zero-order consumption is not stopped at 0; reactions act in every region
  ([engine limits](../galerkin/species_transport.md#limits)).
- A constant velocity, or a steady flow solved once by the `flow` block (one way: no concentration-dependent
  density or viscosity, no transient flow). The multiphysics velocity port is not planned now.
- The `flow` block is laminar and judged by the laminar limit only in a straight channel above Re 2300. A
  `flow.stokes2d` block is now warned about its left-out inertia above about Re 86 in the absorbing channel; there its
  wall uptake differs from Navier–Stokes by up to 1.1 %, but its outlet outflow by up to 32 % (above).
  The number judges the flow over the whole channel, so a long one warns later: in the absorbing channel made 100 times
  as long as it is high (0.1 mm elements) it stays quiet up to about Re 425 while the outflow is 6.0 % off at Re 300 and
  8.3 % at Re 420 (0.0440, just under the limit), the wall uptake within 0.03 %.
- One component, planar 2D. Python, the command line and Studio's 2D physics page
  ([Studio](workspace.md#species-transport-on-the-2d-page)); Studio's other routes refuse it.
