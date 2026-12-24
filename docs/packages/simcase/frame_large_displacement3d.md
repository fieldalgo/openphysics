# Large-displacement 3D frames (`mechanics.frame_large_displacement3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/frame_large_displacement3d.md)

[Documentation home](../../README.md)

This document type follows the static path of a 3D frame under λ times its nodal loads, with large displacements
and large rotations and small strain. It is solved by
[`galerkin.frame3d.solve_frame_3d_nonlinear`](../galerkin/frame3d.md#geometrically-nonlinear-statics), without
Python. The path is followed by load control or by arc length, and the limit points and bifurcations on it are
found and listed.

| Type | Engine | Study |
|---|---|---|
| `mechanics.frame_large_displacement3d` | `solve_frame_3d_nonlinear` | the static path λ q, large displacements and rotations |

The frame is the `geometry.frame` block of the [3D frames](frame3d.md) (`mechanics.frame3d`): named nodes, sections
and members, read and built by the same code, so the same block gives the same nodes and members word for word.
`simcase.run` and the command line run it, and Studio's [3D frames page](workspace.md#3d-frames) runs its path with
progress, the state slider, stability at every state and the load–displacement curve.

## What it does and does not do

- **Loads keep their direction.** Every nodal force is a dead load: it keeps its global direction along the whole
  path, scaled by λ. There are **no follower loads** (a pressure or a force that turns with the member).
- **Moments are planar only.** A nodal moment is about a fixed global axis, and it is accepted only when the model
  is planar: all nodes in one plane, the forces in it, the moments normal to it and every beam's orientation in it
  or normal to it. A moment in a model that is not planar is refused before the solve with the engine's words:
  only fixed-axis moments in planar models are supported, and **semi-tangential moments are not in this version**.
- **The material stays linear elastic.** No yield is modelled, whatever the stress. The summary reports the
  largest fibre stress at the section points. If a member's material gives `yield_stress`, `W-YIELD-EXCEEDED`
  names the first state where a stress exceeds it, and the member most over its yield stress at that state, with
  its stress and the other members over yield there: the computed path past that state is not physical for that
  material (it would have yielded). A beam is checked at its section points; a truss bar, which carries the axial
  force only, with |N/A|; a beam whose section has no section points with |N/A| too, a lower bound that leaves the
  bending out (the warning says so).
- **Not in this kind:** **no end releases** (`released` on a member is refused at the member), no **member loads**
  (line loads, point loads inside members), no **springs**, no **prescribed** displacements, no **gravity** and no
  **temperature** loads. Each is refused by name (`E-KEY-UNKNOWN`, in the kind's words), and the linear
  [`mechanics.frame3d`](frame3d.md) takes them all.
- Holding exactly one rotation component of a node is refused: under large rotation it constrains no rotation
  coordinate. Hold none, two or three.
- **Bifurcations.** The path stays on its primary branch through a bifurcation: there is no branch switching. A
  perfect column stays straight on this path. A small sideways load (an imperfection) shows the buckled path. The
  summary says both when it lists a bifurcation. A bifurcation below the full load (0 < λ_b < 1) raises
  `W-BIFURCATION-BELOW-LOAD` at `physics.<e>.nodal_loads`, and the summary gives it as
  `bifurcation_below_full_load`. It is not `W-LOAD-ABOVE-LIMIT`: the perfect structure does carry the full load,
  on its unbuckled branch, but that branch is unstable past λ_b, and a structure with any imperfection buckles near
  λ_b. So the warning says that, not that the load is not carried.
- **Load control cannot pass a limit point.** A step past one either fails, and the path stops with
  `E-PATH-STOPPED`, or lands on another branch, which the engine warns of (`W-PATH-JUMP`). Use arc length to pass
  limit points.
- **Arc length can change branch with long steps.** A long arc-length step can cross from the branch it started on
  to another one, and no test of the engine proves that it did not. On the shallow arch of the tests (span 2 m, rise
  0.15 m, 20 chords), fixed steps of 30 mm leave the branch after state 2: the critical point there cannot be placed
  (`W-CRITICAL-POINT-UNPLACED`) and the path reaches λ ≥ 1, which the arch with steps of 20 mm never does (its one
  limit point is λ = 0.8931). The agreement of two step sizes is not proof either: both can be on the wrong
  branch. Check a path in three ways:
  - **The end state.** An arc-length path that ends on an unstable state raises `W-PATH-END-UNSTABLE` (see
    Results), and the summary's `end_state` says whether the end is stable. A structure loaded slowly to the end
    load factor is not in an unstable state; but an unstable end can be right (a path stopped on a descending
    branch), and a path that left its branch and came back to a stable one is not seen this way. A path that
    comes back to one of its own earlier states raises `W-PATH-DOUBLED-BACK` (see Results): with the default steps
    the tests' arch (20 chords, 10 kN) falls past its limit point, turns back up and at state 84 is back among its
    states before the limit. A path that moves to another stable branch without coming back to its own states is
    not caught by any check.
  - **Load control below the first limit point.** Up to the first limit point, load control follows the one stable
    branch; the arc-length states there must agree with it.
  - **A fine `maximum`.** Run the path again with a small `maximum` (a few millimetres for the arches here) and
    compare the critical points and the end state.

  Worked example: the arch with 12 kN at the crown and 1 % of it sideways, `{"stop_load_factor": 1}`, `max_steps`
  600. With the default steps the path finds limits at λ = 0.7364, 0.8670 and −2.1952 and ends at λ = 1 with the
  crown at u_y = −0.092 m on a state with 3 negative eigenvalues: `W-PATH-END-UNSTABLE`. With `maximum` 5 mm it
  finds 0.7364 and −0.3924 and ends at λ = 1 with u_y = −0.314 m on a stable state, the snapped-through arch. The
  first limit agrees; the end does not, and the warning says which end to doubt.

## The document

The sections, the material and the physics entry of the example; its `geometry.frame` also lists the 41 nodes
(`base`, `c1` … `c19`, `knee`, `b1` … `b3`, `load`, `b5` … `b19`, `support`, in cm) and the 40 members of 6 cm
(`column1` … `column20`, `beam1` … `beam20`, each `{"start": .., "end": .., "section": "lee", "material": "lee",
"orientation": [0, 0, 1]}`):

```json
{
  "sections": {
    "lee": {"shape": "general", "cross_section_area": "6 cm^2", "second_moment_of_area": ["2 cm^4", "2 cm^4"],
            "torsion_constant": "4 cm^4", "shear_correction_factor": [1, 1],
            "section_points": [["0 cm", "1 cm"], ["0 cm", "-1 cm"]]}
  },
  "materials": {"lee": {"youngs_modulus": "7.2 GPa", "poisson_ratio": 0.3}},
  "physics": {
    "frame": {
      "type": "mechanics.frame_large_displacement3d",
      "held": {"base": ["ux", "uy", "uz", "rx", "ry"], "c1": ["uz", "rx", "ry"],
               "support": ["ux", "uy", "uz", "rx", "ry"]},
      "nodal_loads": [{"node": "load", "force": ["0 kN", "-1 kN", "0 kN"]}],
      "path": {"control": "arc_length",
               "arc_length": {"initial": "7 cm", "maximum": "28 cm", "max_steps": 400,
                              "stop_displacement": {"node": "load", "component": "uy", "value": "-900 mm"}}}
    }
  }
}
```

(`held` is shown for three nodes; the file holds uz, rx and ry at every other node too.)

This is `examples/simcase/frame_lee_large_displacement.json`: Lee's frame, a column and a beam of 120 cm with a rigid knee, pinned at the base and at the far end of the
beam, the load 24 cm from the knee. A = 6 cm², I = 2 cm⁴, J = 4 cm⁴, κ = 1, E = 720 kN/cm² (written 7.2 GPa: the
registry's menu for `youngs_modulus` has no kN/cm²), ν = 0.3, a reference load of 1 kN. Each member is 6 cm, 20 per
leg, so every node is a document node and the out-of-plane motion (uz, rx, ry) is held at every node. The path runs
by arc length until the node under the load has moved 90 cm down, past both limit points. It runs in about 3 to 5 s.

```python
from simcase import Document, run
lee = run(Document.load("frame_lee_large_displacement.json"))
lee.solved                                     # galerkin's FrameNonlinearResult
lee.summary()["critical_points"]               # two limit points, at λ = 1.85466 and −0.93962
lee.arrays()["displacement"]                   # (S, N, 3) m, one state per row
```

### The physics entry

| Key | Meaning |
|---|---|
| `held` | `{node: ["clamped"] or ["pinned"] or components}`, held at zero, as for `mechanics.frame3d`; exactly one rotation component is refused |
| `nodal_loads` | `[{"node": n, "force": [..], "moment": [..]}]` in global axes, one entry per node: the reference load q of the path λ q. Required, not zero |
| `path` | required: `{"control": "load", "load_factors": [λ₁, λ₂, ...]}` or `{"control": "arc_length", "arc_length": {...}}` |
| `critical_points` | find and place the critical points (absent `true`); with `false` the summary's `critical_point_search` and the run's headline say "not searched", not "none" |

**Load control.** `load_factors` is an increasing list of load factors above 0, of any length up to 10 000, as bare
JSON numbers: `[0.25, 0.5, 0.75, 1]` or `{"values": [0.25, 0.5, 0.75, 1]}`. A load factor is dimensionless, so a
string (`"0.5"`, `E-UNIT-UNKNOWN`) and a `unit` (`E-UNIT-NOT-ACCEPTED`) are refused. Each is solved by Newton from
the previous converged state. (Until this version a bare list took at most 3 values, the short-vector form of
vector quantities; that limit was a defect of this kind's slot and is gone.)

**Arc length** (Crisfield's cylindrical form, on the engine's scaled displacement norm: translations as they are,
rotations times the mean member length L_c). `arc_length` takes, all optional:

| Key | Meaning |
|---|---|
| `initial`, `minimum`, `maximum` | lengths: the first arc step and its bounds |
| `max_steps` | the most steps (absent 100) |
| `desired_iterations` | the step size follows Δs √(desired/iterations) (absent 5) |
| `stop_load_factor` | stop at the first state past this load factor |
| `stop_displacement` | `{"node": n, "component": "ux" \| "uy" \| "uz", "value": length}`: stop at the first state where that displacement reaches the value |

**The arc-length start value.** When `initial` is not given, the engine starts with Δs₀ = 0.01 D ‖v₀‖/‖v₀‖_∞,
v₀ = K₀⁻¹ q in that scaled norm and D the diagonal of the box around the nodes: the first predictor moves the
largest scaled unknown by 1 % of the frame's size, whatever the size of q. `minimum` defaults to Δs₀/1000 and
`maximum` to 10 Δs₀, and a step whose chord turns more than 0.25 rad from the path's tangent is repeated at half
the length. The engine's first default, min(0.1 ‖K₀⁻¹ q‖, 0.05 L_c), was **chosen after a trial** (a larger start
jumped over both limit points of the two-bar truss in one step); it grew with the size of q and was replaced. The
fraction 0.01, the box diagonal and the 0.25 rad were also chosen after measurement (post hoc in the engine's
record; see [the engine page](../galerkin/frame3d.md#path-following)). The example gives `initial` and `maximum`
explicitly. The step that passes a stop condition is shortened onto it, so the last state is on the target.

**Refused before any solve, each at its field:** the keys of the linear types (`member_loads`, `springs`,
`prescribed`, `gravitational_acceleration`, `station_count`, `mode_count`: `E-KEY-UNKNOWN`), a release
(`E-CONTRACT` at `geometry.frame.members.<m>.released`), one rotation held (`E-CONTRACT` at
`physics.<e>.held.<node>`), a moment in a model that is not planar (`E-CONTRACT` at the moment, or at the force or
member orientation that breaks the plane), load factors not increasing or not above 0 (`E-DOMAIN` at
`path.load_factors[k]`), `arc_length` under load control or `load_factors` under arc length (`E-CONTRACT`), an
unknown arc-length key (`E-KEY-UNKNOWN`), `minimum` above `initial` or `initial` above `maximum` (`E-DOMAIN`), a stop
node the block does not have (`E-SELECTION-UNKNOWN`), a stop displacement on a component that `held` holds (it stays
0: `E-CONTRACT` at `path.arc_length.stop_displacement.component`), no nodal loads (`E-KEY-MISSING`) or a zero load
(`E-DOMAIN`).

**Refused by the engine, before its path starts:** a frame that is a mechanism or not supported enough, with
`solve_frame_3d`'s words and the free motions named by node (`E-CONTRACT`; nothing is kept, as nothing was solved).
A tangent that becomes singular at a converged state along the path stops the path (`E-PATH-STOPPED`, below).

**A coarse compressed beam.** `W-COARSE-COMPRESSED-MEMBER` is raised at `geometry.frame.members.<m>` when a beam is in
compression at some state and its straight run (the beams joined end to end, along one line, at nodes that only
those two members meet) has fewer galerkin elements than `galerkin.frame3d.BUCKLING_ELEMENTS_PER_MEMBER` (4), the
count the engine measured for a buckling or limit load within 1 %. The example's legs are runs of 20. A document
gets one such warning: when several runs are coarse it names them all, with their element counts, at the first
one. A curved member drawn as straight chords (a polygonal arch) counts each chord as a run of its own, so the
warning cannot tell whether the chords together resolve its buckling; compare with the chords split in 4.

**A member bent far needs several elements too, and no warning says so.** On the cantilever elastica under a dead
tip load across it with PL²/EI = 10 (the tip turns 82°), the tip deflection is 3.8 % below the elastica with one
element per member, 0.5 % with two and within 0.1 % with four or more (the tests' column, 2 m, 50 mm square
steel, 20 load steps; the elastica is Mattiasson's inextensible 0.81061 L). Split a member that turns far into 4
or more. (Post hoc: whether to warn here was decided after measuring this, and no warning rule was measured.)

## Results

The result format is `mechanics.frame_large_displacement3d-result-v1` with the layout `frame3d-path-v1`. A run saves
`summary.json`, `fields.npz`, `model.json` and `log.txt`. S counts the converged states (the first is the
undeformed state at λ = 0), N the nodes (document nodes first), M the galerkin members and C the critical points.

| Array | Shape | Meaning |
|---|---|---|
| `node_coordinates`, `member_connectivity`, `member_of_element` | (N, 3), (M, 2), (M,) | as for `mechanics.frame3d` |
| `load_factor` | (S,) | λ of each state |
| `displacement`, `rotation` | (S, N, 3) | m and rad, global axes; the rotation is the rotation vector continued along the path |
| `reaction_force`, `reaction_moment` | (S, N, 3) | N and N m at the held components |
| `frame_transform` | (S, M, 3, 3) | each member's corotational axes (rows x̂, ŷ, ẑ) |
| `end_force`, `end_moment` | (S, M, 2, 3) | N and N m: the forces and moments the nodes apply to each member, start then end, in its corotational axes (the engine's `end_forces` (S, M, 12) in two arrays of one unit each) |
| `maximum_normal_stress` | (S,) | Pa: σ at the place of the largest fibre stress of each state (absent when no section has section points) |
| `critical_point_load_factor`, `critical_point_kind` | (C,) | in path order: λ and `"limit"` or `"bifurcation"` |
| `critical_point_displacement` | (C, N, 3) | m, global axes: the nodal displacement at each critical point, interpolated in its bracket as its load factor is (the engine's `FrameCriticalPoint.displacement`) |
| `negative_eigenvalue_count` | (S,) | 1: the engine's count of negative eigenvalues of the symmetric tangent at each state (0 a stable equilibrium, more unstable); −1 where it was not computed (`critical_points` false) or could not be verified |

**The summary** holds:
- `control`, `complete` (and `stopped` when the path stopped), `state_count`, `last_load_factor` and
  `full_load_reached` (some state has λ ≥ 1);
- `maximum_displacement`, the largest |u| at the last state with its node;
- `critical_points` in path order: `kind`, `load_factor`, `after_step` (the state the step started from),
  `refined` (placed to the engine's tolerance), `bracket` (the load factors at the two ends of the final bracket and
  its `length` in the engine's scaled displacement, m) and the displacement of the node that moves most there;
- `critical_point_search`: `"placed"` (arc length), `"not placed under load control"` (the engine checks the
  indicators at each load factor, `W-CRITICAL-POINT-PASSED`, but places and lists no point) or `"not searched"`
  (`critical_points` false). The headline prints the points, `none` only when they were placed and there are none,
  or these words;
- `end_state`: whether the last state is stable: `stability` `"stable"` (no negative eigenvalue of the symmetric
  tangent), `"unstable"` or `"not determined"` (the count was not computed or could not be verified; never counted
  as stable), with `state` and `negative_eigenvalue_count` (null when not determined). The headline ends with the
  same words, and a note (topic `end_stable`, `end_unstable` or `end_not_determined`) says it in English and Korean;
- `material_model`: `"linear elastic"`;
- `largest_fibre_stress`: the largest |σ| = |N/A + My z/Iy − Mz y/Iz| over every member, both ends and the section
  points, over the whole path, with its state, load factor, member, node and section point. It is computed from the
  engine's end forces, at the section points `mechanics.frame3d` uses for its largest normal stress. With no member
  loads the moment is linear along a member, so the ends hold its extremes. `"not available"` when no section has
  section points, and `largest_fibre_stress_not_available` lists the members without them;
- `load_above_limit` when the path's first limit point lies below the full load, `bifurcation_below_full_load`
  (its load factor and `after_step`) when a bifurcation does, and `path_jumps` (see below);
- `notes`: sentences in English and Korean (`en`, `ko`) for the elastic material, a limit point below the full
  load, a bifurcation, a jump and a possible jump;
- `engine_warnings`, the engine's own messages, and `reactions` at the last state.

**When the full load lies beyond a limit point.** If the first limit point has λ < 1, the frame does not carry the
load it was given. `W-LOAD-ABOVE-LIMIT` is raised at `physics.<e>.nodal_loads` ("This frame does not carry the load
you gave it: the path reaches a limit point at load factor λ_c (< 1) ..."), and it stays raised when the path later
comes back to λ = 1. The summary names the largest load factor before the limit and its state, and either the state
where λ = 1 is reached again after the limit (snap-through, on an arc-length path) or that it is not reached on the
computed path. Under load control no limit point is placed: a step past the limit either stops the path or jumps,
and the engine's jump warnings (an increment per unit load factor five times the previous one, or "the path
jumped" from its secant check) become one `W-PATH-JUMP` per load factor at `physics.<e>.path.load_factors[k]`. Only
the secant check's warning is a finding: then the warning and the summary's note (topic `jump`) say that the
converged state at λ_k lies on another branch, and advise arc length. The increment ratio alone is a suspicion, as
a path that softens fast near a critical point gives it too: the warning and the note (topic `possible_jump`) say
that the step may have jumped and that the secant check found it continuous, and advise comparing with arc length.
(A column at its Euler load with a sideways load of 1e-3, by load factors 0.5, 0.9 and 1, gives the ratio alone at
0.9 and 1; its states equal those of arc length, and its path has no limit point.)

**Every engine warning is a diagnostic,** with a code and a document path; `engine_warnings` keeps the engine's
texts as well:

| Engine warning | Diagnostic | Path |
|---|---|---|
| the increment per unit load factor jumped, or "the path jumped" (load control) | `W-PATH-JUMP`, one per load factor | `physics.<e>.path.load_factors[k]` |
| the critical-point indicators changed (load control: a limit point or a bifurcation was passed, neither placed nor classified, so `critical_points` lists none) | `W-CRITICAL-POINT-PASSED` | `physics.<e>.path.load_factors[k]` |
| a critical point could not be placed (arc length: the bisection stopped before the engine's tolerance) | `W-CRITICAL-POINT-UNPLACED`, with the bracket; the summary's `critical_points[k].bracket` | `physics.<e>.path` |
| the path ended after `max_steps` before its stop condition (arc length) | `E-PATH-STOPPED` (below) | `physics.<e>.path.arc_length` |
| an arc-length step at `minimum` failed the branch-continuity test (no state near the middle of its chord) | `W-PATH-BRANCH-UNSURE`, with the step and its load factors: the step may have changed branch | `physics.<e>.path` |
| an arc-length state came back close to an earlier state of the path after the path had left it | `W-PATH-DOUBLED-BACK`, with both states, the earlier one's load factor and the distances, and what a rerun with half the step found (below) | `physics.<e>.path` |
| any other text | `W-FRAME-ENGINE`, the engine's text word for word | `physics.<e>` |

A critical point that the bisection cannot enter can mean that the step crossed to another branch: run the path
again with a smaller `maximum` and compare.

**An arc-length path that ends on an unstable state: `W-PATH-END-UNSTABLE`** at `physics.<e>.path`. When an
arc-length path reaches its stop condition or the full load (λ ≥ 1) on a state whose symmetric tangent has negative
eigenvalues, while the undeformed state had none, the warning says: "the final state is unstable: a real structure
held by this load would not stay there; the path may also have changed branch", with the state, its load factor and
the count. It does not say that the result is wrong: an unstable end can be right, for example a path stopped on a
descending branch past a limit point (the 8-chord arch of the tests stopped at a crown displacement of −80 mm). When
the critical points were searched but the end count could not be verified, the warning says instead that the final
state's stability was not determined. The warning reads the end state only: a path that leaves its branch and comes
back to a stable one does not raise it. Under load control it is not raised: there a state past a critical point
raises `W-CRITICAL-POINT-PASSED`.

**An arc-length path that comes back to its own earlier state: `W-PATH-DOUBLED-BACK`** at `physics.<e>.path`.
After each converged arc-length state i the engine looks for an earlier state j, at least 3 states back, that lies
within 0.25 ds_i of state i, where ds_i is the arc length of the step that reached i, after the path went at least
5 ds_i away from j in between. Distances are in the engine's scaled norm of the displacement and the load factor
(the plane of (u, λ ‖K₀⁻¹q‖), rotations times the mean element length). The nearest such j is named, once per
path: "state i came back within … m of state j at load factor λ_j after leaving it …: the path may have doubled back
onto a branch it already followed, or the equilibrium path may be a closed loop; check with a smaller
path.arc_length.maximum". The test reads the converged states only: it changes no state and factors nothing.

- **What it catches.** The tests' arch with the default arc length (20 chords, 10 kN, 100 states) places its limit
  point after state 11, falls to λ ≈ −0.48, turns back up with sway of the other sign and at state 84 is 0.6 mm
  from state 10, then retraces its own descending branch. It warns at state 84 and names state 10, the nearest
  of the states within 0.25 ds (9 mm here). With `maximum` 5 mm the path does not come back (1500 states) and does not
  warn.
- **What it does not catch.** A path that moves to another stable branch without returning to its own states
  (`W-PATH-END-UNSTABLE` catches that only when the end is unstable), and a return that stays farther than 0.25 ds
  from every earlier state. Only the first return of a path is reported.
- **What it also warns of.** A genuinely closed equilibrium path, which comes back to its start by itself, warns
  too, and the message says that the path may be one. The fine paths (`maximum` 5 mm and 2.5 mm, no stop) of some
  shallow 12-member star domes come back within 1 mm of their first states after 280 to 750 states and warn. A path
  that doubles back and later rejoins its branch also warns, even when it ends where a fine path ends: on one of
  the 72 development arches (rise 0.20 m, 12 kN, 1e-3 sideways, 12 chords) the default path is back within 9.5 mm
  of its state 12 at state 92 (and within 0.9 mm of its state 32 at state 98) and still ends at λ = 1 with the
  crown where the 5 mm path ends it. Where the domes' paths come back, the negative-eigenvalue count (3) is not the
  count of the state they come back to (0), so it is not the same equilibrium state, and no rerun is made (below).
- **Load control** never warns: its load factors are the document's and must increase, so a load-controlled path
  does not come back by itself.

**A rerun with half the step, after a doubling back.** `W-PATH-DOUBLED-BACK` is always given when the test fires;
the rerun only adds what it found. When the negative-eigenvalue count at i is not the count at j (or either is not
determined), the two cannot be the same equilibrium state and no rerun is made: the warning ends "No rerun with half
the step was made: the negative-eigenvalue count at state i (…) is not the count at state j (…)". Otherwise the
engine runs the path again from the start with half the step: `initial`, `minimum` and `maximum` are half the arc
lengths the first run used up to state i (its first, its minimum and its largest up to the return), up to 2 i states,
the other options as given. It logs one line first, which the run's log shows: "arc-length state i came back to
state j; rerunning with half the step to see whether it comes back there too". The warning then ends with what the
rerun found, for example on the tests' arch: "A rerun with half the step reached 168 states without coming back (the
rerun cost … factorizations and 169 states)". When the rerun comes back too, to a state within 0.25 ds_i of state j
with the same count, it ends "…: the path may be a closed loop of the equilibrium path; this does not prove it".

- **Why the warning stays.** No closed loop has been confirmed on a frame whose true path is known. On an arch of
  rise 0.15 m, 1e-3 sideways and 20 chords at 11 to 14 kN, whose 5 mm path does not come back, an earlier version
  took the rerun's step from the whole path, steps after the return included. So the same return at state 84 (back
  at state 10) was told a closed loop with 600 steps and a doubling back with 100, and the warning was taken away.
  With the steps up to the return only, all four loads give the same outcome with 100 and with 600 steps: the rerun
  reaches its stop condition without coming back. An info that took the warning's place was withdrawn with this
  change.
- **Its cost.** The rerun is made only when the test fires and the counts agree, and then it can cost as much as the
  path again, or more (up to 2 i states with half the step). On 23 measured paths where the test fired, before the
  counts were tested first, it took 0.29 to 2.1 times the time of the first run (median 0.79) and 760 to 12 800
  factorizations; in 7 of the 23 the counts differ, which now makes no rerun. Paths on which the test does not fire
  cost nothing more. The returned states are those of the first run, bit for bit.
- **Switching it off.** No document key switches it off. The engine's option does
  (`galerkin.frame3d.solve_frame_3d_nonlinear(..., confirm_returns=False)`); then `W-PATH-DOUBLED-BACK` says that no
  rerun with half the step was made.
- **Its limits.** A rerun that comes back too can still be a doubling back that also happens with half the step:
  the message says "may be a closed loop", not "is". The rerun's own states are not kept. Halving the options as
  given would leave the tests' arch's path unchanged (it cuts its first step anyway and never reaches its maximum),
  so the steps the first run used are halved.

**Limit points that the path's own states contradict: `W-LIMIT-POINT-CONTRADICTED`** at `physics.<e>.path`. After an
arc-length path with the critical points searched, the kind reads the stored states (no solve, no factorization) with
the placed limit points in path order:
- **Between limit points.** Every state between a placed maximum and the placed minimum next to it (or the other
  way round) has its load factor within their two load factors, to 1e-9 max |λ| plus the larger of their brackets'
  load-factor widths. Between two maxima placed in a row it is at most the larger, and between two minima at least
  the smaller: a minimum lies between two maxima whether it is placed or not, so a dip there is no contradiction,
  but a state above both is a third maximum the engine missed. After the last
  placed limit λ stays on its side (at most it after a maximum, at least it after a minimum); before the first, at
  most it when it is a maximum. A limit point is a maximum when its load factor is at least the mean of the two
  states it lies between.
- **A turn with nothing there.** A state where λ turns (Δλ changes sign) with no change of the negative-eigenvalue
  count or the sign of det K from the state before it to the state after it, and no limit point placed in those two
  steps, is a reversal.

Either gives the warning, once per path, naming the first state; when both find one, both are said. On the arch of
rise 0.2 m, 12 chords, 12 kN and 1e-3 sideways, stopped at λ = 1 in 200 steps, the limit points are placed at
0.97216706 (after state 12) and −0.51776057 (after state 122), but λ turns at states 61 and 91 with the count and
the sign unchanged: "state 61 (λ -0.520998) lies below the limit point at -0.51776057 placed after state 122; also,
λ turns at state 61 (…) with no change of the critical-point indicators …: the path reversed its direction or a limit
point was missed". The check reads the stored states only: every state is the same with it on and off.
- **Its limits.** A turn at a true limit point whose indicators the engine missed (two eigenvalues crossing zero
  within one step) gives it too; the message says "reversed its direction or a limit point was missed". A path with
  no placed limit point is checked for turns only. It needs arc length and the critical points (`critical_points`
  true): under load control λ is the document's. If a minimum and a maximum both go unplaced between a placed
  maximum and minimum, the true states lie outside both bounds and the warning is false. A bifurcation between two
  limit points makes that possible. After the last placed limit point the check assumes that no further extremum
  follows; a missed one there still warns ("or a limit point was missed").
- **How far the rule for limit points of one class is tested.** It was judged on 68 held-out reference paths of new
  domes and arches, and none of them had two limit points of one class in a row: its gates for that case (two
  maxima or two minima in a row, the info below, and a test that deletes placed limit points one at a time) judged
  nothing. It is tested on constructed states and on development paths only: four dome reference paths on which the
  earlier rule warned falsely, and the tests' arches, where it gives the info below.

**A limit point that is not placed: `I-LIMIT-POINT-UNPLACED`** (info) at `physics.<e>.path`. Two limit points
placed in a row of the same class (two maxima, or two minima) have an extremum between them that the path did not
place, and the list of limit points is incomplete there. Domes whose paths pass bifurcations between two maxima do
this. The kind names the first such pair once per path, with the lowest (highest) state between them. On a
constructed path with maxima placed after states 2 and 8 it says "between the limit points placed after states 2
and 8 the load factor falls to 0.19 (state 5): a minimum there is not placed". It reads the stored states only, as above, and asks for a smaller `path.arc_length.maximum` to place
the extremum.

**A stopped path: `E-PATH-STOPPED`**, as for `mechanics.finite_strain_plasticity3d`. When the engine cannot complete
a step, or arc length uses `max_steps` before its stop condition, the run **raises**
`simcase.mechanics_nonlinear3d.PathStoppedError` (a `DocumentError`) with `E-PATH-STOPPED`:
- at `physics.<e>.path.load_factors` under load control, at `physics.<e>.path.arc_length` under arc length;
- its message names the last converged load factor, the target (the next load factor, or the stop condition:
  `stop_load_factor`, `stop_displacement` or `max_steps`) and the engine's reason;
- its `partial` is the result of the converged states (the undeformed state at least): the summary has
  `complete: false` and `stopped` (`at_load_factor`, `target`, `reason`), the arrays equal the engine error's path
  bit for bit, and `save()` writes every file;
- it survives pickling without `partial`; `simcase run` writes the partial result and exits with status 2.

When the run stops before any limit point is placed, `E-PATH-STOPPED` is given alone.

**Progress, and a path ended by the caller.** `run(doc, on_event=callback)` calls `callback` with
`{"event": "state_converged", "state": k, "load_factor": λ}` after each converged state (k = 1, 2, ...). The path
is the same with or without it. A non-empty string the callback returns ends the path after that state: the run
raises `E-PATH-STOPPED` as above, with that string as the reason, and the engine's `stop_reason` is `"caller"`.
On the last state of a path the return value is ignored. See [run's progress events](overview.md#from-python).

## Validation

Registered before the implementation, with amendment 1. Linux x86_64, Python 3.12.3, NumPy 2.5.4, one thread, the
OpenBLAS Haswell and SkylakeX kernels; the two kernels gave the same verdicts. Tests:
`tests/simcase/test_mechanics_frame_large_displacement.py` and `..._paths.py`.

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| L1 | each document against `solve_frame_3d_nonlinear` called with the same SI inputs (the example and the 3D case with inputs built in the test): every array and critical point | bit-identical | equal (9 documents) | met |
| L2 | Lee in cm, kN, GPa against m, N, Pa and mm, N, MPa | identical arrays when the SI inputs are equal bit for bit | the SI inputs are equal bit for bit; every array equal | met |
| L3 | Lee: both limit points "limit", the engine's load factors; the upper one against G12's 80-element 1.8546559 | equal; ≤ 1e-3 relative | 1.85466059, −0.93962294; 2.5e-6 | met |
| L4 | the full load beyond a limit point: the two-bar truss and Lee at 2 kN by arc length, load control past the limit | the summary's statement; W-LOAD-ABOVE-LIMIT; W-PATH-JUMP or E-PATH-STOPPED as the engine gives | truss: limit 3.8108719e-4, not reached again; Lee 2 kN: limit 0.92733, λ = 1 again at state 107; truss at 0.9 and 1.05 of the limit: W-PATH-JUMP; Lee to λ = 2: E-PATH-STOPPED | met |
| L5 | a stopped path (Lee by load control to λ = 2, the iteration limit forced to 10) | E-PATH-STOPPED at `path.load_factors`; the kept path equal to the engine error's path | 3 states kept, bit-identical | met |
| L6 | refusals before any solve, by code and path | ≥ 12 | 18 | met |
| L7 | the largest fibre stress against numpy from the end forces and section points; W-YIELD-EXCEEDED with a yield stress of 0.5 and 2 times the peak | 1e-12 relative; both cases | 0 (bitwise); present, absent | met |
| L8 | the other frame kinds unchanged: their tests and the units batch identity over every shipped example | identical | the frame tests: 258 passed on each kernel; the units batch (phase 3): 122 of 122 shipped examples equal, the new example reported as new | met |
| L9 | default test time added ≤ 60 s, tests over 30 s marked slow; the example's run time | as stated | 27.8 s (Haswell) and 29.6 s (SkylakeX) added, the slowest test 8.3 s, none slow; the example 3.1–4.5 s | met |
| L10 | this page and its Korean page state what the kind does and does not do | present in both | present | met |
| L11 | the engine gate's 3D force case (beams and truss bars in seeded orientations, no moments) through the document | bit-identical | equal (31 states) | met |
| L12 | the bridge to `mechanics.frame3d`: shear-flexible beams (Φ ≥ 2.5) and one truss bar at 1e-4 of the first critical load | ≤ 1e-3 relative (max norm over the nodes) | 7.0e-5 | met |
| L13 | a perfect column by arc length past its first bifurcation; the same column with a sideways load of 1e-3 of the axial load | listed as a bifurcation; the two sentences (EN, KO); the lateral displacement grows past the critical load | bifurcation at λ = 67.4502; lateral displacement 0 on the perfect path; with the sideways load it grows at every step and is 0.277 m at the first state past λ_cr | met |

**Post hoc, L12.** The bridge frame has no limit point on its path (an arc-length trial reached λ = 5e5 without one),
so its first critical load is taken as the first load factor of `mechanics.frame_buckling3d` on the same frame,
1.4364e5. The reading was chosen after that trial, before L12 was measured; no threshold changed.

**Engine path control.** L4, L5 and L13 rest on the engine's path control (the jump warnings, `stop_reason`, the
arc-length steps). The numbers above are those of the engine with the checked load-control steps, `stop_reason`,
the load-independent arc-length default and the turn limit.
