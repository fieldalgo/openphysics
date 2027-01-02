# Shells with large deflection, through buckling (`mechanics.shell_large_displacement3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/shell_large_displacement3d.md)

[Documentation home](../../README.md)

This document type follows a shell while its load grows: past the point where it bends far, buckles or snaps through. It
takes the document of [`mechanics.shell3d`](mechanics_shell.md) and is solved by
[`galerkin.shell_path`](../galerkin/shell_path.md), without Python. `simcase.run`, the command line and
[Studio](workspace.md#shells-with-large-deflection) run it. `run(doc, on_event=callback)` tells each state as it converges, and a string that the callback returns ends the
path there, as for the [large-displacement frames](overview.md#from-python).

## From small to large deflection

`mechanics.shell3d` is right while the shell barely changes shape. When it no longer is, the run says so
(`W-SMALL-STRAIN`, `W-DEFLECTION-LARGE`) and names this type. To move over:

1. Change `type` to `"mechanics.shell_large_displacement3d"`.
2. With a `gauge_pressure`, add `"pressure_load": "fixed_direction"`.
3. Remove `failure`, a `ply_discount` study, the strengths and `results.mesh_check`, if there are any.

A `mechanics.plate2d` becomes a surface `{"type": "plane"}` with held sides.

## The document

```json
{
  "openphysics": "0.3",
  "name": "Snap-through of a hinged cylindrical roof",
  "geometry": {"length_unit": "mm", "depth": null, "domain": {"xmin": 0, "xmax": 254, "ymin": 0, "ymax": 254}},
  "materials": {},
  "mesh": {"subdivision_count": [12, 12]},
  "physics": {
    "roof": {
      "type": "mechanics.shell_large_displacement3d",
      "surface": {"type": "cylinder", "radius": "2540 mm"},
      "youngs_modulus": "3.10275 GPa", "poisson_ratio": 0.3, "thickness": "6.35 mm",
      "held": {"left": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"], "top": ["ux", "uy", "uz", "ry", "rz"]},
      "point_forces": [{"position": ["0 mm", "0 mm", "2540 mm"], "force": ["0 N", "0 N", "-375 N"]}],
      "path": {"control": "arc_length", "arc_length": {"initial_load_factor": 0.1, "stop_load_factor": 1}}
    }
  }
}
```

This is `examples/simcase/shell_roof_snap_through.json` without its `accept`: a quarter of a shallow roof, hinged along its
straight sides, with 1500 N pushed down on its middle. It carries 0.377 of that, snaps, and carries the full load upside
down. The run takes 12 s.

> **A quarter model hides shapes that are not symmetric.** The whole roof tips to one side at about 516 N, before the
> 570 N at which its quarter snaps. To find the load that a structure carries, model all of it.

| Key | Meaning |
|---|---|
| all keys of `mechanics.shell3d` but `failure` | as [there](mechanics_shell.md): surface, section or plies, `held`, loads, temperatures |
| `path` | how to follow the load; absent: by arc length to the full load |
| `pressure_load` | `"fixed_direction"`, required with a `gauge_pressure`: it does not turn with the surface |
| `imperfection` | a small deviation from the surface, below |

**What grows.** A load factor λ multiplies the loads, or the `held` values that are not zero, not both. λ = 1 is what the
document gives. Temperatures act in full before λ starts.

**`path`** uses the words of the [large-displacement frames](frame_large_displacement3d.md):

| Key | Meaning |
|---|---|
| `control` | `"arc_length"` passes limit points; `"load"` solves at the factors you list and cannot |
| `load_factors` | with `"load"`: an increasing list above 0. Give several: with held values, a force that falls and recovers within one step is not reported |
| `arc_length.initial_load_factor` | the first step (absent 0.05) |
| `arc_length.maximum` | the longest step, a length: the root mean square displacement (absent: the thickness, or 1/200 of the shell's size if that is more) |
| `arc_length.max_steps` | absent 200 |
| `arc_length.stop_load_factor` | absent 1, or no such stop when `stop_displacement` is given |
| `arc_length.stop_displacement` | `{"position": [x, y, z], "component": "ux" \| "uy" \| "uz", "value": length}`; the position is a grid vertex of the shell without its imperfection, to 1e-9 of the shell's size |

The frames' `initial`, `minimum`, `desired_iterations` and `critical_points` are refused by name.

**`imperfection`**: `{"amplitude": length, "half_waves": {"x": m, "y": n}}`. A perfectly flat panel stays flat past its buckling
load; a real one is never perfect. The unloaded vertices are moved along the surface's normal by

amplitude · sin(m π (x − xmin)/Lx) · sin(n π (y − ymin)/Ly).

A direction left out is constant. Choose the half-waves of the shape you expect, and an amplitude of a hundredth of the
thickness for a nearly perfect shell. The sign matters on a curved surface. It needs at least 4 cells per half-wave, and an
even n on a surface that closes on itself. In a model with symmetry sides a whole half-wave makes a crease there, so use this
key with the whole panel.

## Results

`fields.npz` (`shell3d-path-v1`) has one row per state S; the first is the shell without load.

| Array | Shape | Meaning |
|---|---|---|
| `load_factor` | (S,) | λ |
| `displacement`, `rotation` | (S, N + E, 3) | m, rad: at the vertices, then at the midpoints of `edges` |
| `maximum_displacement`, `strain_energy` | (S,) | m, over the vertices; J |
| `prescribed_value_work` | (S,) | J, only with held values that grow: the work of moving them per unit of λ |
| `prescribed_value_stiffness` | (S,) | J, its slope: negative where the force falls |
| `support_force`, `support_moment` | (S, K, 3) | N; N m about the origin: the sides in the order of the summary's `support_names` |
| `membrane_force_per_width`, `moment_per_width`, `shear_force_per_width` | (S, T, 3 or 2) | in each triangle's turned frame |
| `negative_eigenvalue_count` | (S,) | 0 in a stable state |
| `critical_point_after_step`, `critical_point_kind` | (C,) | the state before each point; `"limit"`, `"bifurcation"`, `"both"` or, at given load factors, `"limit or bifurcation"` |
| `largest_strain`, `largest_facet_rotation` | (S,) | how far the theory is stretched. The strain is read at the middle of the triangles: [too low beside a held side](#what-the-largest-strain-leaves-out) |

#### What the largest strain leaves out

The largest strain is that of a triangle's middle, a third of a cell from a held side, where it is larger. On 70 random panels of up to 16 cells a side, against grids drawn close at the sides, the true one was at the
median 1.5 times `largest_strain`, and 1.1 to 2.5 times for eight in ten; at many corners it has no limit. So `W-SMALL-STRAIN`, told above 2 %, can come late. The type gives no stress: one worked out from
`moment_per_width` and `membrane_force_per_width` is too low beside a held side in the same way. For small deflections `mechanics.shell3d` [names the stress at the side](mechanics_shell.md#the-stress-at-a-side-or-a-corner).

The summary says:

- **`highest_stable_load_factor`**: the largest λ of the stable states before the first unstable one and before the first of
  `unsure_steps`, behind which the shell may have jumped. It is a lower end that depends on the step length. When the path met no unstable state it only says how far the path went, and a note says so.
- **`critical_points`** with `kind`, `after_step`, `bracket.load_factor` (λ of the two states around the point) and
  `negative_eigenvalue_counts` before and after. Unlike the frames' there is no `load_factor` of the point itself: this
  engine does not place it, and `refined` is false.
- **`stable_while`**: "the loads act" or "the values are held". A shell held in place by moved supports can be stable where
  one pushed by a force has long snapped.
- **`force_past_peak`**: with held values, where the driving force peaks before it falls: the two states around the
  peak, and the support forces at the state with the largest force.
- `load_above_limit`, `bifurcation_below_full_load`, `end_state`, `stopped`, `temperature_critical_points`, `unsure_steps`,
  `came_back`, the support forces at the last state, `notes` in English and Korean, and the engine's own warnings.

| Code | It means |
|---|---|
| `W-LOAD-ABOVE-LIMIT` | the shell does not carry the load you gave: it snaps below it |
| `W-BIFURCATION-BELOW-LOAD` | the shape as drawn buckles below the load; the message gives an `imperfection` to add |
| `W-FORCE-PAST-PEAK` | the force behind the held values peaks and falls: pushed by a force, the shell would snap there |
| `W-CRITICAL-POINT-PASSED` | a limit point or bifurcation between two given load factors, or beyond the full load |
| `W-PATH-JUMP` | on the way to a given load factor the path may have jumped to another shape |
| `W-PATH-BRANCH-UNSURE` | an arc-length step may have changed branch, or the path came back to a state it had left |
| `W-PATH-END-UNSTABLE` | a real shell would not stay in the last state |
| `W-UNSTABLE-BEFORE-LOAD` | the temperatures alone buckle the shell |
| `W-SMALL-STRAIN` | the largest strain is above 2 % |
| `W-FACET-ROTATION` | a point turned by more than 0.1 rad against its triangle: refine there |
| `W-ENGINE` | any other warning of the engine, word for word |
| `E-PATH-STOPPED` | out of steps, or a step failed. The states so far are kept (`error.partial`) and `simcase run` saves them and exits with 2 |

## Limits

- The loads are dead loads: they keep their direction and act on the undeformed area. A pressure that follows the surface, a load
  along an edge, supports at points and a path driven by temperature alone are not in this type.
- The material stays elastic: no ply failure, no yield.
- There is no switching to another branch. An `imperfection` or a small sideways load leads the path there.
- Strains stay small (2 %) and no point may turn by 3 rad or more.
- Flat cells much wider than long cost accuracy: a narrow strut in 32 × 1 cells three times wider than long carries about 1 % too little.
- At most 20,000 triangles. On one core a state took 0.9 s with 512 triangles, 5 s with 2,048, 29 s (2.3 GB) with 8,192 and
  95 s (6.2 GB) with 20,000; a path has some 10 to 100 states. `simcase summary` prints the estimate from 2,000 triangles on.

## Validation

Registered before the judged runs, with one amendment after a review. Tests: `tests/simcase/test_mechanics_shell_path.py`.
Linux x86_64, one thread, on the OpenBLAS Haswell and SkylakeX kernels.

| Gate | Check | Bound | Measured |
|---|---|---|---|
| D1 | four documents (plane, cylinder, sphere; isotropic, laminated; force, pressure, traction, held values, temperature; both controls) against the engine with inputs written in the test | every array and warning equal, bit for bit | equal |
| D2 | the roof above against the eight points of Sze, Liu and Lo (2004), as the COMSOL 6.4 tutorial quotes them | 2 % of the largest values | 1.32 % (8 × 8 cells: 1.91 %, 16 × 16: 1.08 %) |
| D3 | a strip of 16 cells rolled into a half circle by its ends | moment 1e-6; ends 1 % | 1e-12; 0.16 % |
| D4 | a strut pushed past buckling, imperfection 1e-5 of its length, against the elastica: load at end slopes of 0.25 and 0.5 rad | 1 % | 0.006 %, 0.013 % |
| D5 | each code of the table is raised by a document, or for a branch in doubt by a stand-in for the engine | all | all |
| D6 | refusals before the solve, by code and path | 15 | 28 |
| D7 | every shipped `mechanics.shell3d` example moved over as above, on half its cells, with 1e-4 of its loads and temperatures, against `mechanics.shell3d` | 1e-3 | at most 2.6e-5 |
| D8 | the same document in other units | the same bits | the same |

D2 is a check of the snap-through of the quarter, not of the load that the whole roof carries. The mechanics itself is judged on
[the engine's page](../galerkin/shell_path.md#validation).
