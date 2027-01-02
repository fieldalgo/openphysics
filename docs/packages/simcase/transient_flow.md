# Transient flow documents (`flow.transient_navier_stokes2d`, `flow.transient_navier_stokes3d`)

[한국어](../../locales/ko/pages/packages/simcase/transient_flow.md)

`flow.transient_navier_stokes2d` and `flow.transient_navier_stokes3d` solve time-dependent flow of an
incompressible viscous fluid with inertia, in one version 1 component of dimension `2d` (per metre of depth)
or `3d`. The solves are galerkin's [`solve_transient_navier_stokes`](../galerkin/transient_navier_stokes.md)
and [`solve_transient_navier_stokes_3d`](../galerkin/transient_navier_stokes3d.md): Taylor–Hood P2–P1
elements, BDF2 in time with one backward Euler step first, and Newton's method at every step, each linear
system by sparse LU.

The documents are those of the steady [`flow.navier_stokes2d`](flow2d.md) and
[`flow.navier_stokes3d`](flow3d.md), with a transient study, an optional initial velocity, and boundary
values that may follow time tables.

```json
{
  "openphysics": "0.3",
  "name": "Start-up of channel flow driven by a body force (2D transient Navier-Stokes)",
  "geometry": {"version": 1, "components": {"channel": {
    "dimension": "2d", "length_unit": "m", "depth": null,
    "domain": {"xmin": 0, "xmax": 6, "ymin": 0, "ymax": 1},
    "background": {"material": "fluid"}, "features": []}}},
  "materials": {"fluid": {"mass_density": "1 kg/m^3", "dynamic_viscosity": "0.1 Pa s"}},
  "physics": {"flow": {
    "type": "flow.transient_navier_stokes2d",
    "prescribed_velocity": {"bottom": ["0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s"]},
    "traction": {"left": ["0 Pa", "0 Pa"], "right": ["0 Pa", "0 Pa"]},
    "body_force_density": ["1 N/m^3", "0 N/m^3"]}},
  "mesh": {"element_size": "0.25 m"},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.025, 0.05, "...", 2.5]}}
}
```

This is `examples/simcase/transient_channel_startup.json`, with 101 instants from 0 to 2.5 s. The fluid starts at
rest and the body force drives it towards plane Poiseuille flow. It takes about 12 s on one thread.
`examples/simcase/transient_duct_startup3d.json` is a 3D example: a square duct, 1 × 1 × 3 mm, with water and a
coarse mesh (element size 0.5 mm). Its inlet velocity rises linearly from 0 to 10 mm/s over 0.2 s, through a
time table, and it runs 10 steps to 0.5 s in about 8 s.

The largest and smallest pressures that these runs print stand in the corners where the wall meets the inlet or the open end. They
have no limit and grow with the mesh (0.90, 1.28 and 1.69 Pa in the channel on elements of 1, 1/2 and 1/4 of the size), and these types give no
[`I-CORNER-MAXIMA`](flow2d.md#results). Read velocities, flow rates and the drag of the walls.

## Input

- **Geometry, mesh and materials:** as in the steady Navier–Stokes kinds, for a `2d` or a `3d` component. Every
  fluid material gives `mass_density` (kg/m³, > 0) and `dynamic_viscosity` (Pa s, > 0). An `axisymmetric`
  component is refused, because the transient engines are Cartesian.
- **`prescribed_velocity`, `traction`, `body_force_density`:** the keys and boundary names of the steady kinds. In 2D a
  velocity may be a [profile along the boundary](flow2d.md#velocity-profiles), its mean in time.
  Each value is either a vector of constants, as in the steady kinds, or an object of its components,
  `{"x": .., "y": .. (, "z": ..)}`. Each component of the object is a constant or a time table:

  ```json
  "z0": {"x": "0 m/s", "y": "0 m/s",
         "z": {"waveform": "table", "time": {"unit": "s", "values": [0, 0.2]},
               "values": {"unit": "mm/s", "values": [0, 10]}}}
  ```

  A table is linear between its points and holds its first and last values outside them. Every component is
  prescribed: a free (slip) component is refused, as in `flow.navier_stokes3d`.
- **`initial_velocity`:** a constant vector (default 0 m/s), used as given at the first time.
- **`study`:** `{"type": "transient", "time": [...]}`, with at most 20,001 uniformly spaced instants. The engines'
  BDF2 has a fixed step, so a grid that is not uniform (to 1e-12 relative) is refused after meshing, `E-CONTRACT`,
  in the engine's words. Every instant is saved; there is no output interval.
- **Shared points:** a point that two `prescribed_velocity` names hold takes the value of the name written first,
  at every time, as in the steady kinds. In 2D two names that share whole mesh edges must give them the same velocity;
  in 3D they may not share a face. A traction on edges with a prescribed velocity is refused.
An inlet beside such a wall still carries the flow you prescribe, in either order:
  at every time its velocity is changed near the wall (2D) or by one factor (3D) as in the steady kinds, for the values of
  that time ([2D](flow2d.md#shared-corners-the-order-of-prescribed_velocity-decides),
  [3D](flow3d.md#shared-edges-the-order-of-prescribed_velocity-decides)). Write the walls first, for the reasons given there.
  The first time holds `initial_velocity` as given, so its flow rate is that field's.
- **Size:** the saved fields are estimated before the solve as 8 bytes × instants × (d (N + E) + N), with N vertices
  and E edges. Above 2 GiB the run is refused, `E-DOMAIN` at `physics.<name>`, with the estimate: take fewer study
  times or a coarser mesh. The 3D kind also keeps the steady kind's limit of 300,000 unknowns for the direct
  solve.
- **Solver:** `flow.transient_navier_stokes3d` takes `"solver": "gmres"` (GMRES in each Newton step) and
  `schur_complement`, as the steady 3D kind does, with its own bound of 470,799 unknowns; see
  [Solver choice](flow3d.md#solver-choice). The 2D kinds refuse `solver` and `schur_complement` by name.
- **Not taken:** `element_order`, `time_integration`, `supports`, `gauge_pressure` and `coordinate_system` are refused
  by name. There is no Newton setting: the engines' fixed settings apply. A
  step whose Newton iteration does not converge is refused, `E-DOMAIN` at the physics entry, with the instant and
  the engine's residuals.

## Mesh once, solve on it (Python)

For `flow.transient_navier_stokes2d`, `simcase.transient_flow2d_mesh(doc)` returns `(mesh, {region: material})`, the
region mesh `run` meshes (before its corner split), and `simcase.solve_transient_flow2d(doc, meshed)` solves on it:
the corner split, galerkin's time steps and the result, equal to `run`'s arrays bit for bit
(`tests/simcase/test_transient_flow2d_exports.py`); the summary differs only in its wall times. A boundary name
without mesh edges is refused by both, as by `run`, and another kind is refused at its type. The 3D kind has no such
pair.

## Results

`fields.npz` holds:
- `node_coordinates` `(N + E, d)`: the P2 nodes, that is, the vertices and then the midpoints of `edges`;
- `triangles` `(T, 6)` or `tetrahedra` `(T, 10)`: P2 cells, the vertices and then the midpoints of the local
  edges, with their regions;
- `time` `(S + 1,)`;
- `velocity` `(S + 1, N + E, d)` in m/s;
- `pressure` `(S, N)` in Pa at the vertices. **`pressure[k]` belongs to `time[k + 1]`**: the engines solve no
  pressure at the first time. The field map gives the time axis `time[1:]`.

The summary holds, at every instant, the outward volumetric flow rate of every boundary name and of every
stress-free boundary (`volumetric_flow_rate_per_depth` in 2D, with the total for a component `depth`;
`volumetric_flow_rate` in 3D). For every `prescribed_velocity` name it holds the force the fluid exerts at
every step (`wall_force_per_depth` in 2D, N/m; `wall_force` in 3D, N; row k belongs to `time[k + 1]`). It also
holds `prescribed_flow`, `mass_balance_residual`, the galerkin `newton_residuals` (the final residual of every step) and
`iteration_count`.

- **Prescribed flow:** `prescribed_flow` gives, for each name whose prescribed velocity has a net flow at some time, the
  `requested` and the `actual` outward flow rate at every step (row k belongs to `time[k + 1]`), in 3D the `velocity_factor`
  at every step, and the number of points that were changed. A difference above 1 % of the largest flow rate the name
  prescribes (an inlet of one element), or a leak above 1 % through a name without one, adds the warning
  `W-PRESCRIBED-FLOW` with the time at which it is largest.
- **Wall force:** the wall force is minus the consistent reactions of the velocity dofs on the name's edges or
  faces. A dof that two names share, such as a corner node, or in 3D the nodes and midpoints of a shared edge,
  counts in both. Names that meet therefore do not add up to their union; to get the force on the union,
  prescribe it as one name.
- **Mass balance:** `mass_balance_residual` is, per instant, |Σ ∫ u · n| over every exterior edge or face divided
  by Σ |∫ u · n|, both integrated exactly for the P2 velocity.
- **Long steps (`W-TIME-STEP`):** the run estimates the velocity's time error from neighbouring steps, [as the heat documents do](thermal_transient2d.md#time-error-of-long-steps), and warns
  at `study.time` above 2.5 % of the largest speed, with the time, the size and a shorter step. A duct pushed from rest was up to 24 % off at its first saved time
  without a word. In 644 random starts (pushed from rest, driven by a pressure, a wall set in motion, a 3D duct) compared with steps 4 or 8 times shorter, it named
  303 of the 309 that were more than 5 % off (the other six, all with a moving wall, were 7 to 9 % off) and spoke up for 3 of the 138 within 1 %. With the advised step, the error at
  the named time was below 1 % in all 74 that were run again, but a wall that starts at once keeps the warning, now for an earlier time. After a sudden start the first steps are the least accurate ones, however short: read the flow a few steps later.
  A document that prescribes a flow through a boundary is not judged (an incompressible flow jumps when that is switched on), and neither is the pressure.

  Where a table drives the flow the estimate is rougher: a bend of the table bends the rate, and the estimate took it for an error (on an earlier set of 240 random ramps, pulses and sines it, or the warning below, named 141 of the 145 more than 5 % off and spoke up for 5 of the 26 within 1 %).
  The differences of the rate across an isolated point of a table, one at least 3 steps from the table's other points inside the run, are therefore held back. On 360 new random documents (ramps, pulses, sine-like tables and switch-offs driving a traction, a body force or a wall; 4 to 32 equal steps; compared with 8 or 16 times the steps, checked by half of them) it, or the warning below, named 201 of the 203 more than 5 % off, where at most 2 % should pass.
  The estimate without the hold-back named all 203, and the rule set before the run was to miss none that it named: registered, not met. The two it misses, walls sped up by a ramp on 8 steps, were 5.7 and 7.3 % off and estimated at 1.3 %.
  It spoke up for 3 of the 35 within 1 % (9 without the hold-back), two of them walls moved by a sine-like table whose points lie closer than 3 steps, where none should: registered, not met. The estimate over the error has a median of 1.1 on the runs of 4 to 16 steps and 2.0 on those of 16 and 32 (1.5 and 2.5 without the hold-back).
- **A table between the study times (`W-WAVEFORM-SAMPLING`):** the solve reads a table at the study times alone. A pulse that lies between two of them leaves the fluid at rest without a trace. Validation compares the
  table's impulse with that of the straight lines between the values read and warns at `study.time` where more than 5 % is missed or added. Put the table's corners among the study times. In the 240 documents it
  was the only word for 35 that were more than 5 % off, and it did not speak for any within 1 %.
- **Past the laminar range (`W-LAMINAR-LIMIT`):** when one fluid fills one straight duct (a plane channel in 2D; in 3D a round or rectangular duct, with
  the [same limits on the shape](flow3d.md#reynolds-number-of-a-straight-duct)), the summary's `duct_flow` gives the largest mean speed over the solved
  times, its `time`, the Reynolds number there and `share_of_time_above_laminar_limit`. The first time, which holds the given
  `initial_velocity`, does not count.
- **When it warns:** above 2300 the run warns, and `simcase validate` does for a 2D channel and a lone `layers` slab whose velocity is
  prescribed. 2300 is the limit of a steady flow: a start from rest, a short peak or a pulsating flow can stay laminar above it. A step that does not
  converge in such a duct is refused with the largest prescribed Reynolds number in its text.
- **Point probes:** `results.derived` probes take the fields at a `time_index` (default the last), for example
  `{"name": "centre", "type": "probe", "field": "velocity", "points": [[3, 0.5]], "time_index": 40}`. Fluxes,
  integrals and maxima of `velocity` work the same way. `pressure` is located at the vertices only, so derived
  values of it are refused by name.

## The start-up example and its stress-free ends

The start-up of plane Poiseuille flow has a series solution,
`u = G H²/(2μ) [η(1 − η) − Σ_{n odd} 8/(nπ)³ sin(nπη) exp(−(nπ)² ν t/H²)]`, with η = y/H. The example
differs from it slightly, and the difference is a model effect, not a solver error.

The open ends are stress-free under the engine's symmetric-stress form. Their natural condition (zero shear
traction) does not admit the exact parabolic profile, so the ends carry a pressure field that reaches into the
channel. Near the centre of the channel, at the steady state, the offset from the parabola is:
- 0.37% of u_max for L = 6 H with h = H/8;
- 0.13% for L = 16 H with h = H/4;
- for steady Stokes flow on a structured mesh, 1.2% for L = 6 H.

The offset does not fall as the time step falls, so it comes from the ends, not from the integration. A document
cannot give a boundary value that varies with position, so the exact end tractions cannot be written. The
uniform-flow case below is the exact check of the time stepping.

## Validation

[Published problems as documents](published_problems.md) compares this page's documents with published values.

The gates were registered before the code on 2026-12-22. The tests are in `tests/simcase/test_transient_flow.py`.
The engine fields they use are validated in `tests/galerkin/test_transient_navier_stokes_boundary_fields.py`.

| Case | Criterion | Measured |
|---|---|---|
| C1: uniform flow U(t) from a piecewise-linear table, prescribed on every side of a 2 × 1 m channel (ρ = 2 kg/m³) | velocity = U(t) at every dof within 1e-12 of max U; the pressure gradient = −ρ × the BDF2 difference of U within 1e-12, every step | velocity 2.2e-15; gradient −12 (exact −12) on the ramp, +6 (exact +6) at the step after the kink, then 0 |
| C2: the start-up example against the series, on every velocity dof with \|x − L/2\| ≤ H/2 | max \|u − u_series\| / u_max ≤ 6e-3 at 0.625, 1.25 and 2.5 s (the bound holds the end offset) | 1.09e-3, 2.70e-3, 3.89e-3 |
| C3 (slow): the example's time order by self-convergence, 25 to 200 steps | last two orders ≥ 1.8 | 2.06, 2.05 |
| C4: the 2D example, the 3D example (slow) and three table cases (a body force, a traction, a prescribed velocity held after its table ends) against hand-written engine calls on the test's own mesh | identical bytes, else within 1e-12 | pass; the held velocity is exactly the table's last value after it ends |
| C5, mass: both examples | `mass_balance_residual` ≤ 1e-10 at every instant | 4.3e-16 (2D), 2.5e-16 (3D) |
| C5, momentum: −(total wall force) + ∫ f + Σ tractions − ρ ∫ (BDF2 difference of u) − ρ ∫ (u · ∇) u = 0 per step, integrals by an independent quadrature | ≤ 1e-10 of the largest term | 9.95e-11 (2D), 9.03e-11 (3D); at first 1.91e-10 and 3.16e-10 (see below) |
| P: a `results.derived` probe of `velocity` against the P2 interpolation of the saved field | 1e-12 | pass |
| R: refusals (axisymmetric, a free component, a table as the initial velocity, too many instants, the size estimate, a non-uniform grid, unknown keys, wrong units, refused keys, the wrong dimension, a missing component, a steady study) | each with its code | pass |
| Inlet flow (2026-12-23, `tests/simcase/test_transient_flow_prescribed_flow.py`): a 1 mm channel and a 1 × 1 mm duct, a constant and a table that turns the flow round, walls first and inlet first | flow rate = prescribed within 1e-12 of its largest at every step; with the inlet first the same bytes as before | met; before, with the walls first, 95.8 % (channel, 0.25 mm) and 79.2 % (duct, 0.5 mm) of it |
| G: determinism, twice in a process and in a fresh process | identical bytes | pass |

**The momentum balance of C5 missed its bound at first and holds it now** (2026-12-24, with OpenBLAS's Haswell and SkylakeX
kernels). The imbalance followed the engine's final Newton residual of each step (in 2D the logarithms correlated at 0.99):
the engine bounded each row, and the gate adds the rows up. The engine now takes one Newton solve more in a step that leaves
the [balance of the whole fluid](../galerkin/transient_navier_stokes.md#balance-of-the-whole-fluid-in-a-step) open. Steps within
1e-10 are left as they are, so the largest imbalance stays just below the bound, which is the registered one. The registered formula also wrote the wall force with a plus sign; the force on the fluid is
minus the wall force, and the check uses that sign with the bound unchanged.

The Schäfer–Turek 2D-2 benchmark (Re 100, flow around a cylinder) needs a parabolic inflow. A document can write it
since 2026-12-23 (`fully_developed`); these runs were made before, through the engine API on the document mesh route,
outside CI. On the registered mesh (element size 0.04 m, a 0.0125 m control on the wake, about 25 edges on the cylinder) the Strouhal number is inside
its published range, but the force maxima fall below theirs (registered, not met). A post hoc run that only adds a
fluid square with its own control around the cylinder (64 edges on it) brings the drag maximum inside its range and
the lift maximum to within 0.004 of it:

| Mesh | Strouhal number [0.2950, 0.3050] | c_D,max [3.2200, 3.2400] | c_L,max [0.9900, 1.0100] |
|---|---|---|---|
| Registered: about 25 edges on the cylinder | 0.3015 | 3.2025 (0.017 below) | 0.9698 (0.020 below) |
| Post hoc: 64 edges on the cylinder | 0.3007 | 3.2240 | 0.9862 (0.004 below) |

To refine near a wall, add a fluid feature around it with its own control, for example
`{"name": "near", "type": "rect", "x": 0.13, "y": 0.13, "w": 0.14, "h": 0.14, "material": "f"}` with
`"controls": [{"select": "near", "element_size": "0.006 m"}]`.

## Limits

- Constant material properties; no turbulence model; Cartesian only. Only a straight duct is warned about above Re 2300.
- Boundary values are constant in space on each name, except a 2D velocity [profile](flow2d.md#velocity-profiles). Other
  variation along a boundary, and any in 3D, needs the engine API.
- Every instant is saved, so long runs on fine meshes reach the size limit; split them into shorter documents.
- A free (slip) velocity component and continuation from a saved result are not offered.
