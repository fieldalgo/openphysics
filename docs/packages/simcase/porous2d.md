# 2D porous media: Darcy flow and Biot consolidation (`flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/porous2d.md)

[Documentation home](../../README.md)

Three document kinds solve flow through a saturated porous medium in 2D, per metre of depth, from a JSON file:

| Type | Engine |
|---|---|
| `flow.darcy2d` | steady Darcy flow, [`galerkin.porous_flow.solve_darcy`](../galerkin/porous_flow.md) |
| `flow.darcy_transient2d` | transient Darcy flow with storage, `solve_transient_darcy` |
| `mechanics.poroelasticity2d` | quasi-static Biot consolidation in plane strain, fully coupled, [`galerkin.poroelasticity.solve_poroelasticity`](../galerkin/poroelasticity.md) (Taylor–Hood P2/P1) |

The kinds run from the command line and the Python API. Studio's 2D physics page edits and runs all three
([Workspace](workspace.md#porous-media-on-the-2d-page)). Examples:
- [`porous_terzaghi_column.json`](../../../examples/simcase/porous_terzaghi_column.json): Terzaghi's column;
- [`porous_sheet_pile_seepage.json`](../../../examples/simcase/porous_sheet_pile_seepage.json): seepage under a
  sheet pile. Its flow is 3% below Harr's closed form because the example's pile is 0.2 m thick and Harr's has
  no thickness; this is not a solver error (see [Validation](#validation));
- [`porous_drained_layer.json`](../../../examples/simcase/porous_drained_layer.json): a drained layer whose top
  pressure falls along a table;
- [`porous_drained_layer_step.json`](../../../examples/simcase/porous_drained_layer_step.json): the same layer after
  a pressure step.

## Geometry and mesh

There are two forms.
- **Rectangle:** `geometry.domain` with `mesh.subdivision_count [nx, ny]`. It is meshed by galerkin's structured
  grid, with the sides `left`, `right`, `bottom` and `top`. The material properties are on the physics entry,
  as every rectangle document gives them. `materials` stays empty.
- **Version 1 `2d` component:** regions, holes (`material: null`, impermeable and traction-free) and
  `boundary_tags`, with `mesh.element_size`. It uses the region mesher of the heat documents, and each region takes
  its properties from `materials.<m>`. Segment features with `boundary_tags` name parts of a side, such as the
  ground surface on either side of a sheet pile.

## Keys

**Material properties** (on the physics entry for a rectangle, or in `materials.<m>` for regions):

| Key | Types | Form |
|---|---|---|
| `permeability` | all | `"1e-12 m^2"`, or a symmetric tensor `{"unit": "m^2", "values": [k_xx, k_yy, k_xy]}` (refused unless positive definite) |
| `dynamic_viscosity` | all | `"0.001 Pa s"` |
| `fluid_mass_density` | all, with gravity | `"1000 kg/m^3"` (every material or none) |
| `storage_coefficient` | transient, Biot | `"2e-8 1/Pa"`, `>= 0` |
| `youngs_modulus`, `poisson_ratio` | Biot | `"10 MPa"`, `0.25` |
| `biot_coefficient` | Biot | a number in [0, 1] |

**Physics keys:**

| Key | Types | Form |
|---|---|---|
| `prescribed_pore_pressure` | all | `{tag: value}`: the drained boundaries |
| `inward_volumetric_flux` | all | `{tag: value}`, positive into the body; a tag may not also have a prescribed pressure. Boundaries that share mesh edges, such as a side and a selection on it, may not both have one |
| `fluid_source_density` | all | `"1e-9 1/s"`, or `{region or "background": value}` on region documents (constant in time) |
| `gravitational_acceleration` | all | `["0 m/s^2", "-9.81 m/s^2"]`, the gravity part of the Darcy flux; needs `fluid_mass_density` |
| `element_order` | Darcy types | `1` (default) or `2` |
| `initial_pore_pressure` | transient, Biot | a constant, default `0 Pa` |
| `time_integration` | transient, Biot | `"bdf2"` (default: one backward-Euler step, then BDF2, on a uniform grid: study times whose steps spread by more than 1e-12 of the largest are refused here, before meshing) or `"backward_euler"` |
| `prescribed_displacement` | Biot | `{tag: {"x": value, "y": value}}`, at least one component per tag; the supports must hold both shifts and the rotation |
| `traction` | Biot | `{tag: {"x": value, "y": value}}` (global components); on a component that the same tag prescribes, only a constant 0. Boundaries that share mesh edges may not both have one |
| `body_force_density` | Biot | `["0 N/m^3", "-18 kN/m^3"]` |
| `plane` | Biot | `"strain"` (the default; plane stress and axisymmetric forms are refused) |

In the transient types a `value` is a constant or a **time table**, linear between its points and held at both
ends:

```json
{"waveform": "table", "time": {"unit": "s", "values": [0, 20]}, "values": {"unit": "kPa", "values": [10, 0]}}
```

The steady type refuses a table. Untagged boundaries are impermeable and, in Biot, traction-free. The study is
`{"type": "single"}` for `flow.darcy2d`, and `{"type": "transient", "time": {"unit", "values"}}` for the other two.
The initial state is the constant `initial_pore_pressure` at every pressure dof. A prescribed boundary takes its
value from the first step on.

## Results

`run(doc)` returns a result whose `arrays()` are saved in `fields.npz`. They are named by registry name, and
index 0 is the first time:
- `pore_pressure`: `(nt, n)` at the pressure dofs, the nodes, then for P2 the midpoints of `edges`;
- `darcy_velocity`: `(nt, M, 2)` at the triangle centroids;
- Biot, in addition:
  - `displacement`: `(nt, N+E, 2)` at the P2 dofs;
  - `effective_stress` and `total_stress`: `(nt, M, 3)` as [xx, yy, xy];
  - `volumetric_strain` and `fluid_content`: `(nt, M)`;
- `time`, `node_coordinates`, `triangles` and, for regions, `triangle_regions`.

The steady type has no time axis.

`summary.json` holds:
- `outward_volumetric_flow_rate_per_depth`: `{tag: history}`, positive leaving the body;
- `fluid_source_rate_per_depth` and `fluid_volume_per_depth`;
- `fluid_balance_residual`, or `balance_residual` for the steady type;
- for Biot:
  - `reaction_force_per_depth` and `applied_force_per_depth`, `{tag: (nt, 2)}`;
  - `mean_displacement`, `{tag: (nt, 2)}`: the length-weighted mean over each tag's edges, so the settlement of a
    loaded face is minus its y component;
  - `maximum_displacement` and `force_balance_residual` per instant.

## Warnings on the steps

The transient types read their own history for two errors. The arrays do not change, and no second run is made. Give a
reason in the physics entry, `"accept": {"W-TIME-STEP": "only the end counts"}`, once you have judged a warning.

- **`W-TIME-STEP`** (`study.time`): the steps are too long. The error of the fluid volume that has moved, and of the pressure (root mean
  square over the body), is estimated from the change of the rate between neighbouring steps. The warning comes above 4 % of
  their range. It says up to which time the run is off, or that the last time is off too, and names a step.
- **`I-SUDDEN-CHANGE`** (`study.time`) takes its place where only the pressure is off, and only at the first instant after a sudden change: a
  prescribed value or a load that acts at once, or a table that changes by more than half its range in one step. No step mends that
  instant, so this is an info and does not stop `--strict`. It says by how much.
- **`W-TRANSIENT-OVERSHOOT`** (`study.time`): a step is so short that the pressure does not cross the elements on a drained face. The
  pressure beside that face is then wrong, often higher than it started. The message names the shortest first step,
  h²/(2c), and the element height that suits the step taken. h is the height of the elements on the face, c = k/(μ S′), and
  S′ = S + α²/M with the skeleton's drained uniaxial modulus M (Darcy: S).
  - Darcy: the pressure leaves the range of its initial and prescribed values by more than 2 %. With an inward flux or a source only
    the lower side is checked, with a sink only the upper one. It is not checked where the regions' fluids differ in density under gravity.
  - Biot: the pressure can rise by itself (Mandel–Cryer), so the error is taken from the step and the pressure difference it
    brings, 0.35/(1 + 5 r) of that difference with r the step over h²/(2c). The warning comes above 8 %.

The step that `W-TIME-STEP` names can be shorter than the elements on a drained face take. The message then asks for smaller elements
too; with the step alone `W-TRANSIENT-OVERSHOOT` follows. Limits, found by a review on 450
other documents:

- With `"bdf2"` and a pressure that drops suddenly on the way, the time up to which the run is called off can be too early: in 3 of 182
  documents 5.3 to 7.6 % remained after it.
- The pressure is judged over the whole body. Right beside a drained face it was 4 to 14 % off at the first instant in 4 of 20 consolidation
  runs without a word, and within 4 % from the next one on.
- Without a warning the steps can still leave up to 4 %, and the mesh is not judged.

## Validation

`tests/simcase/test_porous2d.py`. All gates were registered before the kinds were written (amendment 1 fixed
K3 after a probe with the region mesher):

| Gate | Check | Bound | Measured |
|---|---|---|---|
| K1 | document = a hand-written engine call on the same mesh: the four examples, plus region documents with two materials, a tensor permeability, gravity, a region source, tables on a pressure and a traction component, an inward flux, a body force and an initial pressure | every array within 1e-12 of its largest magnitude | met; bytes identical except the drained-layer table case (times parsed from decimals) |
| K2 | Terzaghi document vs `refsol.poroelasticity` at T_v 0.1 and 0.5 | p ≤ 3e-3 p0; settlement from `mean_displacement` ≤ 1e-3 | 1.51e-3, 4.06e-4; 4.7e-4, 2.3e-4 |
| K3a | sheet pile (0.2 m thick, element size 0.5 m, P2) vs Harr's ½ (κ/μ) ρ g Δh | −4% ≤ q/q_Harr − 1 ≤ −2% | −2.99% |
| K3b | element sizes 1, 0.5, 0.25 m | changes ≤ 0.3%; 0.25 m in the K3a band | −2.86%, −2.99%, −3.08% |
| K3c | a 0.1 m pile | \|offset\| ≤ 0.65 × that of 0.2 m | ratio 0.533 |
| K3d | every K3 run | inflow = outflow and balance ≤ 1e-10 | met |
| K4 | drained layer after a step vs the series at c t/L² = 0.05, 0.2 (P1, ny = 32) | ≤ 3e-3, 1.5e-3 | 3.0e-4, 2.8e-4 |
| K5 | a table: linear, held at both ends; a constant table equals the constant | exact | met |
| K7 | refusals: unknown key, unit off the menu or missing, bad tables, a table in the steady type, a transient study without times, BDF2 on a non-uniform grid, `element_order` in Biot, plane stress, a missing or out-of-range property, a non-positive-definite tensor, a pressure and a flux on one tag, an unknown boundary | each refused with its code | met |
| K8 | determinism: twice in a process and in a fresh process | identical `fields.npz` and summary (apart from timing) | met |
| K9 | balances of every example | ≤ 1e-10 | met |

The pile's 0.2 m thickness accounts for almost all of K3's offset: a 0.1 m pile gives −1.6%. Doubling the width
to 120 m moves it by 0.02%. **Only integrals converge at the pile:** its corners are re-entrant, the pressure
gradient there is singular, and the local Darcy velocity at the tip grows with refinement. No gate reads a local
velocity near the pile.

Four injected faults each fail their gate:
- a table read as the nearest sample (K5, K1);
- gravity dropped in the converter (K1);
- the off-diagonal permeability ignored (K1);
- kPa read as Pa in a traction (K2, by 317×).

### Wrong answers without a warning (2026-12-24)

A search on 360 random documents, against closed solutions or finer runs, found 172 off by more than 5 % at some instant, all without a word: up to
34 % in the outflow, 17 % in the settlement and 51 % in a pressure above its first value. Steady flow was off in 2 of 80, by up to 6.6 % on coarse
meshes: refine and compare. The warnings above were then registered, and judged on new documents with steps 16 times shorter:

| Criterion | 354 new documents: one and two layers, Darcy flow with gravity, flux and source, Biot columns, two-layer Biot, strip footings |
|---|---|
| no error over 5 % from the steps without `W-TIME-STEP` | 123 off, all warned: met |
| no pressure more than 5 % outside what it can take without `W-TRANSIENT-OVERSHOOT`; none in Mandel's problem | 38 outside, all warned; Mandel silent: met |
| the end is right where only the times before are called off | 146 of 146: met |
| at most 5 % of the documents within 1 % warn of long steps | **registered, not met**: 11 of 64. The estimate is too large at the first instant after a sudden change and where a boundary value turns |
| the named steps leave at most 5 % | **registered, not met**: 225 of 236. In the other 11 only the very first new instant is off, by 5 to 14 %; at the document's own times they are within 0.2 % |
| the named first step leaves nothing more than 5 % outside | **registered, not met**: 51 of 52, one 8 % |
| added time at most 10 % of the solve | 0.1 to 1.4 % at 10,000 to 160,000 triangles, 10 % at most on tiny meshes: met |

With `I-SUDDEN-CHANGE`, added after the review (post hoc), 264 of the same documents were run again. It stood in 43, which were at most 3.8 % off at
every other instant. Of 137 run once more with the named step 16 warned of long steps again
(26 of the review's 58 before), and 36 had `W-TRANSIENT-OVERSHOOT`, because the elements were left as they were.

The limits were chosen on other documents. One later change, meant to mend the needless warnings, let 2 of 54 wrong documents pass and was taken back.

## Limitations

- Plane strain and planar flow only, per metre of depth. There are no axisymmetric forms and no 3D.
- Constant properties per region, with a single saturated phase.
- The source density is constant in time.
- The initial state is one constant pressure. A displacement initial state is not a document key (the engine's
  `initial_displacement` is API only).
- Every separate block needs its own pressure level and, in poroelasticity, its own supports. A document with a block that lacks them is refused at
  `physics.<name>`, which names the block.
- The engine's limits apply. In particular, a first step much shorter than h²/(4c) next to a drained face
  overshoots the undrained pressure and is [told](#warnings-on-the-steps): see the [poroelasticity limits](../galerkin/poroelasticity.md#limits-and-guidance).
[Published problems as documents](published_problems.md) compares this page's documents with published values.
