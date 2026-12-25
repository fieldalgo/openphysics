# Finite-strain J2 plasticity of a 3D component (`mechanics.finite_strain_plasticity3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_finite_plasticity3d.md)

[Documentation home](../../README.md)

`mechanics.finite_strain_plasticity3d` follows one `3d` component of a version 1 geometry block through a path of
load factors at large strain (stretching, compression, unloading), with the permanent deformation, the
Cauchy stress and the plastic metric at the end. The kinematics are multiplicative (F = Fe Fp), the elastic law is
Hencky's (logarithmic elastic strain), and the yield function is von Mises' with linear isotropic hardening. The
solve is [`galerkin.finite_strain_plasticity3d.solve_finite_strain_j2_plasticity_3d`](../galerkin/finite_strain_plasticity3d.md).
It is a type of the kind `mechanics_nonlinear3d`, beside its small-strain counterpart
[`mechanics.plasticity3d`](mechanics_plasticity3d.md). Geometry, mesh routes, boundary names, supports and
prescribed displacements are those of `mechanics.plasticity3d`; the loads are those of
[`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md) (dead, nominal). Studio runs it, with its force–displacement curve: [Studio 3D](studio_3d.md#large-strain-plasticity-and-the-load-path-curve).

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Steel bar stretched to 1.5 times its length and partly unloaded",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": null},
    "features": [{"name": "bar", "type": "layers", "z0": 0,
                  "layers": [{"name": "steel", "thickness": 10, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
                          "isotropic_hardening_modulus": "10 GPa"}},
  "physics": {"stretch": {"type": "mechanics.finite_strain_plasticity3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "prescribed_displacement": {"right": {"x": "20 mm"}},
    "load_factors": {"values": [0.25, 0.5, 0.75, 1, 0.99]}}},
  "mesh": {"element_size": "5 mm"}
}
```

This is `examples/simcase/finite_plasticity_bar_stretch.json`: the bar is stretched to 1.5 times its length and
released by 1 % of the stretch. `examples/simcase/finite_plasticity_cavity_block.json` pulls a 40 mm steel cube
with a spherical cavity of radius 8 mm at its centre by 2 mm; the cavity's faces are curved.

```python
from simcase import Document, run
result = run(Document.load("finite_plasticity_bar_stretch.json"))
arrays = result.arrays()
arrays["stress"], arrays["volume_ratio"]           # Cauchy stress (T, 3, 3) Pa and det F (T,) at the end
arrays["equivalent_plastic_strain"]                # (K, T): every converged load factor
result.table()                                     # the rows of force_displacement.csv
result.summary()["steps"]                          # per factor: Newton updates, largest ep, smallest det F
result.save("out/")                                # summary.json, fields.npz, model.json, log.txt, force_displacement.csv
```

A name that starts with "=", "@", a tab or a carriage return is refused (`E-NAME-FORMULA`), because a spreadsheet reads such a cell as a formula; the CSV holds every name exactly as written. A name may start with "+" or "-" (`+x`, `-x face`), and a spreadsheet may read that as a formula too: import the name column as text.

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | the Hencky elasticity |
| `materials.<m>.yield_stress` | required, > 0: the initial yield stress σ_y (Kirchhoff) |
| `materials.<m>.isotropic_hardening_modulus` | ≥ 0, absent 0: the slope of the yield stress against the equivalent plastic strain |
| `physics.<name>.supports`, `prescribed_displacement` | as `mechanics.plasticity3d` |
| `physics.<name>.traction` | `{boundary: [Px, Py, Pz]}`: a dead nominal traction, Pa per **reference** area (first Piola–Kirchhoff) |
| `physics.<name>.body_force_density` | `[x, y, z]` N/m³ per reference volume |
| `physics.<name>.load_factors` | required: 1 to 200 finite numbers; may fall and change sign |
| `physics.<name>.element_order` | `2` (the default: ten-node tetrahedra) or `1` |
| `physics.<name>.mean_dilatation` | `true` (the default) or `false`: the mean-dilatation element, F̄ = (J̄/J)^(1/3) F; at order 1 J is constant per tetrahedron, so it has no effect |
| `physics.<name>.curved_faces` | `true` or `false`; absent: `true` at order 2 when the component has spherical cavities |
| `physics.<name>.load_step_check` | `false` (the default) or `true`: solves the path again with every load step halved, two to three times the time, and says how far the end moves ([below](#the-load-step-warning)); at most 100 `load_factors` |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}` acknowledges [the P1 warning](#the-p1-warning), `W-MEAN-DILATATION-SOFT` [the soft-element one](#the-soft-element-warning), `W-LOAD-STEPS` [the load-step one](#the-load-step-warning) |
| `mesh.element_size` | required |

**`element_order` defaults to 2 here and to 1 in `mechanics.plasticity3d`.** Linear tetrahedra lock under
isochoric plastic flow. The engine measured the inner pressure of an expanding thick sphere 232 %, 72 % and 20 %
off on linear tetrahedra at three refinements, against 0.54 %, 0.11 % and 0.066 % with the mean-dilatation
ten-node element. A default that silently locks at large strain would be the wrong default.

Every load and every prescribed displacement is multiplied by the load factor. A traction is fixed in direction and
magnitude per reference area: it does not follow the deforming face.

Refused by name:
- `materials.<m>.kinematic_hardening_modulus`: "mechanics.finite_strain_plasticity3d has no kinematic hardening
  (its finite-strain form is not unique); remove it, or use mechanics.plasticity3d";
- `gauge_pressure`: a pressure follows the deforming face, which this type does not model; give a nominal traction;
- E, ν, σ_y and the hardening moduli on the physics entry ("… takes it from materials.<m>");
- `curved_faces: true` at order 1, or with no spherical cavity ("… curves only spherical cavities; this component
  has none").

`simcase.finite_strain_plasticity3d_supports(doc, mesh)` gives the components each name holds;
`simcase.check_finite_strain_plasticity3d(doc, mesh)` refuses as `run` does before the solve;
`simcase.solve_finite_strain_plasticity3d(doc, mesh)` solves on `build_thermal3d_mesh`'s mesh or its
`mesh3d_from_arrays` read-back and returns `run`'s result bit for bit.

## Curved cavities

In a `3d` component the only spherical exterior faces are spherical cavities: a `sphere` feature with material
`null` strictly inside a block. At order 2 the run splits the cavity faces into one tag per sphere (`cavity.<feature
name>`, by the sphere each face's vertices lie on, to 1e-8 of the radius) and passes each tag with the feature's
centre and radius as the engine's `curved_faces`. The saved `node_coordinates` are the curved geometry nodes: the
nodes of a cavity face lie on its sphere (measured 1.7e-18 m on the example's 8 mm sphere). A sphere with a
material is an interface, not an exterior face, and stays straight-sided; so do cylinders.

## A path that stops

Past the limit load of a perfectly plastic body the engine cannot converge, however small the increment. The run
then **raises** `DocumentError` with the error `E-PATH-STOPPED` at `physics.<name>.load_factors`, naming the last
converged factor, the factor it was going to and the engine's reason. The error carries **`partial`**, the result
of the converged part:
- its summary has `complete: false` and `stopped` (`at_load_factor`, `target`, `reason`); a complete result has
  `complete: true` and no `stopped`;
- its arrays are those of the converged factors, equal bit for bit to a run along those factors;
- its `save()` writes every file.

The stop is an error and cannot be acknowledged. The error (`simcase.mechanics_nonlinear3d.PathStoppedError`, a `DocumentError`) survives pickling, as across a process boundary, with its message, code, path and diagnostics; `partial` is dropped there and reads None. `simcase run` writes the partial result to its output directory,
prints "stopped at load factor x (target y); the converged part is in <dir>" and exits 2. `simcase derive` on a
saved partial prints "stopped at load factor x of y" as its first line (on standard error with `--json`); the
values are computed from the saved converged state. `simcase optimize` records such an evaluation as failed
(`run_failed`). A bar under 1.2 σ_y of nominal traction in factors 0.5, 1 (limit 5/6) stops at 0.83170228079.

Two other rules end a path:
- **the path backstop** of the kind: a converged step whose free residual exceeds 10⁻⁶ of the force scale stops the
  path there, with the same error and a partial result solved again along the factors before it;
- an increment that inverts an element is halved by the engine; when the halvings run out, the path stops.

## The P1 warning

At `element_order: 1`, `W-P1-LOCKING` (a warning, at `physics.<name>.element_order`) follows the solve in two cases:

- **The force is wrong.** [An estimate along the path](../galerkin/plastic_locking.md#in-documents) finds the linear tetrahedra too
  stiff. Locking keeps the plastic strain small there, so the second rule does not see it.
- **The force may be right and the local fields wrong.** A tetrahedron's equivalent plastic strain exceeds 10 σ_y/E of its
  material (ten yield strains) and the state is not uniform: the mean stress of such a tetrahedron is more than 5 % of σ_y from
  its neighbours' average. One tetrahedron is enough, so a small defect in a long body counts. It gives the count and the share: "61 of 1185 tetrahedra (5 %) exceed 10 yield strains of equivalent
  plastic strain (largest 0.01436, tetrahedron 320, material steel) …; use element_order 2". Around the cavity of
  `finite_plasticity_cavity_block.json` the force is 2 % off at order 1, the largest mean stress 4.55 σ_y instead of 2.80 σ_y.

**The local mean stress can be wrong without a warning below ten yield strains:** in a clamped bar 40 × 10 × 2 mm pulled by 1 % it is
1.37 σ_y at order 1 against 0.65 σ_y at order 2. Read local stresses at order 2.

A uniform state, such as a bar pulled between rollers, does not lock and is not reported. Neither rule fires at order 2. `accept`
acknowledges the warning; `simcase run --strict` exits 3 when it is not acknowledged. The summary's `p1_locking` holds the figures, or
`checked: false` when the mesh is too large for the estimate.

## The soft-element warning

At order 2 the default `mean_dilatation: true` is **too soft in bending on a coarse mesh**: the element does not resist the volume
change that varies inside it, which in bending is most of it. `W-MEAN-DILATATION-SOFT` (a warning, at `physics.<name>.mean_dilatation`)
follows the solve when that part exceeds 6 % of the strain, by its square, at some load factor
([`discarded_volume_change`](../galerkin/finite_strain_plasticity3d.md#coarse-meshes-in-bending)).

Tip deflection of a cantilever (length 8 thicknesses, square section) over beam theory, by the number of elements through the
thickness, below first yield; at 1.2 times the yield load the ratios are the same within 0.02:

| ν | default, 1 | 2 | 3 | 4 | `false`, 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|---|---|
| 0 | 1.48 | 1.07 | 1.02 | 1.02 | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.3 | 1.35 | 1.04 | 1.00 | 1.00 | 0.98 | 0.99 | 0.99 | 0.99 |
| 0.45 | 1.27 | 1.02 | 0.99 | 0.99 | 0.94 | 0.97 | 0.97 | 0.98 |
| 0.49 | 1.24 | 1.01 | 0.98 | 0.98 | 0.92 | 0.95 | 0.97 | 0.97 |
| 0.499 | 1.24 | 1.01 | 0.98 | 0.98 | 0.91 | 0.94 | 0.96 | 0.97 |

Other proportions gave up to 2.7 with one element. **Use at least 3 elements through the thickness**: 72 reported models solved again
that way were within 2.9 %. `mean_dilatation: false` is right for a slender bent part up to ν = 0.3, but up to 10 % too stiff near
ν = 0.5, and 4 to 38 % too stiff in blocks sheared between rough plates; in large plastic flow it locks (the engine's table).

**A small bending in a strongly stretched body goes unnoticed**, because the part is taken of the whole strain: a bar 6 × 1.5 × 1 mm pulled
to 0.6 yield strains with a weak side load deflected 1.6 to 2.2 times too much without a warning. Count the elements yourself there.

The warning is about too soft a result only. A block pressed between rough plates with one element across its height came out 6 to
11 % too stiff at the default without a warning. A uniform state is not reported. `accept` acknowledges the warning, and `simcase run --strict` exits 3 otherwise; the summary's
`mean_dilatation_softness` holds the figures.

## The load-step warning

**With large load steps the end of the path can be wrong, with hardening too, and the numbers do not show it.** The error comes from points that turn while
they yield ([why](../galerkin/finite_strain_plasticity3d.md#too-few-load-factors)). `W-LOAD-STEPS` (a warning, at `physics.<name>.load_factors`) follows the solve when such a
point turns by more than 5 degrees within one step, or by more than 2 on a path whose increments the solver halved. It says that the path **may** be wrong. To find out:

- set `load_step_check: true`. The path is solved again with every step halved. Twice the change of the displacements and of the reactions at the end
  is the estimated error. Above 5 % the warning gives it, with the number of load factors to use; otherwise there is no warning. The saved arrays stay
  those of the given steps, bit for bit;
- or double the `load_factors` yourself and compare.

When most of the yielding comes at one load, halving the steps does not divide it and the two paths agree though both are wrong. The check sees that the turn within the step
has not fallen (by at least a quarter) and keeps the warning. `accept` acknowledges it. The summary's `load_step_error` has `checked`, the estimated
errors `displacement` and `reaction` (null without the check), `largest_step_rotation` in radians, its `limit` and its `load_factor`.

Registered on 2026-12-24 before the sample below was solved. 600 new random documents: 300 blocks and bars pressed, pulled, sheared, bent and twisted, 300 pressed
blocks, linear and ten-node tetrahedra, 1 to 20 factors, hardening modulus 0 to 0.1 E. The truth is the same path with 8 times as many steps, at least 80; the error
is that of the displacements or of the reactions at the end, whichever is larger. 50 were refused, 2 did not end within 20 minutes beside a limit load (a limit set during the runs,
before the verdict), and of 5 whose finer path stopped 4 were told. Of the 543 others, 358 had an uneven strain:

| | Criterion | Measured |
|---|---|---|
| G1 | more than 10 % off: told in ≥ 95 % | 60 of 62 (97 %) |
| G2 | more than 5 % off: told in ≥ 90 % | 116 of 125 (93 %) |
| G3 | right within 2 %: told in ≤ 20 % | 22 of 158 (14 %) |
| G4 | an even strain (smooth plates): never told | 0 of 185 |
| G5 | with `load_step_check`: told in ≥ 95 % above 10 %, ≥ 85 % above 5 % | 61 of 62 (98 %), 123 of 125 (98 %) |
| G6 | with it, right within 2 %: told in ≤ 2 % | 1 of 158 (0.6 %) |
| G7 | time of the warning, middle case: ≤ 5 % of the solve | 0.3 % |
| G8 | saved arrays unchanged, with the check too | the same bits |

**This is the second rule.** The first, 5 degrees for every path, was judged on 600 other documents against the same criteria and told only 54 of the 58 that were more than 10 % off
(93 %). The four it missed, 46 to 125 % off, all had halved increments. The 2 degrees for such paths were registered then and judged on the new documents above.

- **What the warning can miss.** The two above 10 % were blocks pressed by a force, 10 and 13 % off with turns of 1 and 0.5 degrees. A review found a bar twisted in 3 steps 22 % off
  at 3.3 degrees and one bent in 2 steps 11 % off at 3.9. **Set `load_step_check` for a body that is twisted, bent or pressed by a force in few steps.**
- **What the check can miss.** Yielding at one load, or a body that takes another shape with more steps: in the first sample a pressed block was 90 % off where 7 and 14 steps differ by 1.6 %.
- An even strain can turn uneven by itself: one bar of 0.002 E, pulled by 64 % between smooth plates, necked with finer steps. The warning did not see it, the check did.
- **Unloading and loading again was not judged.** In every document of the samples the load only grew. Set `load_step_check` for a path on which it falls and rises again.

The shipped examples get no warning, and rightly: the bar's largest turn is 0 and twice the steps change it by less than 1e-11; the cavity block's is 0.8 degrees, and twice
the steps change its displacements by 0.15 % and its reactions by 0.13 %.

## The bifurcation warning

`W-PLASTIC-BIFURCATION` (at `physics.<name>`): the path has passed a load at which the body can take another shape. The computed one is in equilibrium,
but a real body, which is never perfect, can buckle, wrinkle or neck near this load. First solve with twice as many load factors; if the answer stays, give the body a small load to the side it would bend to and solve again
([meaning, limits and check](../galerkin/finite_strain_plasticity3d.md#a-path-past-a-bifurcation)). Only the last load factor is judged. The summary's `plastic_bifurcation` is
`possible`, `not found` or `not checked`; in the last case `plastic_bifurcation_unknown` and the log say why. At `element_order: 1`, `not found` does not mean safe: linear tetrahedra turn aside too late. `accept` acknowledges the warning.

## Results

`mechanics.finite_strain_plasticity3d-result-v1`, layout `finite-strain-plasticity3d-p2-node-tet-regions-v1`
(node arrays over every ten-node dof, `tetrahedra` (T, 10)) or `finite-strain-plasticity3d-p1-node-tet-regions-v1`.
`simcase export` does not convert these layouts (they are not among its supported layouts) and names the layout
when it refuses.

| Array | Shape | Unit | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | every converged factor, halved increments included |
| `displacement`, `reaction_force` | (K, N, 3) | m, N | at every converged factor; the last row is the end |
| `equivalent_plastic_strain` | (K, T) | 1 | at every converged factor |
| `deformation_gradient` | (T, 3, 3) | 1 | F at the end (not F̄) |
| `volume_ratio` | (T,) | 1 | det F |
| `stress` | (T, 3, 3) | Pa | the Cauchy stress; with the mean dilatation τ(F̄)/J̄ |
| `first_piola_kirchhoff_stress` | (T, 3, 3) | Pa | τ(F̄) F̄⁻ᵀ |
| `von_mises_stress` | (T,) | Pa | of the Cauchy stress |
| `inverse_plastic_right_cauchy_green` | (T, 3, 3) | 1 | Cp⁻¹ |
| `residual_force`, `applied_force` | (N, 3) | N | at the end; the load at factor 1 |
| `prescribed_node_ids`, `prescribed_components` | | | the held (node, component) pairs |

Per-tetrahedron values are the engine's element means (|det J|-weighted on curved elements). The Kirchhoff stress
is J̄ times `stress`, and the elastic left Cauchy–Green tensor follows from F and Cp⁻¹ (be = F Cp⁻¹ Fᵀ); neither is
saved. The summary adds `complete` (and `stopped`), `load_factors`, `element_order`, `mean_dilatation`,
`curved_cavities`, `hardening_taken_as_zero`, `maximum_equivalent_plastic_strain` with its tetrahedron and region,
`minimum_volume_ratio` with its tetrahedron, `maximum_volume_ratio`, `yielded_tetrahedra`,
`reaction_force_by_support` at the end, `p1_locking` or `mean_dilatation_softness` when that warning fired, `load_step_error` with `W-LOAD-STEPS` or `load_step_check`, and `steps`: per converged factor its
value, the Newton updates, the largest equivalent plastic strain, the smallest det F and the reaction by name. The reaction of a fixed bolt hole is not the force of its bolt: see [the force in the bolts of a bracket](mechanics_connections3d.md#the-force-in-the-bolts-of-a-bracket).

**`force_displacement.csv`**: a header row, then one row per converged factor: the load factor and, for every
support and prescribed name, `<name>.mean_node_displacement_<x|y|z> (m)` and `<name>.reaction_force_<x|y|z> (N)`.
The displacement is the arithmetic mean over the name's nodes (every ten-node dof at order 2): on a face with
unequal node spacing it is not the area mean, with a prescribed traction it is not the work-conjugate displacement,
and on a prescribed face it equals the prescribed value exactly. The reactions are the summary's.

The bar example: 745 nodes (ten-node), 384 tetrahedra, 5 factors with 3 to 5 Newton updates each, 3.6 s at one
thread. The equivalent plastic strain reaches 0.385 and det F 1.00689; the reaction on `right` is 273.3 kN at the
stretch of 1.5. The cavity example: 2,237 nodes, 1,185 tetrahedra, 18 s; every tetrahedron yields, ep reaches
0.0746 and det F lies between 0.99847 and 1.00416.

## Validation

Criteria were registered before the implementation (2026-12-22, with one amendment before any code). Tests:
`tests/simcase/test_mechanics_finite_plasticity3d.py` (50 tests, about 90 s at one thread).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | the bar (P2 with and without the mean dilatation, P1), the cavity block (curved P2) and the stopping bar against the engine called by the test with its own arguments; also on the `mesh3d_from_arrays` read-back | SHA-256 of every saved array equal | equal |
| I2 | the bar in mm and in m | ≤ 1e-10 | met |
| V1 | uniaxial stress, stretches 1 → 1.5 → elastic unloading and 1 → 0.7, H = 10 GPa, P1 and P2 (both mean-dilatation settings), against the closed form in principal log strains | displacement, Cauchy stress, ep, Cp⁻¹, reactions ≤ 1e-10 | met |
| V2 | plane-strain compression to 0.7, P2, against the return mapping in principal log strains with the free lateral strain found by root finding | ≤ 1e-10 | met |
| V3 | a nominal end traction of 400 MPa, P1 and P2, against the closed form solved for the stretch | ≤ 1e-10 | met |
| T1, S1 | the table and the summary against the saved arrays | bit for bit; 1e-15 for the prescribed mean displacement | met |
| W1 | the P1 warning: fires with the count, not below ten yield strains, in a uniform state nor at order 2; `accept`; `--strict` | as stated | met |
| X1, X1b | a stopped path: the error, the partial result equal to the engine's, the saved files, the CLI's exit 2; the converged prefix equal bit for bit to the runs along its factors | as stated | met |
| C1 | curved cavity nodes on their sphere; two cavities, two tags; straight faces with `curved_faces: false` or at order 1 | ≤ 1e-12 of the radius | met |
| R | refusals before the solve (the engine replaced by a function that fails if called) | code and path | met |

Perfect plasticity is left out of V1: the engine recorded the Cauchy stress of a perfectly plastic mean-dilatation
state at 2.0e-10 on one BLAS kernel (the rounding of K ln J̄), and this layer adds no arithmetic there. The
homogeneous states are exact on any mesh; the engine's thick-sphere convergence study stays the reference for
non-uniform fields.

## Limitations

- The engine's limits apply ([finite-strain J2 plasticity](../galerkin/finite_strain_plasticity3d.md)): linear
  isotropic hardening only, no kinematic hardening, rate or temperature dependence; the
  results depend on how the load path is divided, most with perfect plasticity ([the load-step warning](#the-load-step-warning)).
- Size: the mesh bounds of `mechanics.plasticity3d` (100,000 displacement unknowns at order 1, 76,000 at order 2)
  and a history bound, load factors × (6 × nodes + 2 × tetrahedra) ≤ 5 × 10⁷ values (`E-MESH-COUNT` at
  `physics.<name>.load_factors`). At order 1 and 100,000 unknowns (33,333 nodes, about 200,000 tetrahedra) that
  is 83 load factors; at order 2 the limit of 200 factors binds first. Halved increments add rows the bound
  does not count.
- No follower loads: a traction keeps its reference value; a gauge pressure is refused.
- Curved faces are spherical cavities only. A thick-sphere case cannot be written as a document (simcase geometry
  refuses a sphere that touches the domain, so an octant does not exist), so the documents are checked against
  homogeneous closed forms and tied to the engine by I1.
