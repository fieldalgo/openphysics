# J2 plasticity of a 3D component along a load path (`mechanics.plasticity3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_plasticity3d.md)

[Documentation home](../../README.md)

`mechanics.plasticity3d` follows one `3d` component of a version 1 geometry block through a path of load
factors: loading past yield, unloading and reversed loading, with the permanent set, the residual stress and the
plastic strain at the end. The material is small-strain isotropic elasticity with the von Mises (J2) yield
function and linear isotropic and kinematic hardening; `model` gives [Chaboche or Drucker–Prager plasticity](#other-models-model)
instead, and `load_cases` gives [each load its own path](#a-path-for-each-load-load_cases). The solve is
[`galerkin.plasticity3d.solve_j2_plasticity_3d`](../galerkin/plasticity3d.md) on linear or ten-node tetrahedra.
It is the kind `mechanics_nonlinear3d`. Geometry, mesh routes, boundary names, supports and loads are those of
[`mechanics.elasticity3d`](mechanics_elasticity3d.md). Studio's
[3D model](studio_3d.md#contact-plasticity-and-large-deformation) builds and runs J2 models of this
kind along one load path, and **File › Open** opens a JSON document of it there.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Steel bar pulled past yield, unloaded and reversed",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": null},
    "features": [{"name": "bar", "type": "layers", "z0": 0,
                  "layers": [{"name": "steel", "thickness": 10, "material": "steel"}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
                          "isotropic_hardening_modulus": "10 GPa", "kinematic_hardening_modulus": "5 GPa"}},
  "physics": {"cycle": {"type": "mechanics.plasticity3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "prescribed_displacement": {"right": {"x": "0.2 mm"}},
    "load_factors": {"values": [0.25, 0.5, 0.75, 1, 0.5, 0, -0.5, -1, 0]}}},
  "mesh": {"element_size": "5 mm"}
}
```

This is `examples/simcase/plasticity_bar_cycle.json`. The end of the bar is pulled to four times its yield
strain, released, pushed to minus four times and released again.

```python
from simcase import Document, run
result = run(Document.load("plasticity_bar_cycle.json"))
result.displacement, result.stress, result.plastic_strain    # at the end of the path: m, Pa, 1
result.solid.equivalent_plastic_strain_history                # (K, T): every converged load factor
result.summary()["steps"]                                     # per factor: Newton updates, reactions by name
result.save("out/")                                           # summary.json, fields.npz, model.json, log.txt
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | as `mechanics.elasticity3d` |
| `materials.<m>.yield_stress` | required, > 0: the initial uniaxial yield stress σ_y |
| `materials.<m>.isotropic_hardening_modulus` | ≥ 0, absent 0: the slope of the yield stress against the equivalent plastic strain |
| `materials.<m>.kinematic_hardening_modulus` | ≥ 0, absent 0: the Prager modulus of the back stress |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`, the rules of `mechanics.elasticity3d` |
| `physics.<name>.prescribed_displacement` | `{boundary: {"x"?: L, "y"?: L, "z"?: L}}`: the displacement at load factor 1 of the named components at every node of the boundary's faces (every ten-node dof at `element_order` 2) |
| `physics.<name>.traction`, `gauge_pressure`, `body_force_density` | as `mechanics.elasticity3d` (a gauge pressure only on a plane face normal to x, y or z) |
| `physics.<name>.model` | absent: J2. See [other models](#other-models-model) |
| `physics.<name>.load_cases` | see [a path for each load](#a-path-for-each-load-load_cases) |
| `physics.<name>.load_factors` | required without `load_cases`: 1 to 200 finite numbers (2000 with another `model`), the path after the stress-free state; may fall and change sign. A short list (`[0.5, 1]`) or a tagged array (`{"values": [...]}`) |
| `physics.<name>.element_order` | `1` (the default) or `2` (ten-node tetrahedra on the same mesh). [`mechanics.finite_strain_plasticity3d`](mechanics_finite_plasticity3d.md) defaults to 2 instead: at large strain linear tetrahedra lock under isochoric plastic flow (its engine measured 20 % to 232 % pressure error on a thick sphere); this type keeps 1, its default since it was added |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the warning of [linear tetrahedra that lock](../galerkin/plastic_locking.md#in-documents) at `element_order` 1; `"W-LOAD-STEPS"` that of [too few load factors](../galerkin/plastic_steps.md#in-documents) |
| `mesh.element_size` | required |

Every load and every prescribed displacement is multiplied by the load factor; supports stay at zero. At
least one of `supports` and `prescribed_displacement` is required (`E-KEY-MISSING` at
`physics.<name>.supports`). A material without a hardening modulus takes 0; the summary lists those under
`hardening_taken_as_zero`, and both 0 is perfect plasticity.

Refused by name: E, ν, the yield stress and the hardening moduli on the physics entry ("… takes it from
materials.<m>"), `curved_faces` (the solve is on the straight-sided mesh), `force`, `gravitational_acceleration`,
`plane`, `absolute_pressure` (`E-ABSOLUTE-AS-LOAD`) and every heat key ("… has no heat; it is isothermal").
`yield_stress`, `isotropic_hardening_modulus` and `kinematic_hardening_modulus` are read by this type and
`mechanics.finite_strain_plasticity3d` only.

## Other models (`model`)

`model` holds for the whole body. It decides which material keys are read, besides `youngs_modulus` and `poisson_ratio`:

| `model.type` | Required | Absent 0 | galerkin's solve |
|---|---|---|---|
| `j2` (the default) | `yield_stress` | `isotropic_hardening_modulus`, `kinematic_hardening_modulus` | [`solve_j2_plasticity_3d`](../galerkin/plasticity3d.md) |
| `chaboche`: metals under cyclic load | `yield_stress`, `back_stresses` | `isotropic_saturation_stress`, `isotropic_saturation_rate` | [`solve_chaboche_plasticity_3d`](../galerkin/chaboche_plasticity3d.md) |
| `drucker_prager`: soil, rock, concrete | `friction_angle`, `dilation_angle`, `cohesion` | `cohesion_hardening_modulus` | [`solve_drucker_prager_3d`](../galerkin/drucker_prager3d.md) |

```json
"materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
  "back_stresses": [{"modulus": "60 GPa", "recovery": 400}, {"modulus": "20 GPa", "recovery": 60}],
  "isotropic_saturation_stress": "-40 MPa", "isotropic_saturation_rate": 20}},
"physics": {"cycle": {"type": "mechanics.plasticity3d", "model": {"type": "chaboche"}, "...": "..."}}
```

- **Chaboche.** `back_stresses` lists up to 8 Armstrong–Frederick back stresses: `modulus` C and `recovery` γ, both ≥ 0
  (γ = 0 is linear hardening); an empty list is a material without kinematic hardening. Every material of the body gives the same number; a modulus of 0 adds one without effect.
  `isotropic_saturation_stress` Q (negative: cyclic softening) and `isotropic_saturation_rate` b come together or not at
  all; σ_y + Q > 0 and |Q| b < 3G are required.
- **Drucker–Prager.** Angles take `deg` or `rad`: 0 < `friction_angle` < 90° and 0 ≤ `dilation_angle` ≤ `friction_angle`.
  `model.cone` names the Mohr–Coulomb states the cone matches: `compression` (the default, triaxial compression),
  `tension` (triaxial extension) or `plane_strain`. Hardening of the cohesion needs a dilation angle above 0. Stress is
  positive in tension, so a confining `gauge_pressure` gives negative stress.

A key that belongs to another model is refused before the mesh, by its owner: "materials.steel.yield_stress:
yield_stress belongs to the j2 and chaboche models of mechanics.plasticity3d; the drucker_prager model does not read it".
`{"type": "j2"}` gives the same result as no `model`, byte for byte.

## A path for each load (`load_cases`)

With `load_factors` every load grows and falls together. `load_cases` gives each load, or group of loads, its own factors, for
example a constant pressure and a cyclic displacement:

```json
"physics": {"triaxial": {"type": "mechanics.plasticity3d", "model": {"type": "drucker_prager"},
  "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
  "load_cases": {
    "confinement": {"gauge_pressure": {"right": "100 kPa", "top": "100 kPa"}, "load_factors": {"values": [1, 1, 1, 1]}},
    "compression": {"prescribed_displacement": {"z1": {"z": "-1.5 mm"}}, "load_factors": {"values": [0, 0.3, 0.6, 1]}}}}}
```

- A case holds any of `prescribed_displacement`, `traction`, `gauge_pressure` and `body_force_density`, and its `load_factors`
  (required). Every case has the same number of factors (1 to 2000), and there are at most 16 cases.
- Step k applies the sum over the cases of factor k times load. The first step goes on a straight line from no load.
- Only `supports` stay outside the cases. A displacement component that any case prescribes is held in every step, at the
  sum of its cases.
- The same boundary in two cases adds. Two different names that share faces and both carry a load, or that meet and set the
  same displacement component, are refused, in different cases as well as in one.
- One case gives the same fields as the same loads with plain `load_factors`, bit for bit.

`load_cases` works with every model. Refusals name the case: `physics.<name>.load_cases.<case>.<key>…`.

## Prescribed displacements

`prescribed_displacement` is new for 3D documents. Each name holds the components it lists at the given value
times the load factor. A (node, component) that two names hold is taken once when their values agree, for
example a roller face and a prescribed face that meet along an edge in different components. When the values
differ the later name is refused with `E-CONTRACT`: "physics.cycle.prescribed_displacement.top: sets the x
displacement of a node that 'right' holds at 0.0002 m to 0.0001 m; the two names must agree where they meet".
A boundary named both in `supports` and in `prescribed_displacement` is refused ("give that boundary one
entry"). The rigid-motion rule of `mechanics.elasticity3d` counts every held component of both keys, and a
load on a component a name holds is refused as there.

`simcase.plasticity3d_supports(doc, mesh)` gives the components each name holds, supports first;
`simcase.check_plasticity3d(doc, mesh)` refuses as `run` does before the solve, without solving.
`simcase.solve_plasticity3d(doc, mesh)` solves on `build_thermal3d_mesh`'s mesh or its `mesh3d_from_arrays`
read-back and returns `run`'s result bit for bit, with no mesh time.

## Run

The runner meshes once and, before any solve, applies the size bound (`E-MESH-COUNT`; the factored bounds of
`mechanics3d`, 100,000 displacement unknowns at order 1 and 76,000 at order 2, since every Newton update factors
the tangent), the supports and prescribed displacements, the rigid-motion rule, the load rules and the history
bound (the load factors × (6 × nodes + tetrahedra) ≤ 5 × 10⁷ values; halved increments add rows). It then calls
`solve_j2_plasticity_3d` with E, ν, σ_y and both hardening moduli by region (0 where absent), the sorted
prescribed displacement at factor 1, the tractions by tag, the body force and the load factors. A document run
and this direct call give byte-identical arrays.

Refusals of the solve:
- galerkin's `PlasticityConvergenceError` → `E-DOMAIN` at `physics.<name>.load_factors`, naming the last
  converged load factor;
- **a path backstop.** galerkin accepts a step by its own rules. Past the limit load of a perfectly plastic body an
  iterate can grow without bound and still pass them: a bar at 1.2 times its limit load was returned with a free
  residual of 2.1 × 10³ N and displacements of 6 × 10⁸ m. The run therefore checks every converged step: its
  last free residual must be at most 10⁻⁶ of the force scale reached so far (the largest applied load and
  reaction). That case is refused with `E-DOMAIN` at `physics.<name>.load_factors`: "the plastic solve does not
  converge past load factor 0.5 (at load factor 1 the free residual is 2.14e+03 N, 0.186 of the forces); …" on
  OpenBLAS's SkylakeX kernel; on its Haswell kernel galerkin halves once more first, and the sentence names 0.75
  (2.04e+03 N, 0.178). The accepted runs of the tests keep at most 1.5 × 10⁻¹² (this check was added after the
  registration, when the engine's answer was seen);
- a result that is not finite → `E-DOMAIN`; any other `ValueError` → `E-CONTRACT` at `physics.<name>`.

## Results

`mechanics.plasticity3d-result-v1`, layout `plasticity3d-p1-node-tet-regions-v1` (or
`plasticity3d-p2-node-tet-regions-v1` at order 2, node arrays over every ten-node dof and `tetrahedra` (T, 10)).

| Array | Shape | Unit | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | every converged factor, halved increments included |
| `displacement`, `reaction_force` | (K, N, 3) | m, N | at every converged factor (time axis `load_factor`); the last row is the end |
| `equivalent_plastic_strain` | (K, T) | 1 | accumulated, at every converged factor |
| `strain`, `stress`, `plastic_strain`, `back_stress` | (T, 3, 3) | 1, Pa, 1, Pa | at the end of the path |
| `von_mises_stress` | (T,) | Pa | at the end |
| `residual_force` | (N, 3) | N | at the end |
| `applied_force` | (N, 3) | N | the load at load factor 1 |
| `prescribed_node_ids`, `prescribed_components` | | | the held (node, component) pairs |

A document with another model, or with `load_cases`, has the format `mechanics.plasticity3d-models-result-v1` and a layout that
names both, such as `plasticity3d-drucker-prager-load-cases-p1-node-tet-regions-v1`. The arrays above change as follows:

| Array | Shape | Unit | |
|---|---|---|---|
| `back_stress` (`chaboche`) | (T, M, 3, 3) | Pa | each back stress; their sum is the centre of the yield surface |
| `cohesion`, `apex_points` (`drucker_prager`, in place of `back_stress`) | (T,) | Pa, | the cohesion at the end, and how many integration points last returned to the apex |
| `load_step` (`load_cases`) | (K,) | | 1 to K, the time axis of the histories in place of `load_factor` |
| `load_factor` (`load_cases`) | (K, C) | 1 | the factor of every case at every converged step |
| `applied_force` (`load_cases`) | (C, N, 3) | N | the load of every case at factor 1 |

Their summary adds `model` and, with cases, `load_case_names` and `load_cases`; `load_factors` and each step's `load_factor` are
then by case.

Per-tetrahedron values are galerkin's: constant on linear tetrahedra, means of the four points on ten-node
tetrahedra. The summary adds `load_factors`, `maximum_equivalent_plastic_strain`, `yielded_tetrahedra`, the
`reaction_force_by_support` at the end (supports and prescribed names, split by the consistent boundary traction
where names share nodes, as in `mechanics.thermoelastic3d`) and `steps`: per converged factor its value, the
Newton updates, the largest equivalent plastic strain and the reaction by name. The reaction of a fixed bolt hole is not the force of its bolt: see [the force in the bolts of a bracket](mechanics_connections3d.md#the-force-in-the-bolts-of-a-bracket).

The example: 129 nodes, 384 tetrahedra, one or two Newton updates per factor, 0.15 s (one thread). The
reaction on `right` is 25.0 kN at the first factor (σ_y A exactly) and every tetrahedron yields; the equivalent
plastic strain reaches 0.01152 at the end.

## Validation

Criteria were registered before the implementation (2026-12-19). Tests:
`tests/simcase/test_mechanics_plasticity3d.py` (41 tests, about 7 s at one thread).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | the example, P1 and ten-node, against `solve_j2_plasticity_3d` called by the test with its own arguments; also on the `mesh3d_from_arrays` read-back | SHA-256 of every array equal | equal |
| I2 | the same body in mm and in m | ≤ 1e-10 relative | met |
| P-A1 | uniaxial cycle 0 → 4 ε_y → 0 → −4 ε_y → 0 in 16 factors, combined hardening, P1 and P2, against the scalar bilinear return mapping written in the test (stress, plastic strain, back stress, equivalent plastic strain at every factor, reaction on `right`) | ≤ 1e-10 | met |
| P-A2 | biaxial strain path (x : y = 1 : −0.5) to 3 ε_y and back, perfect plasticity, against a 3D radial return written in the test with σ_zz = 0 found by root finding | ≤ 1e-10 | met |
| P-A3 | hydrostatic strain 4 ε_y | plastic strain ≤ 1e-14 of the strain, stress 3Kε within 1e-10 | met |
| P-A4 | force control to 1.5 σ_y and back to 0, isotropic hardening: the end displacement and the permanent set | ≤ 1e-10 | met |
| L1 | below yield, a two-material cantilever against the `mechanics.elasticity3d` document (P1) and the linear ten-node solve (P2) | ≤ 1e-8 | met |
| — | refusals by name and value, before the solve (the engine replaced by a function that fails if called) | code and path | met |

The homogeneous states are exact on any mesh, so these checks need no refinement study; the engine's own
convergence studies (its Hill thick sphere, curved ten-node faces) stay the reference for non-uniform fields.

### Models and load cases

Criteria were registered before the implementation (2026-12-23). Tests: `tests/simcase/test_mechanics_plastic_models.py`
(60 tests, about 30 s at one thread), run on OpenBLAS's SkylakeX, Haswell and Prescott kernels.

| | Check | Criterion | Measured |
|---|---|---|---|
| D1, D10 | the three models, P1 and ten-node, with `load_factors` and with `load_cases`, against the engine called by the test with its own arguments; also on the `mesh3d_from_arrays` read-back | every array equal in every bit | equal |
| D2 | J2 documents without `model` against the code before it (seven documents, six refusals), and `{"type": "j2"}` against no `model` | arrays, summary and report byte for byte | equal; a document without `load_factors` is refused with the same error, now after two notes on free boundaries |
| D3 | one load case against the same loads with `load_factors` | every array equal in every bit | equal |
| D4, D11 | 25 refusals, among them a key of another model | code and path, before the mesh | met |
| D5 | other units: metres, Pa, radians | ≤ 1e-12 relative | met |
| D6 | the stable amplitude of a strain-controlled Chaboche cycle against σ_y + Σ C/γ tanh(γ Δε_p/2) | ≤ 1e-2, falling with the increment | 4.5e-3 with 20 factors a quarter cycle, where it is judged; 2.1e-2 with 5 and 1.04e-2 with 10 do not meet it |
| D6 | uniaxial compression of a soil against 2 c cos φ/(1 − sin φ) | ≤ 1e-6 | met |
| D8 | the saved files, also those of `simcase run` | arrays and shapes equal | met |
| D9 | `plasticity_chaboche_cycle`, `plasticity_soil_triaxial` and `plasticity_load_cases` | each below 60 s | 1.2, 0.1 and 2.7 s (one thread) |

The largest equivalent plastic strain of `plasticity_load_cases` stands at the edge of its clamped face, where it grows with the mesh: 0.0039, 0.0045
and 0.0053 on elements of 5, 4 and 3.3 mm. Its displacements do not change.

The triaxial example ends at the Mohr–Coulomb strength of its confining pressure within 1e-6 (tested).

## Limitations

- Studio has no form for `model` and `load_cases`: it shows them in the tree, and a document with either is refused by name when it is run there. Use
  `simcase.run` or `simcase run`.
- **Ratcheting needs many load factors.** The backward Euler update of the Chaboche model has a first-order error in the
  increment, and it adds up over the cycles. The steel of `plasticity_chaboche_cycle` between 340 and −220 MPa, plastic strain
  after four cycles:

  | Factors a half cycle | Path | Plastic strain | Against 512 | Time, 28 nodes |
  |---|---|---|---|---|
  | 1 | 8 | 2.060e-3 | +22 % | 0.2 s |
  | 16 | 128 | 1.814e-3 | +7 % | 0.7 s |
  | 64 | 512 | 1.720e-3 | +1.6 % | 2.2 s |
  | 256 | 2048 | 1.696e-3 | +0.2 % | 9 s |
  | 512 | 4096 | 1.692e-3 | | 18 s |

  The last two are above the limit of 2000 factors a document and were run with the limit lifted. 64 a half cycle leaves room for
  15 cycles. The time grows with the number of factors (512 factors on 745 nodes: 59 s), and so do the saved histories, which
  have their own bound ([Run](#run)).

- **The number of load factors changes the answer** where plastic flow is not in one fixed direction. A steel bar with the Chaboche
  model on rollers, pulled to 380 MPa, is 27 % off in displacement with 1 factor, 19 % with 5, 11 % with 10 and 6 % with 20, against 16
  times as many. A 10 mm cube of 3 × 3 × 3 cells, fixed on one face, whose opposite face is moved outwards by 0.05 mm and then sideways by
  0.1 mm with `load_cases`, the reactions against 16 times as many factors:

  | Factors | J2 | Chaboche | Drucker–Prager |
  |---|---|---|---|
  | 2 | 16 % | 10 % | 15 % |
  | 4 | 9 % | 6 % | 8 % |
  | 10 | 4 % | 3 % | 4 % |

  All with E = 200 GPa and ν = 0.3; J2 and Chaboche yield at 250 MPa, J2 hardens by 2 GPa, Chaboche with C = 60 and 5 GPa and γ = 400 and 50;
  Drucker–Prager with 100 MPa cohesion, 30° friction and 10° dilation. Other supports give other errors.
  So with load cases that turn the direction of loading, all three models need smaller steps. The run estimates the error at the end and
  reports [`W-LOAD-STEPS`](../galerkin/plastic_steps.md) above 5 %.
- **A load factor equal to the one before it is left out of the result**, with `load_cases` when the factors of every case are equal:
  nothing changes in such a step. The arrays then have fewer rows than the document has factors (`plasticity_load_cases`: 7 factors, 6
  rows). Read the factors of the rows from `load_factor` of the result, not from the document.
- The engine's limits apply ([J2 plasticity](../galerkin/plasticity3d.md#limits)): small strain, linear
  hardening, no rate or temperature dependence. Linear tetrahedra lock under isochoric plastic flow; prefer
  `element_order: 2`. The run reports `W-P1-LOCKING` when it sees it, often with
  [too mild a figure](../galerkin/plastic_locking.md#limits). For Chaboche and Drucker–Prager plasticity and with `load_cases` it also
  warns when it [cannot tell](../galerkin/plastic_locking.md#in-documents).
- **No thick-cylinder or thick-sphere case through documents.** A pressurised thick cylinder of a compressible
  von Mises material (plane strain) has no closed form, and the thick sphere that has one cannot be written as a
  document: simcase geometry refuses a sphere or cylinder that touches the domain ("a sphere lies strictly
  inside one region", measured), so an octant of a sphere or a quarter cylinder with symmetry planes does not
  exist, and a whole hollow body has no plane face to hold its rigid motions. The checks above use homogeneous
  closed forms and the link to the linear kind instead, and rely on the engine's validation against Hill's
  thick sphere ([J2 plasticity](../galerkin/plasticity3d.md#validation), Q2 and C1–C2).
- **No new stored values of an independent tool.** This layer adds no numerics: the identity I1 ties a document
  run to the engine, which is checked against stored scikit-fem 12.0.2 values on the same discretisation (Q5,
  C4).
- Curved faces (`curved_faces` of the engine) are not exposed; a gauge pressure acts only on plane faces normal
  to x, y or z.
