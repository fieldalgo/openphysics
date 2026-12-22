# 3D explicit dynamics (`mechanics.explicit_dynamics3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_explicit3d.md)

[Documentation home](../../README.md)

The type integrates the motion of a hyperelastic `3d` component in time with the explicit central difference of
[`galerkin.explicit_dynamics3d`](../galerkin/explicit_dynamics3d.md): impacts, stress waves, drops and fast
transients. Rigid planes and spheres can touch the body, with Coulomb friction, and can move. The kind calls only
the engine's public function and classes.

```python
from simcase import Document, run
from simcase.mechanics_explicit3d import explicit_dynamics3d_cost

impact = Document.load("examples/simcase/explicit_bar_impact.json")
print(explicit_dynamics3d_cost(impact)["words"])   # the stable step, the steps and the work, before any solve
result = run(impact)
result.solved.linear_momentum[-1]                  # kg m/s: the rebound
result.summary()["energy"]                         # the largest energy balance error and its ratio
result.save("out/impact")                          # summary.json, fields.npz, history.csv, model.json, log.txt
```

Shipped examples:
- [`explicit_bar_impact.json`](../../../examples/simcase/explicit_bar_impact.json): a free 1000 × 50 × 50 mm steel
  bar thrown at 1 m/s against a rigid wall, on a 25 mm mesh. Its energy balance error is 2.0e-2 of the impact
  energy, so it carries `W-EXPLICIT-ENERGY-BALANCE`; see [Limitations](#limitations).
- [`explicit_sphere_indentation.json`](../../../examples/simcase/explicit_sphere_indentation.json): a rigid sphere
  pressed 2.5 mm into a rubber block held on its base, with μ = 0.3 and damping.

## Geometry and materials

The geometry is a version 1 block with one `3d` component, meshed by the routes of the other 3D mechanics kinds:
the extrude route for one `layers` feature, the meshloom route otherwise. Their boundary names, tags and selections
apply. The elements are linear tetrahedra; `element_order` is refused.

Each material gives `youngs_modulus`, `poisson_ratio` and `mass_density`.
- A Poisson ratio above 0.45 is refused at `materials.<m>.poisson_ratio`, before meshing, because linear
  tetrahedra lock volumetrically as ν approaches 0.5. So is one at or below −1.
- E and ρ are positive.

## Physics keys

- `model`: as [`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md); absent is Neo-Hookean.
- **Motion:**
  - `supports: {boundary: "fixed" | "roller"}`: held at 0 through the run;
  - `prescribed_displacement` and `prescribed_velocity`: `{boundary: {"x"?, "y"?, "z"?: value or drive}}`.
    A component takes one of the two. Where two names meet they must agree.
- **Drives:** a constant, `{"waveform": "sine", "amplitude", "frequency", "phase"}` or
  `{"waveform": "table", "time", "values"}` (linear between its points, held at both ends), as in
  [`em.transient_eddy2d`](em_transient_eddy2d.md).
- **Initial state:** `initial_displacement` and `initial_velocity`, `{region: vector}`.
  - A region the document does not name starts at 0.
  - A node that two regions share takes one value, so regions that touch must start alike.
- **Loads:** `traction: {boundary: load}` and `body_force_density: load`. A load is a vector, or
  `{"value": vector, "factor": drive}`, where the drive is dimensionless. Loads are dead loads on the reference
  configuration.
- `mass_proportional_damping_coefficient` (1/s).
- **`contact: {name: {...}}`:**
  - `boundary`;
  - one of `rigid_plane: {point, normal}`, where the normal points toward the body, and
    `rigid_sphere: {center, radius}`, which the body stays outside of;
  - `friction_coefficient` (default 0);
  - `displacement`, which moves the surface: a vector or a load-form object.

  Several entries may name one boundary.
- `contact_penalty_factor` κ (default 1). See [Choosing and checking κ](../galerkin/explicit_dynamics3d.md#formulation).
- `time_step` (a fixed step; absent is automatic) and `safety_factor` (default 0.9).
- `maximum_element_steps` (default 1e10).
- `accept`.

The study is `{"type": "transient", "time": ...}`, the output times. Gravity is given as `body_force_density`, ρ g
per unit volume. `gravitational_acceleration`, `gauge_pressure` (a follower load) and point forces are refused by
name.

## The cost, before the run

An explicit run takes as many steps as its stable step allows. A fine mesh and a long end time multiply, so the kind
estimates the cost after meshing and before the solve:
- **The stable step.** dt_est is the engine page's element bound at the reference state:
  - ω_e² = (4/ρ_e) λ_max((I⊗G_e^½) C_e (I⊗G_e^½)), with C_e the material's tangent at F = I;
  - plus the contact term κ ω_0² p_max, with p_max the most contact surfaces on one node;
  - then dt_est = 2/√(max_e ω_e² + κ ω_0² p_max).

  On every gate document this equals the engine's own first estimate to within 1.3e-15.
- **The step.** The automatic step is the largest one under 0.9 dt_est that divides the median output interval.
  The steps are the output intervals over that step, and the work is the steps times the tetrahedra.

`I-EXPLICIT-COST` at `study.time` gives:
- these numbers;
- a rough time at 1.4e-6 s per element-step, the engine page's machine on one thread with Neo-Hookean (scale it by
  your own rate; Mooney–Rivlin and Ogden take longer).

`explicit_dynamics3d_cost(document)` gives the same without solving.

| Above | Then |
|---|---|
| 1e9 element-steps (roughly 23 min) | `W-EXPLICIT-COST` |
| `maximum_element_steps` (default 1e10, roughly 4 h) | `E-EXPLICIT-COST` before any solve; its words name the key and the value that would let the run start |
| the estimate, for a fixed `time_step` | `E-DOMAIN` at `physics.<e>.time_step` |
| 50,000,000 stored output values (outputs × nodes × 12) | `E-MESH-COUNT` |

The estimate is made at the reference state. With an `initial_displacement`, the words say so, and the engine
estimates again from the state it starts in.

## After the run

- **`W-EXPLICIT-ENERGY-BALANCE`** at `physics.<e>`: the largest |`energy_balance_error`| is above 1e-3 of the energy scale,
  max over the outputs of K + W + E_c + |W_ext| + |W_s|. That is the engine page's level for its smooth cases, with
  the contact terms added.
  In a contact run with this warning, lower `safety_factor` to 0.5. The energy is made where face nodes enter and
  leave contact, and it grows steeply with the step: the bar example on a 25 mm mesh goes from 6.4e-2 to 8.9e-4 of
  its impact energy at κ = 1.
- **`W-PENETRATION`** at `physics.<e>.contact`: the largest penetration is above 5 % of the smallest edge of the
  contact faces. A penalty contact force is low by about the penetration over the motion that drives the contact.
  Double `contact_penalty_factor` and compare.

Both can be acknowledged with `accept`.

A run that stops raises `E-SOLVE-STOPPED` at `physics.<e>`, and no result is returned. It stops on an inverted
element, a fixed step above a later estimate, or a node at a sphere's centre. The words give the time reached, the
last output and the element. Other engine refusals become `E-VALUE` with the engine's words.

## Results

`ExplicitDynamics3DRunResult` holds the engine's result in `solved`, the mesh and the kind's `cost`.
- **`fields.npz`:** `displacement`, `velocity`, `reaction_force` and, with contact, `contact_force`, each
  (S, N, 3), with `time`, `interpolated` and the mesh.
- **`history.csv`:** one row per output with:
  - every term of the energy ledger (K, W, W_ext, D, E_c, D_f, W_s) and `energy_balance_error`;
  - the total contact force, `minimum_gap` and the linear momentum;
  - the stable and used steps, and `interpolated`.
- **The summary:**
  - the cost against `step_count`, `rollback_count` and the engine's first estimate;
  - the energy check;
  - the final energies and momenta;
  - the largest displacement and velocity;
  - with contact: the peak total contact force, the smallest gap and the penetration ratio.

**Read a contact force through its impulse.** On unstructured faces the contact nodes chatter in and out of contact
at the penalty frequency. So a sampled contact force, its mean over the outputs and its median are not the contact
force; in the bar example the sampled peak is 2.3 times ρcVA. The impulse, which is the change of the body's
momentum, is the quantity to use.

## Validation

`tests/simcase/test_mechanics_explicit3d.py` holds the checks registered before implementation (2026-12-22, with
one amendment). Measured on Linux x86-64, Python 3.12, one BLAS thread, 2026-12-22. Every check passes under
`OPENBLAS_CORETYPE` SkylakeX and Haswell. The numbers are SkylakeX's, with Haswell's after a slash where they differ:
the impact's chattering contact follows the rounding.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| G1 | the run against `solve_explicit_dynamics_3d` called by the test on the document's mesh: (a) a free bar with a sine traction; (b) a damped Mooney–Rivlin block on supports with a sine traction and a table-scaled weight; (c) two separate Ogden blocks, one thrown into a moving plane with μ = 0.3 and a sphere on one face, one pushed by a velocity table; (d) a fixed step with uneven outputs | SHA-256 of every result array and the step counts equal | equal, all four |
| G2 | mm/m, mm/s / m/s, ms/s, kPa/Pa, GPa/Pa, g/cm³ / kg/m³, kHz/Hz | byte-identical results and summaries | identical, all seven |
| G3 | the kind's stable step against the engine's first estimate; the step count | ≤ 1e-10; = predicted on uniform small-strain runs; never below span/step | ≤ 1.3e-15; equal (G1(a), and G4: 1800 against 1800); held on every run |
| G3 | the cost diagnostics, the limit and its key, a fixed step at 1.0001 and 0.9999 of the estimate | refused or run as stated, before any engine call | as stated |
| G4 | a free 1000 × 50 × 50 mm steel bar at 1 m/s against a rigid wall, 12.5 mm mesh (13,704 tetrahedra) | contact time within 1.5 % of 2 L/c; rebound within 1 %; impulse over the contact within 1 % of ρcVA | +0.00 % / +0.50 % (output spacing 0.5 %); 0.9952 / 0.9993; **registered, not met**: −1.68 % / −1.96 % (below) |
| G5 | the warnings | `W-EXPLICIT-ENERGY-BALANCE` if and only if the ratio exceeds 1e-3; `W-PENETRATION` on a soft block at κ = 0.05, not on G4 | G1(a) 1.1e-9 / 9.2e-10 (none), G4 0.110 / 0.144 (fires), a 1.4e-8 strain wave 0.94 (fires); penetration 0.19 (fires) and 4.0e-4 / 6.6e-4 of the edge (none) |
| G6 | every refusal by code and path, with no engine call; an engine `ValueError`; an inverting impact | all | all 24, and both cases |

**G4's impulse, registered, not met.** Amendment 1 took the impulse of the contact from the momentum change between
the last output before contact and the first after it, divided by the time between those two outputs. That time is
longer than the contact by up to two output spacings, here 1 % of 2 L/c. So the measure reads −1.68 % against a
1 % bound (−1.96 % under Haswell), while the contact time and the rebound are within theirs. It checks the momentum
books, not the force. Post hoc, the same impulse over the measured contact duration gives −0.69 %, and −0.99 % under
Haswell, which the test asserts against 1 %. The Haswell value is at the edge of that bound.

**The energy balance on unstructured faces.** On this document mesh at κ = 1 the impact's energy balance error is
0.11 of the energy scale (0.14 under Haswell), against 1.8e-3 to 4.7e-3 on the engine's structured K1 bars. It grows during contact,
stays flat after release, and does not fall steadily with κ. The engine page attributes this to the face nodes
chattering in and out of contact (K1-e). The motion is right: the contact time and the rebound hold. The warning
says how large the error is; it is not a defect of the kind.

**G5, two causes the engine cannot remove.**
- Below strains of about 1e-6, the strain energy's rounding dominates the balance, as the engine page states: a
  traction of 200 Pa on the free bar gives 0.94.
- Post hoc, a traction that the step does not resolve (ω dt_est = 1.2) gives 0.13. Its work over the outputs and
  the energies part company whatever the engine does.

**Post hoc changes.**
- The inverting impact runs at 30 m/s, about 0.95 c_d. The registered 0.3 c_d of the engine page's C8 does not
  invert an element of this block through a penalty contact.
- A check that the predicted step is the engine's first step was added. The registered checks do not catch K12
  (below), because a step not fitted to the median interval gives the same step count.

Injected faults, each run against its registered check:
- **Caught:**
  - K1, the plane's point not converted from the length unit: G2 (mm/m);
  - K2, a table's ms times read as s: G2 (ms/s);
  - K3, the initial velocity by region order: G1(c), whose regions are not in document order;
  - K4, the contact term left out of the estimate: G3;
  - K5, 4/ρ written as 1/ρ: G3;
  - K6, a prescribed velocity's x and y swapped: G1(c);
  - K7, the energy level ×1e3: G5;
  - K8, the penetration taken as max(`minimum_gap`): G5;
  - K9, the ν > 0.45 refusal removed: G6 (the engine refuses it, but after meshing);
  - K10, a contact's friction dropped: G1(c);
  - K11, two contacts on one boundary collapsed: G1(c) and G3;
  - K13, the damping not passed: G1(b).
- **Not caught, registered, not met:** K12, the step taken as 0.9 dt_est without dividing the median interval. Its
  step count is the same, so G3 cannot see it. The post hoc step check catches it.

## Limitations

- **Engine limits:** linear tetrahedra, dead loads, mass-proportional damping only, and contact with prescribed
  rigid planes and spheres only (no contact between bodies). See the [engine page](../galerkin/explicit_dynamics3d.md#limits).
- **The estimate is at the reference state.** With an initial displacement, or as the body deforms, the engine's
  estimate moves. The step count then exceeds the prediction (the step never increases).
- **Contact force per contact entry** is not given: the engine returns the nodal sum over every pair.
- **Studio:** headless only; Studio refuses the type with its coded headless refusal.
- **No study loops** over these documents.
