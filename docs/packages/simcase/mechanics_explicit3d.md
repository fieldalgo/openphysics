# 3D explicit dynamics (`mechanics.explicit_dynamics3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_explicit3d.md)

[Documentation home](../../README.md)

The type integrates the motion of a hyperelastic `3d` component in time with the explicit central difference of
[`galerkin.explicit_dynamics3d`](../galerkin/explicit_dynamics3d.md): impacts, stress waves, drops and fast
transients. Rigid planes and spheres can touch the body, with Coulomb friction, and can move. The kind calls only
the engine's public function and classes.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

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
  bar thrown at 1 m/s against a rigid wall, on a 25 mm mesh. Under the engine's contact step cap its energy balance
  error is 3.8e-4 of the impact energy (2.0e-2 with `contact_step_limit: null`), and it carries no warning.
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
  configuration. A traction component on faces whose motion a support or a prescribed motion gives is refused.
  Two names that share mesh faces may not both carry a traction or a contact.
- `mass_proportional_damping_coefficient` (1/s).
- **`contact: {name: {...}}`:**
  - `boundary`, the face that meets the surface. A `layers` body has six face names:

    | Name | Face | Outward normal |
    |---|---|---|
    | `left`, `right` | x = xmin, x = xmax | −x, +x |
    | `bottom`, `top` | y = ymin, y = ymax (sides, as in the 2D profile) | −y, +y |
    | `z0`, `z1` | z = zmin, z = zmax (the stack's base and top) | −z, +z |

    A body dropped onto a floor at z = zmin meets it with `z0`, not `bottom`
    ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d));
  - one of `rigid_plane: {point, normal}`, where the normal points toward the body, and
    `rigid_sphere: {center, radius}`, which the body stays outside of;
  - `friction_coefficient` (default 0);
  - `displacement`, which moves the surface: a vector or a load-form object.

  Several entries may name one boundary.
- `contact_penalty_factor` κ (default 1). See [Choosing and checking κ](../galerkin/explicit_dynamics3d.md#formulation).
- `time_step` (a fixed step; absent is automatic) and `safety_factor` (default 0.9).
- `contact_step_limit` β (default 0.5, the engine's; `null` for none): while contact is declared, the step also keeps
  ω_c dt ≤ β, with ω_c² = κ ω_0² p_max the contact springs' term of the stable step. See
  [the contact step cap](../galerkin/explicit_dynamics3d.md#formulation).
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
- **The contact step cap.** With contact, the engine's `contact_step_cap` gives ω_c = √(κ ω_0² p_max) and the cap
  β/ω_c, from the same ω_0² and p_max; the kind calls it rather than repeating the rule.
- **The step.** The automatic step is the largest one under both 0.9 dt_est and the contact step cap that divides
  the median output interval.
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
| the contact step cap, for a fixed `time_step` | `E-DOMAIN` at `physics.<e>.time_step` |
| 50,000,000 stored output values (outputs × nodes × 12) | `E-MESH-COUNT` |

The estimate is made at the reference state. With an `initial_displacement`, the words say so, and the engine
estimates again from the state it starts in.

## After the run

- **`W-EXPLICIT-ENERGY-BALANCE`** at `physics.<e>`: the engine's judgement of the run. The largest
  |`energy_balance_error`| over its steps is above `ENERGY_BALANCE_LEVEL` (1e-2) of the energy scale, the largest stored
  energy K + W + E_c over the steps; the summary's `energy` gives them and the `status` (`"judged"`, or
  `"not judged: below rounding"` for a run whose energies are rounding). The kind does not repeat the engine's
  `EnergyBalanceWarning`. `simcase run --strict` exits 3 on it unless `physics.<e>.accept` names the code. Until
  2026-12-23 the kind judged at its outputs against 1e-3 of max(K + W + E_c + |W_ext| + |W_s|); the G5 numbers below
  are of that rule, and under the engine's: G1(a) 1.1e-9, G4 3.2e-4, the strain-rounding case 0.97, the unresolved
  drive 0.23 (the same verdicts).
  In a contact run with this warning, lower `contact_step_limit` to 0.35 or 0.25. The energy is made where face nodes
  enter and leave contact, and it grows steeply with ω_c dt. On the bar of G4 at 25 mm, the default cap gives 3.8e-4
  of the impact energy at κ = 1 but 1.1e-3 to 2.2e-3 at κ = 2 and 4; β = 0.35 or 0.25 brings every case from κ = 1
  to 4, on an unstructured and a structured mesh, to at most 9.4e-4, at up to twice the steps. Once the cap sets the
  step, `safety_factor` no longer changes it.
- **`W-PENETRATION`** at `physics.<e>.contact`: the largest penetration is above 5 % of the smallest edge of the
  contact faces. A penalty contact force is low by about the penetration over the motion that drives the contact.
  Double `contact_penalty_factor` and compare.

- **`W-CONTACT-OUTSIDE-FACE`** at `physics.<e>.contact.<c>.boundary`: nodes of the body outside the named boundary
  pass behind that entry's surface (deeper than 5 % of the smallest contact-face edge) at some output. Only the named
  faces are pressed against the surface, so the body went through it there, and `smallest_gap`, which covers the
  named faces only, does not show it. Nodes that another entry presses against the same surface are covered there.
  `simcase run --strict` exits 3 on it. The case that raised it: the rod above with its contact named `bottom` (the
  side y = ymin): it sank 0.25 mm through the plane and rebounded at 0.48 of its speed (0.93 with `z0`), with
  exit 0 before.
- **`I-CONTACT-NOT-TOUCHED`** at `physics.<e>.contact.<c>`: the entry's boundary carried no force at any output. Its
  words give the boundary's gap at the end, its closing speed, and the time at which it would touch at that speed.

Before the solve, **`W-CONTACT-FACING`** at `physics.<e>.contact.<c>.boundary`: no face of the boundary turns toward
its surface within 60° at the start (for a plane, against its normal; for a sphere, toward its centre). A vertical
side named for a floor is at 90°: only its edge can touch. A block tilted 45° and a sphere face their surfaces within
it and are not named.

Before the solve, **`W-CONTACT-SPHERE-SIZE`** at `physics.<e>.contact.<c>.rigid_sphere.radius`: a rigid sphere's
radius is below twice the median edge of its boundary's faces. Such a sphere can sit between the face nodes; the
engine then checks it against the faces as well, but on so coarse a face its force is far too large (about 3 times
the resolved force in the engine's case). A 1 mm sphere pressed 2.5 mm into the indentation example's 2.5 mm mesh
peaks at 11.7 N (1.3 N before the engine checked the faces). Its words give the element size that would fit.

The engine's own contact warnings reach the document at its paths:

- **`W-CONTACT-RESOLUTION`** at `physics.<e>.contact.<c>.rigid_sphere.radius` for a sphere, or at
  `physics.<e>.contact.<c>` for a plane: the engine's check of the contact patch (a curved or edge-on contact with
  fewer than 20 formed nodes at its largest force). The engine names the surface, so only that entry is marked,
  also when two spheres share a boundary. A sphere that `W-CONTACT-SPHERE-SIZE` already names gets that warning
  only, so each small sphere is named once.
- **`W-CONTACT-STEP`** at `physics.<e>.contact_penalty_factor`, when the factor is far above its default (above 100,
  the cap then shrinks the step by about its square root). It is also raised at `physics.<e>.contact.<c>.displacement`
  when a rigid surface moves farther in one step than the shortest edge of its faces and can pass nodes without a
  force.

All of them can be acknowledged with `accept`.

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
  - with contact: the peak total contact force, the peak averaged total contact force and its averaging time, the
    smallest gap and the penetration ratio.

**Read a contact force through its impulse.** On unstructured faces the contact nodes chatter in and out of contact
at the penalty frequency. So a sampled contact force, its mean over the outputs and its median are not the contact
force; in the bar example the sampled peak is 2.3 times ρcVA. The impulse, which is the change of the body's
momentum, is the quantity to use.
- **`peak_averaged_total_force`** is that: the change of the engine's `contact_impulse` over `averaging_time`,
  divided by it, at its largest. `averaging_time` is one period 2π h / c of the element row at the contact faces
  (h the mean height of their elements, c the fastest dilatational speed), the period at which the face nodes ring.
  The impulse is integrated every step, so the average does not depend on the outputs.
- **`peak_total_force`** stays the largest single output; it carries the chatter.
- A rod 10 × 10 × 50 mm (E 3 GPa, ρ 1190 kg/m³) dropped at 4.43 m/s onto a plane on its `z0` face, 2.5 mm cells
  (averaging time 7.8 µs): ρcVA = 837 N. `peak_averaged_total_force` is 863, 873 and 909 N with 31, 151 and 1,501
  outputs; `peak_total_force` is 1,263, 2,367 and 4,123 N.

## Validation

`tests/simcase/test_mechanics_explicit3d.py` holds the checks registered before implementation (2026-12-22, with
one amendment). Measured on Linux x86-64, Python 3.12, one BLAS thread, 2026-12-22. Every check passes under
`OPENBLAS_CORETYPE` SkylakeX and Haswell. The numbers are SkylakeX's, with Haswell's after a slash where they differ:
the impact's chattering contact follows the rounding.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| G1 | the run against `solve_explicit_dynamics_3d` called by the test on the document's mesh: (a) a free bar with a sine traction; (b) a damped Mooney–Rivlin block on supports with a sine traction and a table-scaled weight; (c) two separate Ogden blocks, one thrown into a moving plane with μ = 0.3 and a sphere on one face, one pushed by a velocity table; (d) a fixed step with uneven outputs | SHA-256 of every result array and the step counts equal | equal, all four |
| G2 | mm/m, mm/s / m/s, ms/s, kPa/Pa, GPa/Pa, g/cm³ / kg/m³, kHz/Hz | byte-identical results and summaries | identical, all seven |
| G3 | the kind's stable step against the engine's first estimate; the step count | ≤ 1e-10; = predicted on uniform small-strain runs; never below span/step | ≤ 1.3e-15; equal (G1(a), and G4 under the contact step cap: 4500 against 4500); held on every run |
| G3 | the cost diagnostics, the limit and its key, a fixed step at 1.0001 and 0.9999 of the estimate | refused or run as stated, before any engine call | as stated |
| G4 | a free 1000 × 50 × 50 mm steel bar at 1 m/s against a rigid wall, 12.5 mm mesh (13,704 tetrahedra) | contact time within 1.5 % of 2 L/c; rebound within 1 %; impulse over the contact within 1 % of ρcVA | +0.00 % / +0.00 % (output spacing 0.5 %); rebound **registered, not met** under the contact step cap: 0.98886 / 0.98934 (below); impulse **registered, not met**: −1.95 % / −1.93 % (below) |
| G5 | the warnings | `W-EXPLICIT-ENERGY-BALANCE` if and only if the ratio exceeds 1e-3; `W-PENETRATION` on a soft block at κ = 0.05, not on G4 | G1(a) 1.1e-9 / 9.2e-10 (none), G4 3.0e-4 / 4.2e-4 under the cap (none; 0.110 / 0.144 without it, fires), a 1.4e-8 strain wave 0.94 (fires); penetration 0.19 (fires) and 4.0e-4 / 6.6e-4 of the edge (none) |
| G6 | every refusal by code and path, with no engine call; an engine `ValueError`; an inverting impact | all | all 24, and both cases |

**G4's impulse, registered, not met.** Amendment 1 took the impulse of the contact from the momentum change between
the last output before contact and the first after it, divided by the time between those two outputs. That time is
longer than the contact by up to two output spacings, here 1 % of 2 L/c. So the measure reads −1.68 % against a
1 % bound (−1.95 % under the contact step cap, −1.93 % under Haswell). It checks the momentum books, not the force.
Post hoc, the same impulse over the measured contact duration gives −0.97 % (−0.95 % under Haswell), which the test
asserts against 1 %. Both are at the edge of that bound; without the cap they were −0.69 % and −0.99 %.

**G4's rebound, registered, not met.** Under the engine's contact step cap (β = 0.5) the rebound is 0.98886
(0.98934 under Haswell) against |rebound − 1| ≤ 0.01; the threshold stays. Without the cap it was 0.9952, helped by
the energy the switching contact made (0.11 of the energy scale). With the cap the step is converged: dt/2 and dt/4
give 0.989 to 0.990. The energy balance holds to 3e-4, so the missing 1 − 0.98886² = 2.2 % of the impact energy is
in the bar after it leaves the wall, as vibration about its centre of mass (measured: 2.2 %). Two things can leave
it there: the penalty contact, whose force pulse is not the continuum's rectangle, and the mesh's dispersion of the
stress front (P1 tetrahedra with a lumped mass), which smears the release wave so that the face separates while part
of it still travels. Checked after registering what each would show:
- κ = 0.25 and 4 at 12.5 mm give 0.98993 and 0.98832, within 0.003 of κ = 1's: the penalty contact is not the main
  cause.
- At 6.25 mm (111,696 tetrahedra, 151 outputs, since the kind refuses 301 there) the rebound is 0.99313. 1 − rebound
  falls from 0.0111 to 0.0069, 0.62 of its 12.5 mm value against the registered at most 0.85, and the vibration left
  falls from 2.2 % to 1.4 % of the impact energy. The mesh's dispersion is the main cause; the rebound converges
  toward 1 as the mesh is refined.

The next action is a new registration for the rebound: G4 at 6.25 mm as a slow check (0.99313 there, about 1e9
element-steps and 25 min on one thread), or a criterion on its convergence over 12.5 and 6.25 mm. The 12.5 mm
record above stands as it is.

**The energy balance on unstructured faces.** Without the engine's contact step cap, this document mesh at κ = 1 gave
the impact an energy balance error of 0.11 of the energy scale (0.14 under Haswell), against 1.8e-3 to 4.7e-3 on the
engine's structured K1 bars. The energy is made each time a face node's penalty spring opens or closes, and the gain
grows steeply with ω_c dt; the cap keeps ω_c dt ≤ 0.5, and the error falls to 3.0e-4 (4.2e-4 under Haswell). The
warning says how large the error is; it is not a defect of the kind.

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
- **Studio:** the 3D run takes the kind up to Studio's bound of 200,000,000 element-steps ([Studio 3D, explicit
  dynamics](studio_3d.md#explicit-dynamics)); a longer run goes through Python or the command line.
- **A rigid sphere needs faces smaller than itself.** A sphere smaller than about two face edges sits between the
  face nodes, and the engine's check of the faces then gives a force far too large (`W-CONTACT-SPHERE-SIZE`).
- **Studio:** headless only; Studio refuses the type with its coded headless refusal.
- **No study loops** over these documents.
