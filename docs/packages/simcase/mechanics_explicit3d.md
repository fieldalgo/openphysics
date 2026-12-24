# 3D explicit dynamics (`mechanics.explicit_dynamics3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_explicit3d.md)

[Documentation home](../../README.md)

The type integrates the motion of a hyperelastic or elastic-plastic `3d` component in time with the explicit
central difference of [`galerkin.explicit_dynamics3d`](../galerkin/explicit_dynamics3d.md): impacts, stress waves,
drops and fast transients. Rigid planes and spheres can touch the body, with Coulomb friction, and can move. The kind calls only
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
  **Read `peak_averaged_total_force`, 105 kN:** ρcVA is 98.7 kN. `peak_total_force` is 308 kN here, and 176 and 145 kN with elements of a half
  and a third of the size ([why](#results)).
- [`explicit_sphere_indentation.json`](../../../examples/simcase/explicit_sphere_indentation.json): a rigid sphere
  pressed 2.5 mm into a rubber block held on its base, with μ = 0.3 and damping.
- [`explicit_taylor_bar.json`](../../../examples/simcase/explicit_taylor_bar.json): the engine page's copper Taylor
  bar (L0 32.4 mm, R0 3.2 mm, 227 m/s onto a rigid wall, J2 plasticity with linear hardening), as a whole cylinder
  on a 3.2 mm mesh: **304 tetrahedra**, 2,568 steps at `contact_step_limit` 0.25, about 4 s on one thread. Its energy
  balance error is 6.4e-4 of the energy scale. It raises `W-EXPLICIT-PLASTIC-SHOCK`: 227 m/s is far above the
  copper's v_HEL of 21.2 m/s.
  - At 80 µs its length is 21.83 mm and its foot radius 7.38 mm. These are this example's numbers, not a
    validation. With one element across the radius, **the foot radius is not converged**.
  - The example accepts that warning with a reason in numbers. The same document with `artificial_viscosity: {}` (the
    engine's factors 0.06 and 1.2) gives a largest equivalent plastic strain of
    1.60 instead of 1.79 (−11 %), a foot radius of 6.91 instead of 7.38 mm (−6 %) and a length of 21.99 instead of
    21.83 mm (+0.7 %). The mesh costs more: 1.6 mm elements without viscosity give a largest plastic strain of 2.46.
    Do not read the plastic strain at the foot from this example.
  - The judged Taylor bar is the engine page's P5, a quarter bar at R0/h = 4: L 21.51 mm (−0.69 %) and foot
    7.29 mm (+3.83 %) against 21.66 mm and 7.02 mm.
  - The example is a whole bar, not P5's quarter with symmetry rollers: a `cylinder` feature cannot be cut by the
    domain's sides or by void boxes.

## Geometry and materials

The geometry is a version 1 block with one `3d` component, meshed by the routes of the other 3D mechanics kinds:
the extrude route for one `layers` feature, the meshloom route otherwise. Their boundary names, tags and selections
apply. The elements are linear tetrahedra; `element_order` is refused.

Each material gives `youngs_modulus`, `poisson_ratio` and `mass_density`.
- A Poisson ratio above 0.45 is refused at `materials.<m>.poisson_ratio`, before meshing, because linear
  tetrahedra lock volumetrically as ν approaches 0.5. So is one at or below −1.
- E and ρ are positive.

With `model: {"type": "j2_plasticity"}` each material of the body also gives its plasticity values. The names are
those [`mechanics.plasticity3d`](mechanics_plasticity3d.md) reads, so one material record serves both:
- `yield_stress` σ_y (required, > 0, and at most the material's Young's modulus: a larger one, a yield strain above
  1 and most likely a unit slip, is refused with `E-DOMAIN`);
- `isotropic_hardening_modulus` H (optional, ≥ 0; absent is 0, perfect plasticity), for linear and Voce hardening;
- for Voce, `saturation_stress` Q and `saturation_rate` b (both required, ≥ 0): σ_f = σ_y + Q (1 − e^(−b ε_p)) + H ε_p;
- for the table, `flow_stress_table: {"equivalent_plastic_strain": [...], "flow_stress": {"unit", "values"}}`. The
  strains start at 0 and increase, the stresses do not decrease, and the first stress is the yield stress. The flow
  stress is linear between the points and constant after the last.

**Which stress and strain.** The flow stress σ_f is a Kirchhoff stress (the von Mises equivalent of τ = J σ, close to
the true stress for metals, whose plastic flow keeps the volume) against the **logarithmic** equivalent plastic
strain. A tensile test's true stress against the true plastic strain ln(1 + e) − σ/E is the input; for a bilinear
curve with tangent modulus E_t, H = E E_t/(E − E_t) (the Taylor example: 100.0855 MPa for E_t = 100 MPa). An
engineering stress–strain curve is accepted silently: the kind cannot tell, and it gives a lower flow stress at large
strain.

`mechanics.plasticity3d` has no Voce or table keys, so those three names are this kind's. `kinematic_hardening_modulus`
is refused (the engine has isotropic hardening only). A key the chosen hardening does not read, or any plasticity key
of an elastic run, is checked and not used (`I-UNUSED-PROPERTY`).

**One law for the body.** The engine takes one plasticity law for the whole body. So every material of the regions
the mesh solves must give the same plasticity values; otherwise `E-CONTRACT` at the second material's key names
both regions and both materials. A region outside the body (a feature wholly covered by a later one, which the mesh
does not hold) is not compared. The elastic constants may differ by region.

## Physics keys

- `model`: as [`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md); absent is Neo-Hookean. Or
  `{"type": "j2_plasticity", "hardening": "linear" | "voce" | "table", "nodal_volume": true | false}`: the engine's
  finite-strain J2 plasticity with isotropic hardening (default `"linear"`), with the nodal volume against locking
  (default `true`, as the engine's). The values come from the materials (above). `c01_fraction` and `terms` with
  `j2_plasticity`, and `hardening` or `nodal_volume` with a hyperelastic model, are `E-KEY-UNKNOWN`.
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
- `artificial_viscosity` (off unless given): `{linear_bulk_viscosity_coefficient (default 0.06),
  quadratic_bulk_viscosity_coefficient (default 1.2)}`, the engine's [bulk viscosity](../galerkin/explicit_dynamics3d.md#bulk-viscosity);
  `{}` takes both defaults. Both are plain numbers, finite and at least 0. It lowers the ringing behind a step front
  and costs a smooth pulse some of its height ([Step fronts ring](#step-fronts-ring)). A document without the key runs
  as before, bit for bit.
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

With `j2_plasticity` the estimate is the same stage-1 bound at the reference state, which is the engine's first
estimate. The engine's later estimates use the elastic Hencky tangent at the committed plastic state, so plastic
flow alone does not lower the step below the first one; large deformation can. On the Taylor example and the Voce
bar of the checks the steps taken equal the predicted steps.

**A start beyond yield is refused.** The engine would return such a start at time[0], and the work of that return
is not booked, so the energy balance would not hold. Before the solve, the kind takes the engine's start (the
initial displacement, with each prescribed component at its value at time[0]) and computes in each tetrahedron the
von Mises equivalent of the Hencky trial stress, √(3/2) |2μ dev(½ ln F Fᵀ)| with F = I + ∇u_0. If it exceeds σ_y
anywhere, `E-DOMAIN` at `physics.<e>.initial_displacement.<region>` (at `prescribed_displacement.<boundary>` when no
initial displacement holds that region) names the tetrahedron and both stresses.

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
  only, so each small sphere is named once. Which one a user sees: a sphere whose radius is below twice the median face edge
  gets `W-CONTACT-SPHERE-SIZE` only, and one between twice the median and twice the largest edge gets
  `W-CONTACT-RESOLUTION` only.
- **`W-CONTACT-STEP`** at `physics.<e>.contact_penalty_factor`, when the factor is far above its default (above 100,
  the cap then shrinks the step by about its square root). It is also raised at `physics.<e>.contact.<c>.displacement`
  when a rigid surface moves farther in one step than the shortest edge of its faces and can pass nodes without a
  force.

- **`W-P1-LOCKING`** at `mesh.element_size`, when the linear tetrahedra are too stiff: a bar with one element through its thickness bent about
  a third of the true amount. Use at least 8 elements through a thickness that bends
  ([when it is judged](../galerkin/explicit_dynamics3d.md#limits)). `explicit_sphere_indentation.json` accepts it: its force is about 6 %
  above that of elements of half the size.
- **`W-WAVELENGTH-MESH`** at `mesh.element_size`, when a pulse or vibration that a load or a prescribed motion sends into the body is too short
  for the elements: a pulse 6 elements long lost half of its peak over 200 elements
  ([rule and limits](../galerkin/explicit_dynamics3d.md#limits)). The words give how much shorter the elements should be. A load with
  sudden edges is not seen: 4 of 17 blocks off by more than 10 % had one and went without the warning. `maximum_velocity_note` speaks of
  those ([Step fronts ring](#step-fronts-ring)).

Before the solve, with `j2_plasticity`, **`W-EXPLICIT-PLASTIC-SHOCK`**: a velocity step above the Hugoniot elastic
limit's particle velocity. Without `artificial_viscosity`, behind a plastic shock the ringing of the
central difference is locked into `equivalent_plastic_strain`, and the energy balance does not show it (Limitations).
- **The threshold.** A stepped velocity drives a plastic shock only above v_HEL = σ_HEL/(ρ c_L), with
  σ_HEL = σ_y (1 − ν)/(1 − 2ν) and c_L = √(E (1 − ν)/((1 + ν)(1 − 2ν) ρ)), exact in uniaxial strain with linear
  elasticity up to yield. Below it a step gives no plastic strain. The warning fires above 1 × v_HEL, per region.
- **A step** is a velocity change faster than 18 h_min/c_L, eighteen element transit times (h_min is the smallest
  element edge). A change that takes that long or longer is a ramp. The 18 is measured (post hoc, after a review):
  copper in uniaxial strain (3 × 3 × 60 mm on rollers, driven at z0, 8 µs), the mean equivalent plastic strain over
  8–16 mm against the exact two-shock solution:

  | V, mesh | step | ramp over 3 h_min/c_L | 9 | 12 | 18 | 24 |
  |---|---|---|---|---|---|---|
  | 200 m/s, 1.5 mm | +43.7 % | +39.0 % | +19.5 % | +11.6 % | +3.4 % | +2.0 % |
  | 200 m/s, 0.75 mm | +29.6 % | +27.2 % | +16.7 % | +12.9 % | +5.4 % | +2.5 % |
  | 60 m/s, 1.5 mm | +21.3 % | +19.7 % | +13.6 % | +10.7 % | +7.4 % | +2.0 % |
  | 60 m/s, 0.75 mm | +14.8 % | +14.3 % | +11.4 % | +9.7 % | +7.3 % | +5.9 % |

  The window is the shortest ramp on this ladder that keeps the error within 10 % at both meshes and speeds (a
  rule fixed before the ladder was run). Until then it was 3 h_min/c_L, which silenced the warning on ramps that
  still left +14 to +39 %.
- **Where:**
  - at `physics.<e>.initial_velocity.<region>`, when the region's velocity toward a rigid contact surface of its
    nodes exceeds v_HEL (along the plane's normal, or toward the sphere's centre);
  - at `physics.<e>.prescribed_velocity.<boundary>`, when a component's drive changes by more than v_HEL within a
    monotone run shorter than 18 h_min/c_L, or jumps at time[0] from the initial velocity of the regions it touches.
    The touched regions' lowest v_HEL and lowest c_L are used. The jump at time[0] is checked for every drive; a sine
    with more than 10^6 extrema in the run is judged by its half period instead of point by point: faster than
    18 h_min/c_L, it is a step of twice its amplitude.
  - at `physics.<e>.prescribed_displacement.<boundary>`, the same for the velocity of a prescribed displacement (the
    slopes of its drive; a constant holds the velocity at 0);
  - at `physics.<e>.supports.<boundary>`, when a held component meets an initial velocity above v_HEL (the body
    thrown onto its own support);
  - at `physics.<e>.traction.<boundary>`, when a traction's magnitude changes by more than σ_HEL within the window,
    or starts above it at time[0] (it is applied from no load).
- **Not seen:** a rigid surface that moves onto a body at rest, a body force, and the shock a moving contact surface
  drives. For those, ramp by hand and read the plastic strain behind a shock as an upper bound.
- The words give v, v_HEL, σ_HEL, c_L and how long to ramp. The Taylor example raises it (227 m/s against 21.2 m/s);
  its judged length and foot radius are the engine page's P5, not its plastic strain.
- **With `artificial_viscosity`** the warning stays and its words change: the viscosity lowers the error but does not
  remove it. In the engine page's aluminium case (400 m/s) the plastic strain was +13.4, +5.8 and +3.4 % off on 100,
  200 and 400 cells with the default factors, and +29.7, +17.0 and +10.1 % without.

All of them can be acknowledged with `accept`.

A run that stops raises `E-SOLVE-STOPPED` at `physics.<e>`, and no result is returned. It stops on an inverted
element, a fixed step above a later estimate, or a node at a sphere's centre, and with the nodal-volume plasticity on
a nodal volume ratio J_a ≤ 0. The words give the time reached, the last output and the element, or the node and its
regions. Other engine refusals become `E-VALUE` with the engine's words.

## Results

`ExplicitDynamics3DRunResult` holds the engine's result in `solved`, the mesh and the kind's `cost`.
- **`fields.npz`:** `displacement`, `velocity`, `reaction_force` and, with contact, `contact_force`, each
  (S, N, 3), with `time`, `interpolated` and the mesh. With `j2_plasticity` also `equivalent_plastic_strain` and
  `pressure` (the Cauchy mean stress, Pa, tension positive), each (S, T) per tetrahedron. An elastic run writes
  neither.
- **`history.csv`:** one row per output with:
  - every term of the energy ledger (K, W, W_ext, D, E_c, D_f, W_s, and `plastic_dissipated_energy_J` D_p with
    `j2_plasticity`, before the error) and `energy_balance_error`;
  - the total contact force, `minimum_gap` and the linear momentum;
  - the stable and used steps, and `interpolated`.
- **The summary:**
  - the cost against `step_count`, `rollback_count` and the engine's first estimate;
  - the energy check;
  - the final energies and momenta;
  - the largest displacement and velocity, with a note when a step front [rings](#step-fronts-ring) in it;
  - with contact: the peak total contact force, the peak averaged total contact force and its averaging time, the
    smallest gap and the penetration ratio;
  - with `j2_plasticity`, `plasticity`: the hardening, the nodal volume, the yield stress, the final plastic work
    and its ratio to the energy scale, the largest equivalent plastic strain with its time, tetrahedron and region,
    and the pressure range.

**Read the energy balance.** The energy columns of `history.csv` are one ledger.
- **Held by the body:** the kinetic energy K, the strain energy W (its elastic part with `j2_plasticity`) and the
  contact springs' energy E_c.
- **Put in:** W_ext, the work of the loads and of the reactions of prescribed components, and W_s, the work of
  moving rigid surfaces on the body.
- **Taken out:** D (mass-proportional damping), D_f (friction) and, with `j2_plasticity`, D_p (plastic work).

`energy_balance_error` = K + W + E_c + D + D_f + D_p − W_ext − W_s − (K + W + E_c)(t₀). An exact integration would
keep it at zero. What it holds is energy the discrete run made or lost, and an error of a fraction r of the energy
scale changes the energies, and what follows from them (a rebound speed, the work into friction or plasticity), by
about r. Read it against the scale, not against zero.
- The checks below end at 1.1e-9 (G1(a)) and 3.2e-4 (G4) of the scale.
- Above `ENERGY_BALANCE_LEVEL` (1e-2): `W-EXPLICIT-ENERGY-BALANCE`, with the time of the largest error. In a contact
  run it is usually made where face nodes enter and leave contact: lower `contact_step_limit` as above.
- At strains of about 1e-7 or less, W carries its own rounding
  ([the engine's Limits](../galerkin/explicit_dynamics3d.md#limits)) and the balance cannot be judged there; the
  motion and the forces are still right.

**The impulse and the momentum.** The impulse of a force over a time is its time integral, in N s. The engine
integrates two at every step:
- `impulse`, of the loads, the reactions and the contact forces. Without damping it equals the change of the linear
  momentum (`history.csv`'s `linear_momentum_*` columns), to rounding.
- `contact_impulse`, of the contact forces alone.

The change of an impulse over a window, divided by the window, is the mean force over it. For contact that mean is
the force to read, because the sampled force rings.

**Read a contact force through its impulse.** On unstructured faces the contact nodes chatter in and out of contact
at the penalty frequency. So a sampled contact force, its mean over the outputs and its median are not the contact
force; in the bar example the sampled peak is 3.1 times ρcVA on its 25 mm mesh, 1.8 times on 12.5 mm and 1.5 times on 8.3 mm. The impulse, which is the change of the body's
momentum, is the quantity to use.
- **`peak_averaged_total_force`** is that: the change of the engine's `contact_impulse` over `averaging_time`,
  divided by it, at its largest. `averaging_time` is one period 2π h / c of the element row at the contact faces
  (h the mean height of their elements, c the fastest dilatational speed), the period at which the face nodes ring.
  The impulse is integrated every step, so the average does not depend on the outputs.
- **`peak_total_force`** stays the largest single output; it carries the chatter.
- A rod 10 × 10 × 50 mm (E 3 GPa, ρ 1190 kg/m³) dropped at 4.43 m/s onto a plane on its `z0` face, 2.5 mm cells
  (averaging time 7.8 µs): ρcVA = 837 N. `peak_averaged_total_force` is 863, 873 and 909 N with 31, 151 and 1,501
  outputs; `peak_total_force` is 1,263, 2,367 and 4,123 N.

### Step fronts ring

An impact, a body thrown onto its own support, a motion that starts at full speed and a traction that comes on at once send a velocity step into the
body. On any mesh the front of that step rings, so **the largest speed and the largest stress are too high, and
smaller elements do not help**. `maximum_velocity` carries this, and `maximum_velocity_note` beside it says so when the
document has a rigid contact, a sudden traction, or a support or prescribed motion whose velocity at time[0] differs from the initial
velocity. With `j2_plasticity`, `pressure_note` says the same of the largest pressure. The kind gives no other stress; one taken from
the displacements carries it too.

A traction is sudden when it passes between a tenth and nine tenths of its largest value, on or off, in less time than a bar wave
√(E/ρ) takes along the longest element edge, and stays above nine tenths for more than twice that long. When it comes on in stages,
each stage that reaches half of the largest value, or adds half of it, is looked at like this. (Without this
last condition 7 of 12 bursts were named on a first sample.) In 36 new random bars with smooth pulses, bursts of three cycles and ramps that hold, none of the 24 pulses and bursts was named, and all 7 ramps named were 25
to 28 % too high. **Slower ramps ring too and are not named**: with that passage over 2.1 to 4.8 elements the largest speed was still 11 to
23 % too high, and 3 % over 9.4 elements.

Elastic bars two elements thick against the exact one-dimensional solution (samples and measures registered before
measuring; engine runs on regular meshes):

| | Largest value, against the exact one | Mean behind the front |
|---|---|---|
| Speed of the far end, 32 bars, one end moving at first or thrown at a rigid wall | +9 to +53 %; above +10 % in 31 | within 5 % in 30 |
| Axial stress halfway, mean over the section, 48 other bars, half of them with ν from 0.1 to 0.45 and held sides | +23 to +48 %; above +10 % in all 48 | within 2.2 % in all 48 |

- Six of the bars again with elements half the size: +25 to +27 % and +50 to +53 %, as before.
- **Read a level as a mean over time behind the front.** The two bars whose mean was off by more than 5 % (+10.6 and
  −11.9 %) had a moving end only 4 and 2 elements long: give a short striker more elements than that.
- A smooth start does not ring: in 16 bars with a smooth initial velocity, whose pulse was 14 or more elements wide, the
  largest speed was within 4 %.

**`artificial_viscosity` lowers the ringing, at a price.** Three bars, for orientation and not a registered check:

| `linear_bulk_viscosity_coefficient` | Speed step, one end moving | Speed step, thrown at a wall | Smooth pulse 20 elements wide, 44 travelled |
|---|---|---|---|
| off | +26 % | +51 % | −0.5 % |
| 0.06 (default) | +12 % | +26 % | −4 % |
| 0.3 | +0.1 % | +0.4 % | −14 % |

- One document on an unstructured mesh (a 4 × 4 × 40 mm bar of 2 mm elements, ν = 0, thrown at a wall): +38 % off,
  +22 % at 0.06 and +4 % at 0.3.
- **The step shrinks.** At rest the body's stable step is √(1 + C_l²) − C_l of what it is without, 0.94 at 0.06 and 0.74
  at 0.3. Under contact the penalty springs stiffen with it: a small bar thrown at a wall kept 0.91 and 0.63, and took
  1,056 and 1,338 steps instead of 996. In strong compression it shrinks further. The cost before the run counts the
  part at rest. The Taylor example takes 2,728 and 3,456 steps instead of 2,568.
- **Its work** is `viscous_dissipated_energy_J` in `history.csv`, before the error, and `artificial_viscosity` in the
  summary gives the factors and the final work.
- **It takes energy too.** An elastic bar that hits a wall and leaves it lost 7 % of its kinetic energy with 0.06 and 14 % with 0.3, against
  1 % without.
- **Do not use it to carry short waves**: it takes their height as it takes the ringing.
- **Not measured:** two bodies in contact, unstructured meshes beyond that one bar, and bars with free sides and ν > 0. In those last ones
  a step front rings in the material too (the lateral inertia of a rod), and no viscosity should remove that part.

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

### J2 plasticity (XP1–XP9)

`tests/simcase/test_mechanics_explicit3d_plasticity.py` holds the checks registered before the code (2026-12-23,
with one amendment). Measured on Linux x86-64, Python 3.12, one BLAS thread, 2026-12-23; every check passes under
`OPENBLAS_CORETYPE` SkylakeX and Haswell. The three documents of XP1 are the Taylor example's document run to 20 µs (304 tetrahedra; the shipped example
runs to 80 µs), a
Voce bar fixed on one end and pushed by a ramped velocity on the other (384 tetrahedra, `nodal_volume: false`), and
a table-hardening block pressed by a rigid sphere (384 tetrahedra).

| Check | Case | Threshold | Measured |
|---|---|---|---|
| XP1 | the run against `solve_explicit_dynamics_3d` called by the test with a `J2Plasticity` built from the document's JSON | SHA-256 of every result array (the three plasticity arrays included) and the step counts equal | equal, all three |
| XP2 | MPa / Pa and GPa / Pa for the elastic modulus, the yield stress, the hardening modulus, Voce's saturation stress and the table | byte-identical results and summaries (the reader gives one double for both spellings, checked first) | one double for each of five pairs; identical, all three documents |
| XP3 | the kind's stable step against the engine's first estimate; the predicted steps against the steps taken | ≤ 1e-10; equal on the Taylor example and the Voce bar | ≤ 4.4e-16 / ≤ 8.9e-16; 642 against 642 (the contact step cap sets the step) and 295 against 295 |
| XP4 | the Taylor example's energy ratio with D_p in the scale, against the ratio recomputed from the engine's arrays | within 1e-12; level 1e-3 unchanged | 4.845e-4 at 20 µs, equal (the shipped example to 80 µs: 4.885e-4); no warning. This was the rule until 2026-12-23; under the engine's, without D_p and with 1e-2, 6.40e-4 for both |
| XP5 | every refusal by code and path, with no engine call; the regions that differ inside the body and one outside it; a start beyond yield and one at 0.9 σ_y | all | all 16, and since amendment 2 a 17th (a yield stress above E), both region cases, both starts (0.9 σ_y runs; 1.2 times that displacement is refused) |
| XP6 | every existing document of the kind (29: the examples, the kind's and Studio's test documents), on the base and on the change | SHA-256 of the results and of the written outputs equal, per kernel | equal, all 29 under both kernels; the committed test compares the shipped bar with a direct engine call and checks that an elastic run writes no plasticity output |
| XP7 | the summary's largest equivalent plastic strain, its time, tetrahedron and region, and the final plastic work | equal to the arrays' maximum and the last history entry | equal, all three |
| XP8 | time | at most 30 s added to the default pytest; the Taylor example under 10 s | 23.4 s / 23.0 s for the two plasticity files alone, none marked slow (the aluminium case added 4 s); the example 4.5 s / 4.4 s |
| XP9 | `W-EXPLICIT-PLASTIC-SHOCK` | fires on the review's 400 and 150 m/s steps, not on the same case ramped over ≥ 3 h_min/c_L or on a step at 0.9 v_HEL; the Taylor example warns | the Taylor example warns (227 m/s against v_HEL 21.16 m/s). The aluminium cases, as amendment 3 registered them (below): met |

**XP9's aluminium case (amendment 3).** The engine review's aluminium inputs are not available, so the study
registered its own case before running it:
- aluminium E = 70 GPa, ν = 0.33, ρ = 2700 kg/m³, σ_y = 300 MPa, linear hardening H = 700 MPa, nodal volume on
  (σ_HEL 591.18 MPa, c_L 6,197.8 m/s, v_HEL 35.33 m/s);
- a 3 × 3 × 60 mm bar on rollers (uniaxial strain), z0 driven along +z by a prescribed velocity, meshes 1.5 and
  0.75 mm, judged at 8 µs: the mean equivalent plastic strain over 8–16 mm against the exact two-shock solution of
  the same Hencky law (0.046653 at 400 m/s, 0.014843 at 150 m/s);
- the gates: the 400 and 150 m/s steps warn; the same speeds ramped over 1.02 × 18 h_min/c_L do not warn and stay
  within 10 %; a step at 0.9 v_HEL (31.79 m/s) does not warn.

| Case | 1.5 mm (1,920 tetrahedra) | 0.75 mm (15,360 tetrahedra) | Gate |
|---|---|---|---|
| XP9-a 400 m/s step | warns; +46.6 % | warns; +33.4 % | met |
| XP9-b 150 m/s step | warns; +20.8 % | warns; +14.6 % | met |
| XP9-c 400 m/s, ramped | silent; +3.1 % | silent; +5.8 % | met |
| XP9-c 150 m/s, ramped | silent; +5.2 % | silent; +6.2 % | met |
| XP9-d 31.79 m/s step | silent; largest ep 9.3e-4 | silent; largest ep 9.2e-4 | met |

The 1.5 mm cases are tests; the 0.75 mm runs are the study's. At 0.9 v_HEL the step still leaves a small plastic
strain (largest 9.3e-4): the scheme's overshoot of the elastic step passes the yield stress locally.

Post hoc, on the example's copper (v_HEL 21.16 m/s, c_L 4,586 m/s): v_HEL equals the closed form
to 1e-12; a prescribed velocity step at 1.1 v_HEL warns and one at 0.9 v_HEL does not; a 227 m/s ramp over
1.01 × 3 h_min/c_L does not warn and one over half of it does (post hoc after the review, with the window at
18 h_min/c_L: a 200 m/s ramp over 12 h_min/c_L warns and one over 18.5 does not); an impact at 0.9 v_HEL does not warn and one at
1.1 v_HEL does.

**Post hoc changes.**
- The materials use the names `mechanics.plasticity3d` reads; it has no Voce or table keys, so `saturation_stress`,
  `saturation_rate` and `flow_stress_table` are the registration's.
- The example is a whole cylinder, not the registered quarter with symmetry rollers (a `cylinder` feature cannot
  be cut), on a 3.2 mm mesh with `contact_step_limit` 0.25 so that it runs in about 4 s with its energy balance
  under 1e-3.
- The yielding-start refusal sits at `prescribed_displacement.<boundary>` when no initial displacement holds the
  region: a region-wise initial displacement is uniform, so a start strains elements only against a held or
  prescribed boundary.
- XP6's committed comparison covers the shipped bar's document to 0.12 ms (25 outputs, on the wall); the sphere indentation (15 s for the pair) is compared by the
  recorded digests only, to keep the file within 30 s.
- After a review, to keep the file under 20 s: the tests run the Taylor example's document to 20 µs with three
  outputs, and the table block's press lasts 10 µs. The shipped example is unchanged; its warning is checked on its
  own document.

Injected faults, each applied to the kind's module and run against the file:

| Fault | Expected to fail | Caught by |
|---|---|---|
| L1 the yield stress read in MPa as Pa | XP2 | XP2 (all three documents), and XP1, XP3–XP5, XP7, XP9 |
| L2 the hardening modulus dropped | XP1 | XP1 (Taylor), XP4 |
| L3 Voce's rate and saturation swapped | XP1 | XP1 (Voce) |
| L4 `nodal_volume` not passed (false) | XP1 | XP1 (Taylor, table), XP4 |
| L5 D_p left out of the energy scale | XP4 | XP4 (of the rule until 2026-12-23; the engine's scale has no D_p) |
| L6 regions with different yield stresses taken from the first | XP5 | XP5 (regions that differ) |
| L7 the plastic history column from the wrong array | XP7 | XP7 (all three) |
| L8 the plasticity fields written for an elastic run | XP6 | XP6 (no plasticity output on an elastic run) |
| L9 the yielding-start check skipped | XP5 | XP5 (the start beyond yield) |
| L10 v_HEL from the bar speed √(E/ρ) and σ_y | XP9 | XP9 (the Taylor words; the aluminium 0.9 v_HEL step and ramps; post hoc: the closed form, the copper 0.9 v_HEL step and impact, the ramp) |
| L11 the transit-time window ignored | XP9 | XP9 (the aluminium ramps; post hoc: the copper ramps and the window test) |
| L12 regions compared outside the body | XP5 | XP5 (a region outside the body) |

## Limitations

- **Engine limits:** linear tetrahedra, dead loads, mass-proportional damping only, and contact with prescribed
  rigid planes and spheres only (no contact between bodies). A body does not touch itself here yet: the engine's
  [self-contact](../galerkin/explicit_dynamics3d.md#self-contact) is not offered by this kind, so a body that folds
  onto itself passes through itself. See the [engine page](../galerkin/explicit_dynamics3d.md#limits).
- **The estimate is at the reference state.** With an initial displacement, or as the body deforms, the engine's
  estimate moves. The step count then exceeds the prediction (the step never increases).
- **Contact force per contact entry** is not given: the engine returns the nodal sum over every pair.
- **Studio** runs these documents in its 3D page, J2 plasticity included, up to its bound of 200,000,000
  element-steps ([Studio 3D, explicit dynamics](studio_3d.md#explicit-dynamics)); a longer run goes through Python or
  the command line. Its surfaces show the displacement and the velocity, not the plastic strain or the pressure.
- **A rigid sphere needs faces smaller than itself.** A sphere smaller than about two face edges sits between the
  face nodes, and the engine's check of the faces then gives a force far too large (`W-CONTACT-SPHERE-SIZE`).
- **No study loops** over these documents.
- **Artificial viscosity is off by default (J2 plasticity).** Without it, behind a strong shock the ringing of the central difference is locked
  into `equivalent_plastic_strain`, and the energy balance does not show it. The engine review's numbers (its
  inputs are not given): aluminium in uniaxial strain under a 400 m/s velocity step gave 0.0604, 0.0555 and 0.0526
  on 100, 200 and 400 cells against 0.04665 of the two-shock solution, at 150 m/s +14 % and +8.5 %, and ramped
  +0.5 %. This kind's aluminium case (above): a 400 m/s step +46.6 / +33.4 % at 1.5 / 0.75 mm, ramped over
  18 h_min/c_L +3.1 / +5.8 %. On the kind's own ladder (above) a ramp over
  3 h_min/c_L still left +14 to +39 %, over 18 h_min/c_L +3 to +7 %. Ramp strong impacts over at least
  18 h_min/c_L, as `W-EXPLICIT-PLASTIC-SHOCK` advises, give `artificial_viscosity`, or read the plastic strain behind a shock as an upper bound. The warning does
  not see a rigid surface that moves onto a body at rest.
- **Coarse meshes overstate the force of plastic flow.** In a review, a 10 mm copper cube pressed by 30 % between
  rigid plates with μ = 0.3 needed 123.3, 85.6 and 76.0 kN at h = 5, 2.5 and 1.25 mm with the nodal volume (the
  default), and 223 kN at 2.5 mm without it (`nodal_volume: false`): linear tetrahedra stiffen in near-isochoric flow,
  so converge the force with the mesh before reading it, and keep the nodal volume on.
- **One plasticity law for the body.** The engine takes one law; regions with different plasticity values are
  refused rather than split.
- **The Taylor example is coarse.** One element across the radius: its length and foot radius are not converged
  and are not a validation; the engine page's P5 is.
Its section is an octagon with 7.5 % less mass than the drawn bar, which
  the example accepts (`W-CURVED-VOLUME`): 2.5 mm elements lose 1.9 % and take about 14 times as long.
[Published problems as documents](published_problems.md) compares this page's documents with published values.
