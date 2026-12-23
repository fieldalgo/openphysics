# 3D explicit finite-strain dynamics (central difference, lumped mass)

[한국어](../../locales/ko/pages/packages/galerkin/explicit_dynamics3d.md)

`galerkin.explicit_dynamics3d.solve_explicit_dynamics_3d` integrates the motion of a hyperelastic solid in
time with the explicit central-difference scheme: impacts, stress waves, drops and fast transients, where
the step that resolves the wave is about the stable step. Each step costs one evaluation of the internal
force and no linear solve. The material laws are those of
[3D hyperelasticity](hyperelasticity3d.md) (Neo-Hookean by default, Mooney–Rivlin, Ogden), so the
response is geometrically and materially nonlinear. For small vibrations with large steps, use the
implicit [structural transient](structural_transient3d.md) solver instead.

```python
import numpy as np
from galerkin.explicit_dynamics3d import solve_explicit_dynamics_3d
from galerkin.mesh3d import box_mesh

# a 1 m steel bar, struck on x = 0 by a 0.1 ms velocity pulse of 0.5 m/s peak; the far end is free
mesh = box_mesh(1.0, 0.05, 0.05, 20, 1, 1)
c = np.sqrt(200e9 / 7800.0)                                  # bar wave speed, m/s
tau = 0.5 / c
pulse = lambda t: 0.5 * np.sin(np.pi * t / tau) ** 4 if t <= tau else 0.0
struck = [int(k) for k in np.flatnonzero(mesh.nodes[:, 0] == 0.0)]
velocity = {(k, 0): pulse for k in struck}
velocity.update({(k, j): 0.0 for k in struck for j in (1, 2)})
result = solve_explicit_dynamics_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.0, mass_density=7800.0,
                                    time=np.linspace(0.0, 1.8 / c, 91), prescribed_velocity=velocity)
far = np.flatnonzero(mesh.nodes[:, 0] == 1.0)
print(f"steps {result.step_count}, peak far-end velocity {result.velocity[:, far, 0].max():.3f} m/s "
      f"(2 x 0.5 m/s for a free end), energy balance {abs(result.energy_balance_error).max():.2e} J")
```

It prints `steps 90, peak far-end velocity 0.955 m/s (2 x 0.5 m/s for a free end), energy balance
3.37e-03 J`. On this coarse 20-cell mesh the reflected peak is 4.5 % low; the C1 ladder below reaches
0.02 % at 160 cells.

## Scheme

- **Total Lagrangian, linear tetrahedra.** A `Mesh3D` gives P1 tetrahedra with one integration point. With
  `F = I + grad_X u`, the internal force is `f_int = sum_e V_e B_e^T P(F_e)`, with the first Piola stress
  `P` of the chosen model.
- **Lumped mass.** The row sum of the consistent mass, `rho V_e / 4` per element node, so `M` is diagonal and
  the update needs no solve.
- **Central difference (velocity Verlet).**

      v_(n+1/2) = v_n + dt/2 M^-1 (f_ext(t_n) - f_int(u_n))
      u_(n+1)   = u_n + dt v_(n+1/2)
      v_(n+1)   = v_(n+1/2) + dt/2 M^-1 (f_ext(t_(n+1)) - f_int(u_(n+1)))

  It is second order and symplectic: undamped, its energy error stays bounded and does not drift.
- **Damping.** `mass_proportional_damping_coefficient` alpha (1/s) adds `-alpha M v` on the free components,
  centred in time in each half-step: `(1 + alpha dt/4) v' = (1 - alpha dt/4) v + dt/2 M^-1 r`. alpha = 0
  gives the undamped scheme exactly.
- **Prescribed motion.** `prescribed_velocity` sets the half-step and end-of-step velocities from its history.
  `prescribed_displacement` sets `u_(n+1)`; its velocity is the central difference
  `(d(t + dt/2) - d(t - dt/2)) / dt` of its history (second order), one-sided and second order at the first and
  the last output time, so the history is only evaluated inside [time[0], time[-1]].
- **Mesh.** Every node must belong to a tetrahedron; a node without one would have no mass and is refused.
- **Loads.** `body_force_density` (N/m^3 of reference volume) and `traction` (`{exterior tag: Pa of reference
  area}`) are vectors or callables `field(points (P, 3), t)` of the reference node positions and time. They
  are dead loads, lumped like the mass: V/4 per element node and A/3 per face node.
- **Reactions.** `reaction_force` is `M a - (f_ext - f_int)` on the prescribed components, from the last
  half-step.

## Stable step

The central difference is stable for `dt <= 2 / omega_max`, with `omega_max^2` the largest eigenvalue of
`M^-1 K_t`, `K_t` the tangent of the current state. The step is bounded element by element:

    omega_e^2 = (4 / rho_e) lambda_max((I ⊗ G_e^(1/2)) A_e (I ⊗ G_e^(1/2))),    G_e = sum_a g_a g_a^T,

with `A_e = dP/dF` at the element's `F` and `g_a` the shape-function gradients. It is exact for the
one-point P1 element (`K_e = V B^T A B` and `B B^T = I ⊗ G_e`), so it includes the geometric stiffness of a
stretched or compressed element. The element bound is an upper bound of the global `omega_max^2`, so
`dt_est = 2 / sqrt(max_e omega_e^2)` is never above the true limit (C5-c).

- `time_step=None` (the default) uses `safety_factor * dt_est`, with `safety_factor = 0.9`, and re-estimates
  every `ESTIMATE_INTERVAL = 20` steps and at each output time that a step lands on.
- **The step never increases within a run** (see [Step changes and output times](#step-changes-and-output-times)).
  It starts as the largest step under that limit that divides the median output interval, and falls when a
  re-estimate falls below it.
- If a re-estimate falls below the step used since the last check, the run returns to that checked state
  and continues with the new estimate; after `ROLLBACK_LIMIT = 8` returns in a row it stops.
- A fixed `time_step` above the initial estimate is refused; above a later estimate it stops the run.
- An element with `det F <= 0` stops the run.

Both stops raise `ExplicitDynamicsError`. Its `result` holds the outputs reached and, last, the last valid
state; `element` is the inverted tetrahedron, or None.

## Step changes and output times

A step that changes back and forth is unstable at any size. This was found after the first judged attempt, as
post hoc work. For one mode with `h = omega dt`, two central-difference steps give

    trace(M(h2) M(h1)) + 2 = (h1^2 + h1 h2 - 4)(h2^2 + h1 h2 - 4) / 4.

- Steps of `r = dt / dt_true` that alternate in pairs stay bounded for every pair only while `r <= 1/sqrt(2)`.
  The default reaches 0.76 on the C5 bar.
- Longer repeated patterns are worse. Take k equal steps followed by one to three shorter ones, the shape of
  landing on output times. Some mode grows by up to 1.017 per repeat with every step at most 0.2 `dt_true`,
  and by up to 1.24 at 0.6.
- On the C2 bar, output intervals that alternate 1.05 and 2.95 times the step gave steps of 0.525, 0.525, 0.983,
  0.983 and 0.983 times the step. Over 300 pairs that grew K + W 2.06e6 times. C1 to C8 all use uniform output
  lists, so none of them could see it; the rule below is registered after the fact, with this case bounded at
  1.01 (`test_unequal_output_intervals_keep_the_step_stable`).
- A soft bar in a large axial vibration (30 % strain) has an estimate that rises and falls with the strain. A
  step that followed it grew K + W 1.215 times in 60 periods.

The steps therefore follow these rules:

1. **The step never increases.** When a re-estimate falls below it, the step becomes the largest step under the
   new limit that divides the next output interval. That transition is a single change, not a repeated one.
2. **Intervals that are a whole number of steps are landed on.** Uniform output lists, and lists whose intervals
   are whole multiples of the step, take one constant step and land exactly on every output. Against the version
   before these rules, reduced runs of the C1 to C6 and C13 setups (n = 20 to 40) are bit-identical. A run
   differs only where the estimate rises enough that the old step would have grown; the judged reruns are
   compared under [Validation](#validation).
3. **Other outputs are interpolated.** After the first output interval that is not a whole number of steps, the
   run keeps its step. Each output that falls between two steps is a cubic Hermite interpolation of the two
   states, `interpolated` is True for it, and it is not a state of the integrator (see [Result](#result)). The
   interpolation is fourth order in the step for u and third order for v. Prescribed displacements and
   velocities take their histories at the output time.
4. **The last output is always landed on.** Equal steps no larger than the step bring the run to `time[-1]`, so
   no history is evaluated after it.

**What happens in two common cases:**

- **An output gap shorter than the step** (for example two output times 0.3 steps apart). The step is not
  shortened. Both outputs are interpolated, and so are all later outputs except the last.
- **A prescribed history that jumps.** A displacement that jumps by d between two steps moves the node by d in one
  step. Its velocity at the step ends is a difference across the jump, about d/dt, so the reaction force and
  the external work show a spike that depends on the step. A prescribed velocity that jumps is an impact: the
  node changes velocity within one half-step, and the reaction is about M Δv / (dt/2). Both are resolved by the
  scheme but not converged in dt. Spread a jump over several steps (a ramp of a few dt_est) when the response
  near it matters.

## Result

`ExplicitDynamics3DResult` holds, at each output time (S outputs, N nodes):

- `time` (S,) s; `displacement` and `velocity` (S, N, 3), m and m/s; `reaction_force` (S, N, 3) N;
- `kinetic_energy`, `strain_energy`, `external_work` (loads and reactions, trapezoidal in time),
  `dissipated_energy` and `energy_balance_error = K + W - W_ext + D - (K + W)(t_0)`, all (S,) J;
- `linear_momentum` (S, 3) kg m/s, `angular_momentum` (S, 3) kg m^2/s about the origin, `impulse` (S, 3) N s
  of the applied and reaction forces;
- `stable_time_step` and `time_step` (S,) s; `step_count` and `rollback_count`;
- `interpolated` (S,) bool: True where the output falls between two steps.

**Interpolated outputs are post-processed states, not states of the integrator.**
- **From the interpolated state:** displacement, velocity, kinetic and strain energy, and momenta.
- **Interpolated linearly between the two bracketing steps:** `external_work`, `dissipated_energy`, `impulse`,
  `reaction_force` and `energy_balance_error`.

So `energy_balance_error` at an interpolated output lies between two of the integrator's own values, and its
largest value over the outputs never exceeds the largest over the steps.

The arrays are read-only. Units are SI throughout; text quantities and JAX or PyTorch values are refused.

**strain_energy at small strain.** W carries a relative rounding error of about 1e-16/eps^2 at a strain eps
(see [Limits](#limits)): about 1e-4 at eps = 1e-6 and 1e-2 at eps = 1e-7. In a wave or vibration problem at such
strains, `strain_energy` and `energy_balance_error` can look wrong while the motion is right; the forces,
displacements and velocities are not affected. Judge the energy at strains of about 1e-4 or more.

## Validation

The criteria were registered before the code; an amendment, written before the judged runs, changed the
C1 pulse, the C3 end time and time-ladder mesh, the meaning of "bounded" and "grows" in C5, the C5-d check,
the C6 window and the C7-c run, and added C12 and C13. Probes run during development are disclosed with it.
Test: `tests/galerkin/test_explicit_dynamics3d.py` (cases in `tests/galerkin/explicit_dynamics_cases.py`);
C12 is `tests/galerkin/test_crosscheck_skfem_explicit_dynamics3d.py`. Measured with one OpenBLAS thread.

| | Check | Criterion | Measured |
|---|---|---|---|
| C1 | steel bar 1 × 0.05 × 0.05 m (ν = 0), velocity pulse V0 sin⁴(πt/τ) on x = 0, τ = 0.5 L/c, V0 = 0.5 m/s, against d'Alembert to 1.8 L/c; n × n/20 × n/20 cells | a: rel ≤ 2e-2 at n = 160 (free end); b: order ≥ 1.8 on 80 → 160; c: end velocity 2V0 within 2 %; d: fixed-end stress 2ρcV0 within 2 %; e: mid-bar peak time within 1 % | a: 0.109, 0.032, 8.7e-3 (n = 40, 80, 160); b: 1.78, 1.87; c: 0.99983 (face spread 0.9 %); d: 0.99925; e: 3.3e-4 |
| C2 | the bar held on x = 0, first-mode initial velocity, 20 periods, n = 80 | a: frequency against the discrete eigenfrequency ≤ 1e-3; b: against c/(4L) ≤ 5e-3; c: five discrete modes against exact ≤ 2e-2 | a: 3.4e-6; b: 1.3e-5; c: ≤ 1.3e-3 |
| C3 | manufactured finite-strain motion of a unit cube (rotation 0.3 sin ωt plus 0.15 sin ωt g(X), \|F − I\| to 0.5), all faces prescribed, to 1.25 periods | a: space order ≥ 1.8 (n = 4, 8, 16); b: time order ≥ 1.9 (n = 8, against Δt₀/16); c: no inversion and energy ≤ 1e-3 at n = 16 | a: l2 8.4e-3, 2.0e-3, 5.1e-4, orders 2.07, 1.97; b: orders 2.01, 2.08 (steps from the smallest estimate along the motion, post hoc, below); c: no inversion, energy 2.4e-7 |
| C4 | a free 0.2 m cube spinning at 1 % of the shear speed, 10 revolutions | a: angular momentum ≤ 1e-10, linear ≤ 1e-12; b: strain energy ≤ 1e-4 K0; c: \|K + W − K0\| ≤ 1e-4 K0 | a: 2.6e-14, 1.9e-15; b: 2.0e-5; c: 1.5e-7 |
| C5 | bar n = 40, cube n = 4 and the cube with nodes perturbed by 0.2 h; Δt_true = 2/√λmax(K, M) by eigsh | a: 5000 steps at 0.99 Δt_true: the linear conserved energy rises ≤ 1e-4; at 1.01 Δt_true the run grows; b: damped (α = 0.1 ω) does not rise; c: Δt_est ≤ Δt_true, and ≥ 0.5 Δt_true on the regular meshes; d: element bound against the finite-difference tangent ≤ 1e-6; e: a compressed cube rolls back and completes | a: rise ≤ 1.3e-6 on all three; every 1.01 run stops with an inverted element; b: rise 0; c: ratios 0.849, 0.730 and 0.396 (perturbed, reported); d: 3.3e-11; e: 1 return, completes |
| C6 | the bar held on x = 0 with a 1e3 Pa transverse traction step on x = L, ν = 0.3, to 12 ms, against `solve_structural_transient_3d` (consistent mass, Newmark, Δt_est/2) | tip history rel ≤ 3e-2 at n = 80, and smaller than at n = 40 | 4.3e-4 (n = 80), 2.4e-3 (n = 40) |
| C7 | bookkeeping | a: energy_balance_error ≤ 1e-3 (C1 n = 160, C3 n = 16) and ≤ 1e-4 (C4) of max(K + W + \|W_ext\|); b: momentum change against impulse ≤ 1e-9; c: 200 periods of C2 at n = 20, energy drift ≤ 1e-4 | a: 3.5e-5, 2.4e-7, 1.5e-7; b: 4.7e-14; c: 1.7e-8 |
| C8 | stops and refusals | an impact at 0.3 c_d inverts an element and raises with the last valid state; ν > 0.45, ν ≤ −1, a step above Δt_est, text and live inputs, a component both prescribed, non-increasing times, safety_factor outside (0, 1] are refused | all as registered |
| C9 | six defects injected into a copy, and a seventh added after the first judged attempt | each named criterion fails | all seven caught (below) |
| C10 | two runs; OpenBLAS kernels | bit-identical; C1, C3, C5 hold under Haswell and SkylakeX | bit-identical; the C1, C3 and C5 tests and the non-slow tests pass under both kernels |
| C11 | cost | non-slow tests ≤ 60 s; slow ladders ≤ 20 min in total; one step at 10⁵ tetrahedra ≤ 0.5 s | non-slow 13 s; one step 0.34 s at 105,456 tetrahedra; slow: **registered, not met**, 43.5 min of process time; post hoc, after the speed-up, 25.1 min and 0.14 s (below) |
| C12 | scikit-fem 12.0.2 internal force (its own Neo-Hookean form) and mass, the test's own leapfrog; box 1 × 0.2 × 0.2 at 15 × 3 × 3, 400 steps, tip moving 0.29 m, shear to 0.64 | displacement histories ≤ 1e-12 of the peak | 1.0e-14 |
| C13 | Mooney–Rivlin (c01 fraction 0.3) and Ogden ((1, 1.3), (0.2, 5), (−0.05, −2)) | a: force against the energy's finite difference ≤ 1e-7; b: tangent check ≤ 1e-6; c: one revolution of the C4 spin at n = 2: angular momentum ≤ 1e-10, energy ≤ 1e-4 | MR a 1.6e-10, b 3.7e-11, c 4.8e-14, 5.8e-7; OG 2.1e-10, 6.3e-11, 3.0e-14, 5.8e-7 |

**C3, a post hoc change to the steps.** The registration set Δt₀ = 0.8 Δt_est on the time ladder and
Δt = 0.5 Δt_est on the space ladder, without saying in which state. Taken at the undeformed start, the fixed
step of the time ladder at n = 4 exceeded the estimate of the deformed body later in the run, and the solver stopped it
as C8 requires: the body stiffens as it deforms, and the smallest estimate along the exact motion is 0.79 (n = 4)
and 0.77 (n = 8) of the initial one. Both ladders now take the smallest estimate over 101 states of the exact
motion. The judged C3 run used this choice; it was made after the injection runs had hit the stop, and is
labelled post hoc.

**C11, registered, not met.** The judged slow runs took 43.5 min of process time in total, against 20 min: C3
17.2 min (the space ladder at n = 16, 8.0 min, and the time ladder at n = 8, 7.4 min), C1 8.8 min (n = 160, 4.6
and 3.9 min), C6 with C7-c 8.7 min (n = 80, 5.2 min explicit and 2.9 min implicit) and C2, C4, C5, C12 and C13
8.5 min (C2 at n = 80, 6.1 min). In four processes they took 17.2 min of wall time. The registration's cost table
underestimated the steps per second: C1 at n = 160 was estimated at 1–2 min. The next action is to run the slow
cases in parallel processes, as here, or to move C3's time ladder to n = 4.

**C11 after the speed-up (post hoc).** The review asked for a faster force kernel and step estimate. They are
described under [Speed](#speed). With them, the single judged rerun took 25.1 min of process time against 20 min,
so C11 stays registered, not met. The groups took: C3 13.2 min (space ladder at n = 16, 5.0 min; time ladder at
n = 8, 7.3 min), C1 4.5 min, C6 with C7-c 4.3 min, and C2, C4, C5, C12 and C13 3.2 min. In four processes the
rerun took 13.2 min of wall time. One step at 105,456 tetrahedra took 0.14 s, with three other test processes
running on the 4-core machine.

**The rerun against the judged run (post hoc).** Every registered quantity moved by at most 2.2e-4 relative
(C7-c drift), and every verdict is unchanged. The other changes were:
- the C1 energies, by up to 9.2e-5;
- the C2 frequencies, by 3.8e-8;
- the C3 errors, by 1e-10;
- C6, by 5.0e-8.

Quantities at the rounding floor changed by their own size: momentum 4.7e-14 to 1.3e-14, angular momentum
2.6e-14 to 5.1e-14. The plain growth of K + W at 0.99 Δt_true in C5 (reported, not judged) went from 159–178
to 304–366. It differs between runs of the same code: eigsh starts from a random vector, so Δt_true and the step
change in the last bits, and near the critical step the peak of K + W follows that. The judged shadow-energy
rise stays at 2.4e-6 or less. Since the stage-1 review the C5 case starts eigsh from a fixed vector, and the
number repeats: 338.1, 311.4 and 305.4 on the bar, the cube and the perturbed cube.

**C6.** The two engines share the P1 discretisation, so the comparison measures the lumped mass and the
time scheme, not the spatial error. P1 tetrahedra are stiff in bending on these meshes: the peak tip
deflection is 7.8e-6 m at 8.5 ms at n = 40 and 1.24e-5 m at 11.4 ms at n = 80.

**The defect found in the first judged run.** The first version landed on each output time with one short
step after full ones. On C2 at n = 80 (50 outputs per period) that alternation of a short and a long step
pumped energy into the shortest modes: an element inverted after about 7 periods. Each output interval is now
divided into equal steps. `test_equal_steps_keep_dense_outputs_stable` (C2 at n = 40, 8 periods, 50 outputs
per period) fails on the old landing and passes now. The judged run was restarted after the fix, and the
earlier numbers were discarded. The [step rules](#step-changes-and-output-times), found after that attempt, replace
this fix: equal steps per interval removed the short landing step but not steps that change from one interval to
the next.

**C5, how the runs at 1.01 Δt_true end (reported, after the first judged attempt).** All three stop with an
inverted element: the bar at step 75, the cube at step 147 and the perturbed cube at step 90. Before the stop, the
amplitude of the top eigenvector grows by 1.3265857, 1.3265848 and 1.3265873 per step (fitted over steps 15 to 55),
against 1.3265844 for one mode of the scheme at Δt = 1.01 Δt_true. So the stop comes from the scheme's instability
and not from a wrong force. On the cube the growth saturates at finite strain from about step 70 until the stop.
Injection (g) passes C5: the step limit alone does not catch an unequal-step defect.

**Injections (C9).** Each was applied by hand to a copy of the module:

| Injected defect | Measure | Injected | Clean |
|---|---|---|---|
| (a) half the lumped mass | C1-e peak time (n = 40, fixed end); C2-b (n = 40) | −0.194; an element inverts | 5.9e-3; −5.1e-5 |
| (b) the second half-step with the force of the first | C3-b time ladder (n = 4 and 8), C7-a (C1 n = 40, C3 n = 8) | an element inverts in every run | order 1.97, 2.06 at n = 4 |
| (c) the estimate's tangent taken at F = I (no geometric stiffness) | C5-d | 0.336 | 3.3e-11 |
| (d) the traction sign reversed | C6 rel (n = 20) | 2.0 | 7.5e-3 |
| (e) the −μ ln J term left out of the stress | C3-a l2 at n = 4, 8 | 1.43e-2, 8.6e-3 (order 0.73) | 8.4e-3, 2.0e-3 |
| (f) the reaction work left out of W_ext | C7-a (C1 n = 40) | 1.0 | 5.9e-4 |
| (g) only the last step of each output interval shortened (the first version's landing; added after the first judged attempt) | C2 at n = 80 (the first judged attempt); the regression case (n = 40, 8 periods, 50 outputs per period) | an element inverts at 5.88 ms (about 7.4 periods); at 4.25 ms | 3.4e-6 (judged C2-a); 1.4e-5 |

## Contact with rigid surfaces

Stage 2 adds contact with prescribed rigid surfaces. Its criteria K1 to K13 were registered before the contact
code; amendments 1 and 2, written before the judged runs, changed the parts listed below.

```python
import numpy as np
from galerkin.explicit_dynamics3d import RigidPlane3D, solve_explicit_dynamics_3d
from galerkin.mesh3d import box_mesh

# the 1 m steel bar of the first example, thrown at 1 m/s against a rigid wall just in front of x = 0
mesh = box_mesh(1.0, 0.05, 0.05, 20, 1, 1)
c = np.sqrt(200e9 / 7800.0)
velocity = np.zeros((mesh.num_nodes, 3))
velocity[:, 0] = -1.0
wall = RigidPlane3D([-1e-6, 0.0, 0.0], [1.0, 0.0, 0.0])         # a point on the wall; the normal points into the bar
result = solve_explicit_dynamics_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.0, mass_density=7800.0,
                                    time=np.linspace(0.0, 3.0 / c, 151), initial_velocity=velocity,
                                    contact={"x0": wall})
force = result.contact_force[:, :, 0].sum(axis=1)                # N, the wall's total force on the bar
touching = result.time[force > 0]
print(f"contact from {touching[0] * c:.2f} to {touching[-1] * c:.2f} L/c, rebound "
      f"{result.linear_momentum[-1, 0] / (7800.0 * 0.05**2):.3f} m/s, "
      f"energy balance {abs(result.energy_balance_error).max():.1e} J")
```

It prints `contact from 0.02 to 2.02 L/c, rebound 0.962 m/s, energy balance 1.4e-02 J`: the exact contact time is
2 L/c and the exact rebound 1 m/s. The energy balance error is 1.4e-3 of the impact energy (9.75 J) on this coarse
20-cell bar.

### Surfaces and contact

- `RigidPlane3D(point, normal, *, displacement=None, friction_coefficient=0.0)`: a plane through `point` (m)
  whose `normal` points toward the body, gap `(x - p - d(t)) . n`.
- `RigidSphere3D(center, *, radius, displacement=None, friction_coefficient=0.0)`: a sphere the body stays
  outside of, gap `|x - c - d(t)| - R`.
- `displacement` translates the surface: None, a vector in m, or a callable `t -> (3,)` in m.
  `friction_coefficient` is Coulomb's mu.
- `contact={tag: surface or [surfaces]}` names exterior face tags. Every node of those faces is checked against
  every surface listed for its tag; one node can carry several (node, surface) pairs.
- **Refused:**
  - a starting state with any contact node inside a surface (the message names the nodes and the deepest
    penetration). A gap below zero by no more than 64 eps times the size of the coordinates is rounding, as for a
    face placed exactly on a rotated plane, and is taken as contact;
  - a contact node whose three components are all prescribed;
  - unknown or empty tags;
  - zero or non-finite normals;
  - radius ≤ 0;
  - mu < 0;
  - `contact_penalty_factor` ≤ 0;
  - text and live inputs.

- **Warned:**
  - `ContactStepWarning`: `contact_penalty_factor` above 100 (`CONTACT_PENALTY_WARNING`), which shrinks the step by
    about √κ under the step cap, and a surface that moves farther in one step than the shortest edge of its contact
    faces, which can pass nodes without a force (warned once, with the time).

  A node with one or two prescribed components (a symmetry plane) is allowed; the contact force on those
  components goes into their reaction. A node that reaches the centre of a sphere stops the run.

### Formulation

- **Penalty.** Each pair carries a normal spring `k = kappa m_a omega_0^2`:
  - `m_a` is the node's lumped mass;
  - `omega_0^2` is the stage-1 element bound at the initial state;
  - `kappa` is `contact_penalty_factor` (default 1).

  The normal force is `k max(-g, 0) n`, never tensile. The penetration under a contact stress sigma is of order
  `(sigma/E) h / kappa`; in K1 it is 1.2 (V/c) h.
- **Choosing and checking κ.** The penalty makes the contact compliant. A contact force or stress comes out too
  low by about the penetration (`-minimum_gap`) over the displacement that drives the contact (the imposed motion
  or the indentation).
  - Check that ratio after a run. If it is above the accuracy you need, double κ and compare the support reaction
    (`reaction_force`) or a time average, not the instantaneous contact force: the face nodes chatter, so the
    contact force at one output can be far off. In a review case at κ = 1, 2 and 4 the reactions were 22.44, 22.71
    and 22.78 N, the contact forces at the same output 22.39, 22.68 and 18.07 N.
  - Each doubling about halves the force error. The stable step falls by up to √2 per doubling once the penalty
    dominates the bound: K13 takes 60, 70 and 90 steps at κ = 1, 2 and 4.
  - In the 30 % compression of K13, the default κ = 1 leaves the force 9 % low (below, after K13).
- **Coulomb friction.** A stick spring of the same stiffness holds the tangential force. Each step, the last stick
  force is projected on the new tangent plane and loaded by the relative tangential increment. When the trial
  force exceeds `mu |f_N|`, it is returned to the cone.
- **Friction dissipation.** It is the work of the tangential forces on the relative motion, trapezoidal in the step
  as the integrator applies them, less the change of the stick energy `|f_t|^2 / (2k)`. It is 0 while sticking and
  `mu f_N |slide|` in steady sliding. It also counts the stick energy that a separating pair releases and the energy
  that the projection drops on a curved surface (amendment 2: the registered `mu f_N x slip` closed the balance only
  for a constant f_N).
- **Stable step.** With `p_a` pairs on node a, the contact springs add at most `p_a k I`, so by Weyl's inequality

      omega_max^2 <= max_e omega_e^2 + kappa omega_0^2 max_a p_a.

  The estimate always includes this term, so a node that comes into contact never invalidates the current step.
- **Contact step cap.** While contact is declared, the step is also capped so that `omega_c dt <= contact_step_limit`
  (default 0.5), with `omega_c^2 = kappa omega_0^2 max_a p_a`, the contact term of the bound above. This is a
  second, named limit beside the stable-step bound; `contact_step_limited` and `contact_step_product` record which
  limit set each step and its `omega_c dt`.
  - **Why.** Velocity Verlet makes energy each time a one-sided penalty spring opens or closes. It does so at
    every step size, and the amount increases steeply with `omega_c dt`. For one mass bouncing on such a spring,
    averaged over the entry phase, the gain is +5e-4 per bounce at 0.5, +1.5 % at 0.9, +6.6 % at 1.27 and +107 %
    at 1.8. Without the cap, the default κ = 1 sits at `omega_c dt` = 1.19 to 1.27.
  - An unstructured face whose nodes chatter adds these gains up. On a free steel bar thrown at a wall (25 and
    12.5 mm unstructured meshes) the energy error was 6.4e-2 and 1.2e-1 to 1.5e-1 of the kinetic energy. The extra
    energy went into spurious high-frequency ringing, up to 7 % of the kinetic energy against 1 % converged, and
    the rebound rose by up to 1.6 %. The energy was really made, not miscounted.
  - **What the cap does.** It reduces this error; it is not a stability threshold. The value 0.5 is chosen, and
    it is supported by the two checks registered with it:
    - the bar gives 3.0e-4 to 3.8e-4 at 301 and 601 outputs, with dt/dt_est = 0.32 to 0.34 against 0.84 to 0.86
      before;
    - the one-mass test.

    The energy balance still has to be read after a run: the cap makes the error small, not zero.
  - **Cost.** By default, 2 to 2.7 times the steps on those bars, and 1.5 to 2.5 times in the contact cases below.
  - **Turning it off.** `contact_step_limit=None` removes the cap. That is safe when the contact face does not
    chatter, for example a single smooth indentation (K2: 2.9e-8 without the cap). Check it by comparing
    `energy_balance_error` with and without the cap.
  - A fixed `time_step` above the cap is refused.
- **Energy.** `energy_balance_error = K + W + E_c - W_ext - W_s + D + D_f - (K + W + E_c)(t0)`, where:
  - `E_c = contact_energy` is the normal and stick spring energy;
  - `W_s = rigid_surface_work` is the work of the moving surfaces on the body, the pair forces along the surface
    increments;
  - `D_f = frictional_dissipated_energy`.

  `contact_force` (S, N, 3) N holds the nodal contact forces. `minimum_gap` (S,) m is the smallest gap over the
  contact nodes; it is negative while a node penetrates, and NaN without contact.
- **Interpolated outputs.** `contact_force` and the energies are linear between the two steps. `minimum_gap` comes
  from the interpolated positions.
- **Without `contact`.** The run is bit for bit the stage-1 run: C1 to C5 and C13 at reduced size against the batch
  head 616f35a9.

### Validation of contact

Measured with one OpenBLAS thread. Tests:
- `tests/galerkin/test_explicit_dynamics3d_contact.py` (fast);
- `tests/galerkin/test_explicit_dynamics3d_contact_ladders.py` and `test_explicit_dynamics3d_contact_hertz.py` (slow);
- cases in `tests/galerkin/explicit_contact_cases.py`.

The finest K1 run (n = 160) and the finest K2 run (h_min = a/12) are not in the suite, so that its three contact
files take at most 15 minutes. They were run by hand, one JSON line each:
`OPENBLAS_NUM_THREADS=1 python studies/explicit_contact3d_unmet.py k1` (about 7 minutes) and `... k2` (about
17 minutes). On the coarser meshes, the suite asserts K2's forces against their own judged values, as regression
bounds.

| | Check | Criterion | Measured (judged) | Default contact step cap, measured after the judgement |
|---|---|---|---|---|
| K1 | the C1 bar at −1 m/s against a fixed wall 1 µm in front of x = 0, n = 40, 80, 160 | a: contact time within 1.5 % of 2L/c, decreasing with n; b: contact stress ρcV within 2 %; c: rebound V within 1 %; d: strain energy after release ≤ 1 %; e: energy balance ≤ 1e-3 of ½MV² | a: +2.0, +1.25, +0.75 %; b: 1.0010; c: 0.9930; d: **registered, not met**, 1.30 %; e: **registered, not met**, 1.8e-3, 2.5e-3, 4.7e-3 | a: +2.25, +1.0, +0.5 %; b: 0.9956; c: 0.9921; d: 1.19 %; e: 5.6e-4, **1.5e-3**, 2.3e-4 |
| K2 | Hertz: a rigid sphere R = 0.1 m pressed to δ = 2.5e-4 m into a graded quarter block (E = 1e6 Pa, ν = 0.3) at h_min = a/3, a/6, a/12 | a: force at δ/2 and δ within 5 % on the finest mesh; b: decreasing with refinement; d: energy ≤ 2e-3 of W_s | a: **registered, not met**, +11.7 % and +10.5 % on the finest mesh; b: +29.6, +20.1, +11.7 % (δ/2) and +15.2, +11.4, +10.5 % (δ), decreasing; c (reported): contact radius 1.10, 0.78, 0.95 a; d: 2.9e-8 | a: +12.0 % and +10.3 % on the finest mesh; b: decreasing; d: 2.8e-9; the finest takes 40 min against 15 |
| K3 | K1 at n = 80 | no tensile normal force, none where g ≥ 0, none after release | 0 exactly in all three | 0 exactly in all three |
| K4 | a block 0.1 × 0.1 × 0.05 m (E = 1e7 Pa) sliding at 1 m/s on a plane, μ = 0.3, gravity ramped over 0.05 s | a: stop time and distance within 1 %; b: D_f within 1 % of ½mv₀²; c: energy ≤ 1e-3; d: drift after the stop ≤ 1e-3 | a: **registered, not met**, +14.5 %, +1.45 %; b: +0.42 %; c: **registered, not met**, 4.2e-3; d: 7.9e-5 | a: +10.1 %, +0.89 %; b: +0.004 %; c: 1.3e-4; d: 4.5e-5 |
| K5 | the block on an incline, μ = 0.3 | a: stick at tan θ = 0.2, slide ≤ 1e-3 of its size; b: slip at tan θ = 0.5, acceleration within 1 % | a: 5.6e-6; b: **registered, not met**, +1.40 % | a: 5.6e-6; b: +0.71 % |
| K6 | a plane at x = 0 driving the C1 pulse into the bar, n = 80 | a: rel against d'Alembert ≤ 1.2 × the stage-1 C1 value (0.0316); b: W_s within 2 % of the stage-1 work; c: energy ≤ 1e-3 | a: **registered, not met**, 0.0480 (1.52 ×); b: −0.05 %; c: 1.9e-4 | a: 0.0490; b: −0.04 %; c: 4.7e-5 |
| K7 | the C5 bar and cube pressed onto a plane (all contact nodes closed) | a: Δt_est ≤ Δt_true of (K + C, M), ≥ 0.5 Δt_true; b: at 0.99 Δt_true the conserved energy rises ≤ 1e-4; at 1.01, as replaced post hoc (below), the top mode grows within 10 % of the scheme's rate over at least one decade with every contact node closed; c: Weyl's bound with two planes on a node | a: 0.880, 0.824; b: rise 9.1e-6, 5.3e-8, every contact node closed; 1.01: the bar 1.32713 per step against 1.32658 (rate +0.15 %) over 1.4 decades; the cube **registered, not met**: its contact nodes stay closed for 47 steps only, and the stated fit window is empty; c: 0.822, 0.838 | unchanged (fixed steps; the estimate does not include the cap) |
| K8 | refusals and stops | refused or stopped as listed above | all | as judged |
| K9 | eight injected defects | each named criterion fails | all eight caught (below) | not rerun |
| K10 | determinism; no contact | bit-identical repeats; stage 1 unchanged | both | runs without contact are unchanged (the cap is infinite there) |
| K11 | cost | see below | non-slow contact tests 4 s; slow: **registered, not met**, about 33 min of process time against 20 min; K2 finest 17.1 min against 12; post hoc, with the finest K1 and K2 runs moved to a study, the three files take 8.4 min | the three contact files take about 10 min with the cap (fast tests 4 s, ladders 397 s, Hertz 200 s) |
| K12 | the block at rest on a plane moving along x at 0.5 m/s, μ = 0.3 | a: time to reach the plane's speed and relative slide within 1 %; b: D_f within 1 % of ½mV_p²; c: W_s within 1 % of mV_p²; d: energy ≤ 1e-3; e: velocity after sticking within 1e-3 | a: **registered, not met**, +20.6 %, +1.44 %; b: +0.33 %; c: −1.9e-5; d: **registered, not met**, 3.3e-3; e: 5.5e-4 | a: +14.5 %, +1.06 %; b: −0.003 %; c: +4.6e-5; d: 5.9e-5; e: 5.2e-4 |
| K13 | a sticking cube compressed fast enough to roll back (κ = 0.5) | rollback ≥ 1; energy ≤ 1e-3 | 1 rollback; 1.1e-4; reported (below): the final contact force within 0.5 % of a run without rollback | the case runs without the cap, as judged; with the default cap: 0 rollbacks, energy 2.2e-5, contact force +1.0 % |

**K7-b at 1.01 Δt_true, post hoc.** The registered "the run grows" was replaced after the judged runs by a growth
rate: while every contact node is closed, the top mode of the pencil (K + C, M) must grow within 10 % of the rate
of the central-difference map, 1.32658 per step at 1.01 Δt_true for both bodies.
- The run starts at rest, without the random initial velocity of the judged run, so that the mode grows from
  the push alone. The mode is the projection of each step's velocity on the top eigenvector.
- The fit window was stated before the run: the steps with every contact node closed, between 1e3 times the first
  value and 1e-3 times the value at the first opening, at least one decade.
- The bar: 1.32713 per step (rate +0.15 %) over 1.4 decades in 12 steps. Its contact nodes open after 73 steps.
- The cube: its contact nodes open after 47 steps, a growth of 5.8 decades. The window needs seven (six for its
  margins, one to fit), so it is empty. Fitted over the second half of those steps instead (reported, not judged): 1.32716 per step (+0.15 %)
  over 3.0 decades.
- At 0.99 Δt_true, every contact node stays closed at every output after the push.

**K13, what a rollback costs (reported, post hoc).** The final total contact force and the reaction on the
compressed face (z), against runs at a fixed step just below the smallest step of the adaptive run, which do not
roll back:
- κ = 0.5: −0.48 % and −0.43 %.
- κ = 0.1: −0.03 % and +1.03 %. This run also rolls back once, unlike what was expected when the comparison was
  set.
- κ = 0.5 against κ = 0.1 without rollback: +41 % and +31 %. That difference comes from the penalty, not from the
  rollback.

**The contact force and κ (reported, post hoc).** In K13 the contact force rises steadily with the compression. It
does not oscillate, so its peak is its final value. The time average is the impulse over the run time:

| κ | Largest penetration | Final (= peak) force | Time-averaged force | Steps |
|---|---|---|---|---|
| 0.1 | 0.131 m | 258 kN | 131 kN | 46 |
| 0.5 | 0.048 m | 365 kN | 175 kN | 51 |
| 1 (default) | 0.027 m | 390 kN | 184 kN | 60 |
| 2 | 0.015 m | 409 kN | 189 kN | 70 |
| 4 | 0.008 m | 419 kN | 192 kN | 90 |

- The force converges at first order in 1/κ: each doubling about halves the change. Extrapolated from κ = 2 and
  4, the final force is 429 kN and the average 195 kN.
- At the default κ = 1 the final force is 9.1 % low and the average 5.6 % low. The final error is about the
  penetration over the imposed compression: 0.027/0.3 = 9 %.
- K13 compresses the cube by 30 % at 0.05 c_d, so its contact stress is far above K1's, where the penetration stays
  below 2.4e-4 h. In K2 the explicit force agrees with the static mortar solution within 0.3 points, so the
  penalty has no visible effect there.

**After the judgement: the default contact step cap (post hoc).** The last column was measured after the
judgement, with the default `contact_step_limit` of 0.5; the judged column stays the record.
- K4-c, K5-b and K12-d are in the register, as judged before the cap. With the default contact step cap they measure 1.3e-4,
  +0.71 % and 5.9e-5, within their bounds.
- K1-e at n = 80 stays above its bound (1.5e-3).
- The K2 and K13 cases run without the cap, the configuration they were judged in. K2 does not chatter
  (2.9e-8 without the cap), and K13 exists to roll back, which the cap prevents there. Their default-cap numbers
  are in the last column. A separate fast test checks a rollback with the cap on.

**K1-d and K1-e, measured.**
- K1-d: the strain energy left after release falls slowly with the mesh (2.6, 1.8, 1.3 %), as the P1 stress step
  rings.
- K1-e: the energy error grows during contact and stays flat after release. At n = 80 it goes from 0.8e-3 at the
  impact to 2.3e-3 at 1.9 L/c.
- The end-face nodes chatter in and out of contact at the penalty frequency. At n = 40, six of the nine face nodes
  open and close 63 to 89 times during the 408 steps of contact, closed 47 to 82 % of the time; the other three
  stay closed. Between outputs the contact energy therefore jumps by orders of magnitude (for example 7e-3, 4e-6 and
  5.5e-3 of ½MV²).
- With κ fixed, that frequency follows the element frequency, so each onset or release costs about as much energy
  as the node's own kinetic energy. A finer mesh has more of these events per unit of time. This is consistent with
  the growth of K1-e with n, but it is not yet a measured cause.

**K2-a, measured, and its cause (post hoc).**
- The force is too high by 11.7 % at δ/2 and 10.5 % at δ on the finest mesh (h_min = a/12, 82,944 tetrahedra). The
  error falls with refinement, but at δ it is levelling off: 15.2, 11.4 and 10.5 %.
- **The explicit part is not the source.** On the same meshes, `galerkin.contact3d` solves the same sphere and block
  quasi-statically with linear elasticity (mortar, active set). The sphere is a height field with 0.1 mm spacing.
  - At δ/2: +31.6, +13.0 and +11.6 %. At δ: +29.9, +20.4 and +10.2 %.
  - On the finest mesh this is within 0.3 points of the explicit run. So the dynamics, the nodal penalty and the
    Neo-Hookean law do not cause the error.
  - On the coarser meshes, both answers depend mostly on which nodes carry the contact.
- **The finite block gives about half: +4.6 % at δ.**
  - The estimate: a layer of thickness h bonded to a rigid base raises the Hertz force by about 1 + 0.88χ + 0.78χ²,
    with χ = a/h. The bonded-case coefficients of Dimitriadis et al. (2002) for ν = 0.5 are 1.133 and 1.283; that
    is the only sourced statement. The ν = 0.3 coefficients are our own evaluation of the recalled
    Poisson-ratio form, which reproduces the ν = 0.5 values.
  - At L = 20a (χ = 0.05) the estimate is +4.6 % at δ and +3.2 % at δ/2; at 2L it is +2.3 and +1.6 %.
  - The measurement: a block of 2L with 36 cells instead of 24 keeps the same grading power, so the nodes near the
    contact barely move. On it the static force falls by 2.3 points at δ and 1.9 at δ/2, against 2.3 and 1.6 from
    the estimate (+7.9 % and +9.7 %).
  - The explicit run on a 2L block at h_min = a/3 (18 cells) falls by 5.1 and 0.5 points. At that resolution the
    contact nodes dominate.
- **The rest, about 6 points, is the mesh.** On the finest mesh, removing the finite-block estimate leaves about
  +6 % at δ and +8 % at δ/2. That comes from P1 tetrahedra resolving the contact patch with h_min = a/12.
- **What a 5 % force needs.** The block alone cannot give it. A block of 20a already adds 4.6 %, and the mesh error
  is larger than the block's. A 5 % force needs a block of at least 40a (+2.3 %) and a contact mesh finer than
  h_min = a/12.
- The energy balance closes to 3e-8 of the surface work.
- The checks are in `studies/explicit_contact3d_unmet.py` (`static`, about 30 minutes; `block`, about 5 minutes).

**K6-a, measured.** Through the penalty compliance, the moving plane transmits the pulse as a slightly smoothed
version of the prescribed one: rel 0.149 at n = 40 and 0.048 at n = 80, against 0.109 and 0.032 for the prescribed
velocity.

**Frictional sliding (K4, K5-b, K12), post hoc.** Steady Coulomb sliding of the elastic block is dynamically
unstable in this model, and the integrator is not the cause.
- The total normal force swings ever more widely, until the block loses contact. On the K4 mesh the swing (peak to
  peak over mg in 25 ms windows) stays at 0.004 with μ = 0. It grows from 0.015 to 0.48 with μ = 0.1, and reaches
  2.3 to 5.6 with μ = 0.3.
- None of these changes it: half the step (2.4 to 2.6), a quarter of the penalty (1.3 to 2.1), or viscous damping
  of the normal contact (an experiment, not kept: 1.2 to 2.4).
- Linearised steady sliding of the block at 4 × 4 × 2 cells (A = K + C, with the nonsymmetric Coulomb coupling
  C_xz = −μk) gives these growth rates:
  - 8.37 1/s continuous and 8.89 1/s for the central-difference map, at 1.63 kHz, with μ = 0.1;
  - 138 1/s at 422 Hz with μ = 0.3;
  - rounding level for μ ≤ 0.01: on this mesh growth starts near μ = 0.017.
- **The first test, stated in advance, missed.** On the same mesh at μ = 0.1, the swing of the total normal
  force grows at 7.90 1/s with a floor of 0.02 mg (11 % low) and 7.32 1/s with a floor of 0.01 mg (18 % low),
  against 8.89 1/s. So the 10 % agreement is not met by that measure. The swing mixes many modes and the
  windows' floor, so it does not isolate the growing mode.
- **Two cases stated before they were run (post hoc): registered, not met.** The cases are (A) 8 × 8 × 4 cells
  at μ = 0.1, predicted 47.53 1/s, and (B) 4 × 4 × 2 cells at μ = 0.3, predicted 138.83 1/s. The measure stated
  before the runs was the projection of the state on the left eigenvector of the fastest mode. It gave no fit
  window in either case, because the forced response to gravity dominates it until the first node opens.
  - The pre-stated measures did not confirm it. A measure completed after the first run agrees with the linear
    theory within 0.2 % in both cases.
  - That measure subtracts the forced part, the exact particular solution of the projected equation for the cubic
    gravity ramp. It fits from 10 times the window's first value, over at least one decade with every bottom node
    closed and sliding: (A) 47.61 1/s (+0.16 %, 1.9 decades) and (B) 138.89 1/s (+0.04 %, 1.3 decades).
  - With only the quasi-static part removed, (A) gives +0.16 % over 1.4 decades and (B) −3.3 % over 1.0 decade.
- **Confirmed on a case fixed beforehand.** Case (C) is 6 × 6 × 3 cells at μ = 0.2. Its prediction (100.95 1/s), the
  window rule and the 10 % bound were stored before the run, and the measure above was used unchanged. It gives
  101.11 1/s (+0.16 %) over 1.7 decades. (A) and (B) stay recorded as above.
- **The rate across meshes.** At μ = 0.1, each mesh at its own step, the discrete rate rises from 0.85 to 47.5 1/s
  up to 8 × 8 × 4 and is 44.5 1/s at 16 × 16 × 8: 0.85 1/s (2 × 2 × 1 cells), 8.89 (4 × 4 × 2), 47.5 (8 × 8 × 4) and
  44.5 (16 × 16 × 8, at 441 Hz).
- **The friction law itself is right.** On K4 at μ = 0.1 (8 × 8 × 4), from the end of the ramp to the first opening
  (0.05 to 0.143 s), D_f equals Σ μ |f_N| |Δu_t| to 1.7e-8 relative. The negative per-pair dissipations sum to
  6.1e-5 of D_f over the run (the smallest −1.6e-7 J).
- **For users:** the mean friction force is right to 1 to 3 %. Do not use the local contact pressure history in
  long sliding.
- What a user sees is swings of the contact force. The total energy still closes to the same few 1e-3 as without
  sliding, and the mean deceleration is close to μg: 0.969 μg at μ = 0.3 and 0.991 μg at μ = 0.1.
- The rigid-block closed forms of K4, K5-b and K12 therefore hold only to a few per cent. Their registered 1 %
  bounds stay registered, not met, with this cause.

**Injections (K9).** Each was applied to a copy of the module:

| Injected defect | Measure | Injected | Clean |
|---|---|---|---|
| (a) the penalty term left out of the step bound | K7-a, cube | Δt_est 1.166 Δt_true | 0.824 |
| (b) a tensile normal force allowed | K3 | normal force −29,294 N, also where open and after release | 0 |
| (c) the friction dissipation left out of the balance | K4-c, K12-d | 1.0, 1.0 | 4.2e-3, 3.3e-3 |
| (d) the slip force not returned to the Coulomb cone | K5-b | acceleration −100 % (the block never slides) | +1.4 % |
| (e) the surface work left out | K6-c (n = 40), K2-d (coarsest) | 1.0, unbounded | 4.3e-4, 4.9e-7 |
| (f) the sign of the sphere's gap reversed | K2 | refused as initially penetrating | runs |
| (g) the number of pairs on a node left out of the bound | K7-c | 1.258 (coincident planes), 1.233 (two planes) | 0.838, 0.822 |
| (h) the contact state not restored on rollback | K13 | 1.047e-3 (above 1e-3, narrowly) | 1.1e-4 |

## Contact between deformable bodies

Two exterior face tags of the mesh, which belong to different bodies or regions, can press against each other:
`contact={("tag_a", "tag_b"): SurfacePair3D(friction_coefficient=0.3)}`. Rigid surfaces keep their string keys, and
both kinds can be declared together. The method, the criteria D1 to D14 and their bounds were registered before
the code (with an amendment from an independent review); the results below are those of the judged runs.

### Use and refusals

- `SurfacePair3D(*, friction_coefficient=0.0)`: Coulomb's mu between the two tags.
- **Refused:**
  - a tag paired with itself (self-contact is not supported), or two tags that share a node;
  - unknown or empty tags, a key that is not a tuple of two tags, a value that is not a `SurfacePair3D`, a pair
    declared twice (in either order);
  - mu < 0, text and live inputs;
  - an initial overlap deeper than 0.25 of the face's reference length (below). A shallower overlap is a first
    detection and forms pairs; one beyond the element's height lies on the body's other side and is ignored.
- A pair driven deeper than half its face's reference length stops the run with an `ExplicitDynamicsError` that
  names the node, the depth and the time: the bodies passed through each other.
- **Results:** `contact_force` holds the pair forces (each node's own and the reactions it receives),
  `contact_energy`, `frictional_dissipated_energy` and `minimum_gap` include the pairs, and `contact_frequency`
  (rad/s) is the pair springs' Gershgorin frequency at each output.

### Method

- **Two passes at half weight.** The nodes of each tag are pressed against the triangles of the other, each pass
  with half the spring. The tags are taken in sorted order, so the order of the declaration does not change a bit.
- **Projection.** Each node takes the closest point x_c of the nearest triangle (ties: the lowest triangle index),
  with barycentric weights phi. The outward direction is the face normal, or on an edge or vertex the
  angle-weighted pseudo-normal of the incident faces; the gap is that sign times |x_s - x_c| and the force acts
  along x_s - x_c, so a frictionless pair has no moment. A node exactly on the surface takes the pseudo-normal and
  a zero gap.
- **Rim.** A node whose closest point is on the rim of the other tag and off its footprint gets no pair from it.
  Within 1e-3 of the face's reference length of the rim, the gap is the signed distance to the face's plane and
  the reaction acts at the node's projection on it (this was found while wiring: nodes on the rim of a matching
  face switched on and off, and their gap was mostly the lateral offset, whose sign flipped across the plane;
  on two bars meeting end on the energy error fell from 6.2e-2 to 8.5e-5 of the impact energy).
- **Thin bodies.** A pair forms only if the node was outside the tag at the step before, or on first detection
  within 0.25 of the face's reference length: its shortest edge, or the height of its element above it if smaller.
  Beyond 0.5 of it the run stops by name.
- **Springs.** k_s = kappa omega_0^2 (m/A)_min A_s / 2: A_s the node's tributary area, (m/A)_min the smallest
  lumped mass per tributary area of both tags. The reaction phi_i k_s g n goes to the face's nodes. Coulomb
  friction uses a stick spring of the same stiffness on the relative slip of the node against the convected point;
  its dissipation is booked once per pair.
- **Step.** Every step the Gershgorin bound of the formed pairs' springs is computed. A step above the element
  estimate with it added (Weyl), or above `contact_step_limit` over it, is cut and redone from the last check; a
  fixed `time_step` is refused by name.
- **Search.** Every step a uniform grid (galerkin._contact_search) finds the nodes in the capture boxes of the
  triangles over the step, inflated by the largest nodal motion, 1e-3 of the reference length and the largest
  current penetration. The candidates per triangle stay constant with the surface size (D9-b).

### Validation of contact between deformable bodies

Judged at commit de35252dd with the cases of tests/galerkin/explicit_pair_contact_cases.py, one OpenBLAS thread,
beside two or three other runs on four cores.

| | Check | Criterion | Measured |
|---|---|---|---|
| D1 | two steel bars 0.1 m, 5 mm square, 0.01 mm apart, one at 1 m/s; 1 x 1 on 2 x 2 cells across; 20, 40, 80 cells | finest: contact time (force above half of A rho c V/2) within 1 % of 2L/c, mean stress over the middle 80 % within 0.5 % of rho c V/2, bar a within 0.01 V of rest and bar b within 1 % of V, energy ≤ 1e-3; the velocity exchange improving | −0.36 %, −0.069 %, 0.0056 V and −0.56 %, 4.0e-5; bar a at 0.0174, 0.0094, 0.0056 V |
| D2 | Hertz impact of two equal elastic quarter balls, R = 1, approaching at 1e-3 c_0, graded toward the poles at a*/h = 4, 8 and 16 | finest: t_c within 3 % of 2.868 (m^2/(R* E*^2 V))^(1/5), 4 times the quarter peak within 5 % of 1.283 (E*^2 R* m^3 V^6)^(1/5), both errors decreasing | **registered, not met**: a*/h = 4: −35.8 % and +40.8 %; 8: −29.6 % and +41.1 %; 16: running (a study) |
| D3 | two free cubes meeting off-centre with spin | linear momentum to 1e-12, frictionless angular momentum to 1e-10; with friction its change within the derived residual sum dt sum abs(g) abs(F_t) | 3.3e-16, 2.4e-16; 6.71e-5 within 6.88e-5 |
| D4 | the contact patch test: two stacked blocks under a uniform pressure, started from the exact state; P_zz and the traction abs(sum of pair forces) over tributary area | on 3 x 3 on 4 x 4, 4 x 4 on 6 x 6 and 6 x 6 on 9 x 9 cells: stress within 6 %, traction RMS within 8 %; matching meshes within 1e-6 | 5.4 % and 4.3 %; **registered, not met** for the stress on 4 x 4 on 6 x 6, 6.39 % (traction 7.5 %); 4.0 % and 7.1 %; matching 3.6e-8 and 8.2e-8 |
| D4-g | matching but graded meshes (unequal tributary areas) | stress and traction within 1e-6 | 4.9e-7 and 4.5e-7 |
| D5 | D1 at 40 cells declared as (a, b) and (b, a) | bit-identical | identical |
| D6 | a block sliding at 1 m/s on a block on a frictionless plane, mu = 0.3, body force 100 m/s^2 | D_f within 2 % of m_r v0^2/2; mean deceleration within 3 % of mu N/m_r; energy ≤ 1e-3; horizontal momentum | +0.33 %, −0.25 %, 4.5e-4, 1.7e-15 |
| D7 | D1 at 40 cells mid-contact: the estimate against the finite-difference tangent with the pair springs | Δt_est ≤ Δt_true and ≥ 0.4 Δt_true; bounded at 0.99, growing at 1.01; the step used reported | 0.78; bounded, growing; used 0.19 |
| D7-t | a plate one element thick struck by a block, both plate faces paired | no node through, no pair with the far face; driven through, a named stop | met; stopped by name at 0.017 m in a 0.02 m plate |
| D8 | a rigid sphere smaller than the faces (0.1 m cube, 0.05 m cells, R = 0.02 m pressed 0.02 m) | a: the force within 25 % of the node-resolved mesh (0.05/8 m cells); b: no ContactResolutionWarning | a: **registered, not met**, 2,693 N against 913 N; b: met (faces are checked; the warning is removed) |
| D9 | the search: a against brute force; b candidates per triangle from 2e3 to 1.3e5 triangles; c a static press at p/E = 0.05 | a exact; b ≤ 1.1 times; c no pair lost while penetrating, force within 1 % of p A | exact; 0.995 (9.77 to 9.72); 0 lost, −0.031 % |
| D10 | the elastic and rigid-contact paths | bit-identical; the rigid-contact tests pass unchanged except D8's case | the digest of a contact bar and two hyperelastic cubes is unchanged; tests pass |
| D11 | seven injected defects | each caught by its criterion | five caught; **registered, not met** for (d) and (f), below |
| D12 | refusals | each refused with a test | refused |
| D13 | cost | fast ≤ 60 s; slow ≤ 15 min, each gate within its budget; one step at 1e5 tetrahedra with 1e4 pair triangles ≤ 2 times the step without | see below |
| D14 | determinism | bit-identical repeats | identical |

**D4, measured.** The patch test is a stated limit of two-pass node-to-face contact: the half-weight passes load
the other side at interpolated points, which is not the exact load. The run starts from the exact pressed state
(p/E = 1e-8, so first Piola and Cauchy stresses agree to 1e-8): on matching meshes that state is a discrete
equilibrium and stays at rest; on unlike meshes the damped run relaxes to its own equilibrium. Next: a mortar
formulation is the remedy the literature gives (Puso and Laursen 2004); it is not planned now.

**D8, measured.** A sphere whose radius is below twice the largest face edge is checked against the faces too (the
closest point of each triangle, frictionless), so it no longer enters between the nodes. On two cells across, one
face point carries the whole indentation; the coarse elements are likely far stiffer under that concentrated load
than the resolved mesh (not measured). Next: refine the faces to edges of at most half the radius, as Limits says.

**Injections (D11).** Each applied to a copy of the code in one run (studies/explicit_pair_contact3d.py):

| Injected defect | Measure | Injected | Clean |
|---|---|---|---|
| (a) one pass at full weight | D4, 4 x 4 on 6 x 6 | stress 13.8 % | 6.39 % |
| (b) the master reaction left out | D3-a | linear momentum 0.53 | 3.3e-16 |
| (c) friction work booked twice | D6-a | D_f +101 % | +0.33 % |
| (d) the pair term left out of the step bound | D7 | no pair closed at the judged instant; estimate 0.85, step used 0.75 of the true step | 0.78, 0.19 |
| (e) no inflation of the capture boxes | D1 at 2 m/s | no contact found: the bars pass through each other | contact |
| (f) the face normal at edges and vertices | D3-b | angular momentum 0 to rounding | 2.4e-16 |
| (g) springs without the area weights | D4-g | traction RMS 2.0 % | 4.5e-7 |

- (d) and (f) are not caught. (d): without the pair term the injected run's step is not cut, and at D7's instant no
  pair is closed, so D7 sees only the element bound. (f): D3-b stays at rounding with it; the cubes meet face on,
  so few closest points likely fall on edges or vertices, where the two normals differ (not measured).
- Next: judge D7 at an instant with closed pairs chosen from the run, and give D3 a corner impact.

**D2, measured.** Both errors point to a contact stiffer than Hertz's: with P_max ∝ K^(2/5) and t_c ∝ K^(−2/5),
+41 % and −30 % both mean about 2.4 times the stiffness. The theory's numbers were checked by hand (δ* = 0.00763,
a* = 0.0618, t_c = 22.45 R/c_0), the masses of the meshed balls are 0.9 % low, and the penalty's penetration at the
peak is about 0.4 % of δ*. The grading makes the first cell at the pole a*/h but leaves only about four cells within
3 a*, so the elastic field under the contact is likely under-resolved, which stiffens it (not measured). Resolving it
would take hundreds of thousands of tetrahedra per ball. Next: a mesh fine and uniform up to about 5 a* around the
pole, graded beyond.

**D13, measured.**
- Fast tests of this piece: 29 s (the engine tests 24 s, the pair unit tests and the search kernel's 5 s).
- Slow tests, 211 s in all: D1 66 s (budget 240 s), D6 59 s (120 s), D7 18 s (60 s); **registered, not met** for D4
  with D4-g, 68 s against 30 s.
- D2: **registered, not met**, the two coarser meshes 147 s and 580 s against 300 s; the finest runs as a study.
- One step at 90,000 tetrahedra with 10,000 pair triangles: 0.187 s against 0.111 s without the pair, 1.69 times
  (bound 2), with the pairs formed.
- The D4 test relaxes five mesh pairs for 60 axial transit times each; D2 needs thousands of steps on a mesh whose
  smallest cell is a*/16.
- Next: fewer relaxation transits for D4 once the relaxation on its unlike meshes is measured; for D2, the mesh
  named in its note.

## Speed

Post hoc, after the first review:
- **Force kernel.** The internal force of the default Neo-Hookean law is written out with cofactors and matrix
  products: 31 ms instead of 77 ms at 48,000 tetrahedra on one thread. It agrees with the generic route to
  4e-16 relative.
- **Closed-form step bound.** For that law the 9 × 9 matrix of the step bound has a closed form,
  `mu d_ik G_MN + c2 B_Mk B_Ni + lambda B_Mi B_Nk` with `B = G^(1/2) F^-1` and `c2 = mu - lambda ln J`.
- **Screened maximum.** A proved per-element upper bound,
  `mu lambda_max(G) + |c2| sigma_max(B)^2 + max(lambda, 0) |B|_F^2`, orders the elements. The 9 × 9 eigenvalue is
  computed in that order until the next upper bound falls below the largest value found. Every element left
  out is below that value, so the estimate is still the exact maximum.
- **Cost.** The estimate takes 77 ms at 1 % strain and 290 ms at rest on a regular mesh, where every element is
  alike and none can be skipped, instead of 540 ms.
- **Checks.** A test compares the screened estimate with the generic maximum on a regular and a strongly graded
  mesh at four Poisson ratios and six states, up to a 20 % stretch with a shear.
- **Other models.** Mooney–Rivlin and Ogden keep the generic route.

## Limits

- **Linear tetrahedra only.** `QuadraticMesh3D` is refused. P1 tetrahedra lock in bending on coarse meshes
  and volumetrically as ν approaches 0.5: ν above 0.45 is refused (`MAX_POISSON_RATIO`). There is no
  reduced integration, hourglass control or mixed formulation.
- **Strain-energy rounding at small strain.** The energy functions of `hyperelasticity3d` are reused
  unchanged. `W = mu/2 (tr C - 3) - mu ln J + ...` cancels to O(eps^2), so W carries a relative rounding error
  of about eps_mach/eps^2: about 1e-2 at a strain of 1e-7. The forces are unaffected, but the energy balance
  cannot be judged below strains of about 1e-4.
- **The estimate is conservative on distorted meshes.** The element bound is 0.85 of the true limit on the
  C5 bar, 0.73 on the regular cube and 0.40 on the cube with perturbed nodes. A distorted mesh therefore
  takes more steps than it needs.
- Dead loads only (no follower pressure), no plasticity or rate dependence, no thermal coupling, no mass scaling
  and no subcycling. Damping is mass-proportional only.
- **Contact** is node-to-surface penalty contact with prescribed rigid planes and spheres, and two-pass
  node-to-face penalty contact between declared pairs of face tags (deformable bodies, above). There is no
  self-contact, no edge-to-edge contact (two crossing edges with no node inside a face pass each other without
  force), no mortar formulation, no triangulated or rotating rigid surfaces, no free rigid impactor and no
  adhesion. Between unlike meshes the interface traction is not exact (up to 6.4 % in the patch test, above).
  The contact pressure is nodal force over nodal area, not a continuous field. Steady frictional sliding is
  dynamically unstable in this model (above). The mean friction force is right to 1 to 3 %,
  but the local contact pressure history in long sliding is not.
- **Spheres smaller than the faces.** A sphere whose radius is below twice the largest edge of its contact faces is
  checked against the faces as well as the nodes: the closest point of each triangle to the centre, frictionless.
  It then cannot enter between the nodes. Its force is not accurate on such a mesh: a 0.1 m cube with 0.05 m cells,
  pressed 0.02 m by a sphere of radius 0.02 m, carries 2,693 N, against 913 N on 16 x 16 x 16 cells; Hertz gives
  about 590 N. Refine the faces to edges of at most half the radius.
- One process, one thread for the element loops (NumPy vectorised): about 0.14 s per step at 105,456
  tetrahedra on a 4-core Linux machine, including the re-estimates.
