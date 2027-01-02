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
mesh = box_mesh(1.0, 0.05, 0.05, 40, 1, 1)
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

It prints `steps 180, peak far-end velocity 1.019 m/s (2 x 0.5 m/s for a free end), energy balance
7.63e-04 J`. On this 40-cell mesh the reflected peak is 1.9 % high; the C1 ladder below reaches 0.02 % at 160
cells. On 20 cells the peak is 4.5 % low and the balance error 2.6e-3 of the energy (J) the bar takes in.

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
  of the applied, reaction and contact forces (without the damping forces, so it equals the change of
  `linear_momentum` only without damping);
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

**EnergyBalanceWarning.** A run whose largest `|energy_balance_error|` over its steps is above
`ENERGY_BALANCE_LEVEL = 1e-2` of its energy scale ends with an `EnergyBalanceWarning`. The scale is the largest
stored energy `K + W + E_c` over the steps; the works are left out, since the work of a driven run grows without
bound and would hide an error. An error of a fraction r of the scale changes the energies, and what follows from
them (rebound speeds, the work into plasticity or friction), by about r, and the warning says so with the error,
its time and the ratio. The result keeps them: `largest_energy_balance_error` (J),
`largest_energy_balance_error_time` (s), `energy_scale` (J) and `energy_balance_status`.
- It is judged at every step, so an error that cancels by the end is still named; a step redone after a rollback
  does not count.
- Rounding floor. The balance is not judged when the energy scale is below the strain energy of the strain that
  rounding of the positions makes: `ENERGY_BALANCE_ROUNDING_MARGIN` (100) times eps times the largest |coordinate|
  over the smallest element height. `energy_balance_status` then says `"not judged: below rounding"` (otherwise
  `"judged"`). A body at rest is below it; a run at a strain of 1e-9 is far above it and is judged.
- The document kind's `W-EXPLICIT-ENERGY-BALANCE` is this judgement (the same numbers and level), and the kind does
  not repeat the engine's warning: one warning per run. `simcase run --strict` refuses it (exit 3) unless the
  document accepts it.
- **The level (V1, registered after a review).** At 1e-3 of the old scale (with the works) the warning fired on
  about 25 of a review's 38 contact runs. On its family of two free 50 mm cubes meeting off-centre (overlap 24.9 x
  25.1 mm, 1 m/s, frictionless), the error over the stored energy is 13.0 %, 11.8 %, 1.6 %, 2.8 % and 0.90 % on 2 on
  2, 2 on 3, 4 on 4, 4 on 5 and 8 on 8 cells; the first four warn and 8 on 8 does not, as registered. Over the
  initial kinetic energy they are 15.0, 13.3, 1.6, 2.9 and 0.90 % (the review: 15, 13, 1.6, 2.9 and 0.93 %).
- Runs of the tests that warn, the level left as it is: the large vibration (1.6e-2) and a refused starting
  penetration (2.4e-2); D4, the patch test (up to 0.77), whose strain p/E = 1e-8 puts the strain energy at its
  rounding (see Limits): the motion and the tractions are right, the energies cannot be judged; runs above the stable
  step on purpose (C5, K7: 1.0; C5b: 561); and, by design, the document kind's strain-rounding and unresolved-drive cases of
  G5 (0.97 and 0.23).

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
mesh = box_mesh(1.0, 0.05, 0.05, 40, 1, 1)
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

It prints `contact from 0.02 to 2.04 L/c, rebound 0.983 m/s, energy balance 6.5e-03 J`: the exact contact time is
2 L/c and the exact rebound 1 m/s. The energy balance error is 6.7e-4 of the impact energy (9.75 J) on this 40-cell
bar, and 1.5e-3 on 20 cells.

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
  - `contact_step_cap(omega0_squared, contact_penalty_factor, pairs_per_node, contact_step_limit)` gives
    `(omega_c, cap)` without solving, from the same rule; the solve uses it, and so does the simcase kind's cost
    estimate.
- **Energy.** `energy_balance_error = K + W + E_c - W_ext - W_s + D + D_f - (K + W + E_c)(t0)`, where:
  - `E_c = contact_energy` is the normal and stick spring energy;
  - `W_s = rigid_surface_work` is the work of the moving surfaces on the body, the pair forces along the surface
    increments;
  - `D_f = frictional_dissipated_energy`.

  `contact_force` (S, N, 3) N holds the nodal contact forces. `minimum_gap` (S,) m is the smallest gap over the
  contact nodes; it is negative while a node penetrates, and NaN without contact. `contact_impulse` (S, 3) N s is
  the accumulated impulse of the contact forces alone, trapezoidal per step: its change over a time divided by that
  time is the mean contact force there, which the sampled `contact_force`, chattering at the penalty frequency, is not.
- **Interpolated outputs.** `contact_force`, `contact_impulse` and the energies are linear between the two steps. `minimum_gap` comes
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
  After that the run, above the stable step, may invert an element: with `OPENBLAS_CORETYPE=Haswell` element 483
  inverts at step 3,078 of 5,000, and the solve stops. The measurement keeps the steps recorded up to that stop;
  the closed phase and the rate are the same on that kernel, the default, SkylakeX and without AVX-512.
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

## J2 plasticity

Stage 3 adds J2 plasticity with isotropic hardening. The locking study, the choice of element, the stable-step
derivation and the criteria P1 to P12 were registered before the engine code. Amendment 1 added the named
failure of an inverted element, the finite-strain estimate of P4 and the path counts of P1. Contact and
plasticity run together; the contact step cap is on by default.

```python
import numpy as np
from galerkin.explicit_dynamics3d import J2Plasticity, LinearHardening, RigidPlane3D, solve_explicit_dynamics_3d
from galerkin.mesh3d import box_mesh

# a copper bar 32.4 mm long, 3.2 mm square half-width, quarter model, hitting a rigid wall at 227 m/s
mesh = box_mesh(3.2e-3, 3.2e-3, 32.4e-3, 2, 2, 20)
mesh.nodes[:, 2] += 1e-9
velocity = np.zeros((mesh.num_nodes, 3))
velocity[:, 2] = -227.0
symmetry = {(int(k), 0): 0.0 for k in np.flatnonzero(mesh.nodes[:, 0] == 0.0)}
symmetry.update({(int(k), 1): 0.0 for k in np.flatnonzero(mesh.nodes[:, 1] == 0.0)})
copper = J2Plasticity(yield_stress=400e6, hardening=LinearHardening(isotropic_hardening_modulus=100e6))
result = solve_explicit_dynamics_3d(mesh, youngs_modulus=117e9, poisson_ratio=0.35, mass_density=8930.0,
                                    time=np.linspace(0.0, 20e-6, 5), model=copper, initial_velocity=velocity,
                                    prescribed_displacement=symmetry,
                                    contact={"z0": RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])})
x = mesh.nodes + result.displacement[-1]
print(f"after 20 us: length {x[:, 2].max() * 1e3:.2f} mm, largest ep {result.equivalent_plastic_strain[-1].max():.2f}, "
      f"plastic work {result.plastic_dissipated_energy[-1] / result.kinetic_energy[0]:.2f} of the impact energy, "
      f"energy balance {abs(result.energy_balance_error).max() / result.kinetic_energy[0]:.0e}")
```

On this coarse 2 × 2 × 20 bar it prints `after 20 us: length 28.11 mm, largest ep 2.06, plastic work 0.39 of the
impact energy, energy balance 2e-03`. The Taylor bar of P5 below is the judged version on a round section. On this coarse bar the energy is not converged in the
mesh (2e-3 of the impact energy; 9e-4 on 4 × 4 × 40 cells, 23 s), well below the level of the energy balance
warning.

### Law

- `J2Plasticity(*, yield_stress, hardening=None, nodal_volume=True)` is the `model` of `solve_explicit_dynamics_3d`.
  `yield_stress` is in Pa.
- The hardening rule is one of:
  - `LinearHardening(*, isotropic_hardening_modulus=None)`: `sigma_f = sigma_y + H ep`; None is 0, perfect
    plasticity, and the default;
  - `VoceHardening(*, saturation_stress, saturation_rate, isotropic_hardening_modulus=None)`:
    `sigma_y + Q (1 - exp(-b ep)) + H ep`;
  - `TabularHardening(*, equivalent_plastic_strain, flow_stress)`: piecewise linear through the points and
    constant after the last one. The strains start at 0 and increase strictly, the stresses do not decrease, and
    the first stress is the yield stress.
- **Kinematics and elasticity.** `F = Fe Fp` with zero plastic spin, and Hencky elasticity
  `tau = K ln J I + 2 mu dev eps_e`, `eps_e = 1/2 ln be`.
- **The return.** It is the backward exponential map of `finite_strain_plasticity3d`: a radial return in the
  principal log strains of the isochoric trial `be`, with `det Cp^-1 = 1` kept. It is written in the excesses
  `F - I` and `Cp^-1 - I`, so nearly unit stretches keep their digits. Voce takes a safeguarded Newton method on a
  monotone residual; the table is solved exactly segment by segment.
- **Yield.** The flow stress is compared with the von Mises norm of the Kirchhoff stress `tau = J sigma`, as in
  the Hencky law: the Cauchy von Mises stress at yield is `sigma_f / J`. In metals `J - 1` is the elastic volume
  change, the pressure over the bulk modulus: about 1e-3 for copper under 400 MPa of uniaxial stress, and about
  7e-2 behind the impact of the Taylor bar (pressure about ρ c V ≈ 9 GPa), where the two measures differ by that.
- **State.** Per element, `Cp^-1` and `ep`, updated once per accepted step and restored on a rollback.
- **Results.** `plastic_dissipated_energy` (S), `equivalent_plastic_strain` (S, T) and `pressure` (S, T, the Cauchy
  mean stress, tension positive). Without plasticity they are zeros and empty (S, 0) arrays.
- **Names.** The registration wrote the symbols sigma_y, H, Q, b and (ep_i, sigma_i). The records take the
  registry's quantity names by keyword instead: `yield_stress`, `isotropic_hardening_modulus`, `saturation_stress`,
  `saturation_rate`, `equivalent_plastic_strain` and `flow_stress`. The law is the registered one. Each record
  refuses text and JAX or PyTorch values.
- **Refusals.** Refused: a yield stress ≤ 0, negative hardening values, an unsorted or decreasing table, a table
  whose first stress is not the yield stress, and ν above 0.45 (as for every law). An element with det F ≤ 0
  stops the run with its number and the time, before the return. The nodal ratio `J_a` is a positive-weighted
  mean of its elements' `J`, so it cannot reach 0 first.

### Volumetric locking and the nodal volume

Linear tetrahedra lock once the flow is isochoric. The locking study came before the registration. It used a
prototype, not the engine, on a plane-strain thick cylinder: a = 1, b = 2, one layer, the inner radius displaced
quasi-statically, perfect plasticity at ν = 0.3. Its limit pressure is p_L = (2/√3) σ_y ln(b/a), as in the ANSYS
verification problem VM-WB-MECH-068.

| Cells | Inner strain | Plain P1: p/p_L | Nodal volume: p/p_L | Plain: pressure RMS/σ_y | Nodal: pressure RMS/σ_y |
|---|---|---|---|---|---|
| 4 × 8 | 3 % | 1.341, still rising | 1.003, flat | 2.44 | 0.094 |
| 8 × 16 | 3 % | 1.097, still rising | 1.0003, flat | 1.30 | 0.031 |
| 16 × 32 | 1 % | 1.011, still rising | 1.0018 | 0.233 | 0.008 |

- **`nodal_volume=True`, the default.** The volumetric energy is `sum_a V0_a U(J_a)` with `U = K/2 ln^2 J`. Here
  `J_a` is the ratio of current to reference nodal volume of a (node, region) group, the nodal volume being a
  quarter of each tetrahedron around it.
  - Each element takes `p_bar`, the mean of `U'(J_a)` over its corners, and `P_vol = p_bar J F^-T`. This is the
    average nodal pressure of Bonet and Burton (1998), as Joldes, Wittek and Miller (2009) reproduce it.
  - The deviatoric part stays per element. Written as a potential, the force is its gradient, so the tangent is
    symmetric and the energy books close.
  - Regions are kept apart: a node on an interface has one `J_a` per region.
- **`nodal_volume=False`** uses the element `J`. It locks, and it is kept for comparison and for P2.
- **Considered and not chosen.** From the sources that could be read:
  - stabilised nodal integration needs a stabilisation term against a spurious zero-energy mode (Puso 2005);
  - F-bar smoothed elements have an asymmetric stiffness that becomes unstable in dynamics (Onishi et al.);
  - P1/P1 pressure elements show a checkerboard (Carnes 2013).

### Stable step and energy

- **Stable step.** The nodal volume does not make the step bound smaller.
  - Each `delta J_a` is a weighted mean of its elements' `delta J_e`, so by Cauchy–Schwarz
    `sum_a V0_a U''(J_a) (delta J_a)^2 <= sum_e V0_e u''_e (delta J_e)^2`, with `u''_e` the corner mean of
    `max(U''(J_a), 0)`.
  - The second-variation term equals the element sum with `p_bar` exactly.
  - Hence the stage-1 element bound applies with each element's volumetric parts `u''_e` and `p_bar`, and with
    the elastic Hencky deviatoric tangent at the committed plastic state.
  - A finite-difference check on a perturbed cube gave a nodal top frequency of about 0.75 of the plain one,
    both below the bound.
  - At a plastic state the estimate is conservative: 0.37 to 0.41 of the true step (P7). The bound uses the
    elastic deviatoric tangent, and the true one is softer once the material yields.
- **Energy.** The plastic work `D_p = sum_e V0_e int sigma_f dep` is booked per step, exactly for each rule.
  All of it counts as dissipated; no energy of cold work is stored. The balance is
  `K + W_e + E_c + D_p + D_f + D_damp - W_ext - W_s - E0`, with `W_e` the elastic Hencky energy.

### Validation of plasticity

Judged at the case code of commits cf6efbe0 and 8fb5fb04, with one OpenBLAS thread. Tests:
- `tests/galerkin/test_explicit_dynamics3d_plasticity_law.py` and `test_explicit_dynamics3d_plasticity.py` (fast);
- `test_explicit_dynamics3d_plasticity_ladders.py` and `test_explicit_dynamics3d_plasticity_taylor.py` (slow);
- the cases in `tests/galerkin/explicit_plasticity_cases.py`.

The longest runs, P3 at 16 × 32 cells and P5 at R0/h = 8 and 12, run by hand with
`OPENBLAS_NUM_THREADS=1 python studies/explicit_plasticity3d.py p3` (or `p5 8`, `p5 12`).

| | Check | Criterion | Measured |
|---|---|---|---|
| P1 | the point update against the implicit engine's on 200 random paths of F (58 elastic, 92 plastic, 50 loaded then unloaded) | P, Cp^-1 and ep within 1e-12; Voce with Q = 0 and a one-segment table equal linear to 1e-13 | P 6.7e-14, Cp^-1 - I 2.9e-14, ep 7e-14; ≤ 1e-13 |
| P1-b | uniaxial stress of a cube to a log strain of 0.3, against tau = sigma_f(ep), ln λ = tau/E + ep | 1e-3 of the largest stress | linear 5.6e-4; **registered, not met** for Voce (1.04e-3) and the table (1.63e-3) |
| P2 | the thick cylinder (8 × 16 cells, H = 0.05 E, to 4 times the first-yield displacement) against `solve_finite_strain_j2_plasticity_3d` on the same mesh, plain variant | within 1 % from 1.5 times first yield | 0.12 % at most over 26 displacements |
| P3 | the limit load, perfect plasticity, nodal volume | a: p/p_L within 1 % at 8 × 16 and 16 × 32, inner strain 1 %; b: pressure RMS ≤ 0.05 σ_y at 8 × 16, decreasing; c: plain variant reported | a: 1.0019, 1.0018 (1.0035 at 4 × 8); b: 0.051, 0.018, 0.008; c: 1.133, 1.038, 1.011, RMS 0.88, 0.46, 0.23 |
| P4 | uniaxial-strain plastic waves, a steel bar 0.5 m long at 20 m/s on a rigid plane, h = 2.5, 1.25, 0.625 mm | plateau within 1 %, both wave speeds within 2 % on the finest; each error decreasing | plateau +0.047 %, c_e −0.25 %, c_p +0.13 %; c_e decreasing (−0.77, −0.45, −0.25 %); **registered, not met** for the decrease of the plateau (−0.025, −0.0008, +0.047 %) and c_p (−0.27, −0.015, +0.13 %) |
| P5 | the Taylor bar (L0 32.4 mm, R0 3.2 mm, 227 m/s, the ANSYS demonstration problem), at 80 µs | final length within 7 % of 21.66 mm and foot radius within 5 % of 7.02 mm on the finest mesh, decreasing changes | R0/h = 4: L 21.51 mm (−0.69 %), foot 7.29 mm (+3.83 %); R0/h = 8 and 12 running, not judged |
| P6 | the energy balance | ≤ 1e-3 of the external work (P1-b, P3) or of K0 (P4, P5) | P1-b ≤ 4.8e-8; P2 1.2e-8; P3 ≤ 5.8e-8; P4 1.1e-4, 7.8e-5, 3.5e-5; P5 (R0/h = 4) 7.8e-4 |
| P7 | the estimate at plastic states against the finite-difference tangent (with the closed contact springs) | Δt_est ≤ Δt_true and ≥ 0.4 Δt_true; the frozen map bounded at 0.99, growing at 1.01 | cylinder at collapse 0.412; Taylor bar at 40 µs **registered, not met**, 0.367; both bounded at 0.99 and growing at 1.01 |
| P8 | the elastic and contact paths | bit-identical to the base | one digest over a contact bar at a rigid plane and two damped cubes (Hencky, Mooney–Rivlin) equal to the base's; the stage-1 and contact tests pass unchanged |
| P9 | seven injected defects | each caught by its criterion | five caught; **registered, not met** for (d) and (e), below |
| P10 | refusals; a two-region bar at an interface | a, b: refused; c: the interface stress within 1e-10 | all refused; c: 7.7e-14 |
| P11 | cost | non-slow tests ≤ 60 s; slow ≤ 15 min, files ≤ 900 s; one step at 1e5 tetrahedra ≤ 1 s | non-slow 9.8 s; slow **registered, not met**, 1,100 s against 900 s in total; each file within 900 s (411 s, 688 s); one step at 104,544 tetrahedra: met on average (0.71 to 0.84 s; corrected after a review, first reported as 0.58 s); **registered, not met** for the step that carries the step estimate (5.1 s) |
| P12 | determinism | bit-identical repeats | identical |

**P1-b, measured.**
- The driver was fixed after trial runs with linear hardening: 5,000 transit times, mass damping 0.05 c/L and the
  homogeneous elastic velocity field at the start. With linear hardening it gave 2.8e-3 at 1,000 transits without
  damping, and 5.6e-4 at the chosen settings.
- The error is that of the dynamic loading, not of the law: P1 checks the point update itself to 1e-13. Voce and
  the table, which bend more sharply after yield, keep 1.04e-3 and 1.63e-3 at the same settings.
- Next: a slower driver for Voce and the table, registered as a new criterion before it is run.

**P4, measured.**
- The small-strain theory is the registered reference. The exact finite-strain Lagrangian two-shock solution of
  the same Hencky law, written for amendment 1, differs from it by +0.28 % in the plateau, +0.15 % in c_e and
  +0.49 % in c_p.
- Against that finite-strain solution, every error decreases with refinement: plateau −0.30, −0.28, −0.23 %, c_e
  −0.91, −0.60, −0.40 % and c_p −0.75, −0.50, −0.36 %. Against the small-strain reference, the plateau and c_p
  errors are already inside that correction, so they do not decrease monotonically.
- Reported:
  - The plateau over 25–45 µs is −0.44, −0.09 and +0.35 %. The face chatters, so the mean moves by up to 0.4 %
    with the window; both windows are within 1 %.
  - The impulse of the contact force equals the bar's momentum change to rounding.
  - Without the contact step cap the energy error is 1.5e-2 of K0 on the finest mesh, against 3.5e-5 with it.
- The registered report of a free bar (uniaxial stress) against von Kármán–Taylor, run after the judgement: the P4
  bar with free lateral faces and 2 × 2 cells across, h = 2.5, 1.25 and 0.625 mm. The references are
  c_0 = √(E/ρ), c_1 = √(E_t/ρ) with E_t = E H/(E + H), and the plateau σ_y + ρ c_1 (V − σ_y/(ρ c_0)) = 348.8 MPa.
  - Plateau −0.02, −0.87 and −0.85 %; c_e −1.3, −1.4 and −3.4 %; c_p +10.8, +16.3 and +15.0 %. Energy 1.4e-4 to
    2e-5 of K0.
  - **The plastic wave speed in a bar of finite width was not confirmed.** c_p is 11 to 16 % above c_1 and does
    not approach it with refinement. The reasons it is thought to differ, neither of them measured:
    - The plastic stations are 5 and 15 mm from the face, within 1.5 widths of it. There lateral inertia confines
      the section, and the plastic speed of a confined section is far higher (4,635 m/s in uniaxial strain against
      c_1 = 504 m/s), so a partly confined section runs faster than c_1.
    - Only the length was refined; the section kept 2 × 2 cells, so the ladder does not converge the lateral
      motion.
  - Reported, not bounded.
- Next: register the finite-strain solution as the reference of a later P4.

**P5, measured.**
- At R0/h = 4 (3,840 tetrahedra, 11,746 steps): L 21.51 mm (−0.69 %), foot radius 7.29 mm (+3.83 %), energy 7.8e-4
  of K0. The plastic work is 0.99 of K0, the largest ep 3.59.
- The contact step cap set the step for part of the run. With the cap switched off the same mesh takes 9,737 steps
  and the energy error is 9.5e-3 of K0, above the bound; L and the foot radius move by −0.05 % and +0.9 %.
- R0/h = 8 and 12 are still running, so P5 is not judged: its bound applies to the finest mesh.
- The Abaqus benchmark variant at R0/h = 4 (reported, not bounded): shortening 13.11 mm against 12.71–13.18 mm,
  radial spread 6.12 mm against 5.52–6.06 mm, energy 5.4e-4.

**P11, measured.**
- The non-slow plasticity tests take 9.8 s (8.5 s and 1.3 s). With the two post hoc checks of P9 they take 11.2 s
  (9.9 s and 1.4 s), measured beside four other runs.
- The slow files take 1,100 s in all: the ladders 411 s, the Taylor file 688 s. They ran on four cores with three
  one-thread studies running beside them.
- One step at 104,544 tetrahedra (the Taylor bar at R0/h = 12): 0.84 s on average over the first 90 steps, setup
  included. A step takes 0.47 s and the step estimate 4.7 s; it runs every 20 steps and at the outputs (seven times
  in those 90 steps), so a step that carries it takes 5.1 s, and over a long run a step takes 0.71 s on average.
  Measured beside three other runs.
  - A review found that the estimate formed the gradient and the nodal volume ratio of the whole mesh again for
    each chunk of 4,096 elements: 4.3 s at 105,456 tetrahedra and 17.4 s at 279,936. The step was first reported
    as 0.58 s. The estimate now forms them once, and its value is
    unchanged to the bit. On a deformed, 99.7 % plastic cube it takes 3.4 s and 8.8 s (4.6 s and 18.7 s
    before), linear in the mesh. The neo-Hookean estimate takes 0.70 s and 1.85 s.
  - The rest is the elastic Hencky tangent of the 9 × 9 bound, evaluated on every element; the neo-Hookean
    estimate evaluates only the elements its cheap bounds cannot rule out.
  - A cheap upper bound for the plastic body (registered 2026-12-23) now orders the elements the same way. It
    bounds each part of the 9 × 9 matrix by 3 × 3 norms (derived in the docstring of `screening_bounds`) and lies
    1.24 to 1.57 times above the 9 × 9 value on plastic cubes of both volume variants (CB1, met).
  - The estimate is unchanged to the bit: the P1-b runs of the three laws, P4 at 200 cells, P3 at 8 × 16 and P5 at
    R0/h = 4 are bit-identical (CB2, met; P3's 16 × 32 run is a study and was not repeated).
  - On a uniform mesh the element values lie within that factor of each other, so the bound rules out none:
    3.2 s at 105,456 tetrahedra, **registered, not met** against 1.0 s (CB3). On a graded cube (cells about 50 times
    apart) it evaluates 1,024 of 105,456 elements: 0.31 s.
  - The registered injection, the bound times 0.9, leaves a valid bound (smallest ratio 1.12), so neither CB1 nor
    CB2 can catch it: **registered, not met** (CB4); a factor below about 0.8 is caught by CB1.
  - Next: a tighter bound of the material part, which dominates on uniform meshes.
- Next: measure the slow files again without other jobs; if they stay above 15 min, move the P7 Taylor case
  (325 s) to the study.
- The finest P3 and P5 meshes run longer than a test may, so they are studies, not tests.

**P7, measured.** On the Taylor bar at 40 µs (R0/h = 4, two thirds of the elements plastic, 11 contact nodes
closed) the estimate is 0.367 of the true step. The bound is on the safe side, and a plastic run costs up to 2.7
times the steps it needs: the bound uses the elastic deviatoric tangent, and plastic flow has made the material
softer. Next: a bound with the plastic tangent would
be closer; it is not planned while the estimate stays on the safe side.

**Injections (P9).** Each was applied to a copy of the code in one run:

| Injected defect | Measure | Injected | Clean |
|---|---|---|---|
| (a) no yield check | P1-b (in place of P1's comparison, which uses the law directly), P3 (8 × 16) | stress error 1.0; 6.5 p_L | 5.6e-4; 1.0019 p_L |
| (b) the nodal volume off | P3-a (8 × 16) | 1.038 p_L | 1.0019 |
| (c) the plastic work left out of the ledger | P6 (P1-b, linear) | 0.99 | 2.6e-8 |
| (d) the volumetric modulus zeroed in the step bound | P7 (cylinder) | estimate 0.66 Δt_true, still below it | 0.41 |
| (e) the Voce derivative doubled in the Newton step | P1-b, Voce | identical results | 1.04e-3 |
| (f) the plastic state not restored on a rollback | a cube compressed to 50 %, 6 rollbacks | balance off by 0.63 of the work; largest ep 1.45 | 8.5e-4 of the work; largest ep 0.74 |
| (g) the nodal volume pooled over regions | P10-c | 0.37 | 7.7e-14 |

- (d) and (e) are not caught.
  - (d): without its volumetric part the bound is still above the true top frequency, so the estimate stays below
    the true step, at 0.66 of it; P7 asks only for safety and for at least 0.4.
  - (e): the safeguarded Newton converges to the same root, and the results are identical. A wrong derivative
    changes only the iterates, which no criterion sees.
- Post hoc, after the judgement, two checks catch them:
  - (d): on an elastic box at ν = 0.45 the volumetric stiffness sets the top frequency. The clean estimate is 0.52
    of the true step; with (d) it is 1.69, above it.
  - (e): the hardening slope against the central difference of the flow stress, within 1e-6, for the three rules.
    With (e) the Voce slope is off by 1.0 of itself.
  - Both are fast tests, and each fails with its injection applied.

## Contact between deformable bodies

Two exterior face tags of the mesh, which belong to different bodies or regions, can press against each other:
`contact={("tag_a", "tag_b"): SurfacePair3D(friction_coefficient=0.3)}`. Rigid surfaces keep their string keys, and
both kinds can be declared together. The method, the criteria D1 to D14 and their bounds were registered before
the code (with an amendment from an independent review, and a second for the rim rule below); the results below
are those of the judged runs.

### Bodies that meet where no contact is declared

Contact gives force only between declared face tags. Two bodies that meet anywhere else, at a face nobody tagged or
past the edge of the tagged faces, pass through each other without force. `UndeclaredContactWarning` (registration
UW, 2026-12-24, version 2 and its review) names that case; it changes no result.

- **What is checked.** The bodies are the connected parts of the mesh. At every step, each exterior node of a body
  is tested against the elements of every other body. A node in a formed pair against that body is left out. A
  node counts when it lies deeper below that body's surface than `DEPTH` (0.25) of the nearest face's reference
  length (the smaller of its shortest edge and its element's height), by more than it did in the starting state.
  The run ends with one warning per pair of bodies, naming both (by their regions, else their face tags, else a
  node and its position), the node, its depth and the step at which it was first found. The warning also comes
  when the run ends early (an inverted element, a lost pair).
- **At the start.** A node already deeper than its limit at the start gives one warning that says the bodies
  overlap at the start by so much; if that overlap is meant (a bar embedded in a block, say), nothing is wrong.
  The depths count from there, so a curved fit between unlike meshes, whose facets overlap by up to the sagitta
  h²/(8R), says nothing unless the bodies move further into each other. A node keeps that allowance only while it
  stays inside (from the review): once out, it counts from zero wherever it enters again.
- **Skip.** The check is left out while twice the largest nodal motion since the last check is below its margin:
  for a node inside, the room left below the smallest limit of the body it is in (not its nearest face's: another
  face, with a smaller limit, can become the nearest on a graded mesh), and at least `DEPTH` times the smallest
  reference length. A node that leaves a formed pair is measured at once, and one let go outside still takes that
  smallest limit, less twice the motion so far (post hoc, after the cost on D17a below: the first version checked
  everything at every release; the two rules for the smallest limit came from the code review, which found the
  warning up to 18 steps late without them). No node can go deeper than its limit unseen, so a miss can come only
  within one step, except where a body is crushed between checks: the reference lengths are taken anew at each
  check, and a limit that falls in between can make the warning a few steps late.
- **What it cannot see.**
  - A body faster than its own thickness per step: a node is caught when v_rel dt ≤ T − 2 `DEPTH` h_ref, with T the
    length of its path through the other body. Since dt is about SF h_min / c_d, the limit is about
    c_d (T − 2 `DEPTH` h_ref)/(SF h_min), of the order of the wave speed for a body one element thick (UW2(c)). A
    body thinner than 2 `DEPTH` h_ref holds no node deep enough at any speed.
  - **A body folding onto itself.** One body is never tested against itself: a U whose arms pass through each other
    with no contact declared says nothing (UW4). Declare self-contact ([Self-contact](#self-contact)).
  - Crossings between nodes with no node inside (two plates one element thick crossing in an X): there is no edge
    test for undeclared faces (`EdgeCrossingWarning` is for declared pairs).
  - Parts of one connected mesh: they are one body.
  - **A shaft that turns or slides in a thin sleeve without declared contact.** Its nodes leave their starting
    overlap and meet the next facet with no allowance, and a sleeve thinner than about h²/(2R) from its facets may
    warn though nothing is wrong. Declare the contact, or read the depth the warning gives.
- **Cost.** 0.3 % of D1 at 40 cells. On D17a, a mesh of 260 nodes whose step costs about 2.4 ms, 8.7 % (41.8 of
  481 s): the bookkeeping at every step, and 41,753 measurements of nodes leaving a pair at the table's edge. Two boxes of 59,582 nodes that never meet: 0.2 % of the
  run, 0.6 % at 300 m/s (their boxes do not overlap, so nothing is measured).
- Validation (`tests/galerkin/test_explicit_dynamics3d_overlap.py`, 44 tests, about 50 s). The bodies move rigidly
  (no load, no declared contact between the faces that meet), so a brute force over the run's own steps gives the
  expected first warning: every exterior node, its depth and its limit, with no skip and no search, and its own
  point-in-element and point-to-triangle code.

| | case | criterion | result |
|---|---|---|---|
| UW1 | a 10 mm cube in 2³, 4³ and 8³ cells at 1 m/s at the side face of a 30 mm block in 6³ cells, 0.11 mm away: head-on, at 30 degrees, and head-on with a pair declared between the top faces, which never meet | the warning names the brute force's first step, bodies, depth and limit (1e-9); closed form t* = (gap + L)/v at 2³ cells | met in all 9; at 2³ cells t* = 1.36 ms, warned at the step 1.40 ms (steps of 0.05 ms). The gap was 0.1 mm in the registration; at 0.1 mm the first node reaches its limit exactly at a step, where rounding decides, so it was moved before the judged run |
| UW2 | (a) a plate 1 mm thick in one element at 30 m/s through a block 20 mm thick in 5 mm cells, outputs 2 ms apart; (b) the block through the plate; (c) two such plates crossing at v dt = 2T, at a gap where no node lands deep at any step, and at one where a node does | (a), (b) warn at the brute force's step; (c) silent, its neighbour warns at its step | met: (a) and (b) at 16.8 µs, inside the first output interval; (c) silent with 4 steps, the neighbour warns at the first step |
| UW3 | at rest for 2 ms: a tube of radius 10 mm with 16 facets in a tube with 24, both on the radius and press-fit by half the smaller sagitta; two blocks touching flat, 3² on 4² cells, with and without a pair; a sleeve 0.5 mm thick in one element on a shaft, 16 facets on the sleeve and 48 on the shaft, and the other way round, at rest and pushed 0.3 mm sideways | the fits and flat blocks silent; the liner gives at most its start note; pushed, it warns at the brute force's step | met. The coarse sleeve's start note: 0.171 mm against a limit of 0.123 mm; the coarse shaft gives none. Pushed: warns at 0.825 and 0.832 ms. A pair declared on the curved fits is refused at the start by the rule for pairs (an overlap above 0.001 of the reference length), so those two runs do not exist |
| UW4 | SC1's U with no contact, its arms passing 2.5 mm into each other | out: silent | silent |
| UW5 | the files of pairs, self-contact, rigid contact, crossings, resume and the simcase explicit kind: 236 tests, slow ones included | no warning | none. Recorded: the runs that pass through each other on purpose (V2, the XW1 plates, the XW2 bars) give none; a 10 mm punch of one cell driven 8 mm (1.6 cells) into a block with a pair on its bottom only gives none |
| UW6 | the cost | (a) at most 10 % of D1 at 40 cells; (b) at most 60 s added to the default tests | met: (a) 0.04 of 14.3 s, 0.3 % (three runs at a time). Recorded: D17a 8.7 % (Cost, above), the cubes of D3 3.2 %, SC4's tube 0 (one body); (b) 44 tests, about 50 s, none listed as slow |
| UW7 | the results | bit for bit unchanged | the digests of an elastic, a rigid-contact, a pair, a plastic, a self-contact and an undeclared run are unchanged |
| UW8 | faults injected | each fails a named test | 8 of 9: the limit at 0, the margin never running out and the depth taken to every body's faces fail UW1; formed pairs not left out and a release not measured fail the let-go test (a cube's bottom nodes 2 mm deep, held by pairs, then let go in place); a starting depth never reset fails the leave-and-return test (added with the review's rule: bottom nodes 0.9 limits deep at the start, lifted clear, sunk again to 1.2 limits); and from the code review, a release outside that takes no margin fails the let-go-outside test (a cube's bottom nodes held 0.009 deep, drawn 0.0002 out, let go and pushed back: 2 steps late), and the margin taken from the nearest face's limit fails two of 200 seeded throws into a block graded from 0.05 to 0.5 (seeds 131 and 194, one step late); both compare the skip with a check at every step. **Registered, not met**: own body included is not caught: an exterior node lies on its own body's surface, so its depth there is 0, and leaving the body out only saves cost |
| UW9 | UW1's head-on cube at 2³ cells with a third cube crushed until an element inverts | the warning comes, at a kept step | met: the run ends at 1.494 ms after 2 rollbacks; the warning names the brute force's step 1.365 ms, one that was kept |

### Use and refusals

- `SurfacePair3D(*, friction_coefficient=0.0)`: Coulomb's mu between the two tags.
- **EdgeCrossingWarning** (registration XW, 2026-12-24, version 2 and its review). At every output, each edge of
  a tag with no formed pair at either end is cut by the exterior faces of the other tag's body (for self-contact:
  its own body, leaving out the faces at the edge's ends), with no margin from their sides. The crossings, merged
  where they coincide on an edge or corner shared by faces, are paired as entry and exit along the edge; a chord
  runs from an entry to the next exit, or between a crossing and an end of the edge inside the body. The edge
  counts if a point of a chord at 1/4, 1/2 or 3/4 lies deeper below the body's surface than `DEPTH` (0.25) of the
  reference length of the faces it crosses (the smaller of the shortest edge and the element's height); for
  self-contact the faces holding a node that shares an element with an end of the edge are left out of that
  distance. A contact penetration, however long its chord (an edge running under a pressed cube spans the cube),
  stays shallow. The run ends with one warning per pair or self-contact tag, naming the first output and the most
  edges at an output.
  - Not checked: an edge with a formed pair at either end, so a bar that touches with one end and passes through
    elsewhere is not named; and for self-contact, crossings within the excluded faces near a fold's root.
  - Before 2026-12-24 an edge counted only if it crossed farther than `FIRST_DEPTH` of the shortest edge from all
    three sides of a face, about 2 % of a right triangle's area: a review found two plates crossing in an X silent in
    10 of 12 placements, a bar of one cell through a block in 6 of 18 (6 of 19 as a pair).
  - V2: two beams 100 x 10 x 10 mm in 20 mm cells crossing at right angles, the upper one falling at 1 m/s, still
    warn; so does SC8(a).
  - **When the plates meet node on face, the contact holds them.** If a node of one body lies on the other's face
    where they cross (XW1 at offset 0), that node pairs and the edges at it are not checked. The pairs hold: the true
    overlap is 0 to 0.14 mm at the end of the run (a review: at most 0.2 mm at any time), any node or point along an edge of one plate inside the other. With contact
    switched off the same plates overlap by 2.0 mm, so the measure does see a passage.
  - **Corrected 2027-01-02: the old record was a wrong measure.** Until then this page said the plates at offset 0
    sink 1.4 to 1.8 mm into each other without a warning. That number was the lowest node of the upper plate
    anywhere. It lies 20 to 40 mm to the side of the 4 mm lower plate, where the upper plate bends down around the
    contact line, and it is inside nothing. Measured properly, the true overlap is 0 to 0.14 mm and the deepest
    pair 0.04 to 0.21 mm. Even counting the edges at the paired nodes, none would warn: their deepest point is at
    0.07 to 0.21 of the limit. So no check of those edges was added.
  - **Cost.** The check runs at each output, and is left out while twice the largest nodal motion since the last
    check stays below that check's margin to `DEPTH` (the pair status unchanged): a point between the samples lies
    at most a quarter of its chord deeper than the nearest sample. On D1 at 40 cells that halves it, 9 % to 4 % of
    the run; on self-contact over a whole skin it does not help, since edges near the contact keep chords. The
    search grows each face's box by half the edges' largest extent along each axis, not by half the longest edge
    in every direction: on the three sheets of XW3(c) that cuts the check from 9.4 to 3.1 s. With both, the check
    takes 30 % of SC4's tube, 57 % of SC2's cubes and 36 % of the sheets: for a whole-skin self-contact run,
    expect it to take nearly as long as the rest.
  - **Memory.** The pairs of an edge and a face near it are worked out a part at a time, about 0.1 GB: two graded balls
    of 127,506 tetrahedra peak at 0.93 GB in all. The time still grows with the number of pairs: there about
    9 s for each of the two passes of a check, on a machine with other work.
  - Validation (`tests/galerkin/test_explicit_dynamics3d_crossings.py`; XW2 and most of XW3(c), about 8 minutes,
    are listed as slow in `tools/shards/added/galerkin-explicit-crossing-depth.json`: pull requests leave them out
    and main runs them):

| | case | criterion | result |
|---|---|---|---|
| XW1 | two plates 40 × 40 × 4 mm one element thick crossing at right angles, the upper falling at 1 m/s; 1, 2 and 4 cells across, the crossing 0, 0.25, 0.5 and 0.75 of a cell off a node line; as a pair and as self-contact | all 24 warn before the plates have passed by 2 mm | met, read with the true overlap (corrected 2027-01-02). 18 warn, at 1.1 to 1.2 ms, with a true overlap of 2.0 mm at the end. The 6 at offset 0 do not pass: a node line of each plate lies on the other's face, those nodes pair and hold, and the true overlap is 0 to 0.14 mm, so the silence is right. Recorded before as failing, with the plates going 1.4 to 1.8 mm into each other: that was the upper plate's lowest node beside the lower plate (above). Over the lower plate's footprint the upper plate's lowest node lies 0.88 to 1.01 mm below the lower plate's first top, because the lower plate gives way under the load; it is inside nothing |
| XW2 | a square bar of one cell (5 mm, 10 cells long) at 1 m/s into a block 30 mm in 6³ cells, 20 seeded placements, as a pair and as self-contact | every run that starts warns before the tip has passed 5 mm | **registered, not met as a test of the warning**: contact stops the bar in all 40 runs (its tip stays 0.7 to 1.5 mm above the block), so nothing passes and the silence is right. Post hoc: a bar 3 × 3 mm of one element along its 50 mm standing through the block with both ends outside, moving sideways, warns in 40 of 40 runs (the check before XW also: 40 of 40) |
| XW3 | (a) the pair tests D1 to D7, D3, the tipping and table cases, V1; (b) SC1 to SC9 and HO; (c) the review's correct runs: coarse/fine at cell ratios 5 and 8, above and below; drops of a 4³-cell cube flat, at 45, 80 and 88 degrees, tilted 3 and 2 degrees and on a corner; slides over an edge and side-on; three loose sheets pressed together; a sheet's bent corner | silent; the bent corner silent unless a run at twice the cells shows a bent skin node inside the flat part deeper than 0.25 of the reference length | (a) silent; (c) silent, pair and self-contact; the bent corner warns, and at 24 cells a bent node lies 0.73 mm inside the flat part (above 0.375 mm): the warning is right. **Registered, not met** for (b): SC3(e), dished and domed, warns at 33 and 35 outputs (its coarse face's edges lie 1.35 mm inside the fine block, a contact pressed deeper than a fine cell on purpose), and SC5(b) at one output before its stop (the arms passing through each other) |
| XW4 | V2 and SC8(a) | still warn | warn |
| XW5 | the check's cost | at most 1.5 times the check before XW on D17a and on D1 at 40 cells; at most 10 % of D1 | D1: 1.56 against 1.35 s (1.16 times), 8.3 % of the run. **Registered, not met**: D17a 3.92 against 1.44 s (2.7 times; 0.8 % of the run), measured with another run beside it. Measured beyond the registration: on self-contact over a whole skin the check is far dearer, 4.0 of 9.8 s on SC4's tube (41 %), since most skin edges near the contact have a chord. With the skip added after (Cost, above): D1 0.52 s, 4 % of the run; the tube unchanged; after the review's per-axis search (Cost, above), measured four runs at a time: D1 0.74 s, 3.8 % of the run; D17a 1.94 s, 0.4 % of the run (1.35 times the check before XW; the registered result stands); the tube 2.36 of 7.8 s (30 %) |
| XW6 | the results of every run | bit for bit unchanged | the digests of an elastic, a rigid-contact, a pair and a plastic run are unchanged |

  - Faults injected: the margin restored fails XW1; entry and exit not paired, `DEPTH` at 0, and the chord's
    length in place of its depth each fail XW3(c) (the flat drop warns); the self-contact distance without its
    excluded faces fails XW1 for self-contact. The inside-end rule left out was not caught by these cases, since
    none has an edge ending inside the other body without a pair at that end; the review's static case, a bar of
    one element whose lower nodes are moved 10.1 mm into a block with no pair, catches it (0 and 8 crossings as a
    pair, 8 and 8 as self-contact, none without the rule; added after the review).
- **Refused:**
  - two self-contact entries that share a face;
  - unknown or empty tags, a key that is not a tuple of two tags, a value that is not a `SurfacePair3D`, a pair
    declared twice (in either order);
  - mu < 0, text and live inputs;
  - an initial overlap deeper than 0.25 of the face's reference length (below): a node that lies in an element of
    the other body and has no pair, at any depth;
  - a starting pair deeper than 1e-3 of its face's reference length, with the depth and the spring energy it would
    start with in the message (a review found that 0.2 of a cell threw two cubes apart at 4.67 m/s from 1 m/s,
    22 times the kinetic energy, outside the books). A shallower overlap (a pressed start) forms its pairs: their
    force acts from t0, their energy is in the starting books and their frequency sets the first step; a node
    beyond a thin body's other face lies in none of its elements and is no overlap. (A review found that the first
    version took any rejection deeper than the element's height for the body's other side, so cubes overlapping by
    more than a cell passed through each other in silence.)
- A pair driven deeper than half its face's reference length stops the run with an `ExplicitDynamicsError` that
  names the node, the depth and the time: the bodies passed through each other.
- **Coarse curved patches** (registered 2026-12-23, post hoc). `ContactResolutionWarning` (for a rigid surface) or
  its subclass `PairResolutionWarning` (for a pair) is raised once per surface or pair when, at its largest
  force, the patch has fewer than 20 formed nodes (and face points; for a pair, the smaller nonzero count of its
  two passes) and is curved or not face to face: a rigid sphere, nodes whose reference normals bend by more than
  0.01 rad, or nodes whose reference normals are not antiparallel to the other side's within 0.01 rad (a body on
  its edge or corner). Such a patch is far stiffer than the continuum (below, D2); flat faces pressed face to
  face are silent at any size. Refine the faces where they touch, to about 10 cells across the contact radius
  for 5 % on the peak force.
  - The curvature test is an amendment, made after the registered rule misfired on flat contacts. That rule
    called a patch curved when the spread (max - min)/max of its penetrations exceeded 0.5 (or it had fewer than 4
    nodes). It fired on the D3 cubes (9 nodes, spread 0.70), on D7-t (1 node), and on tilted or wave-loaded rigid
    impacts (spread 0.51 to 0.77): a dynamic flat impact presses its nodes unevenly. The reference geometry does
    not change with the load.
  - A review then found two misses, fixed: the smaller pass of a pair was counted even when empty (a coarse ball
    on a plate forms its pairs in one pass only: silent at 2, 4 and 8 cells across), and a cube landing on its
    edge or corner was taken for a flat contact.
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
  The second amendment registered the rule and its tolerance and asked for runs at 1e-4 and 1e-2 of the reference
  length: D3 (with and without friction), D5 and D1 at 40 cells gave the same numbers to every printed digit as
  at 1e-3.
- **No rim hysteresis.** Amendment 3 (after D15) held a pair formed at the step before at the plane distance of its
  master face when its node went off the footprint, while it stayed penetrated and within RELEASE = 1 reference
  length of that face, and released it past that with its spring energy booked and named in a warning. A review
  found that a body sliding off an edge then no longer tips over: the nodes past the edge that press down as the
  block starts to turn are formed, penetrated and within one reference length, so they are held, and the table
  reaches one master cell too far (D17 below). The hold is not in the engine; the runs "with the hold" on this page
  used the code of amendment 3.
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
- **Search.** The candidates of a step are the nodes in the capture boxes of the triangles over the step,
  inflated by the largest nodal motion, 1e-3 of the reference length and the largest current penetration. The
  candidates per triangle stay constant with the surface size (D9-b).
  - A uniform grid (galerkin._contact_search) searches the boxes widened by a skin: 0.1 of the smallest reference
    length of the paired tags plus the largest current penetration (the search interval, registered in the
    second amendment).
  - The steps that follow test those candidates again against their own boxes, which gives exactly the pairs of
    a new search while the step's inflation and penetration plus twice the largest nodal displacement since the
    search stay within the widened ones. Past that the boxes are searched again. The rule uses the displacement
    since the search, not the registered accumulated speed times step, which bounds it.
  - Gate (met): on D1 at 40 cells and D4 (3 × 3 on 4 × 4), the pairs, weights, forces, stick forces and
    frequency of every step are the same to the bit as with a search every step, with 2 searches against 2,391
    and 2,780.
  - On the D13 model the search was not the cost: 2 searches against 49, and the step took 0.154 s either way.
    The closest points, the frames of the tags and the boxes take the time.

### Validation of contact between deformable bodies

Judged at commit de35252dd with the cases of tests/galerkin/explicit_pair_contact_cases.py, one OpenBLAS thread,
beside two or three other runs on four cores.

| | Check | Criterion | Measured |
|---|---|---|---|
| D1 | two steel bars 0.1 m, 5 mm square, 0.01 mm apart, one at 1 m/s; 1 x 1 on 2 x 2 cells across; 20, 40, 80 cells | finest: contact time (force above half of A rho c V/2) within 1 % of 2L/c, mean stress over the middle 80 % within 0.5 % of rho c V/2, bar a within 0.01 V of rest and bar b within 1 % of V, energy ≤ 1e-3; the velocity exchange improving | −0.36 %, −0.069 %, 0.0056 V and −0.56 %, 4.0e-5; bar a at 0.0174, 0.0094, 0.0056 V |
| D2 | Hertz impact of two equal elastic quarter balls, R = 1, approaching at 1e-3 c_0, graded toward the poles at a*/h = 4, 8 and 16 | finest: t_c within 3 % of 2.868 (m^2/(R* E*^2 V))^(1/5), 4 times the quarter peak within 5 % of 1.283 (E*^2 R* m^3 V^6)^(1/5), both errors decreasing | **registered, not met**: a*/h = 4: −35.8 % and +40.8 %; 8: −29.6 % and +41.1 %; 16: −18.5 % and +21.0 %; from 8 to 16 both errors decrease, from 4 to 8 the peak's does not; energy ≤ 5.4e-7 of the impact energy, restitution 0.991 to 1.001 |
| D3 | two free cubes meeting off-centre with spin | linear momentum to 1e-12, frictionless angular momentum to 1e-10; with friction its change within the derived residual sum dt sum abs(g) abs(F_t) | 3.3e-16, 2.4e-16; 6.71e-5 within 6.88e-5 |
| D4 | the contact patch test: two stacked blocks under a uniform pressure, started from the exact state; P_zz and the traction abs(sum of pair forces) over tributary area | on 3 x 3 on 4 x 4, 4 x 4 on 6 x 6 and 6 x 6 on 9 x 9 cells: stress within 6 %, traction RMS within 8 %; matching meshes within 1e-6 | 5.4 % and 4.3 %; **registered, not met** for the stress on 4 x 4 on 6 x 6, 6.39 % (traction 7.5 %); 4.0 % and 7.1 %; matching 3.6e-8 and 8.2e-8 |
| D4-g | matching but graded meshes (unequal tributary areas) | stress and traction within 1e-6 | 4.9e-7 and 4.5e-7 |
| D5 | D1 at 40 cells declared as (a, b) and (b, a) | bit-identical | identical |
| D6 | a block sliding at 1 m/s on a block on a frictionless plane, mu = 0.3, body force 100 m/s^2 | D_f within 2 % of m_r v0^2/2; mean deceleration within 3 % of mu N/m_r; energy ≤ 1e-3; horizontal momentum | +0.33 %, −0.25 %, 4.5e-4, 1.7e-15 |
| D7 | D1 at 40 cells mid-contact: the estimate against the finite-difference tangent with the pair springs | Δt_est ≤ Δt_true and ≥ 0.4 Δt_true; bounded at 0.99, growing at 1.01; the step used reported | 0.78; bounded, growing; used 0.19 |
| D7-t | a plate one element thick struck by a block, both plate faces paired | no node through, no pair with the far face; driven through, a named stop | met; stopped by name at 0.017 m in a 0.02 m plate |
| D8 | a rigid sphere smaller than the faces (0.1 m cube, 0.05 m cells, R = 0.02 m pressed 0.02 m) | a: the force within 25 % of the node-resolved mesh (0.05/8 m cells); b: no ContactResolutionWarning | a: **registered, not met**, 2,693 N against 913 N; b: the setup-time size warning this meant is gone (faces are checked). **Registered, not met** as written: a ContactResolutionWarning does fire, once, on the sphere's tag. It is the run-time patch warning added later (a curved patch below about five nodes across), and it is right here: the force is 2.9 times the resolved one (corrected 2027-01-02; this row said before that the warning was removed) |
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
+41 % and −30 % on the a*/h = 8 mesh both mean about 2.4 times the stiffness, +21 % and −18 % on the finest about 1.6 times. The theory's numbers were checked by hand (δ* = 0.00763,
a* = 0.0618, t_c = 22.45 R/c_0), the masses of the meshed balls are 0.9 % low, and the penalty's penetration at the
peak is about 0.4 % of δ*. The grading makes the first cell at the pole a*/h but leaves only about four cells within
3 a*, so the elastic field under the contact is likely under-resolved, which stiffens it. The finest mesh (41,472
tetrahedra, 2,435 s) halved both errors, as that cause predicts; resolving the field would take hundreds of
thousands of tetrahedra per ball. Next: a mesh fine and uniform up to about 5 a* around the
pole, graded beyond.

**D2, the cause (post hoc, reported).** The registered ladder is "graded toward the poles at a*/h = 4, 8 and 16";
the grading made only the first cell at the pole a*/h. Away from the pole the cells grow fast: 1, 1, 2 and 3 cells
lie inside the contact radius on the a*/h = 2, 4, 8 and 16 meshes, and the cell at the patch edge, h_e, is 1.89,
0.85, 0.80 and 0.52 a*. The same balls pressed quasi-statically (the far half of each moved rigidly over 20 R/c_0
ramps and holds, mass damping 2 c_0/R) carry, at the Hertz approach δ*, against F = 4/3 E* √R* δ^1.5 (δ corrected
by the half-space approach of the centre planes):

| mesh | contact | h_e/a* | force at δ* | at δ*/2 |
|---|---|---|---|---|
| a*/h = 2 | pair | 1.89 | +251 % | +325 % |
| a*/h = 2 | one ball on a rigid plane | 1.89 | +253 % | +330 % |
| a*/h = 4 | one ball on a rigid plane | 0.85 | +100 % | +170 % |
| a*/h = 8 | pair | 0.80 | +88 % | +113 % |
| a*/h = 16 | pair | 0.52 | +41 % | +52 % |

- The pair and the rigid plane agree to 1 % on the same mesh: the error is the balls' own stiffness under a patch
  of few cells, not the pair law. The excess follows h_e, and falls faster than h_e as it shrinks: 1.33, 1.18, 1.10
  and 0.80 times h_e/a* in stiffness on the four meshes; between the two finest, about h_e^1.7 in the static
  stiffness and h_e^1.55 on the dynamic peak force (+41 % to +21 %). Read from the finest pair, the peak force is
  within 5 % at about h_e = 0.2 a* (five cells across the contact radius); the warning's advice of ten cells keeps
  the first-order estimate, 0.45 h_e/a*.
- A fair D2 needs the patch resolved; D2b, registered after this, has a patch uniform to 2.5 a*. D2's verdict does
  not change.

**D15 and D16, measured (post hoc).**
- D15, the balance of two 0.1 m cubes meeting at 2 % of the bar speed (registered 2026-12-23, no bound): without the
  hysteresis 2.92, 3.01, 3.10 and 3.24 % of K0 at fixed steps 1, 1/2, 1/4 and 1/8 of the automatic one; 11.1, 9.8,
  2.9, 9.9 and 9.3 % at kappa = 0.25 to 4; 6.0, 2.9 and 1.7 % on 2, 4 and 8 cells. It is not the step: pairs dropped
  at the rim while penetrated and found again penetrated carried it (net +2.9 % of K0 against an end error of
  2.90 %; 0.36 % with the rim tolerance off).
- Under amendment 3 the gate (n = 4, kappa = 1: <= 5e-3 K0, not growing as the step is refined) is
  **registered, not met**: 4.45, 4.44 and 4.48 % at steps 1, 1/2 and 1/4. The hold removes the losses (0.06 % of K0
  left) and uncovers late first detections: nodes off the footprint and below the other face's plane slide under
  its rim as the faces spread and arrive penetrated (+4.6 %). Reported: 2.90 % (n = 2), 3.20 % (n = 8), 0.11 %
  (kappa = 0.25), 3.66 % (kappa = 4).
- D16, a block sliding off a table's edge under gravity: support force +0.58 % of m g while its centre of mass is
  over the table (bound 2 %; +0.22 % without the hysteresis), free fall after the last pair to 5e-12, balance 1.9e-5
  of the work of gravity, three pairs released with 1.1e-6 J. The registered sentence for b was ambiguous: read as
  "no force once the footprints overlap by at most RELEASE", forces of up to 1.9 N remain while the block pivots on
  the edge (not met; 2.2 N without the hysteresis); read as "no force once the footprints are apart by more than
  RELEASE", it is met (the last force at 0.757 s, as the trailing edge clears the table's edge).
- These D15 and D16 numbers under amendment 3 are with the hold. Without it (the engine), D16 gives a support
  force of +0.22 % of m g, 2.2 N while the block pivots on the edge, free fall to 5e-12 and a balance of 3.9e-5 of the
  work of gravity; D15 is the "without the hysteresis" line above.

**D17, a block tipping off a table's edge (post hoc, after the review of the hold).** Registered before its runs,
with D17a the review's case (its tolerance set knowing the review's numbers) and D17b held out. D16's table
(0.2 x 0.1 x 0.05 m, frictionless, gravity ramped in) at 25 and 12.5 mm cells; D17a a 50 mm cube (4 x 4 x 4 cells)
at 0.2 m/s, D17b a 100 x 50 x 50 mm block (8 x 4 x 4 cells) at 0.5 m/s. Measured: the tilt (the rotation of the
best rigid fit of the block's nodes) 40, 80, 120 and 140 ms after its centre of mass passes the edge, against a
rigid block on a fixed frictionless edge (planar dynamics, stiff penalty, RK4). Gate:
|theta - theta_rigid| <= max(0.1 theta_rigid, 0.5 deg) at all four times on both tables.

| case | rigid (deg) | engine, 25 / 12.5 mm cells | with the hold of amendment 3, 25 / 12.5 mm cells |
|---|---|---|---|
| D17a, 40 ms | 2.62 | 2.42 / 2.40 | 0.29 / 0.23 |
| D17a, 80 ms | 16.14 | 14.85 / 14.83 | 0.85 / 1.97 |
| D17a, 120 ms | 40.29 | 38.71 / 37.75 | 2.17 / 17.88 |
| D17a, 140 ms | 53.43 | 52.32 / 50.53 | 3.36 / 30.66 |
| D17b, 40 ms | 2.38 | 2.48 / 2.51 | 0.13 / 1.02 |
| D17b, 80 ms | 12.67 | 12.61 / 12.61 | 3.58 / 9.47 |
| D17b, 120 ms | 27.83 | 27.64 / 27.59 | 16.69 / 26.42 |
| D17b, 140 ms | 35.67 | 35.49 / 35.41 | 24.70 / 38.85 |

- The engine meets the gate in both cases on both tables; the hold fails it in both. The rigid reference matches
  the review's independent one (2.6, 16.1, 40.2, 53.4 deg for D17a).
- Energy balance in the engine: <= 2.5e-4 of the work of gravity. With the hold, 2 to 13 pairs are released past the
  rim, and D17b on the fine table reaches 4.1e-3.

**D13, measured.**
- Fast tests of this piece: 29 s (the engine tests 24 s, the pair unit tests and the search kernel's 5 s).
- Slow tests, 211 s in all: D1 66 s (budget 240 s), D6 59 s (120 s), D7 18 s (60 s); **registered, not met** for D4
  with D4-g, 68 s against 30 s.
- D2: **registered, not met**, 147 s, 580 s and 2,435 s against 300 s; the finest runs as a study.
- One step at 90,000 tetrahedra with 10,000 pair triangles: 0.187 s against 0.111 s without the pair, 1.69 times
  (bound 2), with the pairs formed. With the search skin, measured after the judgement with a second run beside
  it: 0.154 s against 0.106 s, 1.46 times, and 1.48 times with a search every step.
- The D4 test relaxes five mesh pairs for 60 axial transit times each; D2 needs thousands of steps on a mesh whose
  smallest cell is a*/16.
- Next: fewer relaxation transits for D4 once the relaxation on its unlike meshes is measured; for D2, the mesh
  named in its note.

### Self-contact

```python
# a U whose arms close on each other: one tag holding the whole skin, paired with itself
contact = {("skin", "skin"): ed.SurfacePair3D()}
```

- **Use.** A tag paired with itself is in contact with itself. Two tags of one connected body, `("arm_a", "arm_b")`,
  are self-contact on their union (named `"arm_a+arm_b"` in the messages). Tag every face that can touch; one tag
  over the whole skin is the simplest. Without it, a body that folds onto itself passes through itself without a
  word: `UndeclaredContactWarning` tests a body only against the others
  ([above](#bodies-that-meet-where-no-contact-is-declared)). Two self-contact entries may not share a face. Friction is as for pairs.
- **Method** (registration SC, version 3 and its final amendments; the rules marked post hoc came while the cases
  below crashed, before their criteria were judged):
  - each node of the tag against the tag's triangles except those that contain it, at half weight (each touching
    pair of nodes meets both ways, as the two passes of a pair);
  - only the triangles the node looks toward count: -n_v . n_T >= `FACING` (0.05), with n_v the node's
    angle-weighted normal. A node on the edge of two coplanar sides does not look toward the other part's side in
    their plane, and a corner landing on a corner looks toward the other's face (post hoc);
  - of those, the nearest decides. Behind it, the node pairs only if it lies in a tetrahedron that does not have it
    as a vertex and shares a vertex with the triangle (inside the body there), or within `FIRST_DEPTH` of the
    face's reference length behind the face, inside its footprint or beside it by at most `BESIDE` (0.02) of that
    length, and with no vertex of the face sharing an element with the node (a review's tapered blade: on a thin
    part the node lies a thickness behind its own back face, which can belong to a thicker element); beside it, it
    is taken against the face's plane (post hoc: the rims of coplanar sides, which the
    Poisson bulge sets about 1 % of a cell beside each other). Otherwise it is behind a face it is not inside of,
    as on the far side of a thin wall, and stays unpaired; but if it lies inside another part of the body all the
    same (in a tetrahedron that does not have it as a vertex), no face of that part was found and the run stops
    (`ExplicitDynamicsError`, or a refusal at the start). The test per candidate triangle, stricter than the
    registered test per node, was agreed with the reviewer before the first run: per node, the node's own dished
    neighbour would have been kept as the nearest. A node with no candidate at all is not looked for;
  - the spring is set as the pair forms and kept until it is released: k = kappa omega_0^2 (m/A)_min A_s / 2, with
    A_s the sum over the node's triangles of (A_i/3) max(0, -n_i . n_T) at the current normals and (m/A)_min the
    smallest m_a/A_a over the tag, A_a the node's largest projected area. Flat faces pressed face to face get the
    declared pair's springs; tagging more faces does not soften the contact;
  - a node that was in front of a face it looks toward at the step before and pairs deeper than `FIRST_DEPTH` of
    its reference length passed in one step: the run stops (`ExplicitDynamicsError`, "first found ... inside another
    part of its body"). A node that comes inside sideways, from beside the body, pairs at its depth (post hoc). So
    does a node first found deep because it was too far from any face at the step before (unfound): between
    `FIRST_DEPTH` and `STOP_DEPTH` such a node is not stopped (a review could not make a wrong run of it at closing
    speeds of 0.4 to 1.2 c: those runs stopped, warned, or kept their energy error below 1e-2). A formed pair deeper
    than `STOP_DEPTH` stops the run, as for pairs;
  - the crossing check leaves out the faces at an edge's own ends; `contact_impulse` stays the net over the mesh,
    zero for self-contact as for pairs: there is no per-body impulse.
- **Cost.** Up to about 3.8 times a run without contact on a small model whose nodes are nearly all on the skin
  (SC6(b)), and 2.1 to 2.5 times a declared pair on the same faces (SC6(a)); 1.44 times on 100,800 tetrahedra.
- **What the validation bears.** The rules marked post hoc, and their constants `FACING`, `BESIDE` and the sideways
  entry, were set on the same cases that judge them. SC1 to SC5 and SC9 show that these cases work, not that the
  constants hold elsewhere. A review's own cases, fixed without looking at the constants, agree with the declared
  pair: a 10 mm cube dropped at 1 m/s on a block as one tag, flat, tilted 3 degrees in two directions, at 80 and 88
  degrees, on an edge and on a corner, rebounds within 0.014 m/s of the pair in five of six and 0.024 m/s on the
  corner, with equal pair counts but for 28 against 29 at 3 degrees; a block sliding over an edge, and one striking
  side-on with 0.1 and 0.3 of a cell of height overlap, within 0.013 m/s at 2 to 4 m/s, energy errors at most
  1.3e-3. Those cases are not in the tests.
- **Held out** (HO, registered after the review and before any run, not used to set the constants; among the
  slow tests since the depth check (XW) lengthened the others): a 10 mm cube in 2 × 2 × 2 cells dropped at
  1 m/s onto a block 30 × 30 × 10 mm as one tag, against the declared pair (the cube's skin, the block's top); its
  final velocity within 0.03 m/s of the pair's (HO-a), both energy errors at most 1e-2 (HO-b), both rebounding
  (HO-c), the cube gone from the block at the end. The review amended the case after its first run: the cube
  1.3 mm in x and 0.7 mm in y off the centre, where its nodes had lain on the block's, and HO-c and the end
  condition added. The first run: flat 0.038 m/s, tilted 0.0048 (energy 2.4e-2), edge 0.0147, corner 0.0002. As
  amended: flat 0.0076 m/s, edge 0.0036, corner 0.0012, every energy error at most 2.1e-3, all rebounding and gone
  from the block. **Registered, not met**: tilted, 0.0325 m/s (0.881 against 0.849).
- **Validation** (`tests/galerkin/test_explicit_dynamics3d_self_contact.py`; SC3(b), SC3(e), SC6, SC9 and HO, about
  60 s, are listed as slow in `tools/shards/added/galerkin-explicit-self-contact.json`: pull requests leave them out
  and main runs them):

| | case | criterion | result |
|---|---|---|---|
| SC1 | U 30 × 5 × 30 mm, 2.5 mm cells, mirrored about its middle, arms closing at 3 m/s each, E 1 MPa; against its half model on a rigid plane at kappa 2 | the left half's momentum change within 3 %; its 5–95 % window within 5 %; the arm's final velocity within 3 % of 3 m/s; momentum to 1e-12 | −5.131e-3 against −5.139e-3 N s (0.16 %); 2.646 ms both; −1.8155 against −1.8140 m/s; 7.7e-16 |
| SC2 | the D3 cubes as one tag against the declared pair, mu = 0 and 0.3 | each cube's impulse within 1 %; centre velocities within 1 % of 1 m/s; displacements within 2 %; momentum; energy 1e-2; largest frequency within 1 %; the tag in the other order within 1e-6; the springs' sum at the largest force within 1 % | 2.7e-6 / 1.7e-5; 4.0e-6 / 2.9e-5 m/s; 0.04 / 0.07 %; 4e-16, angular 3.1e-16 / 6.71e-5 under its bound 6.87e-5; 1.0e-3; 0.0 %; 0; 0.10 %. Post hoc: `BESIDE` was 0.25 first, which paired nodes of the larger face beside the smaller and missed (c), (f), (h); 0.02 was set from the U's bulge |
| SC3 | a cantilever 20 × 2 × 2 cells thrown at its tip (and graded 1 to 5 mm), a plate one element thick bent, an L at rest; a 1 mm skin pressed 1.35 mm into a 5 mm face, dished and domed; post hoc, from a review, a blade 50 × 10 mm one element thick tapering from 0.2 or 0.25 mm to 6 mm, at rest, and (the review's) bent at 1 m/s at its thin end with its first two rows squeezed at 2 m/s, E 1 MPa | no pair, motion as without contact to 1e-12; no force; every pressed node paired with the face below | no pair and no difference in all; L: no force over 460 steps; 100 % of the fine nodes paired at 1.35 mm, both shapes; the blade starts and forms no pair, and bent moves as without contact (before the element-neighbour rule: refused at the start, 3 nodes 0.2 mm into its own back face; bent, 3 false pairs, 38 % off, energy error 0.98) |
| SC4 | a tube (r 10 mm, wall 1 mm, 3,072 tetrahedra, E 1e5 Pa) thrown flat at 3 m/s per half, kappa 4, safety_factor 0.5 | the inner walls above 1.5 times a slab pair's gap; no crossing warning; energy 1e-2; the control beyond 5 times the bound; one step's approach at most 0.5 `FIRST_DEPTH` of the reference length | −105 µm against −138 µm; none; 7.5e-3; −2.58 mm (18.7 times); **registered, not met**: 75 µm against 62 µm (the case is not changed) |
| SC5 | U arms overlapping at the start by 0.2, 0.6, 1.5 cells; arms at kappa 0.01; arms one step apart at 0.5 and 2 times the speed of a step of `FIRST_DEPTH` | refused with the depth; stopped; pairs form at the slow speed, the fast run stops at its first step | refused (0.49, 1.47 mm; at 1.5 cells 2.83 mm, no face of the other part found); stopped at 1.37 mm; 24 slots at 5.2 m/s, stopped at 1.06 mm at 20.9 m/s |
| SC6 | the cost | SC2's tag at most 2 times its pair per step; the cantilever at most 2 times no contact; 1e5 tetrahedra reported | **registered, not met**: 2.1 to 2.5 over repeated medians of three (a first measurement gave 1.55 with the pair timed cold); **registered, not met**: 3.83 (the reviewer expected it); 234 against 163 ms/step on 100,800 tetrahedra (1.44) |
| SC7 | runs without self-contact | bit for bit | the digests of an elastic, a rigid-contact, a pair and a plastic run are unchanged |
| SC8 | the V2 crossing beams as one tag; as one body, joined by a post | warns | warns (6 edges at 3 ms); **registered, not met, not built**: the beams' far ends are 50 mm apart in x and in y, which a straight post cannot join |
| SC9 | a flat strip 100 × 10 × 2 mm (40 × 4 × 2 cells, E 1e5 Pa) folded by turning its halves (3 m/s at the ends, chosen on the control and the slab reference) | above 1.5 times a slab pair's gap; energy 1e-2; the control beyond 5 times the bound | −0.26 mm against −0.52 mm; 2.6e-4; −24 mm (46 times) |

- **Faults injected.** Each named test fails under its fault: the element test removed (SC3(c)); springs at full
  weight (SC2); the force on the slave node only (SC1, SC2); the crossing exclusion widened to every face (SC8);
  the nearest taken before the facing test (SC3(e)); the area over the whole skin (SC2); the element-neighbour
  rule left out (SC3, the blade). **Not caught**: no
  one-ring exclusion, since a node does not look toward its own triangles and the facing test leaves them out too.
- **Limits.** No edge-to-edge self-contact; a crossing between the nodes is named by `EdgeCrossingWarning` (above); the edges at a node that pairs are not checked, and XW1 found no passage there. A node does not pair with a triangle
  that contains it, nor with one it does not look toward (-n_v . n_T below 0.05): the flanks of a fold sharper than
  a cell at a vertex, or of a notch that meets at its root, are not seen. The facing and beside tolerances are
  fixed numbers, set on the cases above. Next to the root of a fold the element holding a node can share a
  vertex with the node's own neighbours, and then the nearest of them may be taken.

## Bulk viscosity

`solve_explicit_dynamics_3d(..., artificial_viscosity=ArtificialViscosity())` adds a bulk (artificial) viscosity for
shocks. The default `None` leaves it off and the code path is not entered: every run without it is bit-identical to
the engine before it (BV1).

```python
from galerkin.explicit_dynamics3d import ArtificialViscosity

result = solve_explicit_dynamics_3d(mesh, ..., model=J2Plasticity(...),
                                    artificial_viscosity=ArtificialViscosity())   # 0.06 and 1.2
print(result.viscous_dissipated_energy[-1])
```

**When to use it.** For shocks: velocity steps, impacts faster than about 1 % of the bar speed sqrt(E/rho), and
plastic fronts behind them. It is not for wave propagation: on a smooth elastic pulse it takes amplitude that the
scheme keeps without it (BV4 below).

- **Benefits.** Behind a 400 m/s shock in aluminium the plastic strain is +3.4 % off on 400 cells against +10.1 %
  without the option, and +13.4 % against +29.7 % on 100 cells. At 1,000 m/s it is +13.1 % against +175 %.
- **Costs.** The shock front is wider (7 cells against 5). A smooth pulse loses amplitude: over ten wavelengths
  at 20 cells per wavelength, 0.829 of its peak remains against 0.905 without. The step is smaller by
  `sqrt(1 + xi^2) - xi`, about 0.94 at rest and less in compression. A step costs up to 1.25 times as much with the
  default law, 1.05 times with J2.

### Method

- **Pressure.** Per element, from the volumetric strain rate of the step `d = Delta ln J / Delta t`,
  `q = rho0/J l (C_q^2 l d^2 - C_l c d)` in compression (`d < 0`) and `q = 0` otherwise. This is the
  von Neumann-Richtmyer quadratic term with a linear term (Wilkins 1980).
  - `l` is the element's smallest current height, `3 V / ` its largest face area (faces by Nanson's formula).
  - `c = sqrt((lambda + 2 mu)/rho0)` is its dilatational speed at the reference state.
  - `C_l = linear_bulk_viscosity_coefficient` (default 0.06) and `C_q = quadratic_bulk_viscosity_coefficient`
    (default 1.2). Both are dimensionless, finite and >= 0; text and JAX or PyTorch values are refused.
- **Force.** `-q J F^-T` is added to the first Piola stress. It is computed from the step that ends at a state and
  used at that state's force evaluation, half a step behind the velocity, as for any velocity-dependent force in
  central differences.
- **Energy.** Its work, trapezoidal on each step's motion, is all dissipated: `viscous_dissipated_energy` (S) J, in
  the balance beside the plastic and damping terms.
- **Step.** The element bound is kept and the step is cut by the damping of the highest mode,
  `dt <= (2/omega_max)(sqrt(1 + xi^2) - xi)` with `xi = max(C_l + 2 C_q^2 l |d| / c)` over the elements in
  compression (`C_l` when none is).

### Validation of bulk viscosity

Registered before the code. The shock case: a bar 0.1 m long and 1 mm square, one cell across, its lateral
displacements held (uniaxial strain); E = 70 GPa, nu = 0.33, rho = 2,700 kg/m^3, yield stress 300 MPa, linear
hardening 0.7 GPa, nodal volume. At rest, its face x = 0 is driven at +V (prescribed velocity) to 9 us. Measured:
the mean equivalent plastic strain of the elements between 0.1 L and 0.3 L, against
`2 mu (e_f - e_Y)/(3 mu + H)` behind the plastic shock of the exact two-shock solution (0.046653 at 400 m/s,
0.014843 at 150 m/s, 0.12000 at 1,000 m/s). The registration had the bar strike a rigid wall; a driven face gives
the same velocity step in the wall's frame.

| | Check | Bound | Result |
|---|---|---|---|
| BV1 | off is unchanged | digests bit-identical | met: elastic, rigid-contact, pair-contact and plastic runs |
| BV2 | 400 m/s, 100, 200, 400 cells | within 3 % on 400 cells; errors decreasing | **registered, not met**: +13.4, +5.8, +3.44 % (decreasing); without the option +29.7, +17.0, +10.1 % |
| BV2 | 1,000 m/s, 200 and 400 cells | reported | +20.4 and +13.1 %; without the option +174 and +175 % |
| BV3 | width of the front, 400 cells, 400 m/s | 10-90 % rise over 3 to 5 cells | **registered, not met**: 7 cells (5 without the option) |
| BV4 | smooth elastic pulse, 20 cells per wavelength, 10 wavelengths | amplitude loss < 1 %; arrival within 1 % | **registered, not met**: 0.829 of the peak, arrival +1.13 %; without the option 0.905 and +1.35 % |
| BV5 | 150 m/s ramped over 10 element transits, 400 cells | no further off than without | met: +2.16 % against +4.76 % (100 and 200 cells: +4.08 and +3.79 % against +5.90 and +6.46 %) |
| BV6 | energy balance, BV2 and BV4 | <= 1e-3 of the input | met: <= 2.8e-4 |
| BV7 | the step at a compressed state | estimate <= true step and >= 0.4 of it | met with a deviation (below): 0.439 |
| BV8 | refusals | negative, non-finite, text and live factors | met |
| BV9 | cost of a step at 105,456 tetrahedra | <= 1.25 times without | met: 1.23 to 1.25 (default law), 1.05 (J2) |
| BV10 | determinism | repeated runs bit-identical | met |

- **BV4 is a fault of the registered case, not of the option alone.** Without the option the scheme keeps only
  0.905 of the pulse (its dispersion at 20 cells per wavelength), so a 1 % bound cannot be met with any viscosity.
  The option adds a further 8 % loss. Use it for shocks, not to carry waves.
- **BV2 and BV3.** The error on 400 cells is 3.44 % against 3 %, and the front is 7 cells wide: the defaults widen
  it more than registered. Both are left as measured; the factors are not tuned to the case.
- **BV7, deviation (allowed before the run).** The true step was found as the spectral radius of the step map by
  finite differences on an elastic state compressed at the BV2 rate, with the compression set of the elements held
  (the set flips with rounding at a neutral mode and spoils the bisection): true 1.516e-7 s, estimate 6.66e-8 s,
  0.439. One plastic run at the mapped true step stayed stable, with an energy error of 1.07e-3, just above BV6's
  bound. A defect injected into the step factor (`C_q^2` instead of `2 C_q^2` in `xi`) gave 0.448 and was not
  caught.
- **BV9, method, post hoc.** Whole-run timings swung by a factor of two with the machine's load. The ratio is
  measured inside each run: the run's time over the run's time less the time of the viscous step (three runs, 20
  steps each, every element in compression).
- Tests: refusals, the books, the step factor, determinism and the coarse shock (fast); the shock ladder, the ramped
  load and the pulse (slow).
- Sources: J. von Neumann and R. D. Richtmyer, J. Appl. Phys. 21 (1950) 232-237; M. L. Wilkins, J. Comput. Phys. 36
  (1980) 281-303; D. J. Benson, Comput. Methods Appl. Mech. Eng. 99 (1992) 235-394 (the step with viscosity).

## Stress output

```python
r = ed.solve_explicit_dynamics_3d(mesh, ..., stress_output=True, stress_points=[[0.5, 0.025, 0.025]])
r.cauchy_stress          # (S, T, 6) Pa: xx, yy, zz, yz, xz, xy
r.von_mises_stress       # (S, T) Pa
r.stress_history.time, r.stress_history.cauchy_stress     # (K,), (K, P, 6): every step kept
ed.nodal_average(mesh, r.cauchy_stress[-1])               # (N, 6): smoothing
```

Registration ST, 2026-12-25, version 2 with its review and an amendment of the same day (below). It is off by
default, and a run without it is unchanged bit for bit. What P1 stresses are worth: on a thick cylinder under
pressure, eight layers through the wall leave 6 to 10 % of the pressure as rms error (ST3).

- **What it is.** `cauchy_stress` is the Cauchy (true) stress in the current configuration, on the global axes,
  in the order xx, yy, zz, yz, xz, xy. `von_mises_stress` is sqrt(3/2 s:s) of it.
- **Where it lives.** A linear tetrahedron has one integration point, so each value belongs to an element.
- **With `J2Plasticity`.**
  - The stress is p I + dev(tau)/J_n: p is the nodal-volume mean stress, as in `pressure`, and J_n is the volume
    ratio the model feels, the mean of the element's nodal ratios.
  - The element volumes of the plastic body swing, and only their nodal means have a meaning. On the Taylor bar the
    element J runs from 0.6 to 1.3 between neighbours, while J_n stays within 2.5 % of 1.
  - Amended after the results (2026-12-25, code review). The first version divided the deviator by the element's
    own J, which put that noise into the von Mises stress: 62 % too high next to an element as much too low.
  - The model's yield stress is a **Kirchhoff** stress, so the Cauchy von Mises stress lies above sigma_y + H ep
    by 1/J_n. On the Taylor bar that is at most 2.55 %.
  - `equivalent_plastic_strain` is given beside the stress, also for elastic runs (zeros).
- **Not in it.** The bulk viscosity's pressure and the damping force.
- **Interpolated outputs.** An output between two steps takes the tensor interpolated linearly between the two
  steps' own values, and the von Mises stress of that tensor. The tensor is not evaluated at the Hermite
  displacement, because the plastic state exists only at steps. Do not compute the stress from the displacement
  of such an output and expect the same: with motion at the scale of single elements they differ by 4 to 5 %.
- **Nodal values.** `nodal_average(mesh, values)` is the volume-weighted mean of the elements around each node.
  This is smoothing, not recovery: it is exact for a homogeneous field and first order otherwise. At a surface it
  is one-sided, and that is where the largest stress usually is.
- **History.** `stress_points` are reference positions. Each is held by the tetrahedron that contains it; a point
  in no tetrahedron is refused.
  - `stress_history` keeps the stress there at every step kept. A rollback drops its steps, and a resumed run
    carries it.
  - When a run ends early, the last valid state is the last snapshot and the last history step.
  - At an output that falls on a step, the history equals the snapshot.
- **Cost.**
  - Memory: 56 B per element per snapshot (48 for the tensor, 8 for von Mises). For example, 100 snapshots of
    10⁵ tetrahedra take 56 MB.
  - Time: on C1 at n = 160, the run took 89.9 s with the output against about 80 s without (one run each). The
    history at 10 points was within the noise (80.2 s).

| | case | criterion | result |
|---|---|---|---|
| ST1 | a cube of 2³ cells under a homogeneous F at rest: a stretch of 1.2, a shear of 0.5, that shear rotated 40° about [1, 2, 3], J = 0.8 hydrostatic, three unlike stretches with a rotation and a shear; Mooney–Rivlin and Ogden at the stretch | every element within 1e-12 of the closed form written apart; the rotated stress R σ Rᵀ with the same von Mises | met (about 4e-15) |
| ST2 | a bar 0.1 × 0.01 × 0.01 m in 20 × 2 × 2 cells stretched to 1.1 over 40 transits and held for 20, damped at 0.5 π c/L | at rest (K < 1e-6 W); σ_xx in the middle within 1 % of the free-sided Neo-Hookean bar; σ_yy, σ_zz below 1 % of it | met: K/W 1.3e-9, 5.6e-5 and 1.6e-5 |
| ST3 | a thick cylinder a = 10, b = 20 mm in plane strain (ν = 0.3), inner pressure ramped over 30 transits and held for 30; (nr, nt) = (2, 24), (4, 48), (8, 96) | the rms of (σ − Lamé at each element's centroid radius)/p at most 5 % on the finest mesh, decreasing; the nodal average decreasing | decreasing, the nodal average too (rr 0.352, 0.159, 0.065; tt 0.210, 0.081, 0.032). **Registered, not met**: on the finest mesh σ_rr 7.4 % and σ_θθ 10.2 % of p (24.9, 13.9, 7.4 % and 32.7, 19.3, 10.2 %: first order, as P1 stresses are). The rms is over all elements: the band 1.5 ± 0.1 named first has no centroid on the coarsest mesh. In the review's band 1.5 ± 0.25 (144, 576 and 2,304 elements): rr 13.1, 10.9, 5.9 % and tt 22.3, 14.6, 7.7 %, also above 5 % |
| ST4 | D3's cubes in contact and the Taylor bar, each run as given and rotated by Q (40° about [1, 2, 3]) | σ' = Q σ Qᵀ and the von Mises stress unchanged: 1e-9 of the largest stress up to the first contact, 1e-6 to the end | met: 2.1e-13 and 8.6e-12 over the whole runs |
| ST5 | (a) the ST2 bar with J2 and linear hardening (σ_y = 0.01 E, H = 0.1 E); (b) the Taylor bar | (a) at rest, J_n × von Mises within 1 % of σ_y + H ep in the yielded elements; (b) J_n × von Mises at most σ_y + H ep + 1e-6 σ_y | (b) met (J_n × von Mises within 1e-15 of the flow stress; largest 1/J_n 1.0255), and the flowing elements lie on it. Amended: judged with J_n, not the element's J (above). **Registered, not met** for (a): K/W is 1.4e-6 at the end, against 1e-6, and J_n × von Mises lies 0.908 to 1.000 of the flow stress. The elements unloaded elastically while the damping took out the ramp's overshoot; every element is yielded, and none lies above |
| ST6 | (a) the plastic bar with output intervals of unlike lengths and two points; (b) C1 at n = 160 with 10 outputs and a point at mid-bar; (c) a crushed cube with rollbacks that ends at an inverted element | (a) the history equals the snapshot at a step and the linear interpolation between; (b) the history's peak within 2 % of ρ c V0; (c) the history holds the kept steps only and ends at the last valid state | met: (b) 0.99991, against 0.840 in the snapshots |
| ST7 | the cost | (a) 56 B per element per snapshot; (b) a snapshot's stress at most one internal-force evaluation (48,000 tetrahedra); (c) a history at 10 points at most 5 % of C1 at n = 160; (d) the output off is free | (a) met; (c) met (80.2 s against 81.4 and 79.4 s); (d) met (the digests). **Registered, not met** for (b): elastic 1.07 times, plastic 0.02 |
| ST8 | the results | bit for bit unchanged, with the output off and on | the digests of the six reference runs are unchanged, both ways |
| ST9 | faults injected | each fails a named test | 7 of 7: the element's own J for the plastic deviator fails ST5(a) and (b); Kirchhoff in place of Cauchy and C in place of B fail ST1; the Voigt order swapped fails ST1 and ST4; the plastic stress taken from the state before the return fails ST5(b); the interpolated output from the displacement fails ST6(a); the history not dropped at a rollback fails ST6(c) |
| ST10 | the plastic bar interrupted at step 30 and resumed from its file | equal to an uninterrupted run, the history included, bit for bit | met |

Validation: `tests/galerkin/test_explicit_dynamics3d_stress.py`. ST6(b), about 31 s, is listed as slow.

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
  reduced integration, hourglass control or mixed formulation. A run gives a `LockingWarning` when, at the output with the most strain
  energy, more than 7 % of a body's energy lies in the stress jumps between its elements
  ([the estimate](structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff), here on the stress of the Green strain, which does
  not turn with the body). It is not judged once the material has yielded, nor where
  the strain energy stays below 10 % of the largest stored energy (a body that all but moves as a rigid one), nor where a contact patch already warns that it is too coarse, nor from outputs that miss the
  largest deformation, nor is a bending seen beside a strong pull.
- **Waves shorter than the mesh carries.** With linear elements and a lumped mass a short wave falls behind a long one, so that a pulse
  spreads and its peak falls: in a bar of 200 elements a smooth pulse 6, 10 and 16 elements long kept 0.52, 0.78 and 0.97 of its peak, and
  one that enters a slower material becomes shorter there. A run gives a `WavelengthWarning` when a wave of the middle frequency of a
  load or a prescribed motion (half of the spectral energy of its history lies above it) falls behind by more than 0.05 rad on one way
  through the body, (k h)²/24 · k L summed over the regions. The wave speed is that of a bar, √(E/ρ). It is the slower shear speed
  √(G/ρ) when more than a tenth of the drive's square is along the face it acts on (a body force: along the held faces), about 18° from
  the normal. A pulse or vibration that stands on a steadier load is looked at by itself, its lag times its part of the load. A uniform
  body force counts by the velocity that it gives while a wave crosses the body and returns, and only in directions that a face is held in.
  In 40 random bars of one or two materials all 16 whose peak was more than
  10 % off were reported, and 3 of the 16 within 3 %; two of those three arrived late, with the right peak.
  In 36 random blocks of 8 to 14 elements a side, loaded on one face along its normal, across it or slanted and compared with elements of
  half the size, 13 of the 17 whose peak differed by more than 10 % were reported, and 1 of the 7 within 3 %. The 4 not reported (by 11 to
  25 %) all had a load with sudden edges: the middle frequency follows the length of a load, not how fast it comes on. None with a smooth pulse or a few cycles was missed. A
  `mechanics.explicit_dynamics3d` document says of such a load that [its front rings](../simcase/mechanics_explicit3d.md#step-fronts-ring).
  **Registered criterion not met:** at most 10 % of the bars right within 3 % were to be reported, and none of the blocks off by more
  than 10 % missed.
  In 40 new random bars with a pulse, a burst or a vibration on a steady traction all 4 off by more than 10 % were reported, and with 20
  held bars under such body forces 1 of the 28 whose whole history was right within 5 %.
  A steady load, however suddenly applied, is not reported, though its front is smeared all the same. Impacts, initial velocities, moving
  rigid surfaces and later reflections are not looked at: there, compare two meshes.
- **Strain-energy rounding at small strain.** The energy functions of `hyperelasticity3d` are reused
  unchanged. `W = mu/2 (tr C - 3) - mu ln J + ...` cancels to O(eps^2), so W carries a relative rounding error
  of about eps_mach/eps^2: about 1e-2 at a strain of 1e-7. The forces are unaffected, but the energy balance
  cannot be judged below strains of about 1e-4.
- **The estimate is conservative on distorted meshes.** The element bound is 0.85 of the true limit on the
  C5 bar, 0.73 on the regular cube and 0.40 on the cube with perturbed nodes. A distorted mesh therefore
  takes more steps than it needs.
- Dead loads only (no follower pressure), no rate dependence, no thermal coupling, no mass scaling and no
  subcycling. Damping is mass-proportional only.
- **Plasticity** is J2 with isotropic hardening (above): no kinematic hardening, no rate dependence, no heating from
  plastic work, no damage. The nodal volume is the default; the plain element locks in plastic flow, and a run
  with `nodal_volume=False` that yields ends with a `PlasticLockingWarning` (a review found a Taylor foot spread of
  1.59 mm against 4.18 mm, without a word).
  - One `J2Plasticity` serves every region: the elastic constants can differ per region, the yield stress and the
    hardening cannot, and no region can stay elastic.
  - The stress tensor and the von Mises stress are given with `stress_output=True` ([Stress output](#stress-output)):
    the yield stress is a Kirchhoff stress, so the Cauchy von Mises stress lies above it by 1/J_n, the nodal volume
    ratio.
- **Bulk viscosity is optional and off by default.** Without it, the ringing behind a strong shock is locked into
  `equivalent_plastic_strain` and the energy balance does not show it (+10.1 % on 400 cells at 400 m/s in the case
  above, +175 % at 1,000 m/s). With it the shock is spread over about 7 cells and a smooth wave loses amplitude
  ([Bulk viscosity](#bulk-viscosity)). For impacts without it, ramp the velocity over a few transit times of an
  element. There is no hourglass or shear viscosity.
- **A yielding start.** An `initial_displacement` beyond yield is returned at the start: its plastic strain is
  `equivalent_plastic_strain[0]` and the books start from the returned elastic energy. The plastic work of that
  return is done before `time[0]` and is not booked.
- **Contact** is node-to-surface penalty contact with prescribed rigid planes and spheres, and two-pass
  node-to-face penalty contact between declared pairs of face tags (deformable bodies, above). Self-contact
  (below) leaves out what its node's own faces do not look toward. There is no edge-to-edge contact (two crossing edges with no node inside a face pass each other without
  force; a deep crossing is named, above; the edges at a node that pairs are not checked), no mortar formulation, no triangulated or rotating rigid surfaces, no free rigid impactor and no
  adhesion. Between unlike meshes the interface traction is not exact (up to 6.4 % in the patch test, above).
  Only the declared tags are searched: a body that slides in sideways past the rim of the other tag is never
  found (a review: no force, a final overlap of 8 × 6 mm). Tag every face that can touch. A node of one body found
  deep inside another with no pair holding it is named by `UndeclaredContactWarning`
  ([above](#bodies-that-meet-where-no-contact-is-declared)), except for a body folding onto itself.
  The contact pressure is nodal force over nodal area, not a continuous field. Steady frictional sliding is
  dynamically unstable in this model (above). The mean friction force is right to 1 to 3 %,
  but the local contact pressure history in long sliding is not.
- **Pairs dropped at a rim.** Without rim hysteresis (above), a pair whose node slides off the other face's
  footprint while penetrated is dropped and may be found again penetrated: two cubes meeting at 2 % of the bar speed
  keep a balance error of 2.9 % of their kinetic energy at the step of the run, 6.0 % on 2 cells (D15). The
  off-centre spinning cubes of D3 keep 1.3e-3 and 8.8e-4 of theirs on 2 and 4 cells (over three transits). Such runs
  end with an `EnergyBalanceWarning` (D15 at 4 cells: 2.9 % of K0).
- **Spheres smaller than the faces.** A sphere whose radius is below twice the largest edge of its contact faces is
  checked against the faces as well as the nodes: the closest point of each triangle to the centre, frictionless.
  It then cannot enter between the nodes. Its force is not accurate on such a mesh: a 0.1 m cube with 0.05 m cells,
  pressed 0.02 m by a sphere of radius 0.02 m, carries 2,693 N, against 913 N on 16 x 16 x 16 cells; Hertz gives
  about 590 N. Refine the faces to edges of at most half the radius.
- One process, one thread for the element loops (NumPy vectorised): about 0.14 s per step at 105,456
  tetrahedra on a 4-core Linux machine, including the re-estimates.
