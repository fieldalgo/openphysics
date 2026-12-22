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
rise stays at 2.4e-6 or less.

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
- Dead loads only (no follower pressure), no contact, no plasticity or rate dependence, no thermal coupling,
  no mass scaling and no subcycling. Damping is mass-proportional only.
- One process, one thread for the element loops (NumPy vectorised): about 0.14 s per step at 105,456
  tetrahedra on a 4-core Linux machine, including the re-estimates.
