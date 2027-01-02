# 2D level sets and two-phase flow with surface tension

**English** | [한국어](../../locales/ko/pages/packages/galerkin/level_set.md)

`galerkin.level_set` is galerkin's first multiphase capability. It covers a level-set interface, its advection and
redistancing, and incompressible two-phase flow with surface tension and gravity on Taylor–Hood triangles, in SI
units, per metre of depth.

```python
from galerkin.level_set import advect_level_set, redistance_level_set, solve_two_phase_flow
```

## Formulation

**Level set.**
- **Space.** `phi` lives on the P2 Lagrange space of the mesh, the degrees of freedom of the Taylor–Hood velocity
  (the nodes, then the edge midpoints). The inside phase is `phi < 0` and the outside phase is `phi > 0`.
- **Interface geometry.** Areas, centroids, interface length and the zero contour are those of `phi`'s
  piecewise-linear interpolant on the 4 sub-triangles of each triangle (its vertices and edge midpoints), integrated
  exactly.
- **Advection.** `phi_t + u . grad phi = 0` by Galerkin with SUPG. The stabilization is `tau = h_K / (2 |u|)` per
  element, with `h_K` the longest edge and `|u|` the largest quadrature-point speed. Time stepping is Crank–Nicolson,
  one sparse LU per step. No inflow value is imposed.
- **Redistancing.** Every degree of freedom gets the exact distance to the zero contour of the piecewise-linear
  interpolant, and `phi`'s sign is kept. The contour therefore moves only by that linearization (`O(h^2)`).
  `area_correction=True` then adds the constant that restores the initial inside area (a secant iteration).

**Two-phase flow.**
- **Flow solver.** As in [2D transient Navier–Stokes](transient_navier_stokes.md): Taylor–Hood P2/P1, BDF2 after
  one backward Euler step, and Newton in every step to a normalized residual of 1e-10 and [a converged velocity](transient_navier_stokes.md#convergence-of-the-velocity-in-a-step) (at most 10 solves).
- **Phase properties.** Density and viscosity are evaluated at the quadrature points as
  `rho = rho_out + (rho_in - rho_out)(1 - H_eps(phi))`, and the same for `mu`. The smoothed Heaviside is
  `H_eps = (1 + phi/eps + sin(pi phi/eps)/pi)/2` on `|phi| <= eps`, with `eps = 1.5 h` (h the longest mesh edge).
- **Surface tension.** The smoothed-delta Laplace–Beltrami form `-sigma int (I - n n) : grad v delta_eps(phi) dx`,
  with `n = grad phi / |grad phi|`. It equals `sigma kappa n delta` after integration by parts and needs no
  curvature. It is explicit: it uses `phi` at the new time.
- **Gravity.** The body force is `rho(phi) g`.
- **Boundaries.**
  - `prescribed_velocity` holds both velocity components.
  - `slip_walls` are straight walls parallel to an axis, with zero normal velocity and zero tangential traction.
  - Other boundaries are traction-free.
  - A domain closed by walls fixes the pressure by its mean. `solve_two_phase_flow` does not check that velocities prescribed on
    the whole boundary carry zero net flux; the other flow solvers [do](stokes.md#inputs).
- **One time step.**
  1. Advance `phi` with the velocity extrapolated as `2 u^n - u^(n-1)` (`u^0` on the first step).
  2. Redistance every `reinitialization_interval` steps.
  3. Solve the flow with the new phase.

**Time-step limit.** The surface tension is explicit, so the time step must stay below the capillary bound
`sqrt(rho_mean h^3 / (2 pi sigma))` and the viscous-capillary bound of order `mu h / sigma`. Above them the
spurious currents grow without bound (see L5 below). `solve_two_phase_flow` refuses a step above the capillary
bound with a named error; `capillary_time_step="warn"` runs it with a warning, and
`surface_tension_scheme="semi_implicit"` warns instead of refusing. The viscous-capillary bound is not checked.

**Options (stage 2).** Every default keeps the behaviour above.
- **`surface_tension_scheme="semi_implicit"`** adds the implicit part of the interface moved by the new velocity:
  `+ dt sigma int delta_eps (grad(u - u*) P) : (grad v P) dx`, with `P = I - n n` and `u*` the extrapolated velocity
  that advected `phi`. It is symmetric and positive semi-definite in `u`, and vanishes when `u = u*`.
  **Limitation: it delays spurious currents, it does not stop them.** On the static bubble at n = 40 over 100 steps
  the capillary number reaches 0.021 at dt = 0.01, 0.10 at dt = 0.02 and 0.13 at dt = 0.05, against 5.6e-4 after the
  first 10 steps at dt = 0.01 (G1, G2 below). On an oscillating drop at 3.1 times the capillary bound the shape
  does not oscillate as it should (G3). Keep the step below the explicit capillary bound for runs longer than
  a few tens of steps; use larger steps only for short runs, and check the spurious velocity of the run itself.
- **`redistancing="interface_preserving"`** (also on `advect_level_set` and `redistance_level_set`) keeps the
  values on the sub-triangles that the zero contour cuts. Redistancing then leaves the contour and the area exactly
  unchanged. It is not better in every flow: [which redistancing for which flow](#which-redistancing-for-which-flow).
- **`newton_jacobian="reused"`** factorizes the Newton Jacobian once per time step and iterates Newton corrections
  with it. It refactorizes when a correction contracts the residual less than tenfold, with the same stop and
  10-solve cap.

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a galerkin `Mesh` in m; crossed ("union jack") meshes keep mirror symmetry |
| `time` | (S+1,) s, uniformly spaced ([to rounding](transient_eddy_current.md#time-grid)) |
| `advection_velocity` | (`advect_level_set`) callback `(x, y, t) -> (..., 2)` m/s, read at the middle of each step |
| `initial_level_set`, `level_set` | (N+E,) m at the P2 dofs or a callback `(x, y) -> m`; both phases present; best a signed distance |
| `mass_density`, `dynamic_viscosity` | pairs (inside, outside), kg/m^3 and Pa s, each > 0 |
| `surface_tension` | sigma, N/m, ≥ 0 |
| `gravitational_acceleration` | (2,) m/s^2; default None (no gravity) |
| `prescribed_velocity`, `slip_walls` | boundary tags, as above |
| `initial_velocity` | (N+E, 2) m/s or a callback; default 0 |
| `reinitialization_interval`, `area_correction` | redistance every that many steps (0: never); restore the area |
| `surface_tension_scheme` | `"explicit"` (default) or `"semi_implicit"` |
| `redistancing` | `"geometric"` (default) or `"interface_preserving"` |
| `newton_jacobian` | `"exact"` (default) or `"reused"` |
| `capillary_time_step` | `"refuse"` (default) or `"warn"`: a step above the explicit capillary bound |
| `surface_tension_force` | `"laplace_beltrami"` (default) or `"balanced"` (stage 3) |
| `redistancing` | also `"p2_closest"` (stage 3); `redistance_when` `"always"` (default) or `"gradient"` |
| `navier_slip`, `wall_velocity` | {slip-wall tag: slip length m > 0}; {Navier-slip tag: tangential wall speed m/s} |
| `contact_angle` | {slip-wall tag: θ_e rad, 0 < θ_e < π, through the inside phase} |
| `surface_tension_temperature_derivative`, `reference_temperature`, `temperature` | σ_T N/(m K), T_ref K and a callback `(x, y, t) -> K`: σ = σ0 + σ_T (T − T_ref) |

The solvers refuse the following, each with a named error:

- a non-uniform time grid;
- a level set with only one phase;
- a density or viscosity ≤ 0, or a surface tension < 0;
- a `slip_walls` tag that is not straight and axis-parallel;
- a mesh so coarse that `1.5 h` exceeds a tenth of the domain's smaller side;
- a step above the explicit capillary bound (unless `capillary_time_step="warn"` or the semi-implicit scheme);
- the wetting and Marangoni options without `surface_tension_force="balanced"` and `redistancing="p2_closest"`,
  `contact_angle` together with the Marangoni options, a `contact_angle` that looks like degrees, and σ(T) ≤ 0 in
  the interface band;
- text, and live (JAX/PyTorch) values.

## Results

`advect_level_set` returns `time`, `level_set` (S+1, N+E) m, `edges` and `area` (S+1,) m^2 of the inside phase.
`redistance_level_set` returns the signed distance (N+E,) m.

`solve_two_phase_flow` returns:

| Field | Unit | Meaning |
|---|---|---|
| `time` | s | instants |
| `velocity` | m/s | (S+1, N+E, 2) at the P2 dofs |
| `pressure` | Pa | (S, N) at the nodes; `pressure[k]` belongs to `time[k+1]` |
| `level_set`, `edges` | m, — | (S+1, N+E) |
| `area`, `centroid`, `mean_velocity` | m^2, m, m/s | of the inside phase; `mean_velocity` is `int_inside u / area` (the rise velocity) |
| `circularity` | 1 | perimeter of the circle of equal area over the length of the zero contour |
| `newton_residuals` | — | final normalized residual of every step |
| `redistance_fallbacks` | — | with `p2_closest`: per redistancing, the dofs that fell back to the polygon distance |
| `contact_lines` | m, rad | with `contact_angle`: per time, {tag: ((x, y), θ_h)} of every contact point (a local reading, see below) |
| `pressure_error_estimate` | (S, N) | Pa, the estimated error of `pressure`, judged by phase; one warning names the worst time ([error of the pressure](stokes.md#error-of-the-pressure)) |

Arrays are read-only.

The normalized residual divides momentum, continuity and the pressure gauge each by its own scale, so the stop
does not depend on the units ([Residual scales](navier_stokes.md#residual-scales-2026-12-22)).

## Validation

The cases, references and gates (L1–L12) were registered before the code.

**References.**
- Closed forms: a rigid rotation, the exact distance, the Laplace pressure jump `sigma/R`, and rest.
- Exact initial shapes after reversible flows.
- The published values of the rising-bubble benchmark of S. Hysing, S. Turek, D. Kuzmin, N. Parolini, E. Burman,
  S. Ganesan and L. Tobiska, *Quantitative benchmark computations of two-dimensional bubble dynamics*, Int. J.
  Numer. Meth. Fluids 60 (2009) 1259–1288 (MOX report 23/2008), test case 1:
  - Table V (TP2D, 1/h = 320): minimum circularity 0.9013 at t = 1.9041, maximum rise velocity 0.2417 at
    t = 0.9213, centroid height 1.0813 at t = 3;
  - after Table XII: 0.9012 ± 0.0001 and 1.081 ± 0.001.

  The report states no terms for its tables; the numbers are cited as published.

No GPL or commercial two-phase code was run or read.

**Setup.** Linux container, one BLAS thread. Crossed meshes (n × n squares, 4 triangles each). Tests are
`tests/galerkin/test_level_set.py` and `test_level_set_flow.py`. The benchmark runs are lab-only; CI runs a coarse
regression pin of the coupled path instead.

| Id | Case | Gate | Measured |
|---|---|---|---|
| L1 | Rigid rotation of `(x-0.5)^2+(y-0.75)^2-0.15^2` over one period, `dt = 1/(8n)`, L2 error | order 32 → 64 ≥ 1.8; ≤ 1e-4 at n = 64 | 1.82e-4, 4.55e-5, 1.14e-5 (n = 16, 32, 64); order 2.00: met |
| L2 | Redistancing of a non-distance field with a circular zero set, against the exact distance (band 0.1) | ≤ 2e-3 at n = 32; order 32 → 64 ≥ 1.8; signs kept | 7.6e-4, 2.4e-4, 6.4e-5; order 1.90; signs kept: met |
| L3 | Zalesak's slotted disk, one revolution, redistancing every 4 steps, no area correction | area ≤ 2e-2 and shape error ≤ 1e-2 at n = 100; shape error falls from n = 50 | area 2.6e-3, 6.6e-3; shape 3.1e-3, 7.5e-4 (n = 50, 100): met |
| L4 | Single vortex with time reversal (T = 4), redistancing every 4 steps | area ≤ 1e-2 at n = 128; shape order 64 → 128 ≥ 1 | **area 1.4e-1, 4.8e-2, 2.6e-2 (n = 32, 64, 128); shape 1.6e-2, 5.8e-3, 3.1e-3, orders 1.48, 0.90: registered, not met** |
| L5 | Static bubble, R = 0.25, σ = 1, ρ = 1, μ = 0.1, dt = 0.01, 10 steps: jump against σ/R = 4; capillary number (largest speed × μ/σ) | jump ≤ 2e-2 at n = 40, order 40 → 80 ≥ 0.8; Ca ≤ 5e-3 at n = 40 | **jump 9.2e-3, 5.7e-1, 1.15 (n = 20, 40, 80); Ca 1.7e-2, 1.0e-1, 1.3e-1: registered, not met** |
| L6 | Static bubble with σ = 0 | velocity and pressure exactly 0 | exactly 0: met |
| L7 | Rising bubble, Hysing test case 1, h = 1/40, dt = 1/400, redistancing every step with area correction | y_c(3) within 1%; maximum rise velocity within 3%; minimum circularity within 1%; area within 0.5% | y_c(3) 1.0846 (+0.31%); maximum rise velocity 0.2425 at t = 0.945 (+0.32%); minimum circularity 0.9048 at t = 1.94 (+0.39%); area change 0 (corrected): met (4.35 h on one thread) |
| L8 | The same at h = 1/80 | errors smaller than at 1/40 | not evaluated: about 25 h at the measured cost, beyond the registered 3 h budget |
| L9 | Coupled time order: an oscillating ellipse, n = 40, T = 0.1, dt = T/10 … T/80 | last order ≥ 0.9 | centroid 2.30, velocity 1.11: met as registered, but not informative (see below) |
| L10 | Injections: (i) surface-tension sign; (ii) δ doubled; (iii) backward Euler in the advection; (iv) gravity reversed in L7 to t = 0.5; (v) redistancing shifted by h/4 | each fails its gate by the factor | (i) 0.87 (≥ 0.2), (ii) 0.82 (≥ 0.1): detected, but the unperturbed L5 run already fails; (iii) order 0.97 (< 1.5): met; (iv) y_c(0.5) = 0.447 (< 0.5): met; **(v) 8.1e-3, 4.0× the L2 gate: detected, but the registered 10× is not met** |
| L11 | Identical bytes in one process and in a fresh process | identical | met |
| L12 | Refusals | named errors | 23 cases: met |

**L5 and L9: the registered time step is above the explicit surface-tension limit.** The diagnosis below was made
after the result (*post hoc*).

- At dt = 0.01 the spurious velocity grows step by step: at n = 40 from 0.011 to 1.0, and at n = 80 to 1.3. That is
  the capillary instability of explicit surface tension.
- The registered dt is 6 and 18 times the capillary bound at n = 40 and 80 (1.6e-3, 5.6e-4), and 4 and 8 times the
  viscous-capillary bound (2.5e-3, 1.25e-3).
- With dt = 1e-3 (post hoc) the same runs give:

  | n | Jump error | Capillary number |
  |---|---|---|
  | 20 | 1.5e-2 | 4.2e-3 |
  | 40 | 3.6e-3 | 1.2e-3 |
  | 80 | 9.0e-4 | 4.7e-4 |

  The jump error converges at order 2.0, so every L5 clause would be met at that step.
- The L9 runs (dt = 1e-2 … 1.25e-3 with ρ_in = 0.1) are also above the bound: their velocity differences are 62, 32
  and 15 m/s. Their orders are those of an unstable computation, and the centroid differences are round-off
  (≤ 5e-14) because the ellipse stays centred.
- The stability bound is a limit of the method, stated under the Formulation; the solver does not enforce it.

**L4, the single vortex.** Without area correction the stretched filament loses area: 2.6e-2 at n = 128, and
the shape error falls at order 0.90 from n = 64. **The geometric redistancing loses the area, a little each time it is applied**
(measured 2026-12-25, post hoc). At n = 32 the area changes by −13.7 % with a redistancing every 4 steps, as registered, by −3.5 % with one
every 16 and by +1.4 % without any; with half as many time steps, so half as many redistancings, by −7.2 %. At n = 64 it is −4.8 % as registered and −0.1 % without.
The interface-preserving redistancing of stage 2 loses less (G8). Area correction, which the benchmark L7 uses, was not part of this case. What
limits the order of the shape was not traced.

**L10 (v), the shifted redistancing.** The injection moves the zero contour by h/4 = 7.8e-3 at n = 32, which is only 3.9 times the L2
gate of 2e-3. The measured 8.1e-3 is that shift with the method's own error, so this injection could not reach the registered factor of 10.

A semi-implicit surface tension, which relaxes the step limit for short runs, came with [stage 2](#stage-2-semi-implicit-surface-tension-interface-preserving-redistancing-reused-jacobian).

The tests assert the met clauses only; the assertions of the unmet ones are kept outside the test suite.

**Changes from the registration (no gate changed):**

- The advection velocity argument is named `advection_velocity`, because the registry retired `velocity` as a
  parameter name.
- `redistance_level_set` takes `level_set` by keyword.
- The default of `gravitational_acceleration` is None instead of (0, 0).
- physmat adds `level_set` (with `initial_level_set`), `surface_tension` and `advection_velocity`.

### Stage 2: semi-implicit surface tension, interface-preserving redistancing, reused Jacobian

A second set of gates (G1–G12) was registered before the stage-2 code. Stage-1 verdicts above are unchanged.

**References.**
- **Laplace jump.** The closed-form jump `sigma/R`.
- **Capillary oscillation.** The mode-2 period of a viscous 2D drop, from the linear normal mode with both fluids
  viscous: stream function `r^n + I_n(q r)` inside and `r^-n + K_n(q r)` outside, `q^2 = lambda rho/mu`. The
  conditions are continuity of both velocity components and of the shear stress, and the normal-stress jump
  `sigma (n^2 - 1) eta / R^2`. For R = 0.25, ρ = 1, μ = 1e-2 and σ = 1 the period is 0.49085 s, 8.25% above Lamb's
  inviscid value 0.45345 s.
- **Rising bubble.** Hysing et al. (2009) as above. Test case 2 values come from Table XIII (TP2D, 1/h = 640;
  first rise-velocity maximum 0.2524 at t = 0.7332, final centroid 1.1380), with MooNMD's 1.1376 (Table XV). After the
  bubble breaks up (t ≳ 2.3) the paper's groups disagree, so only these two quantities are judged and the minimum
  circularity is reported.
- **Exact by construction.** The area with `area_correction=True` is exact by construction, so the area gates run
  without the correction.

| Id | Case | Gate | Measured |
|---|---|---|---|
| G1 | Static bubble, semi-implicit, dt = 0.01 (the stage-1 L5 step), 10 steps | jump ≤ 2e-2 at n = 40, order 40 → 80 ≥ 0.8; Ca ≤ 5e-3 at n = 40 | jump 1.6e-2, 4.0e-3, 1.1e-3 (n = 20, 40, 80), order 1.91; Ca 5.6e-4: met. The 10-step window is too short to show the growth of spurious currents (G2) |
| G2 | The same at n = 40, dt = 0.05 (about 30 times the capillary bound), 100 steps | Ca ≤ 5e-3 at every step; jump ≤ 2e-2 at t = 5 | **Ca grows from 1.8e-4 to 0.13; jump 0.73: registered, not met** |
| G3 | Capillary oscillation, mode 2, semi-implicit, dt = T/100 | period within 3% of 0.49085 s | **no period: registered, not met.** The second moment crosses zero at t = 0.120 (T/4 = 0.123) but then grows to −8.2e-4, 3.3 times its initial 2.45e-4, instead of returning; it crosses again only at t = 0.830, so only 2 of the 4 crossings occur in 2 T. dt = 4.9e-3 is 3.1 times the capillary bound (1.9 h) |
| G4 | The same with explicit surface tension (dt above its bound) | reported | dt = 4.9e-3 is 3.1 times the capillary bound 1.6e-3 and 20 times the viscous-capillary bound 2.5e-4: Newton fails at step 20 (t = 0.098 s), its residual stopping at 1.5e-10 against the 1e-10 stop (reported) |
| G5a | Reused against exact Jacobian, coarse rising bubble | ≤ 1e-8 relative | 3.2e-9 (velocity), others ≤ 2.9e-10: met |
| G5b | Cost per step at h = 1/40 | reused ≥ 2× faster | **1.57× (9.03 against 5.76 s/step): registered, not met**. Old main with the stage-1 defaults, measured the same way afterwards: 10.04 s/step, so `reused` with the new options is 1.74× faster than before |
| G6a | Rising bubble, case 1, h = 1/40, the three new options | as stage-1 L7 | y_c(3) 1.0806 (−0.07%); maximum rise velocity 0.2419 at t = 0.928 (+0.09%); minimum circularity 0.9000 at t = 1.91 (−0.14%): met (2.7 h) |
| G6b | The same at h = 1/80 | errors smaller | not evaluated: estimated 19 h from 20 measured steps, above the registered 12 h cap |
| G7 | Rising bubble, case 2, h = 1/40 | first rise-velocity maximum within 3% and its time within 0.03; y_c(3) within 1.5%; minimum circularity reported | 0.2500 (−0.97%) at t = 0.7325 (−0.0007): met. **y_c(3) 1.1073 (−2.7%): registered, not met**. Minimum circularity 0.487 at t = 3 (reported) |
| G8 | Single vortex without area correction, interface-preserving | area ≤ 1e-2 at n = 128; shape order 64 → 128 ≥ 1.5 | area 2.3e-2, 1.3e-3, 5.8e-3 (n = 32, 64, 128); shape 1.0e-2, 3.3e-3, 1.3e-3, orders 1.59 and **1.37: registered, not met** (stage-1 geometric: 2.6e-2, order 0.90). Registered budget of 6 h exceeded (6.9 h) |
| G9 | Zalesak's disk, interface-preserving, no correction, n = 100 | area ≤ 5e-3 | 6.2e-4 (geometric in stage 1: 6.6e-3): met |
| G10 | One interface-preserving redistancing | area and contour unchanged | exactly unchanged: met |
| G11 | Injections: (i) flipped semi-implicit sign; (ii) a single reused solve; (iii) geometric instead of interface-preserving; (iv) σ × 4 in G3 | each detected | (i) Newton fails at step 3; (ii) 1.8e-5 (≥ 1e-6); (iii) area change 1.6e-4 (≥ 1e-6): detected; (iv) **not decidable**: the run with σ × 4 fails at step 49 (t = 0.24 s, Newton residual 2.9e-10), but the uninjected G3 gives no period either, so the rule (period error ≥ 10 times the gate) cannot be applied |
| G12 | Determinism, refusals, rest with every option | identical; named errors; exactly 0 | met |

**Post hoc.**
- **G2.** At n = 40 over 100 steps, the semi-implicit static bubble also grows at dt = 0.01, after about 50 steps,
  to Ca 0.021. At dt = 0.02 it reaches Ca 0.10. So the term extends the usable step for short runs (G1's 10 steps) but
  does not suppress the slow growth of spurious currents over long runs at steps above the explicit bound.
- **G7.** The paper's own codes at h = 1/40 give final centroids from 1.0843 (FreeLIFE) to 1.1303 (TP2D). The gate
  is against the converged 1.1380 and stays missed.
- **G3.** The miss agrees with G2: at 3.1 times the capillary bound the semi-implicit term keeps the run going
  (the explicit scheme fails at step 20, G4) but does not keep the drop's dynamics. A run at a step below the bound
  (dt = T/400, about 8 h on this mesh) was not made.
- **Stage-1 defaults.** Stage 2 registered that the stage-1 defaults stay byte-identical. That is
  **registered, not met**: their results change by up to 6e-13 relative, because the two-phase element integrals are
  now summed in a different order (batched products). Added after that measurement: the stage-1 pins still hold at
  their 1e-8 tolerance, and no pin was regenerated.
- **Next.** A surface-tension coupling that stays stable over long runs at steps above the capillary bound is the
  next step; G2, G3 and G11 (iv) are judged again with it. A profile after the batched rewrite is the next step for
  the cost (G5b). Test case 2 at h = 1/80 is the next run for its centroid (G7). The single vortex at n = 256 would
  show whether the shape order recovers (G8); the cause of its drop at n = 128 is not determined.
- **G5b.** A profile of 4 reused steps at h = 1/40, taken before the assembly was rewritten as batched products,
  spent 17 of 43 s in factorizations and 19 s in element assembly. Reusing the Jacobian removes only the repeated
  factorizations, so the speedup is bounded by the share of the rest. No profile was taken after the rewrite.

### Which redistancing for which flow

| Flow | Give | Because |
|---|---|---|
| A bubble or drop that rises, falls or is carried along | `redistancing="interface_preserving"` | `"geometric"` loses area in every step, and more with shorter steps |
| One drop in a closed domain, above all near rest under surface tension | `area_correction=True` with the default `"geometric"` | the smallest false flow, and the area is held |
| A phase that leaves or enters through an open side | `redistancing="interface_preserving"`; never `area_correction` | the correction puts what left back into what remains |
| Several drops of different size | `redistancing="interface_preserving"` if surface tension is weak | the correction holds the total only and moves area from small drops to large ones |
| Several drops near rest under strong surface tension | none is good | `"geometric"` shrinks each, the correction moves area between them, `"interface_preserving"` makes a false flow |

The last row follows from the weakness of each option below; several drops together were not measured.

The default stays `"geometric"`: where it is wrong by more than 1 % of the area it says so, and a finer mesh helps. Measured 2026-12-25 and 2026-12-27. Hysing test case 1 at h = 1/40 for 3 s, one thread,
`newton_jacobian="reused"`:

| | `"geometric"`, dt = 1/200 | `"geometric"`, dt = 1/400 | `"geometric"` with `area_correction`, dt = 1/200 | `"interface_preserving"`, dt = 1/200 | Published |
|---|---|---|---|---|---|
| Change of area | −7.3 % | −13.1 % | 0 | +0.07 % | 0 |
| Minimum circularity | 0.9052 | 0.9086 | 0.9033 | 0.9003 | 0.9013 |
| Maximum rise velocity | 0.2441 | 0.2457 | 0.2421 | 0.2419 | 0.2417 |
| Height at 3 s | 1.0938 | 1.1050 | 1.0837 | 1.0812 | 1.0813 |
| CPU time | 1.05 h | 1.97 h | 1.06 h | 1.11 h | |

A drop at rest, R = 0.25 in a unit square, off the nodes, steps of 0.6 of the capillary bound of n = 20. The exact velocity is 0; the largest one at the end is given over the capillary
speed `sqrt(sigma/(rho R))`:

| | `"geometric"` (default) | `"geometric"` with `area_correction=True` | `"interface_preserving"` |
|---|---|---|---|
| La = 50, 150 steps | 0.012 | 0.015 | 0.020 |
| La = 100, 150 steps | 0.014 | 0.017 | 0.043 |
| La = 400, 150 steps | 0.020 | 0.021 | 0.162 |
| La = 400, the same time in half the step | 0.032 | 0.033 | 0.161 |
| La = 400, the same time, n = 40 | 0.014 | 0.012 | **0.256** |
| La = 1,000, 150 steps | 0.028 | 0.025 | 0.271 |
| La = 400, 600 steps | 0.026 | 0.021 | 0.164 |
| La = 400, 600 steps: error of the shape | 25.0 % | 3.4 % | 6.5 % |
| Warns, La = 400 after 150 steps, n = 20 and 40 | yes, yes | no, no | **no, no** |

With `"interface_preserving"` the false flow stops growing at about 0.2 (La = 400) and 0.3 (La = 1,000). The run does not stop and the drop stays round, but it drifts, in 600 steps by 5 and 8 % of its radius.
`"geometric"` restores the distance beside the interface in every step, the other keeps what advection made of it, and the surface tension reads its normal there. That this is the cause is inferred, not tested.

14 drops carried out through an open side (n = 20), the error of the shape against the exact moved circle, as a share of the drop:

| | `"geometric"` (default) | `"geometric"` with `area_correction=True` | `"interface_preserving"` |
|---|---|---|---|
| Median, largest | 1.1 %, 3.9 % | **12.8 %, 63.7 %** | 0.5 %, 1.7 % |
| Runs that warn | 10 | 11 | 0 |

`"interface_preserving"` against the default on 36 new documents (n = 20), with criteria registered before the runs. *Worse* is an error above 1.1 times that of the default and by more than 0.1 % of the quantity.
Drops at rest and drops that leave have exact answers; the others are compared with n = 40 and half the step.

| Check | Registered | Measured |
|---|---|---|
| Shape, 14 drops leaving through an open side | at most 10 % worse | 0 worse, 11 better |
| Height and rise of 8 bubbles that are the outside phase | at most 10 % worse | 0 worse |
| Area of the same bubbles | at most 10 % worse | **not decidable**: the two references differ too much |
| Second moment of 7 oscillating drops | at most 10 % worse | **not decidable**: the two references differ too much |
| Largest speed of 7 drops at rest (La 12 to 2,293) after 150 steps | at most 10 % worse | **4 of 7 worse, all from La = 339 on, by up to 9.7 times: registered, not met** |
| Pressure jump of the same drops | at most 10 % worse | **1 of 7 worse (La = 2,293), 6 better: registered, not met** |
| Shape of the same drops | at most 10 % worse | **1 of 7 worse (La = 2,293), 6 better: registered, not met** |
| Runs that stop; change of area larger by 0.1 % of the phase | none more | none more |
| Time | at most 1.1 times in the median | 1.03 times (0.77 to 1.26) |

Next: a redistancing that restores the distance beside the interface without moving it.

### Stage 3: balanced force, redistancing to the P2 curve, the step bound

A third set of gates (B1–B8, M1, D1–D4, H1) was registered before the stage-3 code. Stage-1 and stage-2 verdicts
above are unchanged.

**Options.** Every default keeps the behaviour above.
- **`surface_tension_force="balanced"`** applies `sigma int kappa_h grad I_h . v dx`. Here `I_h` is the P1 interpolant
  of the inside indicator `1 − H_eps(phi)` on the pressure nodes, and `kappa_h` is the divergence of the
  L2-projected unit normal.
  - With a constant `kappa_h` the pressure `sigma kappa I_h` balances the force exactly, so a resting circle stays at
    rest to rounding.
  - The spurious currents that remain come from the error of `kappa_h`, which is first order in h.
- **`redistancing="p2_closest"`** gives each degree of freedom within `3 eps` of the contour its distance to the zero
  curve of the P2 field, by closest-point Newton on the element quadratics (Chopp 2001). Farther dofs keep the
  polygon distance.
  - Every polygon segment whose distance is within twice the largest sag of the P2 curve from its chords is a start,
    one per element. The dof takes the smallest result.
  - A start that fails (Newton off the curve, or a point that moved far) blends continuously towards the polygon
    distance.
  - So the field depends continuously on `phi`: a change of `phi` at the rounding changes it at the rounding (the
    amendment-5 test below).
  - `redistance_fallbacks` counts the dofs that fell back, per redistancing.
  - When the band `3 eps` is wider than the inside phase's radius `2A/L`, the solver warns with `BAND_RADIUS_WARNING`.
- **`redistance_when="gradient"`** redistances only when `| |grad phi| − 1 |` exceeds 0.2 somewhere in the band.
- **`capillary_time_step`** decides what happens to a step above the explicit capillary bound (see Time-step limit).
  The warning's text is the public template `CAPILLARY_TIME_STEP_WARNING`.

The warnings' texts are public `str.format` templates (`CAPILLARY_TIME_STEP_WARNING`, `SEMI_IMPLICIT_NOTE`,
`BAND_RADIUS_WARNING`, `WALL_WITHOUT_ANGLE_WARNING`). A caller that maps them to its own codes matches these
templates, not copies of their words.

**References.** The closed forms of stage 1 and 2, the viscous mode-2 decay of stage 2, and Hysing et al. (2009)
test case 1 as in L7.

| Id | Case | Gate | Measured |
|---|---|---|---|
| B1 | Static circle, exact κ, balanced force, La = 2500 | largest speed ≤ 1e-12 | 9e-16: met |
| B2 | The same with κ_h and `p2_closest` every step | U μ/σ at n = 80 ≤ 5e-4, smaller at 80 than at 40 | 3.2e-5 at n = 80: met for that clause; n = 40 not run, so "smaller" is not evaluated |
| B3, B5 | U μ/σ against La; G1 and G2 with the balanced force | reported; G1's and G2's thresholds | not run |
| B4 | `p2_closest` on a distance and a non-distance start, n = 20, 40, 80 | κ order 40 → 80 ≥ 0.8; area change ≤ 1e-5 | met (a check of values known before the stage) |
| B6 | Stage-1 and stage-2 regression pins | unchanged at 1e-8 | met |
| B7 | Injections: I_h on P2; `p2_closest` forced to fall back; κ_h from the polygon-redistanced field | detected | detected; the third by a factor of 9.6 in B2 (3.0e-4 against 3.2e-5, gate 2) |
| B8 | The curvature guard | load finite and in the band; κ_h within 50% of 1/R in the band | first two parts met; **κ_h R in the band from 0.54 to 2.28: registered, not met**. The gate takes 1/R, while the level curves inside the band have curvature 1/(R ± ε) |
| M1 | A drop carried at u = (0.5, 0) in [0, 3] × [0, 1.5], La = 2500, to t = 1 | largest `|u − (0.5, 0)|` ≤ 0.05 at 120 × 60 and smaller than at 60 × 30; centroid within 2e-3; area change ≤ 1e-3 | 0.0046 (0.017 at 60 × 30); centroid 1.3e-5; area 3.4e-4: met |
| D1 | Oscillating drop at half the bound, 2 periods, redistancing every step ("always") or never, n = 40, 56, 80 | the decay-rate error shrinks with n | never: −83.6, −63.8, −43.2%: shrinks (met, though large). **Always: −8.3, −13.5, −4.7%: registered, not met** (it grows from 40 to 56). Period errors 0.8 to 5.0%. On this release's engine, n = 40 only: **always −15.1%** (period 3.4%), never −83.7% (period 5.0%). **n = 56 and 80: registered, not judged on this engine** (about 18 h of runs, not made) |
| D2, D3 | The oscillating drop at 3.1 times the bound; the step and mesh errors apart | period within 3%; 1% and 3% | not run |
| D4 | D1's area change, split | reported | first redistancing 2e-6 to 2e-7; drift 0.57% (n = 40) to 0.01% (n = 80, always) |
| H1 | Hysing test case 1, h = 1/40, balanced force with `p2_closest` | as L7 | y_c(3) −0.08%, maximum rise velocity +0.002%, minimum circularity −0.11%; area −4e-15: met (2.6 h) |

**Amendment 5 (post hoc).** These gates were judged on an engine whose `p2_closest` took a single start per dof.
- **The finding.** On a drop of radius 2.5 h the band reaches the centre, where two arcs of the contour are equally
  near. A change of `phi` at the rounding then moved the redistanced field by 7e-6, and a run's velocity by up to
  2.5e-2 of its largest speed.
- **The change.** Amendment 5, registered before it was run, added the candidate starts above.
- **Its test.** The same rounding change of `phi` now moves the field by 5.6e-16 (gate 1e-13), and the injection
  of a single start is detected.
- **Verdicts.** The verdicts in the table are those of the judged engine.
- **Cost.** A redistancing of the small drop takes about three times as long. On this release's engine D1 at n = 40
  takes 983 s ("always") and 598 s ("never"), against 998 s and 827 s on the judged engine: main's faster
  factorization outweighs the added redistancing. M1 at 60 × 30 took 28% longer on the engine before it.
- **What moves on this release's engine** (amendment 5 and main's flow-solver changes together):
  - D1 at n = 40, "always": the decay-rate error goes from −8.3% to −15.1% and the period error from 2.4% to 3.4%.
  - D1 at n = 40, "never": unchanged to 5e-4 of its decay rate.
  - **The cause is amendment 5.** The same main without amendment 5 gives −8.38% and a period error of 2.41%, as on
    the judged engine (−8.32%, 2.45%).
  - M1 at 60 × 30: the largest deviation goes from 0.0169 to 0.0164 and the centroid error from 1.6e-6 to 5.2e-5;
    up to 10 fallbacks per redistancing (0 before).
- **What is left (review WT5).** On a drop whose radius is below about 1.5 h and whose centre lies exactly on a dof,
  that one dof can still jump. There every direction is equally near and the closest-point system is singular, so
  Newton fails and the fallback differs from the distance by up to 2.6e-2 R (R = 1.1 h at n = 12). A rounding change
  can make Newton succeed. From R = 1.5 h no jump was found on either mesh. The band warning above fires in these
  cases.

### Wetting and thermocapillary (Marangoni) flow

These options need `surface_tension_force="balanced"` and `redistancing="p2_closest"`, and every default keeps the
behaviour above.
- **`navier_slip`** `{slip-wall tag: l_s}`. The wall keeps zero normal velocity and gains the shear stress
  `mu(phi)/l_s (u_t − U_t)` on its tangential velocity, with `mu` the smoothed viscosity at the wall.
  - **`wall_velocity`** gives `U_t` (default 0).
  - A slip length below h/10 warns, because the mesh does not resolve it.
- **`contact_angle`** `{slip-wall tag: θ_e}`, the static contact angle measured through the inside phase.
  - The projected normal is fixed at the wall dofs near the interface (`n . n_w = −cos θ_e`).
  - `p2_closest` adds, at each contact point, the ray that leaves the domain at θ_e.
  - It is not combined with the Marangoni options.
  - **Limit: no angle is guaranteed, not even within 60–110°.** The interface can break up at the wall, with more
    contact points than drops. In the review, 30 runs with a random target within 60–110° and a random
    start within 40–140° gave 23 whole, 6 broken and 1 unfinished. The broken runs, random or chosen, mostly started
    far from the target: 150° → 60°, 90° and 110°;
    135° → 75°; 45° → 75°; 40° → 60°, 90° and 110°; 124° → 70°; 118° → 83°; 110° → 64°; and 60° → 110° with a slip
    length of 0.5.
  - **Limit: two drops merging on a wall are not confirmed.** Two 60° caps with bases 0.04 apart merge at step 21
    and break up at step 60 (20 contact points, area +30% by t = 0.4). When the number of contact points on a wall
    falls, the run warns once with `CONTACT_MERGE_WARNING`: from there the result is not confirmed. It also fires when a
    broken interface joins again.
  - **Caps started at their own angle hold their shape only within 60–110°.** In the review (area 0.045π, μ 0.1,
    σ 1, `navier_slip` 0.1) 30°, 60° and 110° caps held on `crossed_mesh(32, 16, 2, 1)` (n = 32), and 120° and 130°
    on `crossed_mesh(48, 24, 2, 1)` (n = 48). Caps of 120°, 130° and 150° broke at n = 32 (steps 67, 9 and 39), 135°
    and 150° at n = 48 (steps 13 and 23), and a 130° cap of area 0.12π at n = 32 (step 19).
  - **Drops that must change angle** break more often. On `crossed_mesh(32, 16, 2, 1)` (n = 32) with the same fluids,
    90° → 45° breaks at step 19, 90° → 120° at step 11, and 120° → 135° at step 35.
    - Cause (post hoc, not fixed): the ray at θ_e breaks the 90° → 45° drop, which spreads whole without it. The
      120° → 135° drop breaks without the ray as well, so the ray is not the only cause.
    - The wall value of registration amendment 3, item 3 (fixed only where the closest point is a contact point or
      on the ray) was tried and not taken: it stopped no break, and the broken 45° and 135° runs changed their area
      by +14% and +13% instead of under 1%. With a 0.02 h sag limit it warned in all 5 of 24 new random runs that
      broke (4 before the break, 1 one step after) and stayed quiet in the 19 whole ones; it was not taken because it
      made the 45° and 135° results worse.
  - **Warnings.**
    - An angle outside 60–110° warns at the start with `CONTACT_ANGLE_RANGE_WARNING`.
    - More contact points on a wall than twice the inside regions touching it warns once, at that step, with
      `CONTACT_BREAK_WARNING`: do not use the results after it. When the inside is the drop, a drop that comes down
      onto the wall adds a region and two points, and merging lowers both, so neither warns.
      Contact points that no region accounts for at the start
      (bubbles of the outside phase on the wall) are the wall's baseline, which falls when they merge; a new bubble
      that reaches the wall later can still warn. A break that leaves a separate piece on the wall adds a region too, so the warning can then come
      later or not at all. A hole opening in a film that covers the wall gives no warning.
      - In the review, 36 new random single drops (start and target 36–148°, slip 0.01–1, μ 0.01–1) gave 11 that broke,
        all warned: 9 at the break step, 2 later (1 and 8 steps). The 25 whole ones were quiet.
      - Checked on new runs at n = 32, registered before them: it warned at the break step in all six that broke
        (90° → 45° at step 19, 90° → 120° at 11, 120° → 135° at 35, 90° → 128° at 9, caps at rest of 130° at 9 and
        150° at 39). It stayed quiet in all eight that did not break, two separate drops among them. Only four of
        those eight kept their area within 1e-3, against six registered: **the quiet side is registered, not met**
        (the others changed their area by 0.105–0.28% while keeping their shape within 1.2%).
    - A curve within 2h of the wall that sags more than 0.1 h from its chords warns with `CONTACT_SAG_WARNING`, once
      per wall. In the review, 23 whole runs reached at most 0.019 h, and two others that stayed whole 0.039 h (50° →
      90°, μ 0.1) and 0.043 h (60° → 110°, μ 0.01). This warning comes late: at step 99 for 90° → 45° (broken at
      19) and 104 for 120° → 135° (broken at 35), and not within the 20 steps of 90° → 120°. A limit of 0.02 h came
      before the breaks but leaves no margin over the whole runs.
    - Count the contact points in `contact_lines` against the number of drops.
- **Marangoni.** `surface_tension_temperature_derivative` (σ_T), `reference_temperature` and a prescribed
  `temperature(x, y, t)`, read at each step's new time, give `sigma(T) = sigma0 + sigma_T (T − T_ref)`.
  - The band mean of σ goes through the balanced force.
  - The rest goes through the Laplace–Beltrami form, which carries the tangential Marangoni stress and adds no net
    force.
  - A step where σ ≤ 0 in the band is refused.
- **A slip wall without `contact_angle`** that the contour meets, at the start or later in the run, warns with
  `WALL_WITHOUT_ANGLE_WARNING`, once per wall, with the time of its first contact.
  The angle there is not prescribed and drifts with the flow: in the review, a 60° cap on such a wall moved
  towards 55° by t = 1.5 and was still moving.
  - Give `contact_angle`, or keep the contour off the wall.
  - The exception is a symmetry line that the interface meets at 90°, as in the layer cases below, where the
    warning can be ignored.
  - A wall with a prescribed velocity (no slip) gives no warning: the contact line is pinned there.
- **`contact_lines`** reports θ_h from the P2 gradient at the contact point. This is a local reading, and on coarse
  meshes it differs from the drop's shape. In the review at n = 16, caps of 30, 60, 120 and 150° read 25.8–28.3,
  58.6, 118.9 and 151–155°, while their base and height were within 1.1% and 0.4% of the circular cap. Use the
  shape for the angle.
  - These caps started at their own angle, at rest. They do not cover a drop whose angle must change.
- **Spurious currents at rest are not reported.** Measured in the review with the balanced force:
  - A 60° drop at rest keeps a largest speed of 0.029 at n = 16 and 0.015–0.017 at n = 32 (σ/μ = 10); a 90° drop
    keeps 0.0016.
  - A water drop of 1 mm in air (998 and 1.2 kg/m³, 1e-3 and 1.8e-5 Pa s, 0.072 N/m, n = 20 over 4 mm, half the
    bound) shows 0.070 m/s in the air and 0.012 m/s in the drop after 200 steps, growing slowly. Its pressure jump
    is within 1.6%.
  - The default force does not finish this case: Newton stops at step 142, with a named error.
  - Read velocities of this size as numerical, not as flow.

**Validation** (registered before the code; references are closed forms):
- the two-layer Navier-slip Couette flow;
- the two-layer Marangoni Couette flow;
- the Pendse–Esmaeeli cell, with its impermeable and permeable closed forms checked independently.

The verdicts were judged on `level_set.py` sha256 `c3a72a26…`. On this release's engine the n = 32 cases were run
again:
- MA1a, MA2a and MA2b agree to 2e-13, 1e-11 and 6e-12 relative, so their verdicts carry over. Their n = 64 clauses
  carry over on that n = 32 evidence only.
- MA1b's L2 away from the band moved by 8.9e-8 relative, so it was judged again on this engine: its interface speed
  is −2.78% at n = 32 (gate 4%), met.
- WB0 and WB1 are met on this engine (the suite's tests).
- MA2d was judged again at n = 32: its ratios are 1.0026 and 1.0001 (met), and its L2 is 4.41% (4.24% as judged),
  still above 3.5%.

| Id | Case | Gate | Measured |
|---|---|---|---|
| WB1 | Navier-slip Couette, n = 16, 32 | ≤ 1e-10 | 4.7e-14, 1.9e-13: met |
| WB-I | Injections: slip coefficient doubled; slip on the normal component | ≥ 1e-3 | detected |
| WB0 | `navier_slip` 1e12 against `slip_walls` (n = 20, 5 steps) | ≤ 1e-9 of the largest speed | 1.3e-3 as judged, 1.0e-2 after amendment 4: missed; **2.9e-13 after amendment 5: met** (post hoc; the cause was the redistancing at the drop's centre) |
| N2 | σ_T = 0 | identical bytes | met |
| MA1a | Two-layer Marangoni Couette, equal viscosities | interface speed within 4% at n = 32, 2% at n = 64 | −2.70%, −1.37%: met |
| MA1b | The same, viscosities 1 and 0.5 | as MA1a | −2.78% at n = 32: met; n = 64 not run |
| MA2a | Pendse–Esmaeeli cell, equal properties | u∞ = 2u(64) − u(32) within 2.5%; L2 at 64 ≤ 5%, order ≥ 0.8 | −0.27%; 0.70%, order 1.48: met |
| MA2b | The same, μ1/μ2 = 2, k1/k2 = 0.5 | as MA2a | u∞ −0.19%: met. **L2 at 64 5.62%, order 0.35: registered, not met** |
| MA2d | MA2b's cell with σ0 = 100 (the interface balance reached), n = 32, t_end = 0.1 s | ratios at y = ∓0.5 within 2% of 1; L2 ≤ 3.5% | 1.0041 and 0.9986: met. **L2 4.24%: registered, not met**. On this engine: 1.0026 and 1.0001, met; **L2 4.41%, not met** |
| W-a spreading (WA2, WA3), WB2 | a semicircle moving to 60° and 120°; the same with Navier slip | b and H within 2% of the cap at R/h = 20 | WA2 at R/h = 10, 60°, on the engine with the wall value below: over its 3 h budget at step 20 of 630, not evaluated. The rest not run. **Drops that change angle break up at the wall: registered, not met** |
| W-a wall value (amendment 3, item 3) | n · n_w = −cos θ_e only where the closest point is a contact point or on its ray | to be used for every W-a run | tried: stopped no break, and broken runs changed their area by up to +14%. **Not taken: registered, not met** |
| Sag limit 0.02 h (post hoc) | the sag warning before the break | quiet on whole runs, before every break | before the breaks seen, but the review's whole runs reached 0.019 h. **No margin: registered, not met**; the limit stays 0.1 h |
| W-a (other), WB2, WB3, MA2c, MB3, MB4, MA3, MA4 | the static contact angle, moving contact lines, the permeable cell, the coupled case, migrating drops | registered | not run |

**MA2b and MA2d, the miss (post hoc).**
- **MA2b.** Its reference assumes a flat interface that no fluid crosses. At σ0 = 0.01 over 1e-3 s nothing holds
  the interface flat, so fluid crosses it where the viscosities differ. Its interface value still extrapolates to
  −0.19%.
- **MA2d**, with σ0 = 100 for ten capillary times, removes MA2b's asymmetry (ratios 1.08 and 0.92 become 1.004 and
  0.999), and its L2 falls from 7.1% to 4.2% at n = 32.
- **Where MA2d's error sits.** 69% of its squared error lies within 2ε of the interface, and 2% lies farther than
  0.4. Its interface velocity is −9.0%, as in MA2b at the same ε, and an earlier study at fixed ε found the interface
  error set by ε, not h.
- **Runs that separate width, mesh and step** (n = 16, post hoc) show the cause:
  - halving the step changes nothing;
  - an end time of 0.2 s gives the same L2 as 0.1 s;
  - at the same ε the L2 falls from 11.8% (n = 16) to 4.24% (n = 32);
  - with ε = 1.5 h it converges at first order (8.55% → 4.24%).

  So the miss is the first-order mesh convergence of the smoothed interface: the gate would need about n = 40.

## Limits

- **Time step.** With explicit surface tension, keep the time step below the capillary and viscous-capillary bounds.
  `semi_implicit` delays spurious currents but does not stop them, so it allows larger steps for short runs only
  (G2).
- **False flow with `interface_preserving`.** Around a drop near rest under strong surface tension it grows from step to step, to 0.2 of the capillary speed at
  La = 400. **A finer mesh makes it larger, a shorter step does not change it, and nothing warns of it** ([measured](#which-redistancing-for-which-flow)).
- **Spurious currents at large Laplace numbers** (post hoc, measured after the stage-2 verdicts). The surface-tension
  force is not balanced exactly by the discrete pressure. The spurious velocity this causes grows like σ/μ in the
  usual analysis.
  - **The case.** On the oscillating drop at La = σρR/μ² = 2500 with n = 40 (h = R/5), the spurious currents reach a
    largest speed of about 0.9, some 15 times the physical velocity aRω ≈ 0.06. This holds even at half the capillary
    bound, with either scheme. The area drifts by 6.5% over two periods.
  - **What it rules out.** The velocity field and the decay rate of such a case cannot be used, and the period error
    (−13%) is not a measure of the method.
  - **Where the stage-2 results stand.** The cases met in stage 2 have smaller Laplace numbers, using the outer
    fluid: the static bubble La = 25, Hysing test case 1 La = 61 (612 with the bubble's fluid) and test case 2
    La = 4.9 (49).
- **Mass.** Area is conserved only to the accuracy of the advection and redistancing unless `area_correction` is on.
  The correction is global (one constant). The default of `solve_two_phase_flow`, a geometric redistancing in every step, loses a little
  area each time: a rising bubble (Hysing test case 1, h = 1/20, dt = 1/200) loses 4.3 % in 0.5 s and 12.9 % in 1.5 s, against 0.15 %
  and 0.006 % with `redistancing="interface_preserving"`. **`AreaChangeWarning`** says so when the smaller of the two phases has lost or gained more than
  1 % of its area by the end of the run, not counting what crossed the boundary, and names both options, with the weakness of the second; a run that
  already uses `interface_preserving` is not advised to. The result is returned as it is.
  `area_correction` holds the initial area, so it is wrong where the inside phase leaves or enters through the boundary: it puts what left
  back into what remains. A run that did so for more than 1 % of the area says that its result is wrong, and an open flow is advised
  `interface_preserving` only.
  - What crosses an open boundary is counted from the level set that the flow carries there within each step. Where a phase crosses in
    steps longer than about one element, its area on the way is itself up to some 6 % off, and the warning can speak of that error
    although little of it is left at the end: take shorter steps.
  - Neither option keeps every part. `area_correction` holds the total only: a drop of one element lost 18 % and a large drop beside it
    gained as much, with no warning. An interface that is stretched strongly can change by more than 1 % with `interface_preserving` too.
- **Interface width.** The interface is smeared over `2 eps = 3 h`, so the pressure jump is spread over that width.
- **Cost.** Every step factorizes the Taylor–Hood system directly. A benchmark run at h = 1/40 takes hours on one
  thread.
- **Wetting and Marangoni flow.** No gate on the static contact angle (W-a) or on moving contact lines (WB2, WB3)
  was run, nor on a drop migrating under Marangoni stress (MA3, MA4). The judged range is layers and slip walls.
- **Not modelled.** Phase change, 3D and axisymmetric flows, adaptive meshes, sharp-interface (ghost-fluid) jumps,
  contact-angle hysteresis, and contact angles together with Marangoni flow.
- **Not validated against outside tools.** No commercial or GPL two-phase code has been compared.
