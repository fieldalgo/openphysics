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
  one backward Euler step, and Newton in every step to a normalized residual of 1e-10 (at most 10 solves).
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
spurious currents grow without bound (see L5 below). The solver does not check this bound.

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
  unchanged.
- **`newton_jacobian="reused"`** factorizes the Newton Jacobian once per time step and iterates Newton corrections
  with it. It refactorizes when a correction contracts the residual less than tenfold, with the same 1e-10 stop and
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

The solvers refuse the following, each with a named error:

- a non-uniform time grid;
- a level set with only one phase;
- a density or viscosity ≤ 0, or a surface tension < 0;
- a `slip_walls` tag that is not straight and axis-parallel;
- a mesh so coarse that `1.5 h` exceeds a tenth of the domain's smaller side;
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
| `rounding_level` | 1 | the largest factor over the steps by which rounding at the absolute pressure level limited the stop ([pressure reference](navier_stokes.md#pressure-reference-2026-12-23)) |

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
the shape error falls at order 0.90 from n = 64. The cause is not determined. A *post hoc* candidate, not tested, is
that the filament's width approaches the mesh size near the time of largest stretching, where advection and
redistancing both lose area. Area correction, which the benchmark L7 uses, was not part of this case.

A semi-implicit surface tension, which would relax the step limit, is the next step; it is not in this release.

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

## Pressure reference (2026-12-23)

**Stop rule.** The momentum part of the normalized residual is measured against the pressure from its reference.
p_ref is the median of the pressure iterate over the pressure nodes of each connected fluid region, and l' = load -
B^T (p_ref 1) the shifted load; the residual itself is unchanged. The dynamic scale S_dyn is the largest over the
free velocity rows of |A| |u| + |C| |u| (+ c |M| |u| + |history| in a transient) + |B^T| |p - p_ref| + |l'|, and
S_abs the same scale at the absolute level (|B^T| |p| + |load| in place of the last two terms). The momentum part
stops at max|r| <= max(1e-10 S_dyn, F), where F = 100 eps S_abs is the rows' own rounding
(`galerkin._rounding_floor`); continuity and the gauge are as before. Until this change the scale was S_abs: a
constant pressure p0, given as the traction -p0 n, cancels in the residual but fills the scale, and the stop accepted
an unresolved velocity with no word. On a 4 x 1 m channel (32 x 8 cells, rho = 1 kg/m^3, mu = 0.01 Pa s, no-slip
walls, tractions p0 + 0.48 Pa at the inlet and p0 at the outlet) the velocity was off by 1.4e-6 at p0 = 1e3 and 1e5 Pa,
1.8e-2 at 1e7 Pa and 0.75 at 1e9 and 1e11 Pa, where the Stokes start passed (0 Newton steps).

**Bands.** L = F / (1e-10 S_dyn) at the accepted iterate is the factor by which rounding limits the stop. It is the
result's `rounding_level` (dimensionless; the largest over the steps of a transient flow; 0.0 when S_abs = 0).

- L <= 1: the stop is not limited.
- 1 < L <= 100: the result is returned silently. The velocity is resolved to about 1e-10 L <= 1e-8 of the dynamic
  terms, below the mesh error (L = 11 on the channel at p0 = 1e5 Pa, about atmospheric).
- 100 < L <= 1e4: the result is returned with a `FlowRoundingWarning` (a `UserWarning`, raised once per solve). It
  names the pressure level, S_dyn, the achieved relative level 1e-10 L and the remedy.
- L > 1e4: the solve is refused with `ValueError` and the same text.
- At rest: when the driving max(|l'| + |B^T| |p - p_ref|) is at most F (every traction -p0 n, no body force and no
  moving wall), the flow is accepted at any L, with no warning; its velocity is then rounding-sized.

The constants are `FLOW_WARN_EXCESS = 100` and `FLOW_REFUSE_EXCESS = 1e4` in `galerkin._rounding_floor`.
`FlowRoundingWarning` is one class, exported by `galerkin.navier_stokes`, `galerkin.non_newtonian`,
`galerkin.navier_stokes3d`, `galerkin.transient_navier_stokes`, `galerkin.transient_navier_stokes3d` and
`galerkin.level_set`. The direct 3D linear solves check their momentum rows against the same bound (before, one
bound over all rows).

**Remedy.** Solve in gauge pressure: subtract a reference pressure from the tractions (a traction -p n becomes
-(p - p_ref) n) and add p_ref to the result's pressure.

**Hydrostatic pressure (a limitation).** The reference removes a constant pressure, not the linear hydrostatic
pressure that gravity balances. H5 (report, no gate): the channel with gravity across its 1 m depth and rho = 1e3
kg/m^3 (mu = 10 Pa s and a 480 Pa drop keep its Reynolds number and velocity), tractions carrying rho g (1 - y):
L = 4.4e-4, normal, and the velocity agrees with the same flow without gravity to e_u = 4.4e-14. A deeper column or a
higher hydrostatic pressure raises L in proportion to S_abs / S_dyn.

**Measured (H4, Haswell, one thread; SkylakeX gives the same L, steps and outcomes, and e_u and e_p of the same size).** p0 is added as -p0 n on every traction tag; e_u and e_p are against the p0 = 0 solution.

| Solver | Case (the smallest traction case of its tests) | p0 (Pa) | L | Steps | e_u | e_p | Outcome |
|---|---|---|---|---|---|---|---|
| `level_set` (two-phase) | none: `solve_two_phase_flow` takes no traction | - | - | - | - | - | - |

The gates, the injections and the comparison of the existing cases are in [the full section](navier_stokes.md#pressure-reference-2026-12-23).

## Limits

- **Time step.** With explicit surface tension, keep the time step below the capillary and viscous-capillary bounds.
  `semi_implicit` delays spurious currents but does not stop them, so it allows larger steps for short runs only
  (G2).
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
  The correction is global (one constant).
- **Interface width.** The interface is smeared over `2 eps = 3 h`, so the pressure jump is spread over that width.
- **Cost.** Every step factorizes the Taylor–Hood system directly. A benchmark run at h = 1/40 takes hours on one
  thread.
- **Not modelled.** Contact lines and contact angles, phase change, 3D and axisymmetric flows, adaptive meshes, and
  sharp-interface (ghost-fluid) jumps.
- **Not validated against outside tools.** No commercial or GPL two-phase code has been compared.
