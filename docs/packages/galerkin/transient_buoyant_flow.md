# Transient buoyant flow in 2D: laminar natural convection in time (Boussinesq)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_buoyant_flow.md)

[Documentation home](../../README.md)

`galerkin.transient_buoyant_flow.solve_transient_buoyant_flow` follows natural convection in time: a fluid that
moves because its temperature changes its weight, with heat conduction in solid regions, from an initial state.
It is [`galerkin.buoyant_flow`](buoyant_flow.md) with the time derivatives added, on the same discretization.

Per metre of depth, on one conforming triangle mesh in metres:

    rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g + f,   div u = 0   (fluid)
    rho_c dT/dt + rho_c u . grad T - div(k grad T) = Q                                                 (every region)

with u = 0 in the solids and on the fluid–solid interface (no slip) and T continuous across it. rho_c may be 0 in
a solid: that region then stores no heat (quasi-static conduction).

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow

side = 0.02                                           # a 20 mm air cavity, 8 x 8 cells of two triangles
grid = rectangle_mesh(side, side, 8, 8)
nodes, triangles = grid.nodes, []
for tri in grid.triangles.tolist():                   # a corner triangle (three vertices on no-slip walls) has
    xy = grid.nodes[tri]                              # no free velocity: split it at its centroid
    if np.all(np.any(np.isclose(xy, 0.0) | np.isclose(xy, side), axis=1)):
        nodes = np.vstack([nodes, xy.mean(axis=0)])
        m = len(nodes) - 1
        triangles += [[tri[0], tri[1], m], [tri[1], tri[2], m], [tri[2], tri[0], m]]
    else:
        triangles.append(tri)
mesh = Mesh(nodes, np.array(triangles), grid.boundary, grid.boundary_edges,
            np.zeros(len(triangles), dtype=int), ["air"])

result = solve_transient_buoyant_flow(
    mesh, fluid_regions="air",
    mass_density=1.2, dynamic_viscosity=1.8e-5, isobaric_expansion_coefficient=1 / 300,
    thermal_conductivity=0.026, volumetric_heat_capacity=1200.0,
    reference_temperature=300.0, gravitational_acceleration=(0.0, -9.81),
    prescribed_velocity={"left": (0, 0), "right": (0, 0), "bottom": (0, 0), "top": (0, 0)},
    prescribed_temperature={"left": lambda x, y, t: 300.0 + 10.0 * np.minimum(t / 30.0, 1.0), "right": 300.0},
    time=np.linspace(0.0, 60.0, 31), initial_temperature=300.0,
    probes={"centre": (0.01, 0.01)}, field_interval=10)
result.time, result.field_steps           # (S+1,) s; the stored levels (every 10th and the last two)
result.velocity, result.temperature       # at the stored levels, as BuoyantFlowResult's fields
result.reaction_heat_rate_per_depth       # {tag: (S,)} W/m per step, the consistent reactions
result.probe_temperature["centre"]        # (S+1,) K
points = np.array([[0.005, 0.01], [0.015, 0.01]])
result.fields_at(points, level=-1)        # the stored fields evaluated at points (P, 2) in m
```

## Discretization and solve

- **Space.** That of `galerkin.buoyant_flow`, unchanged: Taylor–Hood P2/P1 on the fluid sub-mesh (interface tag
  `"interface"`, no slip), P2 temperature on the whole mesh, SUPG (`stabilization="supg"`, the default, or
  `"none"`) with tau lagged, one flow block and pressure gauge per fluid part. The steady engine's coupled system
  is reused through hooks that leave its arithmetic unchanged when unused (its results hash bit-identically before
  and after); both engines take it, with the input checks and warnings, from the package-private
  `galerkin._buoyant_flow_common`.
- **Masses.** The momentum mass `M` of each fluid part is rho-weighted (`galerkin.transient_navier_stokes`'s); the
  heat mass `M_T = int rho_c phi_i phi_j` is assembled on the whole mesh (rho_c per region).
- **Time.** A uniform grid: equal steps to 1e-12 relative, or to the rounding of the instants at their level,
  4 eps max|t| and 1e-9 of a step (`np.linspace(600, 660, 601)` has steps 1.1e-12 apart relative, 0.78 eps 660 s). The first step is backward Euler, every later one
  BDF2, `(3 x^{n+1} - 4 x^n + x^{n-1}) / (2 dt)`, for velocity and temperature. Boundary values, the body force and
  the heat source are evaluated at the new time level.
- **Newton per step.** The steady Jacobian plus `(alpha_0/dt) M` on the velocity block and `(alpha_0/dt) M_T` on
  the temperature block (alpha_0 = 1 in the first step, 3/2 after); the coupling blocks are the steady ones. Each
  step starts from `2 x^n - x^{n-1}` (`x^0` in the first step) with the new level's prescribed values and the last
  pressure, takes at least one Newton solve and at most 10 (up to 5 more while the floored residual is at the tolerance and
  the residual in the rows' own scale still falls by more than half per solve), and stops at the normalized residual
  `newton_tolerance` (default 1e-10). The factorization is the steady engine's
  ([Newton](buoyant_flow.md#discretization-and-solve), one refinement step). With `stabilization="none"` the Jacobian is exact (check T5).
- **The residual scale and its floor.** Each group of rows (a fluid part's momentum rows, its continuity rows, the
  free temperature rows) has max|r| over its largest row scale, the sum |A||x| + |b| of the row's terms at the
  iterate; the heat rows are measured from the mean prescribed temperature, else the mean convection ambient, else
  0 (the steady engine's anchor, also in the time term). Temperatures in kelvin are stored at their absolute level,
  so near equilibrium or from an isothermal start a row's own scale shrinks with the difference while the rounding
  it holds stays at eps T. In a 20 mm air square this compared rounding with rounding: heated from 300 K to 310 K on
  every wall it raised at step 14, from one wall at step 79, and an isothermal start at 310 K or 293.15 K raised in
  its first steps. As in the steady engine, the heat and momentum scales are therefore at least
  `100 eps / newton_tolerance` (at most 1) times the same terms at the absolute level: |A_T||T| + |b|, with the
  step's time term |M_T|(|h| + c |anchor|), for the heat rows, and the buoyancy with |T| + |T_ref| for the momentum
  rows. The momentum and continuity rows have a second floor at the run's velocity scale U, (|A| + c|M|) U and
  |B| U. U is the largest of the initial velocity, the prescribed velocities at the step and the free-fall velocity
  (|g| beta dT L)^(1/2), with dT the largest |T − T_ref| of the initial and prescribed temperatures and L the fluid's
  extent along g; when all three are zero (nothing drives the fluid: g = 0 or beta = 0 or no temperature spread,
  at rest), U is the viscous velocity max nu / L over the fluid's largest extent. Without this floor a roll
  decaying with beta = 0 stalled at step 65 on 8 × 8, at 5e-31 m/s, and a liquid layer at rest between two
  heated solid slabs (g = 0 or beta = 0) was refused at step 6, a coupled solve having left 1e-34 m/s in rows whose
  terms are zero; it now converges (one solve per step over 8 steps, at most 4 over 200). Whatever the
  tolerance, the floors admit a residual of 100 eps of the absolute terms: a difference dT at a level T0 is
  resolved to about 100 eps T0 / dT per step (a 1e-3 K ramp at 310 K agrees with the same run at 0 K to 1.1e-8 in T
  and 7.6e-9 in u), and a velocity to about 100 eps U. The same run shifted by 300 K gives the same u and T − 300 K
  to 2.2e-15 and 3.7e-15 on 4 × 4 (walls at ±10 K, and convection only). A step that stalls with every residual at the
  rounding level of its terms says so in its error. As in the steady engine, the floor accepts only a stalled
  iteration and never ends a falling one: a step converges when its residual in the rows' own scale reaches
  `newton_tolerance`, and stops at rounding (`stopped_at_rounding`, per step) when the floored one is there, every
  group still above `newton_tolerance` in its own scale is within 1 eps of its terms' absolute size (the floored norm
  alone admits 100 eps; a stalled residual is 0.1 to 0.3 eps), and the own one has stalled. With 4 eps, the air
  square heated through a wall by the flux k dT / L (dT 3e-12 K, Ra 1e5, dt 100 s, 6 × 6) stopped step 1 at 2.7 eps
  of its terms, 1.0 off the run at 0 K; with 1 eps it takes 5 solves and is 5.4e-2 off. Over water, oil and air,
  flux and side heating, Ra 1e3 and 1e5, 1e-8, 1e-10 and 3e-12 K and dt 1, 10 and 100 s (6 steps), the only
  rounding stops above 1 eps were at 3e-12 K. A step whose 10th solve leaves the floored norm at the
  tolerance but the own one still falling clearly gets up to 5 more solves; still falling then, it is refused as
  unconverged, as at 0 K. Before, "no solve left" made it a rounding stop: Ra 1e5 without SUPG, 2e-7 K at 300 K,
  dt 10 s, 6 × 6, step 1 was 2.6e-4 off the 0 K run, without a warning; it now takes 12 solves and is 1.2e-7 off. With 1e-6 K at 300 K (Ra 1e5, 4 × 4, 4 steps) u is 4.1e-8 off
  the run at 0 K; it was 4.9e-5 while the floor could end a falling step. When the heat rows' floor exceeds 1e6 times their own scale
  (from about 1e-7 K at 300 K, judged at the default tolerance) and the inputs hold a temperature difference, the
  result warns ("rounding limits the resolution", as the steady engine), at the step where the excess is
  largest: at Ra 1e5 on 4 × 4, 1e-8 K at 300 K is warned (the velocity 1.0e-5 off the same run at 0 K; 5.2e-4 while the floor could end a falling iteration), while
  that run, 1e-4 K at 300 K and an isothermal start stay quiet. The warning says the velocity can be wrong by at
  least about eps T0 / dT (at least about 10 x eps T0 / dT after a stop at x > 1 eps of the terms). Both numbers
  were measured on the steady side-heated air square and are no bounds: the 1e-8 K run here is 1.0e-5 off against
  6.7e-6 stated, and in the steady engine heat entering through a wall flux or a volume source gave 2 to 12 times the
  stated value. In time the number is relative to a velocity that has had time to develop: over the first
  very short steps the velocity is still tiny and its relative error can be far larger (measured in review: water at
  300 K, 1e-9 K, steps of 1e-4 of the diffusion time L² / α, 4.3e-2 against 5.7e-5 stated); the warning says so. The T1a, T2, T3b(i) and T8 runs are
  bit-identical with and without the floors.
- **Convergence of the velocity and the temperature.** As in the
  [steady engine](buoyant_flow.md#convergence-of-the-velocity-and-the-temperature), a step whose residual is met also
  needs an estimated error below 1e-8 of each fluid part's largest speed and of the temperature's range, else it takes
  another solve. A `newton_tolerance` above 1e-10 loosens the 1e-8 in proportion. Solves after the returned state are not counted in
  `newton_solves`.
- **SUPG in time.** The strong residual carries the step's discrete time derivative,
  `rho_c (D_t T + u . grad T) - k lap T - Q`, so the scheme stays consistent: this adds
  `(alpha_0/dt) tau rho_c (u . grad phi_i) phi_j` and its u-derivative. tau is the steady formula, without a 1/dt
  term.
- **No continuation inside a step.** A step that does not converge raises `TransientBuoyantFlowConvergenceError`
  with the step index (`time_index`), its time (`time`) and its residuals (`history`), and suggests a smaller step.
  Its `partial` is the result of the levels computed before the step (`time[:time_index]`, the fields as
  `field_interval` asked and the last two levels, bit for bit those of the same run stopped there), so a run can
  be resumed from it: with the same step through `initial=`, or with a smaller one from its last level through
  `initial_temperature` and `initial_velocity`.
- **Initial state.** `initial_temperature` (a scalar, an (N + E,) array at the mesh's P2 dofs, or a callback
  (x, y)) and `initial_velocity` (default rest; an (n_f + e_f, 2) array at the fluid sub-mesh's P2 dofs, or a
  callback (x, y)), used as given, prescribed dofs included (not projected: an initial pressure layer is possible).
  Values must be real: a callback (here or in `prescribed_temperature`) that returns complex values is refused.
  Or `initial=` a `BuoyantFlowResult` (one level, so the first step is backward Euler) or a
  `TransientBuoyantFlowResult`: its last two levels continue BDF2, `time[0]` must be its last instant and the step
  is its `time_step`, so a run continued from a result equals an unbroken one bit for bit (check T7). The result
  must be of the same mesh and the same fluid: its `fluid_nodes` and its fluid parts (regions and nodes) are
  compared, so a result of other fluid regions with the same counts is refused. A steady result computed with other
  mu or k than this run's (for example with temperature laws) is accepted and warned: the run starts from another
  problem's state. Temperature laws themselves are for the steady engine only; this engine refuses them.
- **Inputs in time.** `prescribed_velocity`, `traction` and `body_force_density` callbacks take (x, y, t);
  `prescribed_temperature` takes a constant or a callback (x, y, t) per tag (a dof index takes a constant);
  `free_temperature_dofs`, `{tag: P2 dofs}`, leaves dofs of such a tag free, for an inlet the points it shares with a solid;
  `heat_source_density` takes a callback (points (Q, 2), t). A callback in (x, y) where (x, y, t) is needed is
  refused with the argument named. Constants stay constant. `inward_heat_flux`, `convection` and the materials are
  constant in time. An enclosed fluid part's prescribed velocity is checked for zero net flux at every step.
  A component with no prescribed temperature and no convection is accepted when it stores heat (rho_c > 0
  somewhere): unlike the steady problem, the time step's heat mass fixes its level. An insulated air square
  with a uniform source heats as 300 K + Q t / rho_c to 3.8e-12 K, and with an initial gradient keeps its
  stored heat to 7.2e-14.
  Two boundary tags that share edges are refused, both named, where a condition would be applied twice (two
  `inward_heat_flux`, `convection` or `traction` tags) or ignored (a flux or convection under a prescribed
  temperature, a traction under a prescribed velocity); the edge sets are compared, not only the names.

## Results

`TransientBuoyantFlowResult` (arrays read-only):

- `time` (S+1,) s and `time_step`; fields at `field_steps` (every `field_interval`-th level and the last two):
  `velocity` (F, n_f + e_f, 2), `pressure` (F, n_f) (zero mean over each enclosed part; NaN at level 0 unless
  `initial` gave a pressure), `temperature` (F, N + E). Memory: the 8:1 cavity on 48 × 192 holds about 0.9 MB per
  level, so storing all 20,000 steps of a run would need 18 GB.
- Per instant (S+1,): `stored_heat_per_depth` int rho_c T, `kinetic_energy_per_depth` 1/2 u^T M u.
- Per step (S,), from the step's own system: `heat_storage_rate_per_depth` (1^T M_T D_t T),
  `generated_heat_rate_per_depth`, `prescribed_heat_rate_per_depth` (the consistent reactions over every
  prescribed-temperature dof, mass term included), `reaction_heat_rate_per_depth` {tag: (S,)} (the same per tag; a
  dof on two tags counts in both), `outward_prescribed_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`,
  `advective_heat_rate_per_depth` (int rho_c u . grad T), which is `enthalpy_outflow_per_depth` (int rho_c T u . n
  over the boundary, outward) plus `divergence_heat_defect_per_depth` (−int rho_c T div u: Taylor–Hood's velocity is
  divergence-free only against P1, so this false heat source is not zero),
  `residual_heat_rate_per_depth` (the sum of the free temperature rows' residual, what Newton left),
  `heat_rate_imbalance_per_depth` and `relative_energy_balance` (storage minus the other terms, over the largest
  term or the gross reaction, storage or convective heat, so a symmetric case whose net terms vanish is not
  measured against their rounding). The identity holds to rounding whatever Newton's stopping point and whatever
  the divergence defect, because both are among its terms, so it cannot show either. `relative_heat_defect` does:
  the stored heat against the heat that crosses the boundary (generated, reactions, fluxes, convection, enthalpy
  outflow), that is the defect and the free-row residual together, over the largest term. A step above 1e-3 gives
  a "heat balance" warning naming both, and a step whose free rows leave a gross residual (half the sum of
  |residual|) above 1e-3 of the largest term a "Newton's residual" warning (a symmetric cavity cancels the net
  sum). The closed cavity at Ra 1e6, 8 × 8, without SUPG, from T = 0 has a defect of 8.5 % of the stored heat
  (relative_heat_defect 0.17, relative_energy_balance 7.7e-15); with `newton_tolerance=0.5` and dt 0.01 the
  velocity is 478 % off after 5 steps of one solve each, at a balance of 1.5e-14. Both are warned; T1a, T3b(i) and
  the page's example are not (1e-14). The level 1e-3 was chosen after these measurements.
  For both warnings the largest term is taken as at least the heat rows' rounding over 1e-3 (eps times their
  terms at the absolute temperature level, summed over the rows): an isothermal room at 300 K, whose heat rates
  are about 1e-30 W/m (1e-16 of that rounding), warned that its balance missed 1 of the largest term and that
  Newton's residual left 0.04 of it, and now stays quiet; 1e-8 K at 300 K (the largest term 350 times the
  rounding, the balance missing 4.8e-2 of it on 4 × 4, as at 0 K) is still warned.
- `probe_points`, `probe_velocity` (S+1, 2), `probe_temperature` (S+1,), `probe_pressure` (S,) (at time[1:]),
  evaluated in the P2/P1 fields (velocity 0 and pressure NaN at a probe outside the fluid).
  `fields_at(points, level)` evaluates a stored level the same way (used to pass a state to another mesh).
- `newton_residuals` per step (at its start, then after each solve), `newton_solves` (S,), and `rayleigh_number`,
  `warnings` as the steady result. The Rayleigh estimates and the temperature warnings (non-Boussinesq, turbulence
  likely) are the largest over the steps, with the instant in the message: a wall raised by 40 K for 10 s in the
  20 mm air square is warned at t = 5 s (0.133) though the cavity is back at 300 K by 40 s, and its Ra is 3.22e4,
  not the last level's 5e-6. The at-rest warning is the last level's; the jump, heat-balance and Newton's-residual
  warnings follow.

## Validation

`tests/galerkin/test_transient_buoyant_flow.py` (T1–T7, the fault injections) and
`tests/galerkin/test_crosscheck_skfem_transient_buoyant_flow.py` (T8) hold the checks, registered before
implementation (2026-12-23, with an amendment the same day). The square cases use the steady registration's scaling
(L = 1, rho = k = rho_c = 1, mu = Pr = 0.71, beta = 1e-3, |g| = Ra Pr / beta, T_ref = 1/2; time in L²/alpha) on
`rectangle_mesh` with the fluid's corner triangles split. "Range" is a field's max − min. Measured on Linux,
2026-12-23. References for T1b are those of the [steady page](buoyant_flow.md#validation).

| Check | Case | Threshold | Measured |
|---|---|---|---|
| T1a | square cavity Ra 1e4, 16 × 16, none; from rest, T = 1/2 inside (walls 1 and 0), dt 0.02, 250 steps to t = 5 | last step's change ≤ 1e-9 of the range; then u, p (mean-free), T and both walls' Nu within 1e-8 of the steady engine | change 8.9e-16; u 3.4e-11, p 9.0e-11, T 1.0e-11, Nu 5.5e-12 (278 Newton solves) |
| T1b | Ra 1e3 at 32 × 32 (slow) | as T1a; hot-wall Nu within 1e-2 of 1.118 | change 4.0e-15; u 3.9e-12, p 1.1e-11, T 6.5e-13, Nu 5.5e-13; Nu 1.1178 (1.9e-4) |
| T1b | Ra 1e5 at 32 × 32 (slow) | as T1a; within 5e-3 of 4.522 | change 1.4e-15; u 3.7e-12, p 3.4e-12, T 3.0e-12, Nu 3.4e-13; Nu 4.5214 (1.4e-4) |
| T1b | Ra 1e6 at 32 × 32, dt 0.005, 1000 steps (slow) | as T1a; within 5e-3 of 8.825 | change 7.8e-16; u, p, T 1.0e-14, Nu 5.1e-15; Nu 8.8217 (3.7e-4) |
| T1b | Ra 1e4 at 32 × 32 with SUPG (slow) | as T1a | change 1.0e-15; u 3.2e-11, p 8.4e-11, T 9.4e-12, Nu 5.2e-12 |
| T1c | double glazing (two gaps and a pane), Ra 1e4, from rest (slow) | as T1a against the steady parts solution; each gap's pressure mean ≤ 1e-12 of its range at every step | change 1.0e-15; u 1.2e-10, p 6.3e-11, T 1.8e-11; largest gap pressure mean 4.4e-17 |
| T2 | the steady Ra 1e4 solution as `initial=`, 10 steps of 0.01, `newton_tolerance` 1e-13 | stays within 1e-9 (u, T) | u 3.5e-11, T 1.1e-11 |
| T3a | square Ra 1e5, 16 × 16, none, from rest with T = 1 − x, to 0.02 with dt = T/16 … T/128 (slow, see below) | order of the last pair of self-refinement differences (L2 of u, p, T) ≥ 1.8 | u 1.97, 2.06; p 2.13, 2.03; T 1.88, 1.91 |
| T3b(i) | fields exact in space (u = a(t)(x² + y, −2xy − x), p = b(t)(x − y), T = c(t)(x² + xy) + 1/2; a, b, c linear in t), 4 × 4, rho 2, rho_c 3; and with a solid layer y < 1/4 (rho_c 1.5); none and SUPG; 6 steps of 0.1, `newton_tolerance` 1e-13 | every level within 1e-9 of the exact values | u ≤ 8.2e-16, p ≤ 2.3e-13, T ≤ 4.2e-16 in all four |
| T3b(ii) | the same with a = sin 2πt, b = cos 2πt, c = 1 + sin 2πt, dt = 1/8 … 1/64 to t = 1 | L2 order of the last pair ≥ 1.8 | fluid: u 1.95, p 1.99, T 1.85; with the layer: u 1.97, p 1.99, T 1.83 (SUPG the same to two digits) |
| T4 | (a) per-step heat balance, (b) the summed (telescoped) balance, (c) the kinetic energy against an independent 1/2 int rho \|u\|² | (a), (b) ≤ 1e-10; (c) ≤ 1e-12 | T1a: (a) 7.5e-15, (b) ≤ 1e-15, (c) 4.5e-16; T3b(i): (a) ≤ 4.3e-15, (b) ≤ 7.3e-16 |
| T5 | one BDF2 step of T3a: the step Jacobian against central differences (none); Newton in the first step of Ra 1e5 from rest, dt 1e-3 | relative difference ≤ 1e-6; order of the last three residuals ≥ 1.8 | 1.3e-13; residuals 1.0, 1.1e-3, 3.4e-7, 2.5e-14 (then 1.9e-16 at the rounding floor), order 2.03 |
| T6 | beta = 0 with a time-dependent body force, solid layer, 8 × 8, 10 steps: against `solve_transient_navier_stokes` on the fluid sub-mesh | u, p within 1e-8 relative | u 1.7e-15, p 5.2e-16 |
| T7 | 20 steps of T3a's case (dt T/16) against 10 steps and 10 more from that result | every field and series within 1e-12 relative | 0 (bit for bit) |
| T8 | scikit-fem 12.0.2, same discretization, written and stored before this engine computed it: the cavity Ra 1e4, 16 × 16, from rest, dt 0.01, 20 steps | u, p (mean-free), T at steps 10 and 20 within 1e-9 of the range | ≤ 1.9e-14 at step 10, ≤ 8.8e-13 at step 20 |
| T9 | the 8:1 cavity (below), graded 32 × 128, τ_ref/200, against Table III No. 31 | period ≤ 1e-3; mean Nu ≤ 1e-3; mean u1 ≤ 5e-3; mean θ1 ≤ 2e-3; peak-to-valley u1, θ1, Nu ≤ 3e-2; the level stationary before its measured periods | period 5.6e-4, Nu 2.5e-6, u1 1.2e-3, θ1 3.1e-5; amplitudes 9.2e-3, 8.8e-3, 8.1e-3; the level reached its 20-period cap without being stationary (lengths 9.7e-5 against 1e-5, amplitudes 8.0e-4 against 1e-4): registered, not met |
| T10 | 8:1, graded 24 × 96, τ_ref/50, /100, /200 | order of the period differences ≥ 1.8 | 2.05 (periods 3.43140, 3.41774, 3.41445): met |
| T11 | 8:1, every level and the T10 runs | skewness max ≤ 1e-6; Nu_hot = Nu_cold within 1e-6 | ≤ 9.0e-14; ≤ 7.5e-14: met |
| T12 | 8:1, graded 24 × 96, 32 × 128, 48 × 192 | reported | see the study |
| T13 | cost | the additions to the default suite ≤ 60 s in total, each default test ≤ 30 s, longer ones `slow` | 41–50 s of pytest wall time for the default tests of this page and T8 together, over two runs on a shared machine with T7 and injection (h) slow (with them 52–61 s under the same load, so they moved: post hoc; earlier, 47 s over two runs on a shared machine, the same tests before the Kelvin-level, heat-balance, jump and input checks took 31 s there at the same time, 33 s on a quiet machine; 54–62 s with T1a in the default suite); slow: T7 and injection (h) 12 s, the jump's order 8 s, T1a and T4 on it 27 s, T1b 2.8 (Ra 1e3), 2.6 (1e5), 10.3 (1e6) and 3.7 min (SUPG), T1c 18 s, T3a 40–52 s, injection (k) 18 s. Since a review (2026-12-23): with the simcase page's default tests the piece took 97 s here (107 s on the reviewer's machine) against a budget of about 45 s, so these moved to `slow` too (post hoc): T2 1.6 s, T3b(ii) 7.1 and 7.5 s, injections (c) 3.4 s and (f) 1.6 s, the Kelvin-level (a) 1.8 s, (b) 2.4 s, (d) 2.3 s, (e) 1.4 s and (l) 3.7 s, and the page's example 2.6 s; the default tests of this page and the simcase page now take 39 s together, single-thread (20 s and 21 s alone); T8 (6.3 s), the independent scikit-fem comparison, stays in the default set, which brings them to about 45 s |

T3a takes about 40 s (four runs, 240 steps), more than the 30 s a default test may take (T13), so it is `slow`
(placement chosen after measuring; the registration listed it as default). Its order is measured as registered.

T1a and T4 on T1a are `slow` too, for the same reason and chosen after measuring: T1a's run is 23–28 s, and with
it the default tests took 54–62 s against T13's 60 s. T4 stays in the default suite on T3b(i), and T2 (slow since the review, below) checks
the fixed point there. Both run on main as registered, with the same thresholds.

T5's order uses the residuals above 1e-15; with the tolerance at 1e-14 the step's last residual is at the
rounding floor and its ratio says nothing.

**Fault injections** (each must be caught by the check named):

| Injection | Caught by | Measured |
|---|---|---|
| (a) rho_c dT/dt left out of the energy rows | T3b(i), T4a | T 5.7e-2; T4a 1.0 |
| (b) the velocity mass unweighted, or rho_c for rho | T3b(i) | u 4.8e-3; 4.2e-3 |
| (c) backward Euler in every step | T3b(ii) (T3a, slow, not run with it) | orders 1.09, 1.32, 0.97 |
| (d) buoyancy from T^n (explicit coupling) | T3b(i) | 3.3e-2 |
| (e) the SUPG strong residual without D_t T | T3b(i) with SUPG | T 1.9e-4 |
| (f) no mass term in the temperature Jacobian block | T5 | Newton no longer converges in the first step (residuals 1.0, 8.5e-2, 0.12, …) |
| (g) boundary values taken at t^n | T3b(i) | T 4.8e-2 |
| (h) a restart from one level (backward Euler again) | T7 | 2.6e-2 |
| (i) the solid's rho_c ignored | T3b(i) with the layer | T 5.4e-3 |
| (j) reactions without the mass term | T4a, on T3b(i) (the cavity from rest stores no net heat: it is centro-symmetric) | 0.56 |
| (k) one pressure gauge (zero mean) for both glazing gaps | T1c (slow) | a gap's pressure mean 0.38 of its range |
| (l) an asymmetric quadrature or dof order | T11 | not run (the study) |

### The 8:1 cavity (T9–T12): the study

Christon, Gresho and Sutton (2002), Int. J. Numer. Meth. Fluids 40, 953–980 (the benchmark solution of Xin and Le
Quéré, their Table III No. 31): W = 1, H = 8, no slip, θ = ±1/2 on the side walls, insulated top and bottom, Pr 0.71,
Ra 3.4e5; in engine units rho = rho_c = 1, beta = 1e-3, |g| = 1e3, mu = (Pr/Ra)^(1/2), k = (Ra Pr)^(−1/2). Meshes
`rectangle_mesh(1, 8, n, 4n)` graded by x = (W/2)(1 + tanh(γ(2ξ − 1))/tanh γ), γ = 1.5 (and the same over H),
corners split; the judging mesh is graded 32 × 128, the level below graded 24 × 96, a uniform 48 × 192 reported if it
fits. Spin-up from rest on graded 24 × 96 at dt = τ_ref/100, τ_ref = 3.41150; each level then starts from the
coarser state evaluated at its dofs (`fields_at`) and runs at τ_ref/200 until stationary (three consecutive periods
whose lengths agree within 1e-5 and amplitudes within 1e-4), then three measured periods. Thresholds against Table
III No. 31: period ≤ 1e-3, mean Nu ≤ 1e-3, mean u1 ≤ 5e-3, mean θ1 ≤ 2e-3, peak-to-valley amplitudes of u1, θ1, Nu
≤ 3e-2 (T9); the order of the period differences at τ/50, /100, /200 ≥ 1.8 (T10); skewness θ1 + θ2 ≤ 1e-6 and
Nu_hot = Nu_cold within 1e-6 over the measured periods (T11); v1, ΔP14, û reported per level (T12).

The driver is `tests/galerkin/transient_buoyant_study.py`; it runs only with `OPENPHYSICS_BUOYANT_TRANSIENT_GATES=1`
(phases `spinup`, `level --n N`, `dt --per-period M`, `timing`, `report`). It steps in chunks that continue BDF2
from the last two levels, writes a restart file (an `.npz` with the last two levels, the step index, the time and the
series, written to a temporary name and renamed) at least every 25 minutes, and resumes from it on start.

**Results (2027-01-01).** The study ran on the commit pinned for it: the spin-up, the graded levels 24, 32 and 48
at τ_ref/200, and the τ_ref/50 and τ_ref/100 runs. Values over the last three periods, with the relative error
against Table III No. 31 in brackets:

| | graded 24 × 96 | graded 32 × 128 (judged) | graded 48 × 192 (not judged) | reference |
|---|---|---|---|---|
| period | 3.41445 (8.6e-4) | 3.41341 (5.6e-4) | 3.41285 (3.9e-4) | 3.4115 |
| mean u1 | 0.0561791 (3.1e-3) | 0.0562909 (1.2e-3) | 0.0563653 (1.6e-4) | 0.056356 |
| mean θ1 | 0.265459 (7.9e-5) | 0.265472 (3.1e-5) | 0.265477 (1.3e-5) | 0.26548 |
| mean Nu | 4.57940 (1.4e-5) | 4.57945 (2.5e-6) | 4.57946 (6.4e-7) | 4.57946 |
| u1 peak-to-valley | 0.0532564 (2.9e-2) | 0.0543228 (9.2e-3) | 0.0546470 (3.3e-3) | 0.054828 |
| θ1 peak-to-valley | 0.0415981 (2.7e-2) | 0.0423625 (8.8e-3) | 0.0425946 (3.4e-3) | 0.04274 |
| Nu peak-to-valley | 0.00692395 (2.5e-2) | 0.00704229 (8.1e-3) | 0.00707940 (2.9e-3) | 0.0071 |
| mean v1 | 0.462249 | 0.461994 | 0.461921 | — |
| mean û | 0.239474 | 0.239498 | 0.239505 | — |
| mean ΔP14 | −0.00167671 | −0.00180021 | −0.00184553 | 0.00185 |
| ΔP14 peak-to-valley | 0.0199860 | 0.0202767 | 0.0203067 | 0.02038 |
| drift over the last three periods: lengths; amplitudes (limits 1e-5; 1e-4) | 4.5e-5; 1.8e-3 | 9.7e-5; 8.0e-4 | 5.4e-5; 4.0e-4 | |
| time per step, three processes together (one Newton solve per step) | 0.95 s | 2.0 s | 6.9–8.8 s | |

- **T9 is registered, not met.**
  - On the judging mesh every T9 value is within its threshold.
  - But no level passed the registered stationarity test within the 20-period cap. The period lengths still change by
    0.5–1e-4 over three periods, and the amplitudes still grow by 2–4e-4 per period
    (levels 32 and 48; 6–9e-4 on level 24). That is the slow approach of the
    amplitude expected for this weakly growing oscillation.
  - Passing the test would need a longer cap than the registered one.
  - The τ_ref/50 and τ_ref/100 runs of T10 reached their caps without passing it either: lengths 1.1e-4 and 1.4e-5,
    amplitudes 8.6e-4 and 1.7e-3 over three periods.
- **Level 48 used the graded mesh.** It ran on the graded 48 × 192, not on the uniform mesh named above, because the
  driver's `level` phase grades the mesh unless `--uniform` is given. It is not judged in either case.
- **ΔP14 and the omitted values.** The magnitude of ΔP14 approaches the reference: the relative errors are 9.4e-2,
  2.7e-2 and 2.4e-3. Its sign is the opposite. A reversed difference convention would explain that, but this was not
  checked. The driver does not compute ψ1, ω1 or ω̂, so they are not reported.
- **T4 and injection (l).**
  - T4(a) holds on every 8:1 run: the per-step balance is ≤ 2.0e-14.
  - The `report` phase prints `nan` for it, because the stored balance series starts with an empty entry before the
    first step.
  - T4(b) and (c) are not computed on these runs, and injection (l) was not run.
- **Cost (T13).**
  - At most three single-thread processes ran together.
  - Along the chain the logged step times sum to about 24 h, within 72 h: spin-up 8.5 h, then the levels 2.4, 3.1 and
    9.8 h. The 2.4 h of level 24 include repeated steps; the run itself was 4,750 steps.
  - Peak memory was not measured.

One step on each mesh, one thread, measured before the study:

| Mesh | Unknowns | first step from rest | a BDF2 step | Newton solves per step |
|---|---|---|---|---|
| graded 24 × 96 | 29,475 | 2.5 s | 3.5 s (2.2 s within a run of steps) | 2 |
| graded 32 × 128 | 52,603 | 6.8 s | 5.0 s | 2 |
| uniform 48 × 192 | 118,827 | 19.1 s | 17.6 s | 2 |

(set-up of the system included; peak resident memory 2.0 GB over the three).


## Limits

- **Uniform steps only.** No adaptivity and no error estimate in time. A run continued from a result keeps its
  step.
- **A jump in time costs the order.** A prescribed value or load that changes discontinuously during the run makes
  BDF2 first order from there on: with the hot wall of the Ra 1e3 cavity (4 × 4) raised from 1 to 1.5 after
  t = 0.05, T at t = 0.1 is off by 2.5e-2, 1.06e-2, 4.9e-3 at dt 0.01, 0.005, 0.0025. Restarted at the jump (a run to
  0.05, then a new one from its last level with `initial_temperature=result.temperature[-1]`,
  `initial_velocity=result.velocity[-1]`, so backward Euler, then BDF2), it is 7.9e-3, 1.9e-3, 4.6e-4 (order 2.0,
  2.1). The engine looks for such jumps in the time-dependent inputs it is given: a step whose input change is more
  than 4 times the previous step's (or the first change) is bisected 30 times, and a change that stays at half or
  more of the step's down to dt/2^30 is a jump. It is warned with its instant and this advice; a kink (a ramp that
  starts or stops) is not. A change in the first step of a run from one level is not warned: that run starts at
  it.
- **One full Newton sequence per step with a direct factorization.** The cost grows about as unknowns^1.5–1.7 (one
  solve of the 8:1 system: 0.3 s on 16 × 64, 1.1 s on 24 × 96, 3.4 s on 32 × 128, 14.5 s on 48 × 192, 46 s on
  64 × 256). No chord (frozen-Jacobian) option, no projection or splitting.
- **SUPG's tau has no 1/dt term.** The judging 8:1 runs use `stabilization="none"`.
- **Laminar and Boussinesq**, with the steady engine's other limits (open boundaries, the rest state when heated
  from below, the spurious flow at rest).
- **The initial state is not projected.** An initial velocity that is not discretely divergence-free gives an
  initial pressure layer; the prescribed values of level 0 are used as given.
- **Fields are stored every `field_interval` steps** (and at the last two levels); the series are kept for every
  step.
- **Inputs constant in time:** the materials, `inward_heat_flux` and `convection`.
- **A rule for dt** (the BDF2 damping of a weak oscillation with N steps per period, per time unit at the 8:1
  period, and its period error; amendment 1):

  | Steps per period | Damping per time unit | Period error |
  |---|---|---|
  | 34 | 2.7e-3 | +1.1e-2 |
  | 50 | 8.8e-4 | +5.2e-3 |
  | 100 | 1.1e-4 | +1.3e-3 |
  | 200 | 1.4e-5 | +3.3e-4 |

  Use at least 100 steps per period for a weakly growing oscillation (the damping is then below 2 % of a growth
  rate of 1e-2), and 200 when amplitudes matter.
