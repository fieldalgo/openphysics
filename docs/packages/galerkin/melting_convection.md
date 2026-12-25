# Melting and freezing with natural convection (enthalpy–porosity)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/melting_convection.md)

[Documentation home](../../README.md)

**At a glance**

- **What it does:** `galerkin.melting_convection.solve_melting_convection` advances 2D melting and freezing with
  natural convection in the melt. The energy unknown is the nodal volumetric enthalpy of
  [`galerkin.phase_change`](phase_change.md); the melt moves by Boussinesq buoyancy on Taylor–Hood P2/P1 elements, and
  a Darcy sink (the enthalpy–porosity method) holds the solid still. Each backward-Euler step solves the flow and the
  enthalpy together by one semismooth Newton method.
- **Limits:** one material fills the whole mesh, with no slip on all of its boundary; no inert regions, open
  boundaries or moving walls; constant boundary data; planar only. The porosity constants have no defaults.
- **Validation:** zero gravity reproduces `phase_change` to rounding; one step without phase change is
  `transient_navier_stokes`'s backward-Euler step; the heat balance closes per step to rounding. The benchmarks
  against Case #3 of the 1999 comparison exercise (E1) are registered but **not run yet**. One registered criterion
  of the solver (G1, the Newton order) is **not met** (see [Validation](#validation)).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.melting_convection import solve_melting_convection

# nondimensional units, H = k = c = rho = 1; alternating diagonals leave no corner triangle
mesh = rectangle_mesh(1.0, 1.0, 8, 8, diagonals="alternating")
hot, cold = mesh.boundary["left"], mesh.boundary["right"]
initial = np.zeros(mesh.num_nodes)                 # solid at its melting temperature
initial[hot] = 1.0
result = solve_melting_convection(
    mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=10.0,   # Ste = 0.1
    solidus_temperature=0.0, liquidus_temperature=0.01,
    mass_density=1.0, dynamic_viscosity=50.0, isobaric_expansion_coefficient=1e-3,             # Pr = 50
    reference_temperature=0.0, gravitational_acceleration=(0.0, -5e11),                           # Ra = 1e7
    porosity_constant=5e9, porosity_offset=1e-6,                                                  # C* = 1e8
    time=np.arange(4) * 2.5e-4, initial_temperature=initial,
    prescribed_temperature={**{int(i): 1.0 for i in hot}, **{int(i): 0.0 for i in cold}})
result.melted_area, result.velocity[-1], result.max_solid_speed
```

The example is Case #3's setup on a coarse mesh and three steps; it shows the units and the inputs, and its numbers
are not a result. The exact keyword-only API is:

```text
solve_melting_convection(
    mesh, *, thermal_conductivity, volumetric_heat_capacity, volumetric_latent_heat,
    solidus_temperature, liquidus_temperature, mass_density, dynamic_viscosity,
    isobaric_expansion_coefficient, reference_temperature, gravitational_acceleration,
    porosity_constant, porosity_offset, time, initial_temperature, prescribed_temperature,
    heat_source_density=None, inward_heat_flux=None, convection=None, stabilization="supg")
```

## Model

Per metre of depth, on one conforming triangle mesh in metres that the melting material fills:

```text
rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p + A(f) u = -rho beta (T - T_ref) g      in Omega
div u = 0                                                                                       in Omega
dH/dt + u . grad H - div(k(T) grad T) = Q                                                       in Omega
u = 0 on all of the boundary (no slip)
A(f) = C (1 - f)^2 / (f^3 + b),   C > 0 kg/(m^3 s),   b > 0
```

- **Enthalpy law.** H(T), T(H), f(H) and the Kirchhoff function u(H) = ∫ k dT are those of
  [`phase_change`](phase_change.md#model): H = 0 for the solid at the solidus temperature; an isothermal change or a
  linear mushy range; c and k per phase, k linear in T across the mushy range.
- **Liquid fraction.** f(H) is piecewise linear in H (H/L on an isothermal plateau), so no smoothing of f is needed.
- **Advected quantity.** The full volumetric enthalpy H. In a partly melted cell it carries the latent part too.
- **Boussinesq.** rho, mu and beta are constant (the melt's). The buoyancy acts in every phase; the Darcy sink
  stops the motion where f < 1. The pressure is the dynamic pressure (the hydrostatic rho g . x at T_ref is not
  included); in a closed domain a constant part of the buoyancy is a pressure gradient, so T_ref changes only p.
- **Porosity constants.** `porosity_constant` C and `porosity_offset` b have no defaults: published values differ by
  orders of magnitude (C* = C H²/mu from 1e4 to above 1e10), and none is validated here. Results depend on them:
  with a smaller C* the solid near the front creeps and the melt moves farther.

## Discretization and solve

- **Spaces.** Velocity P2 at the vertices and edge midpoints, pressure P1 at the vertices, enthalpy P1 at the
  vertices: the pressure and enthalpy spaces are the same. A triangle with all three vertices on the boundary (a
  corner triangle) is refused: split it at its centroid. One pressure node is held during the solve; the result has
  zero mean.
- **Momentum.** rho M2 (u − u_old)/dt + A u + C(u) u + Bᵀ p + D(f_h) u − F_b(T_h), with M2, A, C and B the
  Taylor–Hood operators of `galerkin.navier_stokes` (B_kj = −∫ φ_k div ψ_j). D_ij = ∫ A(f_h) ψ_i·ψ_j and
  F_b,i = −∫ rho beta (T_h − T_ref) g·ψ_i on the momentum quadrature rule, with f_h and T_h the P1 interpolants of
  the nodal f(H) and T(H). Continuity: B u = 0.
- **Energy.** M (H − H_old)/dt + K1 u(H) + Hc T(H) − Bc + G − F + N(u) H + S(u, H): the first six terms are
  `phase_change`'s residual with the lumped mass (conduction in edge form, convection, flux and source loads).
  N_ij = ∫ φ_i (u_h·∇φ_j) dx is integrated exactly. With `stabilization="supg"` (the default),
  S_i = Σ_K τ_K ∫_K (u_h·∇φ_i)[(H_h − H_h,old)/dt + u_h·∇H_h − Q] dx with τ_K of `galerkin.conjugate_heat`
  (order 1, k_l and c_l), evaluated at the current iterate and not differentiated.
- **The heat balance is exact up to the continuity rows.** Σ_i (K1 u)_i = 0 (edge form), Σ_i S_i = 0 and, since
  H_h lies in the pressure space, Σ_i (N H)_i = Σ_j (H_j − H̄)(B u)_j: the continuity residual applied to H. So
  Σ storage = Σ generated + Σ reactions − Σ G − Σ convective − Σ_j (H_j − H̄)(B u)_j.
- **Newton.** One system in (u, p, H) with the full Jacobian (the Darcy term's dD/dH u, the buoyancy's dF_b/dH, the
  advection's dN/du H and the SUPG terms with τ lagged). At a kink of f, T or u in H a node takes the one-sided
  derivative on the side its step moves it to (`phase_change`'s side rule, up to three passes). Each step starts from
  the previous step's (u, p, H); with g = 0 and no wall motion, u = p = 0 solve the flow rows exactly and every
  iterate is set there.
- **Linear solve.** SuperLU (COLAMD) of S J S with one refinement step; S = diag(1/√|J_ii|), and 1/√(Σ_i B_ki²/|J_ii|)
  on the pressure rows. This is the same Newton step in exact arithmetic. Without it, the Darcy rows of the solid
  (A(0) H²/mu = C*/b, 1e14 in E1) leave the solid's pressure pivots at the rounding of their columns. The factor of
  E1 with mu × 100 was then singular in working precision.
- **Globalization.** Backtracking on the 2-norm of the block-scaled free residual (Armijo 1e-4, at most 20 halvings).
  Each block is divided by one number per search: the larger of its scale at the iterate and at the full Newton step.
  If no descent is found, five relaxation steps follow: `phase_change`'s (M/dt + μ K1) ΔH = −R_H, μ ≥ max du/dH, then
  one Newton solve of the (u, p) rows at the new H.
- **Stopping.** A step ends when (1) the energy rows meet `phase_change`'s rule (normalized free residual ≤ 1e-12, or
  ≤ 1e-8 at the rounding of its terms and no longer halving, through `galerkin._rounding_floor.rounding_stop`);
  (2) the momentum and continuity rows are each ≤ 1e-10 of their own scale; and (3) the step's heat balance holds:
  |Σ storage − (Σ generated + Σ reaction − Σ G − Σ convective)| ≤ 1e-10 × bound, with the rounding allowance of
  `phase_change`. The bound is `phase_change`'s Σ|rates| plus Σ_j |H_j − H̄||(B u)_j|. A step may take 1000 iterations
  plus 8 per free enthalpy node. At that cap, or ending above the floor, `MeltingConvectionConvergenceError` (a
  ValueError) is raised with `time_index`, `time`, `history` (the (energy, momentum, continuity) residuals) and
  `reason`. There is no continuation in gravity: the time step is the continuation.

## Inputs and results

- The thermal inputs are `phase_change`'s with the lumped mass: k and c (a value, or {"solid", "liquid"}), L ≥ 0,
  the solidus and liquidus temperatures, `time` (increasing seconds; steps need not be uniform),
  `initial_temperature` (N,) K, `prescribed_temperature` {node: K or callback(time)},
  `heat_source_density`, `inward_heat_flux` and `convection` constants.
- The melt: `mass_density` > 0, `dynamic_viscosity` > 0, `isobaric_expansion_coefficient`, `reference_temperature`,
  `gravitational_acceleration` (2,), `porosity_constant` > 0 and `porosity_offset` > 0 (required). The velocity
  starts at zero.
- `MeltingConvectionResult` has every field of `PhaseChangeHeatResult` with the same meaning, and:
  - `velocity` (Nt, N + E, 2) m/s at the P2 dofs (the nodes, then the midpoints of `velocity_edges`);
  - `pressure` (Nt − 1, N) Pa, `pressure[k]` at `time[k+1]`, zero mean;
  - `melted_area` (Nt,) m², Σ w_i f_i with the lumped weights;
  - `max_solid_speed` (Nt,) m/s: the largest |u| over the P2 nodes all of whose triangles have f_h ≤ 0.01 at every
    vertex;
  - `advective_heat_rate_per_depth` (Nt − 1, N) W/m: the advection and SUPG rows. Per step, storage = generated +
    reaction − G − C − advective summed over the nodes; the advective sum is Σ_j (H_j − H̄)(B u)_j;
  - `momentum_residuals` and `continuity_residuals`: per step, beside `newton_residuals` (the energy rows), the
    normalized residuals of those rows.

## Validation

Registered on 2026-12-23 before the code and before any result of the scheme, with two amendments before any
product code: the judged E1 mesh is the hot-wall graded 1/64g; a gate E1d on the front's tilt; E1 at C* = 1e8; E1a
within ±10 %; E1b with g = 0 within ±1 %; an independent finite-volume solver (E2) mandatory; `max_solid_speed` on
all-solid triangles; a sign check in the default tier; and the pressure sign B = −∫ φ div ψ. The default-tier and slow
gates below were measured on 2026-12-24 on Linux (Python 3.12, one thread). Tests:
`tests/galerkin/test_melting_convection.py`; cases in `tests/galerkin/melting_convection_cases.py`.

**Shared setup.**

- rel(X, Y) = max|X − Y| / (max Y − min Y).
- E1 is Case #3 of the 1999 exercise (Gobin & Le Quéré 2000) in nondimensional units: H = k = c = rho = 1,
  mu = Pr = 50, beta = 1e-3, |g| = Ra Pr / beta with Ra = 1e7, L = 10 (Ste = 0.1). T_s = T_m = 0, T_l = 0.01,
  T_h = 1 on the hot wall x = 0, the cold wall at T_s, top and bottom adiabatic; the solid starts at T_m except the
  hot-wall nodes. C* = C H²/mu = 1e8, b = 1e-6, SUPG, Δτ = 2.5e-5 (ΔFo = 2.5e-4). T_ref = T_m (the registration
  fixes none: in the closed cavity it changes only the pressure).
- Meshes are `rectangle_mesh(1, 1, n, n)` with the corner triangles split at their centroids; 1/ng also moves x to
  ξ − (1/(2π)) sin(π ξ) (columns 1/(2n) wide at the hot wall).

| Gate | Case | Threshold | Measured | Verdict |
|---|---|---|---|---|
| A1 (i) | g = 0: `phase_change`'s P2 two-phase strip at n = 50, 100 steps (every triangle of the one-cell strip split) | rel(T), rel(H), max\|Δf\| ≤ 1e-9; max\|u\| ≤ 1e-12 α_l/L; equal iteration counts on ≥ 95 % of steps; valid if `phase_change` ended every step at ≤ 1e-12 | rel(T) 2.8e-15, rel(H) 6.1e-15, max\|Δf\| 2.1e-14, max\|u\| 0, equal counts on 100 % of steps; `phase_change` ≤ 7.4e-14 at every step end | passed |
| A1 (ii) | the P4 rectangle with convection, flux and source, 10 steps | as (i) | 3.4e-15, 2.5e-15, 1.1e-14, 0, 100 %; valid | passed |
| A1 (iii) | (i) with a 0.4 K mushy range | as (i) | 5.7e-15, 1.5e-14, 1.4e-13, 0, 100 %; valid | passed |
| A2 | E1 on 16 × 16, 10 steps, mu × 1e2, 1e4, 1e6, 1e8 with C* fixed | slope of d = rel(T, `phase_change`) ≤ −0.9 per decade until d < 1e-9; d(1e8 mu) ≤ 1e-8 | d = 1.19e-7, 1.22e-9, 1.22e-11, 1.23e-13; slopes −0.994, −1.000, −0.998 (the first judged, the others below 1e-9); d(1e8 mu) 1.2e-13 | passed |
| B1 | lid-driven cavity Re 100, 16 × 16, one step Δt = 0.05 from rest, β = 0, liquid throughout, against `solve_transient_navier_stokes` | rel(u), rel(p) ≤ 1e-8 (mean-free); T unchanged to ≤ 1e-14 | u 1.30e-10, p 8.76e-11, T 0 | passed |
| B2a (1/16, default tier) | side-heated cavity, Pr 0.71, Ra 1e4 and 1e5; 20 geometric steps Δt = 1e-3 … 1e6 | steady (the last step changes u and T by ≤ 1e-10 of their ranges); the vertical velocity at the P2 node nearest (1/32, 1/2) > 0 (amendment 2) | Nu 2.2568 (Ra 1e4, +0.53 % of Hortmann) and 4.5992 (Ra 1e5, +1.71 %), reported; last-step change ≤ 1e-19; vertical velocity 10.1 and 53.5 α/L | passed |
| B2a | as above, 1/64 | \|Nu/ref − 1\| ≤ 1e-2 against Hortmann et al. 1990, 2.245 and 4.522 | 2.24558 (+2.6e-4), 4.52692 (+1.09e-3) | passed |
| B2b | as above, 1/16, 1/32, 1/64 | \|Nu(h) − Nu(h/2)\| shrinks by ≥ 2 | Ra 1e4: 2.25682, 2.24787, 2.24558 (shrink 3.92); Ra 1e5: 4.59925, 4.54247, 4.52692 (3.65) | passed |
| B2c | as above, 1/64 | the difference from `buoyant_flow(stabilization="none")` on the same mesh, reported | `buoyant_flow` 2.24481 and 4.52162: this engine +7.7e-4 and +5.3e-3 | reported |
| C1 | E1 on 16 × 16, 20 steps, and the P4 rectangle with gravity; supg and none | per step \|imbalance\| ≤ 1e-10 × bound; advective remainder ≤ 1e-9 of the step's Σ\|rates\| | \|imbalance\| / bound ≤ 4.5e-14 (E1 supg; 3.3e-16 none; rectangle 9.9e-16, 6.6e-16); remainder ≤ 7.7e-17 of the rates | passed |
| C2 | as C1 | cumulative ≤ 1e-9 | ≤ 3.2e-15 | passed |
| C3 | injection (a): P2 interpolant of T(H) advected, E1 case, none (reported) | — | the per-step imbalance reaches 1.8e-6 of the step's rates | reported |
| D | porosity constant, offset and mushy width on 1/32g (reported) | — | not run yet (heavy) | — |
| E0 | scikit-fem cross-check (optional) | rel ≤ 1e-9 | not run: no script was written before the engine's results | — |
| E1a | ∫₀^{t₄} Nu dτ with the wall-strip correction, 1/64g | within ±10 % of 0.19727 | not run yet (heavy). Known when the ±10 % gate was fixed: the reviewer's solver gives about 0.205 (+3.8 %); known before the run: the finite-volume tool gives 0.2086 at 192² (+5.7 %) | — |
| E1b | f_m(t₂) with g = 0, 1/64g | within ±1 % of 0.062230 | not run yet (heavy) | — |
| E1b-g, E1c, E1e | f_m(t₂) with gravity; f_m(t₁…t₄), Nu(τ), fronts; max_solid_speed of the healthy run (reported) | — | not run yet (heavy) | — |
| E1d | x_f(0.9 H) − x_f(0.1 H) at t₄, 1/64g | > 1/32 | not run yet (heavy) | — |
| E2 | the independent finite-volume solver on E1 | \|Δ\| ≤ 3 % (f_m(t₄), ∫Nu), ≤ 0.03 H (x_f(0.5 H)) | not run yet (heavy): its values were stored before the engine's E1 runs | — |
| E3, E4 | octadecane after Okada; tin Case #2 early time (reported) | — | not run yet (heavy) | — |
| F | mesh (1/16g, 1/32g, 1/64g) and time-step convergence (reported) | — | not run yet (heavy) | — |
| G1 | E1 on 16 × 16, none, δ = 0.2 ΔT, steps 5–15 | on steps whose active set is unchanged over the last three iterations, the order of the last three residuals ≥ 1.5; at least 5 such steps | 11 qualifying steps; orders 0.83 to 0.93 on eight of them, 3.20, 2.82, 2.62 on three | **registered, not met** |
| G2 | refusals | each raises by name | as listed in the test | passed |
| G3 | E1 on 16 × 16 with two iterations allowed | `MeltingConvectionConvergenceError` with time_index and history; no result | as required | passed |

**Injections** (each a private flag of the solve, off by default):

| Injection | Caught by (registered) | Measured | Verdict |
|---|---|---|---|
| (a) advection of the P2 interpolant of T(H) | C1 | C1: \|imbalance\| / bound 1.8e-6 (threshold 1e-10); C2 5.7e-7 | caught |
| (b) Darcy term dropped | E1a and max_solid_speed > 1e-2 α/H, E1 on 1/32g | not run yet (heavy) | — |
| (c) buoyancy sign flipped | E1d on 1/32g | not run yet (heavy) | — |
| (d) dD/dH left out of the Jacobian | G1 | G1: orders 0.95–1.08 on its 10 qualifying steps | not decidable: G1 is not met on the uninjected run |
| (e) SUPG weight φ_i in place of u·∇φ_i | C1 | C1: 5.2e-4 (threshold 1e-10; the rectangle with SUPG); C2 2.1e-4 | caught |

### G1, registered, not met

All 11 steps 5–15 keep their active set over their last three iterates, so the gate is decidable. The order of the
last three residuals is 0.84, 0.86, 0.83, 0.84, 0.93, 0.85, 0.83, 3.20, 0.86, 2.82 and 2.62 on steps 5–15. The
smallest, 0.83, is below the registered 1.5, so G1 is **registered, not met**. On the eight steps below 1.5 the last
residual lies at the rounding floor (about 1e-16 after about 1e-10): the measure reads the floor, not Newton's rate.

Post hoc (not a gate, chosen after the results): on the three qualifying steps whose last residual is above 1e-13 the
order is 3.20, 2.82 and 2.62. With injection (d) the same measure gives 0.98 to 1.08 on steps 11 and 13–15. The
registered G1 fails both the injected run (0.95–1.08 on 10 qualifying steps) and the healthy one, so it cannot tell
them apart, and (d)'s catch is not decidable, as amendment 2 rules for (c) when the uninjected run fails E1d.

### Departures and choices made during implementation

The registration fixes the scheme and every gate; these details were needed to implement or run it and are not
fixed there. No threshold was changed.

- **Keyword name.** The registration's input sketch names the melt's expansion coefficient
  `volumetric_expansion_coefficient`. The units registry gives that name to solids (3α) and names a fluid's buoyancy
  coefficient `isobaric_expansion_coefficient`, as `buoyant_flow` takes it, so the engine takes the latter.
- **Linear solve.** The LU is of the scaled S J S (above), not of J. Without it, A2 at mu × 1e2 stopped with a
  singular factor. The method is unchanged: COLAMD, one refinement step, the same Newton step in exact arithmetic.
- **Zero gravity.** With g = 0 and no wall motion every iterate has u = p = 0, as `buoyant_flow` sets an undriven
  fluid part. The registration expected Δu = Δp = 0 up to LU rounding; setting them keeps the energy rows exactly
  `phase_change`'s.
- **Line-search norm.** The blocks are scaled by one number each per search: the larger of the scale at the iterate
  and at the full Newton step. The continuity rows' own scale |B||u| is zero at rest.
- **Row scales.** The momentum rows' scale counts the Darcy term as Σ over triangles of |D_K||u|, and the energy rows'
  driving scale adds the advection's |N_ij||H_j − H_i| and the SUPG term's size by triangle. The registration names the
  tolerances, not these sizes.
- **The balance bound** is as registered: Σ_j |H_j − H̄||(B u)_j|, with the continuity residual (B u)_j. The
  registration's explanation speaks of the continuity rows' scale; the formula was followed.
- **A1 meshes.** Every triangle of `phase_change`'s one-cell strip has all three vertices on the boundary, and the
  rectangle has two corner triangles. They are split, and `phase_change` is run on the same split mesh. The rectangle
  runs 10 steps of `phase_change`'s P4 step (0.05 s).
- **B1** needs a moving lid, which version 1 has no input for. The test uses a private hook of the solve for the wall
  velocity.
- **G2's "non-no-slip boundary".** There is no input that could give one: `prescribed_velocity` and `traction` raise
  Python's TypeError, which names them.
- **B2a** uses the `buoyant_flow` cavity setup with stabilization "none", T_s = T_l = −1 and L = 0 (f = 1, so A = 0),
  C = b = 1, and starts from rest with the conduction profile 1 − x. Nu is the hot wall's consistent reaction.
- **C1's rectangle** has gravity 1e6 m/s² downward, rho = mu = 1, beta = 1e-3, T_ref = T_m, C* = C H²/mu = 1e8 on the
  height 0.5 m and b = 1e-6 (Ra about 2e4); the registration names the case, not these values.
- **A2's slopes** are judged between successive mu where both d are ≥ 1e-9.
- **G1's measure.** The residual is the largest of the three blocks' normalized residuals. The active set is each free
  node's place against the kinks (H < 0, = 0, between, = the liquidus enthalpy, above).
- **Injections (a) and (e)** run with the solve's own balance test off, so that C1 judges the result rather than the
  solve refusing the step. (a) takes the midpoint values of the P2 interpolant at T((H_a + H_b)/2) and advects
  c_l ∫ φ_i u·∇T₂; it runs on C1's E1 case with "none" (on the rectangle it took 60 s).
- **phase_change.** Its laws, P1 operators and input checks moved, unchanged, to a package-private module that both
  engines import.

## Cost (T0)

Measured on 2026-12-24 on Linux with one thread, while three other single-thread jobs ran on the same four-core
machine, so the times are upper estimates for an idle machine. Each mesh ran five E1 steps (to τ = 1.25e-4, far before
t₁) in its own process: `studies/melting_convection_t0.py`.

| Mesh | Unknowns | Newton iterations (5 steps) | Time per iteration | Of it in the LU | Peak memory |
|---|---|---|---|---|---|
| 1/32 | 10,648 | 19 (4, 4, 3, 5, 3) | 0.33 s | 50 % | 237 MB |
| 1/64 | 41,752 | 22 (5, 5, 4, 4, 4) | 3.03 s | 71 % | 663 MB |
| 1/64g | 41,752 | 25 (8, 4, 5, 4, 4) | 2.91 s | 70 % | 666 MB |

- The registration estimated 0.5–0.9 s (1/32) and 3.5–5 s (1/64) per iteration, and 4 iterations per step.
- The fitted exponent is 1.62 (the registration assumed 1.5). The uniform 1/128 (165,400 unknowns) projects at 28 s per
  iteration (24 s with 1.5), inside the registered 28–40 s. Its memory projects at 1.9–2.6 GB (the fitted exponent
  0.75, or linear).
- The heavy tier of amendment 1, A4, projected with these times and the iterations per step of the first five steps
  (they may grow as the melt widens, risk R1): P1 2.4 h (E1 on 1/64g 1.6 h, E1b at g = 0 0.3 h, E1 and injections (b)
  and (c) on 1/32g 0.4 h); P2 4.1 h; P3 1.4 h; P4 4.4 h (E3 and E4 with E1's iteration count, not measured); P5, the
  uniform 1/128 (reported), 13.9 h at most 2.6 GB. That is inside amendment 1's 24 h and 3.5 GB, so it may run after
  the 1/64g verdicts.
- None of these runs has been made.
- A judged run longer than a machine session continues from a checkpoint: `--checkpoint PATH` saves the state after
  every `--checkpoint-every` steps (default 10), and the same command started again goes on after the last saved step.
  The continued run equals one never stopped, bit for bit (`tests/galerkin/test_melting_convection_checkpoint.py`,
  restart after the front has crossed a node, in one process on one machine). A checkpoint of other galerkin code
  or another run is refused. Its line gives `resumed_after_step` and `segments`: per process the first and last
  step, numpy, scipy, the BLAS kernel, the CPU and the wall time, with `wall_s_total`; when the segments differ in
  any of these, `continuation` says the result is equal to rounding only. `wall_s` and `peak_rss_mb` are the last
  process's.

## Limitations

- One material fills the mesh, with no slip on all of its boundary. No inert regions or walls (conjugate), several
  materials, k(T) tables, open boundaries, moving walls, non-zero initial velocity or time-dependent boundary data.
  The exact heat balance needs this: inert regions or open boundaries would break it, as in `buoyant_flow`.
- The benchmarks against Case #3 (E1), the porosity study (D), the convergence study (F), the octadecane and tin
  reports (E3, E4) and the independent comparison (E2) have not been run. The results below the solver checks are
  therefore not validated against a physical reference yet.
- The porosity constants are inputs with no default and no validated value; results depend on them.
- G1 is registered, not met: the measured Newton order is limited by the rounding floor at the last iterate (see
  above). With SUPG τ is lagged, so Newton is not quadratic.
- Planar 2D only; Boussinesq (constant rho, mu, beta); no density change on melting, supercooling, Marangoni flow or
  turbulence model. Backward Euler only (no BDF2, no adaptive steps); consistent mass is not offered.
- A step can need many Newton iterations near an isothermal front (`phase_change`'s line search), and every iteration
  factorizes the coupled system (see Cost).
