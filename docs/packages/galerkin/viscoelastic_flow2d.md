# 2D steady viscoelastic flow (Oldroyd-B, Giesekus)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/viscoelastic_flow2d.md)

`galerkin.viscoelastic_flow2d` solves steady incompressible flow of a viscoelastic fluid in 2D, per metre of depth, in SI
units, on the Taylor–Hood triangles of [`galerkin.stokes`](stokes.md) (quadratic velocity, linear pressure), with
the polymer stress in log-conformation form:

```text
rho (u . grad) u - div(2 eta_s eps(u)) - div(tau_p) + grad p = f,     div u = 0
tau_p = (eta_p / lambda) (c - I),     lambda c^nabla + P(c) = 0
Oldroyd-B: P(c) = c - I;     Giesekus: P(c) = (c - I) + alpha (c - I)^2,   0 < alpha <= 1/2
```

`c` is the conformation tensor (dimensionless, symmetric positive definite), `c^nabla` its upper-convected
derivative, `eta_s` the solvent viscosity, `eta_p` the polymer viscosity, `lambda` the relaxation time and
`alpha` the Giesekus mobility factor. The unknown is `Psi = log c`, so `c = exp(Psi)` stays positive definite.
`rho = 0` is creeping flow. Steady only; one model on the whole mesh.

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.viscoelastic_flow2d import OldroydB, channel_inflow_conformation, solve_viscoelastic_flow

grid = rectangle_mesh(8.0, 4.0, 16, 8)                    # a channel 4 m high: left is the inlet, right the outlet
row, column = np.divmod(np.arange(16 * 8), 16)
a = row * 17 + column                                     # the corners of each cell: a, b below, d, c above
b, c, d = a + 1, a + 18, a + 17
out = (row < 4) == (column < 8)                           # diagonals that leave all four corners of the channel
triangles = np.vstack([np.where(out, [a, b, c], [a, b, d]).T, np.where(out, [a, c, d], [b, c, d]).T])
mesh = Mesh(grid.nodes, triangles, grid.boundary, grid.boundary_edges)


def profile(x, y):
    return np.stack([1.5 * (1.0 - (y / 2.0 - 1.0) ** 2), 0.0 * y], axis=-1)     # fully developed, mean 1 m/s


model = OldroydB(polymer_viscosity=0.41, relaxation_time=0.3)
inflow = channel_inflow_conformation(model, solvent_viscosity=0.59, width=4.0, mean_velocity=1.0,
                                     wall_coordinate=0.0)
result = solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=0.59, mass_density=0.0,
                                 prescribed_velocity={"left": profile, "right": profile, "bottom": (0.0, 0.0),
                                                      "top": (0.0, 0.0)},
                                 inflow_conformation={"left": inflow})
result.force_per_depth["bottom"], result.first_normal_stress_difference
```

## Models and names

| Record | Parameters |
|---|---|
| `OldroydB` | `polymer_viscosity` `eta_p` (Pa s, > 0), `relaxation_time` `lambda` (s, > 0) |
| `Giesekus` | as `OldroydB`, plus `mobility_factor` `alpha` (1, `0 < alpha <= 1/2`) |

`solvent_viscosity` `eta_s` (Pa s, > 0) is a solve argument. **The total (zero-shear) viscosity is
`eta_0 = eta_s + eta_p`**, and `beta = eta_s / eta_0`: a user moving from a Newtonian solver splits that solver's
`dynamic_viscosity` into the two, rather than adding `eta_p` to it. `eta_s = 0` (the upper-convected Maxwell
model) is refused: the DEVSS-G stabilization below is not validated without a solvent. `mobility_factor` is the
dimensionless Giesekus alpha, not a carrier mobility (galerkin's semiconductor `electron_mobility` is in
m²/(V s)). Above `alpha = 1/2` the steady Giesekus shear stress is not monotone in the shear rate and is refused.
The Weissenberg number of a solve is reported as `weissenberg_number` (below).

## Inputs

| Argument | Meaning |
|---|---|
| `model` | an `OldroydB` or `Giesekus` record |
| `solvent_viscosity` | `eta_s` in Pa s, > 0; required |
| `mass_density` | `rho` in kg/m³, `>= 0` (`0`: creeping flow); required |
| `prescribed_velocity`, `traction`, `body_force_density`, `element_order` | as in [`solve_stokes`](stokes.md); `element_order` must be 2 |
| `inflow_conformation` | `{tag: c}`: a constant symmetric positive definite 2x2 or a callback `(x, y) -> (..., 2, 2)`, dimensionless, required on every prescribed-velocity tag with inflow (an edge whose prescribed velocity carries net inflow, `int u . n ds < -1e-9 int |u| ds` by the 5-point Gauss rule on the edge; a wall sliding along itself is no inflow) and refused on any other tag; a missing tag is refused by name, as is a vertex that two inflow tags hold at different conformations (both tags and the vertex named) |
| `initial_state` | `None` (the Stokes start with `eta_0`, then continuation in `lambda`) or a previous `ViscoelasticFlowResult` on the same mesh and model class (continuation by the user from its relaxation time) |
| `coordinate_system` | `"cartesian"` only; `"axisymmetric"` is refused (the hoop terms of the conformation equation are not implemented) |

The constitutive equation is hyperbolic: the conformation is set where fluid enters and nowhere else (not on
walls or outflow). `channel_inflow_conformation(model, *, solvent_viscosity, width, mean_velocity,
wall_coordinate=None)` gives the exact fully developed conformation of planar Poiseuille flow along x between the
walls `y = wall_coordinate` and `wall_coordinate + width` (m; `None` is 0 m) with the given mean velocity (m/s):
Oldroyd-B in closed form, Giesekus from the closed form of steady Giesekus shear with the wall shear rate a root of
the mean velocity. A natural boundary through which fluid enters has no inflow condition for the conformation:
after the solve, every exterior edge without a prescribed velocity (a traction tag, or an edge with no condition,
which is stress-free) with `u . n < 0` at a vertex or at a point of the edge's 5-point Gauss rule is refused by name (a `ValueError`). Negative means below both `-1e-12 max |u|` and the loads' rounding floor, `100 eps sum |load| / eta_0` (body force and traction), so a fluid at rest under gravity with a stress-free top is not refused for a velocity of rounding size (post hoc; on a unit box the floor is 460 to 13,700 times the largest rounding backflow from 4 x 4 to 64 x 64 cells).
An outlet edge with neither a prescribed velocity nor a traction is the stress-free end, `sigma n = 0` with the solvent and polymer stress, not a condition that lets the flow go on: fully developed channel flow does not satisfy it, and the velocity leaves that flow within about one channel height of such an outlet. In an Oldroyd-B channel of length 4 H (`eta_s = eta_p`, wall Weissenberg number 1.8, 32 x 8 and 64 x 16 cells) the velocity is 22 % of the peak speed off in the last channel height and within 0.08 % before x = 3 H; at a wall Weissenberg number of 0.01 it is still 18 % off there. Prescribe the outflow profile, or put the outlet one channel height further than the region of interest. When the flow leaves through such an edge, the solver issues one `ViscoelasticOutletWarning` naming its tags (`tags`; `None` for edges in no tag). Passing `traction=(0, 0)` on that tag gives the same flow and states the stress-free end on purpose, so it does not warn. A fluid at rest does not warn: the outflow must exceed the backflow check's tolerance.

JAX and PyTorch values are refused (`TypeError`), as are text quantities.

## Solution

Discretization (registered): Taylor–Hood P2/P1 for velocity and pressure with the 36-point rule, boundary
conditions, gauge and inf-sup refusals of `galerkin.stokes`; `Psi` continuous P1 (three components) with SUPG,
`tau_s = ((2 |u| / h)^2 + lambda^-2)^(-1/2)` per triangle (`|u|` the speed at its centroid, `h` its longest edge),
frozen within a Newton step; DEVSS-G: a continuous P1 projection `G` of `grad u` (four components) with the added
viscosity `eta_a = eta_p`, in the momentum equation as `int 2 eta_a eps(u):eps(v) - int eta_a (G + G^T):grad v`
and in place of `grad u` in the constitutive equation. The steady log-conformation equation is used in the closed
form

```text
u . grad Psi = Dlog(c)[G c + c G^T] - S(Psi) / lambda
S = I - exp(-Psi)  (Oldroyd-B),   plus alpha (exp(Psi) - 2 I + exp(-Psi))  (Giesekus)
```

(`Dlog(c)[c^k] = c^(k-1)` for the commuting powers of `c`), with `Dlog(exp Psi)[H]` written in `Psi` itself
through the spectral projectors of a symmetric 2x2 matrix: no eigen-decomposition of `grad u`, smooth through
equal eigenvalues, and `exp(Psi) - I`, `exp(-Psi) - I` without cancellation (series in the squared half-spread of
the eigenvalues). Natural (traction) boundaries carry the total stress, `-p I + 2 eta_s eps(u) + tau_p` plus the DEVSS-G term. `Psi` is held strongly (Dirichlet) at every P1 vertex of the inflow edges (those with net inflow) of the inflow tags, the corners shared with walls included, and nowhere else, also when walls or an outflow share the tag; neither the constitutive equation nor SUPG acts on those vertices.

The coupled system is solved by Newton's method with its exact matrix: analytic blocks for the linear and bilinear
terms, and complex-step derivatives of the pointwise matrix functions of `Psi` (exact to rounding; the functions are
analytic). A step is halved while the normalized residual does not fall by `1 - 1e-4 s` (at most 10 halvings).
Continuation in `lambda` from the Stokes start: stages `lambda k / 4`, `k = 1..4`; a failed stage halves the step,
down to `lambda / 64`; at most 30 Newton steps per stage, a stage stops after 5 steps in a row that each reduce the
residual by less than the factor 0.9. The held inflow `Psi` follows the stage. The tolerance is a normalized
residual of `1e-10`: momentum, continuity, the gauge, the constitutive rows and the `G` projection are each divided
by their own scale (the sums of the absolute values of their terms), and the largest ratio is taken. The linear
solves are sparse LU (SuperLU, COLAMD) with two refinement steps.

If Newton fails at a stage after at least one stage converged, `ViscoelasticConvergenceError` (a `RuntimeError`)
names **the high-Weissenberg-number problem**: a steady solution may not exist, or not be resolved, at that
Weissenberg number on that mesh. It carries `history` (every normalized residual), `stages` (the relaxation times
tried) and `last_converged_relaxation_time`; no partial result is returned. If the first stage already fails, the
same error has a plain message.

**Cost.** One Newton step costs one sparse LU of the coupled system (about 8 unknowns per vertex). Measured on one
thread: the cylinder mesh C1 (3,154 triangles) 1.4 s per factorization and about a minute per solve from the Stokes
start; C2 (10,040) 5 minutes and 1.8 GB; C3 (23,071) 18 minutes and 3.3 GB (Oldroyd-B, Wi 0.3, 23 Newton steps).
About 30,000 triangles is the practical limit of the direct solver.

## Results

`ViscoelasticFlowResult` (frozen, read-only arrays, `.units`):

| Field | Shape | Unit / meaning |
|---|---|---|
| `mesh`, `model` | | a copy of the solved mesh; the model record |
| `velocity`, `edges`, `pressure` | as `StokesResult` | m/s, node pairs, Pa |
| `conformation`, `log_conformation` | `(N, 2, 2)` | 1, `c` and `Psi` at the vertices |
| `polymer_stress` | `(N, 2, 2)` | Pa, `tau_p` |
| `first_normal_stress_difference` | `(N,)` | Pa, `tau_p,xx - tau_p,yy` |
| `velocity_gradient_projection` | `(N, 2, 2)` | 1/s, `G` (`[c, d] ~ du_c/dx_d`) |
| `volumetric_flow_rate_per_depth`, `wall_shear_stress` | dicts | as `StokesResult`; the wall stress is solvent plus polymer |
| `force_per_depth` | `{tag: (2,)}` | N/m, the force of the fluid on each prescribed-velocity tag from the consistent reaction of the full discrete momentum residual |
| `devss_force_per_depth` | `{tag: (2,)}` | N/m, the DEVSS-G term's share of `force_per_depth` |
| `weissenberg_number` | float | 1, `lambda` times the largest shear rate `sqrt(2 eps:eps)` at the quadrature points |
| `newton_residuals`, `iteration_count`, `continuation` | | every normalized residual, their number, the relaxation times solved (s) |
| `resolution_indicator` | `(N,)` | 1, the resolution indicator at the vertices (see [Resolution warning](#resolution-warning)) |

**The force includes the DEVSS-G term.** The consistent reaction contains `eta_a (2 eps(u) - (G + G^T))`, which is
zero only in the limit `G = grad u`; `devss_force_per_depth` reports its share. On the cylinder meshes it is at
most 0.018 N/m of a drag of about 120–132 N/m (C1, Wi 1e-6; 0.003 on C3).

## Resolution warning

**The resolution indicator.** `resolution_indicator` (`(N,)`, dimensionless) is, at each vertex v,

```text
I(v) = w(v) h_v max over T, T' around v of |grad Psi_T - grad Psi_T'|_F,     w(v) = |tau_p(v)| / max |tau_p|
```

the largest jump of the P1 log-conformation gradient between two triangles that share v (all three components of
both gradient directions, xy counted twice, so it does not change when the mesh and the flow are rotated together),
times the largest longest edge `h_v` of those triangles, weighted by the polymer stress at v against its largest
value (`|.|` the spectral norm). It is zero where Psi is linear and at the vertices where Psi is held (inflow).
Computing it costs 0.1–0.2 s on the 23,071-triangle cylinder mesh C3, against about 1,000 s for the solve.

**The warning.** When the largest `I` reaches `RESOLUTION_THRESHOLD = 0.27`, the solver issues one
`ViscoelasticResolutionWarning` (a `ResolutionWarning`) naming the value, the vertex, the share of vertices at or
above 0.27 and the cell size there that would bring it to 0.27 (`h_v sqrt(0.27 / I)`). The attributes are
`resolution_indicator`, `position` (m), `share` and `element_size` (m). Check by solving again with every edge
halved and comparing `polymer_stress`. The result is returned unchanged.

**How 0.27 was fixed** (pre-registered 2026-12-24, before any held-out run). A run "must warn" when its stress
error `e_tau = max |tau_p - tau_ref| / max |tau_ref|` (spectral norm, over the vertices) is 0.10 or more, and "must
stay silent" at 0.02 or less. On 30 calibration runs (Oldroyd-B and Giesekus channels with the exact solution, ny 4
to 32, wall Weissenberg number 0.5 to 8; flow between turning cylinders, radii 1 and 3, Oldroyd-B at Wi 0.27, 2.7
and 8 on 6 x 48 and 12 x 96 cells, against the closed form; the V6 cylinder on C1 and C2 at Wi 0.3 and 0.6 against
C3) the smallest indicator of the 8 must-warn runs is 0.2708 and the largest of the 14 silent runs 0.2882: the
classes are **not separated** (ratio 0.94). The threshold is the smallest must-warn value rounded down, so no
must-warn calibration run is silent, and 2 of the 14 silent runs warn (Oldroyd-B channel, Wi 4, ny 8, e_tau 0.019;
Giesekus channel, alpha 0.3, Wi 8, ny 16, e_tau 0.0024). Of the four candidates registered, the unweighted forms
warned on 10 and 6 of the 14 silent runs and were rejected. The three turning-cylinder runs on 24 x 192 cells were
not computed: they exceed 12 GB, because the gauge row that fixes the pressure of an enclosed flow fills the LU.

**Held-out runs**, judged with 0.27:

| Set | Run | e_tau | Largest I | Warns | Class |
|---|---|---|---|---|---|
| H1 | Oldroyd-B, turning cylinders, Wi 1.5, 6 x 48 (right / alternating diagonals) | 0.217 / 0.216 | 0.665 / 0.762 | yes / yes | must warn |
| H1 | the same, 12 x 96 | 0.0735 / 0.0745 | 0.223 / 0.247 | no / no | between |
| H1 | Oldroyd-B, Wi 5, 6 x 48 | 0.503 / 0.494 | 1.09 / 1.03 | yes / yes | must warn |
| H1 | Oldroyd-B, Wi 5, 12 x 96 | 0.208 / 0.209 | 0.414 / 0.400 | yes / yes | must warn |
| H1 | Giesekus alpha 0.5, Wi 5, 12 x 96 | 0.0417 / 0.0472 | 0.312 / 0.304 | yes / yes | between |
| H2 | V8 contraction, Wi 0.5 and 1.0, every edge doubled (5,311 triangles), against V8 | 0.201, 0.239 | 0.843, 1.30 | yes, yes | reported, not judged |

All 6 must-warn runs warn. **G1 is not decidable:** it needs at least 3 held-out runs in each class, and no
held-out run is silent. The registered extra runs (the turning cylinders on 24 x 192) do not fit in memory, and H2
cannot be judged: outside the corner disc its two references, the V8 mesh and the same mesh with both channels 1.5
times as long, differ by e_tau 0.545 and 0.617, far above the 0.02 the registration allows. Almost all of it is at
the outlet of V8, a stress-free end at x = 50 L that the longer mesh does not have there; left out the last 2 L,
the difference is 0.027 and 0.050 (post hoc).
Near the re-entrant corner (within 0.25 L) the stress is singular; there H2 leaves the vertices out of e_tau, of the
largest I and of `w`. Without that rule the coarse contraction's largest I is 2.27 and 1.88, at the corner.

**The registered gates and the warning (G2).** The V1–V10 runs that meet their gates should not warn. Four do with
an error of 0.02 or less against the finest mesh of their gate, so G2 is **registered, not met**: V2 Oldroyd-B,
Wi 5, rho 10, ny 8 (I 0.287, e_tau 0.0199 against ny 32); V3 Giesekus, Wi 5, beta 0.59, ny 8 at alpha 0.1, 0.3 and
0.5 (I 0.40, 0.42, 0.49, e_tau 0.011, 0.011, 0.011 against ny 32). This follows from the overlap of the classes: on the calibration set the largest silent value, 0.2882, is above the threshold. On C3, the finest mesh of the V6 gate, the cylinder warns at Wi 0.5, 0.6 and 0.7 (I 0.33, 0.38, 0.39) while its drag meets V6 (a), and the Giesekus cylinder of V7 at alpha 0.01, Wi 0.7 (I 0.41); their e_tau cannot be measured against a finer mesh, so they are listed, not counted. C1 and C2 warn at Wi 0.3 to 0.7 with e_tau 0.079 to 0.38 against C3. V8 warns at the re-entrant corner (I 2.65, 1.97, 1.81 at Wi 0.5, 1.0, 1.5); with the corner rule its largest I is 0.55 and 0.80, at Wi 0.5 at its stress-free outlet, and its e_tau against the 1.5-length mesh 0.545 and 0.617. The V7 runs at rho = 1 kg/m³ (post hoc, not gates) were not run for G2.

**What the warning does not see.** A mesh can be too coarse with a small indicator: the classes overlap, and on
the calibration set 6 of the 30 runs fell between them. The indicator reads only Psi and tau_p, not the velocity,
the pressure or the force. It cannot tell a singular stress (a sharp corner) from a mesh that is too coarse: near a
sharp corner the warning speaks about the corner, and refining there may never silence it. It says nothing about
the high-Weissenberg-number problem, or about a steady state that does not exist.

## Validation

Pre-registered (2026-12-23) with three amendments (A1–A10; amendment 2 for the V2 velocity; amendment 3 for V8,
V1 (a), V1 (b), V2 and the injection checks); criteria are not loosened afterwards, a missed gate keeps its verdict,
and "post hoc" marks anything decided after a result it concerns was seen. Linux, Python 3.12.3, one thread,
`OPENBLAS_CORETYPE=Haswell` (the pinned values also under SkylakeX). The Run column names the commit and date each gate last ran on; the cylinder gates were run again on 2026-12-24 with their files split by case, each case solved from the solver's start rather than continued from the previous Wi's result (a change of method, recorded post hoc; every K the same to 4e-13 relative).

| Gate | Check | Result | Run |
|---|---|---|---|
| V1 (a) | Oldroyd-B channel, lambda = 1e-6 s, ny 16: velocity and pressure within 1e-10 of `solve_stokes` with eta_0 | velocity 5.2e-11, met; pressure 1.16e-8, **registered, not met** (the P1 Psi error in tau_p,xx of the exact outlet traction, O(Wi h²)) | this head (dc7424ca), 2026-12-23 |
| V1 (a), amendment 3 | the same at lambda = 1e-8 s, ny 32 | velocity 2.5e-11, met; pressure 5.47e-10, **registered, not met** (does not fall with lambda: the inflow is given as c, so log c at the inlet keeps a rounding error of about 1e-16 that eta_p/lambda amplifies; post hoc, imposing the exact log c at the inflow lowers it to 1.19e-10, still above the bound, and leaves lambda 1e-6 unchanged) | this head (dc7424ca), 2026-12-23 |
| V1 (b) | cylinder C1: d(Wi) = max \|u(Wi) − u(1e-6)\| / max \|u(1e-6)\| at Wi 1e-4, 1e-3, 1e-2; slope ≥ 1.8 and d(1e-4) ≤ 1e-8 | d = 8.1e-6, 8.2e-5, 8.1e-4, slope 1.00, **registered, not met** (the departure is O(Wi), coefficient 0.081) | 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V1 (b), amendment 3 | slope between Wi 1e-3 and 1e-2 ≥ 1.8; a = d(1e-4)/1e-4 falls from C1 to C2 | slope 0.997, **registered, not met**; a = 0.0811 (C1), 0.0793 (C2): falls, as h^0.02 with h the cylinder-surface edge length (2πR/95, 2πR/240) | 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V1 (c) | C3: K(0.01)/K(1e-6) − 1 in [−3e-4, −0.5e-4] | −1.83e-4, met | 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V1 (e) | lid cavity, Wi 1e-6, n = 8, 16, 32: e(n) against `solve_stokes` falls, last order ≥ 1.8 | 4.35e-7, 8.71e-7, 1.74e-6 (order −1.0), **registered, not met**: the gate's premise (amendment 1: the P1-stress limit differs from Taylor–Hood Stokes) does not hold here. With eta_a = eta_p and the symmetric DEVSS-G term, Psi = lambda (G + G^T) + O(lambda²) in P1 cancels the G term, so the Wi → 0 limit is the Taylor–Hood Stokes solution to O(Wi); what is left is the O(Wi) departure at the lid corners, growing like 1/h (post hoc analysis) | this head (dc7424ca), 2026-12-23 |
| V1 (e), cylinder report | K(1e-6) against `solve_stokes`'s K on C1, C2, C3 | 132.19419 / 132.19419, 132.33261 / 132.33261, 132.34477 / 132.34477 (equal to 1e-11 relative) | 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V2 | Oldroyd-B channel, Wi_wall 0.5, 2, 5, rho 0 and 10, ny 8–32 (amendment 2): e_u falls, last order ≥ 1.8, e_u(32) ≤ 3 e_I(32); N1 ≤ 3 e_I, falling, order ≥ 1.8; amendment 3: N1, e_u ≤ 1e-2 and the pressure e_p(32) ≤ 3 e_I(32), ≤ 1e-2, falling | e_u(32) 2.1e-6, 6.3e-5, 2.2e-4 (orders 2.4, 2.1, 2.1; e_u / e_I ≤ 0.03); N1 7.2e-4, 6.7e-4, 1.0e-3; e_p(32) 2.0e-4, 5.2e-4, 3.4e-3; met (amendment 2: a bound set after the reviewer saw blind values, the A2 numbers came from a one-dimensional prototype, withdrawn) | this head (dc7424ca), 2026-12-23 |
| V3 | Giesekus channel, alpha 0.1, 0.3, 0.5, Wi_wall 0.5, 2, 5, beta 0.59 and 1/9, ny 32: velocity and flow rate ≤ 1e-4, wall shear ≤ 1e-3, N1 and N2 ≤ 3 e_I, all falling | 15 of 18 cases met; **registered, not met**: alpha 0.1, Wi 0.5, N2 4.64e-3 > 3.51e-3 (beta 0.59) and 5.01e-3 > 3.29e-3 (beta 1/9); alpha 0.1, Wi 5, beta 1/9, velocity 2.13e-4 > 1e-4 (N2 is small at alpha 0.1, N2/N1 ≈ −alpha/2; the velocity error falls with order 2.1) | this head (dc7424ca), 2026-12-23 |
| V4 | planar extension patch, Oldroyd-B lambda e 0.1, 0.25, 0.45, Giesekus alpha 0.3 at 0.25, 1, 4: c and u within 1e-12 | ≤ 5.7e-15 and ≤ 6.7e-16, met | this head (dc7424ca), 2026-12-23 |
| V5 | Newton matrix against central differences (distinct, nearly equal, equal eigenvalues), ≤ 1e-6 | ≤ 2.0e-10, met | this head (dc7424ca), 2026-12-23 |
| V6 (a) | C3 drag against Knechtges et al. (2014) M5, ≤ 1e-3 (2e-3 at Wi 0.7) | 1.6e-4, 9.2e-5, 4.6e-4, 5.2e-4, 2.8e-4 at Wi 0.1, 0.3, 0.5, 0.6, 0.7, met | 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V6 (b) | the error falls C1 → C2 → C3 at every Wi unless below 2e-4 at the coarser level | met at Wi 0.1, 0.3, 0.6, 0.7; Wi 0.5 **registered, not met** (C2 4.10e-4, C3 4.62e-4) | 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V6 (c) | C1, Wi 0.3, within 5e-3 | 4.6e-5, met | this head (dc7424ca), 2026-12-23 |
| V7 | Giesekus cylinder on C3 against Becker et al. (2023) Table 3, M3, ≤ 1e-3 (2e-3 at Wi 0.7); beta = 0.59 confirmed in their section 5.1.1 | alpha 0.01: 1.8e-4, 3.1e-5, 2.3e-4, 2.2e-4; alpha 0.1: 1.5e-4, 1.1e-4, 7.8e-5, 5.2e-5 at Wi 0.1, 0.3, 0.5, 0.7; met at the registered rho = 0. Becker et al. used rho = 1 kg/m³, a difference in conditions; post hoc, the same chains at rho = 1 kg/m³ raise K by 1.8e-3, 2.4e-3, 2.9e-3, 3.2e-3 (alpha 0.01) and 1.6e-3, 7.2e-4, 2.5e-4, 8.7e-5 (alpha 0.1) at Wi 0.1, 0.3, 0.5, 0.7, away from the published values | rho = 0 gates and the post hoc rho = 1 kg/m³ runs: 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V8 | 4:1 contraction, beta 1/9, half domain ≤ 30k triangles, L_c against Niethammer et al. M5 within 0.02 (0.03 at Wi 1.5), decreasing; length check ≤ 0.005 | amendment 3 (L_c on the upstream horizontal wall; definition changed after the values were seen): definition check (Newtonian, `solve_stokes`) 1.496; L_c 1.446, 1.368, 1.274 at Wi 0.5, 1.0, 1.5 (references 1.445, 1.367, 1.275), decreasing; length check 0.0018; met. On the registered vertical wall: 2.981, 2.958, **registered, not met** (the wrong wall for the published length). References at Re = 0.01, solved at rho = 0 | this head (dc7424ca), 2026-12-23 to 2026-12-24; the definition check and the four L_c unchanged to the last digit; the length check's base-domain L_c at Wi 1.0 moved by 2.1e-14 (1.367512140819827 to 1.3675121408198063, rounding), the 1.5x domain unchanged, the difference 0.0018 unchanged |
| V9 (a) | C1, target Wi 3.0: raises naming the high-Weissenberg-number problem, last converged < 3.0 s, from a failed stage | refused; last converged 1.828 s, failing stage 1.875 s; met | 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V9 (b) | report: extension patch with inflow I at lambda e = 0.75 | converged; largest c_xx 19.08 | this head (dc7424ca), 2026-12-23 |
| V9 (d) | C2 converges at Wi 0.7, K within 5e-3 of 117.3157 | 117.2607 (4.7e-4), met | 2026-12-24 on ca918f8f, files split by case (each case from the solver's start); the solver's files are the same on this head; values unchanged to 4e-13 relative |
| V10 | blind scikit-fem implementation, same mesh and rule, ≤ max(1e-9, 10 floors): Giesekus channel; Oldroyd-B cylinder C1, Wi 0.3 | channel: velocity 4.1e-6, pressure 1.1e-4, Psi 8.2e-6; cylinder: 1.6e-3, 1.1e-3, 3.3e-3 (drag 2.3e-5); **registered, not met**: the registration left the DEVSS-G form open, and the blind code used the gradient form eta_a (grad u − G):grad v, this engine the symmetric form | this head (dc7424ca), 2026-12-23 |
| V10b (post hoc) | the same against blind records solved with the symmetric form, after the weak form was defined | channel 1.5e-15, 4.4e-14, 4.0e-15; cylinder 4.9e-13, 2.1e-12, 3.1e-12 (drag 5.3e-15); met | this head (dc7424ca), 2026-12-23 |
| A5 | a traction boundary with backflow is refused by name | met | this head (dc7424ca), 2026-12-23 |

On the V10 channel mesh, the choice of the element size h in the stabilization moves the solution by up to 1e-4 in
pressure (5e-4 in log-conformation); this is part of the discretization error.

**The DEVSS-G share of the drag** (A8): 0.018 N/m on C1 at Wi 1e-6 and −0.026 at Wi 0.7; 0.0011 on C3 at Wi 0.3 and
−0.0048 at Wi 0.7, of a drag of 117–132 N/m.

**Injections** (each run once on a scratch copy; amendment 3 added a direct check for j5, j6, j9, j10):
| Injection | Gate run | Outcome |
|---|---|---|
| j1 rotation terms dropped | V2 | all six cases fail (velocity order 0.01) |
| j2 tau_p halved | V2 | all six fail (N1 error 0.5) |
| j3 plain exp for exp(±Psi) − I | V1 (a) at lambda 1e-6 and 1e-8 | both fail: Newton stops at a residual floor 1.7e-11 and 2.0e-9 |
| j4 Giesekus term halved | V3 | all 18 fail |
| j5 SUPG removed | direct check; V6 (c) | direct check fails (constitutive residual 0.65); V6 (c) not discriminating (7.0e-5) |
| j6 DEVSS-G removed | direct check | fails (momentum residual 0.36); V8 not run with it (cost) |
| j7 matrix-function tangent dropped | V5 | all four fail |
| j8 inflow conformation I on the cylinder | V6 (c) | not discriminating (drag unchanged to 1e-12: the inlet is 14 R upstream) |
| j9 force from the surface integral | direct check; V6 (c) | direct check fails (3.0e-3); V6 (c) not discriminating (1.7e-3 < 5e-3) |
| j10 continuation disabled | direct check | fails (stages (lambda,)); V6 at Wi 0.7 not run with it |
| j11 last iterate returned | V9 (a), V9 (b) | V9 (a) fails (no error raised); V9 (b) not discriminating (it converges) |
| j12 stored record changed by 1e-7 at one value | V10, V10b | the record hash refuses it; with the hash recomputed, V10b fails and the pinned V10 does not |
| j13 no step halving | V9 (d) | not discriminating (no stage fails on the chain to Wi 0.7) |

The tests are `tests/galerkin/test_viscoelastic_flow2d_*.py`, `test_log_conformation.py` and
`test_crosscheck_skfem_viscoelastic_flow2d.py`; the cylinder, contraction and V7 tests are slow. Where a gate is not
met the test records "registered, not met" and pins the measured value (labelled post hoc).

## Limitations

- **Steady, planar, single mode.** No transient (start-up) flow, axisymmetric or 3D form, multi-mode spectra, PTT,
  FENE-P or UCM (`eta_s = 0`), no Giesekus `alpha > 1/2`, no temperature dependence, no free surfaces, no
  discontinuous stress elements.
- **The high-Weissenberg-number problem.** Above about Wi 0.7 on the cylinder the wake stress is not mesh-converged
  in any of the published studies and steady solutions are not found beyond about 0.9–1.0; the solver refuses
  rather than return an unconverged state. A coarse mesh can still converge to a steady state where none exists.
- **Convergence beyond Wi 0.9–1.0 is not evidence of a solution:** Newton can converge there, on a coarse mesh
  in particular, to a steady state the published studies do not find.
- **The wake stress** is not validated: only the drag is (it converges much faster than the stress along the rear
  centre line).
- **The cylinder's largest stress does not converge even where the drag does:** the largest tau_xx at Wi 0.7 is
  66, 97 and 119 eta U / R on 1,783, 3,154 (C1) and 10,040 (C2) triangles (not rerun here).
- **Resolution across the channel:** at wall Wi 6 with the exact inflow, on the V2 channel (0.5 m long, 2 cells
  along, ny across), N1 is 9.2 %, 11 %, 2.1 % and 0.39 % wrong over all vertices with 2, 4, 8 and 16 cells across
  (`test_the_documented_channel_measurements`); on a channel 2 m long and 1 m wide (Oldroyd-B, eta_s 0.59, eta_p
  0.41, lambda 1 s, mean velocity 1 m/s, 4 cells along, 2, 4, 8 and 16 across) the stress is 83 %, 13 %, 1.7 % and
  0.26 % wrong over all vertices and 45 %, 6.0 %, 1.6 % and 0.26 % on the middle line (not rerun here).
- **Direct solver only:** about 30,000 triangles is the practical limit (memory and time above).
- **The inflow conformation is the user's:** a wrong inflow state is not refused and converges silently. With
  c = I at the inlet, N1 is 100 % wrong at the inlet, 16 % a quarter height behind the inlet, 1.5 % one height
  behind it. The first two are on the V2 channel at Wi 0.5 (0.5 m long, 1 m wide, 2 cells along, 16 across; 16
  Newton steps, velocity 1.8 % wrong); the last on a channel 2 m long and 1 m wide (Oldroyd-B, eta_s 0.59, eta_p
  0.41, lambda 0.2 s, mean velocity 1 m/s, 10 x 12 squares; not rerun here). `channel_inflow_conformation` gives
  the fully developed channel state.
- **Not verified here:** macOS and Windows (left to the platform runs); the SkylakeX core type was checked for the
  pinned values only.
