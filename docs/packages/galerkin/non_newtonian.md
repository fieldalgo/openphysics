# 2D non-Newtonian (generalized Newtonian) flow

**English** | [한국어](../../locales/ko/pages/packages/galerkin/non_newtonian.md)

`galerkin.non_newtonian` solves steady incompressible flow of a fluid whose viscosity depends on the shear
rate, in 2D, per metre of depth, in SI units, on the Taylor–Hood triangles of
[`galerkin.stokes`](stokes.md) and [`galerkin.navier_stokes`](navier_stokes.md): quadratic (P2) velocity and
linear (P1) pressure.

```text
rho (u . grad) u - div(2 mu(gamma, T) eps(u)) + grad p = f,     div u = 0
eps(u) = (grad u + grad u^T) / 2,     gamma = sqrt(2 eps(u):eps(u))     (the shear rate, 1/s)
```

`rho = 0` is creeping (Stokes) flow. The boundary conditions, the pressure gauge, the element, the refusals of
the input checks and the meaning of every summary are those of [`galerkin.stokes`](stokes.md). The viscosity is
evaluated at the 36 points of the 6x6 Gauss–Duffy rule of each triangle, the rule used for every element
integral of the Stokes solvers.

```python
from galerkin.non_newtonian import Carreau, solve_non_newtonian_flow

law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.01, time_constant=1.0, flow_behavior_index=0.4)
result = solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=0.0,
                                  prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)},
                                  traction={"left": (1.0, 0.0)})
result.shear_rate, result.dynamic_viscosity, result.volumetric_flow_rate_per_depth
```

## Viscosity laws

Each law is a frozen record with keyword-only parameters in SI; it checks its own parameters. `viscosity_model`
is one law, or a `{region name: law}` table with exactly the mesh's region names (laws may differ by region).

| Law | `mu(gamma)` | Parameters |
|---|---|---|
| `Newtonian` | `mu` | `dynamic_viscosity` (Pa s) |
| `PowerLaw` | `clip(mu_r (gamma/gamma_r)^(n-1), mu_min, mu_max)` | `reference_dynamic_viscosity` `mu_r` (Pa s), `reference_shear_rate` `gamma_r` (1/s), `flow_behavior_index` `n > 0`, `minimum_dynamic_viscosity`, `maximum_dynamic_viscosity` (Pa s, both required) |
| `Carreau` | `mu_inf + (mu_0 - mu_inf) (1 + (lambda gamma)^2)^((n-1)/2)` | `zero_shear_viscosity` `mu_0`, `infinite_shear_viscosity` `mu_inf` (Pa s, `0 <= mu_inf <= mu_0`), `time_constant` `lambda` (s), `flow_behavior_index` `n`, optional `arrhenius` |
| `CarreauYasuda` | `mu_inf + (mu_0 - mu_inf) (1 + (lambda gamma)^a)^((n-1)/a)` | as `Carreau`, plus `transition_exponent` `a > 0` |
| `Cross` | `mu_inf + (mu_0 - mu_inf) / (1 + (lambda gamma)^m)` | `zero_shear_viscosity`, `infinite_shear_viscosity`, `time_constant`, `rate_exponent` `m > 0`, optional `arrhenius` |
| `Bingham` | `mu_p + tau_y (1 - exp(-m_r gamma)) / gamma` (Papanastasiou) | `plastic_viscosity` `mu_p` (Pa s), `yield_stress` `tau_y` (Pa), `regularization_time` `m_r` (s) |
| `HerschelBulkley` | the clipped power law `+ tau_y (1 - exp(-m_r gamma)) / gamma` | the `PowerLaw` parameters, plus `yield_stress` and `regularization_time` |

At `gamma = 0` every law takes its limit (`Bingham`: `mu_p + tau_y m_r`). The limits of `PowerLaw` and
`HerschelBulkley` are a hard minimum and maximum, as in other flow solvers; where a limit is active the
viscosity does not depend on the shear rate.

**The consistency index.** The `K` of `tau = K gamma^n` has the unit Pa sⁿ, which changes with `n`, so it
fits neither a fixed-unit argument nor the units registry. The power laws therefore take the viscosity
`mu_r` at a stated shear rate `gamma_r`: `K = mu_r gamma_r^(1-n)`. With `reference_shear_rate=1.0` (1/s),
`reference_dynamic_viscosity` equals `K` numerically.

**Temperature.** `Carreau`, `CarreauYasuda` and `Cross` take
`arrhenius=ArrheniusShift(activation_temperature=E/R in K, reference_temperature=T_ref in K)`:
time–temperature superposition, `mu(gamma, T) = a_T mu(a_T gamma)`, `a_T = exp(E/R (1/T - 1/T_ref))`.
`temperature` (K) is then required: a positive constant or a callback `(x, y) -> (...,)` evaluated at the
quadrature points and at the wall edge midpoints. An array of values is refused before the solve. The
temperature is given, not solved.

## Inputs

| Argument | Meaning |
|---|---|
| `viscosity_model` | a law or a region table of laws |
| `mass_density` | `rho` in kg/m³, a real scalar `>= 0` or an exact region table (`0`: creeping flow); required |
| `prescribed_velocity`, `traction`, `body_force_density`, `element_order` | as in [`solve_stokes`](stokes.md) |
| `temperature` | K, required when and only when a law carries an `ArrheniusShift` |
| `initial_velocity` | `None`, or a `(N + E, 2)` array at the P2 degrees of freedom (for example a solution at a nearby parameter) |
| `coordinate_system` | `"cartesian"` only; the axisymmetric form is refused in this version |

## Solution

When every law is `Newtonian`, the solve is [`solve_stokes`](stokes.md) (`rho = 0`, no initial velocity) or
[`solve_navier_stokes`](navier_stokes.md), unchanged: the velocity and pressure are bit-identical to theirs.

Otherwise the velocity and pressure are solved together by Newton's method with the exact derivative of the
viscosity,

```text
d/du [int 2 mu eps(u):eps(v)] [w] = int 2 mu eps(w):eps(v) + int (4 mu'(gamma)/gamma) (eps(u):eps(w)) (eps(u):eps(v))
```

and the convection's Newton part, from a Newtonian solve with each law's start viscosity (`mu_0`, `mu_r`,
`mu_p + tau_y m_r` capped at `1000 mu_p`; times `a_T` with a shift). A step is halved while the normalized
residual does not fall by the factor `1 - 1e-4 s` (at most 10 halvings). If Newton stops (30 steps, 5 slow
steps in a row, or the line search exhausted), the solve continues in stages: the flow behaviour index from 1
to its value in 8 equal steps, and the Papanastasiou time from `1/gamma_scale` up by factors of 10
(`gamma_scale` the largest shear rate of the start solution). The tolerance is a normalized residual of
`1e-10`: the momentum residual at the free velocity degrees of freedom, the continuity residual and the
pressure gauge are each divided by their own scale (the sums of absolute terms), and the largest ratio is
taken. One common scale would mix N/m with m²/s: in a 1 m cavity at `mu_0 = 1e-7` Pa s it stopped one step
early, `1.0e-7` (relative velocity) from the solution of the same dimensionless problem at other unit
scales, which now agree to `1.3e-15`. Otherwise `NonNewtonianConvergenceError` (a `RuntimeError`) carries the
residual `history` and the `stages` tried; no partial result is returned.

The residual tolerance is not the error of the solution: in the Carreau channel of the tests the last residual
`9.0e-11` leaves the velocity `2.2e-8` (relative) from the converged discrete solution, one Newton step away
(the next step reaches `2e-16`). Two solves from different starts can therefore differ at that level; with a
tighter tolerance they agree to rounding.

## Results

`NonNewtonianFlowResult` (frozen, read-only arrays, `.units`):

| Field | Shape | Unit / meaning |
|---|---|---|
| `velocity`, `edges`, `pressure` | as `StokesResult` | m/s, node pairs, Pa |
| `quadrature_points` | `(T, 36, 2)` | m, the points where the next four are given |
| `shear_rate` | `(T, 36)` | 1/s |
| `dynamic_viscosity` | `(T, 36)` | Pa s, `mu(gamma, T)` |
| `equivalent_stress` | `(T, 36)` | Pa, `mu gamma`, the magnitude of the viscous stress |
| `yielded` | `(T, 36)` bool or `None` | `equivalent_stress > tau_y` where the law has a yield stress, `True` elsewhere; `None` when no law has one |
| `volumetric_flow_rate_per_depth`, `wall_shear_stress` | dicts | as `StokesResult`; the wall viscosity is taken at the edge midpoint from the owning triangle |
| `viscous_dissipation_per_depth` | float | W/m, `int mu gamma^2` |
| `newton_residuals`, `iteration_count`, `continuation` | | the residual after every Newton step, their number, the stages solved (`("target",)` without continuation) |
| `rounding_level` | 1 | the factor by which rounding at the absolute pressure level limited the stop; on the Newtonian path that of `galerkin.navier_stokes`, for creeping flow that of the Stokes solution ([pressure reference](navier_stokes.md#pressure-reference-2026-12-23)) |

The yielded map depends on the regularization: with Papanastasiou's law the fluid is never rigid, and the map
marks where the stress exceeds `tau_y`. In plane Poiseuille flow `mu gamma = G |y|` exactly, so the map's
boundary does not move with `m_r`; in general flows it does, and the unyielded region should be read together
with a study in `m_r`.

## Validation

Pre-registered (2026-12-22, with one amendment before any solve); the criteria are not loosened afterwards.
Linux, Python 3.12.3.

| Gate | Check | Result |
|---|---|---|
| G1 | Newtonian law equals `solve_stokes` and `solve_navier_stokes` (cavity Re 100) | bit-identical, met |
| G2 | the quadrature-point path at constant viscosity, ≤ 1e-12 | 9.4e-16 … 7.5e-15, met |
| G3 | plane Poiseuille against closed forms and 1D root solutions at ny = 32: ≤ 1e-4 (Carreau, Carreau–Yasuda, Cross, power law n = 1.5), ≤ 1e-3 (power law n = 0.5, Bingham, Herschel–Bulkley); wall shear ≤ 1e-3; plug half-width within H/32 | met except the power law n = 1.5 velocity: 1.78e-4 > 1e-4, **registered, not met** (its flow rate and wall shear meet theirs; the error sits at the centre line, and a mesh graded toward it lowers it to 2.9e-5) |
| G4 | manufactured solutions, orders on the last two pairs of 8–64: velocity L2 ≥ 2.8, H1 ≥ 1.8, pressure ≥ 1.8 | ≈ 3.0, 2.0, 2.0 (Carreau, power law n = 1.5, Carreau with rho = 10), met |
| G5 (a) | Newton matrix against central differences, ≤ 1e-6 | ≤ 1e-9 for every law, met |
| G5 (b) | quadratic convergence, last two ratios ≥ 1.8 | 1.743 and 1.935, **registered, not met** (full Newton steps; measured with a tighter tolerance, the ratios run 1.35, 1.74, 1.93 before rounding: the approach to the asymptotic rate) |
| G6 | independent scikit-fem implementation, same mesh and quadrature, ≤ 1e-9 | Carreau cylinder 4.9e-15, power-law cavity 8.0e-16, Bingham channel 2.1e-13, met |
| G7 | lid-driven cavity Re 100 against Ghia et al. (1982), within 0.02 U | n = 1 met (−0.2140 and −0.2091 against −0.2109 and −0.2058); n = 0.5 and 1.5 **registered, not met: no source** (no published table reachable) |
| G8 | Bingham channel, error of the flow rate against the exact Bingham fluid vs `m_r`: slope in [−1.2, −0.8] | −0.976 at ny = 32 over `m_r gamma_s` = 1e2–1e3, met |
| G9 | Arrhenius: uniform T equals the rescaled law ≤ 1e-14; temperature across a channel ≤ 1e-4 | 3.49e-14 on Linux, **registered, not met** (rounding, estimated); 9.996e-5, met |

The tests are `tests/galerkin/test_non_newtonian_*.py` and `test_crosscheck_skfem_non_newtonian.py`. Where a
gate is not met the test records "registered, not met" and pins the measured value (labelled post hoc).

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
| `non_newtonian` | the Bingham channel of the result-surface test (8 cells across, creeping) | 0 | 2.2e-4 | 7 | 0 | 0 | normal |
| | | 1e3 | 2.6e-4 | 7 | 3.7e-13 | 4.4e-13 | normal |
| | | 1e5 | 7.4e-3 | 7 | 2.1e-11 | 3.2e-11 | normal |
| | | 1e7 | 0.73 | 7 | 1.5e-9 | 3.0e-9 | normal |
| | | 1e9 | 73 | 6 | 2.3e-7 | 3.3e-7 | silent |
| | | 1e11 | 7.3e3 | 5 | 9.7e-6 | 5.6e-5 | warned |

The gates, the injections and the comparison of the existing cases are in [the full section](navier_stokes.md#pressure-reference-2026-12-23).

## Limitations

- **A flow at rest from a moving start.** When the solution is at rest (every prescribed velocity 0, no
  traction or body force) and `initial_velocity` is not zero, the solve ends in `NonNewtonianConvergenceError`:
  the iterate goes to zero with its own scales, so the normalized residual stays near 0.2 (measured on a
  Carreau cavity). Started from `None`, the same flow returns at once with zero velocity.
- **Planar only.** The axisymmetric (r, z) form is refused: its hoop term uses its own quadrature rule, where
  the viscosity and its derivative would need their own checks. No 3D, no transient flow.
- **Generalized Newtonian only.** No viscoelasticity, thixotropy, wall slip or pressure-dependent viscosity;
  the temperature is given, not solved.
- **Regularized yield stress.** Bingham and Herschel–Bulkley use Papanastasiou's regularization; the exact
  (unregularized) problem is not solved. On a fixed mesh the error against the exact yield-stress fluid falls
  like `1/m_r` only while the discretization error stays smaller: for large `m_r` it rises again (in the
  registered Bingham channel, beyond `m_r gamma_s ≈ 1e3` at ny = 32). Refine the mesh together with `m_r`.
- **Low regularity.** A shear-thickening power law (`n > 1`) has a velocity like `xi^(1 + 1/n)` where the
  shear rate vanishes; P2 converges more slowly there (about first order at the channel centre line for
  `n = 1.5`).
- **No stabilization** at high Reynolds number, as in `solve_navier_stokes`.
- **Not verified here:** macOS and Windows (left to the platform runs).
