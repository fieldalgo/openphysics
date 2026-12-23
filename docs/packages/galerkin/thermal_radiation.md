# Surface radiation in heat conduction

[한국어](../../locales/ko/pages/packages/galerkin/thermal_radiation.md)

`galerkin.thermal.solve_steady_heat` and `galerkin.transient_heat.solve_transient_heat`
take `radiation=`: exterior edges that lose heat to their surroundings by grey-body
radiation, alone or together with [flux and convection](thermal_flux_robin.md) on the same
edges. The 2D planar and axisymmetric solves take it, steady and transient, and so does
the steady and transient 3D solves `galerkin.thermal3d.solve_steady_heat_3d` and
`galerkin.transient_heat3d.solve_transient_heat_3d` on tagged faces ([steady 3D](#steady-3d),
[transient 3D](#transient-3d)).

## API and units

```python
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import solve_steady_heat

mesh = rectangle_mesh(0.1, 0.02, 20, 4)
left_nodes = mesh.boundary["left"].tolist()
result = solve_steady_heat(
    mesh, thermal_conductivity=2.0, prescribed_temperature={i: 600.0 for i in left_nodes},
    convection={"right": (10.0, 290.0)},
    radiation={"right": (0.8, 300.0)},          # (emissivity, ambient_temperature in K)
)
result.outward_radiative_heat_rate_per_depth    # W/m per node, positive leaves the body
result.newton_residuals                         # Newton convergence record
```

Each radiating edge loses

`q_rad = emissivity * sigma * (T^4 - T_amb^4)`,

with `sigma = scipy.constants.Stefan_Boltzmann` and absolute temperatures in K, so the
boundary condition becomes `q.n = g_out + h*(T - T_conv) + q_rad`.

| Input | Contract |
| --- | --- |
| radiation | Mapping exterior edge tag to `(emissivity, ambient_temperature)` |
| emissivity | `0 <= emissivity <= 1`, dimensionless; a scalar or a `(points_m, outward_normals)` callback like the convection pair |
| ambient_temperature | Absolute K, `> 0`; a scalar or such a callback |
| Edges | Validated as the convection edges are: exterior, one owner, no duplicate within `radiation`, not between two prescribed nodes; one radiation, one convection and one flux condition may share an edge |
| Temperatures | With a positive emissivity, every prescribed temperature (each step in a transient) and the initial temperature of each radiating node must be `> 0` K |

The surroundings are a black enclosure at `T_amb` that the surface sees alone: there is no
view factor between surfaces of the body, no participating medium and no spectral or
directional emissivity. In the transient solves the emissivity is constant and the ambient
temperature may vary in time ([time-dependent ambient temperature](#time-dependent-ambient-temperature)).
Radiation exchanged between surfaces is `enclosure_radiation=` of the steady solves (planar 2D and
3D): see [radiation exchange between surfaces](enclosure_radiation.md) and
[its 3D page](enclosure_radiation_3d.md). The transient solves `solve_transient_heat` and
`solve_transient_heat_3d` have no such parameter: passing it raises Python's `TypeError`
(`unexpected keyword argument 'enclosure_radiation'`).

Results add `outward_radiative_heat_rate` (axisymmetric, W over the revolution) or
`outward_radiative_heat_rate_per_depth` (planar, W/m): the consistent nodal integral of
`q_rad`. The heat balance per component is
`generated + reaction - G - C - R = 0` in the steady solve and
`storage = generated + reaction - G - C - R` at every transient step. Without `radiation`
the field is `None`. `newton_residuals` is `None` unless an emissivity is positive.

Axisymmetric solves weight the edges by `2*pi*r`; a nonzero emissivity on a
symmetry-axis edge is refused, like a flux or a heat transfer coefficient there.

## Newton solve

The term is nonlinear in T. The steady solve starts from the solution with the radiation
linearized at the ambient temperature (a Robin term with `h_rad = 4 emissivity sigma
T_amb^3`) and iterates Newton's method on the exact tangent

`dR_a/dT_b = integral of 4 emissivity sigma T^3 phi_a phi_b ds`,

with the radiated rate and its tangent integrated by the four-point Gauss edge rule (exact
for the quartic of a linear edge temperature). Every transient backward-Euler step runs the
same iteration from the previous state. The iteration stops when the free residual is at its
rounding floor: exactly zero, or below 1e-8 of its scale and no longer halving. The solvers'
own normalized free-residual and component heat-balance checks (1e-10) then apply unchanged.
A step that would make a radiating node's temperature nonpositive is halved; more than 30
halvings or 50 iterations raise `RadiationNewtonError`. It has the form of
`JouleConvergenceError`: a `RuntimeError` with `reason`, `history` (the normalized free
residual of every completed iterate, each on its own iterate's scale) and `last_temperature`
(a read-only copy of the failed iterate's nodal temperature in K). In a transient it is
chained from `TransientHeatStepError`.

`newton_residuals` lists the largest free residual of each iterate, all divided by the
residual scale of the converged one, so the record shows the order of convergence. A
transient result holds one such tuple per step.

A component without prescribed temperature or positive convection is anchored by
radiation: the steady solve then needs no other condition.

Every emissivity 0 gives the solve without radiation bit for bit (the radiative rate is
then zeros). Radiation takes NumPy values only: JAX or PyTorch inputs are refused
(`TypeError`), and so is `motion=` (no shape derivative of the nonlinear solve).

## Limits of floating point

The Newton iterate is a temperature in K stored as a double, so its spacing is about
`2.2e-16 * T`. Multiplied by the conductance of an element, that spacing is the smallest
residual a solve can reach. When the conductance dwarfs the radiated and stored heat (a
very conductive, nearly isothermal body near equilibrium) that floor can exceed the 1e-8
Newton acceptance, and the step is refused with `RadiationNewtonError`. Measured on the
lumped 1 cm square with `k = 1e6 W/(m K)` cooling from 1000 K toward a 300 K ambient
(100 steps over 600 s): at step 13 the residual stops at 8.7e-8 W/m with a mean temperature
of 334.3 K, where `2.2e-16 * 334.3 K * 1e6 W/(m K) = 7.4e-8 W/m`; on a residual scale of
8.24 W/m that is 1.06e-8. The same body cooling from 1000 K to 500 K (the validation case
below) converges at every step.

The heat-balance check of a solve accepts `1e-10` of the throughput plus the rounding floor of its own sum, `4 eps`
times the sum of the nodal residual scales ([steady 3D heat](thermal3d.md)). In the transient solves those scales are
the products the residual forms: the conduction multiplies each component's centered temperature, which is nearly zero
on such a conductive, nearly isothermal body. On the same lumped square cooling toward a near-zero ambient (transient
2D) the floor measures 1.6e-5 of the relative term. A 3D cube of 1 cm with `k = 1e8 W/(m K)` following a lumped
history from 600 K in 6 s steps stops at its third interval with `RadiationNewtonError` (the limit above); its two
accepted balances have a floor of 9.0e-6 of the relative term.

## Steady 3D

```python
result = solve_steady_heat_3d(
    mesh, thermal_conductivity=2.0, prescribed_temperature={i: 600.0 for i in x0_nodes},
    convection={"x1": (10.0, 290.0)},
    radiation={"x1": (0.8, 300.0)},             # {face tag: (emissivity, ambient K)}
)
result.outward_radiative_heat_rate              # (N,) W, positive leaves the body
```

`radiation` maps `mesh.tagged_faces` tags to constant `(emissivity, ambient_temperature)`
pairs, as 3D convection takes constants. Faces are validated as the convection faces are
(nonempty exterior tag, no duplicate triangle within `radiation`, not every triangle fully
prescribed). The radiated rate and its tangent are integrated with Radon's seven-point
triangle rule, exact for the degree-5 integrands of a linear face temperature.
`SteadyHeat3DResult` adds `outward_radiative_heat_rate` (W) and `newton_residuals`;
`relative_conservation_residual` then also subtracts the radiated heat.

With a positive emissivity the solve is the internal `galerkin._radiation3d` Newton solve,
with the 2D stopping rule and `RadiationNewtonError`: one reference temperature per connected
component (a component held by radiation alone takes the ambient of its first radiating face)
and direct sparse solves at every size. The regional reference temperatures of high
conductivity contrast, the conjugate-gradient path above 10,000 unknowns, thermal contact and
`motion=` are not used with radiation (contact and motion are refused). Every emissivity 0
runs the solve without radiation, bit for bit, and reports a zero radiative rate.

## Transient 3D

`solve_transient_heat_3d(..., radiation={face tag: (emissivity, ambient_temperature)})` takes the
same constant pairs. `TransientHeat3DResult` adds `outward_radiative_heat_rate` (S-1, N) W and
`newton_residuals` (one record per interval); every interval then satisfies
`storage = generated + reaction - G - C - R`. With a positive emissivity each backward-Euler
interval is solved by the shared Newton loop from the previous state, on the increment from one
reference temperature per connected component (its first node's initial temperature), with the
storage written as `M (u - u_prev)/dt` and the conduction applied to the field centered on the
component, and a direct sparse solve per iteration. A callable source is evaluated at each
interval's midpoint, as in the linear solve. After Newton the interval passes the linear 3D
solve's free-residual check (1e-10 of its nodal scale `|M| |du|/dt + |K + H| |du| + |rhs|`, plus
the radiated magnitude) and a per-component heat balance (1e-10). The initial temperature of
every radiating node and every prescribed temperature must be > 0 K; thermal contact is refused,
and the step factorizations shared between intervals and the regional (high-contrast)
references of the linear solve are not used. Every emissivity 0 gives the linear solve bit for
bit, with a zero radiative rate.

The rounding floor of the 1 cm cube at `k = 1e6 W/(m K)` cooling from 1000 K to 500 K: the
Newton residual stops at 1.4e-9 to 1.8e-9 of its scale (1.65e-9 W at a mean of 501 K, of the
order of `2.2e-16 * T * k * h` = 5.6e-10 W with the element size h = 5 mm), below the 1e-8
acceptance; the interval heat balance is then at most 2.2e-14.

### Transient 3D with a conductivity model

`thermal_conductivity` may be a `ThermalConductivityModel` (alone or in the region table) together
with `radiation`: the radiating faces then enter the model's Newton solve of each interval
([transient 3D k(T)](thermal_nonlinear_conductivity.md#transient-3d)): their outward rate in the
residual and the scale, 4 ε σ T³ on the faces in the exact tangent, with the model's one reference
temperature for the mesh. The result has `thermal_conductivity`, `outward_radiative_heat_rate` and
one Newton record per interval; the interval's free-residual check (1e-10) includes the radiated
magnitude. Constant emissivity and ambient temperature only: a `callback(time)` ambient with a model
is refused (`ValueError`). Thermal contact stays refused with a model. Every emissivity 0 gives the
model solve without radiation bit for bit, with a zero radiative rate.

Checks fixed before measuring (`tests/galerkin/test_thermal_radiation3d_transient_conductivity_model.py`,
`tests/galerkin/test_crosscheck_skfem_thermal_radiation3d_transient_conductivity_model.py`; Linux x86-64,
Python 3.12, 2026-12-15):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| B0 | every emissivity 0; a constant model with radiation against the constant-k radiating solve | bit for bit; 1e-12 relative | bit for bit; 1.4e-16 (temperature), 6.6e-16 (radiative rate) |
| B1 | lumped 1 cm cube, k(T) = 1e6 (1 + 1e-3 (T − 300 K)) W/(m K) (Bi ≤ 1.1e-7), ε = 0.8 to 300 K, 1000 K to the exact 500 K of the lumped closed form (Incropera & DeWitt §5.3), 50–400 steps | end error ≤ 2e-3 of the drop at 400 steps, order ≥ 0.9, Richardson ≤ 2e-4 | 7.74e-3, 3.90e-3, 1.96e-3, 9.82e-4; orders 0.988, 0.994, 0.997; 4.4e-6 |
| B2 | manufactured slab T = 660 − 600 x + 200 (1 − e^(−t/1000 s)) φ(x/L), φ(u) = u(1 − u)², L = 0.1 m, k(T) = 5 (1 + 1e-3 (T − 300 K)), radiation ε = 0.7 on x1 to the matched constant 420.767 K, source per tetrahedron at its centroid and the interval midpoint; `box_mesh(0.1, 0.01, 0.01, nx, 1, 1)`, nx = 10, 20, 40 with 20, 80, 320 steps | max nodal error at 2000 s over the amplitude 25.62 K: decreasing, order ≥ 1.8, finest ≤ 1e-2 | 1.743e-2, 8.759e-3, 4.193e-3: decreasing and finest met; **order 0.99, 1.06: registered, not met** |
| B2′ (registered retry) | the B2 case refined in x, y and z together: (nx, ny = nz) = (10, 1), (20, 2), (40, 4), (80, 8), h = 10 to 1.25 mm, with 20, 80, 320, 1280 steps | as B2 | 1.743e-2, 6.825e-3, 2.319e-3, 7.330e-4: decreasing and finest met; **orders 1.35, 1.56, 1.66: registered, not met** (the finest level, 6,561 nodes, took 460 s and 966 MiB; its row runs only when `OPENPHYSICS_RADIATION3D_KT_GATES=1` is set: the main-only job `galerkin-order-gates` runs it on main pushes and manual dispatch, inside the required `tests` check, and pull request CI runs the three coarser levels only) |
| B3 | box with fixed face, radiation, convection, flux, source; 40 geometric steps to 1e7 s against `solve_steady_heat_3d` with the same model | max nodal \|ΔT\| / max T_steady ≤ 1e-8 | 1.3e-16 |
| B4 | the B3 run, every interval | \|storage − generated − reaction + prescribed + convective + radiative\| ≤ 1e-10 of the gross rate | 2.7e-16 |
| B5 | a 1500 K body against a 300 K wall, ε = 1, dk/dT = 1e-2 W/(m K²), one 100 s interval | p_j = ln(r_(j+1)/r_j)/ln(r_j/r_(j−1)) over the triples with r_(j+1) > 16 ε_machine r_0: at least two, the last ≥ 1.8 | five counted (1.11, 1.36, 1.79, 1.87, 2.06); the last 2.06 |
| B6 | the B0 box with the model, five steps, against scikit-fem's own forms (k on the element mean, its own Newton loop) on the same mesh | 1e-9 relative | 9.6e-16 (temperature), 2.3e-15 (radiative rate) |
| B7 | refusals above, an out-of-range initial temperature, a radiating node at 0 K, a forced Newton failure | the error named | as stated |
| F1–F3 | fault injections: the dk/dT term dropped from the tangent; the radiation sign flipped; exponent 3 in place of 4 | B5 fails; B1 and B2 fail; B1 fails | as stated (F1: the last counted Newton order 1.10, 19 iterations) |

B2's order clause, registered and not met, stays recorded. B2 does not exercise a time-varying radiated rate (φ has zero value and slope at x1, so the face sees a constant flux); B1 and B5 do. Post hoc (measured after the result, not gated): with
k constant, a constant flux in place of the radiation, or a steady solve with a constant source and a
quadratic solution, the largest nodal error on this one-cell-thick column is still first order at the
x1 end. The cause is that the registered refinement kept the cross-section at one cell, so the cells
grow more anisotropic with nx, not k(T) or the radiation. Refined in all directions, the steady
quadratic case reaches orders 1.33 and 1.56 (0.01 m section) and 1.66 and 1.72 (0.1 m cube): the
largest nodal error of P1 tetrahedra is still before its asymptotic order there. The registered retry B2′ refines the transient case the same way: its orders rise (1.35, 1.56, 1.66) but stay below 1.8 down to h = 1.25 mm.

## Time-dependent ambient temperature

The transient solves take an ambient temperature that varies in time, for a thermal cycle of the
surroundings. In 2D (`solve_transient_heat`) it takes the four forms of the convection data: a
scalar, `callback(position, outward_normal)`, `callback(time) -> scalar` or
`callback(position, outward_normal, time) -> (Q,)` (told apart by the number of required
positional parameters). In 3D (`solve_transient_heat_3d`) it is a scalar or
`callback(time) -> scalar`. A time-dependent value is sampled at `time[0]` for validation and then
at the END of every backward-Euler step, as every time-dependent boundary value is, so the
history is first order in time; each step's radiation term, its tangent and the radiated rate use
that step's ambient. The emissivity does not depend on time (a time-dependent form is refused),
and the steady solves refuse a time-dependent value. A constant `callback(time)` gives the
scalar's solve bit for bit.

```python
radiation={"right": (0.8, lambda t: 400.0 + 100.0 * np.sin(2 * np.pi * t / 2000.0))}
```

## Natural convection h(T), steady 3D

```python
result = solve_steady_heat_3d(
    mesh, thermal_conductivity=2.0, prescribed_temperature={i: 350.0 for i in z0_nodes},
    natural_convection={"z1": (5.0, 300.0)},     # {face tag: (h0, ambient K)} or (h0, ambient K, n)
)
result.outward_natural_convective_heat_rate     # (N,) W, positive leaves the body
```

`natural_convection` is a convection whose coefficient follows the temperature difference:
the faces lose q = h0 |T - T_amb|^n (T - T_amb), so h(T) = h0 |T - T_amb|^n. The default
exponent is n = 1/4 (laminar natural convection); a third tuple entry gives another n in
[0, 1]. h0 >= 0 is in W/(m² K^(1+n)). Faces are validated as for `radiation`, and the rate and
its tangent (1 + n) h0 |T - T_amb|^n are integrated with the same seven-point rule; the
integrand is not a polynomial, so the rule is not exact on a face whose temperature varies.
It may share faces with `convection`, `inward_heat_flux` and `radiation`; with radiation both
enter one Newton solve (`galerkin._natural_convection3d.NonlinearFaces`).

The Newton solve is the shared `galerkin._heat_newton` loop radiation uses, with its stopping rule; it
raises `HeatNewtonError` (exported by `galerkin.thermal3d`, the base of `RadiationNewtonError`). The tangent
is zero where T = T_amb, so the solve does not start from a linearization at the ambient. It
starts from the solution with the constant coefficient h0 · ΔT_ref^n, where ΔT_ref is the
largest |T_D − T_amb| over the prescribed temperatures T_D, and at least 1 K; it is 1 K without
a prescribed temperature. A positive h0 holds a component without a prescribed temperature, as
a positive emissivity does. `SteadyHeat3DResult` adds `outward_natural_convective_heat_rate`
(W), which `relative_conservation_residual` subtracts too. Thermal contact and `motion=` are
refused. Every h0 0 runs the solve without it bit for bit, with a zero rate.

## Natural convection h(T), steady 2D

```python
result = solve_steady_heat(
    mesh, thermal_conductivity=2.0, prescribed_temperature={i: 350.0 for i in left_nodes},
    natural_convection={"right": (5.0, 300.0)},     # {edge tag: (h0, ambient K)} or (h0, ambient K, n)
    coordinate_system="cartesian",                 # or "axisymmetric"
)
result.outward_natural_convective_heat_rate_per_depth   # (N,) W/m; W over the revolution when axisymmetric
```

The 2D form of the 3D term above: edges lose h0 |T − T_amb|^n (T − T_amb), n = 1/4 by default or a
third entry in [0, 1]. h0 >= 0 and the ambient are scalars or callbacks(position, outward_normal)
like radiation's pair; n is a constant. The edges are validated and integrated as radiation's
(four-point Gauss, 2πr in axisymmetric coordinates, where a nonzero h0 on a symmetry-axis edge is
refused). It shares edges with convection, flux and radiation; with radiation both enter one Newton
solve (`galerkin._natural_convection.NonlinearEdges`). The solve starts from the constant coefficient
h0 · max(1 K, largest |T_D − T_amb|)^n and raises `HeatNewtonError` if it does not converge. NumPy
values only, steady only (`solve_transient_heat` does not take it), refused with `motion=`. Every h0 0
gives the solve without it bit for bit, with a zero rate.

## Validation

`tests/galerkin/test_thermal_radiation.py` holds the gates registered before the
implementation was measured; the values below are the measured ones.

| Case | Reference | Measured | Gate |
| --- | --- | --- | --- |
| Slab, 600 K on one face, radiation and convection on the other | root of the quartic surface balance (brentq; mpmath agrees to 1e-14) | max nodal error 1.4e-15 of T_s (P1 is exact for the linear field) | 1e-10 |
| Slab generating Q, radiating from both faces | `T_s = (T_amb^4 + Q L / (2 eps sigma))^(1/4)` plus the parabola | L2 error of the rise 1.6e-3 → 2.6e-5 on 8–64 cells; orders 1.98, 1.99, 2.00; Richardson mean 4.8e-8 | 2e-3, >= 1.8, 2e-4 |
| Axisymmetric solid cylinder generating Q, radiation and convection on its side | `T(r) = T_s + Q (R^2 - r^2)/(4k)` with the quartic root T_s | 5.7e-4 → 9.2e-6; orders 1.97, 1.99, 2.00; Richardson mean 1.1e-8 | same |
| Manufactured 2D field: radiation, convection and a correcting flux on the right edge, radiation and flux on the top | the field itself | 4.4e-3 → 7.0e-5; orders 1.99, 2.00, 2.00; Richardson mean 4.5e-9 | same |
| Small rises above ambient | Robin solve with `h_rad = 4 eps sigma T_amb^3` | relative gap 4.4e-3, 2.2e-3, 1.1e-3 for rises 6, 3, 1.5 K (halving); 2.2e-5 at rise/T_amb = 1e-4 | ratio 2 ± 10 %, 1e-3 |
| Lumped cooling by radiation from 1000 K to 500 K (k = 1e6 W/(m K), Biot about 5e-7) | exact `t(T) = rho c V/(eps sigma A) · [ln((T0-a)(T+a)/((T0+a)(T-a))) - 2 (atan(T0/a) - atan(T/a))]/(4 a^3)` | error 3.87, 1.95, 0.98, 0.49 K for 50–400 steps (orders 0.99, 0.99, 1.00); 0.49/500 = 9.8e-4; Richardson 4.4e-6 | 2e-3, >= 0.9, 2e-4 |
| 3D box slab (0.1 m, 8 x 2 x 2 cells), 600 K on x0, radiation and convection on x1 | the quartic root, as in 2D | max nodal error 1.5e-15 of T_s; Newton orders 1.99, 2.00 | 1e-10 |
| 3D generating box slab radiating from x0 and x1 | the 2D closed form | L2 error of the rise (conical-product Gauss on the tetrahedra) 5.4e-3, 1.5e-3, 3.8e-4, 9.5e-5 on 4–32 cells along x; orders 1.89, 1.96, 1.98; Richardson mean 1.2e-6 | 2e-3, >= 1.8, 2e-4 |
| Transient 3D: 1 cm cube radiating from six faces, k = 1e6 W/(m K), 1000 K to 500 K | the exact `t(T)` with A/V = 6/side | error 3.87, 1.95, 0.98, 0.49 K for 50–400 steps (orders 0.99, 0.99, 1.00); 9.8e-4 of the drop; Richardson 4.4e-6; balance <= 2.2e-14 | 2e-3, >= 0.9, 2e-4, 1e-10 |
| Transient 3D cube to a vanishing ambient (1e-12 K), 20 s | the closed form with A/V = 6/side | first order, Richardson within 2e-4 | >= 0.9, 2e-4 |
| Transient 3D box slab against the 2D slab (same nx, 40 steps over 2000 s; 600 K on x0, radiation and convection on x1) | the 2D transient radiating solve | gap of the surface temperature histories 7.7e-4, 1.8e-4, 3.7e-5, 1.0e-5 of the drop for nx = 8–64 (orders 2.07, 2.29, 1.84); after 1e7 s the state equals the steady 3D radiating solve to 5.7e-16; Newton orders 2.03 | <= 2e-3, >= 1.8, 1e-8, >= 1.8 |
| Ambient(t), lumped 1 cm square (2D) and cube (3D), k = 1e6 W/(m K) (Biot <= 2.2e-7): manufactured T = 600 + 150 sin(2 pi t / 600 s) K over one period | the history itself, driven by `Ta = (T^4 + rho c (V/A) T' / (eps sigma))^(1/4)` (min of Ta^4 4.05e10 K^4 in 2D, 4.08e10 in 3D; Ta 449–750 K) | largest error 0.645, 0.324, 0.162, 0.081 K (2D) and 0.435, 0.218, 0.109, 0.055 K (3D) for 100–800 steps; orders 0.99–1.00; finest 2.7e-4 (2D) and 1.8e-4 (3D) of the swing; Richardson of the history 8.6e-7 and 5.6e-7 | >= 0.9, 2e-3, 2e-4 |
| Ambient(t) step from 300 to 500 K at a grid time (2D and 3D, fixed edge, convection) | the two runs joined at the step, restarted from the state there | 1.6e-16 of the largest temperature (4–5 Newton iterations per step in both) | 1e-8 (the Newton acceptance) |
| Ambient(t) thermal cycle 400 + 100 sin(2 pi t / 2000 s) K, 3D box slab against the 2D slab (80 steps over 4000 s) | the 2D transient radiating solve | gap of the surface histories 6.2e-4, 1.5e-4, 3.1e-5, 8.5e-6 of their swing for nx = 8–64 (orders 2.07, 2.27, 1.85); Newton orders 1.81–2.51; balances <= 2.5e-13 | >= 1.8, 2e-3, >= 1.8, 1e-10 |
| Lumped cooling to a vanishing ambient (1e-12 K), 20 s from 1000 K | `T = T0 (1 + 3 eps sigma (A/V) T0^3 t/(rho c))^(-1/3)` = 422.6 K | error 2.22, 1.11, 0.56 K for 100–400 steps (orders 0.99, 1.00); Richardson 5.8e-6 of the drop | >= 0.9, 2e-4 |

Every solve also passes the component heat balance (generated + reaction − G − C − R,
less storage in a transient) to 1e-10 of the summed magnitudes, and Newton is quadratic:
observed orders `log(e_k+1/e_k)/log(e_k/e_k-1)` of 1.99 and 2.00 on the slab and 1.99–2.03 on
the steps of a transient with convection, a fixed edge and a spatially varying emissivity (orders
are taken while the residuals stay above 100 times their rounding floor). The lumped cooling
steps reach the floor in two or three iterations, too few to observe an order. Zero
emissivity reproduces the solves without radiation bit for bit (planar and axisymmetric
steady, transient), and the refusals above are each tested.

[`test_crosscheck_skfem_thermal_radiation.py`](../../reference-comparisons.md) solves the
manufactured case with scikit-fem's P1 forms and its own Newton loop on the same mesh:
temperatures agree to 2.1e-15 and radiated rates to 8.2e-15 (gate 1e-9).
[`test_crosscheck_skfem_thermal_radiation3d.py`](../../reference-comparisons.md) solves a box
with a fixed face, radiation and convection on x1, radiation alone on y1 and a flux on z0 with
scikit-fem's tetrahedral P1 forms and its own Newton loop: temperatures agree to 1.5e-15 and
radiated rates to 5.5e-15 (gate 1e-9). 3D heat balances are at most 1.4e-13 in these cases.
[`test_crosscheck_skfem_thermal_radiation3d_transient.py`](../../reference-comparisons.md) runs the
same box from 700 K over five backward-Euler steps with scikit-fem's mass and its own Newton loop:
temperature histories agree to 6.4e-16 and radiated rates to 2.1e-15 (gate 1e-9).
[`test_crosscheck_skfem_thermal_radiation_ambient_time.py`](../../reference-comparisons.md) repeats a
rectangle and the box with a sine ambient on one radiating edge or face: 1.5e-15 and 3.9e-15 (2D),
6.4e-16 and 2.0e-15 (3D) for the temperature and radiated-rate histories (gate 1e-9).

Natural convection, registered before the results
(`tests/galerkin/test_thermal_natural_convection3d.py`): a 1 cm plate along z with insulated
sides, k = 2 W/(m K), h0 = 5 W/(m² K^(5/4)), n = 1/4; closed forms are roots of the 1D surface
balance (brentq).

| Case | Reference | Measured | Gate |
| --- | --- | --- | --- |
| N1: 350 K on z0, natural convection to 300 K on z1 | root of k (T0 − Ts)/L = h0 (Ts − Ta)^(5/4) | max nodal error 1.1e-15 of T0 − Ta; outward rate 1e-15 relative; Newton 3 iterations, order 2.58 | 1e-10; <= 10 iterations, order >= 1.8 |
| N2: N1 with radiation (emissivity 0.8) on the same face | root with εσ(Ts⁴ − Ta⁴) added | within 1e-10; Newton 4 iterations, order 2.58 | same |
| N3: N1 with a source of 1e6 W/m³ | the parabola with the surface root | L2 error of the rise 6.17e-3, 1.59e-3, 4.02e-4, 1.01e-4 on n × n × n cells, n = 4–32 (uniform refinement: decided after the results, below); orders 1.96, 1.99, 2.00; 3 iterations, orders >= 2.0 | >= 1.8, finest 2e-3 |
| N4: natural convection on both faces (300 K and 320 K), no fixed temperature, the same source | root of the two surface balances | 2.07e-2, 5.46e-3, 1.39e-3, 3.49e-4; orders 1.92, 1.98, 1.99; 6 iterations | >= 1.8, finest 2e-3; <= 20 iterations |
| N5: z0 at Ta + 0.01 K | the N1 root | within 1e-10 of 0.01 K; 5 iterations (order 2.05, recorded only: q is not C² at T = Ta) | 1e-10; <= 20 iterations |

N3 and N4 were registered as "box_mesh n = 4, 8, 16, 32". The test written before the results
read that as 2 × 2 × n cells (refined along z only), and on those the L2 orders were 1.006, 1.002,
1.001 (N3) and 1.011, 1.004, 1.001 (N4). The cause is the in-plane element size, which stays fixed:
the same meshes with the exact heat flux instead of natural convection give 1.005 and 1.002, and
with both faces fixed they are exact. **Reading the registration as uniform refinement
(`box_mesh` n, n, n), as in the table, was decided after the results.** The gates 1.8 and 2e-3
are unchanged.
[`test_crosscheck_skfem_natural_convection3d.py`](../../reference-comparisons.md) solves a box
with a fixed face, natural convection and convection on x1, natural convection on y1 and a flux
on z0 with scikit-fem's P1 forms (facet rule of order 6) and its own Newton loop: temperatures
agree to 9.8e-12 and natural convective rates to 4.2e-10 (gate 1e-9); the two face rules differ
on the non-polynomial integrand.

Natural convection in 2D, registered before the results
(`tests/galerkin/test_thermal_natural_convection.py`): k = 2 W/(m K), h0 = 5 W/(m² K^(5/4)), n = 1/4.
Every convergence case refines both directions by the same ratio (rectangle_mesh n × n, n = 4–32), and
the L2 error is sqrt(∫e²w/∫w) over the rise with w = 1 or 2πr; both were fixed before the results.

| Case | Reference | Measured | Gate |
| --- | --- | --- | --- |
| M1: planar 1 cm plate, 350 K / natural convection to 300 K | root of k (T0 − Ts)/L = h0 (Ts − Ta)^(5/4) | nodes 1.1e-15 of T0 − Ta; rate exact to rounding; 3 iterations, order 2.55 | 1e-10; <= 10, >= 1.8 |
| M2: M1 with radiation (0.8) on the same edge | root with εσ(Ts⁴ − Ta⁴) | nodes 1.1e-15; 4 iterations, order 2.54 | same |
| M3: axisymmetric solid cylinder, 1e6 W/m³, natural convection on the side only | Ts + Q (R² − r²)/(4k) with Q R/2 = h0 (Ts − Ta)^(5/4) | L2 of the rise 2.15e-3 (n = 8), 5.36e-4, 1.34e-4; orders 2.00, 2.00, 2.00; 6 iterations | >= 1.8, finest 2e-3; <= 20 |
| M4: axisymmetric hollow cylinder, 400 K inside, natural convection outside | the logarithmic field with its surface root | 9.45e-4 (n = 8), 2.39e-4, 5.99e-5; orders 1.94, 1.98, 2.00; 3 iterations | >= 1.8, 2e-3; <= 10 |
| M5: planar manufactured field, natural convection and a correcting flux on the right edge | the field | 4.68e-4 (n = 8), 1.21e-4, 3.05e-5; orders 1.81, 1.95, 1.99; 3 iterations | >= 1.8, 2e-3; <= 20 |
| M6: M1 at Ta + 0.01 K | the M1 root | nodes 5.7e-12 of 0.01 K; 5 iterations (order recorded only) | 1e-10; <= 20 |

Heat balances are at most 7.6e-14. [`test_crosscheck_skfem_natural_convection.py`](../../reference-comparisons.md)
solves a square with a fixed edge, natural convection and convection on the right, natural convection on
the top and a flux on the bottom with scikit-fem's P1 forms (facet intorder 7, the same four-point Gauss
rule) and its own Newton loop: temperatures agree to 2.0e-15 and natural convective rates to 4.7e-15
(gate 1e-9).
