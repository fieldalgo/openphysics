# Surface radiation in heat conduction

[한국어](../../locales/ko/pages/packages/galerkin/thermal_radiation.md)

`galerkin.thermal.solve_steady_heat` and `galerkin.transient_heat.solve_transient_heat`
take `radiation=`: exterior edges that lose heat to their surroundings by grey-body
radiation, alone or together with [flux and convection](thermal_flux_robin.md) on the same
edges. The 2D planar and axisymmetric solves take it, steady and transient, and so does
the steady and transient 3D solves `galerkin.thermal3d.solve_steady_heat_3d` and
`galerkin.transient_heat3d.solve_transient_heat_3d` on tagged faces ([steady 3D](#steady-3d),
[transient 3D](#transient-3d)). Steady planar edges may also exchange radiation with each other
([radiation between surfaces](#radiation-between-surfaces)).

## API and units

```python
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
directional emissivity. Transient radiation data are time-independent.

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

## Radiation between surfaces

`solve_steady_heat(..., enclosure_radiation={"surfaces": {tag: emissivity}, "ambient_temperature": T})`
lets the named boundary edges exchange radiation with each other as a grey diffuse enclosure
(steady, planar). Every edge is one patch i of length L_i; its emissive power uses the mean of
T^4 over the edge (four-point Gauss, exact for P1). View factors come from Hottel's
crossed-strings rule, `L_i F_ij = (crossed strings - uncrossed strings) / 2`, exact for patches
that see each other completely. The radiosities solve
`[I - diag(1 - eps) F] J = diag(eps) sigma <T^4> + diag(1 - eps) F_amb sigma T_amb^4`, and the net
outward flux `q_i = J_i - (F J)_i - F_amb,i sigma T_amb^4` enters as the load `q_i L_i / 2` on each
of the patch's two nodes; its tangent is exact. The term joins `outward_radiative_heat_rate_per_depth`
and the shared Newton solve; the result adds `radiosity` (W/m^2 per patch), `view_factor` (N x N)
and `enclosure_edges` (the patches' node pairs, oriented with the cavity on their left).

- `ambient_temperature=None`: a closed cavity. One loop is the wall, a convex polygon facing into
  the cavity; at most one more loop, a convex polygon lying strictly inside it and facing out, is an
  obstacle (for example a heated cylinder inside a ring). Every row of F must sum to 1 within 1e-10.
- `ambient_temperature=T` (> 0 K): an open arrangement whose remaining view `F_amb = 1 - sum_j F_ij`
  sees black surroundings at T. Either every pair sees each other completely (each in front of the
  other's line, no string crossing another patch), or the edges are the outlines of exactly two
  separate convex bodies facing outward.
- Edges held at prescribed temperatures still emit. A component held only by the enclosure is
  solved when another component (or the ambient) fixes the level. Every emissivity 0 gives the
  solve without the enclosure bit for bit.
- Refused by name: two or more obstacles in a closed cavity, an obstacle that is not strictly inside
  the wall, three or more bodies or bodies mixed with other patches in an open arrangement, two
  bodies that touch or overlap, a non-convex wall, obstacle or body, a pair that sees another only
  partly or is obstructed (open, without bodies), an edge also in `radiation`, emissivity outside
  [0, 1], ambient <= 0 K, unknown or duplicate edges, axisymmetric coordinates, `motion`, JAX or
  PyTorch values, more than 2000 patches (dense matrices: F, the radiosity matrix and its LU and the
  dense tangent block take about 32 MB each, about 130 MB in all, and the one LU about 2.7e9 flop).
  An obstacle crossing or touching the wall overlaps the wall's triangles or puts a node inside a
  wall edge, and the mesh checks refuse it first.

### View factors past an obstacle

Every patch is one-sided. For a pair (i, j) only the part of j in front of i's line and the part of
i in front of j's line exchange radiation; two patches of the same convex body never see each other.
When the obstacle stays clear of the convex hull of the two clipped parts, crossed strings on those
parts are exact. Otherwise (two wall patches the obstacle may shadow), the exact visible part of j is
integrated over i: at a point x of i the obstacle's two tangent rays cut a shadow out of j, and the
point-to-segment view factor `(|sin b - sin a|)/2` is summed over the visible parts. Over i the
integrand is analytic between breakpoints (where the line of an obstacle side crosses i, so the
tangent vertex changes; where a tangent through an end of j crosses i), and each piece takes a
16-point Gauss–Legendre rule. Where an obstacle corner comes close to i's line (distance h), the
shadow turns through nearly half a turn while x passes the corner's foot; breakpoints graded as
`foot ± h 2^k` keep the rule's rate however small h is. The 16-point and 32-point rules agree within
1e-13. Two attempts with taut strings around the obstacle broke the closure (shortest-path strings:
a row-sum error of 0.5; strings fixed to one winding class: 15.6) and are not used.

### Limits

Non-convex walls, obstacles or bodies, more than one obstacle, open arrangements of three or more
bodies or bodies with other patches, axisymmetric and 3D enclosures are not supported. The
visible-interval integral is dense: a 256-sided wall around a 256-sided obstacle (512 patches) takes
about 7 s to set up.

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
| Enclosure E1: regular 8-, 32-, 128-gon cavity; facing and perpendicular plates | closure, reciprocity; the closed forms sqrt(1+(h/w)^2) - h/w and (1 + h/w - sqrt(1+(h/w)^2))/2 | row sums and reciprocity <= 1e-12; plates <= 1e-13 | 1e-12, 1e-13 |
| Enclosure E2: every pair without a shared end point (24-gon cavity; two facing blocks) | the point-to-segment view factor (sin b - sin a)/2 integrated over the patch by adaptive quadrature | <= 1e-10 | 1e-10 |
| Enclosure E3a: black isothermal plates open to 300 K, w/g = 2, 4, 8, 16, 8–64 patches per plate | the three-node network with the exact F12 (exact for black plates) | <= 1.6e-16 | 1e-12 |
| Enclosure E3b: grey plates (emissivity 0.6, 0.8), same arrangement | plate 1's net heat from a 256-point Gauss–Legendre Nystrom solution of the radiosity integral equation (128 against 256 points within 1.2e-14; the kernel g^2/(2 r^3) is smooth to the plate ends because g > 0, so piecewise-constant radiosity should converge at second order) | w/g = 2: 6.6e-5 → 1.0e-6 (orders 1.99, 2.00, 2.00, Richardson 4.2e-10); 4: 2.3e-4 → 3.6e-6 (1.99, 2.00, 2.00; 2.4e-9); 8: 5.0e-4 → 8.4e-6 (1.92, 1.99, 2.00; 1.7e-8); **16: 7.5e-4 → 1.7e-5, orders 1.52, 1.93, 1.99 — the order gate is missed** (finest error and Richardson 1.4e-7 pass). After the result (report only, the verdict stands): 16–128 patches at w/g = 16 give orders 1.93, 2.00, 2.00 (Richardson 8.6e-9). Reported only: plate 1's net heat per width over the infinite-plate value is 1.109, 1.068, 1.037, 1.020 | 2e-3, >= 1.8, 2e-4 |
| Enclosure E4 (registered: grey near-isothermal finite-k blocks against the three-node network to 1e-10) | — | cannot hold as registered (grey radiosity is not uniform along a plate and finite-k faces are not isothermal); E3a takes its place for discrete exactness (a correction after the results) | — |
| Enclosure E5: closed 32-gon cavity in an annulus, outer edge 300 K, uneven source | conservation and balance | net exchange sum <= 1e-12 of its magnitude; heat balance <= 1e-10; Newton orders >= 1.8; emissivity 0 bit for bit | 1e-12, 1e-10, >= 1.8 |
| Obstacle O1: regular N-gon wall (r 0.05 m) around a regular N-gon obstacle (r 0.03 m), N = 16, 64, 256, concentric and moved by 0.3 of the gap | closure, reciprocity; the obstacle's sides do not see each other; concentric F21 = P1/P2 | row sums <= 1.5e-13; reciprocity <= 5.5e-17 of the longest patch; obstacle-to-obstacle F exactly 0; F21 within 3.1e-15 | 1e-12, 1e-12, 0, 1e-12 |
| Obstacle O3: every wall pair of a 28-gon cavity that an eccentric 6-gon obstacle shadows or partly blocks (276 pairs, 122 fully shadowed) | the direct double integral of cos_i cos_j / (2 r) with a visibility indicator (segment clipping), its transitions on j bisected to 1e-15, the outer kinks by a 513-point scan and bisection, adaptive quadrature; its own convergence (epsabs 1e-12 against 1e-14) 1.0e-13 | <= 2.4e-12 | 1e-9 (reference 1e-11) |
| Obstacle O4: heated cylinder (r1 0.03 m, k 5 W/(m K), 2e5 W/m^3) radiating across a gap (emissivity 0.6, 0.8) to an annulus 0.05–0.08 m (k 2 W/(m K)) held at 300 K outside; 16–128 sides | `T(r2) = T_out + Q pi r1^2 ln(r3/r2)/(2 pi k2)`, `Q pi r1^2 = 2 pi r1 sigma (T1^4 - T2^4)/(1/eps1 + (r1/r2)(1/eps2 - 1))`, centre `T1 + Q r1^2/(4 k1)` | errors of the rise (centre, r1, r2) and of the gap heat: 7.2e-3, 9.4e-3, 3.2e-3, 2.6e-2 → 6.8e-5, 1.5e-4, 5.1e-5, 4.0e-4; last orders 2.28, 2.00, 2.00, 2.00; Richardson <= 1.9e-5 | 2e-3, >= 1.8, 2e-4 |
| Obstacle O5: the O4 case (32 sides), concentric and eccentric | conservation, balance, Newton | net exchange sum <= 1.0e-15 of the generated heat; the disk radiates what it generates to 5.7e-14; Newton order 1.94; emissivity 0 bit for bit | 1e-12, 1e-10, >= 1.8 |
| Obstacle method: 16 against 32 Gauss points (O1 at N = 64), and an obstacle corner 1e-3 to 1e-12 from a flat wall side (added after the results) | the 32-point rule; closure | <= 5.6e-17; near the wall row sums <= 3.3e-16 and 16 against 32 points <= 4.4e-16 | 1e-13; 1e-12 |
| Two open convex bodies (12-gons, r 0.01 m, 0.03 m apart) | the direct double integral (no obstacle) | <= 6.2e-16; reciprocity 2.1e-17 | 1e-9, 1e-12 |
| Obstacle O2: circles as inscribed N-gons (N = 16–128), the method's patch factors grouped into the reference's surfaces (judged with `refsol.view_factors_2d` at commit a1932ca; until that module lands, the test skips by importorskip) | Howell's closed forms (`refsol.view_factors_2d`): concentric cylinders; a cylinder and an arc of the concentric circle, arc angle pi/4, pi/2, pi, 3 pi/2 (`concentric_arc`); a cylinder off the centre (offset 0.015 m) to four quarter arcs and a half arc (`eccentric_cylinder_arc`); two parallel cylinders in the open (`parallel_cylinders`); a cylinder between two opposed strips, five surfaces (`strips_with_cylinder_enclosure`) | concentric: <= 1.3e-15 at every N (the polygons' perimeter ratio is r1/r2); arcs: finest 9.8e-5, 9.0e-5, 5.1e-5, 9.0e-5, orders 2.00, 2.00, 1.99, 2.00, Richardson <= 6.6e-7; eccentric: 4.8e-8, 2.02, 8.4e-10; parallel cylinders: 1.6e-5, 2.00, 5.1e-8; strips: 3.3e-5, 2.01, 1.0e-6 | 1e-12; 2e-3, >= 1.8, 2e-4 |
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
[`test_crosscheck_skfem_thermal_enclosure_radiation.py`](../../reference-comparisons.md) solves two
blocks exchanging radiation across an open gap with scikit-fem's conduction and view factors from
adaptive quadrature (its own radiosity system and Newton loop): nodal temperatures agree to 1.3e-15
(gate 1e-8, fixed before the result).
[`test_crosscheck_skfem_thermal_enclosure_obstacle.py`](../../reference-comparisons.md) solves the
heated cylinder inside the annulus (16 sides) with scikit-fem's conduction and view factors from the
direct double integral of O3 (adjacent wall patches, whose kernel is not smooth at the shared corner,
take the triangle closed form once the obstacle is shown clear of the triangle), with its own
radiosity system and Newton loop: nodal temperatures agree to 3.5e-15 (gate 1e-8, fixed before the
result). **That value compares with the reference as corrected after its first runs** (the
corrections are to the reference, not to galerkin). The reference as first written gave no value,
and then a wrong one:

1. As registered: stopped after 16 minutes without a result. Rays leaving a patch on the obstacle
   only graze it, and round-off made the visibility indicator flicker, so the bisections multiplied.
   Correction: such rays skip the obstacle test (a convex body cannot block its own sides).
2. With that: stopped after 10 minutes. Adjacent wall patches took 50 to 110 s each, because the
   kernel is not smooth at their shared corner and adaptive quadrature to 1e-14 crawls there.
   Correction: the triangle closed form (L_i + L_j - L_3)/(2 L_i) for those pairs, once the obstacle
   is shown clear of the triangle.
3. With that: an error in the reference's own triangle check (np.cross of 2-vectors), no value.
   Correction: a 2D cross product.
4. With that: 1.5e-2 (max relative nodal difference). The obstacle's corners were taken in the
   storage order of its edges, which does not follow the loop, so the polygon was wrong and wall
   pairs across the obstacle were seen as unblocked (for example F = 0.098 where galerkin and the
   geometry give 0). Correction: the corners sorted by angle about their centroid.
5. With that: 3.5e-15.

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
