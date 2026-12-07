# Surface radiation in 2D heat conduction

[한국어](../../locales/ko/pages/packages/galerkin/thermal_radiation.md)

`galerkin.thermal.solve_steady_heat` and `galerkin.transient_heat.solve_transient_heat`
take `radiation=`: exterior edges that lose heat to their surroundings by grey-body
radiation, alone or together with [flux and convection](thermal_flux_robin.md) on the same
edges. The 2D planar and axisymmetric solves take it; the 3D solvers do not yet.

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
