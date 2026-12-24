# Steady 3D Joule heating with temperature-dependent conductivity

**English** | [한국어](../../locales/ko/pages/packages/galerkin/steady_joule_heat3d.md)

Import `solve_steady_temperature_joule_heat_3d` from `galerkin.steady_joule_heat3d`. It couples
[steady 3D DC conduction](electric_steady3d.md) and [steady 3D heat](thermal3d.md) on one metre-based
`Mesh3D` when the electrical conductivity depends on the temperature: −∇·(σ(T)∇V) = 0 and
−∇·(k∇T) = J·E.

```python
from galerkin.mesh3d import box_mesh
from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
from galerkin.temperature_joule_heating import ConductivityModel

mesh = box_mesh(0.1, 0.01, 0.01, 20, 2, 2)                              # a bar along x
ends = {int(n): 300.0 for tag in ("x0", "x1") for n in mesh.boundary[tag]}
# S/m, valid in this range of K
sigma = ConductivityModel(lambda T: 1e6 / (1 + 4e-3*(T - 300)), (250.0, 1000.0))
result = solve_steady_temperature_joule_heat_3d(
    mesh, electrical_conductivity=sigma, prescribed_electric_potential={"x0": 0.0, "x1": 0.1},
    thermal_conductivity=20.0, prescribed_temperature=ends, initial_temperature=300.0, temperature_tolerance=1e-6)
```

The arguments:

```text
solve_steady_temperature_joule_heat_3d(
    mesh, *, electrical_conductivity, prescribed_electric_potential, thermal_conductivity,
    prescribed_temperature, initial_temperature, temperature_tolerance, relative_tolerance=1e-10,
    iteration_limit=100, relaxation_factor=0.5, inward_heat_flux=None, convection=None,
    thermal_contact_conductance=None, heat_mesh=None, method="picard")
```

Every quantity is a keyword-only SI value (a `str` raises `TypeError`). `electrical_conductivity` is a
positive constant in S/m, a `galerkin.temperature_joule_heating.ConductivityModel` with its Kelvin
range, or a mapping of region names to either. `prescribed_electric_potential` maps face tags of
`mesh` to volts, as `solve_steady_electric_3d` takes them. The heat inputs are those of
`solve_steady_heat_3d` (`prescribed_temperature` maps nodes to K) and act on `heat_mesh`, which
defaults to `mesh`: a mesh with the same nodes, tetrahedra and regions and its own face tags
(refused with `ValueError` otherwise). `initial_temperature` (K, a scalar or an `(N,)` array) is
required, as in [2D](temperature_joule_heating.md): there is no implicit choice of a thermal branch;
the prescribed temperatures are imposed on it before the first evaluation.

## Iteration

Relaxed Picard iteration. From T_i the solver evaluates σ on each tetrahedron's mean nodal
temperature (every node inside the model's range), solves the electric field, and solves the heat
H(T_i) heated by its elementwise Joule power density. It stops when, at every node,
|H(T_i) − T_i| ≤ `temperature_tolerance` + `relative_tolerance` max(|T_i|, |H(T_i)|), and the largest
|σ(H) − σ(T_i)| / max(σ(H), σ(T_i)) is at most `relative_tolerance`: the stopping test of the
[2D solver](temperature_joule_heating.md#material-and-iteration-contract). Otherwise
T_(i+1) = T_i + `relaxation_factor` (H(T_i) − T_i), with `relaxation_factor` in (0, 1], or H(T_i) itself
where σ(H) equals σ(T_i) in every tetrahedron: the heat would come out the same again. With no
`ConductivityModel` the first iteration is returned (one pass, the same as the two direct solves).
`method="picard"` is the default; `method="newton"` is described [below](#newton-method). There is no
nonlinear residual check (the 2D solver has one); each subsolve keeps its own residual and balance checks.

Relaxation 0.5 halves the defect of a conductivity that hardly changes in each iteration, so a start far
from the answer takes many iterations: a bar heated by 50 K from a 300 K start with
`temperature_tolerance` 1e-9 K takes 29 at 0.5. A model that does not change at all (α = 0) takes 2 at any factor.

## Newton method

`method="newton"` solves the same discrete equations by Newton's method on the potential V and the
temperature T together, with the [2D rule](temperature_joule_heating.md#newton-method). Every state T_i
is evaluated exactly as above (σ(T_i), the electric solve, H(T_i), the history record and the stopping
test), so a Newton result meets the same bounds as a Picard result. The step comes from one sparse
direct solve of the joint residual linearized at (V(T_i), T_i): the electric `K(σ(T)) V` and the heat
`A T − Q(V, T) − b`, with `A` the operator of the heat solve (conduction, convection and thermal contact)
and `Q` the Joule load; at an evaluated state the heat residual is `A (T_i − H(T_i))`. Terminal nodes and
prescribed temperatures are held. Element blocks of the Jacobian come from a complex step, σ extended to
first order by dσ/dT (each node moves the tetrahedron's mean by a quarter). The `ConductivityModel`'s
`derivative` supplies dσ/dT; without it the 2D differences of `evaluate` do, and then only shape the step.

The next state is T_i + α dT for the first α in 1, 1/2, ..., 2⁻³⁰ whose evaluation succeeds and that
either passes the stopping test or has a Euclidean defect ‖H(T) − T‖ at most (1 − 1e-4 α) times that of
T_i. Halving stops once a shorter step no longer changes T. A candidate whose evaluation raises (outside
a model's range, a subsolve's refusal) is shortened. If no α qualifies, `JouleConvergenceError` reports
`Newton step does not reduce the temperature defect` with the last accepted state. `relaxation_factor`
does not apply; `iteration_limit` bounds the accepted states, one history record each. The step solves a
system of twice the nodes (the potential and the temperature): its memory is that of a sparse LU of
that size.

Newton does not change the discretization: its accuracy is that of the Picard result it agrees with,
including the validation results recorded for `joule.steady3d` (the gates that fail there fail for
Newton as well).

## Result and failure

`SteadyTemperatureJouleHeat3DResult` holds `electric` (the `SteadyElectric3DResult` at σ(T_i)), `heat`
(the `SteadyHeat3DResult`, H(T_i)), `evaluation_temperature` (T_i, read-only, K) and `history`, one
`SteadyJouleIteration3D` per iteration: `iteration_count`, `temperature_change` (K),
`relative_electrical_conductivity_change`, `minimum_temperature` and `maximum_temperature` of H(T_i)
(K), `joule_power` and `inward_electric_power` (W).

Any `Exception` during an evaluation (a trial temperature outside a model's range, a subsolve's
refusal) and reaching `iteration_limit` raise `galerkin.temperature_joule_heating.JouleConvergenceError`
with `history` and `last_temperature`, as in 2D: the evaluated state when the failure comes before the
heat solve, H(T_i) after it, and the relaxed next state at the limit. The original exception is the
`__cause__`. The options (`relaxation_factor`, the tolerances, `iteration_limit`,
`initial_temperature`, `heat_mesh`) are checked first and raise `ValueError` or `TypeError`.

## Validation

Behaviour in `tests/galerkin/test_steady_joule_heat3d.py`. Newton, pre-registered after the Picard
results were seen (with
thresholds from the 2D Newton contract), in `tests/galerkin/test_steady_joule_heat3d_newton.py`:
element and assembled Jacobians match central differences of the joint residual to 1e-7 (a bar, two
regions, convection and flux), and the heat operator is the heat solve's (with contact); on the finest
bar (32 x 4 x 4 cells) the defects 0.18, 1.3e-3, 1.3e-7, 2.1e-15 fall at order 1.84 (gate 1.8) in 4
states against Picard's 36; Newton agrees with Picard (both at 1e-9 K and 1e-12) to 3e-12 to 6e-12 K
(gate 1e-7 K, Picard's observed contraction 0.50 to 0.52) with convection and flux, region models,
contact and four terminals, and without a `derivative`; α = 0 equals the constant conductivity to 1e-12
in at most 2 states; the failures keep their evidence. Accuracy through simcase's
[`joule.steady3d`](../simcase/joule_steady3d.md#temperature-dependent-conductivity) against the Kohlrausch
relation and the 2D solver (gates and their results there, failures included).
