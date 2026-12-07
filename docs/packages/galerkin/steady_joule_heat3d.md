# Steady 3D Joule heating with temperature-dependent conductivity

**English** | [한국어](../../locales/ko/pages/packages/galerkin/steady_joule_heat3d.md)

Import `solve_steady_temperature_joule_heat_3d` from `galerkin.steady_joule_heat3d`. It couples
[steady 3D DC conduction](electric_steady3d.md) and [steady 3D heat](thermal3d.md) on one metre-based
`Mesh3D` when the electrical conductivity depends on the temperature: −∇·(σ(T)∇V) = 0 and
−∇·(k∇T) = J·E.

```python
solve_steady_temperature_joule_heat_3d(
    mesh, *, electrical_conductivity, prescribed_electric_potential, thermal_conductivity,
    prescribed_temperature, initial_temperature, temperature_tolerance, relative_tolerance=1e-10,
    iteration_limit=100, relaxation_factor=0.5, inward_heat_flux=None, convection=None,
    thermal_contact_conductance=None, heat_mesh=None)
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
T_(i+1) = T_i + `relaxation_factor` (H(T_i) − T_i), with `relaxation_factor` in (0, 1]. With no
`ConductivityModel` the first iteration is returned (one pass, the same as the two direct solves).
There is no Newton method and no nonlinear residual check (the 2D solver has both); each subsolve
keeps its own residual and balance checks.

Relaxation 0.5 halves the defect of a conductivity that hardly changes in each iteration, so a start far
from the answer takes many iterations: a bar heated by 50 K from a 300 K start with
`temperature_tolerance` 1e-9 K takes 29 to 32 iterations at 0.5 and 2 at 1 (α = 0).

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

Behaviour in `tests/galerkin/test_steady_joule_heat3d.py`; accuracy through simcase's
[`joule.steady3d`](../simcase/joule_steady3d.md#temperature-dependent-conductivity) against the Kohlrausch
relation and the 2D solver (gates and their results there, failures included).
