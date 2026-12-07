# Reduced basis for transient 3D heat

[한국어](../../locales/ko/pages/packages/galerkin/reduced_transient_heat3d.md)

`galerkin.reduced_transient_heat3d` builds a reduced model of the backward Euler heat solve of
[`solve_transient_heat_3d`](transient_heat3d.md) once (offline, POD-greedy), then computes whole
temperature histories for many parameter values at a cost that does not depend on the mesh (online). The
parameters are the region conductivities and the convection coefficients, as in the
[steady reduced basis](reduced_heat3d.md). Each online history carries a guaranteed bound of its
space-time error.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.reduced_transient_heat3d import build_reduced_transient_heat_3d

box = box_mesh(1.0, 1.0, 0.25, 16, 16, 4)
centroid = box.nodes[box.tets].mean(axis=1)
mesh = Mesh3D(box.nodes, box.tets, regions=(centroid[:, 0] > 0.5).astype(int),
              region_names=["left", "right"], tagged_faces=box.tagged_faces)
model = build_reduced_transient_heat_3d(
    mesh,
    parameter_range={"thermal_conductivity": {"left": (0.5, 2.0), "right": (0.5, 2.0)},
                     "heat_transfer_coefficient": {"z1": (5.0, 50.0)}},
    volumetric_heat_capacity=2e6, time=np.linspace(0.0, 1.25e5, 51), initial_temperature=300.0,
    prescribed_temperature={int(i): 300.0 for i in mesh.boundary["z0"]},
    heat_source_density={"left": 1e5, "right": 0.0}, ambient_temperature={"z1": 290.0})
result = model.solve(thermal_conductivity={"left": 1.2, "right": 0.7},
                     heat_transfer_coefficient={"z1": 20.0})
result.temperature[-1], result.relative_error_bound
```

## Formulation

The time scheme is the engine's: backward Euler on a uniform grid with the consistent P1 capacity
matrix M, `(M + dt A(mu)) T^k = M T^(k-1) + dt f(mu)`, with A(mu) and f(mu) affine in the conductivities
and coefficients. Capacity, source, flux, prescribed and ambient temperatures, the initial temperature
and the grid are fixed. Temperatures are measured from the first prescribed value, with the lift of the
steady module.

- **Bound.** With the residual of the reduced history
  `r^k(v) = f(v) - m((w_N^k - w_N^(k-1))/dt, v) - a(w_N^k, v; mu)`, testing the error equation with the
  error and summing over the steps gives

      |||e|||^2 = ||e^K||_M^2 + sum_k dt ||e^k||_mu^2 <= Delta^2 = ||e^0||_M^2 + sum_k dt ||r^k||_X'^2 / alpha_LB(mu).

  The assumptions are a positive definite M, semidefinite affine pieces with positive coefficients,
  and data and parameters constant in time. Unlike the steady bound, the residual accumulates over the
  steps, so the effectivity has no proven ceiling. `relative_error_bound` is `Delta / |||w_N|||`; the
  dual norms use the Riesz representatives orthonormalised in X of the steady module.
- **Offline (POD-greedy).** Each iteration computes the full history at the training parameter with the
  largest relative bound, projects it on the current basis, and adds the leading X-weighted POD mode of
  the projection error. It stops when the largest relative bound on the training set is ≤
  `relative_tolerance` (default 1e-5). It refuses when `max_basis` (default 80) comes first, or when a new
  mode lies in the span.
- **Online.** `model.solve(...)` steps the N × N reduced system and evaluates the bound;
  `reconstruct=False` skips the nodal history, the only step whose cost grows with the mesh.

Refusals, beyond those of the steady module: a time grid that is not uniform or not increasing, a
non-finite initial temperature, and a capacity ≤ 0. The capacity matrix is assembled in one adapter,
`galerkin/_reduced_transient_heat_adapter3d.py`.

## Limits

- Backward Euler on a uniform grid only, with data and parameters constant in time. Time-dependent
  sources or boundaries, capacity as a parameter, radiation, contact, motion and P2 are out of scope.
- The training-set stop does not bound the error at other parameters. On the test sets below, one T2
  parameter has a relative bound of 1.006e-5, just above the tolerance.

## Validation

The cases, gates and predictions were registered before any code or result. Training: 256 log-uniform
parameters (seed 0). Test set: 64 log-uniform parameters (seed 1), checked disjoint. The reference is the
public `solve_transient_heat_3d` on the same grid.

- **T1 (slab):** `box_mesh(1, 0.1, 0.1, 40, 2, 2)`, regions a (x < 1/2) and b, rho c = 1e6 J/(m³ K).
  T = 300 K on x0, convection to 400 K on x1, initial 300 K, k in [1, 10], h in [10, 100]. 40 steps of
  50 s.
- **T2 (halves):** `box_mesh(1, 1, 0.25, 16, 16, 4)`, regions left and right, rho c = 2e6 J/(m³ K).
  T = 300 K on z0, convection to 290 K on z1, 1e5 W/m³ in left, initial 300 K, k in [0.5, 2],
  h in [5, 50]. 50 steps of 2500 s. T2f is T2 on `box_mesh(1, 1, 0.25, 32, 32, 8)`.

| Gate | T1 | T2 |
|---|---|---|
| N ≤ 80 (prediction) | 30 (≤ 15, wrong) | 66 (≤ 40, wrong) |
| Relative space-time error ≤ 1e-4 | max 3.2e-6 | max 6.6e-6 |
| Final-time nodal error ≤ 1e-3 | max 4.3e-6 | max 1.4e-5 |
| Effectivity ≥ 1, max ≤ 100 (empirical) | 1.11 to 2.84 | 1.15 to 1.97 |
| Test bounds above 1e-5 (reported) | 0 | 1 |

- **Engine consistency.** The adapter's full history equals `solve_transient_heat_3d` to ≤ 1e-10 (gated
  at the reference and four test parameters; 8.1e-15 measured on T2).
- **Properties.** The basis is X-orthonormal to 1e-12; same-seed builds in one process are bit identical.
- **Speed (reported only).** x86_64 Linux, Python 3.12.3, medians over 16 test parameters:

  | Case | Nodes | N | Offline | Online | Full solve | Full / online |
  |---|---|---|---|---|---|---|
  | T2 | 1445 | 66 | 17.2 s | 1.6 ms | 39 ms | 25 |
  | T2f | 9801 | 65 | 41.2 s | 1.9 ms | 521 ms | 270 |

- **Test runtime.** The default tests take about 55 s; the speed report is in the slow job (about 70 s).
