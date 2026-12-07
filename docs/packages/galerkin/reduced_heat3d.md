# Reduced basis for 3D steady heat

[한국어](../../locales/ko/pages/packages/galerkin/reduced_heat3d.md)

`galerkin.reduced_heat3d` builds a reduced model of the steady 3D heat solve of
[`solve_steady_heat_3d`](thermal3d.md) once (offline), then solves it for many parameter values at a
cost that does not depend on the mesh (online). The parameters are the conductivity of each region and
the heat transfer coefficient of chosen convection faces. Each online solution carries a guaranteed
upper bound of its error.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.reduced_heat3d import build_reduced_steady_heat_3d

box = box_mesh(1.0, 1.0, 0.25, 16, 16, 4)
centroid = box.nodes[box.tets].mean(axis=1)
mesh = Mesh3D(box.nodes, box.tets, regions=(centroid[:, 0] > 0.5).astype(int),
              region_names=["left", "right"], tagged_faces=box.tagged_faces)
model = build_reduced_steady_heat_3d(
    mesh,
    parameter_range={"thermal_conductivity": {"left": (0.5, 2.0), "right": (0.5, 2.0)},
                     "heat_transfer_coefficient": {"z1": (5.0, 50.0)}},
    prescribed_temperature={int(i): 300.0 for i in mesh.boundary["z0"]},
    heat_source_density={"left": 1e5, "right": 0.0}, ambient_temperature={"z1": 290.0})
result = model.solve(thermal_conductivity={"left": 1.2, "right": 0.7},
                     heat_transfer_coefficient={"z1": 20.0})
result.temperature, result.relative_error_bound, result.reduced_basis_size
```

## Formulation

The P1 system is affine in the parameters mu = (k_1 .. k_R, h_1 .. h_F):

    a(u, v; mu) = sum_q theta_q(mu) a_q(u, v),   theta = (k_1 .. k_R, h_1 .. h_F).

Each a_q is the stiffness of one region at unit conductivity, or the face mass of one convection tag at
unit coefficient; all are symmetric positive semidefinite. The heat source, inward flux, prescribed
temperatures and ambient temperatures are fixed.

- **Lift.** Temperatures are measured from T_ref, the first prescribed value. The lift is
  T_ref plus the zero extension of the other prescribed differences (T_ref everywhere when the
  prescribed temperature is uniform). Constants lie in the kernel of every a_q, so the shift is exact.
- **Norms.** ||v||_mu² = a(v, v; mu), and ||v||_X² = a(v, v; mu_bar) with mu_bar the geometric mean of
  each range.
- **Bound.** alpha_LB(mu) = min_q theta_q(mu)/theta_q(mu_bar), gamma_UB(mu) the max, and
  `Delta_en(mu) = ||r(mu)||_X' / sqrt(alpha_LB(mu))`. Because every a_q is semidefinite,

      ||T_h - T_N||_mu <= Delta_en(mu) <= sqrt(gamma_UB/alpha_LB) ||T_h - T_N||_mu.

  `relative_error_bound` is `Delta_en / ||T_N - lift||_mu`.
- **Residual norm.** The dual norm comes from Riesz representatives orthonormalised in X (Gram–Schmidt
  twice), not from the squared affine expansion, which cancels to about the square root of the machine
  precision.
- **Offline.** A weak greedy over `training_size` log-uniform parameters (`seed`) adds the full-order
  solution where the relative bound is largest, starting at mu_bar. It stops when the largest relative
  bound on the training set is ≤ `relative_tolerance`. It refuses when `max_basis` comes first, naming
  the bound reached.
- **Online.** `model.solve(...)` costs O(N³ + P²) for N basis functions and P residual terms;
  `reconstruct=False` skips the nodal temperature, the only O(nodes × N) step.

Refusals:
- parameters outside the trained range, missing or unknown names, and text for a quantity (TypeError);
- a range with a lower bound ≤ 0 (no positive coercivity bound), or without every region;
- `max_basis` reached before `relative_tolerance`;
- a component of the mesh with neither a prescribed node nor a convection face;
- a mesh that is not a P1 `Mesh3D`, or one without region names.

Every internal heat function the module uses sits in one adapter, `galerkin/_reduced_heat_adapter3d.py`.

## Limits

- Linear steady conduction with affine parameters only. Radiation, temperature-dependent
  conductivity, contact, motion, transients, P2, geometric parameters and non-affine coefficients are
  out of scope.
- **High-contrast, many-region problems need large bases.** On R2 below (four regions, conductivity
  ratio up to 100 per region, five parameters), 1e-6 takes 248 basis functions, beyond the default
  `max_basis` of 60. An X-weighted POD of the same 512 training snapshots (a best-case linear space)
  leaves this fraction of the energy:

  | N | 10 | 20 | 40 | 60 | 80 | 120 |
  |---|---|---|---|---|---|---|
  | Remaining energy | 9.8e-3 | 2.4e-3 | 3.6e-4 | 8.8e-5 | 2.8e-5 | 4.0e-6 |

  Raise `max_basis` for such problems; the default was registered before these results and is kept.

## Validation

The cases and gates were registered before any result. R3 was registered after the R2 results and
before any R3 snapshot. Training: 512 log-uniform parameters (seed 0). Test set: 64 log-uniform
parameters (seed 1), checked disjoint. The full-order reference is the public `solve_steady_heat_3d` on
the same mesh.

- **R1 (slab):** `box_mesh(1, 0.1, 0.1, 40, 2, 2)`, regions a (x < 1/2) and b. T = 300 K on x0,
  convection to 400 K on x1, k_a, k_b in [1, 100], h in [1, 1000]. The closed form is the series
  resistance q = 100/(1/(2 k_a) + 1/(2 k_b) + 1/h), linear in each layer, so P1 is exact at the nodes.
- **R2 (checkerboard):** `box_mesh(1, 1, 0.25, 16, 16, 4)` with four regions in a 2 × 2 pattern,
  k_i in [0.1, 10], h in [1, 100] on z1 (ambient 290 K), T = 300 K on z0, 1e6 W/m³ in r1.
- **R3 (halves):** the same mesh with regions left (x < 1/2) and right, k in [0.5, 2], h in [5, 50],
  1e5 W/m³ in left. R3f is the same case on `box_mesh(1, 1, 0.25, 32, 32, 8)`.

| Case | N (prediction; gate) | Relative energy error (gate 1e-6) | Nodal error (gate 1e-5) | Effectivity (gate) |
|---|---|---|---|---|
| R1 | 2 (2; ≤ 4) | nodal difference from the closed form ≤ 9.0e-14 × 100 K (gate 1e-10) | — | all 64 below 1e-12, excluded |
| R2 | refused at 60 (≤ 40; ≤ 60): **not met** | after the results, N = 248: max 1.07e-6, **1 of 64 above** | after the results: max 1.5e-6 | after the results: 1.37 to 6.33 (≤ 10) |
| R3 | 32 (≤ 20, **wrong**; ≤ 60) | max 5.1e-7 | max 1.08e-6 | 1.03 to 1.63 (≤ sqrt(10)) |

- **R2.** The registered clause N ≤ 60 is asserted as written in a separate commit that is not part of
  the batch. The prediction (exponential decay, N ≤ 40) was wrong; the POD table above is a diagnosis
  made after the results. After the results, a build with `max_basis` 300 (chosen after an
  exploratory build needed N = 248) was evaluated as research outside the tests (about 12 minutes).
  Accuracy is not met at 1 of the 64 test parameters (relative energy error 1.07e-6 > 1e-6; nodal
  error ≤ 1.5e-6). The effectivity passes (1.37 to 6.33, ≤ 10). The registered clause N ≤ 60 stays
  not met.
- **R3, also reported.** Largest relative bound 7.1e-7 (median 2.0e-7). With the zero-extension lift of
  the registration's first wording, the largest relative error is 3.4e-7.
- **Properties.** The basis is X-orthonormal to 1e-12, each chosen parameter is reproduced to 1e-10,
  and two builds with the same seed in one process are bit identical (R1 and R3).
- **Speed (R3, reported only).** x86_64 Linux, Python 3.12.3, medians over 16 test parameters:

  | Case | Nodes | N | Offline | Online | Full solve | Full / online |
  |---|---|---|---|---|---|---|
  | R3 | 1445 | 32 | 1.5 s | 0.36 ms | 26.9 ms | 74 |
  | R3f | 9801 | 28 | 7.6 s | 0.54 ms | 331 ms | 618 |

  The online time grows by a factor of 1.47 from R3 to R3f (prediction ≤ 2).
- **Independent comparison (pyMOR, stored).** pyMOR 2026.1.1 evaluated the same bound from the handed
  operators, reference parameter, test parameters and basis, without the engine's values
  (`tests/galerkin/reference_values/pymor/reduced_heat3d_bounds.json`).
  `tests/galerkin/test_crosscheck_pymor_reduced_heat3d.py` rebuilds the basis and test parameters with
  product code, checks their SHA-256 against the record, and compares at R1 N = 1, 2, R2 N = 1 to 16
  and R3 N = 1 to 32. The thresholds per level, `max(1e-8, 10 ×` the engine's rounding floor`)`, were
  fixed before the values; R1 at N = 2 is rounding only and is checked absolutely (both ≤ 1e-10).
  Largest differences: 4.5e-13 (R1), 3.8e-14 (R2), 4.3e-12 (R3, N ≤ 16) and 9.0e-10 (R3, N = 32,
  threshold 1.3e-8).
- **Test runtime.** R1, R3, the properties and the refusals take about 6 s; the speed report is in the
  slow job (about 15 s).
