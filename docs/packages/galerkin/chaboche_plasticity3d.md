# 3D Chaboche cyclic plasticity

[한국어](../../locales/ko/pages/packages/galerkin/chaboche_plasticity3d.md)

`galerkin.chaboche_plasticity3d.solve_chaboche_plasticity_3d` follows a small-strain metal part through load
cycles. It covers the Bauschinger effect, hysteresis loops that settle, cyclic hardening or softening, and
ratcheting (strain that grows with every cycle). For linear hardening use
[`solve_j2_plasticity_3d`](plasticity3d.md).

```python
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.mesh3d import box_mesh

mesh = box_mesh(1.0, 0.1, 0.1, 10, 2, 2)
clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
result = solve_chaboche_plasticity_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, yield_stress=200e6,
    back_stress_modulus=[80e9, 10e9], back_stress_recovery=[500.0, 50.0],      # C_k (Pa), gamma_k
    isotropic_saturation_stress=60e6, isotropic_saturation_rate=20.0,          # Q (Pa), b
    prescribed_displacement=clamp, traction={"x1": (2.4e8, 0.0, 0.0)},
    load_factors=[0.5, 0.75, 1.0, 0.5, 0.0, -0.5, -0.75, -1.0, -0.5, 0.0])
result.back_stress                   # (T, 2, 3, 3) Pa, one tensor per back stress
```

## Model

With the von Mises norm `J` and the accumulated plastic strain `p`:

    J(s - X) = sigma_y + Q (1 - exp(-b p)),    d eps_p = 3/2 dp (s - X)/J,
    X = sum X_k,    d X_k = 2/3 C_k d eps_p - gamma_k X_k dp

- `back_stress_modulus` (C_k) and `back_stress_recovery` (gamma_k) are sequences with one entry per
  Armstrong–Frederick back stress, each a scalar or a mapping from region names. Back stress k saturates at
  `C_k/gamma_k` in uniaxial stress. A recovery of 0 gives linear (Prager) hardening.
- `isotropic_saturation_stress` (Q) and `isotropic_saturation_rate` (b) change the yield stress with p. A negative Q
  softens. It needs `sigma_y + Q > 0` and `|Q| b < 3G`.
- The update is backward Euler: one scalar equation per point for the increment of p. Its root is unique and
  bracketed. The tangent is consistent and, with recovery, not symmetric.
- Mesh, supports, loads, `load_factors`, `load_cases`, `curved_faces`, Newton iteration, results and
  `PlasticityConvergenceError` are those of [`solve_j2_plasticity_3d`](plasticity3d.md), except that
  `back_stress` keeps the back stresses apart.

## Loads out of phase

`load_cases` gives each load its own factors, for example a steady pull under cyclic shear, or two loads a quarter
period apart:

```python
turn = np.linspace(0, 2 * np.pi, 41)[1:]
result = solve_chaboche_plasticity_3d(
    mesh, ..., prescribed_displacement=clamp,
    load_cases={"pull": {"traction": {"x1": (2.4e8, 0.0, 0.0)}}, "shear": {"traction": {"x1": (0.0, 5e6, 0.0)}}},
    load_factors={"pull": np.sin(turn), "shear": 1 - np.cos(turn)})
```

The rules are in [Loads with their own factors](plasticity3d.md#loads-with-their-own-factors).

## Choosing the load factors

The step error is first order in the plastic strain increment. Measured on one uniform block against closed
forms, with the constants above but Q = 0 (ratcheting: C = 20 GPa, gamma = 100, +300/−200 MPa):

| Load factors | 20 | 40 | 80 | 160 |
|---|---:|---:|---:|---:|
| Monotonic to 1 % strain: stress | 0.48 % | 0.23 % | 0.12 % | 0.058 % |
| Settled ±0.5 % cycle, per half cycle: stress amplitude | 1.1 % | 0.57 % | 0.29 % | 0.14 % |
| Ratcheting, per half cycle: strain gained per cycle | 16 % | 7.5 % | 3.7 % | 1.8 % |

Ratcheting needs far more load factors than a stress amplitude. Halve the steps to check.

## Validation

Criteria were registered before the solver existed. Unless stated, E = 200 GPa, nu = 0.3, sigma_y = 200 MPa,
C = (80, 10) GPa, gamma = (500, 50), Q = 60 MPa, b = 20. Tests: `tests/galerkin/test_chaboche_plasticity3d.py` and
`tests/galerkin/test_crosscheck_skfem_chaboche_plasticity3d.py`.

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| C1 | uniaxial stress, monotonic 1 % and ±0.5 % cycle, P1 and P2, against a separate scalar update | ≤ 1e-10 | ≤ 1.8e-13 | met |
| C2 | nonproportional path, every node prescribed increment by increment, against a general root finder on the tensor equations | ≤ 1e-10 | ≤ 7.6e-15 | met |
| C3 | step convergence to the closed forms, 20 to 160 steps | order 0.9 to 1.15; at 160 ≤ 1e-3, 2e-3, 2.5e-2 | 1.02, 1.00, 1.03; 5.8e-4, 1.4e-3, 1.8e-2 | met |
| C4 | linear kinematic and linear isotropic limits against `solve_j2_plasticity_3d` | ≤ 1e-10; ≤ 1e-5 | 2.4e-15; 1.3e-9 | met |
| C5 | back stresses below saturation, no point outside the yield surface (C2 states) | ≤ 1e-12; ≤ 1e-10 sigma_y | hold; 1.0e-15 sigma_y | met |
| T1 | point tangent against central differences, 30 states | ≤ 1e-6 | 2.7e-10 | met |
| T2 | assembled tangent on a curved sphere, n = 4 | ≤ 1e-6 | 1.2e-10 | met |
| T3 | Newton order estimated from three successive residuals, sphere n = 4 | ≥ 90 % with order ≥ 1.8 | 50 % of 24, smallest 1.64 | **registered, not met** |
| G1 | thick sphere, inner pressure 0 → 300 → −300 → 300 MPa, curved P2, n = 4, 6, 8, against a 1D radial solution at the same load factors: u(a) and u(b) at the three turns | at n = 8 ≤ 2e-2; falling; order ≥ 1 | largest 3.0e-2, 1.1e-2, 5.4e-3; order ≥ 2.4 | met |
| X1 | sphere n = 3 with unloading against stored scikit-fem 12.0.2 values, own point update | ≤ 1e-8 | 5.8e-14 | met |

T3: Newton still converges quadratically. Post hoc, over all 49 residual pairs in the window the next residual is at
most 2.8 times the square of the last one. With a factor near or above 1 the registered estimate reaches 2 only when
the residual is already tiny. The threshold is kept.

The G1 threshold was set from the J2 solver's results, before this model was measured. Its n = 8 row runs only with
`OPENPHYSICS_PLASTIC_MODELS_GATES=1` (about two minutes).

## Limits

- **Parts that nothing holds are refused before the solve.** Every separate part, and every part that meets the rest only
  along a line or at a point, must be held by its supports; the `ValueError` gives the number of free motions. The rule
  is that of the [linear solve](elasticity3d.md).
- Small strain, constant temperature, no rate dependence, damage or strain-range memory.
- The Armstrong–Frederick law tends to overpredict ratcheting. Calibrate it on ratcheting tests, not only on
  hysteresis loops.
- Ratcheting results are sensitive to the load step (table above).
- Linear tetrahedra lock when plastic flow dominates; prefer ten-node tetrahedra.
- [`mechanics.plasticity3d`](../simcase/mechanics_plasticity3d.md#other-models-model) documents take this model; Studio does not.
  No calibration of the constants from test curves. JAX and PyTorch values are
  refused.
- Verified on Linux.

[Runnable ratcheting example](../../../examples/galerkin/ratcheting_bar_3d.py)
