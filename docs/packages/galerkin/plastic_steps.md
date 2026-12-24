# Too few load factors on a plastic path

**English** | [한국어](../../locales/ko/pages/packages/galerkin/plastic_steps.md)

The backward Euler update of plastic flow is exact when the flow keeps one direction and hardens linearly. Otherwise it has a
first-order error in the step: a bar with [Chaboche hardening](chaboche_plasticity3d.md) loaded in one go, or any plastic body whose
load turns, comes out wrong with few load factors, and nothing in the result says so. `galerkin.plastic_steps` estimates the error at
the last load factor from the result itself, for [`solve_j2_plasticity_3d`](plasticity3d.md),
[`solve_chaboche_plasticity_3d`](chaboche_plasticity3d.md) and [`solve_drucker_prager_3d`](drucker_prager3d.md), on linear and
ten-node tetrahedra. It changes no result, and the solvers do not call it.

```python
import numpy as np
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.plastic_steps import estimate_load_step_error

mesh = box_mesh(0.04, 0.01, 0.01, 4, 1, 1)                   # a bar on rollers, pulled to 380 MPa in 5 steps
held = {(int(n), c): 0.0 for c, tag in enumerate(("x0", "y0", "z0")) for n in np.unique(mesh.tagged_faces[tag])}
steel = {"youngs_modulus": 200e9, "poisson_ratio": 0.3, "yield_stress": 250e6,
         "back_stress_modulus": [60e9, 5e9], "back_stress_recovery": [400.0, 50.0]}
result = solve_chaboche_plasticity_3d(mesh, prescribed_displacement=held, load_factors=[0.2, 0.4, 0.6, 0.8, 1.0],
                                      traction={"x1": np.array([380e6, 0.0, 0.0])}, **steel)
found = estimate_load_step_error(mesh, displacement=result.displacement_history, prescribed_displacement=held, **steel)
found.displacement                                           # about 0.28; 16 times as many steps change it by 0.19
```

`displacement` is the largest change of the displacements over the largest displacement of the path, `reaction` the norm of the
change of the reactions over their largest norm. Give the materials, `prescribed_displacement`, `load_cases` and `curved_faces` given
to the solver.

## Method

The material update runs once more along the displacement history, with every step in two halves. The stress at the end then differs
from the solver's by half the first-order error. Twice the difference of the internal forces, balanced by one linear solve with the
last tangent, gives the change of the displacements and the reactions.

## Validation

Criteria registered on 2026-12-24 before the comparison; the true value comes from the same solve with every step in 16. 60 random
beams, pads, bars and blocks, 20 for each model, 1 to 8 load factors, a quarter of the small meshes with ten-node tetrahedra.

| Criterion | Measured |
|---|---|
| A steel bar pulled to 380 MPa (above) and a cube pulled, then sheared: a warning wherever the true error is 10 % or more | 6 of 6 |
| Random cases, true error 10 % or more: a warning in ≥ 95 % | 2 of 2, too few to judge by |
| Random cases, true error 2.5 % or less: a warning in ≤ 5 % | 0 of 52 |
| Median time ≤ 40 % of the solve | 26 % |

Because the random cases held only two large errors, 60 more were drawn afterwards with larger loads that turn, or with nonlinear
hardening, in 1 to 3 steps each: 6 of 6 with 10 % or more got a warning, 0 of 27 with 2.5 % or less. Where the true error was 10 % or
more, the estimate was 0.86 to 1.5 times it.

| Case | Load factors | True | Estimate |
|---|---|---|---|
| Bar above | 1 / 5 / 10 / 20 | 0.27 / 0.19 / 0.11 / 0.06 | 0.44 / 0.28 / 0.14 / 0.07 |
| Cube pulled, then sheared, J2 | 2 / 4 / 10 | 0.16 / 0.09 / 0.04 | 0.12 / 0.07 / 0.03 |
| The same, Chaboche | 2 / 4 / 10 | 0.10 / 0.06 / 0.03 | 0.08 / 0.05 / 0.02 |
| The same, Drucker–Prager | 2 / 4 / 10 | 0.15 / 0.08 / 0.04 | 0.09 / 0.06 / 0.03 |

Tests: `tests/galerkin/test_plastic_steps.py`.

## In documents

`mechanics.plasticity3d` reports `W-LOAD-STEPS` at `physics.<name>.load_factors`, or `load_cases`, when either value is above 0.05, and
says about how many times as many load factors bring it there. `accept` acknowledges it. The summary's `load_step_error` holds the
figures. `mechanics.finite_strain_plasticity3d` is not checked.

## Limits

- **One single load factor hides a turn of the flow**: the path is then a straight line, and the estimate sees only nonlinear
  hardening along it. A block came out 6 % off with an estimate of 0. Give at least two or three.
- It judges the last load factor, not the steps on the way, and not local fields such as the largest plastic strain.
- It is a first-order estimate, too large by up to half where the error is large.
- Where the last tangent is singular, as at a limit load, both values are `None`; documents say so.
