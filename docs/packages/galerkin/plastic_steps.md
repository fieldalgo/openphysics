# Too few load factors on a plastic path

**English** | [한국어](../../locales/ko/pages/packages/galerkin/plastic_steps.md)

The backward Euler update of plastic flow is exact when the flow keeps one direction and hardens linearly. Otherwise it has a
first-order error in the step: a bar with [Chaboche hardening](chaboche_plasticity3d.md) loaded in one go, or any plastic body whose
load turns, comes out wrong with few load factors, and nothing in the result says so. `galerkin.plastic_steps` estimates the error at
the last load factor by solving the path again with other steps, for [`solve_j2_plasticity_3d`](plasticity3d.md),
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
found = estimate_load_step_error(mesh, displacement=result.displacement_history, load_factors=result.load_factor,
                                 applied_force=result.applied_force, prescribed_displacement=held, **steel)
found.displacement                                           # about 0.21; 16 times as many steps change it by 0.19
```

`displacement` is the largest change of the displacements over the largest displacement of the path, `reaction` the norm of the
change of the reactions over their largest norm. Give the materials, `prescribed_displacement`, `load_cases` and `curved_faces` given
to the solver.

## Method

The path is solved once more with other steps, and the difference at the end, scaled for a first-order error, is the estimate. Where
every straight part of the load path has at least four plastic steps, they are joined in pairs. Otherwise every plastic step is
halved, or its plastic part when it starts elastic. The second solve starts every step from the given solution and uses its factors
again, so it takes about one factorization per step.

## Validation

The first estimate followed the strains of the solution without solving again. A review found it silent in 32 of 126 cases that were
10 % or more off, where the load turns or comes back: yielding spreads within a step, which the strains at its ends do not show. The
present one was judged against criteria registered on 2026-12-24, on new random cases. The true value comes from the same solve with
every step in 16. Beams, pads, bars and blocks of up to 130 nodes, the three models in equal parts:

| Criterion | 60 cases, 1 to 8 factors | 600 cases that turn or come back, 1 to 4 factors for each part |
|---|---|---|
| True error 10 % or more: a warning in ≥ 95 % | none that large | 25 of 26 (96 %) |
| True error 2.5 % or less: a warning in ≤ 5 % | 1 of 49 | 0 of 434 |
| Median time ≤ 40 % of the solve | **registered, not met**: 48 % | **registered, not met**: 56 % |

Of the 84 among the 600 with a true error above 5 %, 75 got a warning; there the estimate was 0.98 of the true error in the median, 0.79
to 1.31 in the middle 80 %. The case missed was a perfectly plastic Drucker–Prager pad beside its limit load, 14 % off with an estimate of
5 %. On cubes of 1,331 and 4,913 nodes the second solve took 7 to 52 % of the first.

| Case | Load factors | True | Estimate |
|---|---|---|---|
| Bar above | 1 / 5 / 10 / 20 | 0.27 / 0.19 / 0.11 / 0.06 | 0.33 / 0.21 / 0.13 / 0.07 |
| Cube pulled, then sheared, J2 | 2 / 4 / 10 | 0.16 / 0.09 / 0.04 | 0.14 / 0.09 / 0.04 |
| The same, Chaboche | 2 / 4 / 10 | 0.10 / 0.06 / 0.03 | 0.09 / 0.05 / 0.02 |
| The same, Drucker–Prager | 2 / 4 / 10 | 0.15 / 0.08 / 0.04 | 0.14 / 0.08 / 0.03 |

The [plasticity page](../simcase/mechanics_plasticity3d.md#limitations) gives the materials and supports of the cube. Tests:
`tests/galerkin/test_plastic_steps.py`.

## In documents

`mechanics.plasticity3d` reports `W-LOAD-STEPS` at `physics.<name>.load_factors`, or `load_cases`, when either value is above 0.05, and says
how many times as many load factors to give at least. That many left more than 5 % in 13 of 84 random cases, up to 17 %, and in 135 of 619 of
a review, 5 of them above 10 %, so run again until the warning is gone. `accept` acknowledges it. The summary's `load_step_error` holds the figures.

The second solve is left out for J2 plasticity whose loads only grow, all in one proportion, and whose plastic strain grows in four steps or
more; `load_step_error` then says so (`checked: false`, `skipped`). The model was chosen on 150 new random paths of that kind for each,
with 1 to 8 factors:

| Loads that only grow | More than 5 % off | Largest error | Checked |
|---|---|---|---|
| J2 | 1 of 150 | 6 % | no |
| Drucker–Prager | 6 of 150 | 11 % | yes |
| Chaboche | 24 of 150 | 46 % | yes |

Reviews then found J2 paths of few steps more than 5 % off: up to 15 % with one single factor, and 54 of 556 with two plastic steps, most
of them twisted. Hence the four steps: from there on 5 of 454 were off, by up to 7 %, and the second solve would have told one of them. On 800 new random paths,
pulled, sheared, bent, twisted, and pulled while twisted, cubes and bars, 1 to 8 factors, against 16 times as many steps:

| J2 paths by their plastic steps | More than 5 % off | Largest error | Told, where checked |
|---|---|---|---|
| 1 | 38 of 116 | 10 % | 36 |
| 2 | 5 of 132 | 9 % | 5 |
| 3 | 4 of 137 | 6 % | 4 |
| 4 or more, not checked | 3 of 408 (0.7 %) | 6 % | – |

Two criteria were registered before this sample. With the paths of the reviews, plates with holes and wide plates among them, neither is met:

- **Registered, not met:** at most 1 % of the paths that go without the check are more than 5 % off. It was 3 of 408 above (0.7 %), 5 of 454 and 6 of 379 in the reviews, by up to
  8 %: 14 of 1,241 (1.1 %). The check would have told 3 of the 14. From two plastic steps on it was 12 of 677 above (1.8 %).
- **Registered, not met:** at least 95 % of the checked paths more than 10 % off are told. There was none above; in the reviews 39 of 43 were told (91 %), and the four others
  were 10 to 11 % off.

The second solve took
47 % of the time of the first in the middle of the checked paths, and 12 % of the time of all 793 plastic ones, against 3 % when paths of two and three steps went without it.

`mechanics.finite_strain_plasticity3d` has [a warning and a check of its own](../simcase/mechanics_finite_plasticity3d.md#the-load-step-warning) under the same code.

## Limits

- It judges the last load factor, not the steps on the way, and not local fields such as the largest plastic strain.
- It is a first-order estimate: where the error is large it can be too small or too large by a half.
- **A thick plate pressed to and fro can hide a large error.** With load factors of 1 and −1 on Chaboche plasticity the displacement was 43 % off and
  the estimate 0.8 %: twice as many steps moved it by 2 %, 4 times by 15 %, 16 times by 43 %. Give several factors to every part of a cycle.
- Beside the limit load of a perfectly plastic body it can miss an error, or the path cannot be solved again: both values are then `None`,
  and documents say so.
