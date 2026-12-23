# Large deflection from a linear solution

**English** | [한국어](../../locales/ko/pages/packages/galerkin/large_deflection.md)

Linear theory leaves out how the deflection of a body changes its stretching. A strip whose ends cannot move in stiffens as
it bends, a pulled bar too; a shallow arch softens under load and snaps through. This happens at rotations far below one, and
the linear solution shows nothing of it. `galerkin.large_deflection` estimates it with at most one more linear solve. It changes no
result, and the solvers do not call it.

```python
import numpy as np
from galerkin.elasticity import solve_elasticity
from galerkin.large_deflection import estimate_large_deflection
from galerkin.mesh import rectangle_mesh

mesh = rectangle_mesh(0.1, 0.005, 80, 4)                                    # clamped at both ends
held = {(int(k), c): 0.0 for side in ("left", "right") for k in np.unique(mesh.boundary_edges[side]) for c in (0, 1)}
steel = {"youngs_modulus": 200e9, "poisson_ratio": 0.3}
result = solve_elasticity(mesh, plane="stress", prescribed_displacement=held, traction={"top": (0.0, -60e6)}, **steel)
found = estimate_large_deflection(mesh, result.displacement, plane="stress", prescribed_displacement=held, **steel)
found.ratio, found.second_solve                                             # 0.69, True
```

The true deflection is about 0.69 of the linear one, which is 1.27 thicknesses. On a `Mesh3D` give no `plane`. Linear cells,
isotropic materials (numbers or `{region name: value}`), dead loads, supports at zero.

## Method

With u the linear solution and ε its strain, the part of the strain that linear theory drops is η = ½ ∇uᵀ∇u. A second linear solve,
with η as an eigenstrain and the supports at zero, gives the displacement v that relaxes η most: an end that is free to slide
lets go of all of it. With U = ∫ ε·D·ε,

```
C3 = ∫ ε·D·η / U        K4 = ∫ (η + ε(v))·D·(η + ε(v)) / U + C3²
a − 1 + 3 C3 a² + 2 K4 a³ = 0
```

and the first positive root a is the ratio: large-deformation over linear deflection. `inf` means that no root was found. This is the
initial post-buckling expansion (Koiter, 1945) about the unloaded state, with no fitted constant.

The second solve is skipped, and 1.0 returned, while 3|C3| + 2(∫ η·D·η / U + C3²) is below 0.1, numbers known without it, or while the
largest deflection is below a third of the mean thickness 2 volume/surface. So compact bodies and small deflections cost
about 4 % of the solve, and a slender body that deflects further costs about as much again as the first solve. Above 300,000
displacement unknowns the second solve is not made and `ratio` is `None`.

Documents add the time to `timing.wall_time` of the summary as `large_deflection_check`, with a line in the log, and report
`W-SMALL-STRAIN` when the check was needed and not made. They do not run it when the rotation or strain is reported already.

## Validation

Against `solve_hyperelastic_3d` on the same mesh: a strip 20 thicknesses t long, a plate 20 × 20 t.

| Case | Linear deflection / t | True ratio | Estimate |
|---|---|---|---|
| Strip clamped at both ends | 0.33 / 0.67 / 1.33 / 2.67 | 0.96 / 0.87 / 0.71 / 0.53 | 0.96 / 0.87 / 0.70 / 0.52 |
| The same, one end slides in | 0.69 / 2.7 | 0.96 / 0.78 | 0.96 / 0.70 |
| Clamped square plate | 0.45 / 0.89 | 0.98 / 0.93 | 0.99 / 0.93 |
| Shallow arch, rise 1.5 t, pressed | 0.26 / 0.65 (snaps) | 1.31 / 3.39 | 1.29 / 3.35 |
| The same, pulled up | 0.26 / 1.05 | 0.85 / 0.64 | 0.85 / 0.64 |
| Cantilever pulled hard and bent | 2.1 | 0.22 | 0.39 |
| Cantilever pushed near buckling and bent | 1.0 | 1.8 | 5.5 |
| Cantilever | 2.1 / 10.3 / 31 | 0.99 / 0.83 / 0.46 | 1.00 / 1.00 / 1.00 |

Tests: `tests/galerkin/test_large_deflection.py`, `tests/simcase/test_small_strain_diagnostic.py`.

## Limits

- **A cantilever at a large rotation gets 1.** Its deflection falls short because its end turns, not because it stretches.
  Documents judge the rotation as well ([small-strain theory](../simcase/mechanics_elasticity3d.md#small-strain-theory)).
- **One amplitude for the whole model.** A thin part that stretches beside a stiff part with most of the energy is diluted.
- Above 2 the number only says "many times": the body is near buckling or snaps through.
- Not for thermal stress. A strip clamped at both ends and heated past buckling gets 1.0, because its expansion hides its bending.
- Not for supports that move, for pressure that turns with the surface, or for shells and plates.
- On cells too coarse to bend, the deflection is too small and so is its effect: see [too stiff linear cells](stress_recovery.md).
