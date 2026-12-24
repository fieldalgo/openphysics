# Large deflection from a linear solution

**English** | [한국어](../../locales/ko/pages/packages/galerkin/large_deflection.md)

Linear theory leaves out how the deflection of a body changes its stretching. A strip whose ends cannot move in stiffens as
it bends, a pulled bar too; a shallow arch softens under load and snaps through. This happens at rotations far below one, and
the linear solution shows nothing of it. `galerkin.large_deflection` estimates it with at most one more linear solve. It changes no
result; only the shell solvers call it themselves.

```python
import numpy as np
from galerkin.elasticity import solve_elasticity
from galerkin.large_deflection import estimate_large_deflection
from galerkin.mesh import rectangle_mesh

mesh = rectangle_mesh(0.1, 0.005, 80, 4)                                    # clamped at both ends
held = {(int(k), c): 0.0 for side in ("left", "right") for k in np.unique(mesh.boundary_edges[side]) for c in (0, 1)}
steel = {"youngs_modulus": 200e9, "poisson_ratio": 0.3}
result = solve_elasticity(mesh, plane="stress", prescribed_displacement=held, traction={"top": (0.0, -60e6)}, **steel)
found = estimate_large_deflection(mesh, displacement=result.displacement, plane="stress", prescribed_displacement=held, **steel)
found.ratio, found.second_solve                                             # 0.69, True
```

The true deflection is about 0.69 of the linear one, which is 1.27 thicknesses. On a `Mesh3D` give no `plane`. For the
[hexahedra](hexahedra.md) of `solve_elasticity_hex_3d`, of 8 or 27 nodes, use `galerkin.hexahedra.estimate_large_deflection_hex_3d` in the same way. Linear cells,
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

The second solve is skipped, and 1.0 returned, while 3|C3| + 2(∫ η·D·η / U + C3²) is below 0.1, numbers known without it. While the
largest deflection is below a third of the mean thickness 2 volume/surface, 3|C3| alone is compared. So compact bodies and small deflections cost
about 4 % of the solve, and a slender body that deflects further costs about as much again as the first solve
([less inside the solve](#inside-the-solve)). Above 300,000
displacement unknowns the second solve is not made and `ratio` is `None`.

### Inside the solve

On tetrahedra `solve_elasticity_3d(..., estimate_large_deflection=True)` makes the same estimate before it lets go of its factor, and
returns it as `result.large_deflection`. A system that was factored is then not factored again: on a 10:1 bar of 66,990 unknowns the check then takes 0.8 s instead of 7.9 s. A system
solved by iteration is iterated a second time, only to a relative residual of 1e-5, which moves the ratio by less than 1e-4; the
solution itself is not touched. A ratio that close to the 10 % of the warning may fall on its other side. A function of the displacement `(N, 3)` in place of `True`
decides whether to estimate. The other fields of the result keep their bits. It takes linear tetrahedra without interfaces, an
isotropic material, NumPy values and supports at zero, and refuses the rest. The documents of `mechanics.elasticity3d` use it.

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

Hexahedra are judged with their own strains, internal modes included, and their own stiffness: cut into linear tetrahedra a thin
plate would bend too stiffly, and its stretching would look small. Against `solve_hyperelastic_3d` on ten-node tetrahedra, with one
8-node or 27-node cell through the thickness:

| Case | Linear deflection / t | True ratio | Estimate, 8 nodes | 27 nodes |
|---|---|---|---|---|
| Strip clamped at both ends | 0.46 / 0.93 / 1.9 / 3.7 | 0.90 / 0.76 / 0.58 / 0.41 | 0.90 / 0.75 / 0.57 / 0.40 | 0.90 / 0.75 / 0.57 / 0.40 |
| The same, one end slides in | 0.48 / 1.9 | 0.98 / 0.84 | 0.97 / 0.75 | 0.98 / 0.79 |
| Clamped square plate | 0.43 / 0.87 / 3.5 | 0.94 / 0.82 / 0.46 | 0.94 / 0.82 / 0.46 | 0.93 / 0.81 / 0.45 |
| Shallow arch, rise 1.5 t, pressed / pulled up | 0.15 / 1.2 | 1.16 / 0.60 | 1.15 / 0.60 | 1.15 / 0.60 |

## Shells and plates

`solve_shell` and `solve_laminated_shell` make the estimate themselves, from the factorization they have, in 1 to 2 % of the solve:
`result.large_deflection_ratio` (None with a prescribed displacement or a temperature load). The slope is taken at each facet's
mean. A plate solver has no in-plane motion, so `estimate_plate_large_deflection` takes the held in-plane components and makes a
plane-stress solve on the plate's mesh, 3 to 9 % of the plate solve.

| Case | True ratio | Estimate |
|---|---|---|
| Shell strip clamped at both ends, linear deflection 0.47 / 0.95 / 1.9 / 3.8 t | 0.90 / 0.76 / 0.57 / 0.41 | 0.89 / 0.74 / 0.56 / 0.39 |
| Clamped square plate, side 20 t, linear 0.5 / 1 / 2 t | 0.92 / 0.78 / 0.60 | 0.90 / 0.77 / 0.59 |
| Shallow arch as a shell, pressed / pulled up | 1.31 / 0.64 | 1.41 / 0.61 |
| Scordelis–Lo roof, linear 1.2 t (2,400 ten-node tetrahedra) | 0.84 | 0.86 |

To follow a shell through its large deflection instead of estimating it: [`galerkin.shell_path`](shell_path.md).

A simply supported square plate whose edges cannot move in is already 19 % off at half its thickness (estimate).

Tests: `tests/galerkin/test_large_deflection.py`, `tests/simcase/test_small_strain_diagnostic.py`.

## Links, springs and bolts

`mechanics.elasticity3d` documents with [`bolts` or `connections`](../simcase/mechanics_connections3d.md) make the same estimate through
`galerkin.kernels.connected_large_deflection`, with three additions:

- The faces of a rigid link turn as a rigid body to second order, t × r + ½ t × (t × r) at an offset r. Without the second term every turn of a link would count as a
  stretching of its faces. The point of a distributing link and the position of a spring move by the same term.
- Springs count with their energy. They stay linear and keep their directions.
- Bolts are locked while the loads act. The stress σ₀ that they were tightened to stiffens what it pulls and softens what it pushes: where ∫ |σ₀·η| / U, taken
  without signs, is above 0.05, the deflection of the loads is solved again with the stiffness of σ₀ added, by conjugate gradients with the factors that exist, and the
  cubic is that of the new deflection. A bolt pulls its own shank and pushes the parts beside it, so one amplitude for all would not do: the ratio given is that of the
  place that changes most. The tightening itself is judged first, with bolts that keep their force.

Measured on 260 random square bars 15 to 40 times as long as thick, not used to write the method, against beam-column theory with the bending stiffness of the
same mesh: ends held by rigid links or by a spring, two bars joined by links, a force beside the axis on a rigid or a distributing link, and a bolt tightened in a bar that a load then bends.

| Gate, registered before the code | Result |
|---|---|
| documents whose true ratio is more than 0.2 from 1 without a warning: 0 | 0 of 75 |
| documents within 0.05 of 1 with a warning: at most 2 % | 2 of 125, both for a strain above 5 % and not from this estimate |
| between the two | 36 of 60 are warned about |

After an independent review found that the parts of a bolt and of the bar it pushes cancelled, and passed without a word, σ₀ was treated as above, and two bars
tied at their ends, one of them tightened, were measured on 60 new documents: none of the 28 that were more than 0.2 off passed, none of the 10 within 0.05 was warned about, and 7 of the 22 between were.

Where the body stiffens the ratio was 0.9 % off in the middle case and 10 % at most. Where a thrust softens it the ratio is too high, more so near the buckling
load: 1.27 to 1.33 for a true 1.2, 1.4 to 1.6 (once 10) for 1.3, and from 1.4 on always above 2, where documents give no number. The second solve costs about as much as the first.

Tests: `tests/simcase/test_large_deflection_connections.py`.

## Limits

- **A cantilever at a large rotation gets 1.** Its deflection falls short because its end turns, not because it stretches.
  Documents judge the rotation as well ([small-strain theory](../simcase/mechanics_elasticity3d.md#small-strain-theory)).
- **One amplitude for the whole model.** A thin part that stretches beside a stiff part with most of the energy is diluted.
- **A thrust or a pull with a little bending is diluted too.** The strain energy of the axial force makes C3 small. Of 30 random bars whose links hold both ends and push or pull
  them along the axis while a small load bends them by 0.06 to 0.2 thicknesses, 6 passed without a warning although their true ratios were 0.72 to 1.74; without links it was
  1 of 40 (independent review). Where an axial force matters, make a buckling analysis.
- **It does not detect buckling; make a buckling analysis**
  ([`mechanics.buckling3d`](../simcase/mechanics_buckling3d.md), [`mechanics.frame_buckling3d`](../simcase/frame3d.md)). A column is
  seen only when a side load bends it: a cantilever 50 times as long as thick at 1.5 times its buckling load gets 1.0 while the
  linear deflection is 0.1 thicknesses, 1.2 at 0.2 and 1.6 at 0.27. A strong pull is missed further: at 5 times the
  buckling load, true ratio 0.17, it gets 1.0 at 0.27 thicknesses and 0.78 at 0.54.
- Above 2 the number is not reliable, and documents do not give it: a pinched ring has 1.4 and gets 8.9.
- Not for thermal stress. A strip clamped at both ends and heated past buckling gets 1.0, because its expansion hides its bending.
- Not for supports that move, for pressure that turns with the surface, or for heated shells and plates.
- On cells too coarse to bend, the deflection is too small and so is its effect: see [too stiff linear cells](stress_recovery.md).
