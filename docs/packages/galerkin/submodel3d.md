# Submodelling: a fine piece of a coarse model

**English** | [한국어](../../locales/ko/pages/packages/galerkin/submodel3d.md)

`galerkin.submodel3d` solves a small, finely meshed piece of a body whose coarse solution is already known. The faces where the piece is
cut out take the displacement (or temperature) of the coarse solution. `solve_submodel_elasticity_3d` does this for elasticity,
`solve_submodel_steady_heat_3d` for steady heat.

```python
import numpy as np

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.submodel3d import solve_submodel_elasticity_3d

steel = dict(youngs_modulus=200e9, poisson_ratio=0.3)
whole = QuadraticMesh3D(box_mesh(0.4, 0.05, 0.02, 16, 2, 1))              # a coarse cantilever
clamp = {(int(n), a): 0.0 for n in whole.boundary["x0"] for a in range(3)}
coarse = solve_elasticity_3d(whole, prescribed_displacement=clamp, traction={"x1": (0, 0, -1e6)}, **steel)

box = box_mesh(0.1, 0.05, 0.02, 10, 6, 4)                                 # a finer piece of it, x = 0.1 ... 0.2 m
piece = QuadraticMesh3D(Mesh3D(box.nodes + [0.1, 0, 0], box.tets, tagged_faces=box.tagged_faces))
fine = solve_submodel_elasticity_3d(piece, cut_faces=("x0", "x1"), global_mesh=whole, global_result=coarse, **steel)
print(fine.summary())
print(fine.cuts["x1"].force, fine.cuts["x1"].global_force)                # N, through the cut in both models
print(fine.local.stress.shape)                                            # an ordinary Elasticity3DResult
```

The axial force through "x1" should be 0. It comes out as 182 N in the piece and 1214 N in the global model, because `force` and `global_force`
integrate element stresses, and those of a coarse mesh in bending are not in balance. `reaction_force` sums nodal forces: 15 N.

## What to give

- `mesh` is the piece, in the same position as in the global model. Its mesh need not match the global one. `cut_faces` are its face tags
  that lie inside the global body.
- `global_mesh` and `global_result` are the coarse model and its solution. Linear and quadratic meshes may be mixed.
- Materials, supports and loads are those of [`solve_elasticity_3d`](elasticity3d.md) or [`solve_steady_heat_3d`](thermal3d.md). They apply to the piece
  only: **repeat every load and support that the global model has there.** A value you prescribe wins over the cut.
- For quadratic heat, give the piece as a `QuadraticMesh3D`.
- `detail_faces` names the free faces of a detail that the global model lacks, such as the surface of a new hole. Any other local face inside the
  global body that is neither cut, loaded nor held gives a warning, because it is usually a forgotten cut. **Do not list a cut there**: the listed faces
  stay in `free_faces_inside` and in `summary()`, and the limit of the traction warning falls from 0.3 to 0.25.

**Refused:** a global result with thermal strain, which would turn into stress in the piece, and a result that does not belong to `global_mesh`.
**Warned about:** another elastic material or conductivity behind a cut than the global model has there.

The piece may contain detail that the global model lacks, such as a hole or a fillet. The global model does not know that
the detail makes the body softer, so the cut must then be farther away.

## Forgotten loads and supports

A load, support or heat source of the global model that the piece lacks gives a wrong result that the cut need not show. The solve therefore
compares the external forces of both models, loads and reactions together, at the global vertices whose tetrahedra all lie in the piece. A
`SubmodelLoadWarning` names what is missing, has the opposite direction or, on a face, is more than 1.5 times too large, with its place and force. `load_differences` keeps the texts:

    on the global face 'z1' around (0.15, 0.025, 0.02) m the piece lacks a load of 375 N along z

- A support that you replaced by the traction it carries, and a load that you left out on a held face, are no fault and give no warning.
- Forces below 0.1 % of what the cuts carry are not compared. A small lateral load can still bend a slender piece: one of 0.16 % changed the stress
  of a slender bar by 2 %.
- **The comparison cannot see everything.** `compared_vertices` is the number of global vertices compared. It is 0 when the piece is about as small as one
  or two global cells; a warning then says that nothing was checked. `faces_not_compared` lists global faces that the piece touches but of which it holds no vertex away from their edges: a
  force along the same axis on the next face can hide a missing one there. `summary()` begins with all this. Check these loads and supports yourself.
- A load that is only partly missing, a body force given twice, or a support that is there but too soft or too stiff is not noticed.

## Cut nodes outside the global mesh

They are refused, with their number, the largest distance and its position. Where a fine curved surface sticks out of coarse facets, set
`outside_distance_limit` (m) to a little more than that gap. Such nodes take the value of the nearest boundary point; the result
gives their number and largest distance.

## Is the cut far enough?

For every cut, `cuts[tag]` compares the traction t = σn of the two models at the centroids of the local tetrahedra behind the cut:

    relative_traction_difference = sqrt(sum A |t_local - t_global|² / sum A |t_local|²)

`total` does so over all cuts. `force`, `moment` and `global_force`, `global_moment` integrate the tractions on the face itself, and `reaction_force`
sums the nodal reactions there. `stress_ratio` near 1 means that the highest stress lies at the cut. Heat has the same comparison for the
normal heat flux and the heat rate. The difference is `nan` where neither model carries a traction, and infinite, with a
warning, where only the global one does.

A difference above 0.3 gives a `SubmodelCutWarning`. A cut that carries almost no traction can warn although the result is good: compare its `force` with the
other cuts. If the global mesh has a crack or an open joint, the warning says so: a cut must not cross it, because the displacement jumps there.

**This number is not an error bound.** It mixes a cut too near the detail, a coarse global mesh and a coarse local mesh, and it does not show how
much of the difference reaches the stress you want.

**To see whether a cut is too near, move it outward by at least a factor of 2 from the detail and compare the peak.** Solve a second, larger piece with elements of the same size, then:

    change = compare_submodel_stress_3d(near, far, position=points)      # (P, 3) in m, points in both pieces
    print(change.relative_peak_change)

If the peak changes by more than you can accept, the cut was too near. Two warnings:

- **The change is not the remaining error.** For a hole that the global model lacks, with cuts at r₁ and r₂, the error left at r₂ is roughly
  change / ((r₂/r₁)² − 1), and can be larger. Cuts at 5 and 5.5 hole radii change the peak by only 1.8 % while it is 9.1 % low. With cuts at 5
  and 10 radii the change is 8.0 %, and 3.0 % remains. These four numbers are closed forms.
- **If the peak does not change, the global model can still be wrong**, because both pieces inherit its error.

Development runs on a twisted cantilever, error of the largest von Mises stress at 40 points against a finer solution:

| Global mesh | Near cut moved out: peak change | Far cut moved out: peak change | Peak error with the farthest cut |
|---|---|---|---|
| quadratic, coarse | 11 % | 0.2 % | 2.8 % |
| quadratic, medium | 1.1 % | 0.2 % | 0.7 % |
| quadratic, fine | 2.3 % | 0.2 % | 0.2 % |
| linear, coarse | 72 % | 15 % | 87 % |
| linear, medium | 31 % | 4.7 % | 81 % |
| **linear, fine** | **0.9 %** | **0.2 %** | **55 %** |

The last row looks converged and is not.

Above 0.3 on a cut the solve gives a `SubmodelCutWarning`. Without a warning the result can still be poor. The level was fitted to 18 runs on
one shape. For a hole that the global model lacks it stops warning at a cut of 3.8 hole radii, where the peak is still 17 % low. In development
runs on the twisted cantilever (root-mean-square error of all stress components at 40 points; the pieces are meshed coarser than above):

| Global mesh | Stress error, global | Stress error, piece | Largest difference | Warning |
|---|---|---|---|---|
| linear, three meshes | 88 to 102 % | 56 to 90 % | 0.95 to 3.9 | yes |
| quadratic, medium, cuts far | 3.2 % | 1.5 % | 0.26 | no |
| quadratic, medium, cuts near | 3.2 % | **4.9 %** | 0.14 | **no** |

- **A piece with near cuts can be worse than the global model**, and the difference does not show it.
- **A piece does not rescue a global model that is too stiff.** Use quadratic tetrahedra for the global model in bending.

## Validation

The criteria were fixed before the runs. Tests: `tests/galerkin/test_submodel3d.py`. The hole has radius a in a plate under tension in plane strain; "unknown" means that
the global model has no hole, and the closed form then depends on the cut radius. Largest relative errors on the finest mesh:

| Case | Criterion | Measured |
|---|---|---|
| Piece of the global mesh itself: field / difference on the cut | 1e-9 / 1e-7 | 5.6e-15 / 5.8e-15 |
| Linear fields through unrelated meshes, linear and quadratic | 1e-10 | 2.1e-15 |
| Known hole, cut at 3a: stress factor 3 | 1e-2, better than the global model | 4.5e-4, global model 9.2e-3 |
| Unknown hole, cut at 1.5a, 3a, 5a: stress factor | 5e-3, falling | 1.6e-3, 9.5e-4, 2.0e-3 |
| The same: reported traction difference | 5e-2, falling | 2.3e-2, 2.8e-2, 3.1e-2 |
| Change of the peak from 1.5a to 3a and from 5a to 5.5a: 28.7 % and 1.8 % | within 2 and 0.5 points | 28.7 % and 1.8 % |
| Insulated hole in a temperature gradient, cut at 1.5a, 3a, 5a: flux factor | 1e-2, falling | 2.0e-4, 2.3e-4, 2.5e-5; at 1.5a not falling, see below |

The warning came with the unknown hole at 1.5a and 3a, not at 5a, and with a bent cantilever of linear tetrahedra. A cut at 5a therefore gives no
warning although the stress factor there is 2.68 instead of 3.

**Registered, not met:** the flux error at the insulated hole was to fall at each refinement. With the cut at 1.5a it went 5.1e-4, 1.6e-4, 2.0e-4. The
flux was averaged over the two sides of the plate, whose errors of about 0.7 % have opposite signs and nearly cancel, so the
small remainder does not show the convergence. The worse side alone (a reading chosen after the result) falls at every refinement and stays within 1 % for all three cuts.

Faults were put into the code on purpose: linear interpolation of a quadratic field, the local stress on both sides, the wrong tetrahedron, cut nodes moved silently to the boundary, a cut
that overrides a support, no warning, one submodel compared with itself. The tests caught each of them.

Forgotten loads and supports: `tests/galerkin/test_submodel3d_forgotten_loads.py`. random boxes with random pieces, supports and loads, half of
them clamped and bent, the pieces up to 5 times finer than the global mesh, body forces that vary linearly; then every load and support left out in turn.
The last draw of 40:

| Case | Criterion | Measured |
|---|---|---|
| Pieces that lack nothing | no warning | 0 of 40 |
| A reviewer's draw of 80 complete pieces under a varying body force, most hardly finer than the global mesh | no warning | **1 of 80** |
| The same with three earlier forms of the rule, a draw of 40 each | no warning | **1 of 40 in each draw, not met** |
| Left out, stress error of 5 % or more, something to compare | all warn | 36 of 36 |
| Left out, stress error of 5 % or more, nothing to compare | `summary()` says so | 30 of 30 |

**It took seven draws, and the rule was changed after five of them**, each time to be judged on a new one. The first form named 39 of 49 omissions; the second, now also
on uniform body forces, 47 of 50. With body forces that vary, a review found false warnings on every correct piece; the three draws after its correction had
one false warning in 40 each, from a piece hardly finer than the global mesh and twice from a rule for body forces given twice, which is gone. With the final
rule the earlier draws have no false warning either and miss nothing, but only the last one, with 8 boxes under
a body force, and the reviewer's draw judged it independently. In that draw a linear global mesh of 9 × 2 × 2 cells gave a false warning of a missing support.

## Limits

- Linear elasticity with isotropic materials and steady heat with the terms listed above. No thermal strain (refused in the global result), contact or bonds.
- The coarse solution is not corrected: the piece does not act back on it.
- A stress evaluated at the cut itself is no better than the global one.

[Elasticity](elasticity3d.md) · [Steady heat](thermal3d.md) · [Substructuring](substructuring3d.md)
