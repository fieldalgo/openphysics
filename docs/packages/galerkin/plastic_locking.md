# Linear tetrahedra that lock in plastic flow

**English** | [한국어](../../locales/ko/pages/packages/galerkin/plastic_locking.md)

Plastic flow keeps the volume, and linear tetrahedra cannot follow it: they answer with a false pressure, and forces come out far
too large. Nothing in the result looks wrong, because the same error keeps the plastic strain small. `galerkin.plastic_locking`
estimates how much, along the load path, for [`solve_j2_plasticity_3d`](plasticity3d.md),
[`solve_chaboche_plasticity_3d`](chaboche_plasticity3d.md), [`solve_drucker_prager_3d`](drucker_prager3d.md) and
[`solve_finite_strain_j2_plasticity_3d`](finite_strain_plasticity3d.md). It changes no result, and the solvers do not call it.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.plastic_locking import estimate_plastic_locking
from galerkin.plasticity3d import solve_j2_plasticity_3d

mesh = box_mesh(0.02, 0.02, 0.0025, 4, 4, 1)                 # an eighth of a pad between rough platens, squeezed by 0.02 mm
sides = {"x0": {0: 0.0}, "y0": {1: 0.0}, "z0": {2: 0.0}, "z1": {0: 0.0, 1: 0.0, 2: -1e-5}}
held = {(int(n), c): v for tag, cs in sides.items() for n in np.unique(mesh.tagged_faces[tag]) for c, v in cs.items()}
steel = {"youngs_modulus": 200e9, "poisson_ratio": 0.3, "yield_stress": 250e6}
result = solve_j2_plasticity_3d(mesh, prescribed_displacement=held, load_factors=[0.25, 0.5, 0.75, 1.0], **steel)
found = estimate_plastic_locking(mesh, displacement=result.displacement_history, load_factors=result.load_factor, prescribed_displacement=held,
                                 applied_force=result.applied_force, **steel)
found.ratio                                                  # about 0.86: ten-node tetrahedra give 0.85 of this force
```

`ratio` is the true over the computed force under prescribed displacements, and the computed over the true deflection under
loads. Give it the material properties given to the solver: those of Chaboche or Drucker–Prager plasticity select that model. With
`load_cases`, give the same mapping, and `load_factors` and `applied_force` as the result holds them; the value is then that of the work over
the whole path, and the force of one case or at the end can be right or further off.
`mildest` is a milder estimate, `bound_volume` the part of the volume in plastic cells without a free node (see Limits).

## Method

The load factors are put into groups: the elastic ones, then about three with plastic flow, cut where the path turns. For each group:

- **Volume.** One linear solve with every cell's own secant shear modulus of the step, in which the volumetric strain is averaged
  over the cells around each node (Bonet and Burton, 1998). That form does not lock when the flow keeps the volume. Its energy
  over that of the step, or the inverse under loads, is V.
- **Bending.** J = 1 − ∫ [Δσ]:[Δε] / ∫ Δσ:Δε, with [·] the difference from the average at the nodes, as in
  [stress recovery](stress_recovery.md).

J V, weighted with the work per load factor, gives `ratio`; the smaller of J and V alone gives `mildest`. There is no fitted constant.
At finite strain the logarithmic strain takes the place of the small one. Chaboche and Drucker–Prager plasticity use the point
update of their solver. The plastic volume change of a Drucker–Prager material with dilation enters the linear solve as an initial
strain, so a uniform state gives 1. With load cases a path also turns where the direction of the factors changes (cosine of two steps
below 0.9).

## Validation

True values are from ten-node tetrahedra on the same mesh (small strain).

| Case | True | `ratio` |
|---|---|---|
| Pad above, squeezed by 0.01 / 0.02 / 0.03 mm | 0.93 / 0.85 / 0.75 | 0.96 / 0.85 / 0.78 |
| The same with two cells in the half thickness, 0.03 mm | 0.88 | 0.83 |
| Bar on rollers pulled by 30 % | 1.00 | 1.00 |
| Bar with clamped ends pulled by 1 % | 0.93 | 0.91 |
| Cantilever under a load, two cells through | 0.47 | 0.52 |
| Beam clamped at both ends, near collapse, unstructured mesh | 0.11 | 0.63 |
| Pad 40 × 40 × 5 mm on an unstructured 5 mm mesh, 0.02 / 0.03 mm, finite strain | 0.73 / 0.60 | 0.87 / 0.80 |

Tests: `tests/galerkin/test_plastic_locking.py`, `tests/simcase/test_plastic_locking_diagnostic.py`. It takes about 30 % of a small-strain
path of 6 load steps, less with more steps, and 6 to 12 % of a finite-strain one.

### Other models and load cases

Criteria registered on 2026-12-24 before the comparison. Random beams, pads, bars and blocks of 16 to 550 nodes, half with Chaboche and
half with Drucker–Prager plasticity, under a prescribed displacement, a load, or two load cases of either; true values from ten-node
tetrahedra on the same mesh. The warning is that of documents, below. The first set showed that the dilation and the range from 0.9 to
0.97 needed what is described here; the second was drawn afterwards.

| Criterion | First set, 60 cases | Second set, 60 cases |
|---|---|---|
| True value 0.85 or less: a warning in ≥ 95 % | 26 of 26 | 29 of 30 (97 %) |
| True value 0.98 or more: said to lock in ≤ 5 % | 0 of 20 | 0 of 14 |
| Median of \|`ratio` − true\| ≤ 0.1, Chaboche / Drucker–Prager | 0.069 / 0.013 | 0.034 / 0.047 |
| Median time ≤ 40 % of the solve | 34 % | 28 % |

The case missed was a Drucker–Prager pad under two load cases: 0.97 for a true 0.80. A review of 1,229 other cases, around holes, in torsion
and under repeated loads, found one more among 523 with a true value of 0.85 or less: Drucker–Prager around a hole under repeated load
cases, 0.976 for a true 0.80. A 100 × 10 × 10 mm cantilever bent by a prescribed
displacement, 5, 2.5 and 1.67 mm cells:

| Model | True | `ratio` |
|---|---|---|
| Chaboche (3 mm) | 0.46 / 0.74 / 0.85 | 0.33 / 0.64 / 0.79 |
| Drucker–Prager, 30°, no dilation (0.5 mm) | 0.53 / 0.80 / 0.90 | 0.46 / 0.76 / 0.88 |

## In documents

`mechanics.plasticity3d` and `mechanics.finite_strain_plasticity3d` at `element_order` 1 report `W-P1-LOCKING` at
`physics.<name>.element_order` when `ratio` is below 0.9, or below 0.97 when a quarter or more of the volume is plastic without a
free node. A run also warns, with `checked: false` in the summary, where the estimate cannot tell: when so much of the volume has no free
node and `ratio` is 0.97 or more, and, with Chaboche or Drucker–Prager plasticity or with `load_cases`, when there is plastic flow and
`ratio` is from 0.9 to 0.97.
`accept` acknowledges it. The summary's `p1_locking` holds the figures. The finite-strain type
has [a second rule](../simcase/mechanics_finite_plasticity3d.md#the-p1-warning) for local fields that are wrong while the force is right.

## Limits

- **It is often too mild**, above all on unstructured meshes (0.87 for a true 0.73) and near collapse (0.63 for 0.11). Read it as "at
  least", and repeat the run with ten-node tetrahedra.
- **One cell between two rough platens** has no node that can move, in the averaged problem either: a strip that was 23 % off got 0.92.
  Where every node is prescribed it gets 1, whatever the error. `bound_volume` tells of such cells.
- It can be too strict on finer meshes (0.83 for 0.88).
- Above 100,000 displacement unknowns no estimate is made (`ratio` is `None`), and documents say so, in the warning and in the summary
  (`p1_locking`, `checked: false`).
- It judges the force or the deflection, not the local fields: around a cavity the force was 2 % off, the largest pressure 60 %.
- Near collapse, and for blocks and pads under loads or load cases, it is far too mild for the other models too (0.93 for a true 0.49,
  0.85 for 0.20).
- Small-strain von Mises, Chaboche and Drucker–Prager plasticity and finite-strain von Mises plasticity only: not creep or contact.
