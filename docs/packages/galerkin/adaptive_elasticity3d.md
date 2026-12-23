# Adaptive 3D linear elasticity (a posteriori error estimate and bisection)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/adaptive_elasticity3d.md)

`galerkin.adaptive_elasticity3d` solves isotropic linear elasticity on linear (P1) tetrahedra and refines the mesh
where an error estimate says the error is, until the estimated relative energy error is small enough or a node or
iteration limit is reached. It is the 3D form of [adaptive 2D elasticity](adaptive_elasticity.md), on the meshes of
[adaptive 3D heat](adaptive3d.md).

```python
from galerkin.adaptive_elasticity3d import solve_elasticity_adaptive_3d
from galerkin.mesh3d import box_mesh

result = solve_elasticity_adaptive_3d(box_mesh(0.2, 0.05, 0.05, 8, 2, 2), youngs_modulus=2.1e11, poisson_ratio=0.3,
                                      prescribed_displacement={("x0", c): 0.0 for c in range(3)},
                                      traction={"x1": (0.0, 0.0, -1e6)}, relative_tolerance=0.45)
result.displacement               # (N, 3) m at result.mesh.nodes
result.stress                     # (T, 3, 3) Pa of each tetrahedron
result.relative_error_estimate    # eta over the energy norm of the last solve
```

## Inputs

- `mesh`: the Kuhn subdivision of cells of one axis-aligned grid, from `galerkin.box_mesh` or
  `galerkin.adaptive3d.kuhn_mesh`. Any other mesh raises `MeshNotKuhnError`.
- `youngs_modulus` (Pa), `poisson_ratio`: numbers or `{region name: value}`.
- `prescribed_displacement`: `{(exterior face tag, component 0, 1 or 2): metres}`, a number or a callback of (Q, 3)
  positions. Tags only. Two tags that give a shared node different values are refused.
- `traction`: `{exterior face tag: (3,) Pa}` or a callable `(points, outward_normals) -> (Q, 3)`.
  `body_force_density`: a constant (3,) N/m^3.
- `relative_tolerance` (0.2), `node_count_limit` (100000), `iteration_limit` (60), `marking_fraction` (0.5),
  `preconditioner` (`"diagonal"` or `"amg"`), `on_iteration`: as in adaptive 3D heat.

The solve is `galerkin.elasticity3d.solve_elasticity_3d`, so its input checks and solver choice apply.

## Method

```
eta_K^2 = h_K^2/c_K ||f||_K^2
        + 1/2 sum over interior faces  h_F/c_F ||[[sigma_h n]]||_F^2                      (c_F the larger c)
        +     sum over exterior faces  h_F/c_K ||(t - sigma_h n) on the free components||_F^2
```

h_K and h_F are longest edges and c = min(2 mu, 2 mu + 3 lambda). Marked tetrahedra are bisected by newest-vertex
bisection with a conforming closure. Each iteration solves afresh.

## Validation

Criteria were registered before any result, in the project's private research notes. Tests:
`tests/galerkin/test_adaptive_elasticity3d.py` (its long run only with `OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1`, 17 minutes) and
`test_crosscheck_skfem_adaptive_elasticity3d.py`. The edge problem is an L-shaped prism that carries the plane-strain
mode-I field of a traction-free 3π/2 corner (exponent 0.5444837). N counts nodes, slopes are fitted to the solves with
N >= N_end/30, and I is the estimate over the true energy error.

| Criterion | Registered | Measured (Linux x86-64, Python 3.12, one thread) |
|---|---|---|
| A uniform strain; two layers | estimate <= 1e-10, displacement <= 1e-12 | met |
| B edge to 2e5 nodes, adaptive slope (optimal −1/3) | <= −0.30 | met: −0.314 to 227,526 nodes |
| B edge, uniform slope (theory −0.181) | in [−0.22, −0.14] | met: −0.183 to 815,425 nodes (only two meshes lie in the window; over the four with N >= 1000 it is −0.185) |
| I, N >= 1000 | in [0.5, 20], max/min <= 2 in the window | met: 3.13–3.35 adaptive, 3.15–3.20 uniform; max/min 1.04 |
| V loads and E times 1e9; a rotation about two axes | indicators to 1e-10 | met |
| X scikit-fem 12.0.2 on three meshes, two materials 1:100 | displacement and each estimator part to 1e-10 | met |
| D two runs and a fresh process | identical bytes | met |
| Z adaptive heat (2D and 3D) before and after this change | identical bytes | met |

## Limits

- **A stress at a singular point or edge does not converge.** The energy error does.
- The estimate is an indicator, not a bound, and loosens as nu approaches 1/2, where P1 tetrahedra also lock.
- Isotropic bisection cannot use long thin tetrahedra along an edge, so 3D edges need many more nodes than 2D corners.
- Kuhn meshes only: boxes and unions of grid cells. No curved boundaries.
- Small strain, isotropic, P1, one static load. No P2, interfaces, thermal strain, contact, plasticity, coarsening or
  derivatives. macOS and Windows have not been run.
