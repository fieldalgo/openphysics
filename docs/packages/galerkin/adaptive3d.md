# Adaptive 3D steady heat (a posteriori error estimate and newest-vertex bisection)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/adaptive3d.md)

`galerkin.adaptive3d` solves steady heat conduction, -div(k grad T) = Q, on P1 tetrahedra and refines the
mesh where a residual error estimate says the error is: solve, estimate, mark, bisect, until the estimated
relative error is small enough or a node or iteration limit is reached. The 2D counterpart, which remeshes
through the caller's mesher, is [adaptive2d](adaptive2d.md).

```python
import numpy as np
from galerkin.adaptive3d import kuhn_mesh, solve_steady_heat_adaptive_3d

# the Fichera domain (-1,1)^3 minus [0,1]^3 as 56 cubes of edge 0.5
cells = np.array([(i, j, k) for i in range(4) for j in range(4) for k in range(4)
                  if not (i >= 2 and j >= 2 and k >= 2)])
mesh = kuhn_mesh(cells, element_size=0.5, position=(-1.0, -1.0, -1.0))
result = solve_steady_heat_adaptive_3d(mesh, thermal_conductivity=1.0,
                                       prescribed_temperature={"outer": 0.0},
                                       heat_source_density=1.0,
                                       relative_tolerance=0.05, node_count_limit=200_000)
result.temperature, result.mesh          # (N,) K on the refined Mesh3D
result.history                           # one galerkin.adaptive.AdaptiveIteration per solve
```

## Inputs

- `mesh`: the **Kuhn subdivision of cells of one axis-aligned grid**: `galerkin.box_mesh`, or
  `kuhn_mesh(cells, element_size=h, position=origin)` for a union of grid cubes (every exterior face tagged
  `"outer"`). Any other mesh raises `MeshNotKuhnError` (a `ValueError`) naming the first tetrahedron that
  is not a Kuhn path. See Limits.
- `thermal_conductivity`: k > 0 in W/(m K), a number or `{region name: k}`.
- `prescribed_temperature`: `{exterior face tag: T}` in K, each a number or a callback of (Q, 3) positions
  in m. Where two tags meet, the first one given sets the shared nodes. Untagged exterior faces are
  insulated. Tags follow refinement: a tagged face's children carry its tag.
- `heat_source_density`: Q in W/m^3, a number, `{region name: Q}` or a callback of positions; None is no
  source.
- `relative_tolerance` (1e-2), `node_count_limit` (200000), `iteration_limit` (60), `marking_fraction` θ
  (0.5): as in [adaptive2d](adaptive2d.md).
- `preconditioner`: `"diagonal"` (default) or `"amg"`, for the conjugate gradients used above 10,000 free
  nodes, as in [thermal3d](thermal3d.md) (SuperLU below; the same acceptance rule and direct fallback).
- `on_iteration`: optional callback after every solve.

## Method

**Refinement: newest-vertex bisection.** Each tetrahedron keeps an ordered vertex tuple (x0, x1, x2, x3)
and a tag d in {1, 2, 3}. It is bisected at the midpoint z of the edge x0–xd into
(x0, …, x_{d-1}, z, x_{d+1}, …, x3) and (x1, …, xd, z, x_{d+1}, …, x3), both with tag d − 1 (3 after 1)
(Maubach 1995). The marked tetrahedra are bisected once; then every tetrahedron with an edge that was
bisected elsewhere is bisected, until no edge of the mesh carries a midpoint (conforming closure). On a
Kuhn mesh, whose initial order is each tetrahedron's vertices sorted by x + y + z with every tag 3, this
gives conforming, nested meshes with finitely many shapes (three similarity classes for cubic cells) and
carries the optimality theory of adaptive finite elements (Stevenson 2008; Cascón, Kreuzer, Nochetto and
Siebert 2008). Longest-edge bisection works on any mesh but has neither property proven in 3D.

**Estimator.** For a tetrahedron K with diameter h_K and faces F with longest edge h_F:

```
eta_K^2 = h_K^2/k_K ||Q||_K^2
        + 1/2 sum over interior faces   h_F/k_F ||[[k grad T_h . n]]||_F^2     (k_F the larger k)
        +     sum over insulated faces  h_F/k_K ||k_K grad T_h . n||_F^2
```

Source integrals use a 64-point collapsed Gauss–Jacobi rule (exact to degree 7). Dirichlet values enter by
nodal interpolation. Marking is Dörfler's, with a stable sort. Each iteration solves afresh on the refined
mesh.

## Results

`AdaptiveSteadyHeat3DResult`: `mesh` (Mesh3D), `temperature` (K), `heat_flux` ((T, 3) W/m^2),
`error_indicator_share`, `relative_error_estimate`, `history` and `reason`. In `history`,
`mesh_wall_time` is the refinement time before that solve (0 for the first).

## Validation

Registered before any result, in the project's private research notes. Tests:
`tests/galerkin/test_adaptive3d.py`, `test_adaptive3d_rates.py` and `test_crosscheck_skfem_adaptive3d.py`;
heavy rows only with `OPENPHYSICS_GALERKIN_ADAPTIVE3D_HEAVY=1`. Problems: E, the L-prism
(-1,1)² × (0,1) minus [0,1] × [-1,0] × (0,1) with the reentrant-edge solution r^(2/3) sin(2θ/3); P, the
peak exp(-200 |x - c|²) on the unit cube; F, the Fichera domain with Q = 1 and T = 0, where
||e||² = J* − J_h and J* comes from stored scikit-fem values.

| Criterion | Registered | Measured (Linux x86-64, Python 3.12, one thread) |
|---|---|---|
| A patch, T = 1 + 2x − 3y + 4z | eta_rel <= 1e-10, nodal error <= 1e-12 max\|T\| | met: 0 and 0 |
| U three bisection sweeps of box_mesh(n) give box_mesh(2n)'s tetrahedra | identical sets | registered, not met: the same nodes and tetrahedra congruent to box_mesh(2n)'s, but arranged as the reflected Kuhn triangulation (the registration's expectation was wrong; in 2D, bisection of the "criss" triangulation likewise gives "union jack") |
| U′ (**post hoc**, written after U failed; U's verdict stands): after one or two rounds of three sweeps, the finer grid's nodes, 8^k times the tetrahedra, each congruent to the finer Kuhn simplex (mirror images included), volume exactly h³/6 (integer grid coordinates, integer determinant ±1), validate() clean | all hold (box_mesh n = 1, 2; Fichera 0.5 → 0.25) | holds in all 5 cases: every determinant is exactly ±1 (`test_adaptive3d_uniform_posthoc.py`) |
| Q conformity and shape (every mesh of the default runs) | validate() clean, no hanging node, volume to 1e-14, signatures in the Kuhn family | met; 3 shape classes |
| E determinism, Fichera, 3e4 nodes | same SHA-256 in two runs and a subprocess | met |
| X1 scikit-fem 12.0.2 solution on the uniform Kuhn Fichera meshes (cells 0.5, 0.25) | <= 1e-8 max\|u\| | met: 4.6e-15 (OpenBLAS Haswell and SkylakeX) |
| X2 the same meshes: element terms and face jump integrals | <= 1e-10 max | met: 4.4e-16 and 4.3e-16 |

Heavy rows (θ = 0.5, node_count_limit 2e5; slope = least-squares slope of log ||e|| against log N over the
solves with N >= N_end / 30, at least 4 of them):

| Criterion | Registered | Measured |
|---|---|---|
| B adaptive slope, E and P (optimal -1/3) | <= -0.30 | met: E -0.342, P -0.347 |
| B-E′ uniform E slope (theory -2/9) | in [-0.26, -0.18] | registered, not decidable: the uniform rule (three sweeps per step until N >= 2e5) ends at N = 815425, leaving 2 meshes in the window (registered: 4). Reported after the result: their slope is -0.225 |
| I efficiency eta / ‖e‖, N >= 1000 | in [0.5, 20], max/min over the window <= 2 | met: E 3.62–3.82, P 5.42–5.62; spread <= 1.03 |
| C0 the exact-error integration (8 points per direction, three red levels) | changes ‖e‖ by <= 1e-3 | met: <= 1.5e-4 |
| X3 F against scikit-fem's extrapolated J* (‖e‖² = J* − J_h, rows with J* − J_h >= 20 times its uncertainty) | slope <= -0.30, I in [0.5, 20] | met: -0.335, I 5.88–6.69 (15 of 20 solves usable) |
| X4 scikit-fem's own adaptive sequence (report only) | — | identical to galerkin's: on these Kuhn meshes scikit-fem's longest-edge bisection chose the same edges, so the two loops built the same meshes (J_h equal to about 1e-12) |

The estimate overestimates the energy error by a steady factor of about 3.6 (E), 5.5 (P) and 6 (F).
Cost of the last E solve (232807 nodes, 1.25 million tetrahedra, one thread): refinement 1.8 s, assembly and
solve 13.3 s, estimate 5.8 s; peak memory about 2 GB including the test's error integration.

## Limits

- **Kuhn initial meshes only.** The initial mesh must be the Kuhn subdivision of cells of one axis-aligned
  grid; a general tetrahedral mesh (from gmshio or meshloom) is refused with `MeshNotKuhnError`.
  Initializing newest-vertex bisection on general meshes (Arnold–Mukherjee–Pouly, Kossaczký) is not done.
- P1 only; Dirichlet and insulated boundaries only; linear isotropic k.
- The residual estimator's constants are not known: `relative_error_estimate` indicates the error and is not
  a bound.
- macOS and Windows have not been run.
