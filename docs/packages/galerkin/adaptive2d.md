# Adaptive 2D steady heat (a posteriori error estimate and remeshing)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/adaptive2d.md)

`galerkin.adaptive` solves planar steady heat conduction, -div(k grad T) = Q, on P1 or P2
triangles and refines the mesh where an a posteriori error estimate says the error is. It
repeats solve, estimate, mark and remesh until the estimated relative error is small enough
or a node or iteration limit is reached. The same equation is planar electrostatics with
k the permittivity, Q the charge density and T the potential.

```python
from meshine import Domain, generate
from galerkin.adaptive import solve_steady_heat_adaptive

def mesher(size_fn):
    domain = Domain(size=0.25)
    domain.add_region("body", [(-1, -1), (0, -1), (0, 0), (1, 0), (1, 1), (-1, 1)])
    return generate(domain, "outer", size_fn=size_fn)

result = solve_steady_heat_adaptive(mesher, thermal_conductivity=1.0,
                                    prescribed_temperature={"outer": 300.0},
                                    heat_source_density=1e3,
                                    relative_tolerance=1e-2, node_count_limit=50_000)
result.temperature                 # (N,) K on result.mesh (P2: nodes, then edge midpoints)
result.relative_error_estimate     # eta / ||k^1/2 grad T_h|| of the last solve
result.history                     # one AdaptiveIteration per solve: nodes, unknowns, estimate, wall times
result.reason                      # which limit stopped the loop
```

galerkin does not import a mesher. `mesher(size_fn)` is the caller's: it is called once with
`None` for the first mesh and then with a size function `size_fn(x, y)` that returns target
edge lengths in metres (arrays in, arrays out), the contract of meshine's
`generate(..., size_fn=...)`. It returns anything `galerkin.from_mesher` accepts.

## Inputs

- `thermal_conductivity`: k > 0 in W/(m K), a number or `{region name: k}`.
- `prescribed_temperature`: `{boundary edge tag: T}` in K, each a number or a callback that takes
  (Q, 2) positions in m and returns (Q,) values. Tags, not node indices, because the nodes change
  every iteration. Where two tags meet, the first one given sets the corner node. Untagged
  boundary edges are insulated.
- `heat_source_density`: Q in W/m^3, a number, `{region name: Q}` or a callback of positions; None
  is no source.
- `element_order`: 1 (default) or 2. P2 uses straight edges; a curved boundary is approximated by
  its chords.
- `relative_tolerance` (default 1e-2), `node_count_limit` (100000), `iteration_limit` (30): the loop
  stops after the first solve whose estimate is at most the tolerance, whose mesh has at least that
  many nodes, or after that many solves.
- `marking_fraction` θ (0.5): Dörfler marking takes the fewest triangles whose squared indicators
  sum to at least θ of the total.
- `on_iteration`: optional callback, called after every solve with that solve's result (`reason` None
  until the last).

A `str` for a quantity raises `TypeError`. Inward heat flux, convection, radiation, axisymmetric
coordinates, nonlinear conductivity and JAX or PyTorch values are not supported here; use
`galerkin.thermal.solve_steady_heat` on a fixed mesh for those.

## Method

**Estimator.** For a triangle K with diameter h_K (its longest edge) and edges E of length h_E:

```
eta_K^2 = h_K^2/k_K ||Q + div(k_K grad T_h)||_K^2
        + 1/2 sum over interior edges   h_E/k_E ||[[k grad T_h . n]]||_E^2     (k_E the larger k)
        +     sum over insulated edges  h_E/k_K ||k_K grad T_h . n||_E^2
```

The divergence term is zero for P1 and k_K times the (constant) Laplacian of T_h for P2. Volume
integrals use the 36-point Duffy product rule (exact to degree 10), edge integrals 3-point
Gauss–Legendre. Dirichlet values enter by nodal interpolation; their oscillation is not in the
estimate. The relative estimate is sqrt(sum eta_K^2) / ||k^1/2 grad T_h||.

**Marking and remeshing.** After Dörfler marking, each old triangle gets a target size: half its
diameter if marked, its diameter otherwise. `size_fn(x, y)` returns the target of the old triangle
with the nearest centroid (the lower index on an exact tie). The mesher takes the minimum with its
own region sizes, so the region sizes bound the mesh from above and the mesher's quality rules
grade it. Each iteration solves afresh on its new mesh; no solution is transferred. Sorting is
stable and nothing is random, so the same input on the same platform gives the same meshes and
values (checked below).

## Results

`AdaptiveSteadyHeatResult`: `mesh`, `temperature` (K), `edges` ((E, 2) node pairs of the P2 edge
values; None for P1), `heat_flux` ((M, 2) W/m^2, -k grad T at the centroids),
`error_indicator_share` ((M,) eta_K^2 over the sum), `relative_error_estimate`, `history`
(`AdaptiveIteration` records: `mesh_node_count`, `degree_of_freedom_count`,
`relative_error_estimate`, `marked_element_count`, `mesh_wall_time`, `solve_wall_time`,
`estimate_wall_time` in s) and `reason`.

## Validation

The criteria were registered before any result, in the project's private research notes. Tests:
`tests/galerkin/test_adaptive2d.py`, `test_crosscheck_skfem_adaptive2d.py` and
`test_adaptive2d_rates.py` (whose heavy rows run only with `OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1`).
Exact errors are integrated in the tests from the closed-form gradients
(`tests/galerkin/adaptive2d_cases.py`), independently of the estimator.

| Criterion | Registered | Measured (Linux x86-64, Python 3.12, one thread) |
|---|---|---|
| A patch tests (P1 linear, P1 two layers k = 1 \| 4, P2 quadratic), one solve | eta_rel <= 1e-10, nodal error <= 1e-12 max\|T\| | met: eta_rel 3e-15 to 2e-14, nodal error <= 1e-14; OpenBLAS Haswell and SkylakeX kernels |
| E determinism, L-shaped corner, P1, 2e4 nodes | same SHA-256 in two runs and a subprocess | met |
| X1 scikit-fem 12.0.2 ex22 meshes: same P1 solution | <= 1e-10 max\|u\| | met: 2.4e-15 (both kernels) |
| X2 the same meshes: element and edge parts of eta_K^2 | <= 1e-10 max value | met: 3.4e-16 and 2.1e-15 |

The NIST benchmarks of W. F. Mitchell, *A collection of 2D elliptic problems for testing adaptive
grid refinement algorithms*, Appl. Math. Comput. 220 (2013) 350–364: the reentrant corner
r^(2/3) sin(2θ/3) on an L-shaped domain (L), the peak exp(-1000 r^2) (P) and the mild wave front
atan(20 (r - 0.7)) (W). θ = 0.5, node_count_limit 1e5 (P1) and 4e4 (P2). The slope is the least-squares
slope of log ||e|| against log N over the solves with N >= N_end / 30; the efficiency index is
I = eta / ||e||. These are heavy rows (minutes each).

| Criterion | Registered | Measured |
|---|---|---|
| B P1 slope (optimal -0.5) | <= -0.45 | met: L -0.515, P -0.514, W -0.501 |
| B2 P2 slope (optimal -1) | <= -0.90 | met: L -1.116, P -1.052, W -1.018 |
| B-L′ uniform L slope (theory -1/3) | in [-0.40, -0.28] | met: -0.318 |
| B-P, B-W adaptive / uniform error at the adaptive N_end | <= 0.5 (P), <= 0.8 (W) | registered, not decidable: the adaptive runs end at N 188312 and 144183, past the last uniform mesh (131585), and the rule does not extrapolate. Reported after the result: at N = 131585 the ratios are 0.119 (P) and 0.520 (W) |
| I P1, N >= 1000 | in [0.5, 10], max/min over the fit window <= 2 | met: L 3.45–3.56, P 4.86–5.01, W 5.75–5.81; spread <= 1.03 |
| I P2, N >= 1000 | in [0.5, 20], max/min <= 2 | met: L 6.45–8.46, P 9.29–10.01, W 9.46–10.04; spread <= 1.08 |
| C0 the exact-error integration (8 x 8 rule, 12 corner levels) | changes ‖e‖ by <= 1e-3 | met: <= 5.2e-7 |
| X3 adaptive P1 on scikit-fem's ex22 problem, ‖e‖^2 = J* - J_h | slope <= -0.45, I in [0.5, 10] | met: -0.508, I 4.87–5.30 |
| ZZ recovery estimate (report only) | — | I 1.00–1.03 on the three problems |
| X4 scikit-fem's own sequence, max marking and red refinement (report only) | — | ‖e‖ 2.10e-3 at N 205886; galerkin 2.43e-3 at N 201383 |

The residual estimate overestimates the energy error by a factor of about 3.5 to 10 here, steadily
(the index changes by less than 8 % over each fit window), so `relative_tolerance` reads as a
conservative target. Cost of the last P1 solve of L (194235 nodes, one thread): meshing 68 s, assembly
and solve 10 s, estimate 1.5 s; meshing dominates.

## Limits

- Planar Cartesian only; Dirichlet and insulated boundaries only; linear isotropic k.
- Remeshing, not nested refinement: every iteration meshes and solves from scratch, so its cost
  is a full mesh and solve.
- The residual estimator's constants are not known, so `relative_error_estimate` is an indicator
  of the error, not a bound; the measured ratio of estimate to true error is in Validation.
- Boundary-data oscillation is not estimated.
- macOS and Windows have not been run.
