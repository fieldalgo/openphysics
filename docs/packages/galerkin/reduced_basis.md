# Reduced-basis steady heat (parameter sweeps over region conductivity)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/reduced_basis.md)

`galerkin.reduced_basis` answers many steady heat solves that differ only in the
thermal conductivity of named regions. Building the reduced model (offline) costs a
few full solves. Each further conductivity table is then a small dense solve whose
cost does not grow with the mesh (online), with a bound on its error that
holds for every table within the stated bounds.

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.reduced_basis import AffineSteadyHeat, reduce_steady_heat

base = rectangle_mesh(0.03, 0.02, 30, 20)                  # a heated core between two shells, on a base
x, y = base.nodes[base.triangles].mean(axis=1).T
regions = np.select([y < 0.005, x < 0.01, x < 0.02], [3, 1, 0], default=2)
mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions,
            ["core", "shell_a", "shell_b", "base"])
cold_nodes = [int(n) for n in base.boundary["bottom"]]
problem = AffineSteadyHeat(mesh, thermal_conductivity={"core": (0.1, 1.0),
                                                       ("shell_a", "shell_b"): (1.0, 10.0),
                                                       "base": 150.0},
                           prescribed_temperature={node: 300.0 for node in cold_nodes},
                           heat_source_density={"core": 1e6, "shell_a": 0.0, "shell_b": 0.0, "base": 0.0})
training = [[core, shell] for core in np.geomspace(0.1, 1.0, 8) for shell in np.geomspace(1.0, 10.0, 8)]
model = reduce_steady_heat(problem, training, method="greedy", relative_tolerance=1e-5, iteration_limit=60)
solution = model.solve(thermal_conductivity={"core": 0.3, ("shell_a", "shell_b"): 4.0})
solution.temperature             # (N,) K, the node order of the full result
solution.relative_error_bound    # bound on the relative error in the X norm
check = model.check(thermal_conductivity={"core": 0.3, ("shell_a", "shell_b"): 4.0})
check.relative_error, check.effectivity   # the full solve beside the bound
# the public full solve, its result unchanged
problem.solve(thermal_conductivity={"core": 0.3, ("shell_a", "shell_b"): 4.0})
```

## Inputs

- `mesh`: a planar `Mesh` or a `Mesh3D`, with `regions` and `region_names`.
- `thermal_conductivity`: one entry per region, or per tuple of regions that share
  one value. A `(lower, upper)` pair in W/(m K), with 0 < lower ≤ upper, makes the
  entry a parameter. A number fixes it. At least one entry must be a parameter.
- `prescribed_temperature`: {node: K}, as for the public solvers (the 3D solver
  takes exterior nodes only).
- `heat_source_density`: none, a scalar, or one value per region (W/m³).
- `training`: conductivity tables, or an (M, Q) array in the order of
  `problem.parameter_keys`, all within the bounds.
- `method="greedy"`: the weak greedy. It starts from an empty basis and adds the
  full solution at the training table with the largest relative error bound. It
  stops when that bound is at most `relative_tolerance`, after `iteration_limit`
  columns, or when a solution is already in the span. `greedy_bounds` records the
  largest bound before each addition and after the last one, and
  `greedy_parameters` the chosen tables.
- `method="pod"`: solves every training table and keeps the X-orthonormal POD
  modes whose singular value is above `relative_tolerance` times the largest, at
  most `iteration_limit` of them. The modes come from an X-orthonormal QR of the
  snapshots (Gram–Schmidt applied twice; a snapshot with less than 1e-10 of its X
  norm outside the span of the earlier ones adds no column) and the SVD of its R.
  `singular_values` holds one value per column of that QR. Their rounding is of
  order ε times the largest, so the count of modes kept above a tolerance does not
  depend on the platform's BLAS or LAPACK.
- `solve` and `check` take one table, either as a mapping of the parameter keys or
  as a (Q,) sequence. A value outside its bounds is refused.

Not taken in this version: `inward_heat_flux`, `convection`, `radiation`,
`natural_convection`, `enclosure_radiation`, `thermal_contact_conductance`,
`motion`, an axisymmetric `coordinate_system` (each is refused by name with a
ValueError), a conductivity model k(T), callbacks, JAX or PyTorch values,
second-order elements, and saving a model to a file.

## Method

The stiffness is affine in the parameters: K(μ) = K₀ + Σ μ_q K_q. K_q is the P1
stiffness of entry q's regions with unit conductivity, and K₀ the stiffness of the
fixed regions. Both are assembled by `assemble_stiffness` (planar) or
`assemble_stiffness_3d`. The planar load comes from `assemble_load`. The 3D load
puts V/4 of each tetrahedron's source on each of its nodes, which is exact for a
constant source. Prescribed temperatures move to the right-hand side, which is
then affine in μ as well.

The error is measured in the X norm ‖v‖_X = (vᵀ X v)^½ over the free nodes, with
X = K_ff(μ_ref) and μ_ref the geometric mean of each parameter's bounds. Every K_q
is positive semidefinite, so α(μ) = min_q μ_q / μ_ref,q (taking 1 into the minimum
when fixed regions exist) bounds the coercivity constant from below exactly (the
min-theta bound). γ(μ), the same expression with max, bounds continuity from
above. The bound is Δ(μ) = ‖r(μ)‖_X′ / α(μ) ≥ ‖T_h(μ) − T_N(μ)‖_X, and its
effectivity Δ/‖e‖_X lies in [1, γ/α].
`relative_error_bound` is Δ / ‖T_N‖_X. The residual dual norm is evaluated from
the Riesz representers of every affine term, X-orthonormalized offline (one sparse
factorization of X). Online it is the Euclidean norm of a small matrix–vector
product. It is accurate to rounding relative to the solution, not only to the
square root of rounding.

The basis is X-orthonormal (Gram–Schmidt applied twice). The online cost is
O(Q N²) to form the reduced system, a dense N × N solve and O(Q² N²) for the
bound, independent of the mesh. `check` solves the assembled affine system
directly and reports the true relative error, the bound, the effectivity and the
largest nodal difference.

## Validation

The criteria were fixed before the implementation. The results below are from
Linux, Python 3.12, NumPy 2.5.4 and SciPy 1.18.1. The tests are
`tests/galerkin/test_reduced_basis.py` and
`tests/galerkin/test_crosscheck_pymor_reduced_basis.py`. Rows that run only with
`OPENPHYSICS_REDUCED_BASIS_FULL=1` say so.

| | Case and criterion | Result |
|---|---|---|
| R1 | Thermal block: 2 × 2 regions, k ∈ [0.1, 1]⁴, T = 0 on the boundary, Q = 1, 64 × 64 mesh. 500 training tables (seed 0), 200 test tables (seed 1, no overlap). Greedy with 1e-5: N ≤ 60; largest relative X error over the test tables ≤ 1e-4; and ≤ 1e-3 times its value at N = 1 | N = 20; 3.8e-7; 8.4e-1 at N = 1. Pass |
| R1 (FULL) | The decay curve for N = 1…20, POD beside the greedy, and N on 32², 64² and 128² meshes (report only) | see below |
| R2 | Bound: wherever the error ≥ 1e-8, the effectivity lies in [1, γ/α] within 1e-6. Checked on R1 at N = 1 and the final N, on the 3D R4 case at every N, and on R1 at every N (FULL) | no violation |
| R3a | The affine system against the public `solve_steady_heat` (thermal block, 20 tables) and `solve_steady_heat_3d` (three-region box, 8³ cells, 20 tables): ≤ 1e-12 of max \|T\| | 9.8e-14 planar, 6.2e-14 3D. Pass |
| R3b | A basis spanning the whole free space (16 × 16 thermal block, 225 unit vectors): ≤ 1e-10 of max \|T\| against the public solve, relative bound ≤ 1e-6 | 5.0e-15, bound 2.7e-12. Pass |
| R4 | Series conduction through three layers (0.3, 0.5 and 0.2 m, k ∈ [0.1, 10]³, 300 K and 400 K at the ends; exact in P1), planar and 3D: the greedy with 1e-9 stops at N ≤ 3, and every node is within 1e-9 × 100 K of the analytical temperature at 50 test tables | N = 3 in both; 3.8e-11 K planar, 2.3e-11 K 3D. Pass |
| R5 | pyMOR 2026.2.0 (BSD-2-Clause AND BSD-3-Clause), stored values from a separate process on the R1 operators. (a) POD singular values within 1e-8 for those ≥ 1e-6 of the largest. (b) Same basis: reduced solutions within 1e-10 and bounds within 1e-6. (c) pyMOR's own greedy: N within ±3, and its test error ≤ 1e-4 | (a) **registered, not met**: 5.1e-6 (below). (b) 1.4e-15 and 1.2e-7. Pass. (c) N 20 against 20, 1.8e-7. Pass |
| R6 (FULL) | Online speed: 3D box, 30³ cells (29,791 nodes), 2 × 2 × 1 regions, k ∈ [0.1, 1]⁴, T = 0 at z = 0, Q = 1. Greedy with 1e-5 on 200 tables. The median of 5 public full solves over the median of 50 online solves ≥ 10 | N = 36; full 0.93 s, online 0.28 ms; ratio 3.3e3. Pass. Offline 226 s. Machine: Intel Xeon @ 2.30 GHz, 4 CPUs, Linux; OpenBLAS (SciPy wheel) at its default of 4 threads, no thread variables set. Other machines and operating systems were not measured |

R5a in detail: the 16 singular values at or above 1.9e-4 of the largest agree with
pyMOR's to within 6.3e-10. The four at 3.2e-6 to 6.0e-6 of the largest differ by
9.1e-7 to 5.1e-6. pyMOR computes the POD from the X Gram matrix of the
snapshots (the method of snapshots). Its rounding moves a singular value σ_i by
about ε (σ₁/σ_i)² relative, which is 2e-6 at σ_i = 1e-5 σ₁. Until 2026-12-16 the
product used the same method. It now uses the QR described under Inputs, and the
differences are unchanged at the precision quoted here, so they are pyMOR's
rounding. The registered
criterion is not asserted. The test prints it and, post hoc, asserts the values at
or above 1e-4 of the largest within 1e-8.

R1 with `OPENPHYSICS_REDUCED_BASIS_FULL=1`: the largest test error of the greedy
basis falls from 8.4e-1 at N = 1 through 5.2e-2 (N = 9), 8.9e-4 (N = 14) and
5.3e-5 (N = 16) to 3.8e-7 at N = 20. POD of the same 500 training solutions gives
7.0e-1, 2.8e-2, 1.2e-3, 2.0e-5 and 1.3e-7 at the same sizes. The greedy stops at
N = 20 on the 32 × 32, 64 × 64 and 128 × 128 meshes alike. R2 checked 3,998
(table, N) points: the effectivity lies between 1.05 and 0.95 times γ/α. Offline time
was 0.53 s on the 64 × 64 mesh.

The stored pyMOR record is
`tests/galerkin/reference_values/pymor/thermal_block_reduced_basis.json`. Its
generator ran pyMOR in a separate environment and is kept in a private research
repository. pyMOR's greedy stops on an absolute estimate, so the generator maps the
relative tolerance 1e-5 to atol = 1e-5 × min ‖T_h‖_X over the training set. That is
sufficient for every relative bound to be at most 1e-5; the record lists it under
`not_matched`.

## Limits

- Discretization error is not part of the bound: the reduced model approximates
  the P1 solution on the given mesh. The thermal pages, such as
  [steady 2D heat](thermal_steady2d.md) and [steady 3D heat](thermal3d.md), cover
  the accuracy of that solution.
- The bound holds within the parameter bounds; values outside them are refused.
  Training tables should cover the range that later solves will use. Outside the
  training set the greedy promises nothing, only the bound.
- The offline stage solves directly (SciPy SuperLU), once per basis column (greedy)
  or once per training table (POD). For 3D meshes this sets the offline cost.
- Verified on Linux only. macOS and Windows have not been run.
