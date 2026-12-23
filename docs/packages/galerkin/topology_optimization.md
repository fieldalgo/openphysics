# Topology optimization in 2D: minimum compliance

**English** | [한국어](../../locales/ko/pages/packages/galerkin/topology_optimization.md)

New here? Start with the guided example: [First layout optimization: a stiff cantilever](topology_optimization_tutorial.md).

[galerkin overview](overview.md)

`galerkin.topology_optimization` finds where to put material in a plane elastic body so that it is as stiff
as possible for its loads with a given amount of material: density-based topology optimization with the
SIMP stiffness law, a density filter of fixed physical radius and the optimality-criteria update. It is an
engine tool on top of galerkin's P1 plane elasticity, not new physics. NumPy values only; numpy and scipy are
the only dependencies.

```python
from galerkin.mesh import rectangle_mesh
from galerkin.topology_optimization import optimize_compliance

mesh = rectangle_mesh(2.0, 1.0, 80, 40)                        # a cantilever, clamped on the left
r = optimize_compliance(mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="stress",
                        prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0},
                        traction={"right": (0.0, -1e6)}, volume_fraction=0.4, filter_radius=0.05)
r.filtered_density          # (T,) material density per triangle, 0 = void, 1 = solid
r.compliance_per_depth      # (n+1,) J/m: the start and every update; r.reason, r.iteration_count
```

## Contract

**Design and density.** One design variable x_e in [0, 1] per triangle. The physical density is the
filtered design rho_i = sum_j w_ij A_j x_j / sum_j w_ij A_j with cone weights w_ij = max(0, r − |c_i − c_j|),
c the triangle centroids, A their areas and r = `filter_radius` in metres. The radius is a physical length,
so refining the mesh does not change the length scale of the design. A radius below the smallest centroid
distance filters nothing.

**Stiffness law.** E(rho) = E_min + rho^p (E_0 − E_min) with E_0 = `youngs_modulus`, E_min =
`minimum_stiffness_ratio` · E_0 (default 1e-9) and p = `penalization_exponent` (default 3; p = 1 is the
convex variable-thickness sheet problem). `poisson_ratio` is the same everywhere. The material is one solid:
region tables are refused.

**State and objective.** The plane-stress or plane-strain P1 problem of
[`solve_elasticity`](elasticity2d.md), with the same `body_force_density` (N/m³) and `traction` (Pa) inputs and
the same strain matrices, constitutive law and consistent loads. `prescribed_displacement` takes the same
node or edge-tag keys but every value must be zero (supports, not imposed motion). The objective is the
compliance C = F · u, the work of the loads, in J per metre of depth. Its derivative is self-adjoint:
dC/drho_e = −E′(rho_e) u_eᵀ k_e u_e with k_e the unit-modulus element matrix, chained through the filter.

**Optimization.** `optimize_compliance` keeps the area-weighted mean of rho at `volume_fraction` and starts
from x = `volume_fraction` everywhere. Each update is the optimality-criteria step
x_new = clip(x (max(−dC/dx, 0) / (lambda dV/dx))^(1/2), x − m, x + m) within [0, 1], m = `move_limit`
(default 0.2), with lambda found by bisection so that the filtered volume equals the target to rounding. The
run stops when the largest design change of an update is at most `relative_tolerance` (default 1e-2), or after
`iteration_limit` updates (default 200); `reason` says which. Each update is one sparse direct solve
(SciPy SuperLU on the free displacements) and the bisection; nothing is random, and two runs give
bit-identical results. A `move_limit` at or below `relative_tolerance` is refused: every update would then count as converged.

**For other optimizers.** `evaluate_compliance(..., design_density=x, filter_radius=...)` returns the
compliance, dC/dx through the filter (`compliance_sensitivity_per_depth`, J/m), the filtered density, its
volume fraction and the displacement for one design, to drive another update rule (MMA, a gradient method).

**Results.** `TopologyOptimizationResult`: `design_density` (x), `filtered_density` (rho), `displacement` (N, 2)
in m of the final design, the histories `compliance_per_depth` and `volume_fraction` (the start and every
update), `relative_update` (the largest design change of each update), `optimality_residual`
(the relative first-order residual of the start and every update, as in
[3D](topology_optimization3d.md); it does not stop the run), `iteration_count` and `reason` (one of
`STOP_REASONS`). Quantities are per metre of out-of-plane depth.

## Validation

The criteria were registered with their thresholds before the engine existed (a private research record
holds the registration, the judge script and its first run). Every criterion is a number.

| id | what | threshold | measured | verdict |
|---|---|---|---|---|
| T1 | A strip 2 m × 0.5 m clamped on the left under a uniform axial body force, ν = 0, p = 1: every iterate is above the discrete lower bound C_LB(V) = (b H L²/2)² / (E_0 V + E_min (L H − V)), which the kinematic field ε₀ x eₓ gives for any design of volume V | C ≥ C_LB (1 − 1e-12) | min C/C_LB − 1 = 6.5e-6 … 2.8e-5 | met |
| T2 | Its optimum rho*(x) = 2 f (1 − x/L), C* = b² H L³ / (4 E_0 f) = 12.5 J/m (exact for the 2D continuum: the stress b (L − x) is admissible for every design and the strain of rho* is uniform); r = 2h, meshes h = 0.05, 0.025, 0.0125 | abs(C/C* − 1) ≤ 1e-2, finest ≤ coarsest | 2.8e-5, 1.9e-5, 6.5e-6 | met |
| T3 | The same, density against rho* | relative L1 ≤ 5e-2 at h = 0.0125 | 1.2e-4 | met |
| T4 | dC/dx against central differences (step 1e-6) on 12 triangles of a random design; dV/dx likewise | ≤ 1e-6; ≤ 1e-10 | 1.6e-4; 1.7e-7 | **registered, not met** |
| T5 | Against galerkin's existing derivative path: `solve_elasticity` with one region per triangle and a JAX region table of moduli, `jax.grad` of F · u | C ≤ 1e-12; dC/drho ≤ 1e-8 | 5.7e-12; 1.9e-11 | **compliance part registered, not met**; sensitivity met |
| T6 | Against scikit-fem 12.0.2 (BSD-3-Clause) stored values written before the engine: its own P1 assembly and element energies, fixed density field | C ≤ 1e-10; dC/drho ≤ 1e-9 | 5.1e-12; 1.6e-11 | met |
| T7 | Half MBB beam 3 m × 1 m (meshes 60 × 20 and 120 × 40, p = 3, f = 0.5, r = 0.08 m): compliance never rises by more than 1e-9 relative between iterates | every iterate | largest change −3.6e-6 (no rise) | met |
| T8 | The same: volume constraint | abs(V − f) ≤ 1e-6 | ≤ 1.1e-16 | met |
| T9 | The same: converges to a design change ≤ 1e-2 within 300 updates | both meshes | 60 × 20: 244 updates; 120 × 40: not converged at 300 | **registered, not met** (fine mesh) |
| T10 | Mesh independence with r fixed at 0.08 m: compliance and density of the two meshes | ≤ 5e-2; mean abs density difference ≤ 0.10 | 1.24e-2; 0.031 | met |
| T11 | Determinism: two runs in one process and one in a new process | bit-identical | identical | met |

Post hoc findings (after the first run; verdicts unchanged): the central-difference error of T4 falls as
1/step from step 1e-7 to 1e-3 (8.1e-4 to 1.3e-7) and rises again at 1e-2 (truncation); the exactly linear
volume shows the same 1/step rounding. The registered step 1e-6 lies where rounding dominates, while two
independent derivatives (T5, T6) agree with the analytic sensitivity to 2e-11. The tests check the
sensitivity at step 1e-3 and the volume slope at step 0.5 as post hoc checks. The T5 compliance difference
(5.7e-12) is of the same size as the agreement with scikit-fem (5.1e-12); the tests hold it to 1e-10, a post hoc
bound. Measured on Linux x86_64, Python 3.12, NumPy 2.5.4, SciPy 1.18.1, JAX 0.12.0.1 (2026-12-16).

`tests/galerkin/test_topology_optimization.py` runs T1–T3 on all three meshes, T7–T9 and T11 (in-process) on
the 60 × 20 MBB beam, T5 on a 15 × 5 beam (the registered 60 × 20 case takes about 90 s with JAX) and the post
hoc T4 checks; `test_crosscheck_skfem_topology_optimization.py` runs T6. T10 and the 120 × 40 runs (about 31 s)
are not in the test suite.

## Limitations

- Plane elasticity, P1 triangles, one isotropic solid material and void; minimum compliance with one volume
  constraint only (no stress, displacement or frequency objectives, no multiple load cases, no passive
  regions that are kept solid or void).
- Zero prescribed displacements only; loads do not depend on the design (no self-weight scaling with rho).
- The density filter blurs boundaries over about r: designs keep gray (intermediate) densities, measured
  grayness 4 · mean(rho (1 − rho)) = 0.28 on the MBB beam. There is no projection (Heaviside) step and no
  continuation of p; a crisp 0/1 design needs post-processing (thresholding) that changes its compliance.
- The optimality-criteria update with a fixed move limit can stop changing the compliance while the design
  still oscillates in gray regions (T9 not met on the 120 × 40 beam); raise `iteration_limit` or loosen
  `relative_tolerance`, and judge convergence on `compliance_per_depth` as well.
- Each update factorizes the stiffness anew: a 120 × 40 beam (9600 triangles) takes about 0.1 s per update.
- Results are local optima of a nonconvex problem for p > 1; they depend on the filter radius, the move
  limit and the start.
- NumPy only: no JAX or PyTorch inputs. JSON documents:
  [`mechanics.topology2d`](../simcase/mechanics_topology2d.md) (`optimize_compliance` only).
- Not verified on macOS or Windows.
