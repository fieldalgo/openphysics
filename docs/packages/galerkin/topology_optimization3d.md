# Topology optimization in 3D: minimum compliance

**English** | [한국어](../../locales/ko/pages/packages/galerkin/topology_optimization3d.md)

[galerkin overview](overview.md)

`galerkin.topology_optimization3d` finds where to put material in a solid so that it is as stiff as possible
for its loads with a given amount of material. It uses the method of the
[2D tool](topology_optimization.md) on P1 tetrahedra: density-based topology optimization with the SIMP
stiffness law, a density filter of fixed physical radius and the optimality-criteria update. It is an engine
tool on top of galerkin's P1-tetrahedron elasticity, not new physics. It takes NumPy values only, and numpy
and scipy are its only dependencies.

```python
from galerkin.mesh3d import box_mesh
from galerkin.topology_optimization3d import optimize_compliance_3d

mesh = box_mesh(3.0, 1.0, 0.5, 24, 8, 4)                       # a cantilever, clamped on x = 0
clamp = {(int(n), k): 0.0 for n in mesh.boundary["x0"] for k in range(3)}
r = optimize_compliance_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=clamp,
                           traction={"x1": (0.0, -1e6, 0.0)}, volume_fraction=0.3, filter_radius=0.15)
r.filtered_density          # (T,) material density per tetrahedron, 0 = void, 1 = solid
r.compliance                # (n+1,) J: the start and every update; r.reason, r.iteration_count
```

## Contract

**Design and density.** There is one design variable x_e in [0, 1] per tetrahedron. The physical density is
the filtered design rho_i = sum_j w_ij V_j x_j / sum_j w_ij V_j. The cone weights are
w_ij = max(0, r − |c_i − c_j|), where c are the tetrahedron centroids, V their volumes and r =
`filter_radius` in metres. A radius below the smallest centroid distance filters nothing.

**Stiffness law.** E(rho) = E_min + rho^p (E_0 − E_min), with:
- E_0 = `youngs_modulus`;
- E_min = `minimum_stiffness_ratio` · E_0 (default 1e-9);
- p = `penalization_exponent` (default 3).

`poisson_ratio` is the same everywhere. The material is one solid; region tables are refused.

**State and objective.** The state is the P1-tetrahedron problem of
[`solve_elasticity_3d`](elasticity3d.md), with its element stiffness and consistent loads.
- `body_force_density` is a constant Cartesian vector in N/m³.
- `traction` maps exterior face tags to constant Cartesian vectors in Pa. Callables are refused.
- `prescribed_displacement` takes `{(node, component): 0.0}` with components 0, 1, 2. It must hold every rigid
  mode, and every value must be zero (supports, not imposed motion).

The objective is the compliance C = F · u, the work of the loads, in J. Its derivative is self-adjoint:
dC/drho_e = −E′(rho_e) u_eᵀ k_e u_e, where k_e is the unit-modulus element matrix, chained through the filter.

**Optimization.** `optimize_compliance_3d` keeps the volume-weighted mean of rho at `volume_fraction`. It
starts from x = `volume_fraction` everywhere and updates with the optimality-criteria rule of the 2D function
(move limit `move_limit`, bisection on the multiplier so that the filtered volume equals the target to
rounding). It stops when the largest design change of an update is at most `relative_tolerance` (default
1e-2), or after `iteration_limit` updates (default 200); `reason` says which. Each update is one sparse direct
solve (SciPy SuperLU on the free displacements) and the bisection. Nothing is random, so runs are
bit-identical.

**For other optimizers.** `evaluate_compliance_3d(..., design_density=x, filter_radius=...)` returns, for one
design:
- the compliance (J);
- dC/dx through the filter (`compliance_sensitivity`, J);
- the filtered density and its volume fraction;
- the displacement (N, 3) in m.

**Results.** `TopologyOptimization3DResult` holds:
- `design_density` (x) and `filtered_density` (rho);
- `displacement` (N, 3) in m of the final design;
- the histories `compliance` (J) and `volume_fraction`, for the start and every update;
- `relative_update`, the largest design change of each update;
- `iteration_count` and `reason` (one of `STOP_REASONS`).

## Validation

The criteria were registered with their thresholds before the engine existed. A private research record
holds the registration and the results. Every criterion is a number. "Kuhn box" means
`galerkin.mesh3d.box_mesh` (6 tetrahedra per cube).

| id | what | threshold | measured | verdict |
|---|---|---|---|---|
| Q1 | dC/dx against central differences (step 1e-3) on 12 tetrahedra of a random design, 3D cantilever 24 × 8 × 4, r = 0.15 m | ≤ 1e-6 of the largest | 1.1e-7 | met |
| Q1 | dV/dx against the exactly linear slope (step 0.5), on the same box | ≤ 1e-12 relative | 8.3e-13 | met |
| Q1 | The same on the box with graded node spacing (tetrahedron volumes differ by a factor above 3) | ≤ 1e-12 relative | 5.7e-12 | **registered, not met** |
| Q2 | Bar 2 × 0.5 × 0.5 m clamped on x0, axial body force, ν = 0, p = 1: every iterate above C_LB(V) = (b A L²/2)² / (E_0 V + E_min (L A − V)) | C ≥ C_LB (1 − 1e-12) | held at every iterate on both boxes | met |
| Q3 | Its optimum rho*(x) = 2 f (1 − x/L), C* = b² A L³ / (4 E_0 f), f = 0.5, r = 2h; Kuhn boxes 20 × 5 × 5 and 40 × 10 × 10 | abs(C/C* − 1) ≤ 1e-2, finest ≤ coarsest; L1 density ≤ 5e-2 (finest) | 5.1e-5, 1.9e-5; 9.9e-4 | met |
| Q4 | Against scikit-fem 12.0.2 (BSD-3-Clause) stored values: its own P1-tetrahedron assembly, facet load and element energies, fixed density field, 24 × 8 × 4 | C ≤ 1e-10; dC/drho ≤ 1e-9 | 1.2e-12; 2.7e-12 | met |
| Q5 | Against `solve_elasticity_3d` with one region per tetrahedron (24 × 8 × 4); and `jax.grad` of F · u through it with a JAX region table (6 × 2 × 2) | C ≤ 1e-10; dC/drho ≤ 1e-8 | 7.2e-14; 2.2e-13 | met |
| Q6a | 3D cantilever 24 × 8 × 4, 3 × 1 × 0.5 m, clamped x0, traction (0, −1e6, 0) Pa on x1, f = 0.3, p = 3, r = 0.15 m: volume at every iterate (also on a graded box) | abs(V − f) ≤ 1e-6 | 6.7e-16 | met |
| Q6b | The same: compliance never rises | ≤ 1e-9 relative | largest change −8.2e-6 (no rise) | met |
| Q6c | The same: converges to a design change ≤ 1e-2 within 300 updates | 300 updates | not converged: smallest change 0.0136 (update 235), 0.0150 at 300 | **registered, not met** |
| Q6d | The same: filtered density of the top and bottom quarters minus the middle half at the clamped end | ≥ 0.2 | 0.543 (x ≤ L/8); 0.566 (x ≤ L/4) | met |
| Q7 | Slab 3 × 1 × 0.05 m, one cube through the thickness (60 × 20 × 1), ν = 0, u_z = 0 everywhere, the 2D half MBB beam's supports and load: against the 2D function times t | optimized ≤ 5e-2; uniform ≤ 1e-2 | 6.6e-3; 5.2e-4 | met |
| Q8 | Q6 on 48 × 16 × 8 against 24 × 8 × 4 (r fixed) | compliance ≤ 5e-2; mean abs cube-density difference ≤ 0.10 | 1.01e-1; 0.060; neither mesh converged within 300 updates (fine: smallest change 0.0162) | **compliance part registered, not met**; density met |
| Q9 | Q6 twice in one process and once in a new process | bit-identical | identical | met |
| Q10 | Refusals by name: nonzero supports, fractions outside (0, 1), radius ≤ 0, p < 1, text values, a design of the wrong length, a load on no free displacement, a mesh of the other dimension | refused | refused | met |

Post hoc findings, from after the first run (verdicts unchanged):
- **Graded-box volume derivative.** The difference quotient of two volume fractions near 0.6 rounds to about
  one eps. The smallest volume gradients on the graded box are about 3e-5, which puts 1e-12 relative below
  rounding. The absolute error was at most 0.99 eps, and the test holds it to 4 eps.
- **Q6d region.** The registration did not fix the region "at the clamped end". The test uses x ≤ L/8 and
  also reports x ≤ L/4.
- **Q6c and the Q7 slab.** The design change of the cantilever was still about 0.015 after 300 updates,
  while the compliance changed by 5.6e-4 relative over the last 50. The Q7 slab also stopped at its iteration
  limit, while the 2D beam converged in 262 updates.
- **Q8.** Neither mesh converged, so the compliance difference compares two unconverged designs.
- **Q4 generator order.** The scikit-fem generator was written after the engine, against the registered
  "before". It imports nothing from openphysics.

Measured on Linux x86_64, Python 3.12, NumPy 2.5.4, SciPy 1.18.1 and JAX 0.12.0.1 (2026-12-20). Q6 takes
about 24 s (0.08 s per update).

Where each criterion runs:
- `tests/galerkin/test_topology_optimization3d.py` runs Q1–Q3, Q5–Q10, with Q3 on 40 × 10 × 10 and Q8
  marked slow. Q8 takes about 30 min, against the registered 15 min.
- `test_crosscheck_skfem_topology_optimization3d.py` runs Q4.
- The scikit-fem generator is
  `tests/galerkin/reference_values/scikit-fem/generate_topology_optimization3d.py`.

## Limitations

- **Scope.**
  - P1 tetrahedra on `galerkin.Mesh3D` only: no hexahedra and no quadratic tetrahedra.
  - One isotropic solid material and void.
  - Minimum compliance with one volume constraint only: no stress, displacement or frequency objectives,
    no multiple load cases and no passive regions.
- **Loads and supports.** Zero prescribed displacements only. Loads do not depend on the design (no
  self-weight scaling with rho), and constant tractions only.
- **Gray densities.** The density filter blurs boundaries over about r, so designs keep gray densities
  (measured grayness 4 · mean(rho (1 − rho)) = 0.41 on the Q6 cantilever). There is no projection step and
  no continuation of p.
- **Convergence.** The optimality-criteria update with a fixed move limit can keep oscillating in gray
  regions while the compliance has settled (Q6c not met). Judge convergence on `compliance` as well.
- **Cost.** Each update factorizes the stiffness anew with a sparse direct solve. There is no iterative
  solver for large meshes.
- **Local optima.** For p > 1 the results are local optima of a nonconvex problem. They depend on the filter
  radius, the move limit and the start.
- **Interfaces.** NumPy only: no JAX or PyTorch inputs. No MMA (use `evaluate_compliance_3d` with another
  optimizer). As a document: [`mechanics.topology3d`](../simcase/mechanics_topology3d.md).
- **Platforms.** Not verified on macOS or Windows.
