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
bit-identical. A `move_limit` at or below `relative_tolerance` is refused: every update would then count as converged.

`converged` says that the last update was small, not that the design is optimal: updates can be small far from an optimum.
Read `optimality_residual` for that, or stop on it with `optimality_tolerance` (both below).

**Update method.** `method="oc"` (the default) is the optimality-criteria rule above. `method="mma"` uses
Svanberg's method of moving asymptotes instead:
- asymptotes start 0.2 from x, then move apart by 1.2 where a variable keeps its direction and together by
  0.7 where it reverses;
- `move_limit` bounds each step;
- the multiplier makes the filtered volume equal the target, as for OC;
- the objective gradient goes in over its largest entry at the first design, because the method adds an absolute
  regularization (1e-5) to it. The design therefore does not depend on the units, the load or the size of the part.

Every update also records the optimality residual: the largest violation of the first-order (KKT)
conditions of minimum compliance under the volume equality and 0 ≤ x ≤ 1, over max |dC/dx|.
`optimality_tolerance` (> 0, default None) also stops the run, with reason `optimal`, once the residual
is at or below it. See [moving asymptotes](#moving-asymptotes-third-registration).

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
- `optimality_residual`, the optimality residual of the start and every update;
- `iteration_count` and `reason` (one of `STOP_REASONS`: `converged`, `optimal`, `iteration_limit`).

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
  marked slow. Q8 took about 30 min, against the registered 15 min; after the speedups of the
  [second registration](#convergence-and-time-second-registration) it takes 6.1 min.
- `test_crosscheck_skfem_topology_optimization3d.py` runs Q4.
- The scikit-fem generator is
  `tests/galerkin/reference_values/scikit-fem/generate_topology_optimization3d.py`.

## Convergence and time (second registration)

A second registration (2026-12-21) addressed Q6c, Q8 and the Q8 test time without changing the first
registration's criteria or verdicts above.

**What it found.** The cantilever was not oscillating. A few gray elements drift slowly and monotonically,
and the compliance keeps falling (1,104.56 J at update 300, 1,102.66 J at convergence). The optimality-criteria
rule as registered converges once `iteration_limit` allows about 480 updates. Smaller move limits, damping,
per-element move limits, continuation of p and an MMA prototype were measured and not adopted: none
converged on both meshes within 300 updates.

**What changed.** The update is faster and gives the same results to rounding. The public interface is
unchanged.
- The state solve factors the symmetric positive definite reduced stiffness with SuperLU's minimum-degree
  ordering of AᵀA + A in symmetric mode, instead of COLAMD. On 48 × 16 × 8 this is about 3× faster to
  factor, with 40% fewer factor nonzeros.
  Since 2026-12-24 the 3D state solve of all but small and slender meshes uses the Cholesky factor of
  [3D elasticity](elasticity3d.md#factor-ordering), whose order is made once for a run: on 48 × 16 × 8 with the machine's other
  cores busy one update took 0.135 of the time of the previous path (R1′), with 0.141 of its multiplications (R1a), and R2's
  compliance after 300 updates differs by 7.0e-14. The table below is of the first change.
- The optimality-criteria bisection uses the filtered volume as the linear function it is,
  V(H x) = (Hᵀ w) · x, instead of one filter product per trial multiplier.
- The 2D function shares this code and gets the same changes.

| id | what | threshold | measured | verdict |
|---|---|---|---|---|
| R1 | One update on 48 × 16 × 8 at the uniform design (solve, sensitivity, OC), mean of 10; a lab measurement on the registered machine since Amendment A1, because an absolute time depends on the runner | ≤ 1.5 s | 1.21 s (3.75 s before) | met |
| R1′ | Amendment A1, checked in CI: one update on 48 × 16 × 8, new path against the previous path in the same process, alternating three times each | median ratio ≤ 0.5 | 0.305–0.312 (0.283–0.321 with four copies running at once) | met |
| R1a | Registered 2026-12-23 before any count, beside R1′ and free of the machine's load: the multiplications of one factorization on R1′'s problem, new path over previous | ≤ 0.5 | 0.357 (5.01e9 against 1.41e10) | met |
| R1b | Registered with R1a: products with the density filter in one update | fewer than the previous path; ≤ 3 | 4 against 56 | fewer: met; **≤ 3 registered, not met** |
| R1c | Registered with R1a: both counts twice in one process | equal | equal | met |
| R2 | Against the previous path, re-implemented in the test: Q6 after 300 updates; the 2D half MBB beam 60 × 20 | compliance ≤ 1e-9, design ≤ 1e-6, same update count | 3D 3.8e-13, 2.9e-9, 300 and 300; 2D 1.6e-12, 1.3e-9, both converged at 244 | met |
| R3 | The first registration's tests, 3D and 2D, with the new code | all pass | all pass; printed values unchanged to their digits except Q1 (1.1e-7 → 2.3e-8) | met |
| R4 | The original Q8 slow test | ≤ 15 min | 6.1 min | met |
| R5 | Q6 with `iteration_limit=600` on 24 × 8 × 4 and 48 × 16 × 8: converged, volume ≤ 1e-6, compliance never rises by more than 1e-9 | converged | converged at 479 (1,102.66 J) and 473 (1,215.40 J); volume within 1e-6 and no rise at every iterate | met |
| R6 | The two converged designs of R5 (r = 0.15 m) | compliance ≤ 5e-2; mean cube-density difference ≤ 0.10 | fine/coarse − 1 = +1.02e-1; 0.062 | **compliance part registered, not met**; density met |
| R7 | The same refinement at r = 0.3 m (2.4 coarse cells across r), `iteration_limit=1500`; a lab measurement | both converge; compliance ≤ 5e-2; density ≤ 0.10 | 24 × 8 × 4 converged at 753 (2,108.19 J); 48 × 16 × 8 not converged within 1,500 (smallest change 0.0150, last 0.0287; 2,259.75 J); fine/coarse − 1 = +7.19e-2; density 0.195 | **registered, not met** |
| R8 | Q6 twice in one process with the new code | bit-identical | identical | met |
| R9 | Relative KKT residual at the R5 designs (max, rms), recorded without a threshold | — | 24 × 8 × 4: 3.5e-2, 9.6e-3; 48 × 16 × 8: 2.3e-2, 6.1e-3 | recorded |

R6's gap remains with both meshes converged, so it is mesh dependence: at r = 0.15 m the coarse mesh has only 1.2 cells across the filter radius. R7 repeats the comparison at a radius the coarse mesh resolves. There the fine mesh did not converge within 1,500 updates (36.6 min), so R7 does not settle whether the gap closes with a resolved radius.

R2 and R8 also passed under `OPENBLAS_CORETYPE=Haswell` (R2 3D 2.9e-13), besides the machine's default
kernel. Fault injections:
- **F1:** the bisection weighted by area instead of `volume_gradient`. Caught by Q6a on the graded box.
- **F2:** a stale displacement in the sensitivity. Caught by Q6 and Q9 and by the 2D T1–T3 and T7–T11, but
  not by Q1 as registered: each Q1 evaluation is a fresh problem, so nothing is stale there.
- **F3:** OC damping 0.3 instead of 1/2. Caught by R2.
- **F4:** the full matrix factorized instead of the free block. Caught by Q4 and R2.
- **F5 (Amendment A1):** the state solve back on SuperLU's default COLAMD ordering. Caught by R1′ (ratio 0.806) and by
  R1a (1.000).
- **F6 (with R1b):** the volume bisection back on filter products. Caught by R1b (56 products).

R1b's bound of 3 was registered too low: an update takes one product for the filtered density, one for the sensitivity and two to
compare the volumes of the two last designs of the bisection.

`tests/galerkin/test_topology_optimization3d_convergence.py` runs R1′, R1a–R1c, R2 and R8, and R5, R6 and R9 marked
slow (9.8 min; R1′, R2 and R8 take 41 s).

## Moving asymptotes (third registration)

A third registration (2026-12-21, amended to 3D only) added `method="mma"`, the optimality residual and
`optimality_tolerance`. OC stays the default, and its results are bit-identical to before. The independent
references are:
- the published optimum of Svanberg's (1987) five-variable cantilever;
- stored values of NLopt 2.11.0's LD_MMA, run in its own environment (its compiled library is
  LGPL-2.1-or-later, so it is not installed here);
- the closed-form optimum of the convex bar.

| id | what | threshold | measured | verdict |
|---|---|---|---|---|
| M1 | Svanberg's cantilever with galerkin's MMA | f within 5e-4 of 1.340; x within 1e-3 of NLopt; constraint ≤ 1e-8 | f = 1.339956; x 3.1e-6; g = 0 | met |
| M2 | The convex bar (Q3's setup, p = 1) with MMA | within 1e-2 of C* on 20 × 5 × 5 and 40 × 10 × 10, finer no worse; above C_LB; converged; vs NLopt C ≤ 1e-3, profile ≤ 2e-2 | 1.6e-5 and 4.6e-6; held; 57 and 35 updates; 1.1e-5, 2.0e-3 | met |
| M3 | Q6 cantilever 24 × 8 × 4 with MMA, cap 600 | converged; volume ≤ 1e-6; rise ≤ 1e-3; KKT ≤ 5e-3; C ≤ 1,102.66 J (1 + 1e-3) | 285 updates; 6.7e-16; 3.0e-5; 3.8e-3; 1,092.82 J | met |
| M4 | The same on 48 × 16 × 8, cap 600 | converged by the design change; with `optimality_tolerance=5e-3`, stops `optimal`; volume, rise | not converged (smallest change 0.021, KKT 1.9e-3 at 600); `optimal` after 98 updates (1,214.79 J); held | **design-change part registered, not met**; the rest met |
| M5 | M3's design against M4's `optimal` design (r = 0.15 m) | compliance ≤ 5e-2; density ≤ 0.10 | +1.12e-1; 0.077 | **compliance part registered, not met**; density met |
| M6 | r = 0.3 m, both meshes, cap 1,500, also with `optimality_tolerance=5e-3`; a lab measurement | each rule converges; compliance ≤ 5e-2; density ≤ 0.10 | converged by the design change at 344 and 783 updates, and `optimal` at 216 and 593; fine/coarse − 1 = +1.26e-1 (both rules); density 0.392 and 0.391 | convergence met; **compliance and density parts registered, not met** |
| M7 | M3 against NLopt on the nonconvex Q6 (informative) | compliance within 3e-2 | 1.02e-2 (1,092.82 against 1,081.81 J) | met |
| M8 | `method="oc"` against the default and the previous loop, 3D and 2D | bit-identical | identical | met |
| M9 | The KKT residual: small at the convex bar optimum, large at the start, equal to an independent re-implementation | ≤ 5e-3; ≥ 0.5; 1e-12 | bar at M2's stop (design change ≤ 1e-3) 20 × 5 × 5 1.46e-2, 40 × 10 × 10 1.88e-2; start 0.84; equal | **registered, not met on both bars**; the rest met. With the stop at 3e-4, the 20 × 5 × 5 bar reaches 4.1e-3 after 346 updates |
| M10 | MMA twice in one process | bit-identical | identical | met |
| M11 | Refusals: other methods, text, tolerance ≤ 0 | refused by name | refused | met |
| M12 | One MMA update against one OC update on 48 × 16 × 8, same process | median ratio ≤ 1.3 | 1.10 | met |

**Units (fourth registration, 2026-12-23).** The regularization used to be added to dC/dx in joules. Where the gradient
is smaller than 1e-5 J, it decided the update: a 2 × 1 × 0.5 mm cantilever under 1 MPa, or the same in metres under
1 Pa, came back after one update as `converged` with the uniform start as its design. Now the same 8 × 4 × 2 cantilever
from 1 µm to 1 km and from 1 Pa to 1 MPa gives the same design within 1.5e-11 (registered ≤ 1e-9). `method="oc"` never
had this dependence and is bit-identical to before.

The rows above were measured again with this change. Before it:

| id | before | now |
|---|---|---|
| M2 | 6.8e-6 and 4.5e-6; 144 and 32 updates; vs NLopt 1.2e-6, 3.4e-4 | 1.6e-5 and 4.6e-6; 57 and 35; 1.1e-5, 2.0e-3 |
| M3 | 282 updates, largest rise 8.9e-7, KKT 6.5e-4, 1,092.82 J | 285, 3.0e-5, 3.8e-3, 1,092.82 J |
| M6 | 334 and 785 updates; `optimal` at 202 and 596 | 344 and 783; `optimal` at 216 and 593; the ratio and the densities unchanged |
| M9, bars | 3.0e-3 (threshold held) and 8.8e-3 | 1.46e-2 and 1.88e-2 |

M9's threshold on the 20 × 5 × 5 bar held before only by the path taken: with the earlier code, the load times 1.001
ended at 7.0e-3 and the load times 1.1 at 2.4e-2. Now the load does not change the end value. A stricter stop, 3e-4
instead of 1e-3, brings it to 4.1e-3, and 1e-4 to 3.7e-4 (2,481 updates). The threshold is unchanged.

The R6 gap is mesh dependence, not the optimizer. Converged, the fine designs of MMA, OC and NLopt agree in
compliance: MMA 1,213.84 J, OC 1,215.40 J, and NLopt 1,214.19 J, a post hoc reference measured after the
registration. The coarse mesh resolves r = 0.15 m with only 1.2 cells. On the fine mesh the design change
stays above 1e-2 while the KKT residual is already 2e-3, so `optimality_tolerance` is the better stop there.

**M9 stops on a small step, not at the optimum** (measured after the results, with the unit-free update). Both bars stop because
one update changed the design by at most 1e-3, while the residual was still falling: the 20 × 5 × 5 bar after 57 updates and the 40 × 10 × 10 bar after 35. Run on, the
residual first goes below 5e-3 at update 65 and at update 92. It does not fall steadily: it jumps above 0.1 again and again and recovers; what
starts the jumps was not isolated. The compliance at the stop is already within 1.6e-5 and 4.6e-6 of the optimum. With `optimality_tolerance=5e-3`, registered
on two other meshes before their first run, the bar stops `optimal` after 76 updates (28 × 7 × 7, residual 4.6e-3) and 86 (32 × 8 × 8, 4.1e-3); before
the unit-free update it was 85 and 64.

Fault injections, each caught:
- **G1**, the asymptote factors swapped: caught by M1, M3 and the `optimal` stop test.
- **G2**, the lower-asymptote term dropped: caught by M1.
- **G3**, the bisection on equal weights: caught by M3's volume check.
- **G4**, every variable treated as free in the residual: caught by M2 and M9.
- **G5**, OC routed through MMA: caught by M8.

`tests/galerkin/test_topology_optimization_mma.py` runs M1–M3 and M8–M12, with the 40 × 10 × 10 bar and M4
and M5 marked slow. It asserts M9's bar with the stop at 3e-4, and the units check.
`test_crosscheck_nlopt_topology_mma.py` reads the stored NLopt values. The generator is
`tests/galerkin/reference_values/nlopt/generate_mma_references.py`.

## Limitations

- **Supports.** A part of the mesh that meets the rest only along a line or at a point, and that no support holds, is refused before the first solve.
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
- **Convergence.** The optimality-criteria update with a fixed move limit converges slowly: a few gray
  elements drift for hundreds of updates while the compliance has nearly settled (Q6c not met at 300
  updates; about 480 needed). Give `iteration_limit` about 600 for 3D, and judge convergence on
  `compliance` as well.
- **Cost.** An update factorizes the stiffness with a sparse direct solve: about 1.2 s per update on
  36,864 tetrahedra. From 5,000 free unknowns on, an update first tries the last factor as the preconditioner of a few
  conjugate-gradient iterations, to a relative error of 1e-12 in energy, and factorizes anew only when these do not
  converge (post hoc: 44 factors for 99 solves on 48 × 16 × 8 with MMA). There is no iterative solver for large meshes.
- **Local optima and mesh dependence.** For p > 1 the results are local optima of a nonconvex problem. They
  depend on the filter radius, the move limit, the start and the mesh: with r = 0.15 m the converged
  24 × 8 × 4 and 48 × 16 × 8 designs differ in compliance by 10%.
- **Interfaces.** NumPy only: no JAX or PyTorch inputs. MMA has one constraint (the volume) and no GCMMA inner
  loop; the 2D function has OC only. As a document: [`mechanics.topology3d`](../simcase/mechanics_topology3d.md).
- **Platforms.** Not verified on macOS or Windows.
