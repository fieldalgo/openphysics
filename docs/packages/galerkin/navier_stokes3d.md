# 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/navier_stokes3d.md)

`galerkin.navier_stokes3d` solves steady incompressible Navier–Stokes flow in 3D, in SI units, on
Taylor–Hood tetrahedra: quadratic (P2) velocity and linear (P1) pressure. It is
[`galerkin.stokes3d`](stokes3d.md) with the convective term, and its solver is that of the 2D
[`galerkin.navier_stokes`](navier_stokes.md).

```text
rho (u . grad) u - div(2 mu eps(u)) + grad p = f,     div u = 0
```

```python
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes3d import solve_navier_stokes_3d

mesh = box_mesh(2.0, 1.0, 0.5, 4, 2, 1)
result = solve_navier_stokes_3d(
    mesh, mass_density=1.0, dynamic_viscosity=1e-2,
    prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},   # slip side walls
    traction={"x0": (0.02, 0.0, 0.0), "x1": (0.0, 0.0, 0.0)})
result.velocity, result.pressure, result.newton_residuals
```

A tetrahedron whose four vertices all lie on fully prescribed faces is refused, as in
[`solve_stokes_3d`](stokes3d.md); split such tetrahedra first (the tests use a centroid split).

## Inputs

`dynamic_viscosity`, `prescribed_velocity`, `traction`, `body_force_density` and `element_order` are
those of [`solve_stokes_3d`](stokes3d.md), with the same boundary handling, refusals and pressure gauge
(zero mean when every component is prescribed on the whole boundary). The remaining inputs:

| Argument | Meaning |
|---|---|
| `mass_density` | `rho` in kg/m³: a scalar `>= 0` or `{region: rho}`. `0` gives Stokes flow. |
| `initial_velocity` | `None`, which starts from the Stokes solution, or an `(N + E, 3)` array at the P2 nodes, like `NavierStokes3DResult.velocity`. An example is the solution at a lower Reynolds number. Values at prescribed components are replaced by the prescribed ones. |
| `solver` | `"direct"` (the default): sparse LU, up to 300,000 unknowns. `"gmres"`: block-preconditioned GMRES, up to 1,000,000 unknowns; needs the optional PyAMG extra (`pip install "galerkin[amg]"`), otherwise `AMGUnavailableError`. |
| `schur_complement` | With `"gmres"` only: `"lsc"` (the default when `None`) or `"pressure_mass"`. Refused with `"direct"`. |

`traction` is `sigma n`, which is the do-nothing condition of the convective form. There is no
backflow stabilization, so an outlet with inflow through it may not converge.

## Results

`NavierStokes3DResult` has the fields of `Stokes3DResult` (`velocity`, `edges`, `pressure`,
`volumetric_flow_rate`, `wall_shear_stress`, `viscous_dissipation`) and three more:

- `newton_residuals`: the normalized residuals after every nonlinear step, Picard steps first, then Newton.
- `iteration_count`: the number of those steps.
- `rounding_level`: the factor by which rounding at the absolute pressure level limited the stop at the accepted iterate (dimensionless, [pressure reference](navier_stokes.md#pressure-reference-2026-12-23)).

## Solver

The convective term is taken in the convective form `c(w; u, v) = int rho (w . grad) u . v`. The
collapsed 4×4×4 Gauss rule integrates it exactly (degree 5 on straight tetrahedra). The iteration is that
of the 2D solver:

1. Start from the Stokes solution, or from `initial_velocity`.
2. Take Picard (Oseen) steps `(A + C(u_k)) u_{k+1} + B^T p = f` until the relative velocity update is
   below `1e-2`, for at most 5 steps.
3. Take Newton steps with the exact Jacobian `A + C(u) + N(u)`, where `N(u)` has the entries
   `int rho N_a N_b du_i/dx_j`, until the normalized residual is at most `1e-10`, for at most 25 steps.

Every linear system is non-symmetric and is solved by sparse LU (COLAMD) with two refinement steps.
Systems above 300,000 unknowns are refused. If the step limit is reached, or the residual stagnates
(5 consecutive Newton steps each reducing it by less than 0.9), the solver raises
`galerkin.navier_stokes.NavierStokesConvergenceError`, whose `history` holds the residuals.

### Iterative solver (GMRES)

With `solver="gmres"` the nonlinear iteration and its stopping rule are unchanged; each linear system
`K = [[F, B^T], [B, 0]]` is solved by right-preconditioned GMRES (restart 50, so the GMRES residual is the true
residual), at most 1,000 iterations per linear system. The preconditioner is block upper triangular,
`P = [[F^, B^T], [0, -S^]]`:

- `F^-1`: one V-cycle of PyAMG smoothed aggregation on the whole velocity block (convection and the Newton part
  included), in 3 × 3 node blocks with the three translations as near-null space; every option is fixed and no
  random number is drawn, so results are reproducible bit for bit.
- `S^-1`: `"lsc"`, the scaled least-squares commutator `(B D^-1 B^T)^-1 (B D^-1 F D^-1 B^T) (B D^-1 B^T)^-1` with
  `D` the diagonal of the velocity mass (the pressure Laplacian `B D^-1 B^T` by sparse LU, vertex sized), or
  `"pressure_mass"`, the lumped pressure mass over the viscosity.

Each linear system is solved to a relative residual of `max(1e-12, min(1e-4, 1e-2 r))`, `r` the nonlinear residual
before the step (inexact Newton; `1e-8` for the Stokes start). A linear system that does not reach it within 1,000
iterations raises `NavierStokesConvergenceError`. The iterative solver is validated up to Re = 100.

The error's advice depends on the cells. When some tetrahedron's longest edge is more than 4 times its shortest,
the message says so and names `solver="direct"`, since this solver is not validated on stretched cells. Otherwise it
suggests the direct solve or raising the Reynolds number gradually through `initial_velocity`.

The normalized residual divides momentum, continuity and the pressure gauge each by its own scale, so the stop
does not depend on the units ([Residual scales](navier_stokes.md#residual-scales-2026-12-22)). For the same reason
GMRES works on the system with its continuity rows multiplied by `c = max|F_ij| / max|B_ij|`, so that its relative
residual weighs momentum and continuity rows alike in any units; the target above is relative to that weighted
residual.

## Validation

The cases, criteria and measurement definitions were registered before any code or result on 2026-12-15.
The tests are `tests/galerkin/test_navier_stokes3d.py`, with the V1 orders in
`test_navier_stokes3d_orders_manufactured.py` and `test_navier_stokes3d_orders_beltrami.py`. Errors are relative (velocity L2, velocity H1
seminorm, pressure L2), measured with a collapsed 5×5×5 rule against the closed forms; orders are base-2
logarithms of successive ratios.

| Check | Case | Gate | Measured |
|---|---|---|---|
| V1 orders, n = 2, 4, 8 | M: the 3D Stokes manufactured flow plus `rho (u . grad) u` in the forcing, rho = 1 | last pair `>= 2.8 / 1.8 / 1.8` | 3.01 / 1.94 / 2.90 |
| | M, rho = 20 | same | 3.03 / 1.94 / 2.90 |
| | B: steady Beltrami flow (the Ethier–Steinman field at t = 0, a = pi/4, d = pi/2, on [-1, 1]³, `f = mu d² u`, `p = -rho |u|²/2`), rho = 1 | same | 3.03 / 2.00 / 2.24 |
| | B, rho = 10 (Re ≈ 50) | same | 3.62 / 2.53 / 2.20 |
| V2 Re → 0 | M n = 4, extruded plane Poiseuille, square duct n = 4, rho = 0 | velocity and pressure within `1e-12` of `solve_stokes_3d` | identical (0) |
| | M n = 2, rho = 1e-2, 1e-4, 1e-6 | reported: `max |u_NS - u_S| / rho` | 7.0906e-4 at all three |
| V3 Jacobian | M n = 2, rho = 20: the Stokes state and two random states, three directions | central difference against `J delta` within `1e-10` (the residual is quadratic, so the difference is exact) | 2.5e-16 |
| V3 quadratic convergence | M n = 4, rho = 20; B n = 4, rho = 10 | every pair with `r_k <= 1e-2`, `r_k+1 >= 1e-14` has `r_k+1 <= 100 r_k²`; at most 8 Newton steps | ratios 0.60; 14.6, 16.6 |
| V3 discrimination | M n = 4, rho = 20 without `N(u)` (Oseen steps) | the pair rule must break | ratios 2.4e3 to 2.2e8 |
| V4 independent tool | scikit-fem 12.0.2 stored values (same meshes, no body force or traction data): developing duct flow, Re 50 | velocity and pressure within `1e-10` of the stored field's max | 2.6e-15 / 2.7e-15 |
| | smooth-lid cavity, Re 100, zero-mean pressure | same | 1.1e-11 / 6.8e-12 |
| V5 exact flow | plane Poiseuille extruded (box 2 × 1 × 0.5, slip side walls), rho = 1, 100 | within `1e-10` of the peak velocity and pressure drop | 2.4e-15 / 5.6e-16 |
| | square duct, n = 4, 8, rho = 1, 100 | reported: flow rate against the series and 3D Stokes | n = 8: −3.6e-4 vs series; −3.2e-7 vs Stokes at rho = 100 |
| G1 iterative, accuracy | `solver="gmres"` against `"direct"`: M n = 4, B n = 4, developing duct, lid cavity, plane Poiseuille, duct n = 4 | final residual `<= 1e-10`; velocity and pressure within `1e-7` | met: 1.7e-10 at most |
| G1 orders | M rho = 20, B rho = 10, n = 2, 4, 8 with `"gmres"` | the V1 gates; within 0.01 of the direct orders | met: within 6e-9 |
| G2 mesh independence | mean GMRES iterations per linear solve (Stokes start excluded), M rho = 20 and B rho = 10, n = 4, 8 | `it(8)/it(4) <= 1.5` | **registered, not met**: 84.8/46.0 = 1.84 (M), 67.0/40.3 = 1.66 (B) |
| G3 Reynolds number | lid cavity n = 8, Re = 1, 10, 50, 100 (continuation), `"lsc"` | `it(100)/it(1) <= 3.0` | met: 69.8/84.7 = 0.82 |
| G4 discrimination | the same ladder with `"pressure_mass"` | at Re 100, `it_lsc <= 0.5 it_pressure_mass` | **registered, not met**: 69.8 against 65.3 |
| | M n = 8 with `S^-1` replaced by the identity | the 1,000-iteration cap is reached | met: raises at 1,000 |
| G6 out of range | iteration cap lowered to 10; unknown limit | the convergence error with history; the refusal | met |
| G7 structure | refusals, two runs, no PyAMG | refused; bit-identical; `AMGUnavailableError` | met |
| V6 identities | M n = 4, rho = 20 | weak divergence `<= 1e-12` | 1.0e-16 |
| | smooth-lid cavity (Re 100) | `v^T C(w) v = -1/2 int rho (div w) |v|²` for `v` zero on the boundary, within `1e-12` | 5.6e-18 |

The scikit-fem values (`tests/galerkin/test_crosscheck_skfem_navier_stokes3d.py`) come from an independent
assembly with scikit-fem's own forms, Picard then Newton to a normalized residual of about 1e-16, stored before this
solver existed. Its author also wrote this solver, so the comparison is blind by order, not by person. The cavity
difference sits above the rounding floor (2.8e-15) because this solver stops at a residual of 1.7e-12, one Newton
step before the stored solve.

The GMRES rows are in `test_navier_stokes3d_krylov.py`, `_krylov_mesh.py`, `_krylov_reynolds.py`,
`_krylov_pressure_mass.py`, `_krylov_orders.py` and `_krylov_orders_beltrami.py`. The two unmet gates are reported there without being
asserted. A post hoc diagnosis, not part of the registered checks: with the velocity block solved exactly, the
manufactured counts are 18.8 at n = 4 and 24.8 at n = 8 (1.32), so the single smoothed-aggregation V-cycle on the
P2 velocity block causes most of the growth. In this Reynolds range the pressure-mass approximation did not
degrade (69 iterations at Re 1, 65 at Re 100), so LSC showed no advantage. The direct solver's results are
unchanged by the `solver` option (identical bytes on six cases).

The tests also check the refusals (P1–P1, negative or text density, wrong `initial_velocity`, more than
300,000 unknowns, net flux through an enclosed boundary, locked tetrahedra), the convergence error with
its history, a restart from a converged velocity, and the read-only result.

The square duct is report-only: its discrete cross-section flow is not exactly unidirectional, so the
convective term is not zero. Its flow rate moves by 3.2e-7 relative at rho = 100 on n = 8.

## Velocity-block variants tried after the single V-cycle

The single smoothed-aggregation V-cycle on the P2 velocity block let the GMRES iteration counts grow with the mesh
(G2 above). Two stronger velocity blocks were then registered and tried, with flexible GMRES outside. Both stay
internal test hooks (`galerkin._navier_stokes3d_krylov.INJECT["method"]`) because neither met the registered
mesh-independence gate; `solver="gmres"` keeps the single V-cycle, bit for bit.

- **Inner GMRES** (`"inner"`): `F^-1` by right-preconditioned GMRES on `F` (the same V-cycle as preconditioner) to a
  relative residual of `1e-2` or 30 iterations. The first registration named SciPy's `gmres` for this inner solve;
  its tolerance bounds the left-preconditioned residual, not the stated relative residual. That was corrected
  before any verdict, after a disclosed debug run, and the SciPy form is kept as a reported row.
- **P2 → P1 two-level** (`"p_multigrid"`): two block Gauss-Seidel sweeps, the coarse correction on the P1 vertex
  velocities (P2 interpolation `P`, one V-cycle on `P^T F P`), two sweeps back. Tried after the inner variant missed
  the gate, with the same criteria.

The measure: outer iterations to solve the first Newton system (at the direct Stokes solution) to `1e-6`.

| Check | Gate | Inner GMRES | P2 → P1 two-level |
|---|---|---|---|
| K2' it(8)/it(4) | `<= 1.3`, manufactured and Beltrami | **not met**: 84/29 = 2.90, 55/29 = 1.90 | **not met**: 30/23 = 1.304, 35/32 = 1.09 |
| K2' it(16)/it(8) (switch row) | `<= 1.2` | not run | **not met**: 49/30 = 1.63, 65/35 = 1.86 |
| K2' discrimination | a weaker velocity block must break the n = 4 → 8 gate | one inner iteration: 79/37 = 2.14 (manufactured); the Beltrami case ended at the 1,000-iteration cap (1.78e-6 > 1e-6) | smoothing only: 1.74, 1.83: met |
| K1' against direct (six cases) | `<= 1e-7`; orders within 0.01 | met: 3.6e-9; 1.4e-8 | met: 1.1e-9; 9e-9 |
| K4' lid cavity Re 400, LSC against pressure mass | `it_lsc <= 0.5 it_pm` | n = 8: **not met**, 48 against 77 (0.62) | n = 8: met, 46 against 146 (0.32); n = 16: **not met**, 76 against 144 (0.528) |
| K5' size, manufactured rho = 20 | n = 16 `<= 3 GiB, 20 min`; n = 24 `<= 8 GiB, 120 min` | not run | met: 2.2 GiB, 2.7 min; 7.2 GiB, 12.6 min |

The cavity ladder reached Re 400 in every run. At Re 200 and 300 the two-level counts were 36 against 71 and 41
against 95 (n = 8), 63 against 79 and 69 against 107 (n = 16). The rows beyond K2' at n = 4, 8 are defined only with
`OPENPHYSICS_NS3D_HEAVY=1` (`tests/galerkin/test_navier_stokes3d_fgmres.py`, `test_navier_stokes3d_pmg.py`); the
n = 24 memory was measured again alone because the first chained run's peak was masked by an earlier row's.

**Causes behind the missed K2', G2 and K4' gates (post hoc, 2026-12-22; the verdicts stand).**

The experiment separates the two approximations of the preconditioner on the K2' measure: the first
Jacobian system at the direct Stokes solution, flexible GMRES, 1e-6. The engine's own operators were used,
and the two-level counts reproduce the K2' rows (23, 30, 49 and 32, 35, 65).

- **Velocity block alone:** GMRES on F x = r_u.
- **Schur approximation alone:** the outer count with F⁻¹ applied exactly (sparse LU of F).

| Measure, n = 4 / 8 / 16 | Manufactured, rho = 20 | Beltrami, rho = 10 |
|---|---|---|
| F alone, one V-cycle | 15 / 24 / 30 | 24 / 42 / 67 |
| F alone, P2 → P1 two-level | 8 / 10 / 13 | 13 / 17 / 24 |
| outer, F exact, LSC | 16 / 20 / 30 | 25 / 30 / 42 |
| outer, F exact, pressure mass | 14 / 15 / 12 | 23 / 35 / 44 |

**Growth per halving of h.** The velocity block grows:
- manufactured: 1.60 and 1.25 (V-cycle), 1.25 and 1.30 (two-level);
- Beltrami: 1.75 and 1.60 (V-cycle), 1.31 and 1.41 (two-level).

LSC with F exact grows 1.25 and 1.50 (manufactured) and 1.20 and 1.40 (Beltrami).

By the decision rule fixed before these runs, every level pair of both cases and both velocity blocks
reads **both contribute**. The velocity approximation degrades with h, and so does LSC itself.

LSC's own growth with F exact (×1.5 from n = 8 to 16 on the manufactured case) is about the same size as
the gates. So a stronger velocity block alone cannot meet `it(16)/it(8) <= 1.2` with this Schur
approximation.

**What this rules out.**
- On the manufactured case the pressure mass with F exact is mesh-independent (14, 15, 12). The same
  holds with the two-level block (24, 24, 23).
- A boundary-weighted LSC tried as a test-only variant (D⁻¹ divided by 10 on velocity nodes next to
  prescribed ones, after Elman et al.) did not remove the growth: 16 → 21 and 24 → 29 from n = 4 to 8,
  against 16 → 20 and 25 → 30.
- Why LSC degrades here is not identified.

**K4'.** With F exact on the Re-400 cavity at n = 8, LSC takes 47 and the pressure mass 53 (0.89). With the
two-level block the counts were 46 against 146 (0.32), and with inner GMRES 48 against 77 (0.62). The gate's
"at most half" therefore did not measure the Schur approximations themselves. LSC's advantage at n = 8
comes from the pressure mass degrading with an inexact velocity block. The inner-GMRES miss at n = 8 is not
caused by its loose inner tolerance: with F exact the ratio is still 0.89. At n = 16, with F exact, LSC
takes 79 and the pressure mass 63 (1.25). LSC grows ×1.68 from n = 8 while the pressure mass grows ×1.19. With the
two-level block the counts were 76 against 144 (0.528). By the rule fixed before the run, the n = 16 miss of the
two-level variant follows from LSC's own growth with the mesh.

## Schur approximations, stretched cells and size (studies, not gates)

These are studies run after the gates above. They registered nothing, changed no option and changed no limit. Scripts:
`studies/navier_stokes3d_pcd.py` and `studies/flow3d_stretched_and_size.py`. Linux container, 4 vCPUs, 15 GiB, one BLAS
thread, each row in its own process.

**Pressure convection–diffusion (PCD) against LSC.** The measure is the K2' measure above: outer flexible-GMRES iterations
to 1e-6 on one Newton system. It uses the engine's block preconditioner, and only `S^-1` was swapped.

- The PCD tried: `S^-1 = M_p^-1 F_p A_p^-1` on the P1 pressure space, with `F_p = mu A_p + rho N_p(w)` at the
  linearization velocity `w`. The boundary conditions on `A_p` and `F_p` are Dirichlet at the outflow, the Robin term
  `-rho int (w . n) p q` on the inflow, and Neumann on walls, after Elman and Tuminaro.
- Variants also tried: Neumann everywhere, Dirichlet at the outflow only, Dirichlet at the inflow only, and LSC with a
  boundary-weighted `D^-1`.
- Counts on the Haswell kernel at n = 4 / 8 / 16 (the duct at n = 3 / 6 / 12, whose n = 16 did not fit in 15 GiB).
  The Beltrami case at n = 8 was also run on SkylakeX, with identical counts for every approximation and velocity
  block.

| Case | Velocity block | LSC | Pressure mass | PCD |
|---|---|---|---|---|
| Manufactured, rho = 20 | exact (LU of F) | 16 / 20 / 30 | 14 / 15 / 12 | 15 / 14 / 13 |
| | single V-cycle | 38 / 69 / 99 | 32 / 46 / 58 | 29 / 45 / 66 |
| Beltrami, rho = 10 | exact | 25 / 30 / 42 | 23 / 35 / 44 | 27 / 27 / 29 |
| | single V-cycle | 42 / 75 / 142 | 68 / 87 / 87 | 47 / 61 / 99 |
| Developing duct, Re 50 | exact | 29 / 40 / 50 | 28 / 37 / 44 | 28 / 32 / 36 |
| | single V-cycle | 38 / 59 / 116 | 101 / 93 / 98 | 50 / 70 / 117 |
| Lid cavity, Re 400 (enclosed) | exact | 47 / 47 / 79 | 44 / 53 / 63 | 70 / 99 / 126 |
| | single V-cycle | 68 / 73 / 137 | 280 / 179 / 174 | 437 / 332 / 387 |

- **What PCD fixes.** With the velocity block solved exactly, PCD's counts hardly grow on the open flows: by at most
  1.3 times (the duct, 28 to 36) for four times as many cells per side. It is the only approximation tried that
  stays within that on all three of the manufactured, Beltrami and duct cases.
- **Where it loses.** On the enclosed cavity, which has no inflow or outflow, PCD reduces to its Neumann form. At
  Re 400 it is worse than LSC and the pressure mass: 126 against 79 and 63 at n = 16 with F exact.
- **With the engine's V-cycle,** PCD is no better than LSC in the duct (117 against 116 at n = 12).
- **Other variants.** Dirichlet at the outflow without the Robin term reached the 1,000-iteration cap in the duct at
  n = 6 and 12. Dirichlet at the inflow did well in the duct (31 at n = 12 with F exact) and badly on Beltrami at
  n = 4 (85). Boundary-weighted LSC matched LSC.
- **The velocity block is the limit.** With PCD and the single V-cycle, the counts still grow (manufactured 29 → 45
  → 66, Beltrami 47 → 61 → 99). This is the growth the earlier diagnosis attributed to the velocity block. PCD is
  therefore not added as a `schur_complement` value.

**Stretched cells.** The plane Poiseuille flow (exact for P2–P1 and for Navier–Stokes) in the box 2 × 1 × 1/a with
(8, 8, 8) cells, so the y/z cell aspect ratio is a. No-slip on y, slip on z, closed-form tractions on x, mu = 0.05,
G = 1 (Re 50). Iterations of the Stokes start for `solve_navier_stokes_3d(solver="gmres")`, and the MINRES iterations
of `solve_stokes_3d(solver="minres-amg")`. Both kernels give the same outcome; counts differ by at most 2.

| a | `"minres-amg"` | `"gmres"` (LSC) |
|---|---|---|
| 1 | 223, velocity / pressure errors 1.2e-10 / 1.1e-9 | 84 (then one Newton step of 249), 2.6e-9 / 2.0e-9 |
| 4 | 609, 6.4e-11 / 1.1e-9 | 389, 7.3e-9 / 5.9e-9 |
| 16 | 2,788, 6.8e-11 / 3.1e-10 | stops: 1,000 iterations at a relative residual of 0.38 |
| 64 | stops: 5,000 iterations at a relative residual of 7.0e-4 | stops: 1,000 iterations at 0.48 |

Both solvers stop with their convergence error when they do not reach the tolerance, with no fallback. Neither
iterative solver is for cells stretched beyond about 4:1. For those, use `solver="direct"`, which this mesh size
allows. The GMRES message advises raising the Reynolds number gradually, which does not help here: the cause is the
cell shape.

**Size of `"minres-amg"`.** This is channel C of [3D Stokes](stokes3d.md#iterative-solver-minres-with-an-amg-velocity-block),
3 × 1 × 0.5, with (3n, n, n/2) cells. The refusal limit (1,071,949 unknowns) was raised in the measuring process
only. Haswell kernel only.

| n | Unknowns | MINRES iterations | Wall time | Peak memory | Velocity / pressure errors |
|---|---|---|---|---|---|
| 34 | 1,550,115 | 345 | 331 s | 6.70 GiB | 2.3e-10 / 8.5e-9 |
| 38 | 2,152,761 | 348 | 460 s | 9.49 GiB | 3.6e-10 / 1.6e-8 |

The memory grows about linearly: 4.71 GiB at 1,071,949 unknowns, about 4.4 GiB per million. The limit stays at
1,071,949 until a registered criterion changes it.

## Rows CI does not run

The rows below are defined only when `OPENPHYSICS_NS3D_HEAVY=1` is set, and no CI job sets it. They were run
locally on 2026-12-15 (Linux, Python 3.12, one BLAS thread, each row in its own process).

| Row | Gate | Measured |
|---|---|---|
| V1 orders to n = 16, M rho = 1 | finest pair (8 → 16) `>= 2.8 / 1.8 / 1.8` | 3.03 / 1.98 / 2.92 |
| V1 orders to n = 16, M rho = 20 | same | 3.03 / 1.98 / 2.93 |
| V1 orders to n = 16, B rho = 1 | same | 3.00 / 2.00 / 2.09 |
| V1 orders to n = 16, B rho = 10 | same | 3.53 / 2.43 / 2.06 |
| V5 square duct, n = 8 | reported | as in the table above |
| G2 to n = 16, `"gmres"` | `it(16)/it(8) <= 1.3` | **registered, not met**: 124.8/84.8 = 1.47 (M), 124.3/67.0 = 1.86 (B) |
| G5 size, `"gmres"`, n = 16 | peak memory `<= 3.0 GiB`, wall time `<= 20 min` | met: 2.2 GiB, 3.6 min |
| G5 size, `"gmres"`, n = 24 | `<= 8 GiB`, `<= 120 min` | met: 7.2 GiB, 16.4 min; orders 16 → 24 (reported): 3.02 / 1.99 / 2.90 |
| G6 lid cavity Re 200, `"gmres"` | reported (outside the validated range) | converged; 63.6 GMRES iterations per linear solve |

Size and time of the manufactured case at rho = 20 (4 nonlinear steps each):

| n | Unknowns | Direct: wall time | Direct: peak memory | GMRES (`"lsc"`): wall time | GMRES: peak memory | GMRES: mean iterations |
|---|---|---|---|---|---|---|
| 4 | 2,984 | 2 s | 0.15 GiB | 3 s | 0.16 GiB | 46 |
| 8 | 16,908 | 33 s | 0.44 GiB | 25 s | 0.44 GiB | 85 |
| 12 | 51,280 | 6.2 min | 2.0 GiB | — | — | — |
| 16 | 115,700 | 49 min | 9.2 GiB | 3.6 min | 2.2 GiB | 125 |
| 24 | 373,084 | — (above the limit) | — | 16.4 min | 7.2 GiB | 198 |

The G2 growth to n = 16 has the same two sources, measured in "Causes behind the missed K2', G2 and K4' gates"
above (post hoc): the single V-cycle on F alone grows 1.25 and 1.60 from n = 8 to 16, and LSC with F exact grows
1.50 and 1.40 (manufactured, Beltrami).

At rho = 10 the Beltrami velocity orders stay above the nominal 3 and 2 through n = 16, so the convective
case is not yet in its asymptotic range at these meshes. The gates hold all the same.

The direct factorization sets the practical size of `"direct"`: about 10 GiB at 116,000 unknowns. Beyond that,
memory runs out well before the 300,000-unknown limit. `"gmres"` solves n = 24 (373,084 unknowns) in 7.2 GiB.
Its iteration counts grow with the mesh (above), so its time grows faster than the unknowns.

## Pressure reference (2026-12-23)

**Stop rule.** The momentum part of the normalized residual is measured against the pressure from its reference.
p_ref is the median of the pressure iterate over the pressure nodes of each connected fluid region, and l' = load -
B^T (p_ref 1) the shifted load; the residual itself is unchanged. The dynamic scale S_dyn is the largest over the
free velocity rows of |A| |u| + |C| |u| (+ c |M| |u| + |history| in a transient) + |B^T| |p - p_ref| + |l'|, and
S_abs the same scale at the absolute level (|B^T| |p| + |load| in place of the last two terms). The momentum part
stops at max|r| <= max(1e-10 S_dyn, F), where F = 100 eps S_abs is the rows' own rounding
(`galerkin._rounding_floor`); continuity and the gauge are as before. Until this change the scale was S_abs: a
constant pressure p0, given as the traction -p0 n, cancels in the residual but fills the scale, and the stop accepted
an unresolved velocity with no word. On a 4 x 1 m channel (32 x 8 cells, rho = 1 kg/m^3, mu = 0.01 Pa s, no-slip
walls, tractions p0 + 0.48 Pa at the inlet and p0 at the outlet) the velocity was off by 1.4e-6 at p0 = 1e3 and 1e5 Pa,
1.8e-2 at 1e7 Pa and 0.75 at 1e9 and 1e11 Pa, where the Stokes start passed (0 Newton steps).

**Bands.** L = F / (1e-10 S_dyn) at the accepted iterate is the factor by which rounding limits the stop. It is the
result's `rounding_level` (dimensionless; the largest over the steps of a transient flow; 0.0 when S_abs = 0).

- L <= 1: the stop is not limited.
- 1 < L <= 100: the result is returned silently. The velocity is resolved to about 1e-10 L <= 1e-8 of the dynamic
  terms, below the mesh error (L = 11 on the channel at p0 = 1e5 Pa, about atmospheric).
- 100 < L <= 1e4: the result is returned with a `FlowRoundingWarning` (a `UserWarning`, raised once per solve). It
  names the pressure level, S_dyn, the achieved relative level 1e-10 L and the remedy.
- L > 1e4: the solve is refused with `ValueError` and the same text.
- At rest: when the driving max(|l'| + |B^T| |p - p_ref|) is at most F (every traction -p0 n, no body force and no
  moving wall), the flow is accepted at any L, with no warning; its velocity is then rounding-sized.

The constants are `FLOW_WARN_EXCESS = 100` and `FLOW_REFUSE_EXCESS = 1e4` in `galerkin._rounding_floor`.
`FlowRoundingWarning` is one class, exported by `galerkin.navier_stokes`, `galerkin.non_newtonian`,
`galerkin.navier_stokes3d`, `galerkin.transient_navier_stokes`, `galerkin.transient_navier_stokes3d` and
`galerkin.level_set`. The direct 3D linear solves check their momentum rows against the same bound (before, one
bound over all rows).

**Remedy.** Solve in gauge pressure: subtract a reference pressure from the tractions (a traction -p n becomes
-(p - p_ref) n) and add p_ref to the result's pressure.

**Hydrostatic pressure (a limitation).** The reference removes a constant pressure, not the linear hydrostatic
pressure that gravity balances. H5 (report, no gate): the channel with gravity across its 1 m depth and rho = 1e3
kg/m^3 (mu = 10 Pa s and a 480 Pa drop keep its Reynolds number and velocity), tractions carrying rho g (1 - y):
L = 4.4e-4, normal, and the velocity agrees with the same flow without gravity to e_u = 4.4e-14. A deeper column or a
higher hydrostatic pressure raises L in proportion to S_abs / S_dyn.

**Measured (H4, Haswell, one thread; SkylakeX gives the same L, steps and outcomes, and e_u and e_p of the same size).** p0 is added as -p0 n on every traction tag; e_u and e_p are against the p0 = 0 solution.

| Solver | Case (the smallest traction case of its tests) | p0 (Pa) | L | Steps | e_u | e_p | Outcome |
|---|---|---|---|---|---|---|---|
| `navier_stokes3d`, direct | plane Poiseuille P of V2, 4 x 2 x 1 cells, rho 0 | 0 | 2.5e-4 | 0 | 0 | 0 | normal |
| | | 1e3 | 0.051 | 0 | 6.5e-13 | 3.4e-13 | normal |
| | | 1e5 | 5.0 | 0 | 5.3e-11 | 4.4e-11 | silent |
| | | 1e7 | 5.0e2 | 0 | 6.6e-9 | 4.7e-9 | warned |
| | | 1e9 | 5.0e4 | - | - | - | refused |
| | | 1e11 | 5.0e6 | - | - | - | refused |
| `navier_stokes3d`, gmres | plane Poiseuille of the Krylov tests, 8 x 8 x 8 cells, rho 1 | 0 | 2.2e-4 | 1 | 0 | 0 | normal |
| | | 1e3 | 6.1e-3 | 5 | 2.0e-8 | 6.5e-9 | normal; **registered, not met**: H1 asks 1e-8 (gmres promises 1e-7 against the direct solve) |
| | | 1e5 to 1e11 | - | - | - | - | **registered, not met**: the GMRES linear solve stalls (1,000 iterations at a relative residual of 0.99 to 9e4), before and after this change; no result and no refusal |

The gates, the injections and the comparison of the existing cases are in [the full section](navier_stokes.md#pressure-reference-2026-12-23).

## Limits

- Steady flow only; no turbulence model and no backflow stabilization at traction boundaries.
- Straight tetrahedra; the convective rule is exact only for affine elements.
- `"direct"`: memory grows quickly with the mesh; above 300,000 unknowns the solver refuses. `"gmres"`: the
  iteration count grows with the mesh (the registered mesh-independence gate is not met), it is validated up to
  Re = 100, and it refuses above 1,000,000 unknowns. The growth comes from both the velocity V-cycle and LSC
  itself, each about 1.2 to 1.75 per halving of h (post hoc measurement, "Causes behind the missed K2', G2 and
  K4' gates").
- Newton from the Stokes start can fail at high Reynolds number: continue in Reynolds number through
  `initial_velocity`.
