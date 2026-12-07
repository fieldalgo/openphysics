# Linear buckling of a supported 3D solid

[한국어](../../locales/ko/pages/packages/galerkin/linear_buckling3d.md)

`galerkin.linear_buckling3d.solve_linear_buckling_3d` returns the smallest positive load
factors of linear (eigenvalue) buckling and their mode shapes. A load factor is the
multiple of the applied loads at which a supported solid buckles.

```python
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.linear_buckling3d import solve_linear_buckling_3d

b, L = 0.01, 0.4
mesh = QuadraticMesh3D.from_mesh(box_mesh(b, b, L, 2, 2, 20))
clamp = {(int(n), c): 0.0 for n in mesh.boundary["z0"] for c in range(3)}
result = solve_linear_buckling_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3,
                                  prescribed_displacement=clamp,
                                  traction={"z1": [0.0, 0.0, -1.0/b**2]}, mode_count=2)
result.buckling_load_factor        # times the 1 N end load
```

## Formulation

The prebuckling state is the static solution of [`solve_elasticity_3d`](elasticity3d.md)
for the same inputs: a P1 `Mesh3D` or a straight-sided P2 `QuadraticMesh3D`, region moduli,
`prescribed_displacement`, `body_force_density` and `traction`. Its stress
`sigma0 = 2 mu eps + lambda tr(eps) I` gives the geometric stiffness

    K_sigma[3a + i, 3b + j] = delta_ij int grad N_a . sigma0 grad N_b dV,

integrated exactly by the five-point degree-3 Keast rule. `sigma0` is constant on a P1
tetrahedron and linear on a P2 one.

The load factors are the smallest positive `lambda` of `K phi = lambda (-K_sigma) phi`. The
prescribed components are removed and held at zero in the modes. The solver computes
`-K_sigma x = mu K x` with `K` positive definite and `mu = 1/lambda`, using ARPACK through
`scipy.sparse.linalg.eigsh`. It then takes one block step of shifted inverse iteration with
a Rayleigh–Ritz projection, so near-equal load factors stay separate. Systems of at most 96
free components are solved densely.

- The loads and any nonzero prescribed displacements are multiplied by the load factor.
  Under displacement control, the load factor therefore refers to the prebuckling reactions
  (`result.prebuckling.reaction_force`).
- `buckling_mode` has shape (mode, node, xyz) and is scaled to max |u| = 1; its sign is
  arbitrary.
- `relative_residual` is `||K phi + lambda K_sigma phi|| / (||K phi|| + lambda ||K_sigma phi||)`.

Refusals:
- supports that leave rigid motions;
- loads that leave the solid unstressed;
- fewer positive load factors than `mode_count` (tension only);
- `mode_count` that is not a positive integer;
- text for a quantity (TypeError);
- a mesh that is neither type.

Every internal elasticity function the solver uses sits in one adapter,
`galerkin/_buckling_adapter3d.py`.

## Limits

- Linear buckling only. Nonlinear or post-buckling response, contact, follower loads,
  thermal prestress, large deformation and nonlinear materials are out of scope.
- Rounding floor. In slender members `phi^T K phi` is much smaller than `||K||`. The load
  factor and the residual are computed from strongly cancelling sums, so reordering the
  tetrahedra or renumbering the nodes moves the load factors of the cantilever below by up
  to 6.9e-10, 2.7e-9 and 5.8e-9 at n = 1, 2 and 4, and those of the plate by ≤ 4.9e-11.
  The residual of the cantilever reaches 6.5e-9 at n = 2 and about 3e-8 at n = 4.
- Cost. The finest column meshes (1.4e5 to 2.0e5 unknowns) take 5 to 19 minutes.

## Meshes of the validation

These rules let an independent tool build the same discretisation.

- **Common:**
  - E = 200 GPa, nu = 0.3.
  - Meshes come from `box_mesh(lx, ly, lz, nx, ny, nz)` (Kuhn: six tetrahedra per cell
    sharing the cell diagonal from (0,0,0) to (1,1,1)).
  - P2 by `QuadraticMesh3D.from_mesh`: one midpoint node per unique edge, at the mean of
    its ends.
  - Tractions are consistent nodal loads. On a P2 face the corner shape functions integrate
    to zero and each edge midpoint to area/3.
  - The comparison uses the two smallest positive load factors.
- **B1(a) cantilever:**
  - Axis z, b = 0.01, L = 0.4, `box_mesh(b, b, L, n, n, 10n)` with n = 1, 2, 4, 8.
  - All three components are held on the nodes of boundary `z0`.
  - Traction (0, 0, -1/b²) Pa on `z1` (a 1 N compressive load).
- **B1(b) fixed-fixed:**
  - Same mesh, `z0` held.
  - On `z1`, u_x = u_y = 0 and u_z = -1e-6 m. The load is the `z1` reaction.
- **B1(c) pinned-pinned:**
  - Cross-section b by 1.5b, `box_mesh(b, 1.5b, L, n, 1.5n, 10n)` with n = 2, 4, 8.
  - On the end-face lines x = b/2 of `z0` and `z1`, u_x = u_y = 0, and on `z0` also
    u_z = 0.
  - Traction (0, 0, -1/(1.5 b²)) Pa on `z1`.
- **B2 plate:**
  - a = 0.1 square, thickness t = 0.002 (b/t = 50) or 0.001 (b/t = 100).
  - `box_mesh(a, a, t, n, n, 1)` with n = 4, 8, 16, 32.
  - The mid-plane nodes (|z - t/2| ≤ 1e-12 a) on the four edges hold u_z = 0.
  - The mid-plane node at (0, a/2) holds u_x = u_y = 0, and the one at (a, a/2) holds u_y = 0.
  - Traction (1/t, 0, 0) Pa on `x0` and (-1/t, 0, 0) Pa on `x1` (N = 1 N/m in compression).

## Validation

The cases and gates were registered before any result, and the references are written in
`tests/galerkin/test_linear_buckling3d.py`.

- **Column reference.** Engesser's shear correction `P = P_E/(1 + P_E/(kappa G A))` with
  Cowper's `kappa = 10(1 + nu)/(12 + 11 nu) = 0.850`. The corrections are 3.9e-4 for (a),
  6.3e-3 for (b) and 1.6e-3 for (c).
- **Plate reference.** Bryan's `N = 4 pi² D / b²`.
- **Order.** Gates apply to P2. "Order" is the observed order of the last two differences,
  and "extrapolated" uses that order.

| Case | Errors by level | Order | Extrapolated | Gates (finest ≤ 3e-3, order ≥ 3, extrapolated ≤ 1.5e-3) |
|---|---|---|---|---|
| B1(a), n = 1, 2, 4, 8 | 1.56e-2, 5.48e-3, 2.54e-3, 1.53e-3 | 1.55 | 1.01e-3 | finest and extrapolated pass; **order not met** |
| B1(b), n = 1, 2, 4, 8 | 5.89e-2, 1.29e-2, 3.72e-3, 1.43e-3 | 2.00 | 6.7e-4 | finest and extrapolated pass; **order not met** |
| B1(c), n = 2, 4, 8 | 6.3e-4, -3.6e-4, -4.5e-4 | 3.40 | -4.6e-4 | all pass |

- **Columns, order.** The singular stress where the clamped face meets the free surface
  limits the P2 order of (a) and (b). This is a diagnosis made after the results.
- **Plate (criterion 2).** The extrapolated errors are -1.54e-2 for b/t = 50 and -4.6e-3
  for b/t = 100. **The b/t = 50 gate of 1e-2 is not met**, while the clause that the
  b/t = 100 error is smaller passes.
  - The registration estimated the Mindlin thickness correction at 1.8e-3. Recomputed after
    the results it is `pi² k (t/b)² / (6 kappa (1 - nu))` ≈ 4.5e-3.
  - The measured deviation scales roughly as (t/b)² and is about 3.4 times larger. Likely
    causes are 3D plate effects and the support held only on the mid-plane line; this is a
    diagnosis after the results.
- **Properties (criterion 3, n = 2 cantilever):**
  - `K_sigma` is symmetric to ≤ 1e-12, and the residuals are 6.5e-9 (≤ 1e-8).
  - **Proportionality is not met.** Scaling the load by 2.5 gives `lambda × load` constant
    only to 3.2e-9 (gate 1e-12); this is the rounding floor above.
  - **The lowest pair is not equal to 1e-10.** The registration assumed the mesh symmetry
    forces two equal load factors. That check was insufficient. The Kuhn mesh has one
    reflection, x ↔ y, which splits the two bending modes into a symmetric and an
    antisymmetric family (bending along the two diagonals). A degenerate pair would need a
    group with a two-dimensional representation (a 90° rotation, or x → -x together with the
    swap), and the Kuhn mesh has neither.

  Measured split of the lowest pair:

  | | n = 1 | n = 2 | n = 4 |
  |---|---|---|---|
  | P1 | 5.1e-2 | 8.3e-2 | 7.1e-2 |
  | P2 | 2.7e-3 | 3.7e-4 | 5.3e-5 |

  A post-hoc check, decided after the results, replaces it in the tests: both modes are
  found, they are orthogonal in `-K_sigma` to 1e-6, and the P2 split falls with order ≥ 2.
  The measured orders are 2.9 and 2.8.
- **Not-met clauses in the tests.** The clauses that are not met are asserted as written in
  a separate commit that is not part of the batch.
- **Reference cross-check (added after the results).** The hand-written column and plate
  references agree with `refsol.buckling` (`shear_column` with `shear_model="engesser"`,
  `cowper_shear_correction`, `plate_simply_supported`) to ≤ 1e-12 in
  `tests/galerkin/test_linear_buckling3d_refsol.py`; the measured differences are 0 for the
  columns and Cowper's factor and 2.2e-16 for the plates. The registered references are
  unchanged.
- **Independent comparison (B4).** Stored scikit-fem 12.0.2 load factors with the same
  discretisation (`tests/galerkin/reference_values/scikit-fem/buckling3d_*.json`) are read by
  `tests/galerkin/test_crosscheck_skfem_buckling3d.py`. The meshes are checked by SHA-256 first.
  The threshold per level is `max(1e-8, 10 ×` the rounding floor recorded with the values`)`,
  P2 only; P1 is reported. The largest relative differences of lambda_1 and lambda_2 are:
  - B1(a) P2, n = 1, 2, 4, 8: 1.8e-9, 3.6e-9, 1.6e-8 and 2.0e-8, against thresholds of 1.1e-8,
    3.2e-8, 2.4e-8 and 7.1e-8. The n = 8 level runs in the slow job (about 6 minutes).
  - B2 P2, n = 4 to 32: at most 1.4e-10 for b/t = 50 and 4.2e-9 for b/t = 100, against 1e-8
    (1.04e-8 for b/t = 100 at n = 8).
  - B1(a) P1, reported: at most 4.9e-8 (n = 8).
- **Test runtime.** The B1 convergence tests run in the slow job. B2, the properties, the
  post-hoc pair check and the refusals run by default; B2 takes about 31 s.
