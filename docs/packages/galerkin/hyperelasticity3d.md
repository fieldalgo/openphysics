# 3D hyperelastic large deformation (compressible Neo-Hookean)

[한국어](../../locales/ko/pages/packages/galerkin/hyperelasticity3d.md)

`galerkin.hyperelasticity3d.solve_neo_hookean_3d` solves static equilibrium of a solid whose
deformation is too large for [linear elasticity](elasticity3d.md): rubber, silicone potting,
gaskets, flexible substrates. It is galerkin's first geometrically nonlinear material.

```python
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.hyperelasticity3d import solve_neo_hookean_3d

mesh = QuadraticMesh3D(box_mesh(1.0, 0.2, 0.2, 10, 2, 2))        # or the Mesh3D itself for P1
clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
result = solve_neo_hookean_3d(mesh, youngs_modulus=1.0e6, poisson_ratio=0.3,
                              prescribed_displacement=clamp,
                              traction={"x1": (0.0, 0.0, -4.0e3)}, load_steps=5)
result.displacement            # (N, 3) m; largest component 0.369 m (the tip, downwards)
result.cauchy_stress           # (T, 3, 3) Pa
result.strain_energy           # 26.60 J
```

## Formulation

Total Lagrangian: positions, gradients, volumes, loads and stresses are measured on the
reference (undeformed) mesh. With `F = I + grad_X u`, `C = F^T F`, `J = det F`, the strain energy
per unit reference volume is

    W(F) = mu/2 (tr C - 3) - mu ln J + lambda/2 (ln J)^2,

with `mu = E / (2 (1 + nu))` and `lambda = E nu / ((1 + nu)(1 - 2 nu))`, the Lamé constants of
the linear solver, so a small deformation is the material of `solve_elasticity_3d`. Then

    P     = mu (F - F^-T) + lambda ln J F^-T                       first Piola-Kirchhoff
    S     = F^-1 P = mu (I - C^-1) + lambda ln J C^-1             second Piola-Kirchhoff
    sigma = P F^T / J = (mu/J)(F F^T - I) + (lambda ln J / J) I    Cauchy
    A_iJkL = dP_iJ/dF_kL = mu d_ik d_JL + (mu - lambda ln J) F^-1_Li F^-1_Jk + lambda F^-1_Ji F^-1_Lk

The tangent has the major symmetry, so the assembled
stiffness is symmetric.

- **Elements.** A `Mesh3D` gives linear tetrahedra with one integration point (the integrand is
  constant). A straight-sided `QuadraticMesh3D` gives ten-node tetrahedra with the positive
  four-point degree-2 rule of the linear quadratic solver; degree 2 = 2(p - 1) keeps the optimal
  orders, but the nonlinear integrand is not integrated exactly. Curved P2 meshes are not taken.
- **Material.** `youngs_modulus` and `poisson_ratio` are scalars or mappings from region names,
  as in `solve_elasticity_3d`, with the Poisson ratio in (-1, 0.5).
- **Loads are dead loads.** `body_force_density` (N per m^3 of reference volume) is a vector or a
  callable `field(points (Q, 3)) -> (Q, 3)`, integrated with the 14-point degree-5 rule
  `galerkin.buckling3d.RULE14`. `traction` maps exterior face tags to a nominal traction (N per
  m^2 of reference area): a vector or a callable `field(points, outward_normals)` on the
  reference faces, as in `solve_elasticity_3d`. Neither turns with the body, so a pressure that
  follows a deforming surface is not represented.
- **Load factor.** Every load and every prescribed displacement is multiplied by a load factor
  that grows to 1: `load_steps=n` takes n equal steps, a sequence gives the factors (increasing,
  ending at 1).
- **Supports.** `prescribed_displacement={(node, component): m}` at load factor 1; each
  disconnected part must have its six rigid modes held (the check of the linear solver).

## Newton iteration

A step starts from the previous converged state. The increment of the prescribed displacement is
spread through the tangent: `K_ff du_f = -(R_f + K_fd du_d)`. Then Newton's method with the exact
tangent and SciPy's sparse LU. An iterate is converged when the norm of the free residual is

- at most `relative_tolerance` (default `1e-10`) times the larger of the norms of the internal
  force and the applied force, or
- at most 16 eps times the larger of that scale and the step's first residual, or
- at least 1e-9 below the step's first residual and no longer halving (a rounding plateau).

Each update tries the fractions 1, 1/2, ..., 1/256 and takes the first with `J > 0` at every
integration point and a free-residual norm reduced by at least 1e-4 times the fraction. A step
that cannot be completed, or that does not converge in `iteration_limit` (25) updates, is halved,
at most 8 times in a row; then `HyperelasticConvergenceError` is raised with
the last converged load factor, its displacement and the residual history of the failed step.
There is no path following through a limit point (snap-through).

## Results

`NeoHookean3DResult` (`.units` gives the unit of each field):

| Field | Shape | Unit | Meaning |
|---|---|---|---|
| `displacement` | (N, 3) | m | at load factor 1 |
| `deformation_gradient`, `jacobian` | (T, 3, 3), (T,) | 1 | F and det F |
| `first_piola_kirchhoff_stress`, `second_piola_kirchhoff_stress`, `cauchy_stress` | (T, 3, 3) | Pa | P, S, sigma |
| `strain_energy_density`, `strain_energy` | (T,), scalar | J/m^3, J | W per reference volume and its integral |
| `applied_force`, `reaction_force`, `residual_force` | (N, 3) | N | dead load; support force on prescribed components; internal minus applied force |
| `load_factor`, `displacement_history`, `strain_energy_history` | (K,), (K, N, 3), (K,) | 1, m, J | every converged load factor, including halved steps |
| `residual_history`, `line_search_history` | K tuples | N, 1 | free-residual norms from the start of each step; accepted fractions (the first is the prescribed-increment predictor) |

Per-element values are constant on linear tetrahedra. On ten-node tetrahedra they are the
reference-volume means of the four integration points; the Cauchy stress mean is also taken over
the reference element, not the deformed one.

## Validation

Criteria H1–H7 were registered before the solver existed (E = 1e6 Pa, nu = 0.3 unless stated).
Tests: `tests/galerkin/test_hyperelasticity3d.py` and
`tests/galerkin/test_crosscheck_skfem_hyperelasticity3d.py`.

| | Check | Criterion | Measured |
|---|---|---|---|
| H1 | simple shear (gamma = 0.5), uniaxial stress by a dead traction of 4e5 Pa (stretches from scalar root finding), uniform compression to 0.8; `box_mesh(1, 1, 1, 3, 3, 3)`, P1 and P2 | displacement, P, S, sigma, energy ≤ 1e-10 relative | ≤ 5.3e-15 |
| H2 | manufactured solution `u = 0.1 (sin(pi Y) Z, sin(pi Z) X, sin(pi X) Y)`, `E = 1`, body force by a complex-step derivative of P | last two refinements: P1 (n = 4..32) L2 ≥ 1.85, H1 ≥ 0.90; P2 (n = 2..16) L2 ≥ 2.80, H1 ≥ 1.85 | P1 L2 1.994, 1.998, H1 0.996, 0.999; P2 L2 2.987, 2.996, H1 1.986, 1.996 |
| H3 | cantilever `box_mesh(1, 0.2, 0.2, 10, 2, 2)` under eps (traction, body force), against `solve_elasticity_3d` | d(1e-4) ≤ 1e-3; d(1e-2)/d(1e-3), d(1e-3)/d(1e-4) in [8, 12.5] | P1 1.27e-4, ratios 9.90, 9.99; P2 2.46e-4, 9.81, 9.98 |
| H4a | assembled tangent against central differences (h = 1e-6), five directions, P1 and P2 | ≤ 1e-6; symmetry ≤ 1e-12 | ≤ 1.15e-10; ≤ 9.8e-17 |
| H4b | P against dW/dF and A against dP/dF at 20 random F | ≤ 1e-7 | 3.9e-10, 1.4e-10 |
| H4c | Newton on the cantilever with traction (0, 0, -4e3) Pa, 5 steps | ln e_(k+1) / ln e_k ≥ 1.8 with full steps for every pair with e_k ≤ 1e-2, e_(k+1) ≥ 1e-12 | **registered, not met**: pairs ending on the rounding floor give 1.00–1.40 (below) |
| H5 | the same cantilever against stored scikit-fem 12.0.2 values (same mesh, P2 rule identical) | displacement, energy, reaction ≤ 1e-8 | P1 1.3e-15, 6.1e-15, 9.1e-15; P2 2.3e-15, 1.7e-15, 5.9e-15 |
| H6a | dead loads (traction + body force), P1, 64 steps: `f·u(1) - int f·u(s) ds` (Simpson) against the stored energy | ≤ 1e-7, and 50 times smaller from M = 16 to 64 | 1.3e-10; 3.3e-8 at M = 16 (256 times) |
| H6b | prescribed end displacement (0.5, 0, 0.1) m: reaction work against the stored energy, P1 and P2 | ≤ 1e-7 | 7.1e-10, 6.5e-10 |

H4c, measured. The relative residual of each step (normalised by its first residual) falls, for
P1, as 2.1e-2, 2.6e-5, 7.1e-12, then stops on a floor of 1.0e-12 to 1.3e-12; for P2 as, for
example, 4.8e-3, 1.2e-6, 2.4e-12. Every registered pair above the floor is quadratic (ratios 1.80
to 2.73, all with full steps). The registered cut at 1e-12 sits at the floor: the five P1 pairs
and two P2 pairs that end at 1.0e-12 to 1.5e-12 give 1.00 to 1.40 and fail it. The criterion is kept as
registered; a post hoc test checks the pairs that end above 1e-10.

H7 (reported, no criterion) is the locking table under Limits.

H5 independence: the scikit-fem script imports no openphysics package and has its own forms,
bases, assembly, Newton iteration and load stepping; only the mesh arrays come from `box_mesh`,
and the same author wrote both sides. The values were stored before the solver was written.

## Limits

- **Volumetric locking.** Linear tetrahedra become too stiff as the Poisson ratio approaches
  0.5, and in bending on coarse meshes (the H5 cantilever: P1 tip 0.208 m, P2 0.369 m). Prefer
  ten-node tetrahedra; a mixed u–p formulation for nearly incompressible rubber is not provided.
  H7, mean vertical displacement (m) of the tip face of the H4c cantilever:

  | nu | P1 10×2×2 | P1 20×4×4 | P2 10×2×2 | P2 20×4×4 |
  |---|---|---|---|---|
  | 0.30 | −0.202 | −0.297 | −0.355 | −0.357 |
  | 0.45 | −0.127 | −0.234 | −0.345 | −0.351 |
  | 0.49 | −0.052 | −0.123 | −0.337 | −0.347 |
- Dead loads only; no follower pressure, contact, dynamics, thermal expansion, interfaces or
  path following through limit points. Other hyperelastic laws (Mooney–Rivlin, Ogden) are not
  provided.
- JAX and PyTorch values are refused (TypeError); there are no derivatives with respect to the inputs.
- One sparse LU factorization (SuperLU) per Newton update, on a 4-core Linux machine: H2's
  P1 n = 16 (14,739 unknowns) takes 13 s for four load steps, P1 n = 32 (107,811) 26 min and
  P2 n = 16 (107,811) 52 min; the H7 P2 20×4×4 cantilever (9,963) about 1 min for five steps.
  Large meshes are slow; there is no iterative solver.
