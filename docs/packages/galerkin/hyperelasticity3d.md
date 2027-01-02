# 3D hyperelastic large deformation (compressible Neo-Hookean, Mooney–Rivlin, Ogden)

[한국어](../../locales/ko/pages/packages/galerkin/hyperelasticity3d.md)

New here? Start with the guided example: [First large deformation: a soft strip bent far](hyperelasticity3d_tutorial.md).

`galerkin.hyperelasticity3d.solve_neo_hookean_3d` solves static equilibrium of a solid whose
deformation is too large for [linear elasticity](elasticity3d.md): rubber, silicone potting,
gaskets, flexible substrates. It is galerkin's first geometrically nonlinear material.
`solve_hyperelastic_3d` takes the same arguments and an optional `model`: compressible
[Mooney–Rivlin or Ogden](#mooneyrivlin-and-ogden-models), or
[St. Venant–Kirchhoff](#st-venantkirchhoff-model-and-nodal-loads); its default is this Neo-Hookean law.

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

The code evaluates these laws from `H = F - I`, with `F - F^-T = H + H^T F^-T` and `ln J = log1p(J - 1)`. The
formulas above subtract numbers of order one, so at strains near 1e-9 they keep half of the digits: the own weight of a
1 m steel cantilever used to be refused as not converging. Against 50-digit arithmetic, for `|H|` from 1e-14 to 1, stress
and energy are now within 1e-14 and the tangent within 2e-14 of their largest entry. Loads from the own weight of
steel down to 1e-12 of it, and end displacements down to 1e-15 m on a 1 m bar, converge and agree with
`solve_elasticity_3d` within 1e-9 or ten times the largest `|H|`, in metres and in millimetres.

## Mooney–Rivlin and Ogden models

```python
from galerkin.hyperelasticity3d import MooneyRivlin, Ogden, solve_hyperelastic_3d

result = solve_hyperelastic_3d(mesh, youngs_modulus=1.0e6, poisson_ratio=0.3,
                               prescribed_displacement=clamp, traction={"x1": (0.0, 0.0, -4.0e3)},
                               load_steps=5, model=MooneyRivlin(c01_fraction=0.5))
# the cantilever above: largest displacement 0.3698 m, energy 26.685 J;
# Ogden(((1.0, 1.3), (0.0019, 5.0), (-0.0159, -2.0))): 0.3697 m, 26.674 J
```

`model=None` (the default) and `model=NeoHookean()` run the Neo-Hookean code of
`solve_neo_hookean_3d` itself; its results are bit-identical to before the models existed.
`youngs_modulus` and `poisson_ratio` keep their meaning for every model: mu and lambda are the
Lamé constants of the linear solver, and every model linearises at `F = I` to that linear
material. One model applies to the whole mesh. The result is a `NeoHookean3DResult` whatever the
model. With `I1 = tr C`, `I2 = (I1^2 - tr C^2)/2`:

- **`MooneyRivlin(c01_fraction=r)`**, `0 <= r <= 1`: `C10 = (1 - r) mu/2`, `C01 = r mu/2`,
  `lambda' = lambda - 4 C01`,

      W = C10 (I1 - 3) + C01 (I2 - 3) - 2 (C10 + 2 C01) ln J + lambda'/2 (ln J)^2.

  Stress free at `F = I`; `mu = 2 (C10 + C01)` and the `-4 C01` in `lambda'` restores the linear
  lambda. It is evaluated as the Neo-Hookean expression with `(2 C10, lambda')` plus `C01` times
  the I2 part, so `r = 0` is Neo-Hookean bit for bit. With `C01 > 0` a negative `lambda'` (W
  unbounded below as J → 0) is refused: `nu >= r / (1 + 2 r)` (0.25 at r = 0.5). From fitted
  `C10`, `C01` and a bulk modulus K: `mu = 2 (C10 + C01)`, `r = C01 / (C10 + C01)`, and E, nu from
  mu and K. `c01_fraction` is keyword-only.
- **`Ogden(terms)`**, 1 to 6 pairs `(m_p, a_p)`, `a_p != 0`, `m_p a_p > 0`. The `m_p` are relative
  weights, scaled so that `sum mu_p a_p / 2 = mu`: `mu_p = 2 m_p mu / sum(m_q a_q)`. With
  `M = sum mu_p` and `lambda_i` the principal stretches,

      W = sum_p mu_p / a_p (lambda_1^a_p + lambda_2^a_p + lambda_3^a_p - 3) - M ln J + lambda/2 (ln J)^2.

  This is a compressible extension with the `-M ln J` term, not the decoupled isochoric form.
  One term `(1, 2)` is the Neo-Hookean law to rounding. The stress is `P = F S_iso + (lambda ln J - M) F^-T`,
  `S_iso = 2 g'(C)`, `g(c) = sum mu_p/a_p (c^(a_p/2) - 1)`, by the symmetric eigendecomposition of
  C; the tangent uses the divided differences of `g'` between eigenvalues, evaluated as
  `c_b^(k-1) expm1(k L) / expm1(L)` with `L = ln c_a - ln c_b`, `k = a_p/2 - 1` (`k c_b^(k-1)` at
  `L = 0`), so equal and nearly equal stretches (the unloaded state included) need no
  perturbation.

The material functions `neo_hookean_stress`, `mooney_rivlin_stress` and `ogden_stress` return W,
P and optionally `A = dP/dF` at given F, mu and lambda. Refused: `c01_fraction` outside [0, 1] or
not finite, Ogden terms outside the rules above (ValueError); text, a positional `c01_fraction` or
a `model` of another type (TypeError).

## St. Venant–Kirchhoff model and nodal loads

```python
from galerkin.hyperelasticity3d import StVenantKirchhoff, solve_hyperelastic_3d
result = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=nu, prescribed_displacement=clamp,
                               model=StVenantKirchhoff(), force={tip_node: (0.0, -10.0, 0.0)})
```

- **`StVenantKirchhoff()`**: `W = lambda/2 (tr E)^2 + mu E:E`, `S = lambda tr(E) I + 2 mu E`, `P = F S`,
  with its consistent tangent `A_iJkL = delta_ik S_JL + lambda F_iJ F_kL + mu (F_iL F_kJ + (F F^T)_ik delta_JL)`.
  The Green–Lagrange strain is formed from the displacement gradient `H = F - I` as `E = (H + H^T + H^T H)/2`,
  never as `(F^T F - I)/2`, so a strain far below the rounding of F keeps its digits (a stiff solid at a strain of
  1e-10 or less). The law is the linear material in S and E at every strain, so it is meant for large rotations with
  moderate strains: it loses stability in strong compression (the uniaxial stress has a maximum near a stretch of
  1/sqrt(3)).
- **`force={node: (f_x, f_y, f_z)}`**: nodal forces in N at any node of the mesh (vertices, and the edge midpoints
  of a `QuadraticMesh3D`), dead loads multiplied by the load factor like the others; for example the consistent
  nodal loads of another discretization. On ten-node tetrahedra the consistent load of a uniform traction is zero at
  the corners and one third of the face area at each edge midpoint, so a load given at the vertices alone is a set
  of point loads. The 3D fluid–structure coupling ([steady 3D FSI](fsi3d.md)) hands the fluid's interface forces to
  the solid this way, each on the node at the same place.

Validation (registered 2026-12-23 before the model was written; `tests/galerkin/test_hyperelastic_svk3d.py`, about
1 s):

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| U1, homogeneous uniaxial stretch 1.2 of the unit cube on rollers, laterally free, P2 `box_mesh(1, 1, 1, 2, 2, 2)`; the lateral stretch from S22 = 0 by a scalar root | end reaction within 1e-10 of a S11 | 1.1e-15 | met |
| U2, the tangent against central differences of P at four random H of size 0.2 | ≤ 1e-6 relative | 3.3e-11 | met |
| U3, a cantilever `box_mesh(1, 0.5, 0.5, 4, 2, 2)` (P2) at a strain of 1e-6 against `solve_elasticity_3d` | displacement within 1e-3 relative | 2.3e-5 | met |
| U-small, the stretch of U1 at a strain of 1e-10 | converges; reaction within 1e-6 of the linear E ε | 8.3e-8 | met |
| U4, vertex forces equal to the consistent load of a uniform traction (linear tetrahedra) | displacement within 1e-12 relative | 0 (the same numbers) | met |
| U5, nodal forces at the face midpoints equal to the consistent load of a uniform traction (ten-node tetrahedra) | displacement within 1e-12 relative | 0 (the same numbers) | met |

Fault injections (each run once, patched in): the linear strain `(H + H^T)/2` in place of Green–Lagrange is caught
by U1 (9.1 % off); lambda and mu exchanged are caught by U1 (38 %), U3 (27 %) and U-small (38 %). The strain formed
as `(F^T F - I)/2` (not a registered fault) still passes U-small on this mesh (8.3e-8): its coordinates are exact
binary fractions.

## Newton iteration

A step starts from the previous converged state. The increment of the prescribed displacement is
spread through the tangent: `K_ff du_f = -(R_f + K_fd du_d)`. Then Newton's method with the exact
tangent and SciPy's sparse LU. An iterate is converged when the norm of the free residual is

- at most `relative_tolerance` (default `1e-10`) times the larger of the norms of the internal
  force and the applied force, or
- at most 16 eps times the larger of that scale and the step's first residual, or
- at least 1e-9 below the step's first residual and no longer halving (a rounding plateau), or
- stalled at the rounding of the displacements, with a small Newton correction left
  ([the rule](plasticity3d.md#residuals-that-stall-at-rounding)).

Each update tries the fractions 1, 1/2, ..., 1/256 and takes the first with `J > 0` at every
integration point and a free-residual norm reduced by at least 1e-4 times the fraction. A step
that cannot be completed, or that does not converge in `iteration_limit` (25) updates, is halved,
at most 8 times in a row; then `HyperelasticConvergenceError` is raised with
the last converged load factor, its displacement and the residual history of the failed step.
There is no path following through a limit point (snap-through).

### Is the equilibrium stable?

Newton's method finds an equilibrium whether a body would stay in it or not. A column pressed past its buckling load
converges to the straight, shorter column, with the reaction of that shape; a real one is bent. After the last step the
tangent stiffness of the free nodes is therefore factored once more, with diagonal pivots, and the negative pivots are
counted: they are as many as its negative eigenvalues, the independent small motions that lower the potential energy
with the supports and prescribed displacements held. The count is `unstable_modes` of the result. With any,
`UnstableEquilibriumWarning` is given, and the result is the same as without the check.

- **What to do.** Add a small load to the side the body would bend to, a hundredth of the others to begin with and more
  if the shape stays the same, or solve a smaller load.
- **Only the state at load factor 1 is judged.** A body that is unstable at an earlier load factor and stable at the
  last one gets no warning, although it may have left the computed path there.
- **It is judged on this mesh.** Too stiff a mesh buckles too late: linear tetrahedra on few elements can hold a shape
  that ten-node ones leave ([how often](#stability)).
- **`unstable_modes` is None when the stability is not known**, and `stability_unknown` says why: `check_stability=False`,
  no memory for reading the factor, a factor that fails its check solve, or a state within rounding of a critical load.
  The last holds when an eigenvalue is closer to zero than 1e-14 of the diagonal; rounding moved the lowest one of slender bars by at most
  2e-16. For a bar 300 times as long as thick that is within 0.003 % of its buckling load; beyond 1,000 times, and for
  slender bars with a Poisson ratio of 0.4999, it can be a few percent to all of it. The [steady 3D FSI](fsi3d.md) does not judge its solid.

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
| `unstable_modes` | integer or None | 1 | small motions that lower the energy at load factor 1; 0 is stable, None not judged ([above](#is-the-equilibrium-stable)) |
| `residual_history`, `line_search_history` | K tuples | N, 1 | free-residual norms from the start of each step; accepted fractions (the first is the prescribed-increment predictor) |

Per-element values are constant on linear tetrahedra. On ten-node tetrahedra they are the
reference-volume means of the four integration points; the Cauchy stress mean is also taken over
the reference element, not the deformed one.

## Validation

Criteria H1–H7 (Neo-Hookean) were registered before the solver existed (E = 1e6 Pa, nu = 0.3 unless stated).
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

Measured again after the laws were written with `F - I` (post hoc), the verdict of H4c does not change: the last residuals are
1.8e-13 to 1.0e-12 for P1 and 1.2e-12 to 4.8e-12 for P2, and the smallest ratios 1.14 and 1.42.

H7 (reported, no criterion) is the locking table under Limits.

H5 independence: the scikit-fem script imports no openphysics package and has its own forms,
bases, assembly, Newton iteration and load stepping; only the mesh arrays come from `box_mesh`,
and the same author wrote both sides. The values were stored before the solver was written.

### Mooney–Rivlin and Ogden

Criteria S1–S10 were registered before the models were written. MR = `MooneyRivlin(c01_fraction=0.5)`;
OG = `Ogden(((1.0, 1.3), (0.0019, 5.0), (-0.0159, -2.0)))`, the relative weights of Ogden's 1972
rubber fit (0.63 : 0.0012 : -0.01 MPa). E = 1e6 Pa, nu = 0.3 unless stated. Test:
`tests/galerkin/test_hyperelastic_models3d.py`. Measured with one OpenBLAS thread under the
Haswell and SkylakeX kernels (the worse of the two).

| | Check | Criterion | Measured |
|---|---|---|---|
| S1 | uniaxial stress (dead traction 4e5 Pa), equibiaxial stretch 1.3, simple shear 0.5 on `box_mesh(1, 1, 1, 3, 3, 3)`, P1 and P2, against principal-stretch closed forms written in the test | displacement, F, P, S, sigma, W, energy and face resultant ≤ 1e-10 relative | MR ≤ 4.8e-15, OG ≤ 6.3e-15 |
| S2 | MR with `c01_fraction=0` against Neo-Hookean: material function at 20 F; simple shear and the H4c cantilever, P1 and P2 | bit for bit | identical |
| S3 | one Ogden term (1, 2) against Neo-Hookean: material W, P, A at 22 F; cantilever P1 and P2 | ≤ 1e-12 mu; displacement ≤ 1e-9, energy ≤ 1e-11 relative | 1.2e-15 mu; 1.2e-15, 3.0e-14 |
| S4a | P against dW/dF and A against dP/dF (h = 1e-6) at 20 random F, F = I, two equal and two nearly equal (1e-9) stretches; major symmetry of A | ≤ 1e-7; ≤ 1e-12 | P 4.1e-8, A 4.3e-10; ≤ 1.0e-16 |
| S4b | assembled tangent against central differences, five directions, P1 and P2 | ≤ 1e-6; symmetry ≤ 1e-12 | ≤ 2.1e-10; ≤ 1.5e-16 |
| S5 | Newton on the H4c cantilever, 5 steps | ln e_(k+1) / ln e_k ≥ 1.8 with full steps for every pair with e_k ≤ 0.1, e_(k+1) ≥ 1e-10 | MR P1 ≥ 1.801, OG P1 ≥ 2.270, OG P2 ≥ 1.862; **MR P2 registered, not met**: 1.660, 1.439, 1.351 (below) |
| S6 | small-load limit of `solve_elasticity_3d` (as H3) | d(1e-4) ≤ 1e-3; ratios in [8, 12.5] | MR, OG P1 1.27e-4, 1.25e-4, ratios 9.90, 9.99; P2 2.46e-4, 2.45e-4, 9.81, 9.98 |
| S7 | manufactured solution of H2, E = 1; MR and `Ogden(((1.0, 4.0), (-0.5, -2.0)))`, body force by a complex-step derivative of P written with integer powers of C | P1 (n = 4, 8, 16) L2 ≥ 1.85, H1 ≥ 0.90; P2 (n = 2, 4, 8) L2 ≥ 2.80, H1 ≥ 1.85, both pairs | MR P1 L2 1.973, 1.993, H1 0.983, 0.996; P2 2.959, 2.989, 1.951, 1.986; OG P1 1.977, 1.994, 0.983, 0.996; P2 2.961, 2.987, 1.951, 1.986 |
| S8 | default path: sha256 of every result array of 13 solver cases and the simcase example, against the commit before the models | identical per kernel | identical (Haswell, SkylakeX) |
| S9 | dead-load work and reaction work against the stored energy, P1, 64 steps | ≤ 1e-7 | MR 1.2e-10, 6.2e-10; OG 1.2e-10, 1.0e-9 |
| S10 | refusals of bad model parameters and of MR with a negative lambda' | refused | refused |

S5, measured. For MR on P2 the three pairs below 1.8 are the third update of steps 3 to 5, with
e_k = 0.072, 0.061, 0.052. The predictor of each step raises e to 31–41 and the first Newton
update brings it to 0.05–0.08, where the iteration is not yet in its quadratic range for this
material and mesh. The next pair of each of those steps gives 3.6 to 4.2, and every pair with
e_k ≤ 2e-2 gives at least 1.949; all updates are full steps. The criterion is kept as registered;
a post hoc test checks the pairs with e_k ≤ 2e-2 and pins the three below.

Eight injected defects were each caught: the MR tangent without its `F_iL F_kJ` term,
`lambda' = lambda`, the sign of the `-4 C01 ln J` stress, the Ogden divided difference replaced by
its diagonal value, unscaled Ogden weights, `M = mu`, an Ogden eigenvector index swapped in the
tangent (each by several tests), and a re-rounded Neo-Hookean stress on the default path (by the
S8 hash comparison, a measurement outside the test suite).

### Stability

Registered 2026-12-24, before the runs. 480 random bodies (blocks, columns, plates, plates with a hole, angles; the four laws, ν from 0 to
0.49; linear and ten-node tetrahedra, 207 to 1,398 free components; pressed, pulled or sheared, by prescribed displacements or by loads).
402 converged; the 78 others were refused. The reference is the sign of every eigenvalue of the free tangent, from a dense solve: 101
states were unstable, all of them pressed.

| Check | Criterion | Measured |
|---|---|---|
| HYa unstable, no warning | at most 5 % | 0 of 101 |
| HYb stable, warning | at most 5 % | 0 of 301; the count was right in all 402 |
| HYc another shape near the unstable one | reported | found for 72 of 101, **not found for 29** |
| HYd linear tetrahedra stable, ten-node ones on the same mesh not | reported | 28 of 160 |
| HYe time, from 5,000 unknowns on | at most 10 % of the solve | 10 load steps: 1.9 to 3.4 %; **1 load step: registered, not met**, 27 to 39 % |

**Slender bodies**, registered 2026-12-25, before the runs. The first version counted an eigenvalue above -1e-9 of the diagonal as zero.
That of a buckling mode falls with the fourth power of the slenderness, so buckled bars more than about 100 times as long as thick were called stable; the bodies
of the table above are too stout to show it. 240 new bars, 8 to 600 times as long as thick, ν from 0 to 0.4999, one end free or
both held, at 0.5 to 2.5 times the buckling load; 231 converged:

| Check | Criterion | Measured |
|---|---|---|
| unstable, called stable | none | 0 of 54 (the first version: 18) |
| stable, warning | at most 5 % | 0 of 177 |
| not judged | at most 5 % | 6 of 231, all within rounding of a critical load |
| the 402 bodies above again: missed, false, not judged | none | 0 of 101, 0 of 301, 0 of 402 |

- **HYc.** A small load along the lowest eigenvector (0.1, 1, then 5 % of the others) was added and taken away again. In 72 cases the body
  stayed in another equilibrium, always of lower energy. Its reaction, or its displacement along the load, differed by more than 1 % in 71 of
  them; the reactions by 45 % in the middle case. 17 of the 72 shapes were still unstable. In the other 29 the push led to no
  equilibrium that Newton's method could follow. 22 of these were driven by loads, under which a body can also collapse without another shape
  nearby, and 15 were St. Venant–Kirchhoff, which has no stiffness left in strong compression. For those the
  warning says that the state is unstable, and nothing here says what happens instead.
- **HYd.** The first-order mesh gives no warning in these 28 cases, because it is too stiff to buckle. `W-P1-LOCKING` of simcase has its reason to
  speak in 26 of them.
- **HYe.** The check costs one assembly and one factorization, 0.9 to 1.5 times the time of one of the solve's own. A solve in one load step makes only three or four, so its
  share is large there. Next: nothing is planned; `check_stability=False` leaves it out. Reading the factor adds memory for a moment (54,375 unknowns: from
  1,183 to 1,936 MB); without room for it the count is None.

## Limits

- **Parts that nothing holds are refused before the solve.** Every separate part, and every part that meets the rest only
  along a line or at a point, must be held by its supports; the `ValueError` gives the number of free motions. The rule
  is that of the [linear solve](elasticity3d.md).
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
  path following through limit points. The laws are compressible Neo-Hookean, Mooney–Rivlin,
  Ogden with the volumetric terms above and St. Venant–Kirchhoff (unstable in strong compression); there is no decoupled isochoric form, no other law
  (Yeoh, Arruda–Boyce, Gent), no per-region model and no fitting of the constants to test data.
- The `mechanics.hyperelasticity3d` document takes Neo-Hookean, Mooney–Rivlin and Ogden materials (`model`), not St. Venant–Kirchhoff.
- JAX and PyTorch values are refused (TypeError); there are no derivatives with respect to the inputs.
- One sparse LU factorization (SuperLU) per Newton update, on a 4-core Linux machine: H2's
  P1 n = 16 (14,739 unknowns) takes 13 s for four load steps, P1 n = 32 (107,811) 26 min and
  P2 n = 16 (107,811) 52 min; the H7 P2 20×4×4 cantilever (9,963) about 1 min for five steps.
  Large meshes are slow; there is no iterative solver. Those times are from before 2026-12-24. Since then the tangents
  of all but small and slender meshes are factored with diagonal pivots in a nested-dissection order made once from the
  node positions: one load step of a block with 11,000 nodes went from 33 to 12 s and from 0.95 to 0.78 GB. A factor
  that fails its pivot test or a check solve, or is of a system within 1e-12 of singular, is made again as before. Results change by rounding (at most 8e-13 of the
  largest value in the compared cases, with the same load steps and Newton iterations); below about 80 cells in the
  section of the mesh they keep their bits.
