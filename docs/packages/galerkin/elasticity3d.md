# Three-dimensional small-strain elasticity

[한국어](../../locales/ko/pages/packages/galerkin/elasticity3d.md)

Use `galerkin.elasticity3d.solve_elasticity_3d` with a conforming `Mesh3D` in metres.
This is a static isotropic linear elastic solve with P1 tetrahedra and three
Cartesian displacement components per node. Pass `youngs_modulus` in Pa
(E > 0) and dimensionless `poisson_ratio` (−1 < ν < 0.5) as scalars or mappings
covering every named material region.

The `prescribed_displacement` mapping takes `(node, component)` keys and
displacements in m. Components 0, 1 and 2 denote x, y and z. The constraints
must eliminate three translations and three rotations on each disconnected
component. Supply an optional constant Cartesian `body_force_density` in N/m³
and a `traction` mapping from exterior face tags to constant Cartesian vectors
in Pa. Omitted loads are zero. Traction is the force per area applied to the
body, so it can contribute to a support reaction on a prescribed component.

The result gives nodal `displacement` in m and symmetric element `strain`
and `stress` tensors with shape (T, 3, 3). Strain is total infinitesimal
strain with physical shear components. Stress is in Pa with tension positive.
The nodal `applied_force`, `reaction_force` and `residual_force` arrays are
(N, 3) in N. Residual is internal minus applied force. Reaction is the
force exerted by a constraint on the body and is zero on free components.

Validation covers uniaxial traction and Poisson contraction, simple shear,
force and moment balance, and three refinements of a quadratic manufactured
displacement. An independent scikit-fem P1 solve compares displacement, stress,
and reactions under both volume and surface loading.

## Linear solve

An operator of at most 10,000 free displacement unknowns, and every operator with a spring
interface, is factored once at construction (SuperLU, `scipy.sparse.linalg.splu`), as in earlier
releases, with the same results bit for bit. Above 10,000 unknowns, linear and ten-node tetrahedra
alike, nothing is factored at construction. Each right-hand side (a load, or the refinement that
bonded and ten-node solves make against the element stresses) is solved by an iteration:

0. It is entered only when every diagonal entry of the operator is at least 2^-960 (about 1e-289)
   and finite.
1. The operator and the right-hand side are scaled by powers of two, which is exact.
2. Conjugate gradients with the diagonal as preconditioner, from zero, until the recursively updated
   residual is at most `1e-13` of the right-hand side in the 2-norm.
3. The residual is computed from the operator and the solution, a correction is solved from it and
   added, and the result is accepted when that correction changed no unknown by more than `1e-10` of
   the largest unknown. Up to three corrections; all solves of one right-hand side together take at
   most `ceil(100 n^(1/3))` iterations (2,980 at 26,460 unknowns, 4,298 at 79,380).

The factorization of earlier releases is built once per operator, at the first of: a right-hand side
whose iteration is not accepted; the iterations summed over the operator's right-hand sides passing
`ceil(100 n^(1/3)) n / 10,000`; a check of the solve failing on an iterated result. From then on it
solves every right-hand side of that operator, and its result or refusal is final: the numbers are
those of earlier releases. A result does not say which path produced it. The test of step 3 is an
estimate, not a bound, and it is a statement about the iteration's results only.

Measured on 2026-12-01, one thread (4-core Intel Xeon 2.10 GHz, 15 GB, Linux, Python 3.12.3, NumPy
2.5.4, SciPy 1.18.1); no test asserts a time or a memory figure. "Error" is the largest difference in
displacement from the exact solution of the assembled system (the factorization refined with the
residual accumulated in extended precision), over the largest displacement. Bonded and ten-node
solves make two solves a call; their iterations are summed.

| Case | Free unknowns | Factorization (s) | Iteration (s) | Iterations (cap) | Last correction | Error | Stress error |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| Cube, 20^3 elements | 26,460 | 7.1 | 1.0 | 980 (2,980) | 1.2e-13 | 5.4e-15 | 6.1e-15 |
| Cube, 28^3 | 70,644 | 86 | 3.9 | 1,369 (4,134) | 1.1e-13 | 3.7e-15 | 6.2e-15 |
| Column 1:1:3, 20 x 20 x 60 | 79,380 | 59 | 6.5 | 1,839 (4,298) | 1.4e-13 | 4.2e-14 | 2.4e-14 |
| Ten-node cube, 10^3 | 26,460 | 18 | 5.0 | 2,753 (2,980 a solve) | 5.0e-14 | 1.5e-16 | 2.0e-15 |
| Two bonded half-cubes, 24 x 24 x 12 each | 45,000 | 24 | 4.0 | 2,246 (3,557 a solve) | 1.2e-14 | 1.4e-16 | 1.9e-15 |

Every solve of the table took one correction and no factorization, under NumPy's default and
baseline CPU dispatch and under OpenBLAS's Haswell kernels alike.

Where the iteration is not accepted, the solve costs the iterations of the cap on top of the
factorization. Bodies much thinner than long and a Poisson ratio near 0.5 are such cases (same
machine and date; seconds of the iteration before the factorization, then of the factorization):

| Case | Free unknowns | Iteration, then factorization (s) |
| --- | ---: | --- |
| Cube with a Poisson ratio of 0.49, 0.499, 0.4999 | 26,460 | 3.1 to 3.4, then 6.7 to 7.8 |
| Cantilever 10:1, 100 x 10 x 10 elements | 36,300 | 4.8, then 6.4 |
| Cantilever 30:1, 150 x 5 x 5 | 16,200 | 1.8, then 0.16 |
| Plate 100:1, 60 x 60 x 2 | 32,940 | 3.7, then 1.9 |
| Two-layer strip 2400:1, 1200 x 1 x 2 | 21,600 | 2.0, then 0.05 |

## Limits

- The factorization's own answer is not exact on thin bodies. Against the exact solution of the
  assembled system, measured as above: the 100:1 plate 3.4e-9 of the largest displacement, the 30:1
  cantilever 1.6e-10, the 10:1 cantilever 1.7e-11, the 2400:1 strip 2.1e-4 (3.3e-4 for the same shape
  given in micrometres). These are the results of earlier releases and are not changed.
- Ten-node tetrahedra have no memory guard: the factorization needed 4.4 GB at 70,644 unknowns
  (measured 2026-11-29), and it is built whenever the iteration is not accepted.
- A Young's modulus so small that the operator's diagonal is below 2^-960 is not iterated. There the
  factorization answers as before: on a 14,739-unknown cube it solves down to 1e-303 Pa (1.3e-8 from
  the answer at an ordinary modulus there, 2.9e-12 at 1e-300 Pa) and refuses 1e-305 Pa and smaller.
- Above 10,000 unknowns the same machine, library versions and thread count give the same bits; other
  machines and thread counts give results that differ in the last digits. macOS and Windows were not
  measured.

For a bond with finite normal and tangential stiffness, see [linear elastic interfaces](elastic_interface3d.md).
