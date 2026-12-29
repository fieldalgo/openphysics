# Three-dimensional small-strain elasticity

[한국어](../../locales/ko/pages/packages/galerkin/elasticity3d.md)

Use `galerkin.elasticity3d.solve_elasticity_3d` with a conforming `Mesh3D` in metres.
For orthotropic and anisotropic solids pass `elasticity_tensor`
([anisotropic solids](anisotropic_elasticity3d.md)). This page is the static isotropic linear elastic solve with P1 tetrahedra and three
Cartesian displacement components per node. Pass `youngs_modulus` in Pa
(E > 0) and dimensionless `poisson_ratio` (−1 < ν < 0.5) as scalars or mappings
covering every named material region.

The `prescribed_displacement` mapping takes `(node, component)` keys and
displacements in m. Components 0, 1 and 2 denote x, y and z. The constraints
must eliminate three translations and three rotations on each disconnected
component. Supply an optional Cartesian `body_force_density` in N/m³, one
constant vector `(3,)` or one vector per tetrahedron `(T, 3)` (a NumPy array,
for instance a density times an acceleration that differs between regions),
at element order 1 and 2, curved elements included, and a `traction` mapping from exterior face tags to constant Cartesian vectors
in Pa. Omitted loads are zero. Traction is the force per area applied to the
body, so it can contribute to a support reaction on a prescribed component.

A traction value may instead be a callable `field(points, outward_normals) -> (Q, 3)` in Pa, as in
the 2D API: it is called once per tag with the (Q, 3) quadrature points of every face of the tag
and the unit outward normals there (taken from the tetrahedron that owns each face, whatever the
face winding), and must return finite real values of exactly that shape. On P1 and on
straight-sided P2 (`QuadraticMesh3D`) faces the loads `sum N_i t` are integrated with Dunavant's
12-point rule, exact for polynomials of degree 6 on a triangle: exact for a traction of degree up
to 5 on P1 faces and up to 4 on P2 faces. Constant vectors keep their closed-form loads. Harmonic
solves (`structural_harmonic3d`) take constant amplitudes only.

The result gives nodal `displacement` in m and symmetric element `strain`
and `stress` tensors with shape (T, 3, 3). Strain is total infinitesimal
strain with physical shear components. Stress is in Pa with tension positive.
The nodal `applied_force`, `reaction_force` and `residual_force` arrays are
(N, 3) in N. Residual is internal minus applied force. Reaction is the
force exerted by a constraint on the body and is zero on free components.

Validation covers uniaxial traction and Poisson contraction, simple shear,
force and moment balance, and three refinements of a quadratic manufactured
displacement. An independent scikit-fem P1 solve compares displacement, stress,
and reactions under both volume and surface loading. Mixed boundaries with a
callable traction on one face and exact displacements on the other five are
checked against the Kelvin and Boussinesq fields of `refsol.elasticity3d`:
convergence orders P1 L2 >= 1.8 and H1 >= 0.9 (12 to 24 cells per side), P2
L2 >= 2.7 and H1 >= 1.8 (6 to 12), and patch tests with a linear and a
quadratic displacement.

Four-node tetrahedra are too stiff for a slender or thin solid: with fewer than 6 across the thickness, deflections come out
too small and frequencies too high, and the solver [warns](slender_solid3d.md).

## Linear solve

An operator of at most 10,000 free displacement unknowns, every operator with a spring interface,
and every body that reaches further from its supports than 3.5 times its thickness, is factored once
at construction (SuperLU, `scipy.sparse.linalg.splu`, with the symmetric ordering of
[factor ordering](#factor-ordering); an operator with a spring interface keeps SciPy's defaults). The reach is taken for each displacement component: the largest distance from any node
to the nearest node where that component is prescribed. The largest of the three, divided by the
smallest extent of the mesh's bounding box, is the reach, over the whole mesh, bonded bodies
included: 6 for a 6:1 cantilever, 100 for a 100:1 plate held on one edge, 1 for the same plate held
on its large face. A constraint on one component alone (a symmetry plane, plane strain, a roller)
does not shorten the reach of the others. An operator is also factored at construction unless every
supported component of the mesh is one rigid body: elements are joined through common faces, and
two groups of elements are joined when the nodes they share (the nodes of a bonded interface, which
identifies the nodes of coincident triangles, count as shared) include three that are not on one
line. A part that hangs on the rest by one node or along one edge leaves the operator singular
although every component is supported, unless something else holds it. On both paths, before any
operator is factored or iterated, a component of several such parts is therefore checked exactly: the
displacements without strain energy are one rigid motion per part, equal at the nodes parts share
(tied nodes, and the nodes of a spring interface, whose two stiffnesses are positive, counted as one)
and zero on the prescribed components, and the component is accepted only when these have rank
6 × (parts) (tolerance 1e-9 on coordinates over the component's extent, each part about its own
centre: the system and tolerance of simcase's `mechanics.thermoelastic3d` supports check). Otherwise
it is refused with a `ValueError`, "component c has unconstrained rigid-body modes: k free motion(s)
of parts that meet the rest only along a line or at a point". Earlier releases factored such a model
and returned what the factorization gave: "singular supported elastic system" for a part on one
node, but displacements of 1e10 m without an error for a tetrahedron on one edge of a cube. A part
held by its own supports, by a face, or by two hinges that fix its turns (the ring of two parts on
parallel edges apart) is solved as before, byte for byte. Whether the iteration is entered still
depends on the count on perfect ties alone, as before: a model whose parts are several but held is
factored at construction. Otherwise, linear and ten-node tetrahedra alike,
nothing is factored at construction. Each right-hand side (a load, or the refinement that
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
   While the factorization below can follow, the first solve gets at most three fifths of that number:
   one that needs more leaves its correction, which takes about as many iterations again, too few.
4. When all three corrections fail that test, up to three more are taken under the same test, each
   from the residual computed as if in twice the working precision: every product of the operator split
   exactly (Dekker) and every row summed by Sum2 (Ogita, Rump and Oishi 2005), in double operations only
   and in a fixed order, so the result is the same on every platform. In working precision the residual's
   own rounding, about eps (|K| |x|), limits how small a correction can get, and on stiff second-order
   systems that floor lies above `1e-10`. A result accepted by one of the first three corrections is
   unchanged, bit for bit; the steady heat solve takes no such correction.
   Measured on 2026-12-23 (one thread, AMG preconditioner): a 67,350-unknown second-order chip whose
   ordinary corrections stalled at 1.7e-9 to 3.8e-9 was accepted after two accurate corrections (the
   second 8.4e-17), equal to the exact solution of the assembled system, where the factorization that
   followed before was 5.1e-9 from it; an accurate residual took 0.4 to 0.6 s there, the ordinary one
   0.01 s.

The factorization of earlier releases is built once per operator, at the first of: a right-hand side
whose iteration is not accepted; the iterations summed over the operator's right-hand sides passing
`ceil(100 n^(1/3)) n / 10,000`; a check of the solve failing on an iterated result. From then on it
solves every right-hand side of that operator, and its result or refusal is final: the numbers are
those of earlier releases. A result does not say which path produced it.

A result obtained by the iteration has passed the correction test of step 3: one more solve on the
residual of the assembled system changed no displacement component by more than `1e-10` of the
largest. The test is an estimate, not a bound, and the error of an accepted result follows its last
correction: a 13,872-unknown cube of two layers, the free one at 200 GPa and the held one 20,000
times softer (200 GPa / 20,000), under a thermal strain, is accepted with a last correction of 4.6e-11 and a displacement
4.3e-11 from the exact solution of the assembled system (stress 2.8e-13); the factorization of
earlier releases is 1.5e-10 from it on the same system (stress 1.3e-12). With a body force and a
contrast of 27,000 (held layer 200 GPa / 27,000) the iteration is accepted at 2.3e-11 with 2.9e-11 (stress 7.9e-11) where the
factorization is at 3.4e-10 (stress 4.6e-10), and at 20,000 and 30,000 it is not accepted (measured
2026-12-01, NumPy's default dispatch). These rows belong to those moduli: with the
held layer at 200 GPa and the other one stiffer by the same factors the numbers differ. With the stiff
layer held and the free one softer the same contrasts give 3e-15.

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

The reach is a choice of path for speed only: on either side the result is an accepted iteration or
that of earlier releases. It was set from these observations (same machine and date, 20,000 to
38,000 unknowns of linear tetrahedra, seconds for construction and one solve, rule against earlier
releases, before the reach was part of the rule):

| Case | Reach | Iterations (cap), accepted | Iteration path (s) | Factorization at construction (s) |
| --- | ---: | --- | ---: | ---: |
| Plate held on its large face, 2:1 to 100:1 | 1 | 881 down to 103 (2,723 to 3,224), yes | 0.7 to 2.0 | 1.3 to 7.5 |
| Cantilever 3:1, 4:1, 5:1, 6:1 | 3, 4, 5, 6 | 1,572, 1,822, 2,072, 2,249 (about 3,100), yes | 2.2, 2.7, 3.0, 2.9 | 6.5, 7.1, 6.3, 5.7 |
| Cantilever 7:1, 8:1, 10:1 | 7, 8, 10 | the cap, no | 9.1, 9.0, 6.7 | 5.3, 5.7, 3.8 |
| Plate held on one edge 4:1, 6:1, 8:1 | 4, 6, 8 | 1,777, 2,188, 2,850 (about 3,050), yes | 2.3, 2.9, 3.6 | 5.4, 3.6, 3.5 |
| Plate held on one edge 10:1 | 10 | the cap, no | 4.6 | 2.0 |
| Two bonded layers held on the lower layer's edge, 3.5:1 and 5:1 (two solves a call) | 3.6, 5.0 | 3,139 and 3,568 in two solves, yes | 3.5, 3.8 | 4.4, 2.8 |
| Ten-node cantilever 3:1, 3.5:1 (two solves a call) | 3, 3.5 | 3,853, 3,713 in two solves, yes | 8.4, 5.5 | 16.7, 5.9 |

Computing the reach (three nearest-neighbour searches) took 10 to 30 ms at 11,000 to 24,000 nodes, and counting the rigid parts 8 to 60 ms at 25,000 to 144,000 tetrahedra and about 2 s at two million (two tied bodies, 362,952 nodes). What the reach does not see still enters the
iteration and, when it is not accepted, costs up to the iterations of the cap before the factorization
(three fifths of them when the first solve does not converge within that; the table above and the times
below were measured before that limit, when such a solve ran to the cap):

- a Poisson ratio toward 0.5. A 26,460-unknown cube is accepted at 0.40, 0.45 and 0.48 (1,257, 1,665
  and 2,510 of 2,980 iterations) and not at 0.49, where the solve took 11.0 s against 10.1 s;
- a shape whose thinness the bounding box does not show (a block with a long thin fin), or whose
  material path to the support is longer than the straight distance (a U shape).

### Optional AMG preconditioner

`solve_elasticity_3d(..., preconditioner="amg")` and `solve_thermoelasticity_3d(..., preconditioner="amg")`
replace the diagonal preconditioner of step 2 by one V-cycle of smoothed-aggregation algebraic multigrid
from [PyAMG](https://github.com/pyamg/pyamg) (MIT), an optional dependency: `pip install "galerkin[amg]"`.
Without it the call raises `galerkin._amg.AMGUnavailableError`, an `ImportError` that names the extra;
the default `"diagonal"` never imports PyAMG. Any other value raises `ValueError`.
galerkin applies PyAMG's hierarchy itself: the same smoothers, transfers and coarse solve, giving the vector
PyAMG's own preconditioner gives, bit for bit, but without the two residual norms PyAMG computes around a single
cycle (7 to 16 % of the cycle on a 263,016-unknown system). With `OPENPHYSICS_GALERKIN_THREADS` above 1, a
level's residual, restriction and prolongation (levels of at least 20,000 rows) are split by rows over the
threads, with the same bits; the Gauss-Seidel sweeps stay serial.

Only the preconditioner changes. With the default `direct_fallback=True`, which operators are iterated (more than 10,000 free unknowns, no
spring interface, a reach of at most 3.5, one rigid body per supported component), the scaling, the
correction test, the summed-iteration budget and the factorization fallback are those above, so a result
is accepted on the same terms. The cap is `ceil(100 n^(1/3))` but at most 2,500 iterations (three fifths
of it, 1,500, for the first solve while the factorization can follow), and the budget is that cap times
n / 10,000: an AMG iteration costs far more than a diagonal one, and at the diagonal's cap (5,994 at
215,000 unknowns) a system that is not accepted took about half an hour to say so. Measured second-order
CAD solves accepted by AMG took 204 to 701 iterations in all over two right-hand sides (18,759 to
973,038 unknowns; 701 on a 629,364-unknown part), so the first solve's limit is at least twice the largest. Elsewhere the solve is the factorization and gives the same
bits as without the option. Linear and ten-node tetrahedra alike; the hierarchy is built once per
operator and serves every right-hand side of it (the two solves of a bonded or ten-node call).

The hierarchy is built on the operator before the supported components are removed, with each
supported row and column replaced by a unit row scaled to its diagonal entry, so every node (every
group of tied nodes) keeps its block of three unknowns also where a support holds only some components
(a roller, a symmetry plane); the free residual is embedded with zeros on the supported components and
the V-cycle's free components are returned. The near-null space is the six rigid-body modes (three
translations, three rotations about the mean node, scaled by the largest extent). The other options are
those of the heat solve's AMG preconditioner ([3D heat](thermal3d.md#optional-amg-preconditioner)):
symmetric strength of connection with threshold 0, standard aggregation, Jacobi prolongation smoothing
with `omega = 4/3` and `weighting="local"` (no random number), symmetric block Gauss-Seidel smoothing,
at most 10 levels, a pseudo-inverse coarse solve. Two fresh single-thread processes give the same bits.

On ten-node tetrahedra (`QuadraticMesh3D`, `CurvedMesh3D`, also bonded, per group of tied nodes) the
preconditioner is a two-level cycle instead (`galerkin._amg.two_level_elastic_preconditioner`). Its coarse
space is the first-order field of the vertices: an interpolation I keeps a vertex's value and gives an edge
node the mean of its edge's two vertices. One cycle, from zero, is one forward block Gauss-Seidel sweep
(3 x 3 node blocks) on the ten-node operator, the residual taken to the vertices by I^T, one V-cycle of the
hierarchy above (the same options and rigid-body modes, at the vertices) built on the vertex operator
I^T A I, its correction brought back by I, and one backward sweep. The backward sweep is the transpose of
the forward one and the V-cycle is symmetric positive definite, so the cycle is too, as conjugate gradients
need; on a curved mesh the edge nodes are off the midpoints and the vertex field is only close to first
order, which changes the rate, not the symmetry. The cycle copies the operator once, scaled and with the
supported rows replaced in place, and keeps that copy in blocks of 3 x 3; the hierarchy of the ten-node
operator itself, with its own transfer operators, is no longer built. `test_elasticity3d_amg_two_level.py`
writes the cycle out as a matrix on small straight, curved and bonded meshes (a face held fully, one held in
one component) and checks that it is symmetric to 1e-12, positive definite, and that the eigenvalues of the
cycle times the operator lie in (0, 1]. Where the cycle's iteration is not accepted, what follows is what
followed before: the factorization, or the refusal without it.

Measured on 2026-12-14, one thread (4-core Intel Xeon 2.10 GHz with AVX-512, 15 GB, Linux x86_64,
Python 3.13, NumPy 2.5.4, SciPy 1.18.1, PyAMG 5.4.1), each run in a fresh process. "Cube" is a 10 mm
steel cube held on one face under a body force and a traction on the opposite face; every AMG run took
one correction and no factorization; where the exact solution of the assembled system was computed (up
to 104,544 unknowns) the displacement is within 1.0e-14 of it, the stress within 1.4e-14. Seconds are construction plus the solve with the field recovery; the AMG setup is
included. No test asserts a time or a memory figure.

| Case | Free unknowns | Iterations, diagonal | Iterations, AMG (levels) | Diagonal (s) | AMG (s) | AMG setup (s) | Factorization (s) | Peak RSS AMG / factorization (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cube 16^3 | 13,872 | 914 | 56 (3) | 0.7 | 0.9 | 0.13 | 1.5 | 242 / 322 |
| Cube 24^3 | 45,000 | 1,365 | 77 (4) | 3.2 | 3.9 | 0.42 | 23.0 | 591 / 1,117 |
| Cube 32^3 | 104,544 | 1,807 | 82 (4) | 9.1 | 9.6 | 1.06 | 198.1 | 1,266 / 4,374 |
| Cube 40^3 | 201,720 | 2,244 | 94 (4) | 33.6 | 27.8 | 2.92 | did not fit in 12 GiB | 2,384 / – |
| Cube 48^3 | 345,744 | 2,684 | 106 (4) | 63.8 | 50.0 | 4.66 | did not fit in 12 GiB | 4,049 / – |
| Lamé cylinder quarter, rollers, 24 x 48 x 24 | 88,175 | 1,853 | 88 (4) | 7.9 | 9.7 | 1.33 | 121.4 | 1,087 / 3,590 |
| Ten-node cube 8^3 (two solves) | 13,872 | 2,216 | 117 (4) | 2.3 | 1.6 | 0.05 | 3.7 | 168 / 318 |

The ten-node row's AMG columns are the two-level cycle, measured on 2026-12-24 on the same kind of machine with Python 3.12
(median of three fresh processes; the levels count the ten-node level and the three of the vertex hierarchy). On that machine
the hierarchy of the ten-node operator used before gave 182 (3) iterations, 3.0 s, a setup of 0.26 s and 199 MiB.

The iterations drop by 10 to 25 times, but one V-cycle costs about as much as 20 to 25 diagonal
iterations here, so the AMG solve is faster than the diagonal one only from about 200,000 unknowns on;
its peak memory is that of the diagonal iteration within 1 % on the cubes from 24^3 on. The AMG count grows with the mesh more slowly
than the diagonal one (56, 77, 83, 94, 106 from 13,872 to 345,744 unknowns, a factor of 1.89, against
2.9 for the diagonal) but is not constant: the preregistered weak-scaling criterion, at most 1.6 from
16^3 to 48^3, is **not met**. Over OpenBLAS's Haswell, SkylakeX, Sandybridge and Nehalem kernels with
one and four threads the counts differ by at most one; `test_elasticity3d_amg.py` holds them to
`ceil(1.1 x` the largest`)`.

Faults injected in the hierarchy are caught by those bounds on the cubes of 16^3 and 32^3: the rotations
left out of the near-null space (94 and 134 iterations against bounds of 62 and 92), a weak smoother
(171, 282) and the heat solve's hierarchy (one constant vector, block size 1: 188, 366). Block size 1
with the six rigid-body modes is **not** caught (60 and 88): it costs only 7 % and 6 % more iterations
here, so the tests do not tell a block-3 hierarchy from a scalar one. The nearly incompressible cube
(Poisson ratio 0.499, 13,872 unknowns), where the diagonal iteration reaches its cap, is accepted
with AMG after 418 iterations. Against closed forms the AMG result and the factorization's have the same
error: Kelvin's point force (10,125 unknowns, all boundary nodes prescribed) 1.17e-6 of 0.094 m, the
Lamé thick cylinder in plane strain with roller supports (11,687 unknowns) 0.0171 of 0.953 m, the two
differing by 5e-17 and 5e-14. PyAMG has wheels for Linux x86_64, macOS and Windows x86_64, not for Linux
aarch64, Windows ARM64 or Python 3.15. macOS and Windows were not run.

### The second solve of a ten-node call (`refinement`)

A bonded or ten-node call solves twice: the load, then the imbalance that the element stresses of that solution leave.
On ten-node tetrahedra solved by iteration, an imbalance whose 2-norm is at most 1e-13 of the load's is not solved: that
is what the iteration may leave in the load's own solve, and the second solve costs as much as the first. Every check on
the result is made as before, with the same numbers. **It is still one check fewer:** the second solve would have
corrected an error of the first, or refused it. An error that bends the body leaves an imbalance above the bound and is
solved; one that moves a loosely held body almost as a whole may stay unseen up to 3e-8 of the largest displacement (6e-9
on two bonded bars, 1e-9 on two layers, 3e-8 on a bonded package, by calculation). For such an error to stay, the test of
the load's own corrections (1e-10) must be deceived as well; none was seen in a solve that ran normally. `Elasticity3DResult.refinement` is `"skipped"` then, `"solved"` where the second
solve was made (always with a factorization, on linear tetrahedra and with a larger imbalance) and `None` without one.
On chip packages and a disc the displacement moves by at most 2e-10 of the largest and the stress by at most 4e-12. The
net force on a bonded interface that is 1e-8 of the thermal forces beside it is then right to 2e-5 of itself, not 2e-8.

`correction=True` (`solve_elasticity_3d`, `solve_thermoelasticity_3d`, `ThermoelasticOperator3D`) asks four-node
tetrahedra without bonded interfaces for the same second solve, which they otherwise skip; elsewhere it changes nothing.
The result differs from the uncorrected one at rounding level. On a stiff, nearly incompressible solid it matters: a
cantilever 50 x 10 x 1 mm at Poisson ratio 0.49 left a residual of about 1e-8 of the load after one factorization
(where |K||u|/|f| was 5e7), and its work 1.3e-9 off, against about 1e-15 corrected, in the same time.

### AMG only where the diagonal does not converge (`"diagonal_then_amg"`)

`preconditioner="diagonal_then_amg"` iterates with the diagonal first. Where that iteration does not converge within its
cap, the right-hand side is solved once more from zero with the AMG preconditioner above, on the same terms and under
AMG's cap, before the factorization is built. What the diagonal solves keeps its bits, and so does what the
factorization solves after both; a correction refused with iterations left goes to the factorization as without the option. Later
right-hand sides of the same operator start with AMG, except in `ThermoelasticOperator3D`, whose every solve starts
as a new one would. The option needs PyAMG as `"amg"` does. `solver_path` names the preconditioner that solved, with
the iterations of both.

It can be slower on a small, nearly incompressible model, whose factorization is cheap: a cube of 45,000 unknowns took
30 s against 21 s with the diagonal and a factorization at Poisson ratio 0.499, and 11 s against 18.5 s at 0.49 (one run
each). It is also slower for one operator solved at many temperatures where the diagonal never converges: every solve
then takes both iterations, and without the option all but the first reuse the factorization.

Studio's first-order CAD structures solved once take it from 262,116 free unknowns on (`simcase.structure3d.AMG_FROM_FREE`)
and the diagonal with a factorization below: the smallest measured size from which AMG was never more than 10 % slower
on any measured model, the slowest of three runs each. NIST CTC-05 sets it: AMG took 1.64, 1.40 and 1.18 times the
factorization's time at 139,227, 190,656 and 210,552 free unknowns, 1.01 at 262,116 and 0.68 at 374,655. A cube at
Poisson ratio 0.49 favoured AMG from 45,000 (0.72; 0.28 at 147,852, where the factorization took 6.0 GB against 0.8 GB),
and its factorization did not fit 8 GB at 267,300 and 438,204; NIST FTC-11 and a thin plate stayed within 10 %
throughout. Below the threshold a compact body therefore factors at a cost AMG would beat.

Studio's first-order CAD structures use it where PyAMG loads and the run solves its structure once. A coupled
thermo-elastic run, which solves it at every iterate, keeps the diagonal and one factorization.

### One question at a fixed iteration (`first_pause`)

`first_pause=(iterations, decide)` asks `decide(norms, target)` once, at that iteration of the first
conjugate-gradient run of a system that is iterated, with the residual norms of its iterations so far and the norm
the run must reach. `True` stops the run there and factors the system, as a run that does not converge would be
factored, before any AMG rescue; anything else lets the run go on from where it is, to the same iterations and the
same bits as without the question. It is never asked where the system is factored at once (at most 10,000 free
unknowns, a reach over 3.5, a spring interface), where that run converges or stops first, or with
`direct_fallback=False`; it is for a `Mesh3D` only. `solver_path` then reads the diagonal, the iterations up to the
pause and a factorization. `solve_thermoelasticity_3d` and `ThermoelasticOperator3D` take the same question
([3D thermoelasticity](thermoelasticity3d.md)). Studio's first-order CAD structures, with a temperature or without,
take it to decide by a count of the factorization whether factoring is cheaper
([CAD document version 16 section 25](../simcase/cad_document_v16.md)).

### A question before a factorization (`before_factorization`)

`before_factorization(unknowns)`, on ten-node elements, is asked right before a factorization of more than 10,000 free
unknowns begins, for a caller that must know its memory first. `False`: nothing is factored, as with
`direct_fallback=False` from there on: a body that reaches far is iterated, and one whose iteration was not accepted
is refused. Any other answer lets it begin. With the question, a body that reaches far and whose Cholesky factor is
refused (a nearly singular system) is iterated before the general factor is made, which takes several times the memory;
without it that factor follows at once. A Cholesky factor that is accepted, and an iteration, give the same bits as
without the question. A mesh too thin for the Cholesky factor is asked and then factored as before.
It is asked once: the answer also covers the general factor that follows a refused Cholesky factor,
whose larger memory a count of the Cholesky factor does not include. A system that cannot be
iterated (a spring interface, or parts joined by less than a face) is factored without the question.
`solve_thermoelasticity_3d` takes the same question. Studio's second-order CAD structures count the factorization's
memory with it ([CAD document version 16 section 32](../simcase/cad_document_v16.md)).

### Which path a solve took (`solver_path`)

Each `Elasticity3DResult` of `solve_elasticity_3d`, `solve_thermoelasticity_3d` and
`ThermoelasticOperator3D.solve` has `solver_path`, a read-only `{preconditioner, iterations, factorized}`:
the iteration's preconditioner (`"diagonal"` or `"amg"`, `None` when nothing was iterated), its iterations
over the solve's right-hand sides, and whether a factorization solved the system (a small system, a body
whose supports reach far, or the fallback after an iteration that was not accepted). It only reports:
every other field is the same, bit for bit.

### Rounding in slender bodies

In a body much longer than it is thick, the assembled stiffness carries rounding that its own residual does not
show: the solution can be wrong while the residual is small. A factored solve therefore computes the forces of the
element stresses, from displacements relative to each element's first node, and solves once more with what is out
of balance. The size of that correction measures the error. Up to 1e-8 of the largest displacement and 1e-6 of the
largest strain among similar elements (one region, one connected body, sizes within a factor of two) linear tetrahedra keep the first
answer to the bit. Above, the correction is applied and repeated, at most 30 times. A solve with more than 1e-4 of the
displacement or 1e-2 of the strain still to correct is refused: "rounding leaves the displacement unresolved".

Each result has `relative_rounding_estimate` and `relative_strain_rounding_estimate`, the two sizes of the last
correction. Where the corrections shrink slowly, those that would follow add up to more than the last one; the estimate is then
their sum at the ratio of the last two. The check costs one more solve per right-hand side: nothing next to a factorization, but twenty small heat loads
on one `ThermoelasticOperator3D` of 7200 unknowns took 0.8 s instead of 0.3 s. They are `None` where rounding was not checked: linear tetrahedra and hexahedra solved by the
iteration, ten-node solves whose `refinement` is `"skipped"`, and solves with JAX or PyTorch values. The strain's is there because the motion of a large body hides the
error of a small part: with a whisker 1e-4 of the size of the soft block under it, the uncorrected strain of the
whisker was 6 % wrong with a displacement estimate of 5e-8.

Where the correction settles depends on the factor, hence on the unit and the processor, and on the Poisson ratio.
Cantilevers and bars held at both ends were solved at random lengths of 1000 to 10,000 thicknesses, in metres and in
millimetres, with six OpenBLAS kernels. The shortest one refused in this sample and that of a separate review, on ten-node
tetrahedra or 27-node hexahedra (a shorter one is possible):

| Poisson ratio | 0 | 0.3 | 0.45 | 0.49 |
|---|---|---|---|---|
| Length / thickness | 3874 | 3739 | 3181 | 2108 |

These bars have one cell across the section. With 2 × 2 or 3 × 3 cells across, ten-node tetrahedra are refused earlier: in a separate review 13 of 655
bars of 800 to 3500 thicknesses, the shortest at 2829.

Linear tetrahedra were never refused. The criterion that nothing up to 3000 is refused is **registered, not met** at a Poisson
ratio of 0.49 and, with more than one cell across, below it too (with one cell across it holds up to 0.45), and the criterion that metres and millimetres are decided alike is **registered, not
met** beyond the lengths of the table. An earlier version of this page gave 5000 as the reliable length; that was wrong: at 5000,
54 of 192 solves on second-order cells were refused, and the accepted ones were up to 6.0e-5 off.

An accepted answer can be off by a little more than the limit of 1e-4. Of 19,717 accepted here, 199 were more than 2e-7 off, at
most 9.3e-5 (length/thickness 3579, Poisson ratio 0.49); up to 3000 at most 3.1e-5, and about 1e-8 with a Poisson ratio of
0.45 or less. The review's 10,822 accepted answers held one that was 1.14e-4 off, with an estimate of 5.7e-5 (length/thickness
5401, Poisson ratio 0.49). Read the estimate: where the error was above 1e-9 it was at most 1.2 times the estimate but for that
one answer, where it was 2.0 times. It is not a strict bound.

Bars of 40 cells under their own weight, where solved, against the same mesh solved in 50-digit arithmetic, largest error of the
displacement over cantilevers and bars held at both ends, in metres and in millimetres, Poisson ratio 0.3, one kernel:

| Length / thickness | Linear tetrahedra, before | after | Ten-node tetrahedra, before | after |
|---|---|---|---|---|
| 1000 | 7.2e-7 | 8.3e-9 | 3.0e-6 | 1.8e-13 |
| 3000 | 5.9e-6 | 5.9e-15 | 8.5e-3 | 1.9e-12 |
| 5000 | 1.6e-5 | 7.0e-15 | 2.7e-2 | 5.4e-12 |
| 10000 | 9.0e-5 | 7.7e-15 | 9.6e-2 held at both ends; the cantilever meaningless | 7.3e-12; the cantilever is refused |

At other lengths and Poisson ratios and with other kernels more can be left, as above. This is rounding only. Linear tetrahedra still lock in bending, and the correction does not change that.

`estimate_large_deflection=True` adds an estimate of what linear theory leaves out of the deflection, on the factor of the
solve: [large deflection](large_deflection.md#inside-the-solve).

### Without a factorization (`direct_fallback=False`)

`solve_elasticity_3d` and `solve_thermoelasticity_3d` take `direct_fallback`, `True` by default: the
solve described above. With `False`, an operator of more than 10,000 free unknowns is solved by the
iteration alone, whatever its reach from the supports, and nothing is factored at any point. The call
raises `ValueError` ("the elastic system of N unknowns was not solved: …, and direct_fallback is off, so
nothing was factored") when a right-hand side is not accepted (the cap, the correction test, or a
check of the solve on an iterated result) and, at construction, when the operator cannot be given to
the iteration (a spring interface, or parts joined by less than a face). At or below 10,000 free
unknowns the argument changes nothing: the operator is factored and the results are the same bytes.
A value that is not a bool is a `TypeError`.

It is for a system too large to factor, where the alternative is no answer. What the rows above show
still holds: a body that reaches far from its supports converges slowly (cantilevers of 7:1 and more
reach the cap in that table), so such a model is refused after the iterations of the cap instead of
being factored.

The two options combine: `preconditioner="amg"` with `direct_fallback=False` preconditions that
iteration with AMG and still never factors (`test_elasticity3d_direct_fallback.py` checks the
refusal and that nothing is factored). The AMG measurements above are all within a reach of 3.5;
AMG on a body that reaches further, which only `direct_fallback=False` iterates, is not validated.
simcase's static 3D kinds pass `False` above their
[factored bound](../simcase/mechanics_thermoelastic3d.md#limitations).

### A time limit for the iteration

`galerkin.elasticity3d.iteration_time_limit(duration=...)` is a context manager. Inside it, the
conjugate-gradient iteration of an elastic solve built in the same thread (`solve_elasticity_3d`,
`solve_thermoelasticity_3d`, every right-hand side) stops once its solve cannot end within `duration` seconds
of entering the context. That is judged by a lower bound on the time it still needs: every conjugate-gradient
call after the first takes at least 0.6 of the first call's time, and a solve makes at least four calls (two
right-hand sides, each solved and corrected at least once). The bound is checked every 10 iterations. A stopped
iteration is not accepted, so it is factored instead. With `direct_fallback=False`, the `ValueError` says "the
iteration would not have finished before its deadline (after k iterations in e s it needed at least b s)" and
carries `iteration_stopped` `{elapsed_s, at_least_s, iterations}`. `duration=None` means no limit. A `str` is
a `TypeError`, and a negative or non-finite value is a `ValueError`. A solve that ends within the limit gives
the same bytes as one without the context.

The two numbers come from eleven accepted order 2 CAD solves with AMG, from 18,759 to 514,227 unknowns
(`tests/galerkin/data/spd_time_budget_p2.json`). Every call after the first took at least 0.89 of the first
call's iterations. With the limit set to each solve's own end, the bound with 0.6 never stops any of them
(`test_spd_time_budget.py` replays every checkpoint). At every checkpoint the time the bound predicts is at most
0.855 of the time that was actually left, in every call, so it has at least 14 % margin wherever it could stop. Five
further models that were not used to choose 0.6 (34,000 to 127,000 unknowns) stay at or below 0.763. A larger share stops some of the short ones early (0.85
overshot by 10 %). The bound says when a solve cannot finish, not when it will: a solve that converges in its
first call or breaks down later is not predicted. Inside the first call the bound is three times 0.6 of the
time spent so far, so the iteration is stopped no later than at about 36 % of the time it was given.

### Measuring the factorizations

`galerkin.factorizations.record_factorizations(on_factor=None)` is a context manager for measuring a solve's
memory. Inside it, every SuperLU factorization made by this solve (its direct factor, or the direct
fallback of its iteration), by the transient 3D heat integrator (one per step-size group) and by the shared
Dirichlet solve of the 3D electric and steady heat direct solves is noted as `{"rows", "nnz"}`. `rows` is
the factored block's size, and `nnz` is SuperLU's own count of the factor's stored entries (the `nnz` of
scipy's SuperLU object). The manager yields the list of notes and calls `on_factor(rows, nnz)` for each.
Reading the count copies nothing, and a solve outside the manager is unchanged. A steady heat system
solved directly (at most 10,000 free unknowns, or as the iteration's fallback) and every iterative solve are
not noted.

### Factor ordering

The factors of symmetric positive definite systems use a symmetric fill-reducing ordering: the supported
elastic free block (linear and ten-node, without a spring interface), the steady 3D heat direct solves
(linear and ten-node) and the transient 3D heat step matrix `M/dt + K` without thermal contact.
SuperLU is called with `permc_spec="MMD_AT_PLUS_A"` (minimum degree on A + Aᵀ), `SymmetricMode` and
`diag_pivot_thresh=0` (the diagonal as the pivots), `galerkin.core.solve.spd_options()`. SciPy's default,
a COLAMD column ordering with partial pivoting, is meant for unsymmetric matrices and fills a symmetric
one more. Every other factor keeps its options: thermal contact, spring interfaces, Stokes and the other
physics (`tests/galerkin/test_spd_ordering_call_sites.py`). Solutions agree with the earlier ordering to
rounding, not bit for bit (within 2.9e-14 of the largest value on the heat and elastic cubes, linear and
ten-node, and a transient heat case).
If SuperLU reports one of these factors exactly singular without pivoting, it is made again with SciPy's
default ordering and partial pivoting (`galerkin.core.solve.spd_factor`), and a system refused then is
refused as before. A matrix singular to working precision can meet an exactly zero pivot without
pivoting where partial pivoting meets a rounding-sized one, depending on the platform's floating-point
order: a conductance of 1e300 over 1e-9 s on macOS arm64 did, while Linux x86_64 did not.

Measured (2026-12-18, Linux x86_64, one thread, one fresh process per point, median of three; the same
cubes as above: heat with every face held, the elastic column under self-weight):

| System | Unknowns | L+U nnz before → after | Factor s before → after | Peak MiB before → after |
| --- | ---: | ---: | ---: | ---: |
| Heat, linear, 40^3 | 59,319 | 117.2 M → 68.7 M (−41 %) | 45.1 → 19.3 (2.3×) | 2,697 → 1,644 |
| Heat, linear, 48^3 | 103,823 | 269.5 M → 157.3 M (−42 %) | 154.9 → 65.5 (2.4×) | 6,047 → 3,605 |
| Elastic, linear, 24^3 | 45,000 | 98.7 M → 75.5 M (−23 %) | 30.3 → 18.6 (1.6×) | 2,269 → 1,761 |
| Heat, ten-node, 20^3 | 59,319 | 147.8 M → 89.6 M (−39 %) | 117.4 → 59.5 (2.0×) | 3,381 → 2,481 |
| Elastic, ten-node, 12^3 | 45,000 | 141.0 M → 99.0 M (−30 %) | 93.8 → 41.9 (2.2×) | 3,213 → 2,449 |

Without pivoting a symmetric positive definite matrix stays backward stable: on a cube of two
conductivities 1e6 apart the two orderings agree within 3.9e-15. On a cantilever of aspect 50 (14,700
unknowns) they differ by 1.3e-8 of the largest displacement and both leave a residual of about 3e-7 of the
load (3.8e-7 with the earlier ordering), while the backward error of either solve is 1.6e-16: the
difference is the conditioning of the slender body, the same with either ordering. The factored bounds
(100,000 and 76,000 unknowns in `simcase`) were set with the earlier ordering and are unchanged.

Since 2026-12-24 the elastic free block of all but small and slender meshes is factored by a Cholesky factor of its own: dense
fronts on the separators of a nested dissection of the node positions (`galerkin.core.cholesky`, SciPy's LAPACK and BLAS on one
thread). A cube of ten-node tetrahedra with 46,875 displacement components took 3.3 s and 0.60 GiB instead of 30 s and
1.13 GiB. A matrix that is not positive definite to working precision, is within 1e-12 of singular, or fails a check solve is
factored in the minimum-degree ordering, which then decides on the answer or the refusal; the memory of the refused factor is
given back to the system first, with one full garbage collection of Python, for first-order elements too. The answers of 72 compared solves
changed by at most 7.7e-11 (registered: 1e-10), and the largest error of a solve against one refined with 80-bit residuals fell
from 4.6e-9 to 1.1e-9.

### Assembly memory

Above 131,072 tetrahedra the P1 stiffness is assembled straight into CSR: the pattern comes from the
tetrahedra's edges, and the 144 entries of each element block are added into it a chunk of 65,536
tetrahedra at a time. The peak is then the matrix plus one chunk, instead of a COO list of 144 entries
per tetrahedron and SciPy's copy of it. The matrix has the COO route's pattern, index type and type and
agrees with it to rounding (within 1e-14 of the largest entry, `tests/galerkin/test_p1_csr_assembly.py`);
entries are added in tetrahedron order, while SciPy's order is unspecified, so the two are not equal
bit for bit. Up to 131,072 tetrahedra the COO route runs, and the matrix is the one of before, bit for bit.

### Solve and stress memory

Beside the stiffness matrix, the iteration holds its free block and one scaled copy of the block's values;
the scaled copy and the absolute values of the residual check share the block's index arrays. The free block
is selected from the stiffness in one pass, without an intermediate row block. Strain and stress are computed
65,536 tetrahedra at a time. None of this changes a result: every field is the one of the plain expressions,
bit for bit (`tests/galerkin/test_elasticity3d_memory.py`).

## Limits

- A tetrahedron volume below the smallest normal float (2.2250738585072014e-308 m³; a regular
  tetrahedron of edge 5.7e-103 m) is refused by name before anything is assembled, for linear and
  ten-node tetrahedra alike ([smallest element volume](mesh3d_format.md#smallest-element-volume)).
- The factorization's own answer is not exact on thin bodies. Against the exact solution of the
  assembled system, measured as above: the 100:1 plate 3.4e-9 of the largest displacement, the 30:1
  cantilever 1.6e-10, the 10:1 cantilever 1.7e-11, the 2400:1 strip 2.1e-4 (3.3e-4 for the same shape
  given in micrometres). These are the results of earlier releases and are not changed.
- "singular supported elastic system" is raised at construction, as in earlier releases, for every
  model whose operator is factored there and found singular. A part hanging on one node or along one
  edge is refused before that by the rigid-part check above, at construction; a sequence of
  temperature snapshots of such a model raises before its first snapshot. An operator that enters
  the iteration is positive definite by the rigid-body check, so its factorization, if it is built
  later, is not expected to report a singular matrix; if it did, the error would come from the first
  solve that needs it. No such model is known.
- Ten-node tetrahedra have no memory guard: the factorization needed 4.4 GB at 70,644 unknowns
  (measured 2026-11-29), and it is built whenever the iteration is not accepted.
- A Young's modulus so small that the operator's diagonal is below 2^-960 is not iterated. There the
  factorization answers as before: on a 14,739-unknown cube it solves down to 1e-303 Pa (1.3e-8 from
  the answer at an ordinary modulus there, 2.9e-12 at 1e-300 Pa) and refuses 1e-305 Pa and smaller.
- Above 10,000 unknowns the same machine, library versions and thread count give the same bits; other
  machines and thread counts give results that differ in the last digits. macOS and Windows were not
  measured.
- The convergence orders of that mixed-boundary check do not detect a traction replaced by its average
  over each face triangle: with that load the P2 L2 order from 6 to 12 cells per side is 3.0056 for the
  Kelvin case and 2.7971 for the Boussinesq case, above the 2.7 gate, and the quadratic patch test
  still passes. The error at 12 cells per side grows by about 2 % and 19 %; only the constant changes.

On a P1 mesh without interfaces, the materials and loads may be JAX or PyTorch values, with derivatives
([derivatives with JAX and PyTorch](differentiation.md#3d-linear-elasticity)).

For a bond with finite normal and tangential stiffness, see [linear elastic interfaces](elastic_interface3d.md).
