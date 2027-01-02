# 3D Stokes flow on Taylor–Hood tetrahedra

[한국어](../../locales/ko/pages/packages/galerkin/stokes3d.md)

`galerkin.stokes3d.solve_stokes_3d` solves steady, incompressible creeping flow in 3D,

    -div(2 mu eps(u)) + grad p = f,     div u = 0,     eps(u) = (grad u + grad u^T)/2,

with P2 velocity and P1 pressure (Taylor–Hood) on straight-sided tetrahedra. It follows the contract of the
2D [`solve_stokes`](stokes.md).

```python
from galerkin.mesh3d import box_mesh
from galerkin.stokes3d import solve_stokes_3d

mesh = box_mesh(2.0, 1.0, 0.5, 4, 2, 1)
result = solve_stokes_3d(
    mesh, dynamic_viscosity=1.0,
    prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0),
                         "z0": (None, None, 0.0), "z1": (None, None, 0.0)},   # slip side walls
    traction={"x0": (2.0, 0.0, 0.0), "x1": (0.0, 0.0, 0.0)})
result.velocity, result.pressure, result.volumetric_flow_rate["x1"]
```

## Formulation

- **Form and boundaries.** The symmetric-gradient form makes the natural boundary condition the physical
  traction `sigma n = (-p I + 2 mu eps(u)) n`: zero traction is stress free and `-p_out n` is a pressure outlet.
- **Prescribed velocity.** `prescribed_velocity` fixes every P2 node of a tag's faces, from a constant vector or
  a callable of the node points. A component given as `None` stays free, with a natural traction component;
  on an axis-aligned face `(None, None, 0)` is a slip wall.
- **Pressure gauge.** With the normal velocity held on the whole boundary (every component prescribed, or slip walls
  with the normal component held), the pressure has a zero mean (one Lagrange multiplier), and a non-zero net
  boundary flux is refused. A free component counts as lying in the face when its part along the face normal is at
  most 1e-3. Until 2026-12-23 only fully prescribed boundaries counted: a box with slip walls on every face had a
  pressure of arbitrary level.
- **Viscosity, mesh and loads.** `dynamic_viscosity` is a positive constant or a region table. `mesh` is a
  `Mesh3D` (lifted internally) or a `QuadraticMesh3D`. Body forces and tractions are integrated by collapsed
  Gauss–Legendre rules (5 × 5 × 5 in volume, 6 × 6 on faces).
- **Result.** `Stokes3DResult` holds the velocity at the vertices and edge midpoints and the pressure at the
  vertices. It also gives the outward `volumetric_flow_rate` per face tag, the `wall_shear_stress` (the
  tangential part of `-sigma n` at each face centroid), the `viscous_dissipation` in W and `pressure_error_estimate` (Pa, `None` from
  the iterative solvers; [error of the pressure](stokes.md#error-of-the-pressure)).
With `"minres"` or
  `"minres-amg"`, `linear_iterations` is the MINRES iteration count and `linear_relative_residual` the true relative
  residual of the solve; both are `None` with `"direct"`.
- **Solver.** `solver="direct"` (the default) is a sparse LU of the saddle-point system with two
  refinement steps. The unknowns are eliminated by nested dissection of the mesh, in every part the velocities before
  the pressures, with diagonal pivots; the zero-mean pressure of an enclosed flow is imposed apart from the factor. If
  the result does not satisfy momentum and continuity (see Refusals), or its velocity is estimated to be off by more
  than `1e-10` of the largest speed, as in a very thin domain, the system is factored again with partial
  pivoting (COLAMD), the only factor before 2026-12-24, and the `galerkin` logger records it at level INFO. `solver="minres"` is block-preconditioned MINRES for systems whose LU does not fit in memory:
  - The preconditioner is `diag(P_v, P_p)`. `P_v` is an `L D L^T` of the viscosity-weighted scalar P2 stiffness,
    one per velocity component, factored without dropping (SuperLU with a symmetric ordering, drop tolerance 0,
    fill factor 1000, using only `L` and the diagonal of `U`). `P_p` is the lumped P1 pressure mass divided by the
    viscosity. The system itself keeps the symmetric-gradient viscous term.
  - MINRES stops on the preconditioned residual, so the result is checked on the true residual: it is accepted when
    `||b - K x||_2 <= 10 relative_tolerance ||b||_2`. Otherwise MINRES restarts from its last iterate with a
    smaller tolerance, `rtol <- max(rtol (10 relative_tolerance / r) / 10, eps)`, until 5,000 iterations in total.
  - **Regions of different viscosity are solved without restarts** ([why, and how far it reaches](#minres-across-a-viscosity-contrast)). There a result must also
    have a small residual in the norm of the preconditioner, which weighs each fluid with its own viscosity.
  - An enclosed flow runs on the singular system (no multiplier) and the pressure is shifted to zero mean.
- **`solver="minres-amg"`** is the same MINRES, restarts and acceptance with a cheaper velocity block: `P_v` is one
  smoothed-aggregation V-cycle of PyAMG per velocity component (symmetric block Gauss–Seidel smoothing, the constant
  near-null vector, every option explicit, no random draw), built on the same restricted scalar stiffness. It needs
  the optional PyAMG extra (`pip install "galerkin[amg]"`), otherwise `AMGUnavailableError`. It reaches 1,071,949
  unknowns, the largest size measured within 13 GiB and 30 minutes (see [Validation](#iterative-solver-minres-with-an-amg-velocity-block)).

Refusals:
- an element order other than 2: equal-order P1–P1 fails the discrete inf-sup condition;
- a tetrahedron whose four vertices all carry a fully prescribed velocity, a local loss of inf-sup stability
  (box meshes have them along wall corners; split them, see Validation);
- a non-zero net flux with the velocity prescribed on the whole boundary ([what counts as zero](stokes.md#inputs));
- velocity conditions that leave the fluid a uniform velocity or a rotation, which have no viscous stress (no held
  velocity at all, or symmetry planes in one or two directions only). Until 2026-12-24 the direct solve returned an
  arbitrary velocity there, up to `1e15 m/s`; hold the missing components on a wall, an inflow or a symmetry plane;
- more than 300,000 unknowns with the direct solve, 250,000 with `"minres"` or 1,071,949 with `"minres-amg"`;
- a direct solve that does not satisfy momentum and continuity, each to `1e-10` of its own terms, or whose velocity is
  uncertain by more than `1e-4` of the largest speed. The solve does not depend on the units. A thin part joined to a thick one
  and a very large viscosity contrast can still be refused
  ([Units and thin domains](stokes.md#units-and-thin-domains); measured in 2D);
- a MINRES run whose true residual is still above `10 relative_tolerance` after 5,000 iterations (across a viscosity contrast also one that
  restarts no longer improve), or a
  `relative_tolerance` outside (0, 1);
- a disconnected mesh, non-exterior or empty tags, a tag with every component `None`;
- a non-positive viscosity, and text for a quantity (TypeError).

The P2 basis, the viscous stiffness and the tetrahedron geometry come read-only from galerkin's quadratic
elasticity, through one adapter, `galerkin/_stokes3d_adapter.py`.

## Limits

- Stokes only: no inertia (Navier–Stokes), transients, curved P2 geometry, slip on faces that are not
  axis-aligned or periodic boundaries.
- **Memory of the direct solve.**
  - Measured on the manufactured case at n = 16 (115,700 unknowns): 40 s and a peak of 2.4 GiB (617 s and 8.7 GB
    before 2026-12-24).
  - The square duct at n = 16 (224,964 unknowns): 142 s and 5.7 GiB (above a 15 GB limit before).
  - The 300,000-unknown refusal was set without a memory measurement. Larger 3D Stokes systems can run out of
    memory on a 15 GB machine before the refusal applies.
- **MINRES.**
  - The iteration count depends on the BLAS thread count: D2 at n = 8 with an identity preconditioner takes 4,298
    iterations on one thread and 4,285 on four. The solution agrees with the direct solve either way.
  - The pressure block is weakly felt: scaling `P_p` by 100 raised the count only 1.59 times (registered: at least
    2 times, **not met**).
    - **Cause (post hoc, 2026-12-22): not identified.** The explanation tested was that a constant scale only moves
      the negative eigenvalue cluster toward zero. It predicts that the cluster scales as 1/s, and that MINRES
      follows the two-interval bound on the measured spectrum. That was measured on D2 at n = 4 and 8, with the
      negative and positive ends of P⁻¹K by shift-invert Lanczos.
    - The inner negative end does scale as 1/s: −0.0333 at s = 1, −3.42e-4 at s = 100.
    - The outer negative end does not: −0.548 at s = 1 against −7.8e-3 at s = 100 at n = 8, 43 % off 1/s.
      The positive interval narrows from [0.62, 2.46] to [0.53, 2.01].
    - The bound predicts 8.6 times more iterations at s = 100, but the count rose 1.59 times (145, 178, 230,
      292 for s = 1, 10, 100, 1000; 118 to 224 at n = 4).
    - So the counts do not follow the bound: Q/Q_bound = 0.18, against the registered window of 0.5 to 2.
      The rule fixed before the runs therefore refutes this explanation. The count grows by about 50
      iterations per factor of 10 in s, which is recorded but not explained. The sentence under Validation,
      "A constant scale only moves the negative eigenvalue cluster…", is the explanation that this
      measurement does not support.
  - **Iteration growth with the first factor.** With the incomplete factor first registered (drop tolerance 1e-4,
    fill factor 10) the count grew faster than predicted: 118, 145 and 590 iterations for D2 at n = 4, 8 and 16
    (registered: n = 16 at most 3 times n = 4, **not met**). A retry at drop 1e-6, fill 30 also failed on a duct
    of aspect 0.75 (3.62 times; gate 3). A diagnosis found that the incomplete factor stops resembling the scalar
    stiffness at n = 16, and the factor without dropping, registered next, meets the gate (see Validation). It is
    the default now.
  - **Memory of the factor.** Without dropping, the factor's fill grows about as (unknowns)^1.7 with this ordering
    (measured from n = 4 to 16), faster than the solve. The square duct at n = 16 (224,964 unknowns) takes 3.2 GB
    on one thread, against 1.3 GB with the first factor and 5.7 GiB with the direct solve. The 250,000-unknown
    refusal keeps the factor near 8 GB by extrapolation of that fill, not by a measurement above 224,964
    unknowns; it lies below the direct-solve limit, so MINRES saves memory but no longer reaches larger systems.
  - The pressure agrees less closely than the velocity: 2.6e-7 of its scale for D2 at n = 16 and 1.3e-7 at n = 8,
    inside the 1e-6 bound but above the predicted 1e-8.
  - The condition estimate `kappa_1` in the agreement gate comes from scipy's randomized `onenormest`; unseeded it
    varied by up to about 18 percent between runs. The tests seed it; the gate margins are large either way.
- **Cells across a passage.** A passage between facing no-slip walls needs at least three cells across. The
  solvers here and in `navier_stokes3d` and `transient_navier_stokes3d` warn with `CellsAcrossWarning` below 1.5 cells,
  and change no number.
  - **Measured flow rate errors:** a square duct on box meshes −36 % at one cell, −5.5 % at two, −1.6 % at three; a
    square neck between two chambers −29 %, −5 % and −1.5 % (post hoc measurements, 2026-12-23).
  - **What is counted:** the gap over the largest cell along it, so small cells at the walls do not hide a large one
    between them (cells of 0.1, 0.8 and 0.1 of the gap count 1.25; that duct is 10 % off). The warning needs three
    quarters of the wall area around a place in the same passage to be short of cells, so a resolved duct beside a
    coarse one does not hide it. Walls face each other within 30°.
  - **Gmsh tetrahedra** of the nominal size of n cells count between about 0.6 n and n, a few lower. At a nominal
    1.5 and below nearly every duct and pipe warned; at 2 some did; from 2.2 none did.
  - **It can warn where the result is good.** One P2 cell carries the parabola between wide parallel walls: a 1 × 10 slot
    is 3 % off with one cell, a concentric annulus 0.1 %. A narrow gap that carries little of the flow warns too: an
    eccentric annulus with gaps from 0.1 to 0.9 warned while its flow rate was 0.7 % off.
  - **A blocked passage** gives the same warning, whatever the angles between its walls. An interior face whose three edge
    midpoints all lie on walls passes no net flow, so a duct with such a section cannot carry any: an equilateral
    triangular duct with one cell across has a flow rate of −100 %. A triangular neck between chambers was −52 % (mass
    is conserved only weakly, so the ends can still report some flow). A dead-end pocket gives no warning.
  - **Few free velocity nodes.** The warning also comes when the whole flow crosses a section with fewer than 4 free
    velocity nodes: a right-angled triangular duct was −14 % with one, triangular necks −10 to −27 % with two or three. Some
    ducts with three were only 5 to 6 % off. A rhombic duct one cell across, −50 % at 45°, is caught here: its slanted
    neighbours hide the facing wall from the count above. Beside another, open passage only a section with one free node is found.
    A section with one free node that only closes a pocket by an opening is not counted: where an inlet with a prescribed
    velocity meets two walls, a few corner cells fed by one inlet face can lie behind such faces. Their flow is the
    inlet's, not that of a passage, and a 12 mm square duct with four to eight cells across warned there until
    2027-01-01 (1 free node 1.1 mm from the inlet). The pocket must lie among the cells that share a vertex with the
    cells around the node and join the rest only through an opening the rest also reaches; a loop blocked at one
    section beside a duct's corner is still found. A passage blocked at a single section right next to an opening, whose
    cells before it fit that description, is left out too.
  - **No warning does not mean an accurate result.** A right-angled triangular duct with 4 or 5 free nodes was 10 to 11 %
    off in silence, rhombic ducts two cells across 7 to 13 % (2 to 5 % at three), and two walls that meet at an edge below 30° are not counted across. The coarse outline of a round pipe
    is not judged: with 8 points around, the octagon alone carries 19 % less than the circle. Near two cells a square neck
    meshed by Gmsh was still 8 to 13 % off without a warning. Compare with a finer mesh.
- Taylor–Hood is weakly, not locally, divergence free. The element integrals of `div u` are about 1e-2 of
  `|u| h^2` (duct, n = 4).

## Validation

The cases and gates were registered before any code or result. Two amendments were made before any result:
- **Corner split.** The box meshes of D1 and D2 have tetrahedra with four wall vertices along two corner edges
  (24 to 192 per mesh). Each is split at its centroid into four.
- **Closed-form tractions.** The inlet and outlet tractions are the full closed-form `sigma n` (pressure and
  shear).

The cases:
- **D1 rectangular duct Poiseuille:** L = 2, cross-section 1 × b (b = 1, 0.5), mu = 1, G = 1. The exact profile is
  the Fourier series with 10,001 terms; the truncation tail is below 1e-8 of the centreline speed.
- **D2 manufactured 3D flow:** unit cube, with `u = w/mu` and `w = curl(phi, 0, phi)`,
  `phi = (x - 1/2)^2 sin(pi x) sin(pi y) sin(pi z)`, and `p = cos(pi x) sin(pi y) z`. There are five Dirichlet
  faces and a traction on z1. mu = 1, and also mu = (1, 3) split at x = 1/2, where the stress stays continuous.
- **E1 extruded plane Poiseuille:** no-slip on y, slip on z, closed-form tractions on x.

Relative errors and observed orders (finest pair 8 → 16; gates ≥ 2.8, ≥ 1.8, ≥ 1.8):

| Case | n = 16: velocity L2, H1, pressure | Orders 8 → 16 | Result |
|---|---|---|---|
| D2, mu = 1 | 8.7e-4, 1.0e-2, 1.6e-2 | 3.02, 1.98, 2.92 | pass |
| D2, mu = (1, 3) | 8.7e-4, 1.0e-2, 1.6e-2 | 3.01, 1.97, 2.92 | pass |
| D1, b = 0.5 | 6.0e-4, 1.1e-2, 7.6e-5 | 2.84, 1.81, 2.44 | orders pass |
| D1, b = 1 | n = 16 not evaluable (memory) | 4 → 8, not a gate: 2.83, 1.80, 2.46 | not evaluable |

- **Flow rate.** At n = 16 the gate was ≤ 1e-4. The aspect-2 duct gives −1.17e-4, so **this clause is not met**
  (prediction about 1e-5). The failing assertion is kept in a separate commit outside the batch. The square duct
  at n = 16 is not evaluable, and neither is its wall-shear report.
- **Cause of the flow-rate miss (post hoc, 2026-12-22; the verdict stands).** The flow-rate error converges
  fast but with a large constant. On the aspect-2 duct it is:
  - with the solve: −1.47e-1, −1.64e-2, −1.46e-3, −1.17e-4 at n = 2, 4, 8, 16 (orders 3.16, 3.49, 3.64; n = 16
    by MINRES, which reproduces −1.17e-4);
  - with the P2 interpolant of the exact profile, no solve: −1.02e-1, −8.7e-3, −6.9e-4, −5.2e-5 (orders 3.5–3.7).

  A corner-limited order near 2 is ruled out. The interpolant alone misses by 5.2e-5 at n = 16, about half the
  solve's error, so the predicted 1e-5 was below what this mesh's P2 space reaches by interpolation. The origin of
  that prediction is not recorded in the repository.
- **E1.** Exact: velocity 2.4e-15 and pressure 6.7e-16 of their scales, sections at z = 0, 0.25, 0.5 ≤ 2.4e-15.
  The 2D `solve_stokes` on the matching triangles gives 4.0e-15.
- **Identities.** Weak divergence ≤ 3.1e-16. Global divergence against the net flux ≤ 6.2e-16 of `int |u.n|`.
  The energy identity (dissipation against load and reaction power) ≤ 5.0e-16.
- **inf-sup (reported).** beta_h is 0.323 and 0.328 (enclosed cube, n = 2, 4) and 0.258 and 0.269 (open duct),
  inside the prediction of 0.2 to 0.45 with no fall.
- **Independent comparison.** An independent scikit-fem P2–P1 solve, computed blind from written definitions on
  the same meshes, data and quadrature (`tests/galerkin/reference_values/scikit-fem/stokes3d_taylor_hood.json`),
  agrees to 4.9e-15 (duct), 6.0e-15 (manufactured) and 3.3e-15 (extruded). The threshold is 1e-10, fixed before
  the values from both sides' rounding floors (≤ 4.5e-15). The mesh hashes are checked first.
### Iterative solver (MINRES)

The cases and gates were registered before the code; the incomplete `L D L^T` replaced the registered
(nonsymmetric) incomplete LU before any result. Gates per case, with `relative_tolerance = 1e-10`:
- the 1-norm relative difference to the direct solve is at most `10 kappa_1 r_rel` and at most 1e-6, where
  `r_rel` is the 1-norm relative residual and `kappa_1` the 1-norm condition estimate (seeded `onenormest`);
- the velocity and pressure max differences are at most 1e-6 of their scales, and the true residual is at most
  `10 relative_tolerance`;
- an enclosed flow's pressure mean is at most 1e-12 of `max |p|`.

**The restart rule was set after a result.** The registered method called MINRES once. In the first smoke run it
stopped on the preconditioned residual with a true residual of 7.9e-9 on the extruded case E1, above the 1e-9
acceptance, so **the registered method does not meet the gates on E1**. The restart rule was then registered as an
amendment and judged on five new cases, never solved before, with their mesh hashes recorded first:

| Case | Iterations | True residual | Difference (1-norm) | Pressure max difference |
|---|---|---|---|---|
| N1 duct b = 0.75, n = 4 | 129 | 5.7e-11 | 4.4e-10 | 2.0e-9 |
| N1 duct b = 0.75, n = 8 | 163 | 6.5e-11 | 2.8e-10 | 5.8e-9 |
| N2 manufactured, mu = (1, 10), n = 4 | 127 | 5.0e-11 | 4.7e-9 | 1.3e-8 |
| N2 manufactured, mu = (1, 10), n = 8 | 167 | 4.5e-11 | 4.9e-9 | 7.6e-8 |
| N3 enclosed cube, lid along y, mu = 2, n = 6 | 106 | 2.6e-11 | 1.7e-9 | 1.9e-9 |

All five meet the gates; the N3 pressure mean is 7.0e-19. The run was repeated in fresh processes on one BLAS
thread with identical results, and reproduced independently.

- **Earlier cases (reported, not counted).** D1 (b = 1, 0.5), D2 (mu = 1 and (1, 3)) at n = 4, 8, E1 and an
  enclosed lid cavity were solved with the restart rule after it was chosen. Differences are at most 6.2e-9, the
  largest pressure difference is 1.3e-7 (D2, n = 8; predicted about 1e-8), and iterations are 86 to 207.
- **Injection checks.** An identity preconditioner raises the D2 n = 8 count from 145 to 4,298 (gate: at least 5
  times, met). Scaling the pressure block by 100 raises it to 230 (1.59 times; gate: at least 2 times, **not met**;
  kept as a failing assertion in a separate commit outside the batch). A constant scale only moves the negative
  eigenvalue cluster of the preconditioned system toward zero, which MINRES barely feels. An injection registered
  after that failure scales the pressure block by 100 on the vertices with x < 0.5 only, which widens the cluster:
  145 to 901 iterations (6.21 times; gate at least 2 times, met; predicted 3–10). A pressure block built with
  mu = 1 on the region table mu = (1, 3) raises the count only 1.40 times (reported), so such a bug is not caught.
- **Preconditioner checks.** With no dropping the factor reproduces an SPD matrix to 1e-12; it is symmetric to
  1e-14 and positive definite on the real stiffness; a non-positive pivot or unequal row and column orderings are
  refused.
- **n = 16 (slow job; restart rule, so reported, not counted).**
  - D2, mu = 1 (115,700 unknowns): difference 2.2e-9, pressure 2.6e-7 (predicted about 1e-8), 590 iterations.
  - Square duct by MINRES: orders 2.86, 1.84 and 2.44 (8 → 16; gates 2.8, 1.8, 1.8), flow rate −2.8e-5
    (predicted −3e-5; gate 1e-4), 729 iterations, peak memory 1.3 GB (gate 4 GB).
  - Iteration growth: 118, 145, 590 for n = 4, 8, 16 (gate: at most 3 times from n = 4 to 16, **not met**; kept
    as a failing assertion in a separate commit outside the batch).
  - These n = 16 numbers were measured with the first factor (drop 1e-4, fill 10).
  - **Cause of the iteration growth (post hoc, 2026-12-22; the verdict stands).** SuperLU's incomplete factor
    keeps at most `fill_factor` times the nonzeros of each column of the matrix. At n = 16 that cap binds and
    entries beyond the drop tolerance are dropped as well. Measured on the scalar P2 stiffness of D2, using
    the engine's construction (L and the diagonal of U), as the condition of the preconditioned stiffness:

    | Factor | n = 4 | n = 8 | n = 16 |
    |---|---|---|---|
    | drop 1e-4, fill 10 (the first factor) | 1.001 | 1.018 | 73.4 |
    | drop 1e-4, fill 1000 | 1.001 | 1.018 | 1.28 |
    | drop 1e-6, fill 30 (the retry) | 1.000 | 1.000 | 30.4 |
    | no dropping | 1 | 1 | 1 |

    At n = 4 and 8 the first factor is the same with fill 10 and fill 1000 (the cap does not bind). At n = 16
    the cap leaves 8.4 nonzeros per matrix entry, where the drop tolerance alone keeps 11.4. Its smallest
    eigenvalue falls to 0.025, and the L D Lᵀ that the engine takes from L and diag(U) departs from L U by
    7.2e-2 (4.1e-4 without the cap). The retry's fill 30 is below the 41 that exact elimination needs at
    n = 16, so it is capped too. The cause is the fill cap, not the drop tolerance.
- **Iteration growth with the factor without dropping (registered after the two failures above).** The judgement
  case is the duct of aspect 0.75 (N1), its n = 16 mesh hashed before any solve with this factor; memory is judged
  on the square duct at n = 16. Every solve runs alone in a child process on one BLAS thread.

| N1, b = 0.75 | n = 4 | n = 8 | n = 16 | 16 / 4 total | 16 / 8 first call |
|---|---|---|---|---|---|
| Without dropping: calls (total) | 91 + 38 (129) | 104 + 59 (163) | 107 + 74 (181) | 1.40 | 1.03 |
| First factor (drop 1e-4, fill 10): calls (total) | 91 + 38 (129) | | 367 + 286 (653) | 5.06 | |

  - Gates: total at most 3 times (met, predicted 1.0–1.6), first call at most 2 times (met), true residual at most
    1e-9 at every level (met), and the first factor exceeding 3 times so that the case tells the factors apart (5.06).
  - Memory: the square duct at n = 16 peaks at 3.2 GB (gate 4 GB, met; predicted 2.8–7.1 GB) with 178 iterations and
    a true residual of 1.0e-10. The factor has 44.9 million nonzeros in `L` (predicted 43–52 million).
  - Gates 1–3 on N1–N3 against the direct solve still hold with this factor.

- **Test runtime.** The default run takes about 1 minute, and the MINRES tests about 1.5 minutes more. The MINRES slow
  tests take about 17 minutes on one thread, and the factor-without-dropping check about 7 minutes. The n = 16 levels are in the slow job: about 10
  minutes and 9 GB each.

### MINRES across a viscosity contrast

Until 2027-01-02 `"minres"` and `"minres-amg"` stopped at 5,000 iterations on a small inclusion 1e4 times more viscous than the fluid around it, and two layers of ratio 1e6 came back
2.1e-4 off. Neither was the preconditioner's fault:

- **Restarts.** SciPy's `minres` stops on an estimate that puts velocity and pressure in one norm. Across a contrast that is long before the tolerance, and it was restarted 310 times.
  Each restart forgets the few slow modes that a contrast makes. Without restarts the same preconditioner needs 440 iterations.
- **The wrong residual.** `||b - K x||` is made by the viscous fluid. An error of the thin one does not show in it. The residual in the norm of the preconditioner shows it.

Where the viscosities differ, MINRES now goes on until both residuals are small, and computes both anew from the result before it accepts it. With one viscosity nothing changed, to the bit.
**Earlier results with two or more viscosities change within the tolerance**: in the cases compared by up to 8e-6 of the largest velocity and 1.1e-5 of the largest pressure, and by 2.1e-4 in the layers of ratio 1e6, which were wrong.

Registered before the runs: documents solved with `"minres-amg"` against the direct solve; velocity, pressure, flow rates, wall shear stress and dissipation each within 1e-4 of their largest value.

| Case | Ratio | Iterations | Largest difference |
|---|---|---|---|
| a cube in a duct | 2 | 230 | 7e-10 |
| | 1e4 | 440 | 4e-10 |
| a block off the axis | 3e5 | 855 | 4e-11 |
| the same, less viscous | 1e-6 | 1,020 | 1.4e-7 |
| the same, `relative_tolerance` 1e-8 | 1e-2 | 270 | 1.2e-7 |
| two layers | 1e2 (tolerance 1e-8), 1e4, 1e6 | 170, 220, 210 | 9e-7, 9e-8, 6e-7 |
| three layers | 1 : 1e6 : 1e3 | 520 | 3e-8 |
| a post from wall to wall | 1e6 | 350 | 3e-10 |
| four cubes in a lid-driven box | 1e5 | 1,766 | 4e-11 |
| eight cubes in a duct | 1e6 | 3,657 | 3e-10 |

- **Many separate inclusions are the limit.** Each adds a few slow modes. The eight cubes above already take 3,657 of the 5,000 iterations, so expect a refusal with a few more. Sixteen cubes of ratio 1e-6 were to meet the bound too. **Registered, not met:** MINRES stopped at 5,000 iterations and refused; no wrong flow came back.
  32 cubes of ratio 1e6 were refused as well. Use `solver="direct"` there.
- An iteration takes the same time as before.
- Three other weightings were measured and not taken: the pressure mass over the viscosity without lumping, its diagonal, and the velocity block scaled by its diagonal. On the cube of ratio 1e4 they need 440, 430 and 550 iterations against 430.

Tests: `tests/galerkin/test_stokes3d_contrast.py`, `tests/simcase/test_flow3d_iterative.py`.

### Iterative solver (MINRES with an AMG velocity block)

`solver="minres-amg"` was registered before its code, with the cases, gates and predictions below (S1–S5); the
measurement machine is a Linux container with 4 vCPUs and 15 GiB, one BLAS thread, every timing a fresh process.
Probes run before the registration (a channel of the same kind at 1,036,035 unknowns, among others) chose the method
and are not counted.

- **S1, agreement with the direct solve** (`tests/galerkin/test_stokes3d_minres_amg.py`; the gate 1 of the MINRES
  section, with the true residual at most 1e-9): met on N1–N3 above and a new duct N4 (b = 0.6, mu = 3, n = 6).

| Case | Iterations | True residual | Difference (1-norm) | Velocity / pressure max difference |
|---|---|---|---|---|
| N1 duct b = 0.75, n = 4 | 139 | 1.0e-10 | 8.7e-10 | 5.9e-10 / 3.6e-9 |
| N1 duct b = 0.75, n = 8 | 210 | 1.0e-10 | 5.1e-10 | 7.5e-10 / 1.3e-8 |
| N2 manufactured, mu = (1, 10), n = 4 | 142 | 6.0e-11 | 4.5e-9 | 2.1e-10 / 1.2e-8 |
| N2 manufactured, mu = (1, 10), n = 8 | 215 | 9.1e-11 | 6.0e-9 | 2.1e-10 / 7.9e-8 |
| N3 enclosed cube, n = 6 | 147 | 6.7e-11 | 1.9e-9 | 9.0e-10 / 2.2e-9 (pressure mean 1.1e-19) |
| N4 duct b = 0.6, mu = 3, n = 6 | 172 | 6.5e-11 | 4.0e-10 | 7.1e-10 / 6.7e-9 |

  The pressure differences of N2 (up to 7.9e-8) are above the predicted 1e-8 and well inside the gate 1e-6.
- **S2, iteration growth** (total MINRES iterations; gate at most 1.5 times per halving of h, predicted 1.15–1.4):
  N1 210 → 285 (n = 8 → 16, 1.36, met). Channel C (3 × 1 × 0.5, no-slip on y, slip on z, mu = 0.5, G = 2): 216 →
  276 (n = 8 → 16, 1.28, met) and 276 → 341 (n = 16 → 32, 1.24, met; that run has 1,296,372 unknowns and took 263 s and 5.36 GiB, but the refusal limit stays the registered S3 size).
- **S3, size** (gates: peak memory 13 GiB, wall time 1,800 s, velocity and pressure max errors against the exact
  plane Poiseuille flow, which P2–P1 reproduces, at most 1e-7): channel C at n = 30, 1,071,949 unknowns: 210 s, 4.71
  GiB, 332 iterations, velocity 2.2e-10, pressure 5.9e-9 — met. The refusal limit is this size.
- **S4, injection.** The identity preconditioner raises the N1 n = 8 count from 210 to 4,760 (22.7 times; gate at
  least 5 times, met).
- **S5, memory against the factor** (reported): the square duct at n = 16 (224,964 unknowns) peaks at 0.93 GiB in 65 s
  with 296 iterations, against 3.2 GB with the `"minres"` factor.
- S2, S3 and S5 are study runs, not CI tests; the CI tests hold S1, S4, the symmetry of the V-cycle and the refusals
  (about 1.5 minutes on one thread).

