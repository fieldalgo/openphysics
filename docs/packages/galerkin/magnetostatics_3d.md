# 3D magnetostatics and the inductance matrix

**English** | [한국어](../../locales/ko/pages/packages/galerkin/magnetostatics_3d.md)

## Formulation and conventions

`galerkin.magnetostatics3d` solves, on a conforming tetrahedral mesh (`Mesh3D`) in metres,

```text
curl(nu curl A) = J,   B = curl A,   nu = 1 / (mu0 mu_r)
```

for the magnetic vector potential A in lowest-order Nedelec (Whitney) edge elements
(`galerkin.edge3d`): one degree of freedom per edge, the line integral of A from the lower to the
higher node id, in Wb. B is constant in each tetrahedron, in T; `mu_r` is a positive real constant
per tetrahedron (`region_permeability` builds it from region names).

- **Boundaries.** Faces of the tags named in `flux_walls` carry `n x A = n x A_wall`: zero by default
  (no normal flux, a perfect conductor), or the tangential trace of a given `wall_vector_potential`
  (its edge line integrals, 6-point Gauss–Legendre). Every other exterior face is natural:
  `n x H = 0` (a magnetic wall, B normal to it).
- **Gauge: tree–cotree.** The curl–curl matrix is singular on the gradients. The degrees of freedom
  of a spanning tree of the node graph are set to zero, which removes exactly those. The nodes of
  each connected flux wall form one super node of the graph, so the tree has (free nodes + wall
  components − 1) edges, the dimension of the gradient kernel; the remaining cotree block is
  symmetric positive definite and is factorised by SuperLU ([factorization order](#factorization-order)). Chosen over a small mass
  regularisation `eps M` because it has no parameter, so `K a = b` holds on the cotree and the
  energy `a.K a / 2` equals half the source work `b.a` to solver precision (with `eps M` they differ
  by `O(eps)`), and because its block is smaller and fills less (below). A breadth-first and a
  depth-first tree give the same B to 1e-10. A void shaped like a ring needs more: see
  [holes through the mesh](#holes-through-the-mesh).
- **Sources.** The load is `b_e = int J . W_e` for a current density J constant per tetrahedron, in
  A/m². It must be discretely compatible: orthogonal to every kernel gradient, i.e. no current out
  of a node's patch, none through a natural face and no net current between two disconnected flux
  walls. `solve_magnetostatics_3d` measures `max_v |G_v . b| / max_v (|G_v| . |b|)` over the kernel
  gradients `G_v` and refuses a load above `COMPATIBILITY_LIMIT` = 1e-12. Two builders make
  compatible loads by construction:
  - `conduction_current_density(mesh, conductor, current=, terminals=(in, out) | cut_faces=)`: the
    DC conduction distribution `J = -sigma grad phi` (P1, uniform sigma) in the conductor regions,
    driven between two terminal face sets (on flux walls) at potentials 1 and 0, or around a closed
    loop by a cut surface across which phi jumps by 1 (the cut's nodes are duplicated on its + side,
    the side its right-hand face normals point to). `G^T b = 0` on the free nodes is then the
    conduction finite-element equation itself. The current is the variationally consistent one,
    `I = sigma int |grad phi|^2 / V` (power over voltage), and J is scaled to the requested current.
  - `curl_current_density(mesh, T)`: `J = curl(Pi T)` with Pi the Nedelec interpolant of a field T in
    A/m. By the commuting diagram it is the Whitney 2-form interpolant of `curl T`, divergence free
    exactly on any mesh, and the current through a surface of mesh faces is the circulation of `Pi T`
    around its rim.
- **Inductance.** `inductance_matrix_3d` solves k excitations with one factorisation and returns the
  linkage matrix `L_ij = b_i . a_j / (I_i I_j)` and the energy matrix from `a_i . K a_j` (its
  diagonal `2 W_i / I_i^2`); they agree to solver precision. Loops close through the flux walls.
  A partial (PEEC) inductance of an open segment, with no return path, is not defined in a bounded
  domain and is not offered.

## API

Internal module for now: the keyword-only SI surface of the public API waits for the
names `magnetic_vector_potential`, `magnetic_flux_density`, `magnetic_energy` and `inductance` that
[2D magnetostatics](magnetostatics.md) registers to be wired in. The functions take SI values:

- `solve_magnetostatics_3d(mesh, *, current_density, relative_permeability=1.0, flux_walls=(),
  wall_vector_potential=None, tree="bfs")` returns `Magnetostatics3DResult` with
  `vector_potential` (E,) Wb, `magnetic_flux_density` (T, 3) T, `magnetic_energy` J, `source_work`
  `b.a` J, the `load`, the `stiffness`, the `gauge` and the `compatibility` residual. A
  `current_density` of shape (T, 3, k) solves k excitations at once. `solver="hx-pcg"` (linear problems
  without magnets or nonlinear materials; needs the optional `galerkin[amg]`) solves iteratively
  instead (see [iterative solve](#iterative-solve-hx-pcg)) and reports `solver_info`; the default
  `"direct"` is unchanged. Without PyAMG it raises `galerkin._amg.AMGUnavailableError`, an
  `ImportError` that names `solver="hx-pcg"` and the extra. An iteration that is not accepted falls back to the
  direct solve; with `direct_fallback=False` it is refused instead and nothing is factored. Both arguments are also
  `inductance_matrix_3d`'s.
- `inductance_matrix_3d(mesh, *, current_densities, currents, relative_permeability=1.0,
  flux_walls=())` returns `(L_linkage, L_energy, result)` in H.
- `conduction_current_density(...)` returns `(J, info)`; `curl_current_density(mesh, T)` returns J.

Refused: a load above the compatibility limit; `mu_r` not finite or not positive, or given as a
mapping; complex values; JAX or PyTorch values off the linear path ([derivatives](#derivatives-jax-pytorch)); a conductor with both or neither of terminals and a cut, an
empty or one-sided cut; an excitation with zero current. Not offered: nonlinear B–H, PEEC partial
inductance, eddy currents (stage 2), an iterative solve of nonlinear or magnet problems.

### Holes through the mesh

A void shaped like a ring, whose surface no flux wall closes, leaves a curl-free field that the gauge does not remove.
This holds for `solve_magnetostatics_3d` (every path), `inductance_matrix_3d` and the [harmonic](eddy_current_3d.md)
and [transient](transient_eddy_current_3d.md) eddy-current solves.

- **A current through the hole is refused** before anything is factorized, with its ampere-turns. Such a problem has no
  solution: the void acts like a core of infinite permeability. Earlier versions returned wrong values without an error,
  for example -1.6e7 H instead of 1.1e-7 H. Mesh the void with its material. If coils in series cancel in the hole, give
  them as one coil with the sum of their current densities.
- **Other loads are solved**: coils beside the hole, magnets and wall potentials. One edge per hole is held at 0, which
  does not change `B`, the energies or the inductances.
- **A flux wall around the tube of the void closes the hole**, and a coil through it then has a finite inductance. In an
  eddy-current solve a conductor around the tube does the same; it carries a current that cancels the ampere-turns.
  A band that is cut open does not close it.
- The test reads the faces of the mesh in integers. With the default `tree="bfs"` it took 0.5 s of a 35 s
  solve at 115,548 edges, and 0.13 s of 1.8 s at 29,904. `"dfs"` is slower: 2.3 s, and on an unstructured mesh of
  29,904 edges 3.2 s of 5.1 s.
- With `solver="hx-pcg"` a mesh with a hole may fall back to the direct solve, as before; `solver_info` says so.

As a safety net every direct solve must reach a relative residual of 1e-3. Singular matrices gave 0.3 and more. Sound
solves stay near 1e-11, but a large ratio of permeabilities costs digits: 2.9e-8 at `mu_r` = 1e6 and 2.9e-5 at 1e9, on
one mesh with `tree="dfs"`, and about 20 times less with `"bfs"`. A solve between 1e-8 and 1e-3 is returned without a
notice, and the result has no field for it. To check one, compare `stiffness @ vector_potential` with `load` on
`gauge.cotree_edges` (linear solves without wall potentials), or compare the two trees.
That residual does not show the error of B beside iron of a [large permeability](#large-permeabilities), where the solve is corrected.

## Validation

Cases and acceptance criteria were registered before any code or result (2026-12-07); the
tests run the coarse end of each series (`tests/galerkin/test_magnetostatics3d.py`). Relative
error is `x / reference - 1`; the observed order is between neighbouring meshes, with
`h = (volume / tetrahedra)^(1/3)` (T5: the common scale of its graded sizes); the extrapolation fits
`Q = Q_inf + C h^p` through the last three meshes. Measured on one Linux container (4 cores,
Python 3.13, SciPy 1.18.1, SuperLU), 2026-12-07.

| Case | Reference | Finest error | Observed orders | Extrapolated | Criterion | Verdict |
|---|---|---|---|---|---|---|
| T1 toroid, rectangular section, `J = curl(Pi T)`, Kuhn box n = 14, 28, 42 | `mu0/(2 pi) F (h + 2t/3)`, exact; no box error | -1.116e-2 | 1.77, 1.88 | +1.6e-3 (p = 1.71) | final ≤ 1e-2, order ≥ 1.0, extrapolated ≤ 3e-3 | final **not met** (1.116e-2); order and extrapolation met |
| T2 coaxial line per length, DC terminals on z0/z1, natural outer surface, Gmsh clmax 0.1 → 0.0175 | `mu0/(2 pi) F` | -5.26e-4 | 2.18, 3.36, 1.68, 2.03 | +4.5e-4 (p = 1.27) | ≤ 5e-3, ≥ 1.5, ≤ 1e-3 | met |
| T3 the T2 cross-section in `galerkin.magnetostatics` (2D A_z) | 3D value | 3D − 2D: 8.2e-4 (2D error -1.34e-3) | 2D: 1.98, 2.70, 2.07, 1.84 | 2D: -3.8e-4 | difference ≤ the larger error | met on every mesh |
| T4 sphere mu_r = 4, exact tangential A on the box, Gmsh clmax 0.15 → 0.05 | `B_in = 3 mu_r/(mu_r + 2) B0` | mean B_z -6.12e-3; L2(B) 2.42e-2 | mean 1.86, 1.66, 2.11; L2 1.00, 0.86, 1.08 | mean +7.3e-3 | mean ≤ 1e-2; L2 order ≥ 0.8, L2 ≤ 5e-2 | met |
| T5 two coaxial tori R = 0.5, a = 0.05, dz = 0.2, cut-driven DC; box half-width 2, scale 1 → 0.5 | Neumann integral of `j ~ 1/rho` (quadrature self-check ≤ 2e-6) | L11 -2.03e-2; M -2.28e-2 | L11 1.16, 1.57, 1.51; M 0.93, 1.03, 0.77 | L11 +2.8e-3, M -2.0e-3 after removing the box share | extrapolated ≤ 2e-2 | met; the finest mesh (scale 0.4167) **refused** (below) |

T1's energy-defined L equals its linkage L to 1.8e-13, so its orders are the same. T5's box share,
fitted as `e_inf + c L^-3` on half-widths 1.5, 2, 3 (residuals ≤ 7e-5), is -5.6e-3 for L11 and
-1.37e-2 for M at half-width 2; at half-width 1 it is -7.0e-2 and -12.6e-2.

Structural checks, every mesh above: energy against linkage ≤ 1.8e-13; matrix symmetry ≤ 3.6e-15;
T5 matrices positive definite (smallest/largest eigenvalue 0.42); compatibility residual ≤ 8.3e-16
for `curl(Pi T)` and terminal sources and 1.8e-13 to 4.9e-13 for the cut-driven rings; a breadth-
and a depth-first tree give B within 1e-10. scikit-fem `ElementTetN0` with an `eps M` gauge on
T1 at n = 8 agrees to 2.3e-12 (L) and 1.7e-12 (B)
([reference comparisons](../../reference-comparisons.md#3d-magnetostatics)).

**The compatibility gate.** The registered refusal limit is 1e-12. The two-ring mesh at scale 0.4167
(285,793 tetrahedra) is refused at 1.425e-12, and an earlier two-ring mesh with near size 0.0167 and
far size 0.25 at 1.097e-12. The cut-driven DC potential runs from 0 to 1 around the loop, so its
rounding is that of an O(1) potential, not of the current. One ring per mesh (one DC source):

| Box half-width | Near size (m) | DC source | J sampled at centroids | DC with +1e-3 current on one half |
|---|---|---|---|---|
| 1.0 / 1.5 / 2.0 / 3.0 | 0.025 | 8.2e-14 / 1.6e-13 / 8.6e-14 / 1.5e-13 | 2.6e-3 | 8.7e-5 to 8.9e-5 |
| 2.0 | 0.04 / 0.032 / 0.025 / 0.02 / 0.0167 | 2.8e-13 / 1.2e-13 / 8.6e-14 / 9.3e-14 / 7.6e-13 | 6.7e-3 to 2.0e-3 | 8.7e-5 to 1.4e-4 |

The DC residual shows no clean `eps L / h` trend (it is flat in box size and not monotone in h);
incompatible sources sit at least eight decades above it. Changing the limit is a decision recorded
outside this change; until then the limit stays 1e-12 and such meshes are refused.

**Cause of the T1 miss (post hoc, 2026-12-22; the verdict above stands).** The T1 error is an ordinary
discretization error whose constant is larger than the registration assumed. The source T has kinks on the
cylinders r = a, b, c and on the planes z = −t, h + t, which the Kuhn box does not align with.

The experiment carried the same series to n = 56 and n = 70, solved with `solver="hx-pcg"`. On this case
hx-pcg agrees with the direct solve to 1e-10, and the re-run reproduces n = 14, 28, 42 as −8.183e-2,
−2.393e-2, −1.116e-2.

The prediction was fixed before these runs: the three-point fit through n = 14, 28, 42 (p = 1.70,
e_inf = +1.7e-3) gives −6.21e-3 at n = 56 and −3.71e-3 at n = 70, within 30 %.

The measured errors are −6.38e-3 and −4.11e-3, 2.8 % and 11 % from the fit. The observed orders rise to
1.94 and 1.97, and |e| < 1e-2 from n = 56 on. So the n = 42 value of 1.116e-2 is the error constant of a
mesh one level too coarse for the 1e-2 bound, not a defect. The positive fitted limit is a pre-asymptotic
fit value: the errors stay negative and approach 0 at an order near 2.

## Nonlinear B–H

`solve_magnetostatics_3d(..., magnetic_material={region: FrohlichBH | BHCurve}, iteration_limit=50)`
takes the single-valued isotropic curves of [2D magnetostatics](magnetostatics.md). A region takes
either a `relative_permeability` (which must stay 1 on curve regions) or a curve; one excitation per
solve. B = curl A is constant on each tetrahedron, so the energy `sum V w(|B|)`, the residual and the
consistent tangent `V curlW^T [nu I + (dH/dB - nu) b b^T] curlW` (nu = H/B) are exact: there is no
quadrature choice. Newton starts from the linear solve with the curves' initial reluctivity, uses an
Armijo line search on the energy functional and the 2D engine's stop (free residual over the load
scale and correction over max |a| both ≤ 1e-10; the last correction is not applied). When the
Armijo decrease asked for is at most 1e-12 times the functional's scale |a·Ka/2| + |W| + |b·a| (below
its rounding) and all 30 halvings fail, the line search accepts the first halving whose free residual
is below the current one. This step never ends the iteration; the stop above decides convergence.
The rule was added after a nonlinear rod case that stalled at a free residual of 1.6e-10 (the
round-off factor 1e-12 was chosen after seeing that case; `tests/galerkin/test_magnetostatics3d_line_search.py`).
Whether a full solve reaches the regime depends on the platform's rounding (that case stalled with
one Linux BLAS kernel only), so the tests check the line search on constructed inputs and the full
solve only for its convergence.
The tree–cotree gauge is unchanged; the tangent is refactorised every iteration. The material, its tangent and the
line search are shared, unchanged, with the [3D transient engine](transient_eddy_current_3d.md#saturable-iron)
(`galerkin._magnetostatics3d_common`). The result adds
`magnetic_coenergy`, `newton_history`, `tangent`, `residual` and `last_step`. Discretely
`I Lambda - (W + W') = a^T r` exactly (r the residual at the stop), which the record reports beside
the identity.

Registered before results (revision 2, 2026-12-07); Froehlich curve mu_i = 1000, B_s = 1.6 T.
Measured on one container, one process at a time.

| Case | Reference | Meshes | Finest error | Observed orders | Extrapolated | Criterion | Verdict |
|---|---|---|---|---|---|---|---|
| M1 toroid core, I1 = 1297.6 A (core mean B 0.5 T) | exact (1D quad of `H B(H)`) | conforming, clmax 0.1·s, s = 1 → 0.5 (12,524 → 79,042 unknowns) | Λ -1.04e-3 | 2.33, 2.58, 2.84 | +3.4e-4 | final ≤ 1e-2, order ≥ 1.0, extrapolated ≤ 3e-3 | met |
| M1, I2 = 36298.9 A (1.5 T) | as above | as above | Λ -1.14e-3 | 2.11, 2.27, 2.87 | +1.36e-3 | as above | met |
| M1, I3 = 1580259.8 A (2.5 T) | as above | as above | Λ -6.44e-3 | 1.14, **0.88**, 3.66 | **no fit** (no root of the three-point model) | as above | final met; **order and extrapolation not met** |
| M2(a) coax with Froehlich sleeve, I = 20114.2 A | exact Λ′ | clmax 0.1 → 0.025 | 3D -4.6e-4; 2D -2.4e-3 | 3D 2.55, 0.83, 2.18 | no fit | 3D final ≤ 5e-3; 3D − 2D ≤ the larger error on every mesh | 3D final met; **3D − 2D not met at clmax 0.05** (1.73e-3 > 1.30e-3), met on the other three |
| M2(b) coax with an off-centre block | `galerkin.magnetostatics` 2D twin | clmax 0.1 → 0.025 | 3D − 2D: 2.44e-2, 7.84e-3, 3.65e-3, 1.77e-3 | — | — | finest ≤ 5e-3, decreasing | met |

Consistency (M3, every mesh): `dLambda/dI` by the tangent against a Richardson central difference
(steps 1e-3 I and 5e-4 I) ≤ 7.8e-9 and `dW'/dI = Lambda` ≤ 9.0e-9 (bound 1e-6); the pointwise
identity `w + w* = H B` ≤ 1.1e-15; the two-conductor incremental matrix symmetric to 1e-17 and its
L21 against a difference ≤ 2.5e-12. `I Lambda = W + W'` (bound 1e-10): met except M1 I1 at s = 0.8,
**1.5e-10**, where `a^T r / a^T b` is the same 1.5e-10 — the stop's residual, not the material.
Newton (M4): at most 8 iterations, no damped step in any registered solve; the registered order
estimate `log r_(k+1) / log r_k` on the last pair with `r_(k+1) ≥ 1e3 eps_floor` (eps_floor =
2.03e-16, measured before results) is **1.25–1.85, below the registered 1.8** except one mesh; the
residual sequence is quadratic with a large constant (`r_(k+1) / r_k^2` about 2e5), which that
estimate reads as a lower order. Post-hoc diagnostic only: the three-point order
`log(r_(k+1)/r_k) / log(r_k/r_(k-1))` on the same pair is 1.81–2.07 (1.62–1.73 at I3). A linear curve
converges in one iteration with linkage equal to stage 1 to ≤ 9.3e-13 (met); its **B differs by up to
3.6e-11, above the registered 1e-12**: the post-hoc check B difference ≤ the B of the unapplied last
step (3.5e-11 to 2.8e-10) holds, both being rounding of the two solves at a 1000:1 permeability
contrast. The registered judgements that were not met are asserted unchanged in
`tests/galerkin/test_magnetostatics3d_nonlinear_registered.py`, kept out of batches.

An independent scikit-fem comparison (same coarsest M1 mesh, I2, gate 1e-8 on Λ) is assigned to a
separate record.

**Causes of the M1 (I3) and M2(a) misses (post hoc, 2026-12-22; the verdicts above stand).** Two
experiments were defined before the runs. The registered ladders were reproduced first: M1 at s = 1,
0.8, 0.63, 0.5, finest −6.44e-3; M2(a) at clmax 0.1, 0.05, 0.035, 0.025, finest −4.6e-4, the orders on h
= clmax.

The jitter experiment tests mesh-realization noise. The finer mesh of the first anomalous pair is
re-meshed at five scales (×0.98 … ×1.02), each error is detrended by order 2, and the range R is compared
with the smallest anomalous step S. The verdict is "noise" if R ≥ 0.5 S, "not noise" if R ≤ 0.2 S, and
"not decided" in between.

The region split checks which region carries the error. It splits I Λ = W + W′ = Σ V H·B into regions,
each against its exact share.

- **M1 at I3 (2.5 T).**
  - Jitter at s = 0.63: R = 5.4e-4 against S = 3.5e-3 (0.15 S). Mesh-realization noise is ruled out; the
    I1 control gives 2.2e-4.
  - Region split: the core's error is smooth (−5.1e-3, −3.1e-3, −1.7e-3, −9.0e-4). The anomaly sits in
    the air, whose relative error is −12.5 %, −10.2 %, −8.7 %, −3.6 % at I3 and almost the same, −12.0 %,
    −9.9 %, −8.5 %, −3.5 %, at I1.
  - The air's irregular convergence on this ladder (orders 0.9, 0.7, 3.8) is therefore a property of the
    air field on these meshes, independent of the current and of the nonlinear solve.
  - At I1 the air holds 0.075 % of I Λ and is invisible. At I3 the saturated core passes 15.7 % of I Λ to
    the air, which makes the anomaly visible in Λ.
  - Ruled out as well: the core's faceted volume (≤ 1.8e-4 off) and the Newton stop (the energy identity
    holds to ≤ 1.4e-10).
  - Why the air error converges irregularly on these Gmsh meshes is not identified.
- **M2(a) at clmax 0.05.**
  - Jitter at clmax 0.035: R = 7.5e-4 against S = 2.3e-3 (0.33 S): not decided.
  - Region split: the anomaly sits in the iron sleeve, whose error changes sign at clmax 0.05 (−6.6e-3,
    +1.5e-3, −9.3e-4, −4.4e-4). Its faceted volume is off by only 1.8e-4 there.
  - The registered 0.035 mesh is itself an outlier among its re-meshed neighbours (−9.6e-4 against −1.4e-3
    to −1.7e-3). The cause of the sign change is not identified.
  - The clause's own quantity, d = 3D/2D − 1, was also measured per sample. The 2D twin is the 3D mesh's z0
    triangulation, as in the registered check (public commit 4bb397d4c), so each re-meshed sample moves both.
    The ladder is d = 2.96e-3, 1.73e-3, 3.46e-3, 1.91e-3. At clmax 0.035, R = 6.1e-4 against the flagged step
    1.7e-3 (0.35 times): not decided.
  - The rule is "noise" if R ≥ 0.5 × the largest flagged step and "not noise" if R ≤ 0.2 × the smallest; five
    samples can underestimate the range. M1 at I3 has two flagged steps, 3.5e-3 and 8.6e-3. R is 0.15 and 0.06
    times them, so "not noise" holds against the smaller one too.

## Permanent magnets and force

`solve_magnetostatics_3d(..., permanent_magnet={region: (remanent_flux_density (3,), recoil_relative_permeability)})`
adds linear magnets `B = mu0 mu_rec H + B_r` (the names of [2D magnetostatics](magnetostatics.md)). The
load `int nu B_r . curl W_e` is exact (B_r and nu constant per tetrahedron) and compatible for any
B_r; the energy is `1/2 int nu |B - B_r|^2`. Refused: magnets with `magnetic_material`, a magnet region
with `relative_permeability != 1`, a complex, non-finite or non-3-vector B_r, `mu_rec <= 0`.

`magnetic_force_3d(result, *, body, thickness, moment_origin=None)` returns `force` (N), `moment`
(N m), the shell's tetrahedra and the shell weight g. `F = -sum_T V_T T_T grad g_T` with the Maxwell
stress `T = nu0 (B (x) B - |B|^2 I / 2)` and `g = max(0, 1 - d/thickness)`, d the exact point–triangle
distance to the body's surface (g = 1 on the body). The moment is the virtual work of the interpolated
rotation `u_n = g_n w x (x_n - x0)`, the exact derivative of the discrete energy when the body's
magnetisation turns with it. The shell must be current-free vacuum (mu_r = 1, no magnet) and clear of
the outer boundary.

Registered before results (2026-12-07), with a mesh-definition supplement before results (numbers as
`repr(round(x, 12))`, `-clmax = h_out`). All cases use `mu_rec = 1` (rigid magnetisation), so the
closed forms are exact for the sphere; the mesh is a faceted sphere, whose O(h²) volume difference is
part of the error. Exact tangential A on the box walls (no truncation error). Meshes s = 1 → 0.5
(Ball fields h_in = a/5 s, h_out = a/2 s), at most 155,678 unknowns; one process at a time.

| Case | Reference | Finest error | Last orders | Extrapolated | Criterion | Verdict |
|---|---|---|---|---|---|---|
| P1 magnetised sphere (a = 0.1 m, B_r = 1.2 T), mean B_z inside | `2 B_r / 3` | -6.59e-3 | 1.71, 1.83 (L2(B) 0.84, 0.91) | +1.9e-3 | ≤ 1e-2, ≥ 1.2, ≤ 3e-3; L2 order ≥ 0.8 | met |
| P2 two spheres 0.35 m apart, force on sphere 2 (shell 0.03 / 0.06 m) | dipole–dipole `grad(m2 . B1)`, -639.73 N | -9.24e-3 / -5.96e-3 | **30.0, -25.8 / 4.41, -2.16** | **-1.35e-2 / no fit** | ≤ 2e-2, ≥ 1.0, ≤ 5e-3 | final met; **orders and extrapolation not met** (values -598, -659, -640, -634 N: not monotone) |
| P3 sphere 0.2 m over a `mu = inf` plane (natural face), F_z | image dipole, -375.00 N | -1.27e-3 / -3.73e-3 | 2.75, 11.6 / 4.16, 2.44 | **no fit / no fit** | as P2 | final and orders met; **extrapolation not met** |
| P4 sphere in B0 = 0.5 T x̂, moment | `m x B0`, 2000.0 N m | -3.66e-3 / -3.57e-3 | 2.07, 1.93 / 1.98, 2.11 | -7.3e-4 / +8.8e-4 | as P2 | met |

Shell difference (finest mesh, criterion ≤ 2e-2): P2 3.3e-3, P3 2.5e-3, P4 8.6e-5 (met; on the
coarsest meshes 2.9e-2, 1.1e-2, 1.7e-5). Components that vanish by symmetry, finest: P2 8.9e-3,
P3 4.8e-3 of |F|, P4 force 1.1e-4 of |tau|/a (≤ 1e-2, met). Load against the independent
surface-current path `int (M x n) . W dS` (three-point face rule): ≤ 4.3e-15 on every mesh;
compatibility ≤ 3.8e-16. Virtual work (s = 1, steps 1e-4 a and 5e-5 a, Richardson, ≤ 1e-6): P2 force
2.5e-9 and moment 5.6e-8 (met), P4 moment 3.8e-10 (met), **P4 force 1.6e-6 (not met)** — a force
that is zero by symmetry (|F| = 9.1 N against |tau|/a = 2e4 N), so the relative measure divides by a
discretisation residue. Post hoc (after the first results): the first difference harness rotated
the mesh but not the body's B_r, which is not the motion the moment is the derivative of (it gave
0.136 and 0.9994 relative); the harness now turns B_r with the body. P5 (reported only): with
`n x A = 0` walls the mean-field shift is -2.3e-2, -6.8e-3, -2.9e-3 at box half-widths 0.3, 0.45,
0.6 m, exponent 3.00 in a/L (the dipole's). The registered judgements not met are asserted in
`tests/galerkin/test_magnet_force3d_registered.py`, kept out of batches.

Diagnosis after the verdicts (post hoc; the registered verdicts above do not change). Hypothesis:
the faceted magnet volume V_h changes with the mesh, and the force goes as V1h V2h. Measured without a
solve on the same meshes: V_h/V = 0.9856, 0.9907, 0.9942, 0.9964, smooth and monotone, and the region
centroid is within 1.6e-5 m of the sphere centre. Dividing by the faceted dipole reference (moments
B_r V_h/mu0 at the region centroids) takes the P4 error to ≤ 5.5e-4 (the P4 error is almost all
volume), but leaves the P2 and P3 values non-monotone (P2 spread 9.5e-2 → 8.7e-2 at the 0.03 m shell).
So volume and position do not explain the P2/P3 behaviour; its cause is not identified. At s = 1 the
shell force equals the derivative of the discrete energy (virtual work above), so the variation is in
the discrete energy, not in the force post-processing.

**Cause of the P2 force orders (post hoc, 2026-12-22; the verdicts above stand).** The cause is
mesh-realization noise in the discrete energy. The test was the jitter rule fixed before the runs: the
finer mesh of the first anomalous pair is re-meshed at five scales (×0.98 … ×1.02), each error is detrended
by order 2, and the range R is compared with the smallest anomalous step S. The verdict is "noise" if
R ≥ 0.5 S and "not noise" if R ≤ 0.2 S.

The registered ladder was reproduced first: −598.4, −659.3, −639.7, −633.8 N on the 0.03 m shell at s = 1,
0.8, 0.63, 0.5.

At s = 0.63 × 0.98 … 1.02, the 0.03 m shell force error is +9.3e-3, −1.7e-3, −2.3e-5, +3.2e-4, −2.75e-2. So
R = 3.6e-2 against S = 9.2e-3, that is 3.9 S. The 0.06 m shell gives R = 1.8e-2 against S = 2.3e-3
(7.5 S). Both are confirmed as noise. A 2 % change of the mesh size moves the force by up to 2.8 %, more
than the steps between ladder levels, so orders and three-point extrapolations taken from single meshes of
this family do not measure convergence. Supporting observation: at a fixed size the P1 mesh at s = 0.8
came out with 24,966 or 24,994 tetrahedra depending only on how the numbers were written in the .geo.

The verdict rule used here is "noise" if R ≥ 0.5 × the largest flagged step and "not noise" if R ≤ 0.2 × the
smallest. Five samples can underestimate the range, so "not noise" is the weaker verdict. Against every flagged
pair, P2 gives R = 1.18 and 3.9 times the steps (0.03 m) and 1.26 and 7.5 times (0.06 m).

P3, the sphere over the μ = ∞ plane, follows the same rule. Its registered ladder was reproduced: −2.47e-2,
−3.58e-2, +1.85e-2, −1.27e-3 (0.03 m shell) and −1.38e-2, −1.77e-2, +6.55e-3, −3.73e-3 (0.06 m shell), at
s = 1, 0.8, 0.63, 0.5.
- Shell 0.03 m: re-meshed at s = 0.5 × 0.98 … 1.02, R = 8.8e-3 against the flagged step 2.0e-2 (0.45 times).
- Shell 0.06 m: at s = 0.63, R = 7.9e-3 against 2.4e-2 (0.33 times).

Both are not decided. The error also changes sign between s = 0.8 and 0.63 on both shells. The cause of the P3
extrapolation failure is not identified.

## Iterative solve (hx-pcg)

`solver="hx-pcg"` solves every edge off the flux walls (no tree gauge) by the conjugate gradients of
the steady 3D heat iteration (`galerkin._spd_solve`: power-of-two scaling, relative tolerance 1e-13,
iteration cap, up to three corrections) with an auxiliary-space (Hiptmair–Xu) preconditioner: one
symmetric Gauss–Seidel sweep on the curl-curl block plus the nodal vector interpolation with one
smoothed-aggregation V-cycle (PyAMG 5.4.1, the fixed setup of the heat AMG option, three constant
near-null vectors). The block is semidefinite; the load is checked for compatibility as in the direct
solve and is not projected. A correction is accepted on B (`max |curl e| <= 1e-12 max |B|`, or more for
[large permeabilities](#large-permeabilities)); before
each correction the residual is projected onto the range of the block (its rounding-level kernel part
otherwise makes the correction equation inconsistent), by a grounded vertex Laplacian solved with the
heat AMG preconditioner, repeated up to three times until its kernel measure is at most the load's
or the rounding floor `64 * 2**-52`, whichever is larger (the measure is relative, so the floor scales
with the vector). Each iteration also projects the updated residual and the preconditioner output
onto the range with one such pass (the projected iteration): without flux walls the recursive residual
otherwise drifts into the kernel and the iteration stops early. An iteration that is not accepted
falls back to the direct solve; `solver_info["path"]` says which ran.

Most of the time goes to the vertex Laplacians. Since 2026-12-23 their coarser AMG levels are smoothed by PyAMG's scalar
kernel instead of its 1 x 1 block one, with the same bits: 852,650 unknowns took 165 s instead of 373 s on one thread (one
run each, 2.4 GiB). The times in the tables below are older.

Registered before any code (the pre-registration; the residual projection and its repetition were
amendments recorded before the registered runs, after development meshes outside the series).
Gates against the direct solve on the same mesh: (a) `max |dB| / max |B| <= 1e-10`; (b) linkage and
energy inductances within 1e-10; (c) no fallback; (d) bitwise determinism of two fresh single-thread
processes; (e) the default path's B bytes unchanged; (f) refusals and the fallback. The 1e-10 margin
is a size estimate (the accepted correction is at most 1e-12 of B; the direct solve's own rounding
was 1e-13 to 2.2e-12 in earlier records), not a proven bound. (e) was judged on B digests recorded on
Linux x86_64, CPython 3.12 with one thread. Those bytes follow the CPU's numpy and BLAS kernels (they
differed on a CI runner), so since 2026-12-10 the test suite checks (e) on any platform instead: a
default solve never runs the hx-pcg code, equals `solver="direct"` bit for bit and imports no PyAMG.

| Case | Free edges | dB | dL linkage / energy | Iterations (corrections, AMG levels, Laplacian) | hx-pcg time, memory | direct time, memory | Verdict |
|---|---|---|---|---|---|---|---|
| H1 T1 toroid, Kuhn n = 14 | 12,330 | 7.0e-14 | 1.9e-14 / 2.5e-14 | 48 (1, 3, 11) | 0.5 s, 0.12 GB | 0.5 s, 0.14 GB | met |
| H1, n = 28 | 104,124 | 4.9e-13 | 1.8e-13 / 3.5e-13 | 59 (1, 4, 15) | 3.7 s, 0.39 GB | 36 s, 1.7 GB | met |
| H1, n = 42 | 357,702 | 1.6e-12 | 1.9e-14 / 9.1e-14 | 72 (1, 4, 17) | 17 s, 1.1 GB | 605 s, 10.2 GB | met |
| H2 S1 solenoid with sigma = 0, no flux walls, s = 1, 0.8, 0.63, 0.5 | 22,549 – 80,740 | — | — | first iteration stops after 18, 7, 30, 32 | — | 0.3 – 1.1 s | **(c) not met**: direct fallback on every mesh (B and L are then the direct solve's) |

Times are the solve call alone, one process at a time, one BLAS thread; memory is the peak of the
whole process. (d) was met on H1 n = 14 (and on H2 s = 1, on its fallback path); (e) and (f) were met.
One projection pass sufficed on every H1 mesh.

Diagnosis after the result (it does not change the verdict): on the H2 meshes the AMG hierarchy of
the nodal block has four levels and the preconditioner is neither symmetric nor positive definite
(`u . M u < 0` for a random u), so conjugate gradients stop; the development mesh of the same case
with three levels converged. Without flux walls the nodal block keeps a large kernel, which the
coarsest pseudo-inverse of the fixed setup does not handle; this is the likely cause, not verified.

Two registered fixes followed, each pre-registered with its own gates before code and results.

- **Projected iteration.** The diagnosis above was revised: on the H2 meshes the recursive residual
  drifts into the kernel (its kernel measure grew from 1e-15 to 1e-1 near the target), so the
  iteration loses consistency. Projecting the residual and the preconditioner output each iteration
  kept every earlier mesh on the hx-pcg path, but the held-out T1 toroid without flux walls, n = 24,
  fell back: the first iteration converged in 31 iterations, and the residual projection before the
  correction stopped at rounding level (8.1e-16 to 9.1e-16) above the load's own measure (3.6e-16).
  Criterion not met.
- **Rounding floor.** The acceptance target of that projection became the larger of the load's
  measure and `64 * 2**-52`. The constant was fixed from meshes already seen: after two or more passes
  the measure stayed at or below 2.0e-15 (about 9 eps); before any projection it was at least 4.5e-3
  and after one pass at most 2.7e-14, so no residual is accepted unprojected. Judged on every earlier
  mesh and on six meshes made only for the judged runs (H4).

The stage-1 H2 meshes and the T1 toroid n = 24 did not meet criterion (c) as registered at the
time; after the rounding floor both stay on the hx-pcg path (table below), so the tests that asserted
those misses were not kept.

| Case | Free edges | dB | dL linkage / energy | Iterations (corrections, AMG levels, Laplacian) | hx-pcg time, memory | direct time, memory | Verdict |
|---|---|---|---|---|---|---|---|
| H1 T1 toroid, all walls, n = 14 | 12,330 | 7.1e-14 | 1.9e-14 / 2.5e-14 | 48 (1, 3, 1,089) | 1.0 s, 0.12 GB | 0.6 s, 0.14 GB | met |
| H1, n = 28 | 104,124 | 4.9e-13 | 1.8e-13 / 3.5e-13 | 59 (1, 4, 1,755) | 17 s, 0.39 GB | 33 s, 1.7 GB | met |
| H1, n = 42 | 357,702 | 1.6e-12 | 1.9e-14 / 9.0e-14 | 72 (1, 4, 2,539) | 80 s, 1.1 GB | 590 s, 10.2 GB | met |
| H2 S1 solenoid, no walls, s = 1, 0.8, 0.63, 0.5 | 22,549 – 80,740 | 1.2e-12 – 2.2e-11 | ≤ 4.6e-12 / ≤ 8.8e-12 | 67 – 82 (1, 4) | 4.0 – 17 s, ≤ 0.29 GB | 0.2 – 1.1 s, ≤ 0.23 GB | met |
| H3a G3 solenoid, no walls, s = 0.75, 0.45 | 41,206; 103,699 | 2.3e-11; 9.4e-11 | ≤ 1.7e-12 / ≤ 1.1e-11 | 91; 102 (1, 4) | 11 s; 28 s | 0.4 s; 1.5 s | met |
| H3b G3, flux wall on the side, s = 0.75, 0.45 | 40,666; 102,803 | 3.7e-12; 1.1e-11 | ≤ 7.8e-13 / ≤ 1.6e-12 | 91; 102 (1, 4) | 9.6 s; 26 s | 0.5 s; 1.3 s | met |
| H3c T1 toroid, no walls, n = 18, 24 | 31,909; 72,785 | 2.2e-13; 4.4e-13 | ≤ 6.0e-15 / ≤ 1.0e-14 | 55; 61 (1) | 3.2 s; 8.4 s | 1.0 s; 6.5 s | met |
| H4a T1 toroid, no walls, n = 30, 36 | 138,861; 245,474 | 9.9e-13; 8.9e-13 | ≤ 2.5e-14 / ≤ 3.7e-14 | 67; 73 (1, 4) | 18 s, 0.47 GB; 36 s, 0.76 GB | 18 s, 1.3 GB; 67 s, 2.8 GB | met |
| H4b G4 solenoid, no walls, s = 0.6, 0.4 | 79,588; 171,033 | 2.1e-11; 4.0e-11 | ≤ 6.9e-12 / ≤ 1.7e-11 | 87; 98 (1, 4) | 18 s; 47 s | 0.9 s; 2.4 s | met |
| H4c G4, flux wall on the side, s = 0.5 | 111,112 | 8.3e-12 | 2.6e-13 / 5.5e-14 | 92 (1, 4) | 26 s | 1.4 s | met |
| H4d T1 toroid, all walls, n = 32 | 157,463 | 6.1e-13 | 6.1e-14 / 1.5e-14 | 64 (1, 4) | 29 s, 0.55 GB | 57 s, 2.6 GB | met |

G3: core 0.03 m, winding 0.045 – 0.06 m, outer 0.08 m; G4: core 0.04 m, winding 0.05 – 0.065 m, outer
0.11 m (both n = 1000 /m, the S1 mesh rule). (d) was met on H1 n = 14 and H4b s = 0.6; (e), (f) and the
injection checks of the floor were met. The narrowest margin is H3a s = 0.45 (dB 9.4e-11 against
1e-10).

Performance, reported only (not a gate); times depend on the machine (a second run of n = 42 on
another machine took 85 s and 615 s, with the same B bytes). On the solenoid meshes (S1, G3, G4) the direct solve is
faster by a factor of 15 to 27, and on the small toroid meshes (up to 72,785 free edges) by up to 3.2.
On the toroid meshes from 104,124 free edges hx-pcg is as fast or faster and uses less memory (n = 30
without walls: 18 s each, 0.47 GB against 1.3 GB; n = 42 with walls: 80 s and 1.1 GB against 590 s
and 10.2 GB). The projected iteration costs two vertex-Laplacian solves per
iteration, so the n = 42 solve went from 17 s at stage 1 to 80 s.

### Large permeabilities

The residual of a correction is summed from the flux density of each tetrahedron, not formed with the assembled matrix, whose
rounding grows with the ratio of the permeabilities. With the matrix the corrections stopped at about 2.5e-12 of B at a ratio
of 1e4 and 4e-11 at 1e5, so beside iron of `mu_r` = 1e4 or more the iteration ran to its end and was never accepted. A
correction is now accepted at `min(max(1e-12, eps * max(nu) / min(nu)), 1e-10)`, `eps` = 2.2e-16, reported as
`solver_info["acceptance"]`: it leaves 1e-12 above a ratio of 4,500.

Seven geometries at `mu_r` = 1e3, 1e4, 1e5 and 1e6 (a core at two mesh sizes, gaps of 0.1 and 0.02 mm, a block beside the coil,
two materials, a yoke) were fixed before any was solved. The reference is the direct answer refined in long double.

| Gate | Result |
|---|---|
| all 21 problems up to `mu_r` = 1e5 end on the hx-pcg path | met, and so do the 7 at 1e6 |
| every accepted answer within 1e-10 of the reference in B | **registered, not met** at `mu_r` = 1e6: 1.01e-10 and 1.81e-10 in two of 7; at most 1.8e-11 up to 1e5 |
| every accepted answer within 1e-10 in energy | met, at most 2.2e-12 |

`solver_info["estimated_error"]` is an estimate of the relative error of B: the last correction plus `2 eps max(nu) / min(nu)`.
The factor 2 was chosen on these problems; on 16 others, fixed before they were solved, it was above the true error every time,
the largest being 1.3e-10 against an estimate of 4.6e-10 at 1e6. The last correction alone is not an error: it was up to 40 times
smaller.

The error grows as about 2e-16 times the ratio, the rounding of the load and of the flux density, so a smaller correction does not
lower it. The direct solve was further off, 2e-10 to 1.4e-8 at 1e5 and 2e-9 to 1.7e-7 at 1e6, and is now corrected once in the same
way.

Post hoc: much of the error at 1e6 belongs to the reference. It took the load in double precision, whose rounding is a current that
does not close, and iron answers it in proportion to its permeability. Against a reference whose load is formed in long double too,
the seven hx-pcg answers at 1e6 are within 3.6e-11, the block beside the coil at 3.6e-11 instead of 1.81e-10. The iteration projects
that part of the load away. A shell around the coil, solved later, is 2.0e-10 off at 1e6 (estimate 4.5e-10). The gate stays recorded as it was registered.

**The direct solve.** Above a ratio of 4,500 a linear direct solve, with magnets, prescribed wall potentials or several
excitations, is corrected once by its own factor from the same residual; below it nothing changes, bit for bit. JAX and PyTorch
solves do the same. On 20 problems (five geometries at the four permeabilities, criteria fixed before a corrected one was seen) the
largest error of B fell from 7.2e-10 to 6.0e-13 at 1e4, from 1.0e-8 to 4.3e-12 at 1e5 and from 7.0e-8 to 3.7e-11 at 1e6, within the
registered 1e-16 times `mu_r`, against the reference with the load in double precision. Post hoc, against the reference of the
paragraph above, the corrected direct solve was up to 2e-16 times `mu_r` off on these problems and up to 9e-16 times on four further
shapes, the most on a shell around the coil (9.0e-10 at 1e6), and up to 1.1e-14 times with `tree="dfs"`: its gauge keeps the part of
the load that does not close. The correction takes 0.5 to 2.3 % of the time of the factor. The nonlinear, eddy-current and transient
solves are not corrected.

Above the same ratio the energy, and the energy form of the inductance, are summed from the flux density, `nu |B - B_r|^2 / 2` per
tetrahedron, not from the assembled matrix: on 39 problems their largest error fell from 6.7e-12 to 2.4e-14.

A direct solve whose correction exceeds 1e-3 of the largest B is refused with a ValueError. From about `mu_r` = 1e9 the factor of
the `"dfs"` tree, and from 1e11 that of `"bfs"`, can be too inaccurate for one correction, and the field was wrong without a notice, by
up to 100 % at 1e12. Of 72 solves (four shapes, both trees, `mu_r` 1e2 to 1e12) none was refused up to 1e6; from 1e8 the 19 accepted ones
were within 8.2e-6 of the reference, and 11 of the 21 refused ones were within 1e-3. Where the flux path leaves the iron, `mu_r` = 1e6
gives nearly the same field; in a closed iron path B follows `mu_r`.

## Derivatives (JAX, PyTorch)

On the linear path (no `magnetic_material`, no `permanent_magnet`), `relative_permeability` (a scalar or
a per-tetrahedron array), `current_density` and the values returned by `wall_vector_potential` may be JAX
or PyTorch arrays. The result's `vector_potential`, `magnetic_flux_density`, `load`, `magnetic_energy` and
`source_work` then come back in that library with reverse-mode derivatives. `stiffness` stays the NumPy
matrix and carries no derivative. Build a region permeability in the library, for example
`jnp.where(mask, mu_core, mu_rest)`. A wall callable is evaluated once at the mesh nodes to see whether it
returns live values.

The ordinary NumPy solve runs first on the numbers and decides every number and check: compatibility,
gauge, and the `"direct"` or `"hx-pcg"` path. One more solve then attaches the derivative. K(ν) with
ν = 1/(μ0 μ_r) per tetrahedron, the load and the wall line integrals are formed in the inputs' library,
and a = a0 + δ is solved on the cotree edges by SciPy's sparse LU with its adjoint, both in the
[order](#factorization-order) of the NumPy solve. The tree edges are held
and the wall edges take their live values. This correction factors the cotree block whatever path the
NumPy solve took, so its memory is that of the direct solve:

Time and peak memory of the gradient of W with respect to μ_core, μ_rest and I on the T1 toroid with the
μ_r = 50 core (one process per run, one BLAS thread, Linux, 15 GiB, 2026-12-08, before the [order](#factorization-order) below):

| Mesh (tetrahedra) | NumPy solve | JAX gradient | PyTorch gradient |
|---|---|---|---|
| n = 14 (11,760) | 0.56 s, 432 MiB | 6.0 s, 688 MiB | 1.7 s, 548 MiB |
| n = 20 (33,600) | 3.2 s, 646 MiB | 17 s, 1,334 MiB | 13 s, 1,149 MiB |
| n = 28 (94,080) | 34 s, 2,031 MiB | 136 s, 4,273 MiB | 130 s, 3,960 MiB |
| n = 42 (317,520) | 625 s, 10,498 MiB | not run: out of memory | not run: out of memory |

Use `solver="hx-pcg"` for large NumPy solves. The derivative's correction still factors the cotree block.

Refused with a `TypeError`: live inputs with `magnetic_material` or `permanent_magnet` ("differentiated on
the linear path only"); live inputs of `inductance_matrix_3d`, which used to convert them silently (form
L from a live solve's energy instead, L = 2W/I²); JAX and PyTorch together; float32. Not provided:
derivatives with respect to the remanent flux density, the force by virtual work, or node positions.

Checks (`tests/galerkin/test_magnetostatics3d_derivatives.py`, 2026-12-08, criteria registered before the
code ran):

| Check | Criterion | Measured | Verdict |
|---|---|---|---|
| Fixed-flux identity dW/dμ_t = −\|B_t\|²V_t/(2μ0μ_t²) per tetrahedron, T4 sphere and two layered boxes | 1e-12 of the largest | ≤ 6.2e-13 | met |
| Fixed-current identity (+ sign), T1 toroid μ_r = 1 | 1e-12 | 1.71e-12 (JAX), 2.50e-12 (PyTorch) | **missed** |
| dW/dI = 2W/I (coax), dW/dB0 = 2W/B0 (sphere, boxes) | 1e-12 | within | met; on T1 not evaluated (an earlier assertion failed first) |
| Layered boxes against their closed forms | 1e-10, if κε·100 ≤ 1e-10 | κ = 6.7e4 and 1.1e5: not decidable (errors ≤ 1.7e-15) | not decidable |
| T4 sphere d(B_in)/dμ_r against 6B0/(μ_r+2)², clmax 0.1, 0.07, 0.05 | finest ≤ 2e-2, order ≥ 0.8 | −1.74e-2, order 2.1 | met |
| Toroid with a μ_r = 50 core: Richardson differences, per (objective, input) | 1e-8 | ≤ 2.96e-10 | met |
| Central-difference orders (μ inputs; steps 0.1, 0.05, 0.025) | [1.8, 2.2] | 2.000–2.009 | met |
| Live solve against NumPy, every field | 1e-12 | vector potential 4.5e-13; B 1.22e-12 | B **missed**; load, energy and source work not evaluated |
| Adjoint against the direct method (W), per pair | 1e-12 | μ_core, I ≤ 7.6e-13; μ_rest 4.79e-12 | μ_rest **missed**; L and the weighted B not evaluated |
| JAX against PyTorch, per pair (W, L, weighted B) | 1e-12 | μ_core, I ≤ 1.1e-14; μ_rest 9.8e-12 to 7.1e-11 | μ_rest **missed** |

Rows not evaluated were blocked by an earlier failing assertion in the same test.

A retry of the live-field and derivative-pair rows (registered 2026-12-09 before it ran,
`tests/galerkin/test_magnetostatics3d_derivatives_retry.py`) ran on an unseen case: the T1 toroid at
n = 12, core μ_r = 30, I = 1.5 A. Each quantity was compared with a long-double refined reference, the
threshold being 10× the float64 direct method's own error ρ there. The registered run (Linux x86_64, one
BLAS thread):

| Retry check | Verdict |
|---|---|
| Live solve against the reference: vector potential, B, energy, source work, load (JAX, PyTorch) | met |
| Derivatives of W, L and the weighted B against μ_core, μ_rest and I (JAX, PyTorch, their difference) | 23 of 27 met; **missed**: weighted B against μ_core (7.4e-14, 7.8e-14 against 6.4e-14) and against I (1.08e-13, 1.14e-13 against 8.0e-14) |

Post hoc observation (2026-12-15): ρ and the errors follow the OpenBLAS kernel, because the sparse LU
calls BLAS, so which derivative-pair rows miss depends on the machine. A CI runner (AMD EPYC, one BLAS
thread) whose virtual machine did not show AVX-512 made OpenBLAS choose its Haswell kernel, and there the
weighted B against μ_rest gave 5.34e-12 against 3.40e-12 (ρ 3.4e-13), a row the registered run met. The
same wheels on one Intel machine, one BLAS thread, with `OPENBLAS_CORETYPE` set to each kernel:

| OpenBLAS kernel | Live fields missed (of 10) | Derivative pairs missed (of 27) |
|---|---|---|
| SkylakeX | 0 | 4: weighted B against μ_core and against I (JAX, PyTorch), as registered |
| Haswell | 0 | 2: weighted B against μ_rest (JAX; JAX against PyTorch) |
| Zen | 0 | 2: as Haswell |
| Sandybridge | 0 | 3: W against μ_rest (JAX, PyTorch); L against μ_rest (JAX against PyTorch) |
| Nehalem | 0 | 0 |

The test therefore asserts the live-field rows only and prints the derivative-pair rows with their
verdicts; the thresholds are unchanged. To reproduce a kernel, set `OPENBLAS_CORETYPE` (for example
`OPENBLAS_CORETYPE=Haswell`) with `OPENBLAS_NUM_THREADS=1` before Python starts. The retry runs only on
Linux x86_64 with an 80-bit long double; with more threads the last digits can change as well.

The fixed-current identity on the toroid was not retried. It stays missed: the live path forms the
derivative with respect to μ_r from the assembled matrix entries of each tetrahedron, and that sum
cancels. A float64 adjoint written per tetrahedron in terms of B does not. The misses sit at the level of the cotree system's conditioning: κ of 6.7e4 already on the 6³ layered
box, and 2.6e5 on the toroid with the μ_r = 50 core, with the spanning tree used here. Only the
layered-box closed-form check carried a condition-number rule; the 1e-12 thresholds of the others are below what the solve's rounding
allows for the derivatives with respect to the large μ_r = 1 region. The values are not adjusted, and
the thresholds stand.

**Why the layered-box check could not be decided (post hoc, 2026-12-22; the verdict above stands).** The
decidability rule κε·100 ≤ 1e-10 needs κ ≤ 4.5e3. The registered 1-norm estimate of the cotree block grows
with both the layer contrast μ2/μ1 and the mesh:

| Boxes | Contrast 1 | Contrast 20 | Contrast 50 (registered) | Contrast 1000 |
|---|---|---|---|---|
| Normal field, n³ = 2³ / 4³ / 6³ | 1.3e2 / 1.1e3 / 3.8e3 | 4.9e2 / 7.8e3 / 2.8e4 | 1.1e3 / 1.9e4 / 6.7e4 | 1.2e4 / 3.7e5 / 1.3e6 |
| Parallel field, n³ = 2³ / 4³ / 6³ | 2.8e2 / 2.1e3 / 6.9e3 | 1.2e3 / 1.3e4 / 4.7e4 | 2.1e3 / 3.1e4 / 1.1e5 | 3.9e4 / 6.1e5 / 2.2e6 |

The registered case, contrast 50 on 6³, therefore sits 15 to 25 times above the limit. A box of that size
would have been decidable only at contrast 1 in the normal orientation. So the rule could not be applied by the
choice of case, not by a defect of the solve, whose errors were ≤ 1.7e-15. The hypothesis written before
the runs, a κ above the limit at every contrast, is refuted by the contrast-1 normal box.

## Factorization order

When the mesh has at least about 5 cells through its thinnest direction and 110 in the section of its two
shorter ones (a cube of 11 cells a side; the cells are counted along each axis, whatever their shape), the direct
solve, every Newton step and both passes of the derivative factor the cotree block with diagonal pivots in a
nested-dissection order made from the edge midpoints. A factor with a rounding-sized pivot, with a backward
error above 1e-10 on a check solve, or of a system within 1e-12 of singular, is made again as before: in SuperLU's minimum-degree order without pivoting, or
in SciPy's default ordering for the derivative. Those are also the factors of smaller, thinner and slender meshes,
whose results are bit-for-bit those before 2026-12-24.

Energy of the T1 toroid with the μ_r = 50 core and its gradient with respect to μ_core, μ_rest and I, before → after
(one process per run, one BLAS thread, Linux, 2026-12-24, with other work on the machine):

| Mesh (tetrahedra) | NumPy solve | JAX gradient | PyTorch gradient |
|---|---|---|---|
| n = 14 (11,760) | 0.4 → 0.4 s | 6.6 → 5.3 s | 2.1 → 1.7 s |
| n = 20 (33,600) | 2.5 → 1.6 s | 20 → 11 s | 9.5 → 4.4 s |
| n = 28 (94,080) | 26 → 6.7 s, 1,736 → 757 MiB | 164 → 35 s, 2,558 → 2,057 MiB | 101 → 19 s, 2,310 → 1,801 MiB |

The results of the larger meshes changed by rounding: by at most 3.5e-11 of the largest value in the tests, and their
derivatives there by at most 2.4e-12 of the largest input-scaled one, except for a permeability ratio of 1e6 on the T1
toroid. There the potential differs by up to 8.6e-7 and the flux density by up to 4.4e-7: the criterion registered for
the change, 1e-10, is **registered, not met** there. That block is ill-conditioned, so neither factor reaches 1e-10.
Against an iteratively refined solution (residuals in extended precision):

| Tree | Potential, former factor | new factor | Flux density, former factor | new factor |
|---|---|---|---|---|
| breadth-first | 4.9e-10 | 1.4e-9 | 2.0e-9 | 8.3e-9 |
| depth-first | 5.7e-7 | 3.2e-7 | 3.1e-7 | 1.3e-7 |

The derivatives pass 1e-10 earlier. On a box of 14³ cells the gradient of a weighted sum of B changed by 3.6e-13,
3.0e-12, 6.7e-11 and 6.2e-10 (input-scaled) at permeability ratios of 1e2, 1e3, 1e4 and 1e5. On meshes of this size
the peak memory of a gradient can also grow a little: by 9 % for four gradients in a row on that box, by 2.5 % for the
JAX gradient on the n = 14 toroid.

## Size limits

SuperLU on the cotree block in the minimum-degree order, before the order above; peak resident memory of the whole process:

| Mesh | Cotree unknowns | Factor and solve | Peak memory |
|---|---|---|---|
| Kuhn box 24³ (all walls), tree–cotree | 79,489 | 42 s | 2.3 GB (L+U 79.1 M nonzeros) |
| the same with `K + 1e-6 M` on every free edge | 91,656 | 47 s | 3.4 GB (141.2 M) |
| T1, n = 28 | 90,273 | 40 s (with source and assembly) | 1.70 GB |
| T1, n = 42 | 308,953 | 640 s (with source and assembly) | 10.1 GB |
| T5, scale 0.5 (graded) | 164,207 | 75 s (with meshing and both DC sources) | 2.4 GB |

The three T1/T5 rows were re-measured on 2026-12-07 with no other process on the 4 cores (one
process each, in sequence). The first record (37 s and 1.75 GB, 678 s and 10.2 GB, 76 s and 2.5 GB)
was taken while a second solve ran on the same cores; its times are not representative, though here
they differ little. The two box rows were measured alone.

Uniform meshes above about 3e5 unknowns do not fit a 16 GB machine comfortably with the direct
solve; `solver="hx-pcg"` solved T1 n = 42 (357,702 free edges) in 17 s and 1.1 GB against 605 s and
10.2 GB, but falls back to the direct solve where its preconditioner fails (H2 above).
