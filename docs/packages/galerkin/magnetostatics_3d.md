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
  symmetric positive definite and is factorised by SuperLU. Chosen over a small mass
  regularisation `eps M` because it has no parameter, so `K a = b` holds on the cotree and the
  energy `a.K a / 2` equals half the source work `b.a` to solver precision (with `eps M` they differ
  by `O(eps)`), and because its block is smaller and fills less (below). The domain must be
  topologically trivial (a box or a cylinder; no hole through the mesh); a breadth-first and a
  depth-first tree give the same B to 1e-10.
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
  `current_density` of shape (T, 3, k) solves k excitations at once.
- `inductance_matrix_3d(mesh, *, current_densities, currents, relative_permeability=1.0,
  flux_walls=())` returns `(L_linkage, L_energy, result)` in H.
- `conduction_current_density(...)` returns `(J, info)`; `curl_current_density(mesh, T)` returns J.

Refused: a load above the compatibility limit; `mu_r` not finite or not positive, or given as a
mapping; complex, JAX or PyTorch values; a conductor with both or neither of terminals and a cut, an
empty or one-sided cut; an excitation with zero current. Not offered: nonlinear B–H, PEEC partial
inductance, eddy currents (stage 2), domains with holes, iterative or AMS preconditioned solves.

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

## Size limits

SuperLU on the cotree block, peak resident memory of the whole process:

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

Uniform meshes above about 3e5 unknowns do not fit a 16 GB machine comfortably. An AMS/AMG
preconditioned iterative solve is out of scope.
