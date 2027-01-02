# Linear buckling of 3D solids

**English** | [한국어](../../locales/ko/pages/packages/galerkin/buckling3d.md)

`galerkin.buckling3d.solve_linear_buckling_3d` returns the lowest positive load
factors λ of a supported solid under the prestress of given loads: the loads
times λ make the linearized stiffness singular. The prestress σ₀ comes from the
static solvers: `traction` (Pa, by face tag) and `body_force_density` (N/m³) go to
`solve_elasticity_3d`; with a nodal `temperature` (K), `stress_free_temperature`
(K) and `linear_expansion_coefficient` (1/K) the thermoelastic solver
`solve_thermoelasticity_3d` is used, so a uniform temperature rise in a held
bar gives λ as the critical rise in K. `youngs_modulus` (Pa) and
`poisson_ratio` are scalars.

Two sets of supports are kept apart. `prestress_displacement` maps
`(node, component)` to metres for the static solve (default: the buckling
supports); give it when the buckling supports would hold back the prestress,
for example a column that must shorten freely under its end load.
`prescribed_displacement` gives the buckling supports, which must all be zero.
`mode_count` asks for that many factors.

A caller that solves the static state itself, with a solver of its own, passes the
displacement as `static_displacement` (`(node, 3)`, metres) instead of the loads. The
prestress is then the stress of that displacement, computed as the engine computes
its own (the element stress on `Mesh3D`, the stress at the 14 points on a
`QuadraticMesh3D`), and no static solve is made; the engine's own static displacement
gives the same factors, shapes and residuals, exactly. `traction`,
`body_force_density`, the temperature keys and `prestress_displacement` are refused
with it. A thermal prestress cannot be given this way: the stress of a displacement
holds no thermal strain. Studio's CAD buckling study uses it, so that its prestress is
the structural solve it records.

The result's `load_factor` holds the factors in ascending order,
`buckling_displacement` the modes `(mode, node, 3)` scaled so that the largest
component is +1, and `relative_residual` the residual of each pair in the
pencil. All three are dimensionless.

## Method

The problem is (K + λ K_σ(σ₀)) φ = 0 with K_σ = ∫ ∇Nᵀ σ₀ ∇N dV applied to each
displacement component. It is solved as (−K_σ) φ = θ K φ with θ = 1/λ, keeping
the largest positive θ. On `Mesh3D` (linear tetrahedra) σ₀ is constant per
element. On a straight-sided `QuadraticMesh3D` σ₀ is linear in each element and
K_σ is integrated with a 14-point degree-5 rule with positive weights, exact for
that integrand. Linear tetrahedra lock in bending: use the quadratic mesh for
slender members.

Small pencils (at most 96 free components) are solved densely. Larger ones use
ARPACK for the largest algebraic θ. If it has not converged after 20 iterations,
one factorization of K + λ K_σ at the load where the prestress reaches
Young's modulus ([below](#refusals)) tells whether a load factor lies below it: the matrix is
positive definite up to the lowest one. If none does, the solid is refused.
Otherwise the search goes on to 300 iterations, then to the largest |θ| in
growing sets (up to 256; a positive θ is accepted once it exceeds the smallest
|θ| of its set), then to inverse iteration from a shift just below the lowest
factor.
On all but small and
slender meshes K is factored by the Cholesky factor of
[3D elasticity](elasticity3d.md#factor-ordering), and otherwise, or when that refuses the matrix, in
SciPy's default ordering: a plate with 125,775 displacement components took 26 s and 1.3 GiB instead of
100 s and 2.5 GiB, prestress included.

## Refusals

- No load, or loads that give σ₀ = 0: "the prestress is zero: there is no
  buckling load".
- The lowest load factor lies above s, the load at which the prestress reaches
  Young's modulus: "no positive load factor up to s, the load at which the
  prestress [in region 'r'] reaches Young's modulus: linear buckling has no
  meaning beyond it, and a larger factor of the discrete equations is not
  returned". Such a factor may exist.
  - **How the prestress is measured.** Take |σ|/E per element, σ the largest
    principal stress and E the element's own modulus. The level is the value
    above which a tenth of its integral over the volume lies. The largest value
    is no measure: beside a line or a point that is held it grows without limit
    as the mesh is refined, and would refuse a real buckling load. In a column
    whose straps are held along lines the level stays at 1.47e5 from cells of
    b/4 to b/256 beside the lines, where the largest value falls from 32,000 to 560
    and the load factor is 1,806.
  - **Why.** The discrete problem often has factors far beyond that load. A bar
    held on one face and pulled on the other keeps compression beside the held
    face, and its pencil has a factor of 909,219 at a mean stress of 13 times
    Young's modulus. On finer meshes it wanders between 1.19e6 and 1.25e6. With
    ν = 0, where the held face stops no contraction, there is none.
  - **Soft parts.** Each part is compared with its own modulus, so a rubber strap
    that is stretched by its own length ends the range although the steel column
    it loads is still straight.
  - The refusal does not depend on the numbering of the nodes. Before 2026-12-23
    it did: two numberings of that bar in twelve were refused and ten gave
    909,219.
- Nonzero buckling supports, temperature options without a temperature, fewer
  positive factors than `mode_count`, and a relative residual above 1e-6.
  Before that last refusal, the pairs above the limit are refined: each group
  of factors within 1 % of each other takes one step of inverse iteration
  shifted 1e-6 under its lowest factor, and a Rayleigh-Ritz solve on the
  refined vectors. On thin and slender parts the search leaves the stiff,
  membrane directions in its vectors at rounding level (a steel plate 40 × 100
  × 1 mm: K v is 1/(6.9 × 10⁸) of |K| |v|, residual 1.7e-6); the step brings
  them down to the floor that rounding sets (7.9e-8 there), and the same limit
  judges the result. Below a thickness of about a hundredth of the length that
  floor itself passes 1e-6 (0.2 mm on 100 mm: 9 × 10⁻⁵), and the refusal
  stands. Pairs already within the limit are not touched.

## Validation

Steel, E = 200 GPa, ν = 0.3, α = 12e-6 1/K; criteria were fixed before the first
run. Criteria marked "registered, not met" are measured and reported, not asserted, and stay as registered. Tests: `tests/galerkin/test_buckling3d*.py`.

| Case | Reference | Result |
|---|---|---|
| Pinned square column, L/b = 20 and 40, P2, n = 1, 2, 4 cells across | Engesser shear-corrected Euler load | λ1, λ2 at n = 4 within −0.19 % and −0.05 %; order 3.5 to 3.6; tail ≤ 1.3e-5; centre-line mode within 6e-8 |
| Clamped-free column, same meshes | Engesser | within +0.22 % and +0.12 %, tail ≤ 7.6e-5, mode within 7.4e-4; **order registered, not met: 2.138 and 2.215 (L/b = 20), 2.103 and 2.175 (L/b = 40) < 3** |
| Cause of that order (registered 2026-12-22): the L/b = 20 clamped-free column with ν = 0, same meshes | order ≥ 3 for λ1; at n = 4 at most half as far from Engesser as with ν = 0.3 | order 3.57; −0.051 % against +0.219 % |
| Held bar, uniform rise of 1 K, L/b = 20 and 40 | π²b²/(12αL²) times the Engesser factor | −0.19 % and −0.05 %; order 3.6 |
| Two P2 meshes (a column and a plate) | an independent scikit-fem 12.0.2 solution | six factors agree to 7.0e-14 to 5.0e-11 relative, each within 10× the summed renumbering floors |
| Simply supported square plate (soft support: w = 0 on the edge faces), t/b = 0.02 and 0.05, m = 8, 16, 32 | Bryan's load reduced by a Mindlin estimate | one half wave each way; **registered, not met: −1.107 % > 0.5 % and −2.945 % > 1 % in magnitude; order 2.754 and 2.214 < 3** |
| Rectangular plate a/b = 2, hard simple support (w and the tangential displacement held on the edge faces), t/b = 0.03 and 0.06, P2 on 2m × m × 2 cells, m = 8, 16, 32 | Mindlin's load N_K/(1 + π²D(α² + β²)/(κGt)), mode (2, 1) | −0.069 % and −0.42 % (bands 0.5 % and 1 %), order 3.39 and 3.42, two half waves along x and one along y; a soft support (−1.8 %, −4.1 %) and σ₀ × 1.02 (−2.0 %, −2.4 %) are seen |
| σ₀ × 1.01, or σ₀ without its mean stress | the pinned column | seen: λ1 off by −1.2 % and +194 % |
| Tension, K_σ with its sign flipped, in-plane shear | refusal or not | refused, refused, not refused (forced fallback within 1.2e-15 of the direct search) |

## Limits

- Plates need a hard simple support. With w = 0 alone on the four edge faces
  (a soft simple support in a solid: the edges can rotate about their own line
  and slide in plane) the square plates stay below the plate reference by 1.1 %
  and 2.9 % at m = 32 and converge at order 2.2 to 2.8. The Mindlin reduction
  used in that criterion was twice the (1, 1)-mode correction
  N_K/(1 + N_K/(2κGt)), which by itself puts that reference low by about 0.2 %
  and 1.4 %. Holding the tangential displacement on the edge faces as well, the
  rectangular plates above meet the correct Mindlin load at −0.069 % and
  −0.42 % (bands 0.5 % and 1 %), at order 3.4. The meshes keep two layers
  through the thickness.
- Clamped-free columns converge at order 2.1 to 2.2 rather than 3, though the
  n = 4 factors are within 0.25 % of Engesser. Up to n = 5 (measured once, not
  a test) the order between successive meshes falls to 1.8 and the factor
  settles about 0.21 % (L/b = 20) and 0.12 % (L/b = 40) above Engesser: the 3D
  clamped face is not the beam's clamped end. The cause is the lateral strain that the clamped face
  holds back: with ν = 0 the L/b = 20 column converges at order 3.57 and lies 0.051 % below Engesser.
- Linear buckling only: no imperfections, no post-buckling path, no follower
  loads, and σ₀ from linear statics.
- Factors above the first one are returned as the discrete problem gives them, also beyond the limit of the refusal.
- **Compression on a held line or point** crushes the elements beside it: the lowest factor is then that of a local mode and falls as
  the mesh is refined (a stocky column, L/b = 5, on a line: 5684, 3148, 775, 192), at stresses below the limit. Spread such a
  support over a face, and compare two meshes.
- On a very coarse mesh a factor of the discrete problem can lie just below the limit: a cooled bar with one cell across gave
  34,996 K at 0.43 of it. Two cells and more are refused.
