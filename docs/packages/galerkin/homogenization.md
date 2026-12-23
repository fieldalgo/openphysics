# Periodic unit cells: effective conductivity and plane stiffness

**English** | [한국어](../../locales/ko/pages/packages/galerkin/homogenization.md)

[galerkin overview](overview.md)

`galerkin.homogenization` computes the effective (homogenized) thermal conductivity tensor and
the effective stiffness of a periodic microstructure from one unit cell meshed with P1 triangles
(plane stiffness) or P1 tetrahedra (full 3D stiffness): laminated layers, fibre or via arrays in a cross-section, filled
composites. NumPy values only; numpy and scipy are the only dependencies.

```python
from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity, mirror_quarter_cell
from galerkin.mesh import Mesh, rectangle_mesh

grid = rectangle_mesh(0.5, 0.5, 16, 16)           # a quarter of a cell, with a square inclusion at the cell's centre
inclusion = (grid.nodes[grid.triangles].mean(axis=1) > 0.25).all(axis=1)
quarter_mesh = Mesh(grid.nodes, grid.triangles, grid.boundary, grid.boundary_edges,
                    inclusion.astype(int), ["matrix", "inclusion"])
cell = mirror_quarter_cell(quarter_mesh)          # any mesh of the lower-left quarter, e.g. from meshine
k = homogenize_conductivity(cell, thermal_conductivity={"matrix": 0.3, "inclusion": 400.0})
k.thermal_conductivity                            # (2, 2) W/(m K): mean heat flux = -K mean gradient
c = homogenize_elasticity(cell, youngs_modulus={"matrix": 3e9, "inclusion": 70e9},
                          poisson_ratio={"matrix": 0.35, "inclusion": 0.22}, plane="strain")
c.elasticity_tensor                               # (3, 3) Pa on [eps_xx, eps_yy, gamma_xy]
```

## Contract

**Cell and mesh.** The cell is the axis-aligned bounding box of the mesh nodes, and the
triangles must fill it (a void is refused; give it a small conductivity or stiffness instead).
`periodic_node_map(mesh)` ties every node on the right edge to the left-edge node with the
same y, every top-edge node to the bottom node with the same x, and the four corners to the
lower-left corner; it raises `ValueError`, with the number of unpaired nodes and the largest
distance, when the opposite edges do not hold matching nodes within 1e-9 of the box diagonal.
Structured meshes (`rectangle_mesh`, `layered_rectangle_mesh`) match as they are. For a
general mesher, `mirror_quarter_cell(mesh)` reflects a mesh of the lower-left quarter about
its right and top edges: the result pairs node for node and keeps regions and region names
(for microstructures symmetric about both mirror lines). For other 2D cells,
[`meshine.generate(periodic=...)`](../meshine/overview.md#paired-sides) gives opposite sides the same nodes.

**Heat.** For a macroscopic gradient G the temperature is G·x + χ with χ periodic and
∫ k (G + ∇χ)·∇v = 0 for every periodic v. One solve per unit gradient gives
K_ij = (x_i + χ_i)ᵀA(x_j + χ_j)/|Y| with A the P1 stiffness. `thermal_conductivity` is a
scalar or a symmetric positive definite (2, 2) tensor in W/(m K), or a mapping of region names
to either. The result holds `thermal_conductivity` (2, 2), `temperature` (2, N) in K — the
fluctuation χ for the gradients 1 K/m along x and y, zero area-weighted mean — and
`heat_flux` (2, T, 2) in W/m², the element flux −k(G + ∇χ) whose area mean is −K G.

**Elasticity.** u = E·x + ũ with ũ periodic, for the unit macroscopic strains ε_xx = 1,
ε_yy = 1 and γ_xy = 1 (Voigt order of `galerkin.elasticity.constitutive_matrix`);
C_IJ = U_IᵀAU_J/|Y|, so the mean stress is C E. `youngs_modulus` and `poisson_ratio` are
scalars or region mappings (isotropic per region), `plane` is "strain" or "stress". The
result holds `elasticity_tensor` (3, 3), `displacement` (3, N, 2) in m (the fluctuations,
zero mean per component) and `stress` (3, T, 3) in Pa, whose area means are the columns of C.

One node is held to remove the constant (rigid translation) mode, then every fluctuation is
shifted to zero mean; the reduced system Pᵀ A P (P the tie matrix) is solved once by sparse LU
for all load cases. The primal (temperature or displacement) formulation gives tensors at or
above the exact ones on a given geometry: the energy error is positive.

**Position.** The macroscopic fields are measured from the cell's lower corner, so the position of the cell does not
enter the result. (With absolute coordinates, as before, a 10 µm cell drawn 100 mm from the origin lost digits: up to
6.5e-4 in the conductivity.) A mesh moved exactly gives the same tensors and fields to 1e-12; far from the origin the
coordinates themselves are rounded, which at 100 mm left up to 4e-12 in the tensors of such a cell and at 1 m up to 2.4e-11. The test of a cell with decimal
coordinates therefore allows 1e-10, and only the exactly moved ones 1e-12.

**Three dimensions.** A `Mesh3D` of P1 tetrahedra is a box cell: the faces x1, y1, z1 are tied to
x0, y0, z0 and the edges and corners to the lower corner by composition; `mirror_octant_cell`
reflects a mesh of the lower octant about its three upper faces. `homogenize_conductivity` then
gives a (3, 3) tensor (a scalar or (3, 3) conductivity per region), and `homogenize_elasticity`
(without `plane`, which a 3D cell refuses) an `ElasticityHomogenization3DResult`: `elasticity_tensor`
(6, 6) Pa on Voigt [ε_xx, ε_yy, ε_zz, γ_yz, γ_xz, γ_xy] (engineering shear), `displacement`
(6, N, 3) m and `stress` (6, T, 6) Pa in the same order. The linear solve is a sparse direct LU,
whose cost grows quickly: a 32³-cube cell (35 937 nodes, 107 811 elastic unknowns) took about
21 minutes and 6 GB on one thread, 24³ about 3 minutes.

**Thermal expansion (3D cells).** `homogenize_thermal_expansion` gives the free strain per kelvin of the cell without
mean stress, for one `linear_expansion_coefficient` (1/K) per region beside the two elastic constants:

```python
from galerkin.homogenization import homogenize_thermal_expansion, mirror_octant_cell
cell = mirror_octant_cell(octant_mesh)
r = homogenize_thermal_expansion(cell, youngs_modulus={"matrix": 3e9, "inclusion": 70e9},
                                 poisson_ratio={"matrix": 0.35, "inclusion": 0.22},
                                 linear_expansion_coefficient={"matrix": 60e-6, "inclusion": 5e-6})
r.linear_expansion_coefficient                    # (6,) 1/K on [xx, yy, zz, yz, xz, xy], engineering shear
r.elasticity_tensor                               # (6, 6) Pa, the same bits as homogenize_elasticity
```

With β = (3λ + 2μ)α in each element, the mean stress of the cell held at zero mean strain and heated by 1 K is −Γ,
Γ_I = ⟨β tr ε_I⟩ over the unit-strain solutions ε_I, and the expansion is C⁻¹Γ. One more solve with the thermal load and
the same factorization gives `displacement` (N, 3) in m, the periodic fluctuation about the free strain, and `stress`
(T, 6) in Pa, the microscopic stress of the cell heated by 1 K; its mean is zero. The coefficients are constants, and
α of a region may be negative or zero. `homogenize_elasticity_and_expansion` takes the same arguments and gives the pair of
results of `homogenize_elasticity` and `homogenize_thermal_expansion`, bit for bit, from one factorization.

**Choosing the mesh for the expansion.** Its mesh error can be several times that of the stiffness. For a cube inclusion
with moduli in the ratio of [E8](#thermal-expansion) it was about three times the error of the bulk modulus: 4.4, 1.5 and
0.78 % at 8, 16 and 24 cubes per side, against 1.5, 0.50 and 0.26 % (n = 24 was run after the verdict on E8). Compare two
meshes of your own cell. The [unit cell tutorial](unit_cell_tutorial.md) does so.

A 2D mesh is refused. The in-plane values of a plane-strain cell hold the constraint (a factor 1 + ν for one
material), so a later plane-strain or 3D solve would count it twice; extrude the cross-section by one layer of elements
instead.

**Not covered.** Parallelogram and other non-box cells, non-matching faces, voids, quadratic
elements, anisotropic regions in the stiffness and the expansion, piezoelectric homogenization, nonlinear materials,
iterative solvers, JAX or PyTorch values.

## Validation

The criteria below were fixed before the first result and judged once on that implementation;
the reference values come from `refsol.homogenization` ([page](../galerkin-refsol/homogenization.md)).
Tests: `tests/galerkin/test_homogenization2d.py`; the finer levels, slopes and finest-level
errors run with `OPENPHYSICS_HOMOGENIZATION_FULL=1`.

| | case | criterion | measured |
|---|---|---|---|
| H1 | one material, k = 3.7 and an anisotropic tensor; E = 70 GPa, ν = 0.33; structured and mirrored meshine meshes | tensor error ≤ 1e-12, fluctuation ≤ 1e-12 of the diagonal | ≤ 7.9e-15 |
| H2 | three layers k = (1, 10, 3), (E, ν) = (1, 0.30), (10, 0.25), (3, 0.40) GPa, fractions (0.2, 0.5, 0.3): stacked along x, along y, and 45° stripes | error ≤ 1e-11 (exact: piecewise linear fields) | ≤ 1.2e-14 |
| H3 | checkerboard k = 1, 10; criss-cross meshes n = 8–128 | symmetric to 1e-12; above √10 and decreasing; rate 2λ ± 0.15; extrapolation ≤ 2e-3 | ≤ 3.4e-15; 3.757, 3.495, 3.352, 3.271, 3.225; rate 0.790 (2λ = 0.780); 3.4e-4 |
| H4 | circles f = 0.2, 0.5, k_i/k_m = 10, 0.1, h = 0.04–0.005 | inside the Hashin–Shtrikman bounds at every level | **registered, not met** at f = 0.2: h = 0.04, 0.02 (k = 10) and h = 0.04–0.01 (k = 0.1) lie outside by 2.5e-5 to 2.0e-3 (relative); met at f = 0.5 and at h = 0.005 |
| H4b | registered 2026-12-23, before its runs: circles f = 0.2, 0.3, 0.5, k_i/k_m = 10, 0.1, h = 0.04–0.005 | inside the Hashin–Shtrikman bounds at the fraction the mesh holds, at every level | **registered, not met** at f = 0.2, k = 0.1: h = 0.04 and 0.02 lie above the upper bound by 6.5e-4 and 7.7e-5 (relative); met in the other 22 of 24 runs |
| H5 | same cases against Rayleigh's multipole solution | finest error ≤ 5e-4; log-log slope in [1.6, 2.4]; K_xy ≤ 1e-12 | 9.4e-6–4.3e-5; 1.98–2.00; ≤ 2.5e-14 |
| H6 | f = 0.3, equal μ = 1 GPa, λ = 1 and 10 GPa (Hill's exact result) | deviatoric part ≤ 1e-11; bulk part finest ≤ 5e-4, slope in [1.6, 2.4] | ≤ 2.0e-13; 1.1e-5 (strain), 5.1e-6 (stress); 1.88, 1.93 |
| H7 | f = 0.3, (3 GPa, 0.35) with (70 GPa, 0.22) | between Reuss and Voigt (eigenvalues ≥ −1e-12 ‖C‖) | margin ≥ +1.06e-2 |
| H8 | all of the above | symmetric ≤ 1e-12, mean flux = energy tensor ≤ 1e-11, periodic residual ≤ 1e-12, positive definite | ≤ 8.0e-14, ≤ 2.0e-13, ≤ 1.6e-15 |
| H9 | f = 0.5, k = 10, h = 0.005 | tied values equal; net flux through left and right edges cancels to 1e-12 | 0; ≤ 1.5e-13 |
| H10 | 40 × 40 grid; circle staircase and checkerboard (k = 1, 10), circle plane strain | against stored scikit-fem 12.0.2 values (its own periodic mesh and P1): ≤ 1e-10 | 1.9e-14, 5.1e-14, 8.7e-14 |

### Three dimensions

Criteria T1–T7, fixed before the first 3D result and judged once; tests in
`tests/galerkin/test_homogenization3d.py` (n = 24 and 32 with `OPENPHYSICS_HOMOGENIZATION_FULL=1`,
about 45 minutes on one thread).

| | case | criterion | measured |
|---|---|---|---|
| T1 | one material (k = 3.7, an anisotropic tensor, E = 70 GPa, ν = 0.33): `box_mesh` and a mirrored octant with jittered interior nodes | ≤ 1e-12 | ≤ 4.0e-15 |
| T2 | the H2 layers stacked along x, y, z and as 45° stripes in the xy plane (the planes x − y = c are faces of the Kuhn tetrahedra) | ≤ 1e-11 | ≤ 6.0e-15 |
| T3 | the H5 circle cell (f = 0.3) extruded by one layer of prisms: the 3D solution is z-invariant | conductivity: in-plane block = 2D, K_zz = ⟨k⟩, couplings 0; stiffness: (xx, yy, xy) block = 2D plane strain; out-of-plane shear C44 = K_yy, C55 = K_xx, C45 = K_xy of the 2D conductivity solve with k = μ (mapping fixed before the result) — ≤ 1e-11 (1e-12 for K_zz and couplings) | 2.7e-14, 1.9e-15, 6.4e-15; 4.6e-14; 1.2e-14 |
| T4 | centred cube inclusion (side 0.5), equal μ = 1 GPa, λ = 1 and 10 GPa, n = 8–32 | deviatoric part ≤ 1e-11; hydrostatic stiffness above Hill's value and decreasing over nested meshes; n = 32 within 5e-3 | ≤ 7.7e-13; +1.46e-2, +4.99e-3, +2.57e-3, +1.59e-3 |
| T5 | same cube, k = 1, 10 and (3 GPa, 0.35)/(70 GPa, 0.22) | Wiener and Reuss/Voigt bounds; K_xx decreasing over n = 8, 16, 32 | margins ≥ 1.30e-2; 1.38224, 1.35859, 1.34956 |
| T6 | all of the above | symmetric ≤ 1e-12, Hill–Mandel ≤ 1e-11, periodic residual ≤ 1e-12, n³ independent nodes | ≤ 4.6e-15, ≤ 5.4e-14, ≤ 4.6e-15; 8, 27, 512 |
| T7 | 8³ Kuhn grid: cube (isotropic and anisotropic matrix), staircase sphere f = 0.2 in elasticity | against stored scikit-fem 12.0.2 values (its MeshTet P1 assembly, periodic tying written separately) ≤ 1e-10 | 2.9e-14, 1.0e-14, 5.5e-14 |

All met. The T4 bulk error falls as h^1.65 between n = 16 and 32 (the cube's edges and corners are
singular), not as h².

### Thermal expansion

Criteria E1–E9, fixed before the first result and judged once; tests in
`tests/galerkin/test_homogenized_expansion3d.py`. The stress scale is the largest β = Eα/(1 − 2ν) of the regions.

| | case | criterion | measured |
|---|---|---|---|
| E1 | one material (70 GPa, 0.33, 23 ppm/K): `box_mesh` and a mirrored octant with jittered interior nodes | expansion ≤ 1e-12, stress ≤ 1e-11 of the scale | ≤ 1.8e-15; met |
| E2 | the H2 layers with α = 5, 17, −2 ppm/K, stacked along x, y, z and as 45° stripes, against the closed form of free layers written in the test | expansion ≤ 1e-11, layer stresses ≤ 1e-11 of the scale | ≤ 1.2e-14, ≤ 6.3e-15 (x, y, z); met |
| E3 | two phases (3 GPa, 0.35, 60 ppm/K), (70 GPa, 0.22, 5 ppm/K): a centred cube, and random voxels without symmetry, against Levin's exact relation with the computed stiffness | ≤ 1e-10 | ≤ 4.1e-15 |
| E4 | three stiffnesses with one α, random voxels | that α ≤ 1e-11, stress ≤ 1e-11 of the scale | 4.1e-15, 7.2e-15 |
| E5 | three phases, random voxels: mean stress of the free cell; mean stress of the thermal-load solution against −C α | ≤ 1e-11 of the scale; tied values equal | 2.3e-16; met; equal |
| E6 | three phases, random voxels in an octant: reactions of the octant on six rollers heated by 1 K (`solve_thermoelasticity_3d`, no periodic solve) against Cα of the mirrored cell | ≤ 1e-9 | 6.5e-16 |
| E7 | `elasticity_tensor` against `homogenize_elasticity`; every array of conductivity and stiffness cells in 2D and 3D before and after the change | the same bits | the same bits |
| E8 | centred cube, equal μ = 1 GPa, λ = 1 and 10 GPa, α = 5 and 40 ppm/K, against Hill's bulk modulus in Levin's relation, n = 8, 16 | isotropic to 1e-11; error decreasing; n = 16 within 5e-3 | 4.6e-14; +4.36e-2, +1.51e-2: **registered, not met** at n = 16 |
| E9 | random voxels moved by exact binary offsets | ≤ 1e-12 | 0 |

**E8.** By Levin's relation the expansion error is the error of 1/K times (α₂ − α₁)/(1/K₂ − 1/K₁), and here that makes the
relative error of the expansion three times the relative error of the bulk modulus (+4.99e-3 at n = 16, as in T4). The
bound was taken from T4 without that factor. Run after the verdict, n = 24 gives
+7.80e-3; three times T4's +1.59e-3 at n = 32 would be +4.8e-3 (not run). The criterion is not changed; the test
asserts the decrease and the isotropy. Next action: compare two meshes on your own cell before you use the expansion.

**H3 exponent.** At a checkerboard corner the solution behaves as r^λ. Carrying (φ, k∂θφ)
through the four quadrants with the transfer matrix [[c, s/(kλ)], [−kλs, c]]
(c = cos λπ/2, s = sin λπ/2) and asking for the sign change of a gradient-type solution after
half a turn gives tr(T₂T₁) = −2, that is sin(λπ/2) = 2√r/(1 + r) with r = k₂/k₁
(equivalently cos(λπ/2) = |r − 1|/(r + 1)); r = 10 gives λ = 0.390, and the error of K, an
energy, falls as h^{2λ} = h^0.78.

**H4.** The meshes approximate each circle by an inscribed polygon, so the inclusion is smaller
by O(h²) (0.49920 instead of 0.5 at h = 0.04). At f = 0.2 the square array lies within 1.1e-4
of a Hashin–Shtrikman bound (1.39146 against 1.39130 for k = 10, 0.71867 against 0.71875 for
k = 0.1), and that area error (5.9e-4 and 2.1e-3 at h = 0.04) carries the coarse levels outside.
The criterion is not changed and the test asserts the bound only where it was met.

**H4b.** With the bounds taken at the polygon's own fraction (0.41 % below f = 0.2 at h = 0.04), every case with k_i/k_m = 10 is inside. What is left at
f = 0.2 and k = 0.1 is the discretization error: P1 temperatures overestimate the conductivity, and there the exact value lies within 1.1e-4 of the
upper bound. It closes with the mesh: h = 0.01 and 0.005 are inside. A fraction wrong by +1 % puts f = 0.2 and 0.3 outside at every level.

Measured on Linux, Python 3.12, the pinned NumPy and SciPy, one thread. Not run: macOS, Windows.
