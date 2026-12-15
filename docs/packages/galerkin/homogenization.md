# Periodic unit cells: effective conductivity and plane stiffness

**English** | [한국어](../../locales/ko/pages/packages/galerkin/homogenization.md)

[galerkin overview](overview.md)

`galerkin.homogenization` computes the effective (homogenized) thermal conductivity tensor and
the effective plane stiffness of a periodic two-dimensional microstructure from one unit cell
meshed with P1 triangles: laminated layers, fibre or via arrays in a cross-section, filled
composites. NumPy values only; numpy and scipy are the only dependencies.

```python
from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity, mirror_quarter_cell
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
(for microstructures symmetric about both mirror lines). meshine itself has no periodic option.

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

**Not covered.** Parallelogram and other non-rectangular cells, non-matching edges, voids,
quadratic elements, three dimensions, coupled (thermoelastic, piezoelectric) homogenization,
nonlinear materials, JAX or PyTorch values.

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
| H5 | same cases against Rayleigh's multipole solution | finest error ≤ 5e-4; log-log slope in [1.6, 2.4]; K_xy ≤ 1e-12 | 9.4e-6–4.3e-5; 1.98–2.00; ≤ 2.5e-14 |
| H6 | f = 0.3, equal μ = 1 GPa, λ = 1 and 10 GPa (Hill's exact result) | deviatoric part ≤ 1e-11; bulk part finest ≤ 5e-4, slope in [1.6, 2.4] | ≤ 2.0e-13; 1.1e-5 (strain), 5.1e-6 (stress); 1.88, 1.93 |
| H7 | f = 0.3, (3 GPa, 0.35) with (70 GPa, 0.22) | between Reuss and Voigt (eigenvalues ≥ −1e-12 ‖C‖) | margin ≥ +1.06e-2 |
| H8 | all of the above | symmetric ≤ 1e-12, mean flux = energy tensor ≤ 1e-11, periodic residual ≤ 1e-12, positive definite | ≤ 8.0e-14, ≤ 2.0e-13, ≤ 1.6e-15 |
| H9 | f = 0.5, k = 10, h = 0.005 | tied values equal; net flux through left and right edges cancels to 1e-12 | 0; ≤ 1.5e-13 |
| H10 | 40 × 40 grid; circle staircase and checkerboard (k = 1, 10), circle plane strain | against stored scikit-fem 12.0.2 values (its own periodic mesh and P1): ≤ 1e-10 | 1.9e-14, 5.1e-14, 8.7e-14 |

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

Measured on Linux, Python 3.12, the pinned NumPy and SciPy, one thread. Not run: macOS, Windows.
