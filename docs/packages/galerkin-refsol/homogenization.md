# refsol.homogenization — effective properties of periodic 2D composites

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/homogenization.md)

[galerkin-refsol overview](overview.md)

Reference values for unit-cell homogenization of conductivity and plane elasticity: exact
results, rigorous bounds and a converged series. No engine imports.

## Conventions

SI units: W/(m K), Pa, m. Stiffness matrices act on Voigt [ε_xx, ε_yy, γ_xy] with
γ_xy = 2ε_xy, the order of `galerkin.elasticity.constitutive_matrix`; `plane` is "strain"
or "stress". The circular-inclusion functions describe one circle of `radius` centred in a
square cell of side `length` (area fraction f = π radius²/length²) and take pairs
(matrix, inclusion). Laminates are stacked along x (interfaces x = const), with one
`thickness` and one material value per layer.

## Functions

| function | value |
|---|---|
| `laminate_conductivity` | (2, 2): series 1/⟨1/k⟩ along x, parallel ⟨k⟩ along y (exact) |
| `laminate_plane_stiffness` | (3, 3): continuity of (σ_xx, σ_xy) and ε_yy across the layers (exact) |
| `checkerboard_conductivity` | √(k1 k2) I for the two-phase checkerboard (Keller 1964, Dykhne 1971; exact) |
| `circle_area_fraction` | f |
| `wiener_conductivity_bounds` | (1/⟨1/k⟩, ⟨k⟩) |
| `hashin_shtrikman_conductivity_bounds` | 2D Hashin–Shtrikman bounds k_a + f_b/(1/(k_b − k_a) + f_a/(2k_a)) |
| `rayleigh_square_array_conductivity` | Rayleigh multipole solution for the square array of circles |
| `perrins_square_array_conductivity` | Perrins–McKenzie–McPhedran (1979) closed approximant (for the self-check) |
| `plane_constitutive` | isotropic plane stiffness |
| `voigt_reuss_plane_stiffness` | (⟨D⁻¹⟩⁻¹, ⟨D⟩) |
| `equal_shear_plane_stiffness` | Hill's exact stiffness when both phases share μ |
| `laminate_conductivity_3d` | (3, 3): series along x, parallel along y and z |
| `isotropic_stiffness_3d` | (6, 6) isotropic stiffness |
| `laminate_stiffness_3d` | (6, 6): continuity of (σ_xx, σ_xz, σ_xy) and (ε_yy, ε_zz, γ_yz) across the layers (exact) |
| `cube_volume_fraction` | (length[1]/length[0])³ for a cube inclusion in a cubic cell |
| `wiener_conductivity_bounds_3d` | (1/⟨1/k⟩, ⟨k⟩) for the cube inclusion |
| `voigt_reuss_stiffness_3d` | (⟨D⁻¹⟩⁻¹, ⟨D⟩), (6, 6) |
| `equal_shear_stiffness_3d` | Hill's exact (6, 6) stiffness for phases of equal μ |

3D stiffness matrices act on Voigt [ε_xx, ε_yy, ε_zz, γ_yz, γ_xz, γ_xy] (engineering shear); the 3D
laminate reduces to the plane strain laminate on (xx, yy, xy), which the tests check to 1e-14.

## Derivations

**Laminate stiffness.** With the stacking normal along x, the traction components
σ_n = (σ_xx, σ_xy) and the tangential strain ε_t = ε_yy are the same in every layer, while
ε_n = (ε_xx, γ_xy) varies. From σ_n = D_nn ε_n + D_nt ε_t in each layer and ⟨ε_n⟩ = E_n:
σ_n = ⟨D_nn⁻¹⟩⁻¹(E_n + ⟨D_nn⁻¹D_nt⟩E_t), and σ_t = ⟨D_tn ε_n + D_tt E_t⟩. The two halves
are computed separately; their symmetry is checked to 1e-14.

**Rayleigh's method.** Around one cylinder the potential is Σ (A_l r^l + B_l r^−l) cos lθ
(odd l). The interface conditions give B_l = −β a^{2l} A_l with β = (k_i − k_m)/(k_i + k_m),
and the field regular at the cylinder is the applied field plus the multipoles of all
other cylinders, expanded with the square-lattice sums S_n = Σ′ p^−n:
−B_m/(β a^{2m}) + Σ_l C(l+m−1, m) S_{l+m} B_l = δ_{m1}, with S_2 = π (the applied field
is then the cell mean). The sums come from the Weierstrass recursion of the square lattice
(G_4 = Γ(1/4)⁸/(960π²), G_6 = 0, c_k = (2k−1)G_{2k},
c_k = 3/((2k+1)(k−3)) Σ_{m=2}^{k−2} c_m c_{k−m}). The mean flux minus the mean field is
(k_i − k_m)/|Y| times the integral of the field over the disk, which gives
K/k_m = 1 − 2πB_1. The system is solved with odd orders up to 41 and up to 61; a difference
above 1e-12 raises `ValueError` (near-touching circles; f up to 0.6 is checked).

**Hill's equal-shear result.** If μ is the same in both phases, u = E x + ∇ψ with
(λ + 2μ)Δψ + λ tr E constant in the distributional sense satisfies equilibrium and the
interface conditions, and ⟨∇∇ψ⟩ = 0 for periodic ψ. The mean stress is then
λ* tr E I + 2μE with λ* = ⟨λ/(λ+2μ)⟩/⟨1/(λ+2μ)⟩, for any microstructure; plane stress
uses 2λμ/(λ + 2μ) in place of λ. The deviatoric part 2μ is exact even on a mesh, because
u = E x is then the discrete solution.

## Checks

`tests/refsol/test_homogenization_refsol.py`: laminate limits (one material, ν = 0 decoupling,
symmetry, inside Voigt/Reuss); the checkerboard between the Wiener bounds; Wiener ⊇ HS ∋
Rayleigh for f = 0.05–0.6 and k_i/k_m = 0.1, 10, 100; lattice sums against direct
summation; Rayleigh against the Perrins approximant (4e-8 at f = 0.2, 2e-4 at f = 0.5) and
the Maxwell Garnett limit at f = 1e-4; Hill's formula inside Voigt/Reuss and equal to D for
one material.
