# refsol.anisotropic_elasticity — closed-form 3D fields of anisotropic solids

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/anisotropic_elasticity.md)

[galerkin-refsol overview](overview.md)

Exact fields for grading 3D solvers of orthotropic and fully anisotropic elasticity. No engine imports. Components
are ordered xx, yy, zz, yz, xz, xy with engineering shear strain; everything is contracted through the fourth-order
tensor c_ijkl, so that a solver's six-component shortcuts are checked by a different route.

| function | result |
|---|---|
| `elasticity_tensor(youngs_modulus=(E1, E2, E3), poisson_ratio=(ν12, ν13, ν23), shear_modulus=(G12, G13, G23), orientation=R)` | (6, 6) Pa, the inverse of the compliance, turned by R (columns: the material axes in global coordinates) |
| `uniaxial_tension(points, elasticity_tensor, direction, stress)` | (field, apparent Young's modulus) along a unit vector |
| `pure_bending(points, elasticity_tensor, stress=(s_x, s_y), length)` | σ_zz = (s_x x + s_y y)/length alone; a quadratic displacement for every stiffness |
| `stroh_exponential(points, elasticity_tensor, length, displacement)` | Re Σ A_m exp((x + p_m y)/length) over Stroh's three roots: no body force, all three displacement components |
| `orthotropic_tube(points, elasticity_tensor, radius=(a, b), gauge_pressure=(p_in, p_out))` | plane strain, material axes (r, θ, z): u_r = A r^k + B r^−k, k = √(C22/C11) |

The fields are `AnisotropicField3D`: `displacement` (N, 3), `displacement_gradient`, `strain` and `stress` (N, 3, 3).

**Checks** (`tests/refsol/test_anisotropic_elasticity_reference.py`): silicon's moduli along [100], [110] and [111]
and the off-axis modulus formula; the divergence of the stress and the gradient of the displacement by central
differences; the bending stress; the tube against a separate numerical solve of the radial equation (1e-8) and,
for an isotropic tensor, against `refsol.elasticity3d.thick_cylinder`.
