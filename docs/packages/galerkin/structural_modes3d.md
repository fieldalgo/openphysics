# Natural frequencies of a supported 3D solid

[한국어](../../locales/ko/pages/packages/galerkin/structural_modes3d.md)

Use the Python function `solve_structural_modes_3d` for small, undamped free vibrations about an unstressed configuration. It returns the lowest requested frequencies and their nodal mode shapes.

```python
from galerkin.mesh3d import box_mesh
from galerkin.structural_modes3d import solve_structural_modes_3d

mesh = box_mesh(0.12, 0.018, 0.012, 48, 6, 6)
clamp = {(n, a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
modes = solve_structural_modes_3d(
    mesh, youngs_modulus=70e9, poisson_ratio=0.0, mass_density=2700.0,
    prescribed_displacement=clamp, mode_count=2,
)
tip_shapes = modes.mass_normalized_displacement[:, mesh.boundary["x1"], :]
print(modes.frequency)
```

Use a conforming P1 tetrahedral mesh in metres, or its ten-node `QuadraticMesh3D`, which does not lock in bending; the mode shapes then cover the edge nodes too, and a support must hold the edge nodes of its faces. Young's modulus (Pa), Poisson ratio and mass density (kg/m³) may each be a scalar or a complete map from material region names. The [static elasticity](elasticity3d.md) component numbering and support rules apply. Prescribe zero displacement on the supported components and remove all six rigid motions of each disconnected solid, and of each part that meets the rest only along a line or at a point. Remaining surfaces are traction-free. `mode_count` is a positive integer up to the number of free displacement components and defaults to one.

The solver assembles the isotropic elastic stiffness and consistent vector mass, eliminates supported components from both matrices and solves $K u = (2\pi f)^2 M u$. The real frequencies in `frequency` are in Hz, in ascending order. The array `mass_normalized_displacement` has shape (mode, node, xyz), units kg⁻¹ᐟ² and satisfies $U^T M U = I$ with modes as columns. Its amplitude follows this normalization. Its sign is arbitrary, and a repeated frequency defines a modal subspace. The modes below the highest one are counted from a factorization and any that the search skipped are looked for again: until 2026-12-24 a square or cubic body on a symmetric mesh could lose a copy of a repeated frequency without a word (4 of 210 solves). The count takes one more factorization: 1.05 to 1.8 times the time of the solve before, measured on 10,000 to 28,000 unknowns, most for a single mode. On a slender body the modes within rounding of the highest one are not counted ([below](#slender-bodies)). `relative_residual` reports $\|Ku-\lambda Mu\|/\||K||u|\|$ on the free components of each mode. `relative_rounding_estimate` tells how far rounding can move each frequency: see [slender bodies](#slender-bodies). Forced response, prestress and damping require separate models.

## Slender bodies

The restoring force of a slender body is a small difference of large nodal forces. Rounding in those moves a frequency, whatever the
solver does. `relative_rounding_estimate` estimates the relative change of each **frequency** (not of its square):

$$b = |u|^T (\varepsilon\,|K|\,|u| + |r|) / (2\lambda), \qquad r = Ku - \lambda Mu.$$

- Above 1 % the solve gives a `FrequencyRoundingWarning`. Above 10 % it is refused.
- The refusal names its causes: a mechanism, such as two parts that share only a line of nodes, or a body too slender for double precision. Very different
  stiffnesses in one body and a Poisson ratio near 0.5 add to the rounding.
- Where the estimate exceeds 3.1 %, the check that no mode was skipped is off.

**The estimate does not contain the error of the mesh.** Linear tetrahedra are far too stiff in bending: a clamped bar 300 times longer than thick, with 300 cells
along it, gives 1.91 times the true frequency, and one 1000 times longer, with 80 cells, 12.9 times. The solve then gives a `LockingWarning` with the approximate
size of the error, taken from the stress jumps between elements (above 15 % of the strain energy, a frequency roughly 8 % too high). In 75 parts of uneven
thickness and short thick bars, whose references two second-order meshes agreed on within 1.5 %, all 60 with one of the first three frequencies more than
10 % too high were reported, and 4 of the 10 between 5 and 10 %. **Below that nothing is said**: compare two meshes. For modes other
than bending the true error can be larger than it says. **Nearly incompressible solids lock harder still**: a rubber bar with a Poisson ratio of 0.499 came back at 3.4 times its
frequency, and a finer mesh hardly helps. The warning then names the pressure jumps and gives no size. **For slender bodies use `solve_prestressed_modes_3d` without a load on a `QuadraticMesh3D`**, as in the table below.

The estimate is cautious, but not a strict bound. A clamped square bar of 80 ten-node cells along its length, solved with
[`solve_prestressed_modes_3d`](prestressed_modes3d.md) without a load (four lowest modes):

| Length / thickness | Largest difference from Euler–Bernoulli | Largest estimate | Result |
|---:|---:|---:|---|
| 100 | 0.20 % | 0.0001 % | returned |
| 300 | 0.21 % | 0.008 % | returned |
| 1000 | 0.26 % | 0.9 % | returned |
| 3000 | – | above 10 % | refused |

The difference is mesh error; it halves from 40 to 80 cells. Against eigenvalues of the same linear mesh in fifty digits, at ratios of 10, 100 and
1000, the true error was below the estimate in every mode and at most a seventh of it.

**Registered, not met:** the estimate was to agree within 1e-3 when the same bar is solved in metres, millimetres and micrometres. It contains the
residual that rounding happens to leave, and that differs: the estimates differ by up to 50 %, and at a ratio of 1000 by 0.85 % against 1.01 %, so that
the warning can depend on the unit. No bar in the table was accepted in one unit and refused in another.

Ten-node tetrahedra that are too long for a thin plate are too stiff as well, and the solver [warns](slender_solid3d.md).

## Cantilever verification

Run `python examples/galerkin/cantilever_modes_3d.py` from a checkout with the package installed. The rectangular cantilever is 120 × 18 × 12 mm with $E=70$ GPa, $\rho=2700$ kg/m³ and $\nu=0$. Its two lowest modes bend in the thickness and width directions respectively.

| Tetrahedra | First mode (Hz) | Second mode (Hz) |
|---:|---:|---:|
| 1,296 | 819.54 | 1,172.97 |
| 10,368 | 719.92 | 1,055.19 |
| 34,992 | 698.76 | 1,032.13 |
| Euler–Bernoulli slender-beam approximation | 685.43 | 1,028.15 |

The finest mesh differs from beam theory by 1.94% and 0.39%. The solid includes shear deformation and rotary inertia. Coarse linear tetrahedra overestimate bending stiffness in this example. A separate two-material benchmark compares the first five frequencies and mode shapes to independent scikit-fem assembly on the same mesh, and checks mass orthogonality and the free-component residuals.

**Size of the part (2026-12-23).** The same steel cantilever (1 × 0.1 × 0.13, 16 × 2 × 2 cells, ten modes) solved at 2⁻³⁰ to 2¹⁰ m must give the same $fL$ and shapes within 1e-9 (registered); they agree within 5e-12. The stiffness is divided by a power of two before the eigensolve. Without it, parts of about 1 µm and below were refused with "structural eigenpair residual exceeds 1e-6", because ARPACK's convergence test has an absolute floor that $1/\omega^2$ in s² falls below. Results at ordinary sizes are bit-identical to before.

[Runnable example](../../../examples/galerkin/cantilever_modes_3d.py) · [Independent comparison](../../../tests/galerkin/test_crosscheck_skfem_structural_modes3d.py)
