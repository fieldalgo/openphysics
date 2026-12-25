# Linear buckling of plates and shells

**English** | [한국어](../../locales/ko/pages/packages/galerkin/plate_shell_buckling.md)

`galerkin.plate_shell_buckling` finds the lowest load factors at which a plate, a laminated
plate or a shell buckles under a membrane prestress: the given loads times the factor make the
linearized stiffness singular.

**These are the bifurcation loads of the perfect shape. Imperfection sensitivity is not solved.**
A real shell can collapse far below its linear buckling load; an axially compressed cylinder is
the best-known case. Do not use a factor from here as an allowable load: apply the reduction
that your design rules prescribe, or follow a [load path with an imperfection](shell_path.md).

| Function | Prestress |
|---|---|
| `solve_plate_buckling`, `solve_laminated_plate_buckling` | `membrane_force_per_width` |
| `solve_shell_buckling`, `solve_laminated_shell_buckling` | `membrane_force_per_width`, or the static solution of loads |

```python
import numpy as np
from galerkin.mesh import parametric_shell_mesh, rectangle_mesh
from galerkin.plate_shell_buckling import solve_plate_buckling, solve_shell_buckling

plate = solve_plate_buckling(rectangle_mesh(0.3, 0.1, 48, 16), youngs_modulus=70e9, poisson_ratio=0.33, thickness=1e-3,
                             membrane_force_per_width=(-1.0, 0.0, 0.0),
                             supports=dict.fromkeys(("left", "right", "bottom", "top"), "simply_supported"))
plate.load_factor[0]                  # the critical compression in N/m

ends = {"right": ("ux", "ry", "rz"), "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")}
mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                             u_range=(0.0, 1.0), v_range=(0.0, np.pi / 2), nx=16, ny=16)
shell = solve_shell_buckling(mesh, youngs_modulus=200e9, poisson_ratio=0.3, thickness=0.05,
                             line_force_density={"left": (1.0e6, 0.0, 0.0)},          # N/m along the end
                             held={"left": ("uy", "uz", "rx"), **ends},               # while it buckles
                             prestress_held={"left": (), **ends})                     # while it is loaded
shell.load_factor[0]                  # multiplies the 1 MN/m
```

## Inputs

Sections, materials and supports are those of the [static solvers](shell.md).

| Keyword | Meaning |
|---|---|
| `membrane_force_per_width` | N/m, tension positive. Plates: [N_xx, N_yy, N_xy] or `callable(points) -> (Q, 3)`. Shells: a symmetric (3, 3) tensor in global axes or `callable(points) -> (Q, 3, 3)`, projected on each facet. It is not checked for equilibrium |
| `gauge_pressure`, `traction`, `force` | shells: as in `solve_shell` |
| `line_force_density` | shells: `{tag: (3,) N/m or callable(points) -> (Q, 3)}`, a force along tagged edges |
| `pressure_load` | must be `"fixed_direction"` with a `gauge_pressure` (below) |
| `held`, `held_vertices` | shells: the supports while buckling |
| `prestress_held`, `prestress_held_vertices` | shells: the supports of the static solution; by default the same. Give them when the buckling supports would hold back the prestress |
| `mode_count` | default 1 |

**A pressure keeps its direction.** A real pressure turns with the surface as the shell
buckles. That part is not modelled, and leaving it out is unsafe: a long cylinder or a ring
under external pressure buckles at 3EI/R³ when the pressure follows it and at 4EI/R³ when it
does not, so the factor found here can be 4/3 of the real one. So that nobody meets this by
accident, a `gauge_pressure` without `pressure_load="fixed_direction"` is refused, and the
result repeats the choice. The stiffness of a following pressure is a candidate for a next step.
The sign follows the facets' normals, as in [shells](shell.md#inputs).

## Results

`load_factor`: the positive factors, ascending. `reversed_load_factor`: when the reversed load
buckles the structure at least as early (a negative factor no larger in magnitude than the
first positive one), that negative factor; otherwise nan. Check it for shear and mixed loads.
`buckling_displacement` (mode, N + E, 3) with its largest component +1, `buckling_rotation` on
that scale (1/m), `membrane_force_per_width` (T, 3) the prestress averaged over each triangle
(shells: in the facet's `frame`), `edges`, `relative_residual`, `rounding_error_estimate`
([very thin structures](plate_shell_modes.md#very-thin-structures)), and for shells `pressure_load`.

## Method

(K + λ K_σ) x = 0 with the static stiffness K and K_σ from ½∫N₀ : (∇v ⊗ ∇v), v every
displacement component in the unknowns: all three for shells, so that a rotation of the surface
in its own plane counts too, and only the deflection for plates that solve no in-plane
displacement. N₀ from loads is that of the static solver, A ε − B κ at seven points per
triangle. Rotations β do not enter K_σ (a term of size (h/wavelength)²), and neither do the
moments and shear forces of the prestress: a prestress dominated by bending is outside this
model.

With θ = 1/λ a first short run takes the largest |θ| of −K_σ x = θ K x. The factors of a compressed shell crowd
together, more so on fine meshes, and such a run then stalls; the solver moves beside the lowest factor (shift and
invert) instead. **Either way the factors are counted:** the negative pivots of K + λK_σ are as many as the factors
between 0 and λ, and that count, taken just above the last factor returned, must agree. The factor of the reversed load is
counted in the same way only when the solver moved beside the lowest factor; the first short run and the search below
report the reversed factor that they find, without counting it. When a count cannot be confirmed, a search from zero load in growing sets, up to 256,
accepts a positive θ above the smallest |θ| of its set, and is counted too. If factors are missing then, or cannot be
counted, the model is refused rather than answered in part, unless its strains give the answer:
[very thin structures](plate_shell_modes.md#very-thin-structures) are solved again through them. A prestress that is nowhere compressive
is refused at once. The model is scaled as for the [frequencies](plate_shell_modes.md#method).

## Speed

Times for a published long cylinder (R = 2.54 m, L = 20.32 m, t = 6.35 mm, axial compression, one eighth, one mode), one
thread. Before 2026-12-23 the solver searched from zero load only, with a factorization that filled in five to six times as much, and
assembled the element stiffness about fifteen times slower (5,184 triangles: 7 s, now 0.5 s).

| Triangles | Unknowns | Before | Now | Solves before → now |
|---|---|---|---|---|
| 1,312 | 13,735 | 8.4 s | 2 s | 311 → 172 |
| 5,184 | 54,351 | 84 s, 1.9 GB | 12 s | 619 → 173 |
| 20,864 | 218,909 | about 29 min, 9.2 GB or more | 2 min 9 s, 4.3 GB | not counted |

Factors that lie well apart, as those of a plate do, gain less; the longest plate of the tests takes 19 s where it took 16 s,
because the count needs a second factorization. The frequencies use the same order of factorization: three modes of a panel of
8,192 shell triangles take 10 s and 1.2 GB, before 67 s and 2.0 GB.

The answers changed in the last digits: over all test cases, load factors by at most 7.4e-10, frequencies by 4.3e-10 and
the shapes of separate modes by 2.6e-7 (up to their sign). The faster assembly changes the element stiffness by rounding
only (3e-16); static solutions of thin shells amplify that, over the test cases to at most 1e-9 in displacement and 7e-9 in
rotation. A random change of the stiffness in its last bit does about the same. A mode whose largest value occurs with both signs may come out with
the opposite sign. **Shapes of nearly equal factors may mix**: any combination of them is as good an answer, and the one you get can
change with the mesh, the machine or the version. Compare the space they span, not one shape with another.

## Validation

As for the [frequencies](plate_shell_modes.md#validation): criteria fixed before the product's first run, *seen* marks rows whose
values a prototype had shown, "registered, not met" is reported and not asserted, "post hoc" came
after a first result. ν = 0.3, k = 5/6. The Navier and Ritz solutions are by the same author
(the cylinder's equations were derived again in an independent review). Tests (registered meshes with
`OPENPHYSICS_PLATE_SHELL_FULL=1`):
`tests/galerkin/test_plate_shell_buckling.py`; tables: `studies/plate_shell_buckling.py`.
"Classical" is E h²/(R √(3(1 − ν²))) per width.

**CI does not run the registered meshes**, only the coarser default tests. To run them (about four minutes on
one core; last run by hand on Linux, 2026-12-23, all passed):

```bash
OPENPHYSICS_PLATE_SHELL_FULL=1 python -m pytest -q tests/galerkin/test_plate_shell_buckling.py
```

| Case | Reference | Criterion | Result |
|---|---|---|---|
| B1 (seen) square plate, simple support, compressed along x, h/a = 0.2 to 0.001, n = 16, 32, 64 | Mindlin Navier solution | 1e-3 at n = 64, order ≥ 1.8 | met: ≤ 5.7e-4, order 1.99 |
| B2 plate a/b = 3, h/b = 0.02, N_y/N_x = 0 and 0.5, 64 cells across | Bryan's load (`refsol.buckling`) with shear correction | 2e-3, same half waves | met: ≤ 6e-4, (3, 1) and (1, 1) |
| B3 (seen) square plate in shear, simple and clamped, h/a = 0.1, 0.01 | Legendre Ritz solution | 8e-3 at n = 64, order ≥ 1.8 | met: ≤ 5.9e-3, order 1.92–1.98 |
| B3 the two signs of the shear | each other | 1e-9 | **registered, not met: 0.12 to 0.15 at n = 16.** `rectangle_mesh` has one diagonal direction, so the two are different discrete problems (0.9 % at n = 64). Post hoc, with alternating diagonals: 2e-12 |
| B4 (seen) one eighth of a cylinder, L/R = 2, axial compression, h/R = 0.05 (32 × 32) and 0.01 (48 × 48) | lowest Navier factor of the modes this model holds: 0.930 and 0.970 of classical | 1e-2 | met: −5e-3 and −4e-3, both in the reference's mode. At h/R = 0.01 a 32 × 32 mesh gave −2.3 % in another mode |
| B5 same, L/R = 1, h/R = 0.02, loaded at its end | same | 3e-2 at 32 × 32; N₀ within 1e-10 of uniform | met: −5.4e-3; 5e-13. The lowest computed mode was (3, 6); the reference's is (1, 6), 1.2 % below it |
| B6 ring (seen) and cylinder, L/R = 2, h/R = 0.02, circumferential compression | 4EI/R³; Navier factor | 2e-3; 2e-2 at n = 32 | met: 1.2e-4; 1.5e-3. The first run of the ring had the pressure's sign wrong and gave no value to judge |
| B7 [0/90/90/0] plate, h/a = 0.1, n = 64 | FSDT Navier solution | 3e-3, order ≥ 1.8 | met: 2.6e-3, order 1.97 |
| B7 same, h/a = 0.01 | same | same | **registered, not met: 4.2e-3**, order 1.93. Post hoc: 1e-3 at n = 128, so the mesh is the cause |
| B8 rigid rotation under a self-balanced prestress | K_σ r = 0 | 1e-10 | **registered, not met: 5e-4** on an unsymmetric laminate, whose prestress has transverse shear forces Q₀ that K_σ leaves out (an independent review derived this: the remainder equals the Q₀ term within 1.8 %, and refining does not remove it). Post hoc, a flat sheet without Q₀: 7e-5, 5e-6, 3e-7 at n = 8, 16, 32, in proportion to the drilling penalty (8e-11 at 1e-6 of it): the static solution balances N₀ together with that penalty |
| B9 whole cylinder, L/R = 2, h/R = 0.05, 24 × 96, axial motion held on the middle ring | lowest Navier factor of all modes: 0.841 of classical, mode (1, 3) | 1e-2, below the one-eighth model | met: −4e-3, mode (1, 3), a pair |
| N2 number of factors below the seventh, B4 at 16 × 16 | inertia of K + λK_σ | 6 | met: none is missed in the cluster |
| N3 reversed loads: N = (−1, 4, 0), (1, −4, 0), shear, compression | the reversed problem solved | reported when it is no later | met |
| P1 a pressure without the required statement | refusal | refused | met |
| U1 lengths 1e-9 to 1e3 m, E = 1 Pa and 200 GPa | 1 m, 1 Pa | 1e-9 | met |

## Limits

- **No imperfections, no post-buckling path** (shells: [load paths](shell_path.md)), no plasticity, no large prebuckling deflection.
- **A symmetric model can overstate the buckling load**, because it leaves out the modes that
  break its symmetry: the one-eighth cylinder above gives 0.930 of the classical load at
  h/R = 0.05 where the whole cylinder gives 0.841. Solve the whole structure, or every
  combination of symmetric and antisymmetric supports.
- The factors of a compressed cylinder lie close together (six within 3 % at h/R = 0.01), so the computed mode shapes mix and the lowest one can change with
  the mesh. Judge the factor, not the shape, and refine: the [mesh advice](plate_shell_modes.md#choosing-the-mesh)
  holds here too. On coarse meshes the factor of a compressed cylinder came out too low (−9 % with 16 × 16 at h/R = 0.01).
- In B9 the axial motion is held on the middle ring. That changes or removes modes with an even
  number of half waves. The lowest mode has one half wave and does not move there; the lowest
  even one is higher (0.896 of classical), and holding can only raise it.
- **For shear, use a mesh with alternating diagonals.** `rectangle_mesh` has one diagonal direction, which favours
  one sign of the shear (12 to 15 % between the signs at n = 16, 0.7 to 0.9 % at n = 64). `parametric_shell_mesh`
  alternates them; a flat one gives a plate mesh:

  ```python
  import numpy as np
  from galerkin.mesh import Mesh, parametric_shell_mesh

  flat = parametric_shell_mesh(lambda p: np.column_stack([p, np.zeros(len(p))]),
                               u_range=(0.0, 0.3), v_range=(0.0, 0.1), nx=48, ny=16)
  mesh = Mesh(flat.nodes[:, :2], flat.triangles, {}, flat.boundary_edges)   # tags left, right, bottom, top
  ```
- Loads keep their direction (above). No thermal prestress; a temperature field has to be turned into a
  membrane force first.
- Every connected part must be supported against all rigid motions.
- No derivatives; JAX and PyTorch values are refused.
