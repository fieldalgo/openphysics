# Natural frequencies of plates and shells

**English** | [한국어](../../locales/ko/pages/packages/galerkin/plate_shell_modes.md)

`galerkin.plate_shell_modes` finds the lowest undamped natural frequencies and mode shapes
of thin structures on their mid-surface meshes, with the elements, sections and supports of
the static solvers:

| Function | Structure | Static counterpart |
|---|---|---|
| `solve_plate_modes` | isotropic plate, bending only | [`solve_mindlin_plate`](mindlin_plate.md) |
| `solve_laminated_plate_modes` | laminate | [`solve_laminated_plate`](laminated_plate.md) |
| `solve_shell_modes` | isotropic shell in space | [`solve_shell`](shell.md) |
| `solve_laminated_shell_modes` | laminated shell | [`solve_laminated_shell`](shell.md#laminated-shells) |

```python
import numpy as np
from galerkin.mesh import parametric_shell_mesh
from galerkin.plate_shell_modes import solve_shell_modes

# an eighth of a steel cylinder with diaphragms at its ends: R = 1 m, L = 2 m, 10 mm thick
mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                             u_range=(0.0, 1.0), v_range=(0.0, np.pi / 2), nx=12, ny=20)
modes = solve_shell_modes(mesh, youngs_modulus=200e9, poisson_ratio=0.3, thickness=0.01, mass_density=7850.0,
                          held={"left": ("uy", "uz", "rx"), "right": ("ux", "ry", "rz"),
                                "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")}, mode_count=4)
modes.frequency                       # Hz
```

This one-eighth model holds only the modes that have its symmetry planes. The lowest mode of
the whole cylinder may not be among them ([limits](#limits)).

## Inputs and results

The inputs are those of the static functions without the loads, plus:

- `mass_density` (kg/m³): a scalar; for `solve_plate_modes` also `{region: value}`; for the
  laminated functions also one value per ply.
- `mode_count` (default 1).

A laminated plate solves the in-plane displacement as well when its stack couples it to
bending (B ≠ 0, or densities that are not symmetric about the middle), or when
`membrane_supports` or `held` name it. It must then be supported in the plane, and in-plane
modes appear among the frequencies. Otherwise only bending modes are returned. A shell always
has both kinds.

`PlateModesResult` and `ShellModesResult` hold `frequency` (Hz, ascending), `mode_displacement`
(mode, N + E, 3) with its largest component +1, `mode_rotation` on that scale (1/m; β for a
plate, a rotation vector for a shell), `modal_mass` (kg) on that scale, `edges` (the midpoints
follow the N vertices in this order), `relative_residual` and `rounding_error_estimate`
([very thin structures](#very-thin-structures)). Divide a mode by √`modal_mass`
for unit generalized mass. The sign of a mode, and the basis of a repeated frequency, mean
nothing.

**A held point is a support.** In statics, holding one point only stops a rigid motion and
takes no force when the loads balance. In dynamics the inertia forces act on it, so it changes
every mode that would move that point. A closed cylinder whose axial motion was held at one
vertex got an extra low mode, a slide along the axis against that vertex; the others shifted and
their pairs split, so that mode by mode the frequencies were up to 37 % away (row M8). Hold a rigid motion where
the wanted modes do not move, for example the axial displacement on the ring at half length.

## Method

K x = (2πf)² M x with the static stiffness K. The mass is consistent: ρh on every displacement
component (the normal one linear between the vertices, the in-plane ones quadratic) and the
rotary inertia ρh³/12 on the rotations β; for a laminate ∫ρ(1, z, z²)dz, whose first moment
couples u and β.

**The drilling rotation of a shell carries no mass.** The rotation about the facet's normal
has only the penalty stiffness G h. With a rotary inertia of its own and a penalty 10⁻⁶ times
as large, spurious modes entered among the lowest twelve (a cylinder from the fourth mode on, a
plate from the tenth). Without inertia none appeared for penalties between 10⁻⁶ and 10² times
G h. M is then singular where facets are parallel, so the solver takes the largest θ of
M x = θ K x: a rotation without inertia is θ = 0 and is never returned. More modes than those
with inertia are refused.

The model is scaled by its size, its largest modulus and its largest density before the solve,
so that the answer does not depend on the units: from 10⁻⁹ m to 10³ m it changes by less than
1e-9. Unconnected parts are solved one by one. A residual above 1e-6 is refused, or solved again as follows.

### Very thin structures

The entries of the stored stiffness are rounded before the small strains of large deflections are formed. From a
thickness/span of about 1e-4 this left residuals above 1e-6, and plates and shells were refused; no wrong value was returned.
Since 2026-12-23 such a structure is solved again, with the stiffness applied through the strains (displacements → strains →
forces → nodal forces), as the [static solvers](mindlin_plate.md#solving-and-rounding) do. A foil of 100 mm × 100 mm × 10 µm is
solved, and so is almost everything checked down to a thickness/span of 1e-6. The plain solve's answer is kept, to the last
digit, when it is accepted and its `rounding_error_estimate` is at most 1e-8, as at ordinary thickness; otherwise the structure is solved again.
On a fine mesh that can happen already at a thickness/span of 1e-3, and the value then changes by about 1e-8. The [buckling solvers](plate_shell_buckling.md) do the same.

- A block of modes starts from random vectors and is improved by Rayleigh–Ritz steps on itself, on S (K x − λ M x) and on its
  last change, with S the inverse of the stored stiffness.
- **`rounding_error_estimate`** is, for each mode, the size of the last S (K x − λ M x) relative to x in the energy norm. It bounds
  the relative error that rounding leaves in the squared frequency or the load factor, and must be 1e-7 or less. When the plain solve was
  accepted, it is the relative distance of its value from the one computed through the strains. It says nothing about the mesh.
- `relative_residual` means what it did, but **it can be as large as 0.1 here while the value is right**: the nodal forces of a very
  thin plate are small differences of large terms. Judge by `rounding_error_estimate`.
- No mode may be missing: the negative pivots of the stored K − μM, with μ in a gap above the last mode, must be as many as the modes
  found. The difference of the two stiffnesses must be small beside K − μM; it is measured on the modes found and not proven for
  all others. When the count cannot be trusted or does not agree, more modes are computed, up to 256; then the structure is refused.
- Some structures are still refused. Around a thickness/span of 1e-7 that is common. Above it, it was seen for load factors when the
  reversed load buckles the structure at a load more than 10⁴ times smaller, as for a twisted strip in shear at 1e-6. On a coarse
  mesh with many modes asked for (6 × 6 cells, six modes) refusals begin at about 3e-4: a tube under internal pressure was refused
  there and at 5e-4. A refusal names the thickness.

The rows T1 to T4 of the [validation](#validation) are about this.

## Choosing the mesh

The error falls at order two with the element size. Three effects set its size:

- **Waves.** About 11 cells per wave gave 1 % for isotropic plates and 2.4 % for the
  circumferential waves of a cylinder; 21 cells per wave around the cylinder gave 0.4 %. Count
  the waves of the highest mode you need. A thin laminate that is much stiffer along its outer
  fibres needs more along them: [0/90/90/0] with E1/E2 = 25 and h/a = 0.01 had 0.8 % with 64
  cells per wave in that direction and 0.2 % with 128.
- **Plates come from below, and slowly on skewed cells.** This element is too soft on a coarse mesh. The table is for a clamped
  45° rhombus (side 10 m, 0.05 m thick): the largest difference of its six lowest frequencies from the published values of
  [NAFEMS FV15](verification_collection.md#nafems-fv15-fv16-and-fv22-vibration-of-plates).

  | Cells cut along | 8 × 8 | 16 × 16 | 32 × 32 | 64 × 64 |
  |---|---|---|---|---|
  | the short diagonal (angles up to 67.5°) | −7.9 % | −4.3 % | −2.3 % | −1.7 % |
  | the long diagonal (angles of 135°) | −23 % | −12 % | −4.8 % | −2.2 % |

  Cut skewed cells along their short diagonal and compare two meshes. Extrapolated, modes 4 to 6 lie 1.0 to 1.3 % below the published
  values, so not all of the last column is the mesh. A square plate clamped on one side (FV16) was 2.0 % low on 8 × 8 cells and 1.0 % on 32 × 32.
- **Thin shells are too stiff on coarse meshes** (membrane locking of flat facets). Largest
  error of the four lowest frequencies of the cylinder R = 1, L = 2 with shear diaphragms, on
  one eighth of it:

  | h/R | 8 × 8 | 16 × 16 | 32 × 32 |
  |---|---|---|---|
  | 0.1 | 5.9 % | 1.6 % | 0.4 % |
  | 0.03 | 16 % | 3.3 % | 0.8 % |
  | 0.01 | 16 % | 5.5 % | 1.3 % |
  | 0.003 | 27 % | 5.7 % | 1.3 % |
  | 0.001 | 40 % | 8.9 % | 2.6 % |

  The thinner shells also have more waves around in their lowest modes, so the table shows both
  effects together. Refine until the frequencies settle.
- **Unsymmetric laminates as flat shells** are stiffer on coarse meshes than `solve_laminated_plate_modes`,
  which has no drilling penalty: for a clamped square plate with h/a = 0.05 described from its face, by 3.0 to 4.7,
  1.1 to 2.2 and 0.3 to 0.7 % with 6, 12 and 24 cells per side. The [static shell](shell.md#limits) does the same.

## Validation

The criteria were fixed before the product's first run, after a prototype of the same element
had shown the values of the rows marked *seen*; the other rows had not been computed. "Registered, not met"
marks a criterion measured and reported, not asserted, that stays as registered; "post hoc" marks
what was changed or added after a first result. The verdict is that of the first run. ν = 0.3,
k = 5/6. Errors are relative errors of the frequencies. The Navier, Ritz and sphere solutions
were derived for this work by the same author; an independent review derived the cylinder
equations again and compared them with 3D elasticity. The tests run coarser meshes by default and the
registered ones with `OPENPHYSICS_PLATE_SHELL_FULL=1`: `tests/galerkin/test_plate_shell_modes.py`,
`tests/galerkin/test_reference_plate_shell_modes.py`; tables: `studies/plate_shell_modes.py`.

**CI does not run the registered meshes**, only the coarser default tests. To run them (about four minutes on
one core; last run by hand on Linux, 2026-12-23, all passed):

```bash
OPENPHYSICS_PLATE_SHELL_FULL=1 python -m pytest -q tests/galerkin/test_plate_shell_modes.py tests/galerkin/test_reference_plate_shell_modes.py
```

| Case | Reference | Criterion | Result |
|---|---|---|---|
| M1 (seen) square plate, hard simple support, h/a = 0.2, 0.1, 0.01, 0.001, six modes, n = 16, 32, 64 | Mindlin Navier solution with rotary inertia | 1e-3 at n = 64, order ≥ 1.8, h/a = 0.001 at most 1.5 times the error of 0.1 | met: ≤ 7.2e-4, order 2.03–2.08, ratio 0.82 |
| M2 (seen) square plate, clamped, h/a = 0.1, 0.01, four modes | Legendre Ritz solution of the Mindlin plate | 2.5e-3 at n = 64, order ≥ 1.8 | met: ≤ 1.7e-3, order 1.90 |
| M3 cantilever plate, h/a = 0.05, five modes, n = 64 | scikit-fem 12.0.2, every term P2, stored before | 3e-3 | met: 6.5e-4 |
| M4 [0/90], simply supported, h/a = 0.01, four modes | FSDT Navier solution | 3e-3 at n = 64, order ≥ 1.8 | met: 1.6e-3, order 1.90 |
| M4 [0/90/90/0], h/a = 0.01 | same | same | **registered, not met: 8.4e-3**, order 1.85: the mode with two half waves along the outer fibres. Post hoc: 2e-3 at n = 128, so the mesh is the cause |
| M4 [0/90] and [0/90/90/0], h/a = 0.1 | same | same | **registered, not met: 0.25 and 0.37.** The reference had left out the in-plane shear modes u_x(y) and u_y(x). Post hoc, with them: 8.0e-4 and 9.8e-4, order 1.92 and 1.97 |
| M5 (seen) one eighth of a cylinder with shear diaphragms, L/R = 2, h/R = 0.05 and 0.01, six modes | Navier solution of the facet limit, over the modes this model holds | 5e-3 and 1.5e-2 at 32 × 32, order ≥ 1.8 | met: 4.1e-3 and 1.25e-2, order 2.07 and 2.15 |
| M6 same, L/R = 1, h/R = 0.02 | same | 1e-2 at 32 × 32, order ≥ 1.8 | **registered, not met: 2.4e-2**, order 1.91: twelve waves around the circumference. Post hoc: 4e-3 at 32 × 64, so the mesh is the cause |
| M7 (seen) octant of a closed sphere, h/R = 0.05, nine modes, n = 32 | spherical harmonics of degree 2, 4, 6, two, three and four times | 2.5e-3, every copy | met: 2.0e-3. The inertia of K − σM counts nine frequencies below the tenth on all three meshes: none is missed |
| M8 (similar seen) closed cylinder, h/R = 0.05, 16 × 64, twelve modes, axial motion held at one vertex | Navier solution, cosine and sine pairs | 1.2e-2, pairs equal within 1e-3 | **registered, not met: 0.37 and 0.59.** The held vertex is a support (above): it adds a sliding mode, which shifts the order. Post hoc, held on the middle ring, eight modes with odd half waves: 5.5e-3 and 2e-13 |
| M9 thick cylinder, h/R = 0.1, L/R = 2, three modes, 32 × 32 | scikit-fem 12.0.2, 3D solid of ten-node tetrahedra, stored before | 1.5e-2 | met: 3e-3 |
| M10 (seen) drilling penalty × 1e-4, 1e-2 and 1e2, twelve modes, h = 0.01 | penalty × 1 | cylinder 2.5e-2, plate 1e-9, no mode more than 5 % lower | met: 1.9e-2, below 1e-9, none |
| M11 one-ply laminate, flat shell and turned flat shell against the plate, h/a = 0.1 and 0.001 | each other | 1e-9 and 1e-6 | laminate and all of h/a = 0.001 met (1.7e-8); **registered, not met: 0.15 for the shells at h/a = 0.1**, whose in-plane modes shifted the order. Post hoc, bending modes only: 3.2e-12 |
| N1 modes with inertia on small meshes | rank of the dense M | equal; one more is refused | met |
| U1 lengths 1e-9 to 1e3 m, E = 1 Pa and 200 GPa, ρ = 1 and 7800 kg/m³ | 1 m, 1 Pa, 1 kg/m³ | 1e-9 | met |
| T1 very thin: 48 plates, tilted flat shells and curved shells (skewed, notched, with holes; 20 laminates, 10 on points), 1 nm to 1 km, thickness/span 1e-4 to 1e-6; six frequencies, and four load factors under each of three prestresses: 768 solves | the same equations in 80-bit arithmetic | none refused; every value within 1e-6; none missing, none spurious | met: 9.8e-7 where the plain solve was accepted, 4.9e-10 through the strains |
| T2 the same with 48 other shapes and an earlier version of the method | same | same | **registered, not met: 30 of 768 solves refused**, four of them by an unnamed error, now a named one; no wrong value (three could not be judged, their reference had not settled). The method was changed (when the iteration stops, how the count is trusted) and judged on the new shapes of T1. Two of the refusals remain, those of the twisted strip above |
| T3 mode shapes of T1 on the coarser meshes, 576 solves, separate modes up to sign, close ones as a space | same | 1e-5 | **registered, not met: 1.9e-5** in one solve, by the plain solve, which was not changed; 4.6e-9 through the strains. Post hoc, since answers with an estimate above 1e-8 are solved again: 5.7e-7 in all 576, and the values of T1 within 9.9e-9 |
| T4 wrong counts: one mode left out, and the stiffness that is counted with disturbed at random until its pivots agree with the short list | accepted or not | 0 accepted, with at least 20 such cases both at ordinary gaps and beside an eigenvalue | met: 0 of 75 and 0 of 126. A disturbance that touches only the missing mode would not be seen; it was not part of the test |

## Limits

- **A symmetric model holds only symmetric modes.** The one-eighth cylinder above holds odd
  numbers of half waves along the axis and even numbers of waves around; the lowest mode of the
  whole cylinder can have an odd number around.
- Every connected part must be supported against all rigid motions; free structures are refused.
- Undamped, unloaded and linear: no prestress, damping, forced response or added fluid mass.
- The limits of the static elements hold: flat facets, one section for a whole shell or
  laminate, no branched surfaces. Rounding grows like (span/thickness)²: thinner than about 1e-6 of the span, some
  structures are [refused](#very-thin-structures).
- No derivatives; JAX and PyTorch values are refused.
