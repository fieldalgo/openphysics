# Shells in space

**English** | [한국어](../../locales/ko/pages/packages/galerkin/shell.md)

`galerkin.shell.solve_shell` bends and stretches a thin isotropic shell meshed by its
mid-surface with flat triangles in 3D: cylinders, spheres, roofs, folded plates. Each
vertex and edge midpoint carries a displacement and a rotation vector in global axes.
Loads are pressure, a surface traction and point forces; supports hold components on
tagged edges or vertices. `solve_laminated_shell` takes a stack of isotropic or orthotropic
plies and temperature loads instead ([Laminated shells](#laminated-shells)).

```python
import numpy as np
from galerkin.mesh import parametric_shell_mesh
from galerkin.shell import solve_shell

# a quarter of a 1 m radius, 1 m long half-cylinder, axis along x
mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                             u_range=(0.0, 1.0), v_range=(0.0, np.pi / 2), nx=32, ny=32)
result = solve_shell(mesh, youngs_modulus=200e9, poisson_ratio=0.3, thickness=5e-3,
                     traction=(0.0, 0.0, -1e3),
                     held={"left": "clamped", "right": ("ux", "ry", "rz"),
                           "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")})
result.displacement[:len(mesh.nodes)]       # (N, 3) m at the vertices
```

## Meshes

`galerkin.mesh.ShellMesh(nodes, triangles, boundary_edges)`: nodes (N, 3) in m, triangles (T, 3) and
`{tag: (k, 2) vertex pairs}`. Two helpers build one:

- `galerkin.mesh.parametric_shell_mesh(surface, *, u_range, v_range, nx, ny)` maps an `nx` × `ny` grid of
  the parameter rectangle by `surface((n, 2) parameters) -> (n, 3)` points. The cell
  diagonals alternate in a checkerboard (see Validation: one diagonal direction excites a
  spurious bending wave in thin curved shells). Mapped nodes that coincide (a pole, a closed
  seam) are merged and the triangles and edges they collapse are dropped. Tags: `"left"`
  (u = u₀), `"right"`, `"bottom"` (v = v₀), `"top"`.
- `galerkin.shell.planar_shell_mesh(mesh, *, orientation=None, offset=None)` places a 2D `galerkin.Mesh`
  in space: (x, y) → R (x, y, 0) + offset, R a proper rotation matrix; its tags carry over.

An edge shared by more than two triangles (a branched surface) is refused. Triangles may be
oriented either way unless a pressure is applied, which needs one consistent normal side
(the side the right-hand rule of the triangle's vertex order gives).

## Model

Reissner–Mindlin shell theory on flat facets. In each triangle a local frame (e₁ along its
first edge, n its normal, e₂ = n × e₁) splits the global unknowns: the in-plane
displacement (u · e₁, u · e₂) is the membrane field, the normal displacement w = u · n and
the plate rotation β = n × θ are the bending field, and θ · n is the drilling rotation.
Membrane forces N = A ε, moments M = −D κ, shear forces Q = k G h γ, with
A = E h/(1 − ν²) C, D = E h³/(12 (1 − ν²)) C, C the plane-stress matrix and k the shear
correction factor. Facets meet at an angle, so one facet's membrane field is coupled to its
neighbour's bending field through the shared global unknowns.

## Inputs

| Keyword | Meaning |
|---|---|
| `youngs_modulus`, `poisson_ratio`, `thickness`, `shear_correction_factor` | Pa, —, m, — (k, default 5/6) |
| `gauge_pressure` | Pa on the side the normals point away from: the load is −p n (a scalar or `callable(points) -> (Q,)`) |
| `traction` | N/m² per unit mid-surface area, a global (3,) vector or `callable(points) -> (Q, 3)` (self-weight, snow) |
| `force` | `{vertex: (Fx, Fy, Fz)}` N |
| `held` | `{tag: names or "clamped"}`: hold those components at zero on every vertex and midpoint of the tagged edges; names from `COMPONENTS` = `("ux", "uy", "uz", "rx", "ry", "rz")`, global axes |
| `held_vertices` | `{vertex: names or "clamped"}` |
| `prescribed` | `{tag: {name: value}}`: gives those components values, numbers or `callable(points) -> (n,)` (m, rad), and leaves the others free; or `{tag: (displacement, rotation)}`, callables returning (n, 3), which fixes **all six** |

Symmetry planes are held components: on a plane normal to x hold `("ux", "ry", "rz")`.
The supports must stop all six rigid motions of every connected part; otherwise
`ValueError` names the part and the motions left free, such as "it can turn about the axis along y through (0, 0.05, 0)". Text quantities, JAX and PyTorch values are refused.

## Results

`ShellResult`: `displacement` and `rotation` (N + E, 3) in global axes (vertices, then the
midpoints of `edges`); per triangle at its centroid, in its local `frame` (T, 3, 3) (rows
e₁, e₂, n): `membrane_force_per_width` [N₁₁, N₂₂, N₁₂] (N/m), `moment_per_width`
[M₁₁, M₂₂, M₁₂] (N m/m), `shear_force_per_width` [Q₁, Q₂] (N/m); `applied_force` and
`reaction_force` (N, 3) at the vertices (N); `strain_energy` (J); `rounding_error_estimate` ([method](#method));
`large_deflection_ratio`, the deflection of large-deformation theory over this one,
estimated ([large deflection](large_deflection.md#shells-and-plates)). Reactions are the nodal
residuals at held vertex components; forces taken by held midpoints are not in them. So **the sum of `reaction_force` is not the support's force**: in four cases on
a curved shell it missed 1 to 48 % of the largest force.

`support_force` (N) and `support_moment` (N m, about the origin), `{tag or held vertex: (3,)}`, are all that each support
exerts on the shell, midpoints included. With the loads they balance: within 4e-12 of the largest term in the four cases, force and
moment. Where two entries hold the same component of a point it counts at the first: `held`, then `prescribed`, then
`held_vertices`.

An edge that is moved but should not be clamped names its components: `prescribed={"top": {"ux": 1e-5}}`. A pair of
callables also holds the in-plane rotation, and a strip sheared by such grips started to break 5 to 6 % early beside them.

Where two edges meet, a component has one value. If a mapping is involved, two different values are refused. Between
`held` and a pair, the later one is used, with a warning.

**Shells that meet.** Two sheets may meet in a fold, which is an ordinary edge of the mesh. Three or more at one edge (a
T-joint) are refused by name. All triangles have the same `layers`, so a ply that ends inside the shell cannot be given.

A midpoint moves along the normal only with its edge's two ends. Where a support holds a part of that normal, the held
components and this tie together lock a shift within the shell's plane. The support then takes, of what the shell pulls there, the held
components of the part along that shift; the rest goes to the two ends in halves. A shared corner counts it at its first entry.

## Method

Per triangle: the Mindlin plate's Durán–Liberman type bending element (β P2, w P1 at the
vertices, shear through the lowest-order Nédélec reduction), the membrane displacement in P2
and the drilling rotation in P2 with the Hughes–Brezzi term ½ ∫ G h (θ · n − ω)²,
ω = ½(∂u₂/∂x₁ − ∂u₁/∂x₂) (seven-point rule). A midpoint has a full displacement vector but
the bending element uses w only at vertices, so each midpoint's normal displacement (along
the mean normal of its facets) is tied to the mean of its edge's vertices: a Lagrange
multiplier per edge. Held components are eliminated, ties whose free part vanishes are
dropped. Pressure and
traction are lumped to the vertices with linear shape functions.

The factors come from a smaller matrix than the saddle system: each tie gives one midpoint component in terms of the others,
which leaves a positive definite matrix, factorized in a symmetric order after its diagonal is scaled to one. Where the pivots
cannot be trusted, or one is negative, the whole saddle system is factorized with pivoting, its rows and columns scaled in the
same way. The answer is corrected through the strains until it settles, as for the
[plates](mindlin_plate.md#solving-and-rounding): a tilted flat shell clamped at one edge with span/thickness of 1e6 was off by 2 %
and is now right to 2e-11. `rounding_error_estimate` is the size of the last correction.

### Speed

The Scordelis–Lo roof below (one quarter) and a spherical cap clamped at one edge (R/h = 100), one thread:

| Mesh | Triangles | Before | Now |
|---|---|---|---|
| Roof | 128 | 0.07 s | 0.04 s |
| Roof | 5,202 | 15.6 s, 1.4 GB | 3.6 s, 0.7 GB |
| Roof | 20,808 | 177 s, 7.2 GB | 13 s, 2.9 GB |
| Cap | 20,808 | 196 s, 7.8 GB | 23 s, 3.6 GB |

Laminated shells and the prestress of a [buckling](plate_shell_buckling.md) solve take the same path.

## Validation

The criteria were fixed before results; "registered, not met" marks a criterion measured and
reported, not asserted, that stays as registered; "post hoc" marks a change made after a
first result. The benchmark values below are the widely quoted ones of the two sources named;
**the original papers were not checked for this work**. Tests: `tests/galerkin/test_shell.py`.

The verdict is that of the first run, on the registered mesh (one diagonal direction in every
cell of `parametric_shell_mesh`). The last column reruns the same criteria after the post hoc
change to alternating diagonals (below), which is the mesh the module now builds; no verdict
changed. Flat meshes come from `rectangle_mesh` and are the same in both runs.

| Case | Reference | Verdict and first-run result | Post hoc (alternating diagonals) |
|---|---|---|---|
| Flat square in z = 0, hard simple support, and the same square rotated and shifted in space, clamped, t = 0.1 and 1e-3, n = 16 | `galerkin.mindlin_plate` on the same mesh | met: w and β within 2.0e-14 (t = 0.1) and 6.2e-10 (t = 1e-3); bounds 1e-10 and 1e-7; in-plane displacement exactly zero | same |
| Unsupported stiffness, flat, cylindrical and spherical 4 × 4 meshes, h = 0.1 and 0.01 | six rigid motions | met: exactly six eigenvalues below 1e-9 of the largest, spanning the rigid motions within 7.7e-9 rad (bound 1e-6) | met, 8.6e-9 rad |
| Patch on a disturbed flat 4 × 4 mesh: constant membrane strain, constant curvature, drilling equal to the in-plane rotation, all boundary points prescribed | exact | **registered, not met: the displacement at all points within 1e-10 — 2.0e-2**: the interior midpoints' normal displacement is the vertex mean by construction (the registered criterion contradicts the registered tie). Vertex displacement 2.5e-15, rotations ≤ 7.8e-11, N 2.9e-14, M 8.1e-10 | same |
| Cylinder R = 1, h = 0.01, length 2, ν = 0.3, internal pressure, clamped ends (quarter model) | Donnell's edge solution w_∞[1 − e^(−λx)(cos λx + sin λx)], w_∞ = (1 − ν²) p R²/(E h) | **registered, not met** at n_x = 128, n_θ = 16: centre 4.5e-2 (bound 5e-3), boundary-layer profile 1.06e-1 (bound 2e-2), order in n_x 0.01 (bound 1.5) | not met: centre 5.0e-3, layer 1.05e-1, order −0.004 |
| Sphere R = 1, h = 0.01, external pressure, octant on a (θ, φ) grid | membrane solution u_r = −p R² (1 − ν)/(2 E h) | **registered, not met**: 1.11, 0.45, 1.1e-1 at n = 8, 16, 32 (bound 1e-2 at n = 32), order 2.0 (bound 1.5) | not met: 1.10, 0.30, 7.4e-2, order 2.0 |
| Scordelis–Lo roof (R = 25, L = 50, 40°, h = 0.25, E = 4.32e8, ν = 0, self-weight 90) | 0.3024: T. Belytschko et al., *Comput. Methods Appl. Mech. Engrg.* 51 (1985) 221–258; R. H. MacNeal and R. L. Harder, *Finite Elem. Anal. Des.* 1 (1985) 3–20 quote 0.3086 | met: 0.3287, 0.3086, 0.3030, 0.3017 at n = 4–32; 2.5e-3 from 0.3024 (bound 2e-2), 2.3e-2 from 0.3086 | met: 0.3139, 0.3049, 0.3020, 0.3014; 3.3e-3 |
| Pinched cylinder with end diaphragms (R = 300, L = 600, h = 3, E = 3e6, ν = 0.3, P = 1) | 1.8248e-5 (MacNeal and Harder) | met: 1.221e-5, 1.808e-5, 1.905e-5, 1.880e-5; 3.0e-2 at n = 32 (bound 5e-2) | met: 1.217e-5, 1.811e-5, 1.912e-5, 1.889e-5; 3.5e-2 |
| Pinched hemisphere with an 18° hole (R = 10, h = 0.04, E = 6.825e7, ν = 0.3, loads ±2) | 0.094 (MacNeal and Harder) | met: 0.0229, 0.0717, 0.0920, 0.0936; 4.6e-3 at n = 32 (bound 3e-2) | met: 0.0230, 0.0687, 0.0913, 0.0935; 5.5e-3 |
| Same hemisphere, h = 0.04 and 0.004 with the load scaled by h³ (report) | equal values when nothing locks | h = 0.004: 0.0031, 0.0281, 0.0793 at n = 8, 16, 32 against 0.0717, 0.0920, 0.0936: **membrane locking on coarse meshes of very thin shells** | 0.0030, 0.0252, 0.0771 against 0.0687, 0.0913, 0.0935 |
| Five representative plate and laminated-plate solves | SHA-256 of their result arrays before this module | met: unchanged | same |
| Faster assembly of the element stiffness (2026-12-23): 50 static, frequency and buckling solves of the tests, before and after | the earlier code, all fields relative to their largest value | **registered, not met: 1e-12 is exceeded in 18 of the 50 solves**, by the displacement at most 6.1e-10, rotation 6.4e-9, forces and moments that are not zero 2.1e-9, frequencies 1.4e-11, load factors 1.1e-10. The element stiffness itself changes by 3.3e-16, which thin shells amplify. Post hoc: a random change of the earlier stiffness in its last bit gives the same size (7.7e-10, 3.7e-9, 1.1e-9, 7.7e-11, 9.8e-11) | not applicable |
| Rounding of very thin plates and shells (2026-12-23): six shapes, n = 8, 16, 32, 1 nm to 1 km, span/thickness 1e2 to 1e8, 504 solves | the same equations with 80-bit residuals; displacement and rotation within 1e-6 down to h/L = 1e-5 and 1e-4 at 1e-6 | met in 359 of the 360 solves of that range, none refused; **registered, not met: 1.7e-6 (bound 1e-6)** for the rotation of one tilted flat shell pulled in its plane at h/L = 1e-5. Post hoc: moving its nodes by one unit in the last place changes the rotation by 1.3e-6, so the nodes do not define the answer better | not applicable |
| The static solve through the tied, positive definite factorization against the whole matrix with pivoting: a curved cap of 8 × 8 cells, h = 1e-2, three kinds of support, isotropic and [0/90], on four kinds of processor (OpenBLAS kernels) | the same answer, every field within 1e-12 of its largest value | met by the displacement, rotation, N, M, reactions and energy (at most 1.0e-13); **registered, not met: the shear force Q, 1.0496e-12** on Haswell and Zen, for the isotropic cap clamped on one side (7.0e-13 on SkylakeX, 5.8e-13 on Sandybridge). The shear strain there is what is left of rotations a thousand times as large, so the rounding of a rotation comes back about a thousand times larger in Q; more rounds of refinement do not lower it. The test compares Q with that rounding, 14 ε A_s max\|θ\|, counted from the 14 terms of its edge sum | not applicable |

**Post hoc: cell diagonals (a change after the results; reason: a spurious circumferential
wave).** On the cylinder with symmetric ends (exact answer w = w_∞ everywhere), the
registered mesh gave w/w_∞ from 0.75 to 1.24 (n_x = 32, n_θ = 8), unchanged by the drilling
modulus (×1e-4) or the shear correction factor (×120): a soft circumferential bending wave
excited through the one-sided diagonals. With alternating diagonals the range is
0.993–0.997, so `parametric_shell_mesh` now alternates them. The tests assert only the
criteria met in the first run, on the current mesh, plus two rows marked post hoc (the exact
parts of the patch test and the uniform cylinder above). The criteria did not change.

**Why the cylinder's boundary layer misses (diagnosis after the results).** The remaining
layer error falls like the facet angle, not the axial mesh (0.113, 0.105, 0.053 for
n_θ = 8, 16, 32 at n_x = 64) and grows as the shell thins (ν = 0, n_θ = 32: 0.027, 0.040,
0.082 for h = 0.04, 0.01, 0.0025). A radial displacement varying along the axis gives each
flat facet opposite in-plane shear at its two long edges (about w′ Δθ/2), which a curved
shell does not have; its membrane energy stiffens the bending layer. With ν = 0 the centre
error falls to 3e-4 to 1.4e-3, so the ν > 0 centre error also contains the axial restraint's
effect on w_∞ that the registered reference neglects.

**Why the sphere misses (study after the results).** A study registered after these results, before its
own experiments, varied the thickness, the drilling modulus and the mesh
(`studies/shell_unmet_causes.py sphere`; Haswell and SkylakeX give identical digits).
- The error divided by R/h is the same within 5 % for R/h = 25, 100 and 400: 2.9e-3 at n = 16 and 7.5e-4
  at n = 32. It falls at order 2 in n.
- The drilling modulus times 1e-4 or 1e2 leaves it unchanged.
- At n = 32 its maximum, 0.074, is on the fan of facets around the pole of the (θ, φ) grid. Elsewhere it
  is at most 4.8e-3 (polar angle 10–45°) and 8.4e-3 (45–90°).

So the cause is the flat-facet discretization, an error like (R/h) Δθ², largest on the pole fan of this
grid. It is a limit of the registered mesh. The engine is not at fault.

Post hoc, with its rule fixed before the run: an octant with no pole fan, made of three cube faces projected
onto the sphere at about the same edge length, gives a maximum error of 0.242 (n = 16) and 0.049 (n = 32).
That is more than twice the (θ, φ) grid's maximum away from the pole (0.107 and 0.0083), and it also scales
with R/h. So the pole fan is not the whole cause, and the wording above stands. The constant of the
(R/h) Δθ² error depends strongly on the triangle layout: away from its pole the (θ, φ) grid is 2.3 times
(n = 16) and 5.9 times (n = 32) more accurate than the cube-face octant at about the same edge length.

## Laminated shells

`galerkin.shell.solve_laminated_shell(mesh, *, layers, material_axis, ...)` takes the plies of
[laminated plates](laminated_plate.md) (`IsotropicPly`, `OrthotropicPly`, bottom to top; the bottom
is on each facet's −n side) and a temperature load, with the other inputs and the result of
`solve_shell`. Without a `shear_correction_factor` the shear stiffness is that of the [plies' equilibrium](laminated_plate.md#shear-stiffness-from-the-equilibrium-of-the-plies):

```python
import numpy as np
from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import parametric_shell_mesh
from galerkin.shell import solve_laminated_shell

cfrp = dict(youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9),
            linear_expansion_coefficient=(-0.5e-6, 30e-6))
layers = [OrthotropicPly(thickness=0.25e-3, rotation=np.deg2rad(a), **cfrp) for a in (0, 90, 90, 0)]
mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], 0.1 * np.cos(p[:, 1]), 0.1 * np.sin(p[:, 1])], 1),
                             u_range=(0.0, 0.2), v_range=(0.0, np.pi / 2), nx=32, ny=16)
result = solve_laminated_shell(mesh, layers=layers, material_axis=(1.0, 0.0, 0.0), gauge_pressure=2e5,
                               held={"left": ("ux", "ry", "rz"), "right": ("ux", "ry", "rz"),
                                     "bottom": ("uz", "rx", "ry"), "top": ("uy", "rx", "rz")})
```

- `material_axis`: a direction in global axes. Projected on each facet it is the fibre angle
  zero; each ply's `rotation` is measured from it about n. A facet whose normal is (nearly)
  along the axis is refused.
- `temperature_change` (K) and `temperature_gradient` (K/m through the thickness along n):
  scalars or `callable(points (Q, 3)) -> (Q,)`.
- Per facet, in its frame: N = A ε − B κ − N_T, M = B ε − D κ − M_T, Q = A_s γ, with the
  laminate's A, B, D, A_s and thermal resultants turned from the material axis into the facet
  frame. The drilling modulus is the facet's A₆₆ (G h for one isotropic ply). `strain_energy`
  is the mechanical quadratic form ½ xᵀKx.

### Validation of laminated shells

Criteria fixed before results; verdicts from the first run. Material M1 of the laminated plate
(E1 = 25 E2, E2 = 1 MPa, …), k = 5/6. There is no independent laminated-shell tool with a
permissive license that could be used here, so the references are exact solutions,
`refsol.bimetal` and `galerkin.laminated_plate` — **the laminated plate is validated but by the
same author, so it is not an independent reference**. Clamped curved shells under temperature
are not judged: no exact solution, and the flat-facet boundary-layer limit (above) would decide
them (stated before the results). Tests: `tests/galerkin/test_laminated_shell.py`.

| Case | Reference | Verdict and first-run result |
|---|---|---|
| Free bimetal (0.6 h steel-like on 0.4 h aluminium-like, h = 0.01, a/h = 100, ΔT = 100 K) on a plane in z = 0 and rotated and shifted in space | `galerkin.laminated_plate` on the same mesh | met: w, β, u within 6.6e-11 (z = 0, bound 1e-9) and 5.7e-10 (rotated, bound 1e-8) |
| [0/90] simply supported (w, β·τ, u·τ held) under sine pressure, z = 0 | same | **registered, not met: w 1.6e-5, β 1.7e-4, u 8.8e-4 (bound 1e-9)**. The plate has no drilling term; the shell's θ·n is continuous while the facets' in-plane rotation is not, so the penalty adds membrane stiffness once B couples bending to stretching. Post hoc: the difference scales with the drilling modulus (5e-11 at ×1e-6) and falls at order 3 with the mesh (8.1e-3, 1.4e-3, 2.2e-4 for u at n = 8, 16, 32) |
| Same, rotated plane | — | not applicable: a simple support along a rotated plane's own edges cannot be written with held global components |
| [30/−60/15] clamped, ΔT = 50 K and 1000 K/m, both planes | same | not applicable: uniform thermal resultants give no load on a fully clamped plate, so both solutions are rounding (below 2e-20) and their relative difference has no meaning |
| One isotropic ply against `solve_shell` (Scordelis–Lo n = 8, a clamped cylinder under varying pressure, a rotated plate) | the isotropic shell | met for the two curved cases (all fields within 1.1e-11, bound 1e-10); **rotated plate registered, not met**: displacement, rotations, M and Q within 5.4e-12, but its membrane forces are zero up to rounding (3e-12 against M/h = 21), so their relative difference (1.6) is not a measure |
| Free thermal expansion of one isotropic ply (α ΔT = 1e-3, R/h = 100): cylinder, spherical patch, rotated plane | exact: u = α ΔT (x − x_A), θ = 0, N = M = Q = 0 | **registered, not met**: u 1.7e-10 to 2.3e-9, θ 1.6e-10 to 2.1e-9 (bounds 1e-10); N, M, Q within 1.1e-11 (bound 1e-9). Rounding: a 1e-15 change of the load moves this nearly free shell's solution by 4e-9 (post hoc) |
| Free expansion of [0/90/90/0] with the material axis at 30° on the rotated plane | exact: u = ε_T x, ε_T = A⁻¹ N_T | **registered, not met**: u 4.0e-9, θ 4.3e-9 (bounds 1e-10); N, M within 9e-12 |
| Free bimetal curvature on the rotated plane, a/h = 100 and 10 | Timoshenko (`refsol.bimetal`) | mean curvature within 1.2e-11 and 2.2e-13 (bound 1e-10); **registered, not met: twist κ_xy 4.7e-11 and 7.5e-12 of κ (bound 1e-12)** |
| [0/90/90/0] cylinder under internal pressure, symmetric ends (R/h = 100), n_x = 32 | membrane state w = R ε_θ | **registered, not met: 6.3e-3 at n_θ = 32 (bound 2e-3)**; 1.6e-2, 1.1e-2 at n_θ = 8, 16. The registered ε_θ = N_θ A₁₁/(A₁₁A₂₂ − A₁₂²) is the N_x = 0 strain; with u_x held ε_x = 0 and w = pR²/A₂₂, 4e-4 away (5.9e-3 against it). Post hoc: at n_x = 64 the range is 0.998–1.0014, independent of the drilling modulus |
| [0/90], [30/−60/15] and a bimetal on cylindrical and spherical 4 × 4 meshes, h = 0.1 and 0.01 | six rigid motions | met: exactly six zero eigenvalues, within 4.0e-8 rad (bound 1e-6) |
| Plate, laminated-plate and stage-one shell result hashes (5 + 3) | SHA-256 before this change | met: unchanged (the ply arithmetic moved to a private module unchanged) |
| A constant temperature as a callable against the scalar path | equal | **registered, not met: 4.3e-9 (bound 1e-13)**, the same rounding sensitivity |
| Inputs: an axis along a facet normal, empty or non-ply layers, wrong temperature callables, text, JAX and PyTorch values | refused with a reason | met |

**Causes of three of these rows (study after the results).** A study registered after these results,
before its own experiments, reran them (`studies/shell_unmet_causes.py cylinder rounding`; Haswell and
SkylakeX give identical digits).

- The free expansion of [0/90/90/0] at 30° and the bimetal twist are limited by floating-point rounding
  of the assembled system. The evidence is a one-ulp perturbation of the assembled matrix (below), a check
  whose expected result was fixed before it was run.
  - The values above were taken before compensated-residual refinement was added to the shared plate and
    shell solve (commit bea11138c). On today's code the same cases give u 5.97e-9, θ 7.72e-9 and a twist
    of 5.49e-11 and 5.38e-12 of κ.
  - 1e-15 random noise in the load, and a residual refinement in extended precision, move none of them
    beyond their third digit.
  - A random one-ulp change of every stored entry of the assembled matrix moves them over the same
    range: u 7.9e-10 to 9.0e-9, and twist 8.6e-11 to 1.5e-10 (a/h = 100) and 4.5e-12 to 7.7e-12
    (a/h = 10).
  - On the plane z = 0 the twist is 5.32e-11 and 5.62e-13: it grows like (a/h)², as the rounding of the
    near-cancelling transverse shear does. At a/h = 100 it is the same as on the rotated plane (5.49e-11),
    so the rotation is not the cause of the twist.
  - Post hoc, a one-ulp change of the node coordinates alone, another rotation, or the centre clamped
    instead of a corner change them by up to a factor of 35.
  - The registered bounds lie below the system's rounding sensitivity.
- The [0/90/90/0] cylinder's cause is not established.
  - Against w = pR²/A₂₂ the error falls with n_x (n_θ = 32: 5.91e-3, 2.05e-3, 7.84e-4 at n_x = 32, 64,
    128) and with n_θ (n_x = 128: 5.48e-3, 1.82e-3, 7.84e-4, 3.75e-4 at n_θ = 8, 16, 32, 64).
  - It is the same along the whole cylinder, so it is not an end layer. It depends on n_x, so it is not
    the facet angle alone.
  - It is a discretization error that converges in both directions. At n_x = 128, n_θ = 64 it is 7.4e-4
    against the registered reference.
  - Against the facet aspect ratio R Δθ / Δx (a table only, no conclusion drawn):

    | n_x × n_θ | 32 × 32 | 64 × 32 | 128 × 32 | 128 × 8 | 128 × 16 | 128 × 64 |
    |---|---|---|---|---|---|---|
    | R Δθ / Δx | 1.57 | 3.14 | 6.28 | 25.1 | 12.6 | 3.14 |
    | error against w = pR²/A₂₂ | 5.91e-3 | 2.05e-3 | 7.84e-4 | 5.48e-3 | 1.82e-3 | 3.75e-4 |

## How large the facet error can be

On a coarse mesh of a thin curved shell the local error can be tens of per cent and more, and **the solver gives no
warning**. Solve again with twice the cells in both directions and compare, before you use a displacement or a stress.

The table gives the largest error over all vertices, in per cent, against closed forms (2026-12-23, ν = 0.3; bending ν = 0).
Its columns are χ = θ d/h, with θ the angle between two neighbouring facets, d the distance between their centroids across
the common edge and h the thickness (95 % of the mesh by area lies at or below it). On square cells of side L and
radius R, χ is two thirds of L²/(R h). Each entry spans two or three runs with different R/h (25 to 800) and 8, 16 or 32
cells a side.

| Load and shape | Triangle pattern | χ = 0.16 | 0.32 | 0.64 | 1.28 |
|---|---|---|---|---|---|
| Pressure, quarter cylinder | square cells, alternating diagonals | 0.5–0.7 | 1.9–2.1 | 7.2–8.2 | 26–27 |
| | the same, one diagonal direction | 15–25 | 37–65 | 57–148 | 137–347 |
| | cells five times longer around than along | 0.05–0.12 | 0.2 | 0.5–0.8 | 1.7–2.0 |
| | triangles of a mesher (meshine) | 19–35 | 11–130 | 36–250 | 125–797 |
| Pressure, sphere away from the pole | alternating diagonals | 0.2–0.3 | 0.5–0.7 | 1.9–2.9 | 6.9–8.2 |
| | one diagonal direction | 5.4–5.5 | 11 | 22–23 | 42 |
| Pressure, sphere octant with its pole | alternating diagonals | 7.5 | 15 | 29–30 | 59–62 |
| Pure bending, quarter cylinder | either diagonals | 0.03–0.13 | 0.03–0.13 | 0.03–0.5 | 0.03–0.5 |

- **Neither geometry nor thickness decides the error.** At the same χ it depends on the load and on the triangle pattern. A
  warning from χ alone was registered and tried: it warned in 16 of 64 accurate runs (error below 5 %) and missed 7 of 31
  with more than 10 %, one of them with 130 %. It was not built.
- **Twice the cells tell.** In 60 pairs of runs with n and 2n cells (the cylinder and sphere cases with square cells, and
  bending; errors at n from 0.1 % to 4000 %) the displacement moved by more than 8 % of its largest value whenever the error
  at n was above 10 %, and by at most 3.1 % whenever it was below 5 %.
- **The change is not the error.** It can be much smaller: 8 % in one run whose error was 102 %. When the answer moves by more
  than a few per cent, refine again until it does not.
- **Use alternating diagonals.** `parametric_shell_mesh` does. A mesh you bring yourself may not.

### Single prescribed components

Registered before the code (2026-12-23). Tests: `tests/galerkin/test_shell_single_components.py`.

| Case | Criterion | Result |
|---|---|---|
| Earlier calls through the four shell solvers, against the version before (85 arrays) | bit for bit | equal |
| A pair against the same six components named singly | bit for bit | equal |
| Strip sheared by grips with the in-plane rotation free, irregular mesh of 0.25 mm: first damage of the [crack band](laminate_crack_band.md) against S/(G₁₂ γ) | 1 % | 1.0000000000 (also at 0.5 and 0.125 mm); with all six components 0.949 |
| The same strip: force against G₁₂ γ w t | 1e-9 | 3e-13 |
| Supports against loads, force and moment: pressure, point force, moved edge and heated laminate on a cylinder, moved edge of a plate | 1e-9 of the largest term | 3.3e-12 |
| Strip bent by its ends' rotation alone, isotropic and [0/90]s, regular and disturbed mesh: parabola, end moments, no shear | 1e-9 | met |
| Five supports that leave a rigid motion free | refused, the motion named | met |
| Three sheets at one edge (T-joint), by the static and the crack band solver | refused by name | met |
| Two sheets that meet in a fold: supports against loads, force and moment | 1e-9 of the largest term | met |
| A pair that overrides a held component at a corner | warning, numbers unchanged | met; no shipped example gives it |

## Limits

- Flat facets: a curved shell needs facets of small angle where bending varies quickly. Keep
  the facet angle well below √(h/R) in boundary layers (n_θ = 32 on a quarter cylinder with
  R/h = 100 still leaves 5 % in the layer).
- Coarse meshes of very thin, bending-dominated shells lock (hemisphere above); refine until
  the answer settles.
- One section for the whole shell, no ply stresses, no geometric nonlinearity;
  no branched surfaces (an edge in three facets).
- Large displacements and rotations: [load paths of shells](shell_path.md).
- The drilling penalty (modulus G h, or A₆₆) stiffens coupled membrane fields on coarse meshes
  (laminated shells: 1.4e-3 of the in-plane displacement at n = 16 in the case above); it
  vanishes at order about 3 with refinement.
- Shells too thin for double precision are refused. How thin depends on whether the shell can bend without stretching. A cylinder
  clamped along its curved edge cannot, and was solved to a span/thickness of 1e8. Clamped along a straight side only, it can, and behaves
  like a flat plate: isotropic and [0/90] ones were solved to 1e6, the unsymmetric [30/−60] was refused there in 2 of 12
  solves, and at 3e6 most were refused. The
  check looks at the bending part too, so a shell that only carries membrane forces can be refused although its answer would be right.
- A tilted flat shell pulled in its own plane bends a little because its nodes are rounded off the plane, and this limits the digits
  of its answer: 2e-8, 2e-6 and 8e-5 of the rotation at span/thickness of 1e4, 1e5 and 1e6. Moving the nodes by one unit in the last
  place changes the answer as much.
- Shear forces keep fewer digits than displacements and moments, as in the [plates](mindlin_plate.md#limits).
- `planar_shell_mesh` of a `rectangle_mesh` has one diagonal direction. For shear buckling use a flat
  `parametric_shell_mesh`, whose diagonals alternate ([why](plate_shell_buckling.md#limits)).
- Static. [Natural frequencies](plate_shell_modes.md) and [linear buckling](plate_shell_buckling.md) use the same
  elements.
