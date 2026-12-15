# Shells in space

**English** | [한국어](../../locales/ko/pages/packages/galerkin/shell.md)

`galerkin.shell.solve_shell` bends and stretches a thin isotropic shell meshed by its
mid-surface with flat triangles in 3D: cylinders, spheres, roofs, folded plates. Each
vertex and edge midpoint carries a displacement and a rotation vector in global axes.
Loads are pressure, a surface traction and point forces; supports hold components on
tagged edges or vertices.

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
| `prescribed` | `{tag: (displacement, rotation)}`, callables returning (n, 3) m and rad for the edges' points |

Symmetry planes are held components: on a plane normal to x hold `("ux", "ry", "rz")`.
The supports must stop all six rigid motions of every connected part; otherwise
`ValueError` names the part. Text quantities, JAX and PyTorch values are refused.

## Results

`ShellResult`: `displacement` and `rotation` (N + E, 3) in global axes (vertices, then the
midpoints of `edges`); per triangle at its centroid, in its local `frame` (T, 3, 3) (rows
e₁, e₂, n): `membrane_force_per_width` [N₁₁, N₂₂, N₁₂] (N/m), `moment_per_width`
[M₁₁, M₂₂, M₁₂] (N m/m), `shear_force_per_width` [Q₁, Q₂] (N/m); `applied_force` and
`reaction_force` (N, 3) at the vertices (N); `strain_energy` (J). Reactions are the nodal
residuals at held vertex components; forces taken by held midpoints are not in them.

## Method

Per triangle: the Mindlin plate's Durán–Liberman type bending element (β P2, w P1 at the
vertices, shear through the lowest-order Nédélec reduction), the membrane displacement in P2
and the drilling rotation in P2 with the Hughes–Brezzi term ½ ∫ G h (θ · n − ω)²,
ω = ½(∂u₂/∂x₁ − ∂u₁/∂x₂) (seven-point rule). A midpoint has a full displacement vector but
the bending element uses w only at vertices, so each midpoint's normal displacement (along
the mean normal of its facets) is tied to the mean of its edge's vertices: a Lagrange
multiplier per edge. Held components are eliminated, ties whose free part vanishes are
dropped, and the saddle system is solved by LU with iterative refinement. Pressure and
traction are lumped to the vertices with linear shape functions.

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

## Limits

- Flat facets: a curved shell needs facets of small angle where bending varies quickly. Keep
  the facet angle well below √(h/R) in boundary layers (n_θ = 32 on a quarter cylinder with
  R/h = 100 still leaves 5 % in the layer).
- Coarse meshes of very thin, bending-dominated shells lock (hemisphere above); refine until
  the answer settles.
- Isotropic, one thickness; no laminates or temperature loads yet, no geometric nonlinearity,
  buckling or dynamics; no branched surfaces (an edge in three facets).
- Rounding grows like (span/thickness)², as in the Mindlin plate.
