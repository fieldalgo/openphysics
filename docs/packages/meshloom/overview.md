# meshloom — tetrahedral meshing with an exact-arithmetic compiled kernel

**English** | [한국어](../../locales/ko/pages/packages/meshloom/overview.md)

[Documentation home](../../README.md)

**Status: first mesher, not yet accepted** (the [acceptance record](acceptance.md) grades the plan row by
row). meshloom is OpenPhysics's general
tetrahedral mesher for multi-material piecewise-linear inputs: constrained Delaunay
tetrahedralization with exact predicates, boundary recovery, quality refinement and
(later) mesh improvement, in a compiled Rust kernel. `meshloom.generate3d` meshes a
piecewise-linear complex to a size `h` (one number, one per named region, or a function
of position) with a radius-edge bound: `quality="practical"` (the default, `PRACTICAL_RATIO` = 1.4) or
`quality="guaranteed"` (`GUARANTEED_RATIO` = 2, the bound V7 grades), then improves
the mesh (sliver removal, smoothing and flips). `meshloom.builder` adds curved
primitives (spheres, cylinder vias, tori), sampled on their surfaces. The quality gates
measured so far pass, V10 on all 15 of its pairs included, but meshloom does not
refine curved surfaces itself (the builders lock them; they can be sampled to a chord height, see
[Curved surfaces to a chord height](#curved-surfaces-to-a-chord-height)), and it is slower than the baseline
(see Limits).
Closed triangle surfaces (STL-like inputs) are **experimental** (see Limits).

```python
import numpy as np
import meshloom

points = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                   [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], dtype=float)
facets = [[[0, 3, 2, 1]], [[4, 5, 6, 7]], [[0, 1, 5, 4]],
          [[2, 3, 7, 6]], [[1, 2, 6, 5]], [[0, 4, 7, 3]]]
mesh = meshloom.generate3d(points, facets, h=0.1)
mesh["nodes"], mesh["tetrahedra"], mesh["boundary_faces"]   # the output contract
```

A graded size is a function from an (n, 3) float64 array of points to n sizes > 0:

```python
centre = np.array([0.5, 0.5, 0.5])
h = lambda x: np.minimum(0.2, 0.02 + 0.3 * np.linalg.norm(x - centre, axis=1))
mesh = meshloom.generate3d(points, facets, h=h)   # V8's graded cube
```

- **Sampled once.** Before refinement, the function is sampled on a background octree
  over the cube that holds the input points. A cell is split while its edge exceeds
  the smallest size sampled at its corners and centre (`meshloom._core.SIZE_CELL` = 1),
  up to 4,000,000 cells (`SIZE_MAX_CELLS`, 72 bytes each). Refinement then reads the
  octree, by trilinear interpolation, and never calls Python.
- **Where it is read.** At each tetrahedron's and subfacet's circumcentre and each
  subsegment's midpoint: a tetrahedron is split when its circumradius exceeds
  `alpha` times the size there. Points outside the cube read its nearest face.
- **What it misses.** A change of the size function narrower than the cells that
  sample it, and so narrower than the sizes there, can be missed.
- **Errors.** A function that returns the wrong shape or a size that is not finite and
  > 0, or that needs more cells than the cap, raises `ValueError`. A constant function
  meshes exactly as the number does; a number or a mapping meshes exactly as before.
- **With sizes per region.** `h_field`, a function of the same kind, combines with `h`
  as one number or as a mapping from region name to size: the size at a point is the
  smaller of its region's `h` and `h_field` there. A field can then refine near a small
  feature inside regions that keep their own sizes elsewhere:

  ```python
  spot = np.array([0.5, 0.5, 0.5])
  near = lambda x: np.minimum(0.6, 0.08 + 0.5 * np.linalg.norm(x - spot, axis=1))
  mesh = meshloom.generate3d(points, facets, h={"left": 0.4, "right": 0.25},
                             h_field=near, region_points=seeds)
  ```

  `h_field` with `h` a function itself is refused (give one function). The point cap's
  default uses the smaller of the two sizes. Tested with V8's graded gate (at least 90 %
  of the edges with length over the size at their midpoint, divided by 1.281, in
  [0.5, 1.5]) on two slabs with sizes 0.4 and 0.25 and the field above.

Curved inputs come from `meshloom.builder`. Each builder returns the keyword arguments
of `generate3d`: `sphere(h)` (C1), `nested_spheres(h, radii=..., names=...)` (C11; a None
name leaves a hole), `sphere_in_box(h)` (C5) and `via_in_slab(h)` (C4, a z-axis cylinder
through a slab).

```python
from meshloom import builder

mesh = meshloom.generate3d(h=0.1, **builder.via_in_slab(0.1, radius=0.3))
mesh["region_names"]           # ['via', 'slab']
```

- **Sampling.** A sphere is a geodesic subdivision of the icosahedron, a cylinder a
  stack of rings rotated by half a step. Both use surface edges of about h
  (`builder.SURFACE_EDGE` = 1).
- **Points.** Each point is `c + R·q/‖q‖`, computed with +, −, ×, ÷ and √ only, so the
  points are the same on every platform and lie on the surface to rounding (V5: at most
  1e-15, at most 2.5e-16 measured on C1, C4, C5 and C11).
- **Locked facets.** The curved triangles are passed as `locked_facets`: the mesher adds
  no point on them or on their edges. Recovery needs none there, because the triangles
  are strictly Delaunay on their surface. Where recovery would need one (a locked
  surface whose triangles are not Delaunay faces), the point is moved into the domain
  instead, and the mesh never has a node off the surface; where that fails, meshing
  raises `RecoveryError`.
- **Planar facets.** The box faces and the via's end disks are refined as usual.
- **Composing your own.** The curved surfaces are also public on their own, to place
  among other facets: `sphere_patch(center, radius, h)` returns `points`, `triangles`
  (outward) and `frequency`; `cylinder_side((cx, cy), radius, z_levels, h)` returns
  `points`, `triangles` (outward), `rings` (one loop per height of `z_levels`,
  counter-clockwise seen from +z, to use as a planar facet's loop or hole there) and
  `segments`. They are the builders' surfaces bit for bit and keep the same guarantees;
  pass the triangles as facets of one triangle each and list them in `locked_facets`.
  Between two given heights the rings are spaced about √3/2 of a chord apart; a layer
  thinner than half that spacing raises `segments` (in steps of 8) instead of making flat
  triangles. `sphere_frequency(radius, h)` and `circle_segments(radius, h)` give the
  counts the builders use, and `frequency=` or `segments=` (a multiple of 8) sets them
  explicitly. Tested: a cylinder through layer planes at z = 0.4 and z = 0.02 of a slab
  1 thick, and a sphere inside a box, mesh with no node added on the curved surface.
- **Aligned rings.** `cylinder_side(..., aligned_rings=True)` and
  `via_in_slab(..., aligned_rings=True)` (default `False`) put every ring at the same
  directions instead of rotating each by half a step. Each quad between two rings is
  cut along one diagonal, alternating in a checkerboard. Every side triangle then has
  one edge in a ring plane and one along z: it is parallel to the axis (|ẑ · n̂| = 0
  on the tested sets), and the two triangles of a quad are coplanar. Use it for a body
  that translates along its axis, which a shape check against the side normals would
  otherwise refuse. The rings, points and `segments` are the same as the default's.
  - **Quality cost.** The quads are cocircular, so the side is Delaunay but not strictly,
    and boundary recovery adds points beside it.
    - Against the default `via_in_slab`, the worst minimum dihedral angle is 0.94 times the
      default's at h = 0.1.
    - It is 0.68 at h = 0.05, 0.37 at h = 0.07 and 0.10 with `chord_height=1e-3`, and slivers
      remain in each of those (5, 9 and 136).
    - It is 0.93 to 1.16 for a smaller, a tall thin and a flat via.
    - The median radius ratio stays within 4 %, and meshing takes 1.0 to 1.6 times as long.
  - **When to use it.** Only when the motion needs it. The default is unchanged bit
    for bit (node and tetrahedron bytes of the volume mesh included).

A closed triangle surface (an STL-like input: points and triangles, with a tag per
triangle) goes through `builder.triangle_surface(points, triangles, tags=...,
region_points=...)`. **Experimental:** the 3D plan's import gate (V20, on the Thingi10K
population C14) was not evaluated at milestone M4. The readiness check run before the gate
fell short, so the gated run is recorded as not evaluated, which never counts as passed, and
M4 covers the builder's inputs only. Meshing such inputs can fail or exceed the plan's time
limits on real files. Version 1 supports polyhedral inputs and the builder's primitives;
closed-surface import is gated again at M8, and V20 and the other C14 rows stay reported.
- **What it joins.** Two triangles are joined into one polygon facet when they:
  - share an edge that no other triangle uses;
  - carry the same tag;
  - lie exactly in one plane (exact `orient3d` = 0 on the doubles, with no tolerance).

  A joined patch becomes one facet: its outer loop first, then its holes.
- **What it leaves.** These stay triangles:
  - degenerate triangles;
  - a patch whose boundary passes through a vertex twice;
  - a patch with a vertex inside it that a triangle outside it uses.

  Points that no facet uses any more are dropped.
- **Why.** Given one facet per triangle, every triangle edge becomes a segment that
  refinement keeps and splits, and small angles between triangles of one plane cascade
  (see the limits).
- **Not for checks that keep the input triangles.** The output drops the vertices
  inside a patch, and its boundary faces cross the input triangles' edges. So it does
  not keep every input vertex, nor tile each input triangle with its own boundary faces.
  Do not use it for the C14 runs of the 3D plan (V20, V36, V37).
- **Float32 files.** A float32 STL's slanted faces are rarely exactly planar in doubles
  and stay triangles. Axis-aligned faces join.

Errors are typed `ValueError` subclasses exported by the package (`InvalidPLC` with a
witness, `NotClosed`, `RecoveryError`, `RefineError`, `RoundingError`, `RegionError`,
`MeshError`). `meshloom.kernel_available()` and `meshloom.kernel_version()` report the
compiled kernel.

`threads` (keyword of `generate3d` and `mesh_plc`; an integer of at least 1, default 1)
lets refinement use more threads. With 1 everything runs on the calling thread, as
before. With more, refinement runs in a thread pool of that size made for the call (not
rayon's global pool, and `RAYON_NUM_THREADS` is not read), and its flip passes test
candidates in parallel on a snapshot; the sequential pass takes a parallel result only
where the snapshot still holds. Smoothing tries points in parallel that share no
tetrahedron, each after its neighbours of lower index, as the sequential pass does. The mesh and its `stats` are therefore the same for any
`threads`, bit for bit; only the time changes. 0, negative numbers, bools and non-integers
raise. Keep 1 when meshes already run in parallel processes or threads: on a 4-core
machine, 4 processes at once with 4 threads each took about 15% longer per mesh than
with 1 thread each (2026-12-02, the unit cube at h = 0.03). The criteria meshloom is accepted by are fixed in advance in the
[pre-registered 3D validation plan](../meshine/validation3d.md). Until it passes them,
[`meshine.extrude`](../meshine/overview.md#layered-tetrahedral-meshes) (layered
geometry) and Gmsh through [`gmshio`](../gmshio/overview.md) stay the tested routes.

## Curved surfaces to a chord height

`chord_height` (a keyword of `sphere`, `nested_spheres`, `sphere_in_box`, `via_in_slab`, `torus`,
`sphere_patch`, `cylinder_side`, `torus_patch`, `sphere_frequency` and `circle_segments`) bounds the
distance between a curved surface and its triangles, independently of `h`:

```python
kw = builder.sphere(0.2, chord_height=1e-3)        # surface within 1e-3 of the unit sphere
mesh = meshloom.generate3d(h=0.2, **kw)            # kw["h_field"] grades the interior from the surface to h
kw = builder.torus(0.2, major_radius=1.0, minor_radius=0.3, chord_height=1e-3)
```

- **Sampling.** The surface gets the smallest count of its scheme (the sphere's frequency, the points per
  cylinder ring, the torus's points around the axis and around the tube, in steps of 8) whose *measured*
  deviation, the largest distance from the surface to a triangle's centroid or edge midpoint, is at most
  `chord_height`. It starts from the sagitta formula L = 2√(2Rδ − δ²) and is never coarser than `h` gives.
  The points stay on the surface to rounding, computed with +, −, ×, ÷ and √ only, the same on every
  platform; the triangles stay locked.
- **Grading.** When the chord height makes the surface edge `s` finer than `h`, the builder also returns
  `h_field`, `min(h, CIRCUMRADIUS_PER_EDGE·s + GRADING·d)` with `d` the distance to the nearest of its curved
  surfaces, `CIRCUMRADIUS_PER_EDGE` = √6/4 ≈ 0.612 and `GRADING` = 0.3, so the interior grows from the surface
  to `h`. The mesher bounds a tetrahedron's circumradius by the size, and a regular tetrahedron of edge `s` has
  circumradius √6/4·`s`: with the factor, the tetrahedra next to the surface are about as large as its triangles.
  Without the factor (the field `s + 0.3·d` used at first) they were about 1.6 times larger, and flat.
  Without `chord_height` nothing changes: the output is the same as before, bit for bit.
- **Torus.** `torus(h, major_radius=, minor_radius=)` is a solid torus about the z axis (one region, its
  surface locked) and `torus_patch(center, major_radius, minor_radius, h)` its surface, with alternate tube
  circles rotated by half a step. With `chord_height`, the count around the axis is at least
  `k_v·R / (r·TORUS_RING_SPACING)` (`TORUS_RING_SPACING` = √3/2, `k_v` the tube count over 8), so the triangles are
  about equilateral at the centre circle; the chord height alone allows tube circles about twice as far apart as
  the points on them, and stretched triangles. Unlike the sphere's and the cylinder's, its triangulation is not shown to be
  Delaunay on the surface (the inner half is saddle-shaped); the measured cases below needed no recovery point.
- **Refused** (`ValueError`, `TypeError` for a string): a chord height that is not a finite number > 0, one at
  or above the radius (the minor radius of a torus, the smallest radius of nested spheres), one that would put
  more than `MAX_SURFACE_POINTS` = 2,000,000 points on one surface (checked before any sampling), and a torus
  whose minor radius is not below its major radius. `frequency`, `segments` or `counts` together with
  `chord_height` are refused too.
- **Fillets** and other free-form faces are not meshloom geometry: they come from the Studio CAD route, which
  samples CAD faces to its own `curve_tolerance_mm`.

**Measured** (2026-12-20, Linux x86-64, Python 3.12, one thread; registered before the code): the unit sphere
(S), a via of radius 0.3 through the slab [−1, 1]² × [0, 1] (Y, the via's volume and side) and a torus of radii 1
and 0.3 (R), at `h` = 0.2.

| case | chord height | surface triangles | tetrahedra | deviation / chord height | volume error | area error | min θ | min q | mean q | s |
|---|---|---|---|---|---|---|---|---|---|---|
| S | 0.004 | 1,620 | 7,312 | 0.89 | 6.82e-03 | 3.79e-03 | 22.6° | 0.463 | 0.847 | 1.1 |
| S | 0.002 | 3,380 | 16,422 | 0.86 | 3.28e-03 | 1.82e-03 | 22.1° | 0.445 | 0.840 | 2.5 |
| S | 0.001 | 6,480 | 33,921 | 0.90 | 1.71e-03 | 9.50e-04 | 22.8° | 0.497 | 0.838 | 4.9 |
| S | 0.0005 | 12,500 | 69,003 | 0.93 | 8.88e-04 | 4.93e-04 | 21.0° | 0.435 | 0.837 | 9.8 |
| Y | 0.004 | 720 | 12,519 | 0.70 | 8.58e-03 | 2.12e-03 | 18.4° | 0.432 | 0.828 | 1.9 |
| Y | 0.002 | 1,280 | 20,821 | 0.80 | 4.84e-03 | 1.19e-03 | 17.8° | 0.424 | 0.833 | 3.2 |
| Y | 0.001 | 2,784 | 43,748 | 0.71 | 2.15e-03 | 5.41e-04 | 20.3° | 0.434 | 0.834 | 7.5 |
| Y | 0.0005 | 4,992 | 75,913 | 0.80 | 1.21e-03 | 3.03e-04 | 19.9° | 0.321 | 0.835 | 13.5 |
| R | 0.004 | 4,608 | 13,967 | 0.70 | 9.29e-03 | 2.50e-03 | 21.7° | 0.398 | 0.820 | 1.9 |
| R | 0.002 | 8,192 | 28,115 | 0.80 | 5.24e-03 | 1.40e-03 | 18.9° | 0.379 | 0.819 | 4.5 |
| R | 0.001 | 18,432 | 71,076 | 0.71 | 2.33e-03 | 6.24e-04 | 17.1° | 0.341 | 0.818 | 11.6 |
| R | 0.0005 | 31,744 | 128,231 | 0.80 | 1.32e-03 | 3.62e-04 | 16.1° | 0.357 | 0.816 | 22.4 |

- **Met:** the deviation is within the chord height in all 12 meshes; the volume and area errors fall as the
  chord height (least-squares slopes 0.953 to 0.977; about 2 against the longest surface edge); the curved nodes
  are on the surface (V5's measure at most 1.9e-16 on S and Y, torus distance at most 2.8e-16); no inverted
  tetrahedron, and the smallest V / h_loc³ at least 1.3e-2 (the CAD cases' floor is 1e-6); the quality floors in
  every mesh: smallest dihedral angle at least 15.0° (16.1° to 22.8°), smallest q at least 0.30 (0.321 to 0.497)
  and mean q at least 0.80 (0.816 to 0.847); the same SHA-256 per case over 3 processes, 2 runs in one process, 4
  threads and the Haswell and SkylakeX OpenBLAS kernels; the builders' output without `chord_height` equals the
  previous one (C1, C4, C5, C11 and the torus).
- **History.** The first version of this option, with the field `min(h, s + 0.3·d)` and stretched torus triangles,
  measured mean q 0.763 to 0.778 and smallest angles down to 3.2° on these 12 meshes, below the same floors. The
  floors stayed as registered. The field factor and the torus count raised the mean q above 0.80 in every mesh and
  the smallest angle above 15°; one mesh, R at 0.001, kept a tetrahedron at q 0.278, and the
  [floor repair](#kernel-building-blocks) moves it to 0.341 (the only one of the 12 meshes it changes).
- **Cost.** The tetrahedra are 1.8 to 2.2 times as many as with the first field and meshing takes 1.5 to 2.2 times as long (medians of 3 fresh processes, the column s above); the builder takes 0.2 to 3.3 s on S and R and under 0.02 s on Y. Without `chord_height` the floor repair leaves C1 unchanged and its times too: 2.22 s and 18.86 s at h = 0.1 and 0.05, against 2.43 s and 19.67 s before (medians of 3 fresh processes).

**Gmsh on the same shapes** (Gmsh 4.15.2 with OpenCASCADE, run as a separate process, `MeshSizeMax` 0.2,
`Mesh.MeshSizeFromCurvature` = ⌈π / acos(1 − δ/ρ)⌉ elements per 2π, ρ the smallest radius of curvature,
optimization on, one thread; reported, not gated): its deviation is 2.7 to 4.9 times the chord height on the sphere
and 1.4 to 1.8 times on the via and the torus (meshloom's 0.70 to 0.93), its volume errors are 1.6 to 1.8 times
meshloom's on the sphere, 1.3 to 1.5 times on the via and 1.2 to 1.4 times on the torus, its smallest angles are
10.3° to 13.2°, its smallest q 0.090 to 0.301 and its mean q 0.768 to 0.795. It makes 0.54 to 1.5 times as many
tetrahedra. At about meshloom's tetrahedron count for the 0.001 chord height (`MeshSizeMax` lowered until its count is
within 15%: 33,442, 42,413 and 68,563 tetrahedra on S, Y and R) Gmsh's mean q is 0.785 to 0.789 and its smallest
angle 12.1° to 12.9°, against meshloom's 0.818 to 0.838 and 17.1° to 22.8°. Gmsh meshes in 0.08 to 7.4 s, meshloom
in 1.1 to 22.4 s (the table) plus its builder.

## Flat faces beside curved edges

`meshloom.unfold(nodes, tetrahedra, regions, facet_faces, free, curved_edges, middles, least_volume=0.0)` prepares a
finished mesh for ten-node tetrahedra whose edges follow curved faces. It cuts anew the triangles of flat faces that
would turn over by themselves beside an arc: a corner there must be wider than about half the arc's angle. An edge
inside the face is flipped, or gets a node moved aside in the plane, and the tetrahedra on both sides follow. `free`
tells for each facet whether its triangles may change; `middles` are the points of the curved edges' middle nodes. The
given nodes come first and unchanged, and the result is the same on every platform. It returns `None` when no triangle
folds, and its counts say how many are `left` when some cannot be cured. `generate3d` does not call it.

## Facet triangulation

`meshloom.triangulate_facet(points, loops)` triangulates one planar facet with holes, the
same way `generate3d` triangulates every facet:

```python
import numpy as np
import meshloom

points = np.array([[0, 0, 0], [3, 0, 0], [3, 3, 0], [0, 3, 0],      # outer square
                   [1, 1, 0], [1, 2, 0], [2, 2, 0], [2, 1, 0]], float)  # square hole
tris, axis = meshloom.triangulate_facet(points, [[0, 1, 2, 3], [4, 5, 6, 7]])
# tris: (8, 3) int64 indices into points, wound like the outer loop; axis: 2
```

- **Input.** `points` is (N, 3) finite floats, each coordinate 0 or of magnitude in
  [2^-120, 2^120] (the kernel's range, as for `generate3d`); points no loop names are
  ignored. `loops` lists index sequences: the outer loop first, then holes, combined by
  the even-odd rule. Each loop has at least 3 indices, no index appears twice, the points
  are exactly coplanar, and the loops are simple and do not touch or overlap.
- **Result.** A named tuple `FacetTriangulation(triangles, axis)`: `triangles` (T, 3)
  int64, wound like the outer loop, and `axis`, the coordinate dropped for the in-plane
  predicates. It unpacks as `tris, axis = ...`.
- **Guarantees.** The triangles are the constrained Delaunay triangulation of the loop
  points with the loop edges as constraints, restricted to the inside. Predicates are
  exact, and cocircular ties are broken by the same index-ordered perturbation as in
  `generate3d`, so the triangle set does not depend on rounding, and for a facet with no
  other points or edges on it it is the one `generate3d` uses for that facet. The output
  is byte-identical for the same input and meshloom version; the order of the triangles
  is not otherwise part of the contract. When no loop point is collinear with its two
  neighbours, n loop points and h holes give n + 2h - 2 triangles.
- **Errors.**

  | Input | Raised |
  |---|---|
  | No loops, an index that does not exist | `ValueError` |
  | A point repeated in the loops | `InvalidPLC`, witness `{"type": 2, "facet": 0}` |
  | A loop with fewer than 3 points, points off the plane, a collinear or zero-area facet, loops that cross or touch | `InvalidPLC`, witness `{"type": 3, "facet": 0}` |
  | A coordinate outside the kernel's range | `InvalidPLC`, witness `{"type": 1, "vertex": i}` |
  | No compiled kernel | `KernelUnavailable` |

  `InvalidPLC` is a `ValueError`, and its witness types are those `generate3d` raises.
  The message names the first violation, for example `loop edges 0-2 and 1-3 intersect`.

## Kernel building blocks

`meshloom._core` wraps the first kernel stages for tests and benchmarks. Its
names may change before the mesher's public API.

- **Exact predicates.** `predicate_signs(kind, coords, ids=None)` returns exact
  signs of `orient3d(a, b, c, d) = det[b − a, c − a, d − a]`, `insphere` (positive
  when e is inside the sphere through a positively oriented a, b, c, d), its
  symbolically perturbed form `insphere_sos`, and `incircle3d` (positive when
  coplanar d is inside the circle through a, b, c, computed in 3D without
  projecting). A floating-point filter with Shewchuk's error bounds decides most
  cases; the rest are evaluated exactly with floating-point expansions.
  Coordinates must be 0 or between 2⁻¹²⁰ and 2¹²⁰ in magnitude, where the exact
  evaluation cannot underflow or overflow; others are refused with `ValueError`.
- **Delaunay tetrahedralization.** `delaunay(points, order=None)` returns
  positively oriented tetrahedra, for each point the index of the equal point that
  became the vertex (the lowest index), and kernel counters. Cospherical ties are
  broken by a symbolic perturbation ordered by point index, so the result depends on
  the points and their indices, not on the insertion order. Points are inserted by
  Bowyer–Watson in a biased randomized order with Hilbert rounds.
- **Verifier.** `verify_delaunay(points, tetrahedra)` checks from the arrays alone,
  with exact predicates, that every tetrahedron is positive, every interior face is
  locally Delaunay under the perturbation, the hull is locally convex, the Euler
  characteristic is 1 and every distinct point is a vertex.

- **Planar facets and PLC checks.** `triangulate_facet(points, loops)` (public as
  `meshloom.triangulate_facet`, [above](#facet-triangulation)) triangulates one planar facet (outer loop, then holes, combined by the even-odd rule) by
  constrained Delaunay triangulation. It refuses points off the plane and loops that
  intersect. Orientation inside the plane is exact after dropping a coordinate.
  Circle tests use the facet's own metric (`incircle_plane`, exact without projecting
  circles), with ties broken by the same index-ordered perturbation as in 3D.
  The loop check tests only edge pairs that share a cell of a uniform grid and reports
  the same first crossing pair as testing every pair; `incircle_plane` first evaluates
  in floating point with an error bound and falls back to exact arithmetic inside it.
  Neither changes a triangle or a refusal message.
  `check_plc(points, segments, facets)` checks a whole piecewise linear complex
  exactly: distinct points in the kernel's range, planar facets with simple loops, and
  every two cells (points, edges, facets) meeting in a union of cells. So a point may
  lie inside an edge or a facet (a T-junction), an edge inside a facet, and a facet
  inside a coplanar facet; crossings, piercings, partial collinear overlaps and
  coplanar overlaps that no common cell covers are refused. The first violation is
  named in an `InvalidPLC` (a `ValueError`) with the witness type of the import
  validity rule and a witness that can be checked independently: the vertex, the
  facet or facets, and for crossings an exact rational point in both cells that lies
  in no cell contained in both. It also returns the edges split at the points on them
  and the pieces on the boundary of an odd number of facets (none when the surface is
  closed).
- **Points on segments.** Boundary recovery adds points on input segments: an S point
  is `points[a] + t (points[b] - points[a])` with `0 < t < 1`, stored as (a, b, t) and
  never rounded inside the mesher. Its coordinates are exact dyadic rationals, so
  `mixed_predicate_signs(kind, points, segments, t, query, axis=2)` evaluates
  `orient3d`, `insphere`, `insphere_sos` and the in-plane `orient2d_proj`,
  `incircle_plane`, `incircle_plane_sos` exactly on any mix of input and S points:
  an interval filter (every operation rounded outward by one ulp) decides most signs,
  and exact big integers the rest. Queries use global indices, input points first and
  then S points, which also order the tie-breaking perturbation. `spoint_coords` gives
  the output coordinates, each rounded once to the nearest double.
- **Segment recovery.** `recover_segments(points, segments, max_depth=60)` turns every
  elementary segment (the `subsegments` of `check_plc`) into a union of edges of the
  Delaunay tetrahedralization, adding S points only on the segments, and only on
  pieces that are missing (Si and Gärtner's rules, as in Diazzi et al. 2023). A
  missing piece is split once per round where its reference point says: the mesh
  neighbour of its ends inside its diametral ball that sees it under the largest
  angle. A piece of a segment with an end where segments meet at less than 90 degrees
  is split on a sphere about that end through the reference point (rules 2 and 3, so
  points about one vertex build its protecting spheres lazily); another piece at the
  distance of the reference point from its nearer end (rule 1); a segment with two
  such ends, or a piece without a reference point, at its middle. The parameter is a
  short dyadic near the target, preferring one whose point is exactly a double (a
  rounded point on a needle facet's long edge moves its sub-areas past V3(a)'s bound):
  within 2^-24 of the piece, and about an acute end within 2^-e of the distance, e =
  ⌈log2(1/θ²)⌉ + 1 between 24 and 30 for the smallest angle θ between the end's
  segments (points of one shell on two segments at angle θ must agree to about θ²);
  when that holds no exact point, a window 16 times as wide is searched. A target
  outside the middle 62/64 of the piece falls back to the middle. A vertex with more than 32 segments (a fan's centre) at
  which a piece is missing is protected first, as Shewchuk does: every segment at it
  gets points at radii rc 2^k from it (rc is at most 2/3 of the distance to its nearest
  neighbour and a third of each segment) and one point just short of its far end on a
  dyadic grid of radii common to the hub's segments; later split points on those
  segments are rounded down to that grid too. The points of a thin fan's segments then
  lie on common spheres, so float32 rim points, whose radii differ by a rounding, do
  not make the segments encroach each other without end (a 36,000-segment fan
  converges in 90 rounds, with e = 26). A round's split points are put in order by their
  segment's ends (by coordinates) and parameter before the BRIO order of insertion, so the
  round does not depend on how the input numbers its points and segments; the perturbation
  below still does. The result is the Delaunay tetrahedralization of the input
  and S points under the index-ordered perturbation, with each segment as a chain of
  edges through its own S points. A piece shorter than 2^-`max_depth` of its segment
  raises `RuntimeError` instead of looping (termination after rounding the parameter
  is not proven, as for Diazzi et al.).
- **Facet recovery.** `recover_plc(points, segments, facets)` runs the PLC check and
  segment recovery, then triangulates every facet again with the S points on its
  segments (its subfacets, with the same exact predicates and tie-breaking) and lists
  the subfacets that are not yet faces. `recover_boundary(points, segments, facets)`
  goes on and makes every subfacet a face: around each connected region of missing
  subfacets of a facet it removes the tetrahedra whose interiors cross the region and
  refills each side of the facet plane. Each side is first filled with the Delaunay
  tetrahedralization of its own vertices, keeping the tetrahedra inside the cavity;
  when that does not conform to the side's boundary, gift-wrapping fills it (every new
  tetrahedron the exact Delaunay choice among the cavity vertices that see its face).
  Both give the same result: the constrained Delaunay tetrahedralization is unique
  under the perturbation. It then verifies
  the result from the arrays: positive tetrahedra, the hull unchanged, every point a
  vertex, every subfacet a face, every segment piece an edge, and every other interior
  face locally Delaunay, which makes the result a constrained Delaunay
  tetrahedralization. A cavity it cannot fill raises `ValueError`; the tetrahedra
  still fill the convex hull (no region labels yet).
- **Mesh without refinement.** `mesh_plc(points, facets, segments=None,
  domain="regions")` goes on from boundary recovery to a mesh in the plan's output
  contract. Tetrahedra joined by a face that is not a facet form a component; a
  component reaching a hull face that is not a facet is outside. With
  `domain="regions"` every other component is a region (a multi-region PLC);
  with `domain="parity"` the components an odd number of facets away from the
  outside form one region (the even-odd domain of closed surfaces; a face shared by
  two touching shells counts twice). In regions mode, `region_points` names the regions:
  `(point, name)` pairs, where the bounded component that holds a point is region `name`
  (components may share a name) and `name=None` marks a hole that is not meshed. Every
  bounded component then needs a point, each point must lie strictly inside one (decided
  exactly, against the unrounded points), and regions are numbered in the order the
  names first appear. Errors are typed, all `ValueError`: `InvalidPLC`
  from the input check with its witness, `NotClosed` in parity mode with witness type 6
  (an elementary segment on the boundary of an odd number of facets, such as an edge
  with three facets; decided from the input check before boundary recovery, so an open
  surface in one plane is `NotClosed` too), `RecoveryError`, `RoundingError`, `RegionError` (a region point
  outside every region or on a facet, two names in one region, or a region without a
  point), and `MeshError` for anything else. Points on
  segments are rounded once to the nearest double, input points are kept bit for bit,
  unused points are dropped, and every tetrahedron is certified with exact
  `orient3d > 0` on the output doubles. Tetrahedra that rounding makes flat or
  inverted are repaired by 2-3 flips and edge removals (rings of three to seven
  tetrahedra, with one consistent fan), by edge removals inside one facet that
  re-triangulate the facet there, and otherwise by refilling a small cavity around the
  tetrahedron as a cone from one of its vertices or from one new point inside the domain
  (`node_source` −1). None removes a segment edge or uncovers a facet. The result is
  certified: every tetrahedron positive, every face in at most two tetrahedra with
  opposite windings, and the faces used once exactly the domain's boundary. It returns `nodes`, `tetrahedra`, `regions`,
  `region_names`, `boundary_faces` and `boundary_nodes` by facet index (wound
  outward), `interfaces` by region pair (wound from the lower region to the
  higher), and `facet_faces`: for each input facet, interior ones included, the mesh
  faces on it as one (F, 3) array (a boundary face wound outward, a face between two
  regions from the lower region to the higher, a face with one region on both sides
  outward from its lower-numbered tetrahedron; a face on two facets, as where a box
  stands on a larger one, is in both). `generate3d` also joins them by facet tag in
  `facet_faces_by_tag`. Tested: on each facet of the test cases the faces lie in its
  plane, their areas sum to its area within 1e-12, every edge they use once lies on one
  of its input edges, and they sit between the regions on its two sides. Without refinement (below) the mesh has the input points and the points
  boundary recovery needed. The plan's C10 adversarial inputs are meshed this way
  and checked against V1–V4 on every platform's installed wheel (the Schönhardt
  prism and the Chazelle polyhedron, which need Steiner points, a cospherical prism
  with an interior vertex, near-coplanar quadrilaterals, stacked layers, a 4³ box lattice, 5° and 30°
  wedges, a 1:100 slab, and touching, nested and stacked shells). C13 fuzzing runs
  200 seeded assemblies of dyadic boxes and n-gon prisms, some with 1-ulp jitter, in a
  child process with a 60 s progress limit: each must give a valid mesh or a typed
  error.
- **Refinement.** `mesh_plc(..., h=None, ratio=None, alpha=1.0, max_points=0)` refines
  the recovered mesh before rounding when `h` or `ratio` is given (constrained Delaunay
  refinement): an encroached subsegment splits at its midpoint, an encroached subfacet
  at its circumcentre, and a tetrahedron whose circumradius exceeds `alpha·h` or whose
  radius-edge ratio (circumradius over shortest edge) exceeds `ratio` at its
  circumcentre, unless that point encroaches a subsegment or subfacet, which splits
  instead. Points are exact (on a segment, on a facet, or in the volume) and rounded
  once with the rest. Each insertion removes the tetrahedra whose circumspheres hold the
  point and that it sees: a cavity never holds both sides of a subfacet it does not
  replace, and it holds both sides of every subfacet it does. Near input angles below
  60° the rules of Shewchuk (1998, 2002) and Ruppert (1995) stop the cascades: concentric
  shells on segments meeting at such an angle, no split of a subfacet for a vertex of a
  facet meeting it there, and no ratio split of a tetrahedron that is skinny because of
  the angle. Two facets whose planes are parallel in doubles (one rounding apart) and
  that share an input edge meet along it at an angle near 0° or 180°, measured about
  that edge. Those tetrahedra and the subsegments and subfacets left encroached are
  counted in `stats` (`exempt_subsegments`, `exempt_subfacets`). So is a subfacet whose
  circumcentre is already a vertex up to its rounding (within 2⁻⁴⁰ of its circumradius:
  above the circumcentre's few-ulp error, far below any point refinement places), which
  an earlier insertion at that point did not remove: the point would add an edge about
  10¹² times shorter than the subfacet, and splitting the subfacets on it does not end. So
  is one whose circumcentre lies within a tenth of its circumradius of a vertex of the
  subfacets its insertion would remove: two subfacets on one edge of a facet whose
  triangulation is not Delaunay can have nearly the same circumcircle, and inserting both
  circumcentres put two points far closer than the subfacets' size and started a cascade of
  ever smaller splits between them (a hollow cylinder's cap at h = ½: tetrahedra of 10⁻¹¹ h³).
  So is one whose circumcentre lies on an edge of the subfacet holding it, within the same
  bound, when the Delaunay cavity cannot be inserted: the minimal cavity would split that
  side of the edge alone and leave a subfacet whose area is a rounding error (flat in
  doubles); splitting both sides needs the point on the edge exactly, which a facet
  point's coordinates in doubles cannot always give. A tetrahedron is left in the same
  way (counted in `rejected_points`) when its circumcentre is, within 2⁻⁴⁰ of its
  circumradius, a vertex of the tetrahedron holding it: with five nearly cospherical
  points, two tetrahedra have circumcentres a few ulps apart, and the one an insertion at
  the first did not remove would otherwise add an edge about 10¹² times shorter than its
  circumradius and a cascade of ratio splits from it. A cap on inserted
  points (`max_points`, or by default 20·V/h³ + 200·A/h² + 100·n₀, plus 200·A/ℓ² with a
  ratio where ℓ is the shortest input edge, between 1,000 and 5,000,000) ends refinement
  with `RefineError` instead of a hang. A facet with two input edges that share no end
  point and lie d apart over a length L needs about L/(2d) points there; when that is
  above the cap, refinement ends with that `RefineError` before it starts, naming the
  facet (see Limits). All 14 C10 inputs refine to the end at h = ½, ¼
  and ⅛ of their size with ratio 2 and pass V1–V4. V7 (guaranteed mode, ratio 2, max
  ratio ≤ 2(1 + 10⁻⁹), decided exactly) passes on C2 at h = 0.12, 0.06 and 0.03 (max
  1.970, 1.993, 1.914), on C3 at h = 0.8, 0.4 and 0.2 (1.888, 1.892, 1.763) and on C9 at
  C2's sizes (1.990, 1.998, 1.997).
- **Boundary size and robustness (M6).** Refinement first drops the tetrahedra outside
  the domain (the rest of the convex hull, and holes): every face between them and the
  domain is a subfacet, so the boundary becomes a hull boundary, as a convex domain's
  is. Kept, that filling had to be retriangulated around every boundary point, and on
  re-entrant inputs (C6) it became non-Delaunay and left no valid cavity. A subsegment
  longer than `alpha·h`, a subfacet with circumradius above 0.68 `alpha·h` or with
  radius-edge ratio above 1.5 is split even when nothing encroaches it, so the boundary
  is discretized to the size first. After each insertion, Lawson 2-3/3-2 flips restore
  the Delaunay property where a cavity was cut short. A tetrahedron whose circumcentre
  cannot be inserted is retried at most 3 times, and so is one that comes back with the
  same vertices after its split (another insertion's cavity took every tetrahedron around
  the point that removed it); one far above the size whose
  circumcentre lies beyond a subfacet is split at that point's projection on the facet.
- **Points clear of unsplit subfacets.** A flat subfacet that is never split (exempt near
  a small angle) can leave a tetrahedron whose circumcentre encroaches it or
  lies beyond it. When that tetrahedron's smallest dihedral angle is below 15°, points
  between its circumcentre and its centroid are tried instead, each pushed along the
  subfacet's inward normal out of its equatorial ball: a point is skipped when it lies
  outside the tetrahedron's circumsphere, nearer to a vertex than 0.2 of the
  tetrahedron's shortest edge or 0.25 of the subfacet's shortest edge, or when its cavity
  grows past 1,000 tetrahedra, misses the tetrahedron or encroaches a subfacet or
  subsegment. The first point left is inserted; a tetrahedron with none is not tried
  again. A subfacet whose shortest edge is below 0.05 of the tetrahedron's size (a defect
  of the input, as two facets one rounding apart from one plane) is left as before, and
  these points number at most 0.2 of the boundary's points (input, segment and facet
  points), which the refinement they cause does not add to. The most the 211 part-corpus
  and cone settings use is 0.139; at the former bound of half, a prism set (G1-P seed 33)
  used 0.47 and took 13 s, and at 0.2 it takes 5.4 s. `stats` counts the points (`off_locked_points`) and the positions tried
  (`off_locked_tries`). Beside a locked (curved) subfacet none is tried: on galerkin's
  nested spheres (gate EC3) the improvement passes leave no sliver there, and such points
  only moved the mesh (72,258 to 72,224 nodes at h 0.035 m, the capacitance's order over
  the two finest sizes 1.801 to 1.772, below the gate's 1.8).
- **Points next to points.** A circumcentre within 1/128 of its tetrahedron's circumradius
  of an existing vertex is not inserted, and the tetrahedron stays (`near_vertex_skips`).
  The short edge would fill the space round it with tiny tetrahedra: one such point gave 823
  of them in a public CAD part.
- **Sharp corners.** Where two input segments meet at an input vertex z at less than 15°
  (a sharp apex), a ball around z of a quarter of the distance to the nearest other input
  point is protected: a tetrahedron whose circumcentre lies inside is split for its size
  only, not for its radius-edge ratio nor as a sliver (below). Near such a corner the
  domain is a wedge that narrows towards z, so the ratio bound can only be met by grading
  towards z without end, and a sliver at z, whose small dihedral angle is the input's,
  came back at half the size each time it was split. These cascades used to run down to
  the size floor: a footprint layer beside a prism (G1-L seed 112, segments at 6.58°, one
  sliver halved 21 times; 6 splits at the floor) and the defect tests' terrain wall at
  0.574° (41). Neither reaches the floor now. `stats` counts the protected vertices
  (`protected_apexes`). 12 of the 211 part-corpus and cone settings have such corners (up
  to 2,044 on a swept helix); every recorded value of the 211 meshes (tetrahedra, point
  counts, quality) is unchanged, and the 35 G-RP2 mesh digests are too.
  A quarter rather than a half: with half, the balls of a terrain with 216 sharp apexes
  (the defect tests' on_edge case) took in its two caps and left 537 slivers instead of
  433; with a quarter it keeps both caps and leaves 416. Cheng, Dey, Ramos and Ray (2007)
  protect sharp features with balls the same way.
- **Size floor.** No tetrahedron, subfacet or subsegment with an edge shorter than 10⁻⁹ ×
  the input's bounding-box diagonal is split; `stats` counts the splits not made
  (`floor_skips`). Refinement only stops there: the mesh is returned, with the small
  tetrahedra it holds near the floor. They show in quality values (K2's smallest V/h³ and
  the like); the geometry engine's route does not refuse a mesh on quality, so such a mesh
  goes out silently there, while the CAD route refuses it below its sliver ratio
  (`SLIVER_RATIO`). On the 189 mesh settings of the part corpus and cone profiles and the
  35 G-RP2 meshes no split reaches the floor.
- **Mesh improvement (M6).** Once refinement ends: tetrahedra with a dihedral angle
  below 15° are split at their circumcentres (only those with circumradius at least 0.7
  `alpha·h`, unless no vertex of the sliver can move; none in a protecting ball; at most
  10% more points);
  remaining slivers' volume vertices are moved in fixed directions; volume vertices are
  smoothed towards their neighbours' centroid, facet points within their facet's plane
  (exact facet coordinates) and segment points along their segment; 2-3 and 3-2 flips
  and edge removal (rings of 4 to 7 tetrahedra, the best triangulation of the ring by
  dynamic programming) change the connectivity. A change is kept when it raises the
  worst (dihedral angle, q) of the tetrahedra it touches, or keeps that worst shape at
  least 15° and q 0.5 and lowers their total badness (sum of 1/q − 1); it never moves a
  constraint off its segment or facet, never flips across a subfacet, and keeps V7's
  bound. These passes run twice. `stats` counts each (`sliver_points`, `slivers_left`,
  `sliver_moves`, `smooth_moves`, `quality_flips`, `quality_edge_removals`,
  `lawson_flips`).
- **Cap removal.** After those passes, before the last sliver moves, a cap is removed
  where it can be. A cap is a sliver (smallest dihedral angle below 15°) inside the
  domain with exactly two faces on the boundary or an interface, sharing an edge, whose
  dihedral angle at that edge is above 165°: two input triangles of a nearly flat
  surface, folded by less than 15° from flat, with a flat tetrahedron left between them
  that no flip removed. The ring of its other edge (3 to 7 tetrahedra of one region, no
  subfacet through the edge) is replaced by the star of one new volume point: the
  centroid of the ring's vertices or of one of its tetrahedra, every new tetrahedron
  positive by exact orient3d, kept when it raises the ring's worst (dihedral angle, q)
  and keeps V7's bound. When the ring's star is refused, the same is tried on the ring
  and the tetrahedra across its faces that are not subfacets (one layer, of one region,
  a cavity with every vertex on its boundary). The boundary, its points and its
  subfacets do not change. `stats` counts the caps found (`cap_targets`), those removed
  (`cap_removals`) and those removed with the layer (`cap_layers`). A mesh without a
  cap is the same, bit for bit, as without this step.
- **Floor repair.** Last, after the final sliver moves: each tetrahedron inside the domain
  whose q is below 0.30 or whose smallest dihedral angle is below 15° (V9's floors), in
  index order, has its volume vertices moved one at a time by a compass search. It steps
  along ±x, ±y and ±z from a fifth of the mean distance to the star's other vertices,
  halving the step when none improves, down to 1/1000 of it (at most 200 rounds), and
  maximizes min(worst q / 0.30, smallest dihedral / 15°) over the vertex's star. A position
  is kept only when every tetrahedron of the star stays positive (exact orient3d), the
  score rises, no floor that held in the star is broken, and V7's bound holds. The search
  depends on the star alone, so a vertex whose search moved nothing is not searched again
  until a vertex of its star moves. `stats` counts the moves (`floor_moves`) and the
  searches (`floor_searches`). A mesh with no tetrahedron below the floors is the
  same, bit for bit, as without this step: C1, C4, C5 and C11 at h = 0.1 are unchanged.
  `torus(0.2)` changes, from a smallest dihedral angle of 13.7° to 15.0°.
- **Tetrahedra without volume (`remove_flats=True`).** Between two locked surfaces close to each other, four given points
  can lie in one plane on one circle, two on each surface. That tetrahedron has no circumcentre to split it at and no vertex
  that can move, so it stays: 6 V is 1e-16 of the cube of its longest edge, and exact `orient3d` still calls it
  positive. With `remove_flats=True` (default False: counted only) each one whose 6 V is below 1e-9 of that cube is
  replaced, at the very end, with the few tetrahedra around it by the star of one new volume point; the bound on the radius-edge ratio does not
  hold for these. The boundary, the interfaces and the given points stay. `stats` counts them (`flat_targets`, `flat_removals`,
  `flats_left`). On 21 meshes of pairs of cylinders 1 to 12 % of the side apart, 18 had 1 to 30 of them and none kept one; the worst 6 V over
  the cube there was 1.7e-2 where nothing else was worse. The 231 meshes without one, among 60 random close pairs, 60 equal ones and
  the shipped 3D examples, are the same bit for bit. Tests: `tests/meshloom/test_flat_tetrahedra.py`.

```python
import numpy as np
from meshloom._core import delaunay, verify_delaunay

points = np.random.default_rng(0).random((10_000, 3))
tetrahedra, vertex_of, stats = delaunay(points)
verify_delaunay(points, tetrahedra)   # raises ValueError on any violation
```

These stages are graded by V16 and V17 of the
[3D plan](../meshine/validation3d.md). `cargo test` compares every predicate with
big-integer determinants on 10⁴ random and 10⁴ adversarial cases each, and
`tests/meshloom` cross-checks them with Python `Fraction` and runs the verifier and
three insertion orders on the C12 point sets. `benchmarks/benchmark_delaunay.py`
measures throughput on 10⁶ uniform points, with the V15 counters per vertex, and
`benchmarks/benchmark_recovery.py` the segment recovery counters (Steiner points per
segment) on the chip package and a geodesic sphere.

## Platforms and build

meshloom is the one OpenPhysics package with compiled code. It depends on numpy
only. Wheels use the stable ABI (`cp312-abi3`, one wheel per platform for
CPython 3.12 and later) and are built for manylinux 2.17 x86_64 and aarch64,
macOS 11 x86_64 and arm64, and Windows x64. Elsewhere `pip` builds the sdist,
which needs a Rust toolchain and maturin; without a kernel, `kernel_available()`
is `False` and `generate3d` raises `KernelUnavailable`.

OpenPhysics 0.0.2 does not upload meshloom to PyPI, where the name holds only the empty
`0.0.1` reservation: `pip install meshloom` gives no mesher. Install it from a checkout
(repository root):

```bash
rustup toolchain install 1.97.0 --profile minimal --component rust-src
python -m pip install maturin -e packages/meshloom
python -m pytest -q tests/meshloom
(cd packages/meshloom && cargo test --locked)
```

The kernel's unit tests run with `cargo test`; `tests/meshloom` checks the built
extension: it is an abi3 module of the package's version, its error-free product
agrees with exact rational arithmetic, and its predicates and Delaunay
tetrahedralization pass the checks above.

## Licenses

meshloom is Apache-2.0. The extension statically links PyO3, rayon (with
crossbeam and either), their small dependencies and the Rust standard library, all under permissive licenses and
with no third-party C or C++ code; their license texts ship in
`THIRD_PARTY_NOTICES`, generated and checked by `tools/build_meshloom_notices.py`.
See [third-party software](../../third-party.md).

## Limits

- Not yet accepted. Measured with the defaults (2026-11-21), every row run so far
  passes:
  - V10 on all 15 pairs (C2–C6 at the plan's three sizes): smallest dihedral angle
    15.4–23.1°, mean q 0.767–0.857, T within its window.
  - V9 on C1: smallest angle 25.2 / 21.1 / 19.0°, smallest q ≥ 0.43, mean q above the
    floor.
  - V8 on C1, C2 and C3 with the die at h/2 (every region).
  - V8 graded on C2 (2026-11-26): 97.1% of the edges have r_e / 1.281 in [0.5, 1.5]
    (the gate is 90%).
  - V26 on C1–C9 at h = 0.1 (2026-11-26): the same SHA-256 per case over 3 fresh
    processes and 2 runs in one process, on Python 3.12.13 and 3.15.0b4 with the same
    wheel. Pull requests run it without C3, whose mesh has about 1.27 million
    tetrahedra (513 s and 2.1 GiB on one core); main pushes run it in full on both
    Pythons ([meshloom V26 jobs](../../development.md#what-ci-runs)).
  - V27 on C1 at three sizes and C3 at two: scaled by 2⁻²⁰ and 2¹⁰, the mesh is the
    same and its nodes are the scaled nodes, bit for bit.
  - V28 on C2, C3 and C5 at two sizes each, from micrometres to 1e6 m: V1–V5 hold,
    and the volume fractions and tetrahedron counts are within the gates.
  - V14's graded 1M-tetrahedron cube (benchmark): V8's graded size times 0.130 gives
    1,005,634 tetrahedra at 0.77 GiB peak RSS, **within** ≤ 1 GiB, in a median of 131 s
    (5 fresh processes, one thread), which **fails** ≤ 60 s (2026-11-27; 255 s and
    2.12 GiB on 2026-11-26, before the shape memo was removed). On 2026-12-21 (main `0250f06ee`, the
    [acceptance record](acceptance.md)): 1,005,617 tetrahedra, median 109.7 s, 0.81 GiB; on main `42233693`, median 112.1 s.
  - V6: sphere volume slope 1.87, e(0.05) = 1.15e-3.
  - V5 on C1, C4, C5 and C11 (at most 2.5e-16).
  - V21 at the plan's CI sizes on C2 (L2 slope 2.08, H1 1.05) and on C1 (L2 2.06).
  - V23, and the V32 refinement ladder of the unstructured cavity (first-cluster errors
    0.0130, 0.0027, 0.0005).
  - V7 on C2, C3 and C9.
  - V24 on C11 at the sizes of the amendment of 2026-11-21, {0.1, 0.05, 0.025}:
    capacitance errors 1.05e-2, 2.07e-3 and 4.95e-4, slope 2.20. V5 holds on its three
    spheres. At h = 0.025 the mesh has 1,078,489 tetrahedra and took 17 minutes and
    0.8 GiB to make; conjugate gradients to a relative residual of 1e-12 took 18 s.
  - V25 (report): the PEC sphere cavity on C1 has k² errors of 9.27e-3, 2.64e-3 and
    6.73e-4 for TM11 (order 1.89) and 3.32e-3, 1.03e-3 and 2.82e-4 for TE11 (order 1.78)
    at h = 0.2, 0.1 and 0.05: monotone, order ≥ 1.5 and finest < 2e-2, as the plan
    expects.

  `ALPHA` (1.0) and the boundary's subfacet size (0.68 `alpha·h`) were chosen on V8's C2
  and C3 rows, so V8 does not check them independently. The curved surface edge
  (`SURFACE_EDGE` = 1) was set before V8 on C1 was measured.
- **Caps are not all removed.** Cap removal takes the star of one point over the
  ring of the cap's interior edge or that ring and one layer around it; when neither
  has a valid star that raises the worst shape, the cap stays. On a nearly flat
  100,000-triangle readiness terrain (ratio 2, 2026-12-01) the tetrahedra below 1° go
  from 30 to 15 and the smallest dihedral angle from 0.011° to 0.79°; in a box around
  the same terrain, from 27 to 19 and from 0.0015° to 0.51°. The tetrahedra left below
  1° there are mostly not caps (one or no face on the boundary).
- **A mesh depends on how the input is numbered.** The same arrays give the same mesh,
  bit for bit (V26). The same points and facets numbered differently can give a
  different mesh, equally valid: cospherical ties in the Delaunay tetrahedralization
  are broken by point index, and what follows builds on that tetrahedralization.
  Segment recovery orders each round's split points by coordinates, not by number; on
  the readiness needle and fan inputs the C14 loader's numbering then gives the same
  mesh as the generator's (other stages were not checked for it). Counts taken on the mesh, such as V3
  bound failures on needle facets, can then differ. On synthetic surfaces of 5,000
  triangles (2026-11-28), the generator's numbering, the C14 loader's numbering (in
  order of first reference) and a random one gave 16,280, 16,308 and 20,325
  tetrahedra for a needle surface, and 12,067, 12,463 and 17,018 for a coplanar one.
  Compare results on the same arrays: C14 measures the loader's canonical arrays, so a
  quick check against a C14 number has to use them too.
- **Thin parts of the input.** meshloom has no merge tolerance: it meshes the doubles as
  given, so two points a rounding apart are two points and refinement resolves the
  distance between them. Two input edges of one facet that share no end point and lie d
  apart over a length L need about L/(2d) points there; when that is above the point
  cap, refinement ends with `RefineError` naming the facet before it starts. The
  check is an empirical estimate, not a proven lower bound (points of the two edges
  exactly opposite each other could need fewer); if it refuses an input that should
  mesh, a larger `max_points` raises the threshold with the cap. Every measured case
  needed more: on two boxes side by side and
  face to face with gaps of 1e-5 and 1e-6 of the 14.4 mm diagonal at h = 0.8 mm
  (2026-11-28), refinement without the check reached caps of 0.9, 1.1 and 2 times the
  estimate in all 12 runs, and at twice the estimate its segment points alone were about
  twice the estimate. What meshes within a cap is far coarser than a rounding: at a gap
  of 1e-5 of the diagonal (144 nm) the boxes side by side meshed with 156,708 nodes and
  face to face reached the cap of 600,000 points, so a caller that merges nearby points
  should merge at that scale, not at 1e-8.
- **Corners at very small input angles.** Where input segments meet at well under a degree
  (a terrain wall meeting thin rows at 0.57 and 0.67 degrees), the small-angle rules do not
  always stop refinement: the concentric shells halve towards the corner. They used to go
  on until points met in doubles, and refinement failed ("subfacet … is degenerate in
  doubles", naming the vertex). Since the size floor they stop at 10⁻⁹ of the diagonal
  instead and the mesh is returned: the 0.574-degree corner of the defect tests meshes
  valid in 14 s, 76,323 tetrahedra, smallest dihedral angle 0.574 degrees (the input's),
  41 splits stopped at the floor. Near such a vertex the mesh keeps tetrahedra down to the
  floor (a geometry-engine prism set with facets meeting at 6.58 degrees keeps 7,497 within
  1 µm of one vertex). Widening the angles or putting the segments in one facet avoids
  them. Where the points do not
  meet but splitting goes on (three inputs measured ran past 600 s), refinement counts the
  points it places within 10⁻⁶ × the largest absolute input coordinate of each vertex where
  two input segments meet below 60 degrees. Once one vertex holds more than 50,000, it ends
  with `RefineError` ("refinement: the input's small angle at vertex … (its segments meet
  at … degrees at the least) cannot be refined: more than 50000 points were split towards
  that vertex …"), which names the vertex and the smallest angle between its segments. The
  three inputs were refused after 60 to 90 s. The inputs measured that mesh
  (2026-12-04) put at most 1,846 points there and give the same meshes as before.
- **Thin gaps between facets.** Two parts of the input a gap d apart with no facet joining
  them are checked the same way, before refinement, where no small-angle rule applies:
  two facets whose planes are parallel in doubles and share no point (about
  2 A / (5.2 d²) points over their overlap A), and an input edge that does not touch a
  facet F while its facets meet F's plane at 60 degrees or more (about 7.6 L / d over the
  length L near F, assuming a mesh graded with slope 1 away from the edge). Parts of an
  estimate below 1 % of the cap (at least 1000) are not counted. When the rest exceeds
  the cap, refinement ends with `RefineError` ("thin gap: …") naming the two facets, or
  the edge and the facet, the gap and the estimate. It is an empirical estimate, not a
  proven lower bound; `max_points` raises the threshold. Measured without the check
  (2026-11-29, h = 0.25 on inputs about 3 units across): boxes in a box, free concentric
  shells and wedges over a slab needed 1.4 to 4.3 times the estimate, and with the cap set
  just below the estimate every run reached it. Near the cap the estimate is low enough
  to let some inputs refine to the cap point by point (a gap of 1e-3 of the diagonal
  between parallel faces, say). Studio's test of cancelling a long mesh job
  (`slow_patch` in `tests/simcase/test_studio_mesh3d_process.py`) relies on one such
  input; a check that refuses it needs a new long-running input for that test. Facets that meet below 60 degrees (a sphere near a face,
  a flat wedge) are left to the small-angle rule and meshed at every gap measured, down
  to 1e-10. Locked facets are not checked, nor gaps within one plane (two facets in the
  same plane, or an edge lying in a facet's plane, decided exactly).
- **Thin strips across facets.** A strip of facets that share points between two input
  edges a distance D apart (the thin columns of a triangulated terrain, the side of a
  cylinder of many thin rectangles) is checked from the input alone, before boundary
  recovery: an input edge of length L with a partner edge two steps away in the edge
  graph, no common end point and no common facet (two edges of one facet are the thin
  parts above), running along all of it (both ends and the middle within D) needs about
  L / (2D) - 1 points, as for thin parts of one facet. The sum counts
  points on input edges only (none on facets or inside), skips vertices of more than 64
  edges and locked facets, and so is a lower estimate. When it exceeds the cap (the given
  `max_points`; with a size, the cap above computed from the input alone, with V the volume
  of the points' bounding box and n₀ the input points; else 5,000,000), meshing ends at once with
  `RefineError` ("thin strips: …") naming the edge with the largest term, its partner,
  their distance and the estimate; before, refinement ran for hours on such inputs. A
  strip within the cap is meshed as before (slowly where it is thin: a terrain 1 unit wide
  with columns down to 3e-6 wide is not refused and does not finish in 20 minutes).
- Curved surfaces are limited
  to the builder's primitives, sampled once, uniformly, at h, with no refinement on
  them: a small curved feature needs a small h around it (its region's size, or
  `h_field`).
  The unit cube as one region (`c2` in `tests/meshloom/test_refine.py`: 8 corners, 6 square
  facets) meshed with `mesh_plc(points, facets, h=0.03)` and no `ratio` has 186,986 tetrahedra
  and 36,978 nodes (the same with the kernels of main f3af49fd and 0514fce8). On one
  thread it took 23.0 s and 23.8 s on 2026-12-01, on a cloud container with an
  Intel Xeon at 2.30 GHz: an observation of one machine, which varies with the machine and its
  load. Without `h` or `ratio`, `mesh_plc` returns the boundary-conforming mesh of the
  input and recovery points (and the few points repair adds) only. A
  tetrahedron that rounding to doubles makes flat or inverted and that repair cannot fix
  raises `RoundingError`. Near-coplanar facets meeting at a segment are the hard case: in
  a seeded test of rotated prisms with points within 1e-13 of a facet, 42 of 60 inputs
  mesh and 18 raise `RoundingError` (before this repair: 18 and 42); every mesh returned
  passes V1–V4. Until 2026-11-11 the repair never ran inside `mesh_plc` (it was given a
  label per tetrahedron, which forbade every flip) and its edge removal could orient a
  fan inconsistently; both are fixed. A cavity without a constrained Delaunay filling
  (none so far in the tests) is an error, not yet repaired with extra points. The
  gift-wrapping fallback takes time quadratic in the cavity size; the Delaunay path
  filled every cavity side in the tests (a cavity of 25,979 tetrahedra in 0.26 s).
- **Closed triangle surfaces (STL-like inputs) are experimental**: the import gate (V20
  on C14) was not evaluated at M4, which covers builder inputs only, and is taken again at M8. A closed triangle surface given as one
  facet per triangle meshes, small angles between its triangles included. Its quality is not guaranteed, and it
  can be slow. Every triangle edge is then a segment.
  - Inside an input angle too small for any triangle to meet the quality bound
    (19.5° for subfacets, 20.9° for tetrahedra at the default bound 1.4), refinement
    leaves skinny elements instead of splitting them.
  - Where a segment leaves a facet at less than 60° to its plane, the facet and the
    segment do not split each other.
  - Polygon facets and locked facets are not affected by these rules.
  - Measured 2026-11-24 (median of 3 runs, Linux) on 55 inputs, each mesh checked
    exactly:
    - meshloom's own boundaries of C1–C7 at the plan's three sizes;
    - the unit cube from its triangles;
    - 30 synthetic small-angle surfaces: fans and needle triangles down to 0.01°,
      a vertex 1e-8 of the diagonal from a non-incident edge, folds 0.001° from flat,
      and wedges down to 3°.
  - All 55 mesh validly:
    - every input vertex is kept, bit for bit;
    - each boundary face lies in one input triangle;
    - the triangles are tiled to the rounding bound;
    - the volume matches to 1e-12.
  - All but one take at most twice as long as the same case from its builder or polygon
    input (for the cube: twice its six-polygon time, plus 1 s). The synthetic surfaces
    take under 9 s.
  - C3 at h = 0.8 takes 24 s, against 5.9 s:
    - its surface edges are shorter than h;
    - points placed next to them split them again and again;
    - the result is 32,011 tetrahedra, against 4,848.
  - Quality is reported, not guaranteed. 5 of the 15 rows with a V10 gate reach it: C4
    at all three sizes, and C5 and C6 at h = 0.24. The others have smallest dihedral
    angles of 12.5–17.2°, or a mean q below the gate.
  - No tetrahedron is well shaped next to a small input angle. Wedges of 10° and 3°,
    thinner than h, keep tetrahedra of 0.7–7.0° more than h from their edge.
  - Through `builder.triangle_surface` (measured 2026-11-24 before the rules above, median
    of 3 runs), 18 of 21
    mesh and pass the same volume and area checks. On C2–C6 they take 0.82–1.11 times as
    long as from the builder or polygon input. 13 of the 15 rows with a V10 gate reach it.
    The two that miss are C2 at h = 0.06 (smallest dihedral angle 13.5°) and C5 at
    h = 0.12 (mean q 0.811, against 0.8185). C1, a sphere, has no coplanar triangles and is
    unchanged. C7's slanted face is not exactly planar in doubles, so its triangles stay,
    and all three sizes ran past 10 minutes. With the rules, C7 meshes at all three sizes
    and passes the volume and area checks: 7.7 s, 33 s and 182 s at h = 0.06, 0.03 and
    0.015 (one run each, 2026-11-24). The other rows were not measured again. The cube
    from its triangles takes 0.07–3.6 s, and as six polygons 0.06–3.6 s.
  - Locking those triangles (`locked_facets`) keeps them exactly. Recovery puts points on
    them, and each such point is then moved into the domain: the fans of facet triangles
    around it are triangulated again without it, and the space around it is refilled
    from a new point inside (exact `orient3d` > 0 for every new tetrahedron), or the
    point is collapsed onto a neighbour on its segment. A new point nearer than 1e-6 of the
    local spacing has not left the surface, and the tetrahedra on it are flat: a larger
    space, the collapse and the other points' moves are tried first. A point that still finds no
    place gets a cavity of its own: only the tetrahedra behind faces it does not see are
    opened. The method follows the papers
    that relocate boundary Steiner points into the interior (Si and Gärtner 2011).
    C1–C6 mesh at all sizes with every boundary and interface face an input triangle.
    On C7, the 15° wedge, it fails at all three sizes with `RecoveryError`: 18–38 points
    near the wedge's edges cannot move. There, the space a new point would have to lie
    in is thinner than double resolution.
- The PLC check takes candidate pairs from a uniform grid (cells about the median edge
  extent; each segment and triangle listed in the cells its pieces meet) and checks
  pairs that share a vertex in that vertex's star (a planar fan by the angular order
  of its rays), so its time grows about linearly with the facet count on the
  synthetic surfaces of `tests/meshloom/cdt_inputs.py`; an invalid input is reported
  with the first failing pair of the full bounding-box sweep, as before. Facet
  triangulations walk their triangle adjacency. Neither is tuned further yet.
- The kernel refuses fewer than four affinely independent points and
  coordinates outside 0 or [2⁻¹²⁰, 2¹²⁰] in magnitude. It runs on one thread unless
  `threads` asks for more, and then only refinement's flip passes and smoothing run in
  parallel.
- No musllinux, 32-bit or free-threaded CPython wheels.
