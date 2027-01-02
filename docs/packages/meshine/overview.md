# meshine — a small quality triangle mesher for multi-material planar domains

**English** | [한국어](../../locales/ko/pages/packages/meshine/overview.md)

[English / 한국어 documentation and translation status](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

Constrained Delaunay refinement (Ruppert's algorithm) written in Python on top
of scipy's Delaunay. Describe a cross-section as named material regions —
polygons and circles that tile the domain, holes allowed — and get back a
conforming triangle mesh with a guaranteed minimum angle, per-region size
control, one region id per triangle, and boundary edges grouped by name.

Depends on numpy and scipy only. No external mesher, no GPL code.

```python
from meshine import Domain, Circle, generate, box_sides, rectangle

d = Domain(size=0.3)
d.add_region("core", rectangle(-1, 0, 1, 0.5), size=0.05)
d.add_region("clad", [(-3, -2), (3, -2), (3, 0.5), (1, 0.5), (1, 0), (-1, 0), (-1, 0.5), (-3, 0.5)])
d.add_region("clad", rectangle(-3, 0.5, 3, 2))
mesh = generate(d, box_sides(-3, 3, -2, 2), min_angle=28)

mesh.nodes            # (N, 2)
mesh.triangles        # (T, 3) counter-clockwise
mesh.regions          # (T,) index into mesh.region_names == ["core", "clad"]
mesh.boundary_edges   # {"left": (E, 2), "right": ..., "top": ..., "bottom": ...}
mesh.interfaces       # {("clad", "core"): (E, 2)}  edges between materials
mesh.boundary_curves  # {name: ((cx, cy), radius)} for names wholly on one Circle; {} here
mesh.min_angle(), mesh.quality(), mesh.region_area("core")
```

Shared edges and T-junctions between regions are resolved automatically.
Where regions overlap, the one added first keeps the ground, so add a chip before the board under it.
`generate` warns when a region is covered completely and gets no triangle.
Circles are exact: nodes the refinement inserts on a circular boundary are
projected onto the true circle, so a fiber core really is round.
A `Circle`'s vertices and the points projected onto it are the same bits on every
platform. Their sines, cosines and distances come from integer arithmetic rounded once,
correctly, to binary64, not from the platform's `sin`, `cos` and `hypot`, which differ in
the last bit between C libraries. The sine and cosine reduce the angle to [-pi/4, pi/4]
and sum their Taylor series in fixed point with 2^-192 units, to below degree 55, where
the next term is under 2^-192. Truncation of the angle, of pi/2, of each term and of the
series' tail stays under 60 + |q| units in all (q the multiple of pi/2 removed), below
2^-185 for angles under 100. The one rounding to binary64 is therefore correct, unless the
exact value lies within that bound of a halfway point between two doubles. No
floating-point operation is involved, so fused multiply-add and extended precision play
no part. On Windows, `sin` of the vertex angle nearest pi/4 was
one ulp above Linux's, and a 32-gon hole was then meshed differently. The vertices stay at
the angles of `np.linspace(0, 2*pi, n, endpoint=False)`. On Linux x86-64 (glibc) they are
the ones `np.cos` and `np.sin` gave for every n up to 38 and for 64 and 128. For some
other n, and for about 0.6 % of projections, glibc's result was not correctly rounded and
differs by one ulp.
`boundary_curves` records, as metadata, the circle of each boundary name all of
whose edges lie on one `Circle`. A name that also has a straight side, or edges on
a second circle, is left out. The nodes and triangles do not depend on it.
`galerkin.from_mesher` carries it into `Mesh.boundary_curves`, which galerkin's
curved P2 electrostatics reads with `curved_edges="from-mesh"`.

The mesher is never told what a length is, and there is no absolute length
constant anywhere in the package. Point merging and boundary classification are
a dimensionless fraction of the domain's own bounding-box diagonal, and the
degeneracy test compares a triangle's area to its own edge lengths, so the same
cross-section meshes to the same geometry whether it is written in micrometres
or in kilometres. Triangle counts legally differ a little between scales,
because refinement rounds differently; region areas, the angle bound and the
boundary names do not.

```python
from meshine import shapes
d, namer = shapes.rib_waveguide(slab_thickness=0.3, size_core=0.1, size_far=0.5)   # Hadley 2002
mesh = generate(d, namer, size_fn=shapes.size_graded(0.1, 0.5, dist_max=3.0, center=(0, 0.5)))
mesh = generate(shapes.circular_fiber(core_radius=4.0, domain_radius=20.0, size_core=0.4))

d = Domain(size=0.3)                                  # PEC cylinder in a circular air domain
d.add_region("air", Circle((0, 0), 4.0), holes=[Circle((0, 0), 1.0)])
mesh = generate(d, lambda mid: "pec" if abs(complex(*mid)) < 2 else "abc")
```

## Corner-graded sizes

A conductor edge or a re-entrant corner makes the field singular: near a
zero-thickness strip edge the potential behaves as `r^(1/2)`, and near a
right-angled exterior corner as `r^(2/3)`. On uniform meshes this limits even
quadratic elements to about first order in `h`. `shapes.corner_graded` returns a
size function graded algebraically toward such points, which restores the smooth
order:

```python
size_fn = shapes.corner_graded(h, [(-w/2, y), (w/2, y)], length=b, alpha=0.5, order=2, domain=d)
mesh = generate(d, "wall", size_fn=size_fn)
```

The size is `h (d/length)^mu`, with `mu = 1 - alpha/order` and `d` the distance to
the nearest corner. `alpha` is the singular exponent: one value, or one per corner.
The size is capped at `h` and floored where it equals the distance; pass `floor=`
to choose another floor. The returned function carries `.size` and `.floor`. With `domain=`, the floor is at least 1e-6 of the domain's
extent (`QHULL_SAFE_FRACTION`), the triangulation's limit (see Limits). Without
corners the function is `h` everywhere and gives the uniform mesh.

Use it with galerkin's quadratic elements (`element_order=2`). On PCB line cross-sections,
[the P1 against P2 study](../../../benchmarks/line_sections_p1_p2.md)
found that uniform meshes hold P1 and P2 alike to about first order. Graded P2
recovers order 4 in `h` and reaches 0.01 % in Z0 in about 2 s, against an
extrapolated 20 to 30 s for graded P1. Graded meshes are what P2 needs; P1 gains
less from them, about 0.9 per unknown. In `tests/meshine/test_corner_graded.py` the
measured edge lengths fall with distance at slope 0.753 for `mu = 0.75` and 0.538
for `mu = 0.5`.

## How it works

Each round: triangulate all points (Qhull); split any input segment that is
missing from the triangulation or whose diametral circle contains another
vertex; then, for triangles inside the domain that are too thin (angle below
`min_angle`) or too big (circumradius above `size_factor * h`), insert their
circumcenters — unless a circumcenter would encroach a segment, in which case
that segment is split instead. Repeat until nothing is bad. This is Ruppert's
rule set; it terminates with the requested angle bound for reasonable input
(right-angled geometries up to about 30°). Input segments that meet at less
than 60° fall outside its termination argument; see
[small input angles](#small-input-angles). A final Laplacian pass moves
interior nodes only where no incident triangle gets worse and the mesh stays
conforming Delaunay. The result is a conforming Delaunay triangulation, with or
without smoothing: every interior edge's two opposite angles sum to at most 180°,
and every boundary or region-interface edge faces an angle of at most 90°, both up
to a relative 1e-12 of the cotangents (rounding), and within the rounding of Qhull's
own triangulation: with nearly cocircular points, or features below
`QHULL_SAFE_FRACTION`, the unsmoothed triangulation can already break it, and the
smoothing then makes no such edge worse. Box-method (finite-volume)
schemes such as `galerkin.semiconductor` need this; a smoothing move that would
break it is rejected, and smoothing never changes the node or triangle counts or
the connectivity.

Points are inserted in batches with a separation filter and the point set is
re-triangulated each round, so the refinement code stays about 430 lines. A
10k-triangle rib cross-section takes about a second. Whether a segment is in the
triangulation and which triangles touch across an edge are read from Qhull's own
adjacency, and the last round, where nothing is bad, gives the final triangles
without triangulating again.

The separation filter considers larger circumradii first. By default
(`candidate_order="stable"`) candidates with equal radii keep their input order,
so the mesh does not depend on the SIMD level of the CPU; SIPI asked for this mode
explicitly before it became the default. `candidate_order="legacy"`, the default
until then, orders them with NumPy's quicksort, and that order follows the SIMD
level NumPy sorts with: candidates with equal radii come out in a different order
with AVX-512, with AVX2 only and with neither, and on native and WebAssembly
NumPy builds. With legacy, one 7,000-node domain meshed to 7,169, 7,166 and 7,167
nodes on the same machine in those three cases, the last one bit for bit the
Pyodide mesh (to see it, run with
`NPY_DISABLE_CPU_FEATURES="X86_V4 AVX512_ICL AVX512_SPR"`, then with `X86_V3`
added). Over the package's tests (measured 2026-12-12, Linux x86-64), 615 of the
734 tests that meshed with legacy had tied candidates whose order changed the
points accepted; with stable, the meshes of all 812 tests that call `generate`
were bit for bit the same at the three SIMD levels, and meshing took 2 % longer
in total. Stable ordering does not guarantee identical meshes across all Qhull
versions, floating-point platforms or geometrically equivalent input orderings.
Pass `candidate_order="legacy"` to reproduce a mesh that an earlier version made
by default, on a CPU with the same SIMD level; stable changes the meshes with
tied candidates. simcase passes `"stable"` for its 2D meshes as well
(`simcase.mesh_limits.MESH_ORDER`; region meshes, mode cross-sections and 3D heat
footprint plates). It passed `"legacy"` until its registered checks were measured again
on stable meshes. Other values are rejected with `ValueError`.

With `candidate_order="canonical"`, refinement puts each Qhull triangulation
in a fixed triangle order. It tests uncertain interior diagonals using exact
integer arithmetic on the input binary64 coordinates. For four exactly
cocircular vertices it chooses the diagonal with the smaller pair of node
indices. This costs additional time and can change the final mesh. Compare
results using the same option and input vertex order on both platforms.

## Paired sides

`generate(domain, names, periodic=[("left", "right"), ("bottom", "top")])` gives the two sides of each pair the same
nodes, one side's moved onto the other's, as a periodic cell needs. A pair is two boundary names, as `boundary_names`
gives them. Along a side parallel to an axis the coordinates are equal doubles; on a slanted side they agree to rounding.

- **How.** A vertex that only one side has is put on the other first. After that each split of a side splits its partner
  in the same round, at the moved point. Smoothing moves no boundary node, so the sides match at the end.
- **What fits.** Both sides are straight, unbroken, parallel and of equal length, and each is in one pair. Anything else
  is a `MeshInputError` naming the sides, before the first round. `None`, the default, gives the same mesh as before the
  option existed.
- **It does not compare regions.** A region that touches one side only is meshed, and its outline is put on the other
  side as nodes. Whether the material may change there is for the caller to judge.
- **Vertices closer than 3e-8 of the domain's diagonal** along the side are taken as one, at the first side's place.
- **Small angles.** The [rules below](#small-input-angles) treat a vertex and its image together. Like the plain
  mesher, this is measured to finish, not proved.

Registered before the implementation (2026-12-23), on 64 cells of simcase's homogenization documents (18 of them do not
pair by themselves) and 200 generated ones, whose seed was fixed before any was meshed:

| Check | Threshold | Measured |
| --- | --- | --- |
| all finish and pair; difference between partners | 0 | 264 of 264; 0 |
| smallest angle | 28°, or that of the mesh without pairs | 28.004° |
| triangles, against the mesh without pairs | ≤ 1.5 times | at most 1.11, median 1.002 |
| areas of straight regions; nodes on their circle | ≤ 1e-12 | 3.5e-16; 7e-16 |
| time, against the mesh without pairs, four cells at size 0.01 | ≤ 2 times | 0.81 to 0.99 |

After those results, 480 inputs with corners below 60° on both sides were tried. The first version did not finish 14 of
the first 120; the two causes were corrected, and all 480 finish. There the paired mesh had up to 2.85 times the
triangles of the plain one, because the small elements at a sharp corner are repeated on the opposite side. That is a
measurement, not a bound: the independent review met 3.56 times.

## Small input angles

Ruppert's termination argument needs every angle between two input segments to
be at least 60°. Below that, two kinds of corner never finish on their own:

- An *acute* corner opens into a region at less than `min_angle`. The triangle
  that fills it always has the input angle, so it is always bad, and splitting
  it only moves the problem closer to the apex.
- In a *halving-incompatible* corner, the vertex on each side encroaches the
  first piece of the other side: their length ratio is not within 1/cos(angle)
  of a power of two, and midpoint splits never change that, so the two sides
  split each other forever. A corner that opens into a hole or out of the
  domain does this too.

A vertex with such a corner is *treated*, and only treated vertices take the
two rules below. The compatibility test uses the first pieces that rule 1 leaves:
where the far end of a side is treated, the lattice vertex it puts on that side
shortens the piece, and a corner that was compatible on the input lengths can
become incompatible. The test therefore repeats until it treats no further
vertex. Where the sides are straight, plain refinement does not finish an
input with a treated vertex (argued above), so an input that meshed before gives
the same mesh, node for node. That was checked on the ten shipped simcase examples
meshine meshes, on the 104 meshes and 5 error messages of the earlier meshine,
simcase and galerkin tests, and on 83 other inputs that meshed before, 54 of
them crossing angles. A corner with a side on a meshine `Circle` is the
exception; see [Limits](#limits).

1. **One halving lattice per treated vertex.** `unit` is the length of the
   shortest side of a sharp corner (below 60°) at the vertex. Before the first
   round, each such side gets one vertex at the largest `unit · 2^k` below half
   its length. A later split of a piece that touches the vertex lands on the
   `unit · 2^k` nearest its midpoint, a shell concentric with the vertex, and is
   projected onto the circle where the side is curved. The pieces next to the
   vertex stay equal, so neither encroaches the other.
2. **Acute corners keep their angle.** A triangle's angle at the apex is not
   tested when the triangle lies inside the corner; its other angles and its
   size still are. A triangle that is bad only by its angle is left as it is
   when its circumcenter encroaches a piece at the apex and splitting that piece
   would put two vertices closer together than the triangle's own shortest edge
   (Shewchuk's terminator). Refinement then ends through the normal "nothing
   bad" exit.

The triangle in a corner below `min_angle` keeps the input angle, the other
triangles below `min_angle` stay next to the apex, and the bound holds
everywhere else. How far they reach is measured, not proved. In units of the
longest subsegment at the apex, the farthest was 1.43, for two wedges at one
apex with region sizes 0.01 and 0.5; a triangle with corners of 2° and 17°
reached 1.33, and every other input of the tests below at most 1.26. Wedges of
0.1° to 20°, a 64-gon and default (n = 32) meshine `Circle`s that touch a side
or each other, and simcase's 128-gon heater crossing a side at every odd angle
from 1° to 89° each mesh in at most about 2 s; coarser `Circle`s can fail (see
[Limits](#limits)).

## Safeguards

These apply to every input:

- `max_points` is a hard cap. `generate` raises before an insertion would pass
  it, in every round; the segment-splitting rounds used to go unchecked. The
  input domain as built is checked too, before the corner analysis, the lattice
  splits and the first triangulation, so an input with more points is refused
  before any refinement work; building the domain, which tests every input
  edge against every vertex (see Limits), still comes first. The error is `MeshSizeLimitError`,
  a `MeshingError` (and so a `RuntimeError`) exported by `meshine`; its message
  starts with `more than <max_points> points`.
- A region too narrow for `max_points` is refused in the first round. The triangles of
  a region w wide have no altitude above w, so with no angle below `min_angle` each covers at most
  w² cot(`min_angle`), and the region's area gives the least number of points that fill it. When that is
  over `max_points`, `generate` raises `MeshSizeLimitError` naming the region, its width and that
  number. Before, such a region filled the cap round by round: a 5000 x 0.001 slab under a cap of
  50,000 went up to 32,770 points on two nearly touching rows, which Qhull triangulates in a time that
  grows at least as their square, 40 s in all on one machine and 0.1 s now. On 600 thin shapes meshed
  without a cap, each had at least 3.8 times the points the bound asks for. The bound is not asked with an
  acute corner or for a region with a side on a `Circle`, where it does not hold. It replaces only the cap's own
  error: where refinement could end otherwise, the input is refined as before and keeps its error. That is so
  with a `max_rounds` below about twice the doublings that fill the cap, and where the region, an input
  side or the spacing of the points is below 1e-7 of the largest distance from the origin (1e-6 unless
  all its sides are parallel to an axis), where the triangulation stops separating points. Every input that
  meshed gives the same mesh.
- A boundary point the triangulation cannot resolve is refused at once. Qhull
  leaves a point out when two boundaries come closer than double precision
  separates at the domain's extent: a vertex a hair off another edge, a sliver
  edge, or the two sides of a sharp corner with a curved side that kept
  splitting each other toward the apex (see [Limits](#limits)). A segment
  through that point can never be recovered, so
  `generate` raises a `MeshingError` (a `RuntimeError`) that names the point and
  the distance, instead of splitting the segment forever.
- An input edge shorter than `SNAP_EPS` (3e-8 of the domain diagonal, below
  the shortest edge the earlier meshine meshed, 4.5e-8) is dropped where that
  is safe. When one end vertex has exactly two segments with the same owners
  and the same curve, the vertex is removed and the two segments become one,
  which moves the boundary by less than the edge's length. The end where the
  boundary bends less is tried first, so a corner next to a collinear vertex
  stays, and a vertex whose removal would change a boundary name (a corner of
  `box_sides`) is kept. Polygon clipping leaves such edges where a cut passes
  within a rounding error of a vertex. `Domain(snap_eps=0)` turns the drop off.
- The encroachment, corner and terminator queries are local. Each segment asks
  a tree of the candidate circumcenters for those within its own half-length.
  Before, every candidate asked for every segment midpoint within the
  half-length of the longest segment, and next to one long segment that is
  nearly every pair. The probes that tell whether a sharp corner opens into a
  region go through one point-in-polygon pass per region, not one per corner.
  Shewchuk's terminator asks a tree of the skinny triangles' circumcenters,
  once per first piece at an acute corner with that piece's own half-length,
  instead of comparing every triangle with every piece in one array. The strict
  tests and the meshes are unchanged. Measured on Linux as time and peak memory
  of the process (about 70 MB of it the interpreter and imports), times as the
  range of six runs, each run ending with the `max_points` error before and
  after:
  - a strip 0.005 wide with mesh size 0.01 in a 40 x 20 box of size 1000,
    `max_points=10003`: 2.6 to 5.3 s and 1.04 GB before, 0.4 to 0.7 s and 91 MB
    now. Its largest query returned 8,298,339 pairs and returns 8,192;
  - a 511-point sawtooth with 10° tips, `min_angle=33`, `max_points=10201`: 4.8
    to 6.0 s and 440 MB before, 1.4 to 2.0 s and 94 MB now. Its 507 corner
    probes took about 2 s and take under 0.04 s;
  - the same sawtooth crossed by 60 rectangles 0.03 wide: 9.5 to 11 s and 1.47
    GB before, 1.2 to 1.4 s and 92 MB now. The terminator compared 7167
    triangles with 1204 pieces in one array;
  - a film 1e-7 thick across a 30 x 10 box, `max_points=10201`: 0.9 to 1.0 s
    and 332 MB before, 0.4 to 0.5 s and 89 MB now.

  `tests/meshine/test_refine_cost.py` builds these inputs, bounds the query
  sizes, and checks the queries against a brute force and the corners and
  meshes against the old implementations.

## Errors

A refusal that explains why an input cannot be meshed has a public class, with
the builtin base it always had, so code that catches `RuntimeError` or
`ValueError` keeps working; the messages are the ones above:

- `meshine.MeshingError`, a `RuntimeError`: meshing cannot finish. Refinement
  that has not finished in `max_rounds` rounds, a boundary point the
  triangulation cannot resolve, and `MeshSizeLimitError`, the point cap.
- `meshine.MeshInputError`, a `ValueError`: `Domain.build` or `generate`
  refuses the domain's geometry. A loop with fewer than 3 vertices, a domain
  without regions or without extent, a zero-length edge, a segment shared by
  more than two regions, and an empty mesh (degenerate triangles, or regions
  that enclose no area).

Argument checks stay plain `ValueError`, or `TypeError` for text, and are made
where the argument is given. A number is a Python or NumPy integer or float;
booleans, complex numbers, arrays, `None`, NaN, infinities and values out of range
raise `ValueError` naming the function, the argument and its range:

| Where | Argument | Accepted |
| --- | --- | --- |
| `Circle` | `center` | two finite real coordinates |
| `Circle` | `radius` | finite, `> 0` |
| `Circle` | `n` | an integer `>= 8` |
| `rectangle` | `xmin`, `ymin`, `xmax`, `ymax` | finite, `xmin != xmax`, `ymin != ymax` |
| `Domain` | `size` | finite, `> 0` |
| `Domain` | `merge_eps`, `snap_eps` | finite, `>= 0` |
| `Domain` | `param_eps` | `0 <= param_eps < 0.5` |
| `Domain.add_region` | vertex coordinates | finite real numbers |
| `Domain.add_region` | `size` | `None`, or finite and `> 0` |
| `generate` | `min_angle` | `0 <= min_angle < 34` |
| `generate` | `size_factor` | finite, `> 0` |
| `generate` | `max_rounds`, `max_points` | an integer `>= 1` |
| `generate` | `smooth` | an integer `>= 0` |
| `generate` | `periodic` | `None`, or pairs of different boundary names |

`min_angle` of 34 or more keeps its message, and an unknown `candidate_order` its
own. A loop with fewer than 3 vertices or not of 2 coordinates is still the
domain's geometry, refused by `Domain.build` with `MeshInputError`.

Before these checks, a NaN or infinite `Circle` radius or centre, a NaN `rectangle`
bound or vertex, and a `None` vertex all ended in "the input has no extent", about
a domain that has one; `Circle` truncated `n=8.7` to 8; text vertices such as `"1"`
were read as numbers and meshed. A NaN or infinite `size` (of the domain or a
region) or `size_factor` meshed the input vertices alone, and zero or a negative one
ran to the point cap; a NaN or infinite `max_points` lifted the cap. A `param_eps`
of 0.5 or more or NaN, or a NaN or negative `merge_eps`, left a T-junction unsplit
and `generate` failed on a boundary point the triangulation cannot resolve; a
negative `param_eps` put collinear points beyond a segment's ends into it.
`rectangle` keeps swapped bounds: they are the same rectangle traversed clockwise,
and meshine meshes it the same way. Every valid input meshes as before: the meshes
of the simcase examples that meshine meshes and of representative domains (rib,
fiber, T-junction, acute corner, holes, float32 input) are the same node for node.

`generate`'s `size_fn` is `None` or a callable, checked before the domain is built.
Each round calls it with the x and y arrays of the triangle centroids, shape `(n,)`,
and it returns one size per centroid, shape `(n,)`, or one number for all of them.
The sizes are integers or floats with `0 < size < inf`. Another value as `size_fn`,
another shape, booleans, complex numbers, `None` or object values, NaN, zero,
negative sizes and infinities raise `ValueError`, and text `TypeError`, naming
`size_fn`, the first centroid that received a bad size and the value there. An
infinite size is refused too: no size function in this repository returns one to
mean "no limit" (simcase's distance gradings start from infinity and take the minimum
with each finite entry), and the region's size already is that limit. Before this
check, a number or text as `size_fn` raised Python's "not callable" from inside the
first round; NaN sizes, or a function that returned `None`, gave no size refinement
(one NaN left its triangle unrefined); zero, negative sizes and `-inf` ran to the point
cap; `+inf` meshed as if `size_fn` were absent; booleans read as 1.0, complex numbers
lost their imaginary part and text such as `"0.1"` was parsed; an `(n, 1)` array ended
in an `IndexError`. Valid size functions mesh as before, node for node, and the check
costs about 1 ms per million centroids (13 ms, size function included, of a 5 s
104,000-node mesh).

`box_sides(xmin, xmax, ymin, ymax, eps=MERGE_EPS)` takes finite real bounds with
`xmin < xmax` and `ymin < ymax` and a finite width, height and diagonal, and an
`eps` that is finite, non-negative and small enough that `eps` times the diagonal
is less than half the shorter side, so that no point is within the tolerance of
two opposite sides. Text raises `TypeError`; booleans, complex numbers, NaN,
infinities, `None` and values out of range raise `ValueError`, naming the
argument. Without these checks swapped bounds swapped `left` and `right`, and a
NaN bound or a negative `eps` named every side `outer`. Bounds are compared as
Python floats, like the vertices they name, so NumPy float32 bounds no longer
round the comparison to float32; every other valid box names its edges as before.
`gmshio.geo.box_sides` is a twin with the same checks.

## Layered tetrahedral meshes

`extrude` turns a meshine footprint into a tetrahedral mesh of a layer stack,
without Gmsh. Each footprint region gets a material per layer, or `None` to leave
that cell out:

```python
from meshine import Domain, box_sides, check, extrude, generate, rectangle

d = Domain(size=0.8)
d.add_region("die_zone", rectangle(-2, -2, 2, 2))
d.add_region("rest", rectangle(-5, -5, 5, 5), holes=[rectangle(-2, -2, 2, 2)])
mesh = extrude(generate(d, box_sides(-5, 5, -5, 5)), [0.0, 1.0, 1.5, 2.5],
               {"die_zone": ["substrate", "die", "mold"], "rest": ["substrate", "mold", "mold"]},
               size=0.4)
check(mesh)
mesh.boundary_faces     # "z0", "z1", the footprint's side names, and "void" against left-out cells
mesh.interfaces         # {("die", "mold"): faces, ...}, wound from the first name to the second
```

Every footprint triangle becomes a prism per sub-layer, and every prism three
tetrahedra. The prism's side quads are cut along the diagonal from the lower-index
bottom vertex to the higher-index top vertex (the vertex-order rule of Dompierre et
al., 1999), so two prisms that share a quad always cut it the same way and the mesh
is conforming without any search. `size` sets the fewest equal sub-layers per layer
that are at most that thick, or `divisions` gives the counts. Layer boundaries are
kept exactly, and node heights are affine in the layer thicknesses.

`extrude` checks each argument where it is given, and every refusal names it
(`extrude: size must be ...; got ...`). `z` is a 1-D sequence or array of at least
two finite, strictly increasing Python or NumPy integers or floats; `size` is one
finite positive such number; `divisions` is one Python or NumPy integer of at least
1, or one per layer. Text raises `TypeError`; booleans, complex numbers, a wrong
shape (a list for `size`, a scalar for `z`), NaN, infinities and values out of
range raise `ValueError`. So `size=True` is no longer read as 1.0, `z=[0, "1"]` and
`z=[False, True]` are no longer read as numbers, and `size=inf`, which gave one
sub-layer per layer like no `size`, is refused. `footprint` must be a `TriMesh`,
`bottom`, `top` and `void` text, `materials` a mapping, a function or `None`, and
each material name text or `None`; anything else raises `TypeError` (a material
name such as `1` was written as `"1"` before). Every accepted input gives the mesh
it gave before, except that a `materials` mapping with a row for a region the
footprint does not have is refused (`extrude: materials has entries for regions the
footprint does not have: ['pad']; ...`): the row and its material used to vanish
without a word, so a region left out of the `Domain` gave a mesh without it. The names themselves are not checked here: a mesh with any text
name is valid in memory, and `write_msh` refuses, naming the source, a name a
`.msh` file cannot hold (see the [contract](#tetrahedral-mesh-contract) below).

Faces are classified per column rather than by a global face sort; on the package
footprint of the [3D plan](validation3d.md) (C15) the extrusion took 0.66 s per
million tetrahedra (median of 3 fresh processes, 9.0M tetrahedra, Linux;
`benchmarks/benchmark_extrude.py`). `examples/meshine/extrude_chip.py` builds the
chip stack above and solves steady heat on it with galerkin.

Limits of the extruder: only vertical prisms over a planar footprint; its quality
is the footprint's quality stretched by the layer thickness (the chip example has a
smallest dihedral angle of 17.6 degrees and mean radius ratio 0.68), and no
quality improvement runs after extrusion. Node-for-node identity depends on the
2D mesh, which is reproducible on the same platform only.

## Tetrahedral mesh contract

`TetMesh`, `check` and `write_msh` fix the output that OpenPhysics's own 3D
meshers return; `extrude` is the first of them:

```python
import numpy as np
from meshine import TetMesh, check, write_msh

nodes = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])   # one tetrahedron, as an example
tetrahedra, regions, region_names = np.array([[0, 1, 2, 3]]), np.array([0]), ["die"]
boundary_faces = {"outer": np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])}   # wound outward
interfaces = {}

mesh = TetMesh(nodes, tetrahedra, regions, region_names, boundary_faces, interfaces=interfaces)
check(mesh)                    # raises MeshCheckError listing every violation
write_msh(mesh, "part.msh")    # Gmsh MSH 4.1 ASCII in UTF-8, LF line ends on every OS; read back by gmshio.read_msh
mesh.quality(), mesh.dihedral_angles(), mesh.radius_edge(), mesh.region_volume("die")
```

`check` decides the sign of every tetrahedron's volume exactly: a floating-point
filter settles the clear cases and `Fraction` arithmetic the rest. It then checks
that every face is used once or twice, that the tagged faces are exactly the
outward-wound exterior faces with one tag each, that `boundary_nodes` match the
faces, that no node is orphaned or duplicated, that every region is non-empty and
that `interfaces` hold exactly the faces between two regions, wound from the first
name to the second. The fields are those `galerkin.from_mesher` reads. The criteria
the meshers must meet are fixed in the
[pre-registered 3D validation plan](validation3d.md).

`write_msh` writes every region name, boundary name and, with `interfaces=True`,
interface name `"a|b"` between double quotes on a `$PhysicalNames` line, and checks
each before it writes anything. A name must come back unchanged through
`gmshio.read_msh` and through Gmsh 4.15.2 reading and saving the file, so it is a
non-empty `str` without a double quote, NUL, a line break (any character
`str.splitlines` breaks at, such as `\r`, `\x0c` or U+2028) or a lone surrogate, and
at most 128 bytes in UTF-8. Gmsh drops an empty name, ends a name at NUL and keeps
only the first 128 bytes; a line break splits the line the readers read. These are
gmshio's rules for the names it writes, plus the empty name. Anything else is
accepted, including spaces at either end, tabs and non-ASCII text, which is written
as UTF-8 (it used to fail with an unexplained `UnicodeEncodeError`; ASCII files are
byte for byte as before). A name that is not a `str` raises `TypeError` (`1` was
written as `"1"` before), a name that breaks a rule `ValueError`; the message says
where the name came from (`mesh.region_names[i]`, a key of `mesh.boundary_faces` or
`mesh.interfaces[(a, b)]`), what is wrong and the name's `repr`. A mesh from
`extrude` gets its region names from the material names and its boundary names from
`bottom`, `top`, `void` and the footprint's sides; `extrude` itself keeps such a
name, because the mesh is valid in memory, and `write_msh` refuses it. The file is
UTF-8, and `gmshio.read_msh`, `galerkin.read_msh` and Gmsh read it as UTF-8 whatever
the locale, so a non-ASCII name comes back unchanged on Windows too.

The interface name is `a + "|" + b` for the key `(a, b)`, `a < b`, and is not meant
to be split: `gmshio.read_msh` and `galerkin.read_msh` look a surface group up by
its whole name, and nothing in this repository parses it at `|`. A `|` inside a
region or boundary name is therefore accepted, and an interface such as
`("a", "b|c")` comes back whole as the group `"a|b|c"`. What `write_msh` refuses,
with `interfaces=True` only, is an interface name that another surface group
already has: a boundary tag `"a|b"` next to the interface `("a", "b")`, or two
interfaces such as `("a", "b|c")` and `("a|b", "c")`. Written, the two groups
shared one name, and `gmshio.to_fem3d` raised a `KeyError` while
`galerkin.read_msh` kept one group's nodes and lost the other's. The `ValueError`
names both sources and the name. The same pair under `(a, b)` and `(b, a)` gives
two distinct names and loses nothing; `check` refuses the reversed key and
`extrude` never makes one. `gmshio.to_fem3d` puts a surface group whose every
triangle lies between two tetrahedra, as every interface group does, in
`interior_faces` rather than `boundary_faces`, so a file written with
`interfaces=True` passes `galerkin.from_mesher`'s exterior-face check through that
route, with the same boundary as the file written without interfaces.

## Self-checks

```bash
# From the repository root
python -m pip install pytest -e packages/meshine
python -m pytest -q tests/meshine
```

Checked properties: polygonal region areas reproduced to 1e-9; every triangle
positively oriented; the tagged boundary equals the set of edges used by
exactly one triangle (watertight, no gaps or overlaps); interface edges are
shared by exactly two triangles of the two named materials; the requested
minimum angle holds; edge lengths follow per-region sizes and a size function;
fiber interface nodes lie on the true circle to 1e-12 with second-order area
convergence; holes are left empty; and edge-midpoint quadrature of a smooth
function converges at second order on a deliberately irregular mesh.

Scale is checked separately: the same device written at five length scales
spanning twelve decades gives the same region-area fractions, the same angle
bound and the same boundary names, and each comparison fails as vacuous if its
scale ratio turns out to be 1.0. An empty mesh is refused by `generate` with a
message naming the count that was zero and which of the two causes it was,
rather than returned for a reduction several frames later to trip over.

Small input angles and the safeguards are checked in
`tests/meshine/test_small_angles.py`, against references independent of the
mesher. Wedges of 0.1° to 20° keep their exact area, with exactly one triangle
below 28°, at the apex, and none sharper than the wedge. The other inputs are
two wedges that share an apex, a 35.5° corner whose sides split each other, a
sharp corner that opens into a hole, lines that leave a side at 20° and 35°, and
a polygon and meshine circles that touch a side or each other; there, every
triangle below 28° lies within 1.5 times the longest constrained edge at the
touch point. The trigger must leave every simcase example and every input that
meshed before alone. The point cap, the unresolved-point error and the
short-edge drop have their own checks; `tests/meshine/test_size_limit.py` adds
the error type, the refusal of an input over the cap before any refinement
work, and a cap at the node count of an uncapped mesh, which gives the same
mesh while one point less raises. An input that used to hang runs in a
child process with a timeout. The pass criteria were fixed before the
implementation, and one of them failed: the trigger was expected to treat
simcase's 45° crossings, but those hung on a clipped edge of 1.4e-8 of the
diagonal, not on their angle, and the short-edge drop is what meshes them. The
failure is recorded here; the test now checks the measured behaviour (no
treated vertex at their 46.41° corners). Checks added later, with measured rather than
pre-registered values, cover a 31° corner that the lattice of its treated 20°
neighbour makes incompatible, the triangles beside a straight 14° corner, two
wedges of very different sizes at one apex, and the error that two touching
8-gon `Circle`s end with.

The Delaunay property is checked in `tests/meshine/test_delaunay_final_mesh.py`
with a checker of its own (`tests/meshine/delaunay_check.py`), and the package's
test configuration applies the same check to every mesh that a `tests/meshine`
test generates. The criteria were fixed before the change: every mesh meets the
condition on all its triangles and on each region's own, at scales 1e-6, 1 and
1e3; node and triangle counts, triangle order and connectivity equal those of the
earlier smoothing; the smallest angle does not drop below the earlier one or
`min_angle`, and the mean smallest angle stays within 1 % (measured: at most
0.06 %); a mesh that the earlier smoothing left Delaunay is byte-identical;
removing the new condition, or checking interior edges only, makes the check
fail; and meshing takes at most 20 % longer. `galerkin.semiconductor` gives zero
current at zero bias (6e-15 of the saturation current) and the resistor limit on
meshine meshes (`tests/galerkin/test_semiconductor_meshine_mesh.py`).

On two inputs of `tests/meshine/test_refine_cost.py` the condition is registered,
not met, because Qhull's triangulation already breaks it before smoothing (recorded
post hoc). The strip 0.2 / 0.06 has 639 interior edges at worst -1.3e-10 of the
largest cotangent with `smooth=0` (nearly cocircular points) and 6 at -6.5e-12 after
smoothing. The short side edge of 1.4e-7 has 2 interior edges at -0.11 with
`smooth=0`, below `QHULL_SAFE_FRACTION`, and 2 at -0.037 after smoothing. For those
two the test configuration checks the measured behaviour instead: the smoothing
neither creates nor deepens a violation. An earlier form of the acceptance let an
edge that was already bad by rounding get worse (-1.3e-10 to -0.094 on the strip);
a test fails on it.

`examples/meshine/compare_with_gmsh.py` draws the same rib waveguide meshed here and
by Gmsh (through the `gmshio` package) side by side. Gmsh's Frontal-Delaunay
still produces higher mean quality (0.98 vs 0.93 radius ratio) and smoother
grading; meshine's guarantee is the angle bound.

## As a geometry document

`meshine.geometry_v1.to_geometry_v1(domain, length_unit=...)` writes a `Domain`,
before `build`, as a version 1 geometry block of the
[simcase geometry document](../simcase/geometry_document.md), in format 0.3, and a
`mesh` part (the default size as `element_size`, circle vertex counts as
`circle_segment_count` controls). A `Domain` carries no unit, so `length_unit` is
required, one of the format 0.3 length units `pm nm Angstrom um mm cm m in mil`; it is
written on the component, and region sizes become `element_size` strings in it. See
[the adapters](../simcase/geometry_reader.md#adapters-from-sipi-and-meshine).

## Limits

- Tetrahedra come only from `extrude`, as layer stacks over a planar footprint. For other 3D shapes use Gmsh via `gmshio`. The criteria for OpenPhysics's own 3D meshers are fixed in advance in the [pre-registered 3D validation plan](validation3d.md).
- Termination near small input angles is measured, not proved. An input the rules miss stops with the point cap, `max_rounds` or the unresolved-point error instead of running on.
- Next to a small angle, quality is bounded only by measurement. The triangle in an acute corner keeps the input angle. Rule 2 also leaves skinny triangles outside the corner, in the neighbouring region, when their circumcenter encroaches a first piece, so triangles beside a straight corner can end a little below the input angle: 13.70° and 13.02° beside the 14° corner of a triangle whose other base corner is 20° or 23°, in a box at size 0.05. Where simcase's 128-gon heater touches a side, triangles that do not touch the apex reached at least 5.6°. At a curved cusp, where a meshine `Circle` touches a side or another circle (a true angle of 0°), triangles go below the corner of the 32-gon itself (5.6° at a side, 11.25° at another 32-gon): down to 0.70° at the apex, and 4.1° in triangles that do not touch it.
- A sharp corner with a side on a meshine `Circle` can be treated although the earlier meshine meshed it: each split of a curved side is projected onto the circle and turns the first piece by up to 180°/n toward the tangent, so a corner that is acute or incompatible on its input chord can widen and finish on its own. Such an input now gets a different mesh; in every one measured, all angles stayed at least `min_angle` (28.05° and up at 28). A triangle inside a 16-gon `Circle`, touching it at a vertex with 33° corners and a side ratio of 1.5, gave 660 nodes before and 661 now; of 121 such triangles (n = 8 to 32, corners of 16° to 42°) that meshed before, the 85 with a treated vertex all changed. simcase never passes a touching `Circle`, so its documents are not affected.
- The halving-compatibility test is exact for straight sides only. A corner between `min_angle` and 60° with a side on a meshine `Circle` that the test calls compatible is not treated, and its sides can keep splitting each other toward the apex; it then ends with the unresolved-point error instead of a mesh. Measured: two `Circle`s with n = 8, 10 or 12 that touch each other and n = 32 touching n = 8 (chord corners of 28.1° to 45° at `min_angle` 28), an n = 8 `Circle` touching a side at `min_angle` 20, and a polygon edge that leaves an n = 32 `Circle` vertex at a 39.3° chord corner, each within about 4 s. Touching `Circle`s of n = 16, 32 and 64 mesh.
- An edge between `SNAP_EPS` and the triangulation's resolution gets the unresolved-point error instead of a mesh (measured from 3.5e-8 to 1.5e-7 of the diagonal, on edges the earlier meshine never finished either). The resolution depends on the layout: the shortest edges the earlier meshine finished were 4.5e-8 of the diagonal next to a 90° corner and 1.4e-7 at a 45° corner. The drop handles only a vertex with two segments of the same owners and curve, and only where removing it keeps every boundary name; a short edge with no such end gets the error too. Where both ends are corners and no name changes, one corner is cut, by less than the edge's length. A vertex about 1e-9 to 1e-7 of the diagonal off an edge it does not belong to also gets the error; snap it onto the edge.
- Scipy's Qhull, which triangulates every round, cannot separate a crowd of points closer than about 1e-7 of the domain's extent. Measured with scipy alone (`benchmarks/qhull_resolution.py`), graded rings around a point resolve down to 1.0e-7 to 1.2e-7 of the box side, wherever the point lies, while two isolated points resolve down to 1.1e-13. A `size_fn` graded toward a point below that size ends with the unresolved-point error when Qhull drops a boundary point. Measured on a 3.2 mm microstrip section, a 0.2 nm floor (6e-8 of the extent) fails and a 2 nm floor meshes. When Qhull drops only interior points, refinement stops short of the requested size without an error: on a 13 mm stripline the shortest edge stayed at 6e-10 m (4.6e-8 of the extent) for any smaller floor. Keep the smallest size above 1e-6 of the extent; `shapes.corner_graded(..., domain=)` does. To notice a short stop, compare the size function's `.floor` (set by `corner_graded`) with `mesh.edge_lengths().min()`: a shortest edge many times the floor means the limit was met.
- Follow-up candidate: an exact-arithmetic 2D Delaunay in place of Qhull would lift this limit, once its meshes are checked against the current ones.
- The unresolved-point check raises whenever Qhull drops a boundary point. That never happened in a mesh that finished before, but Qhull's choice is not guaranteed to be stable.
- The cap now holds in every round, so a run whose segment rounds passed `max_points` just before a final round with nothing bad, which the old check accepted, is refused. An input domain that already has more than `max_points` points is refused before refinement, including one that needs no insertion, which used to come back over the cap.
- Node-for-node identity and the dropped-point behaviour were measured on Linux with numpy 2.5.4 and scipy 1.18.1. Other Qhull builds may differ; macOS and Windows are unverified.
- The same input can mesh slightly differently on different platforms. Measured on 2026-11-21 with numpy 2.5.4 and scipy 1.18.1, with the candidate order then the default (`"legacy"`): simcase's workspace Joule heating strip (2 × 1 mm, two materials, element size 0.125 mm) gives 289 nodes and 528 triangles on macOS arm64, and 288 nodes and 526 triangles, with bit-identical nodes, on Linux x86-64 and aarch64, Windows x86-64 and macOS x86-64. The strip refines on a square lattice, where four points lie exactly on one circle and both diagonals are Delaunay. Qhull picks one by its floating-point rounding, and scipy's macOS arm64 build rounds differently (its Qhull is compiled with fused multiply-add instructions; the other wheels' are not), so there a material-interface segment is missing one round earlier and is split. The largest temperature then differs by 0.0015 K and the dissipated power by 6e-5 W/m, within the discretization error at that size. A run repeats exactly on the same computer with the same packages. Choosing among exactly cocircular diagonals by a fixed rule would change the meshes on every platform and is not done (`candidate_order="canonical"` does it on request). With `candidate_order="legacy"` the order of equal-radius candidates (see [How it works](#how-it-works)) is a further source, and the last bits of library functions can be one.
- Building a domain tests every input edge against every vertex for T-junctions, O(E·V) in the numbers of edges and vertices (one vectorized pass per edge). Merging the vertices takes a grid index and is close to linear; it used to compare every vertex with every earlier one, O(V²), which took most of the time (`benchmarks/benchmark_domain_register.py`).
- Curved boundaries: circles are built in; other curves can be added as polylines (or by adding a `project` method to a loop object).

## License

Apache License 2.0 - see [LICENSE](../../../packages/meshine/LICENSE) and [NOTICE](../../../packages/meshine/NOTICE).

Copyright 2026 Yongha Kim (FieldAlgo)

## Scalar lengths in the small-angle lattice

The four scalar two-dimensional lengths used by treated-apex propagation and
lattice placement use Python's `math.hypot`. They do not use a BLAS dot
reduction. A one-ULP CPU-dispatch difference in a scalar norm can select a
different power-of-two lattice distance and change later refinement.
The helper is checked against independently rounded Decimal-80 lengths under
sign, axis and power-of-two scale transformations. Existing small-angle,
resource-limit, scale and candidate-order tests remain required.

This change does not round coordinates or change the `legacy`/`stable`
selection contracts, Delaunay triangulation, circumcenters, vector norms,
mesh controls or acceptance thresholds. It does not guarantee identical
meshes across all numerical libraries or platforms. Cocircular diagonals,
subsequent coordinate construction and insertion order remain separate
sources of platform differences. Requalify each consuming field model;
a passing length or mesh test is not field-accuracy certification.

For interactive progress, pass `on_progress=callback` to `generate`. Before each
triangulation the callback receives the refinement round (starting at 1) and the current
vertex count; the final mesh can omit unused vertices. A callback does not change the mesh,
under every `candidate_order`. A value that is not callable raises `ValueError`, and an
exception raised by the callback stops meshing. Pass `max_points=None` to turn off the point
cap for that call; the round limit still applies. The defaults are unchanged:
`max_points=300_000` and no callback.
