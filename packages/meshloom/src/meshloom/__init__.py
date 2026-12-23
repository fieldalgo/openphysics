# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""meshloom — tetrahedral meshing with an exact-arithmetic compiled kernel.

``generate3d`` meshes a piecewise-linear complex (closed polyhedral surfaces, several
regions, tagged facets): boundary recovery, constrained Delaunay refinement to a size
and a radius-edge bound, regions, one rounding to doubles and certification. Its output
follows the tetrahedral mesh fields that ``galerkin.from_mesher`` reads. The acceptance
criteria it is graded by are fixed in OpenPhysics's pre-registered 3D validation plan.
The building blocks (exact predicates, the Delaunay kernel, boundary recovery) are in
``meshloom._core``.
"""

__version__ = "0.0.2"

try:
    from . import _kernel
except ImportError as exc:  # no wheel for this platform, or a source tree without a build
    _kernel = None
    _IMPORT_ERROR = exc
else:
    _IMPORT_ERROR = None


class KernelUnavailable(RuntimeError):
    """The compiled kernel is not installed for this platform."""


def kernel_available() -> bool:
    """True when the compiled kernel loaded."""
    return _kernel is not None


def kernel_version() -> str:
    """Version the compiled kernel was built as; raises ``KernelUnavailable`` without it."""
    if _kernel is None:
        raise KernelUnavailable(f"meshloom's compiled kernel is not available here: {_IMPORT_ERROR}")
    return _kernel.version()


#: radius-edge bound of quality="guaranteed": refinement provably ends with every
#: tetrahedron at most this ratio when no input angle is below 90 degrees (V7)
GUARANTEED_RATIO = 2.0
#: radius-edge bound of quality="practical" (the default): better shaped tetrahedra, with
#: no termination proof; the point cap ends it with RefineError instead of a hang
PRACTICAL_RATIO = 1.4
#: default size factor: a tetrahedron is split when its circumradius exceeds ALPHA * h.
#: Chosen (2026-11-21, with M6's boundary size field, FAC_C 0.68 in the kernel) with the
#: subfacet size so that the median and 95th percentile of edge length over h meet V8's
#: windows around the plan's baseline on the cube (C2) and the chip package (C3) at all
#: their sizes, so that "size h" means the same as the baseline's MeshSizeMax
#: (validation3d.md, size convention). 0.99 and 1.0 meet them; V8 is therefore no
#: independent check of this value. Matching one median alone (C2 at h = 0.06) is not
#: stable: at 1/0.96 the cube's and the package's dyadic lengths reach alpha h together
#: and the medians jump.
ALPHA = 1.0


def generate3d(points, facets, segments=None, *, h, domain="regions", region_points=None, facet_tags=None,
               quality="practical", alpha=ALPHA, max_points=0, locked_facets=None, h_field=None,
               threads=1):
    """Tetrahedral mesh of a piecewise-linear complex.

    ``points`` (n x 3) and ``facets`` (each a list of loops of point indices, the first
    loop the outer boundary) describe the input; ``segments`` (m x 2) adds edges. ``h``
    is the target size, one number or (with ``region_points``) a mapping from region
    name to size: a tetrahedron whose circumradius exceeds ``alpha * h`` is split
    (``ALPHA`` by default, calibrated against the plan's baseline). ``h`` may also be a
    graded size, a function from an (n, 3) float64 array of points to n sizes > 0: it
    is sampled once on a background octree (``meshloom._core.SIZE_CELL``) and read at
    each tetrahedron's circumcentre. ``h_field``, such a function, combines with ``h`` as
    a number or a mapping: the size at a point is the smaller of its region's ``h`` and
    ``h_field`` there (refining near a feature inside regions of different sizes); it is
    refused when ``h`` is a function itself.
    ``quality`` bounds the radius-edge ratio, circumradius over shortest edge:
    ``"guaranteed"`` (``GUARANTEED_RATIO``, provably terminating without input angles
    below 90 degrees) or ``"practical"`` (``PRACTICAL_RATIO``). Near input angles below
    60 degrees skinny tetrahedra are left, and counted in ``stats``. ``domain`` and
    ``region_points`` choose the regions as in ``meshloom._core.mesh_plc``.
    ``facet_tags`` names the facets, one string per facet (facets may share a name); the
    default names facet i ``str(i)``.
    ``locked_facets`` (facet indices) are facets no point is added to, nor to their edges:
    the triangles of a curved surface sampled on the surface (``meshloom.builder`` makes
    them), so that every node of a curved surface lies on it.
    ``threads`` (an integer, at least 1; default 1) is the number of threads refinement may
    use, in a pool made for this call (not rayon's global pool or ``RAYON_NUM_THREADS``).
    The mesh is the same for any value; only the time changes. Keep 1 when meshes already
    run in parallel processes or threads.

    Returns the output contract: ``nodes``, ``tetrahedra``, ``regions``,
    ``region_names``, ``boundary_faces`` and ``boundary_nodes`` by facet index (wound
    outward) by facet tag, ``interfaces`` by region pair, ``facet_faces`` (one (F, 3)
    array per input facet, interior facets included) and ``facet_faces_by_tag`` (the same
    joined by facet tag), ``node_source`` and ``stats``.
    ``galerkin.from_mesher`` reads it directly. Errors are
    typed ``ValueError`` subclasses: ``InvalidPLC`` (with a witness), ``NotClosed``,
    ``RecoveryError``, ``RefineError`` (the point cap ``max_points``, by default derived
    from the size), ``RoundingError``, ``RegionError`` and ``MeshError``.
    """
    if _kernel is None:
        raise KernelUnavailable(f"meshloom's compiled kernel is not available here: {_IMPORT_ERROR}")
    ratios = {"guaranteed": GUARANTEED_RATIO, "practical": PRACTICAL_RATIO}
    if quality not in ratios:
        raise ValueError(f"quality must be 'guaranteed' or 'practical', got {quality!r}")
    if h is None:
        raise ValueError("h is required: a size, a mapping from region name to size, or a function")
    n = len(facets)
    if facet_tags is None:
        tags = [str(i) for i in range(n)]
    else:
        tags = list(facet_tags)
        if len(tags) != n or not all(isinstance(t, str) and t for t in tags):
            raise ValueError(f"facet_tags must be {n} non-empty strings, one per facet")
    from ._core import mesh_plc
    import numpy as np
    m = mesh_plc(points, facets, segments=segments, domain=domain, region_points=region_points, h=h,
                 ratio=ratios[quality], alpha=alpha, max_points=max_points, locked_facets=locked_facets,
                 h_field=h_field, threads=threads)
    faces = {}
    for i in sorted(m["boundary_faces"]):
        faces.setdefault(tags[i], []).append(m["boundary_faces"][i])
    m["boundary_faces"] = {t: np.concatenate(v) for t, v in faces.items()}
    m["boundary_nodes"] = {t: np.unique(v) for t, v in m["boundary_faces"].items()}
    by_tag = {}
    for i, f in enumerate(m["facet_faces"]):
        if len(f):
            by_tag.setdefault(tags[i], []).append(f)
    m["facet_faces_by_tag"] = {t: np.concatenate(v) for t, v in by_tag.items()}
    return m


def triangulate_facet(points, loops):
    """Constrained Delaunay triangulation of one planar facet.

    ``points`` is (N, 3) finite floats, each coordinate 0 or of magnitude in
    [2**-120, 2**120] (the kernel's range, as for ``generate3d``); points no loop names
    are ignored. ``loops`` lists index sequences into ``points``: the outer loop first,
    then holes, combined by the even-odd rule. Each loop has at least 3 indices, no index
    appears twice, the points are exactly coplanar, and the loops are simple and do not
    touch or overlap.

    Returns ``FacetTriangulation(triangles, axis)``, a named tuple: ``triangles`` (T, 3)
    int64 indices into ``points``, wound like the outer loop, and ``axis``, the coordinate
    dropped for the in-plane predicates. The triangles are the constrained Delaunay
    triangulation of the loop points with the loop edges as constraints, restricted to the
    inside; predicates are exact and cocircular ties are broken by the same index-ordered
    perturbation as ``generate3d``, so for a facet with no other points or edges on it
    the triangles are those ``generate3d`` uses for that facet. The output is
    deterministic for a given input and meshloom version.

    Errors: ``InvalidPLC`` (a ``ValueError``) when the import validity rule refuses the
    input, with ``witness`` ``{"type": 1, "vertex": i}``, ``{"type": 2, "facet": 0}`` or
    ``{"type": 3, "facet": 0}``; ``ValueError`` for malformed input (no loops, an index
    that does not exist); ``KernelUnavailable`` without the compiled kernel.
    """
    if _kernel is None:
        raise KernelUnavailable(f"meshloom's compiled kernel is not available here: {_IMPORT_ERROR}")
    from ._core import triangulate_facet as _triangulate_facet
    return _triangulate_facet(points, loops)


def unfold(nodes, tetrahedra, regions, facet_faces, free, curved_edges, middles, least_volume=0.0):
    """Cuts anew the triangles of flat faces that turn over by themselves once their edges are curved.

    A thin triangle beside a round hole does where a corner at its arc is narrower than about half the arc's angle. Of its edges inside
    the face one is flipped, or gets a node moved aside in the face's plane; the tetrahedra round it follow, on both sides of a face
    between two regions. Of all that leave no triangle they touch folded, the one with the best worst tetrahedron, its edges curved, is
    taken; where none does, the one that comes nearest, and the next step starts from there.

    ``nodes``, ``tetrahedra``, ``regions``, ``curved_edges``, ``middles`` and ``least_volume`` are as for ``thicken``. ``facet_faces`` lists every
    facet's triangles, as ``generate3d`` returns them, and ``free`` tells for each facet whether it is flat and its triangles may
    change. All others stay, and so do the given nodes and every curved edge.

    Returns None when no triangle folds, else ``(nodes, tetrahedra, regions, facet_faces, counts)``: the given nodes first and
    unchanged; ``counts`` is ``{"flips", "nodes", "left"}``, the edges flipped, the nodes added and the triangles that still fold. The
    result is the same on every platform.
    """
    if _kernel is None:
        raise KernelUnavailable(f"meshloom's compiled kernel is not available here: {_IMPORT_ERROR}")
    from ._core import unfold as _unfold
    return _unfold(nodes, tetrahedra, regions, facet_faces, free, curved_edges, middles, least_volume)


def thicken(nodes, tetrahedra, regions, skin, curved_edges=(), middles=(), least_volume=0.0, keep=None):
    """Works on the thin tetrahedra of a mesh from inside, also for ten-node elements with curved edges.

    ``nodes`` is (N, 3), ``tetrahedra`` (T, 4) of positive volume, ``regions`` (T,) integers from 0, and ``skin`` (S, 3) every triangle
    on a face or between two regions. ``curved_edges`` (M, 2) names edges of the skin whose middle node lies at ``middles`` (M, 3);
    every other edge is straight. ``least_volume`` (one number, or one a region) is the volume no new tetrahedron may go below.
    The first ``keep`` nodes stay where they are (all by default), and so does every node on the skin; the others may move.

    A tetrahedron is worked on when a dihedral angle is below 10 or above 170 degrees, or when, with its edges curved, a Bernstein
    coefficient of its Jacobian is below 0.3 of the straight element's. Worst first, an inner edge of it is removed by the best other
    set of tetrahedra round it, or gets a node where the worst of the new ones is best, until nothing gains. The
    skin's triangles stay as they are.

    Returns ``(nodes, tetrahedra, regions, counts)``: the given nodes first, the tetrahedra that stayed in their order,
    then the new; ``counts`` is ``{"flips", "nodes", "moves", "left"}``, the edges removed, the nodes added, the moves made and the tetrahedra still below the
    bounds. The result is the same on every platform.
    """
    if _kernel is None:
        raise KernelUnavailable(f"meshloom's compiled kernel is not available here: {_IMPORT_ERROR}")
    from ._core import thicken as _thicken
    return _thicken(nodes, tetrahedra, regions, skin, curved_edges, middles, least_volume, keep)


def __getattr__(name):  # the typed errors and the result type, without importing _core at package import
    if name in _LAZY:
        from . import _core
        return getattr(_core, name)
    raise AttributeError(f"module 'meshloom' has no attribute {name!r}")


_ERRORS = ("InvalidPLC", "MeshError", "NotClosed", "RecoveryError", "RefineError", "RegionError", "RoundingError")
_LAZY = (*_ERRORS, "FacetTriangulation")

__all__ = ["ALPHA", "FacetTriangulation", "GUARANTEED_RATIO", "KernelUnavailable", "PRACTICAL_RATIO", "generate3d",
           "kernel_available", "kernel_version", "thicken", "triangulate_facet", "unfold", "__version__", *_ERRORS]
