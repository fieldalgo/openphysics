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
               quality="practical", alpha=ALPHA, max_points=0, locked_facets=None, h_field=None):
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
                 h_field=h_field)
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
    # M8 gap-zone prototype: per tetrahedron, 0 outside the zones, else 1 + the first zone holding a vertex
    zt = m["stats"].pop("exempt_tet", None)
    m["exempt_tet"] = (np.frombuffer(zt, dtype=np.int64).copy() if zt is not None
                       else np.zeros(len(m["tetrahedra"]), dtype=np.int64))
    return m


def __getattr__(name):  # the typed errors, without importing _core at package import
    if name in _ERRORS:
        from . import _core
        return getattr(_core, name)
    raise AttributeError(f"module 'meshloom' has no attribute {name!r}")


_ERRORS = ("InvalidPLC", "MeshError", "NotClosed", "RecoveryError", "RefineError", "RegionError", "RoundingError")

__all__ = ["ALPHA", "GUARANTEED_RATIO", "KernelUnavailable", "PRACTICAL_RATIO", "generate3d", "kernel_available", "kernel_version",
           "__version__", *_ERRORS]
