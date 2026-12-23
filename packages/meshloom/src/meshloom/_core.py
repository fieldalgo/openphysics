# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Numpy wrappers of the compiled kernel's building blocks (internal, not public API).

The exact predicates and the Delaunay tetrahedralization are the first stages of
the mesher. They are exposed here for the pre-registered checks (V16, V17) and the
benchmark; the public mesher API comes with a later release and may change them.
"""

from __future__ import annotations

from collections.abc import Mapping
from fractions import Fraction

import math
import operator
from typing import NamedTuple

import numpy as np

from . import KernelUnavailable, _IMPORT_ERROR, _kernel

_GROUP = {"orient2d_proj": 3, "orient3d": 4, "incircle3d": 4, "incircle_plane": 4, "incircle_plane_sos": 4,
          "insphere": 5, "insphere_sos": 5}


def _require():
    if _kernel is None:
        raise KernelUnavailable(f"meshloom's compiled kernel is not available here: {_IMPORT_ERROR}")
    return _kernel


def _points(points) -> np.ndarray:
    p = np.ascontiguousarray(points, dtype="<f8")
    if p.ndim != 2 or p.shape[1] != 3:
        raise ValueError(f"points must have shape (n, 3), got {p.shape}")
    return p


#: graded size field (``h`` as a function): the background octree splits a cell while its
#: edge exceeds SIZE_CELL times the smallest size sampled on it (8 corners and centre), so
#: that a change of the size function wider than the tetrahedra there is sampled. Our own
#: choice, not calibrated on a case: on V14's graded cube at s = 0.137 (860,058
#: tetrahedra), 0.5 (cells of half the size) needed more than 1,000,000 cells, and 1 needs
#: 770,185 (2026-11-26, plan 5).
SIZE_CELL = 1.0
#: at most this many octree cells (72 bytes each: 288 MB), and this many levels below the cube
SIZE_MAX_CELLS = 4_000_000
SIZE_MAX_DEPTH = 24


def _size_field(fn, p: np.ndarray):
    """Samples a size function on a background octree over the cube holding the points.

    Returns (cube (x, y, z, edge), child index per cell (int64, -1 for a leaf; the 8
    children of a cell are consecutive and after it), 8 corner sizes per cell (index
    ix + 2 iy + 4 iz)) and the largest size sampled. ``fn`` takes an (n, 3) float64 array
    and returns n finite sizes > 0; it is called once per octree level.
    """
    lo = p.min(axis=0)
    edge = float(np.max(p.max(axis=0) - lo))
    if not (math.isfinite(edge) and edge > 0):
        raise ValueError("h as a function needs points spanning a box of positive size")
    offs = np.array([[i & 1, i >> 1 & 1, i >> 2 & 1] for i in range(8)], dtype=np.float64)
    child, corner = [], []
    level = lo[None, :].copy()
    length = edge
    total = 1
    for depth in range(SIZE_MAX_DEPTH + 1):
        m = len(level)
        q = np.concatenate([(level[:, None, :] + length * offs[None, :, :]).reshape(-1, 3),
                            level + 0.5 * length])
        try:
            v = np.asarray(fn(q), dtype=np.float64)
        except (TypeError, ValueError) as e:
            raise ValueError(f"h as a function: calling it on an (n, 3) array failed: {e}") from None
        if v.shape != (len(q),):
            raise ValueError(f"h as a function must return one size per point, shape ({len(q)},), got {v.shape}")
        if not (np.isfinite(v).all() and (v > 0).all()):
            raise ValueError("h as a function must return finite sizes > 0")
        corners, centre = v[:8 * m].reshape(m, 8), v[8 * m:]
        split = (length > SIZE_CELL * np.minimum(corners.min(axis=1), centre)) & (depth < SIZE_MAX_DEPTH)
        ns = int(split.sum())
        kids = np.full(m, -1, dtype=np.int64)
        kids[split] = total + 8 * np.arange(ns, dtype=np.int64)
        child.append(kids)
        corner.append(corners)
        total += 8 * ns
        if total > SIZE_MAX_CELLS:
            raise ValueError(f"h as a function needs more than {SIZE_MAX_CELLS} octree cells "
                             f"(smallest size {float(v.min())!r} in a cube of edge {edge!r})")
        if not ns:
            break
        half = 0.5 * length
        level = (level[split][:, None, :] + half * offs[None, :, :]).reshape(-1, 3)
        length = half
    child = np.ascontiguousarray(np.concatenate(child), dtype="<i8")
    corner = np.ascontiguousarray(np.concatenate(corner), dtype="<f8")
    return ([float(x) for x in lo] + [edge], child.tobytes(), corner.tobytes()), float(corner.max())


def predicate_signs(kind: str, coords, ids=None, axis: int = 2) -> np.ndarray:
    """Exact signs of one predicate over a batch.

    ``coords`` has shape (n, k, 3) with k = 4 for ``orient3d`` and ``incircle3d`` and
    k = 5 for ``insphere`` and ``insphere_sos``; ``ids`` (n, 5) gives the global point
    indices that order the perturbation of ``insphere_sos``. Returns n int8 values in
    {-1, 0, 1}. Conventions: orient3d(a, b, c, d) = det[b - a, c - a, d - a];
    insphere > 0 when e is inside the sphere through a positively oriented a, b, c, d;
    incircle3d > 0 when coplanar d is inside the circle through a, b, c.

    In-plane kinds take ``axis``, the coordinate dropped for the projection:
    ``orient2d_proj`` (k = 3) is component ``axis`` of (b - a) x (c - a);
    ``incircle_plane`` (k = 4) is positive when coplanar d is inside the circle through
    a, b, c given counter-clockwise in that projection, and ``incircle_plane_sos``
    breaks its ties with the same index-ordered perturbation (``ids`` n x 4).
    """
    kernel = _require()
    k = _GROUP.get(kind)
    if k is None:
        raise ValueError(f"unknown predicate {kind!r}")
    c = np.ascontiguousarray(coords, dtype="<f8")
    if c.ndim != 3 or c.shape[1:] != (k, 3):
        raise ValueError(f"{kind} takes coordinates of shape (n, {k}, 3), got {c.shape}")
    i = None
    if ids is not None:
        i = np.ascontiguousarray(ids, dtype="<i8")
        if i.shape != c.shape[:2]:
            raise ValueError(f"ids must have shape {c.shape[:2]}, got {i.shape}")
        i = i.tobytes()
    out = kernel.predicate_signs(kind, c.tobytes(), i, axis)
    return np.frombuffer(out, dtype=np.int8).copy()


def mixed_predicate_signs(kind: str, points, segments, t, query, axis: int = 2) -> tuple[np.ndarray, dict]:
    """Exact signs of one predicate over points stored on segments (S points) and input
    points.

    ``points`` (n, 3) are the input points; S point ``j`` lies on the segment
    ``segments[j]`` = (a, b) at ``points[a] + t[j] * (points[b] - points[a])``, with
    ``0 < t[j] < 1``. ``query`` (g, k) gives each group's points by global index: input
    points ``0..n``, S points ``n..n+m``, the same indices that order the perturbation
    of the ``_sos`` kinds. Kinds and conventions are those of ``predicate_signs``
    (``orient3d``, ``insphere``, ``insphere_sos``; in-plane ``orient2d_proj``,
    ``incircle_plane``, ``incircle_plane_sos`` with ``axis``). The coordinates of S
    points are never rounded: an interval filter decides most signs and exact dyadic
    big integers the rest. Returns the signs (int8) and call counters.
    """
    kernel = _require()
    p = _points(points)
    seg = np.ascontiguousarray(np.asarray(segments, dtype="<i8").reshape(-1, 2))
    tt = np.ascontiguousarray(np.asarray(t, dtype="<f8").reshape(-1))
    q = np.ascontiguousarray(np.asarray(query, dtype="<i8"))
    out, counts = kernel.mixed_signs(kind, p.tobytes(), seg.tobytes(), tt.tobytes(), q.tobytes(), axis)
    return np.frombuffer(out, dtype=np.int8).copy(), counts


def spoint_coords(points, segments, t) -> np.ndarray:
    """Output coordinates of S points (see ``mixed_predicate_signs``): each coordinate of
    ``points[a] + t * (points[b] - points[a])`` rounded once to the nearest double
    (ties to even). The predicates never use these; they are for output. Returns (m, 3).
    """
    kernel = _require()
    p = _points(points)
    seg = np.ascontiguousarray(np.asarray(segments, dtype="<i8").reshape(-1, 2))
    tt = np.ascontiguousarray(np.asarray(t, dtype="<f8").reshape(-1))
    out = kernel.spoint_coords(p.tobytes(), seg.tobytes(), tt.tobytes())
    return np.frombuffer(out, dtype="<f8").reshape(-1, 3).astype(np.float64)


def recover_segments(points, segments, max_depth: int = 60) -> dict:
    """Segment recovery (boundary recovery, first part): the Delaunay
    tetrahedralization of ``points`` (n, 3) with points added on the ``segments``
    (m, 2) until every segment is a union of edges.

    The segments must be elementary and must not cross: the ``subsegments`` of
    ``check_plc``. New points are S points on input segments (see
    ``mixed_predicate_signs``): first at acute vertices (where two segments meet at less
    than 90 degrees), then by halving every piece that is not an edge, at most
    ``max_depth`` times per piece. Returns a dict with ``tetrahedra`` (T, 4) over global
    indices (input points, then S points), ``s_segments`` (k, 2) and ``s_t`` (k,) of the
    S points, ``chains`` (one index array per segment, from its first point to its
    second through its S points) and counters. Too deep a recovery raises
    ``RuntimeError``; bad input raises ``ValueError``.
    """
    kernel = _require()
    p = _points(points)
    s = np.ascontiguousarray(np.asarray(segments, dtype="<i8").reshape(-1, 2))
    tets, sseg, st, lens, chains, stats = kernel.recover_segments(p.tobytes(), s.tobytes(), max_depth)
    flat = np.frombuffer(chains, dtype="<i8").astype(np.int64)
    cuts = np.cumsum(np.frombuffer(lens, dtype="<i8"))[:-1]
    return {"tetrahedra": np.frombuffer(tets, dtype="<i8").reshape(-1, 4).astype(np.int64),
            "s_segments": np.frombuffer(sseg, dtype="<i8").reshape(-1, 2).astype(np.int64),
            "s_t": np.frombuffer(st, dtype="<f8").astype(np.float64),
            "chains": np.split(flat, cuts) if len(lens) else [],
            "stats": stats}


def recover_plc(points, segments, facets, max_depth: int = 60) -> dict:
    """Boundary recovery as far as it goes: ``check_plc``, ``recover_segments`` on the
    elementary segments, then each facet's subfacets, its constrained Delaunay
    triangulation with the S points on its segments (exact mixed in-plane predicates,
    the same index-ordered tie-breaking). Returns ``tetrahedra``, ``s_segments``,
    ``s_t`` as ``recover_segments``, ``subfacets`` (F, 3) with ``subfacet_facet`` (F,),
    ``missing`` (indices of the subfacets that are not yet faces of the
    tetrahedralization: the work left to facet recovery) and counters. An invalid PLC
    raises ``ValueError``.
    """
    kernel = _require()
    p = _points(points)
    s = np.ascontiguousarray(np.asarray(segments, dtype="<i8").reshape(-1, 2))
    f = [[np.ascontiguousarray(lp, dtype="<i8").tobytes() for lp in facet] for facet in facets]
    tets, sseg, st, sub, owner, missing, stats = kernel.recover_plc(p.tobytes(), s.tobytes(), f, max_depth)

    def i64(b, *shape):
        return np.frombuffer(b, dtype="<i8").reshape(*shape).astype(np.int64)

    return {"tetrahedra": i64(tets, -1, 4), "s_segments": i64(sseg, -1, 2),
            "s_t": np.frombuffer(st, dtype="<f8").astype(np.float64), "subfacets": i64(sub, -1, 3),
            "subfacet_facet": i64(owner, -1), "missing": i64(missing, -1), "stats": stats}


def recover_boundary(points, segments, facets, max_depth: int = 60) -> dict:
    """Boundary recovery of a PLC: ``recover_plc``, then facet recovery (every
    subfacet becomes a face: cavities around missing subfacets refilled by exact
    gift-wrapping on each side of the facet plane) and the constrained Delaunay
    verifier (every interior face that is not a subfacet is locally Delaunay). Returns
    ``tetrahedra`` over the input points and S points, ``s_segments``, ``s_t``,
    ``subfacets``, ``subfacet_facet`` and counters. Not yet region-labelled: the
    tetrahedra fill the convex hull. A PLC it cannot recover raises ``ValueError``.
    """
    kernel = _require()
    p = _points(points)
    s = np.ascontiguousarray(np.asarray(segments, dtype="<i8").reshape(-1, 2))
    f = [[np.ascontiguousarray(lp, dtype="<i8").tobytes() for lp in facet] for facet in facets]
    tets, sseg, st, sub, owner, stats = kernel.recover_boundary(p.tobytes(), s.tobytes(), f, max_depth)

    def i64(b, *shape):
        return np.frombuffer(b, dtype="<i8").reshape(*shape).astype(np.int64)

    return {"tetrahedra": i64(tets, -1, 4), "s_segments": i64(sseg, -1, 2),
            "s_t": np.frombuffer(st, dtype="<f8").astype(np.float64), "subfacets": i64(sub, -1, 3),
            "subfacet_facet": i64(owner, -1), "stats": stats}


def _threads(threads) -> int:
    """``threads`` checked: an integer (not a bool) of at least 1."""
    if isinstance(threads, bool):
        raise TypeError("threads must be an integer, got a bool")
    try:
        n = operator.index(threads)
    except TypeError:
        raise TypeError(f"threads must be an integer, got {type(threads).__name__}") from None
    if n < 1:
        raise ValueError(f"threads must be at least 1, got {n}")
    return n


def mesh_plc(points, facets, segments=None, domain: str = "regions", max_depth: int = 60,
             region_points=None, h=None, ratio: float | None = None, alpha: float = 1.0,
             max_points: int = 0, locked_facets=None, h_field=None, threads: int = 1) -> dict:
    """A tetrahedral mesh of a PLC: ``recover_boundary``, then (with ``h`` or ``ratio``)
    refinement, then regions, rounding and certification. ``domain="regions"`` makes every bounded
    component (tetrahedra joined across faces that are not facets) a region;
    ``domain="parity"`` makes the even-odd domain of closed surfaces one region. S points
    are rounded once to the nearest double. Tetrahedra that rounding makes flat or
    inverted are repaired: flips (2-3, edge removal), edge removals inside one facet that
    re-triangulate it there, and, failing those, a cavity around the tetrahedron refilled
    as a cone from one of its vertices or from one new point inside the domain. Every
    tetrahedron is then certified with exact ``orient3d > 0`` on the output doubles, every
    face lies in at most two tetrahedra with opposite windings, and the faces used once
    are the domain's boundary; what repair cannot fix raises ``RoundingError``. Returns
    the fields of the plan's output contract: ``nodes``, ``tetrahedra``, ``regions``,
    ``region_names``, ``boundary_faces`` and ``boundary_nodes`` by facet index (faces
    wound outward), ``interfaces`` keyed by region pairs (a < b, wound from a to b),
    ``facet_faces`` (a list with one (F, 3) array per input facet: the mesh faces on it,
    interior facets included; a face of the boundary wound outward, one between two regions
    from the lower region to the higher, one with a region on both sides outward from its
    lower-numbered tetrahedron; a face on two facets is in both lists), and
    ``node_source`` (each node's global point index: input points first, then S points;
    -1 for a point the repair added), with ``stats`` counting the repair's operations.

    ``region_points`` (regions mode only) names the regions: a sequence of ``(point,
    name)`` pairs. The bounded component that holds a point is the region ``name``
    (several components may share a name); ``name=None`` marks a hole, which is not meshed.
    Every bounded component then needs a point, and each point must lie strictly inside one
    bounded component, decided exactly against the unrounded points. Regions are numbered
    in the order the names first appear, and ``region_names`` lists them. Without it,
    regions are named ``"region i"`` by first appearance.

    Refinement (constrained Delaunay refinement, before rounding) runs when ``h`` (a
    size: a tetrahedron whose circumradius exceeds ``alpha * h`` is split; one number, or
    with ``region_points`` a mapping from region name to size, which every named region
    must have; holes are not refined; or a graded size, a function from an (n, 3) float64
    array of points to n sizes > 0, sampled once on a background octree, see
    ``SIZE_CELL``, and read at each tetrahedron's and subfacet's circumcentre and each
    subsegment's midpoint) or
    ``ratio`` (a bound B on the radius-edge ratio, circumradius over shortest edge) is
    given. It splits encroached subsegments and subfacets and bad tetrahedra at their
    circumcentres until none is left. Near input angles below 60 degrees (segments or
    facets) it leaves skinny tetrahedra and encroached subsegments or subfacets, counted in
    ``stats`` as ``exempt_subsegments`` and ``exempt_subfacets``, so that it terminates;
    elsewhere every tetrahedron meets ``ratio``. ``max_points`` caps the points it inserts
    (0: derived from the size field, at least 1000); reaching it raises ``RefineError``.
    ``stats`` then also counts segment, facet and volume points, rejected circumcentres and
    insertions that fell back to the smallest cavity (``minimal_cavities``).

    ``h_field`` (a graded size, the same kind of function ``h`` may be) combines with ``h``
    given as one number or as a mapping from region name to size: the size at a point is
    the smaller of its region's ``h`` and ``h_field`` there, so a field can refine near a
    feature inside regions of different sizes. With ``h`` itself a function, ``h_field``
    is refused (give one function); with ``h`` None it acts as ``h``.

    ``locked_facets`` lists facets (by index) on which no point may be added, nor on their
    edges: curved surfaces sampled on the surface by a builder, or any surface to keep as
    given. Where recovery puts a point on one of them or on its edges, that point is moved
    into the domain (``RecoveryError`` where it cannot be), so their triangles stay as
    given; refinement never splits them or inserts a point that encroaches them.

    ``threads`` (an integer, at least 1; default 1) is the number of threads refinement
    may use. With 1 it runs on the calling thread alone. With more, refinement runs in a
    thread pool of that size made for this call (not rayon's global pool, and not read from
    ``RAYON_NUM_THREADS``), where its flip passes test candidates in parallel. The mesh and
    its stats are the same for any value; only the time changes. A caller that already
    runs meshes in parallel processes or threads should keep 1.

    Errors: ``InvalidPLC`` (the input check, with its witness), ``NotClosed`` (parity mode,
    witness type 6), ``RecoveryError``, ``RefineError``, ``RoundingError``, ``RegionError``
    (a region point outside every region, on a facet, two names in one region, or a region
    without a point), or ``MeshError`` for an internal failure; all are ``ValueError``.
    """
    threads = _threads(threads)
    kernel = _require()
    if domain not in ("regions", "parity"):
        raise ValueError("domain must be 'regions' or 'parity'")
    def _number(value):
        return isinstance(value, (int, float, np.integer, np.floating)) and not isinstance(value, bool)

    region_h = None
    size_fn = None
    if h_field is not None:
        if not callable(h_field):
            raise ValueError(f"h_field must be a function of an (n, 3) array of points, got {h_field!r}")
        if callable(h):
            raise ValueError("h is a function already; give one function, as h or as h_field")
    if callable(h):
        size_fn, h = h, None
    elif isinstance(h, Mapping):
        if region_points is None:
            raise ValueError("h as a mapping of region names needs region_points")
        region_h = dict(h)
        for key, value in region_h.items():
            if not (_number(value) and math.isfinite(value) and value > 0):
                raise ValueError(f"h[{key!r}] must be a finite number > 0, got {value!r}")
        h = None
    for name, value in (("h", h), ("ratio", ratio)):
        if value is not None and not (_number(value) and math.isfinite(value) and value > 0):
            raise ValueError(f"{name} must be a finite number > 0 or None, got {value!r}")
    if not (isinstance(alpha, (int, float, np.integer, np.floating)) and math.isfinite(alpha) and alpha > 0):
        raise ValueError(f"alpha must be a finite number > 0, got {alpha!r}")
    if isinstance(max_points, bool) or not isinstance(max_points, (int, np.integer)) or max_points < 0:
        raise ValueError(f"max_points must be an integer >= 0, got {max_points!r}")
    p = _points(points)
    s = np.ascontiguousarray(np.asarray(np.zeros((0, 2)) if segments is None else segments,
                                        dtype="<i8").reshape(-1, 2))
    names, seed_xyz, seed_label = [], [], []
    if region_points is not None:
        if domain != "regions":
            raise ValueError("region_points needs domain='regions'")
        for item in region_points:
            try:
                point, name = item
            except (TypeError, ValueError):
                raise ValueError("region_points holds (point, name) pairs") from None
            xyz = np.asarray(point, dtype=np.float64).reshape(-1)
            if xyz.shape != (3,) or not np.isfinite(xyz).all():
                raise ValueError(f"a region point must be 3 finite coordinates, got {point!r}")
            if name is not None and not isinstance(name, str):
                raise ValueError(f"a region name must be a string or None (a hole), got {name!r}")
            if name is not None and name not in names:
                names.append(name)
            seed_xyz.append(xyz)
            seed_label.append(-1 if name is None else names.index(name))
        if not seed_xyz:
            raise ValueError("region_points is empty")
    label_h = None
    if region_h is not None:
        unknown = sorted(set(region_h) - set(names), key=str)
        missing = [n for n in names if n not in region_h]
        if unknown or missing:
            raise ValueError(f"h names regions {names!r}; unknown {unknown!r}, missing {missing!r}")
        label_h = [float(region_h[n]) for n in names]
    locked = None
    if locked_facets is not None:
        locked = []
        for fi in locked_facets:
            if isinstance(fi, bool) or not isinstance(fi, (int, np.integer)) or not 0 <= fi < len(facets):
                raise ValueError(f"locked_facets holds facet indices in [0, {len(facets)}), got {fi!r}")
            locked.append(int(fi))
        locked = sorted(set(locked))
    if h is None and label_h:
        # the kernel refines when its h is positive: with sizes per region only (and no
        # ratio or field) it got 0 and returned the recovered mesh unrefined; every named
        # region has its own size, so this number is a fallback that no region uses
        h = max(label_h)
    size_field = None
    if h_field is not None:
        # the region sizes (h or its mapping) stay; the field caps them pointwise
        size_field, largest = _size_field(h_field, p)
        if h is None:
            h = largest
    elif size_fn is not None:
        size_field, h = _size_field(size_fn, p)
    f = [[np.ascontiguousarray(lp, dtype="<i8").tobytes() for lp in facet] for facet in facets]
    seeds = ((np.ascontiguousarray(seed_xyz, dtype="<f8").tobytes(),
              np.ascontiguousarray(seed_label, dtype="<i8").tobytes()) if seed_xyz else (None, None))
    try:
        out, stats = kernel.mesh_plc(p.tobytes(), s.tobytes(), f, domain, max_depth, *seeds, float(h or 0.0),
                                     float(ratio or 0.0), float(alpha), int(max_points), label_h, locked,
                                     size_field, threads)
    except ValueError as e:
        if len(e.args) == 4:  # the kernel's PLC check, as in check_plc
            msg, wtype, wkind, wids = e.args
            raise InvalidPLC(msg, wtype, _witness(wtype, wkind, list(wids), p)) from None
        if len(e.args) != 3:
            raise
        kind, msg, ids = e.args
        if kind == "NotClosed":
            raise NotClosed(msg, {"type": 6, "segment": (int(ids[0]), int(ids[1])),
                                  "facets": tuple(int(x) for x in ids[2:])}) from None
        if kind == "RegionSeed":
            raise RegionError(msg) from None
        cls = {"RecoveryFail": RecoveryError, "RoundingFail": RoundingError,
               "RefineFail": RefineError}.get(kind, MeshError)
        raise cls(msg) from None

    def i64(b, *shape):
        return np.frombuffer(b, dtype="<i8").reshape(*shape).astype(np.int64)

    nodes = np.frombuffer(out[0], dtype="<f8").reshape(-1, 3).astype(np.float64)
    tets, regions = i64(out[1], -1, 4), i64(out[2], -1)
    bfacet, bfaces = i64(out[3], -1), i64(out[4], -1, 3)
    ipair, ifaces = i64(out[5], -1, 2), i64(out[6], -1, 3)
    ffacet, ffaces = i64(out[7], -1), i64(out[8], -1, 3)
    # the faces of each facet in their order (a stable sort by facet, then split; a mask
    # per facet would cost the number of facets times the number of faces)
    order = np.argsort(bfacet, kind="stable")
    keys, starts = np.unique(bfacet[order], return_index=True)
    boundary = {int(k): bfaces[part] for k, part in zip(keys, np.split(order, starts[1:]))}
    interfaces = {}
    for (a, b), face in zip(ipair.tolist(), ifaces):
        interfaces.setdefault((a, b), []).append(face)
    order = np.argsort(ffacet, kind="stable")
    counts = np.bincount(ffacet, minlength=len(facets)) if len(ffacet) else np.zeros(len(facets), dtype=np.int64)
    facet_faces = np.split(ffaces[order], np.cumsum(counts)[:-1])
    return {"nodes": nodes, "tetrahedra": tets, "regions": regions,
            "region_names": names if names else [f"region {i}" for i in range(stats["region_count"])],
            "boundary_faces": boundary, "boundary_nodes": {k: np.unique(v) for k, v in boundary.items()},
            "interfaces": {k: np.array(v, dtype=np.int64).reshape(-1, 3) for k, v in interfaces.items()},
            "facet_faces": facet_faces, "node_source": i64(out[9], -1), "stats": stats}


def delaunay(points, order=None) -> tuple[np.ndarray, np.ndarray, dict]:
    """Delaunay tetrahedralization of ``points`` (n, 3).

    Returns ``(tetrahedra, vertex_of, stats)``: positively oriented tetrahedra (T, 4)
    int64 indexing ``points``; for each point the index of the equal point that is
    the vertex (the lowest index of its group), and the kernel counters. Ties of
    cospherical points are broken by a symbolic perturbation ordered by point index,
    so the result does not depend on the insertion order. ``order`` (a permutation of
    the indices) fixes the insertion order; by default a biased randomized order
    with Hilbert rounds is used.
    """
    kernel = _require()
    p = _points(points)
    o = None if order is None else np.ascontiguousarray(order, dtype="<i8").tobytes()
    tets, vertex_of, stats = kernel.delaunay(p.tobytes(), o)
    # astype copies into a writable native int64 array (the bytes are read-only)
    return (np.frombuffer(tets, dtype="<i8").reshape(-1, 4).astype(np.int64),
            np.frombuffer(vertex_of, dtype="<i8").astype(np.int64), stats)


def verify_delaunay(points, tetrahedra) -> dict:
    """Check that ``tetrahedra`` is the Delaunay tetrahedralization of the distinct
    ``points`` under the index-ordered perturbation, from the arrays alone, with exact
    predicates. Raises ``ValueError`` naming the first violation; returns counts."""
    kernel = _require()
    p = _points(points)
    t = np.ascontiguousarray(tetrahedra, dtype="<i8")
    if t.ndim != 2 or t.shape[1] != 4:
        raise ValueError(f"tetrahedra must have shape (T, 4), got {t.shape}")
    return kernel.verify_delaunay(p.tobytes(), t.tobytes())


class FacetTriangulation(NamedTuple):
    """The result of ``triangulate_facet``: ``triangles`` (T, 3) int64 indices into the
    points, wound like the outer loop, and ``axis``, the coordinate dropped for the
    in-plane predicates."""

    triangles: np.ndarray
    axis: int


def thicken(nodes, tetrahedra, regions, skin, curved_edges=(), middles=(), least_volume=0.0, keep=None):
    """See ``meshloom.thicken``."""
    k = _require()
    x = np.ascontiguousarray(nodes, dtype="<f8").reshape(-1, 3)
    t = np.ascontiguousarray(tetrahedra, dtype="<i8").reshape(-1, 4)
    r = np.ascontiguousarray(regions, dtype="<i8").reshape(-1)
    s = np.ascontiguousarray(skin, dtype="<i8").reshape(-1, 3)
    e = np.ascontiguousarray(curved_edges, dtype="<i8").reshape(-1, 2)
    m = np.ascontiguousarray(middles, dtype="<f8").reshape(-1, 3)
    if not np.isfinite(x).all() or not np.isfinite(m).all():
        raise ValueError("nodes and middles must be finite")
    y, cells, region, (flips, added, moves, left) = k.thicken(x.tobytes(), t.tobytes(), r.tobytes(), s.tobytes(), e.tobytes(), m.tobytes(),
                                                      _least_volume(least_volume, r), len(x) if keep is None else int(keep))
    return (np.frombuffer(y, "<f8").reshape(-1, 3).copy(), np.frombuffer(cells, "<i8").reshape(-1, 4).astype(np.int64),
            np.frombuffer(region, "<i8").astype(np.int64), {"flips": flips, "nodes": added, "moves": moves, "left": left})


def unfold(nodes, tetrahedra, regions, facet_faces, free, curved_edges, middles, least_volume=0.0):
    """See ``meshloom.unfold``."""
    k = _require()
    x = np.ascontiguousarray(nodes, dtype="<f8").reshape(-1, 3)
    t = np.ascontiguousarray(tetrahedra, dtype="<i8").reshape(-1, 4)
    r = np.ascontiguousarray(regions, dtype="<i8").reshape(-1)
    faces = [np.asarray(f, dtype="<i8").reshape(-1, 3) for f in facet_faces]
    f = np.concatenate(faces) if faces else np.zeros((0, 3), "<i8")
    of = np.repeat(np.arange(len(faces), dtype="<i8"), [len(q) for q in faces])
    e = np.ascontiguousarray(curved_edges, dtype="<i8").reshape(-1, 2)
    m = np.ascontiguousarray(middles, dtype="<f8").reshape(-1, 3)
    if not np.isfinite(x).all() or not np.isfinite(m).all():
        raise ValueError("nodes and middles must be finite")
    found = k.unfold(x.tobytes(), t.tobytes(), r.tobytes(), f.tobytes(), of.tobytes(), [bool(v) for v in free], e.tobytes(), m.tobytes(),
                     _least_volume(least_volume, r))
    if found is None:
        return None
    y, cells, region, f, of, (flips, added, left) = found
    f, of = np.frombuffer(f, "<i8").reshape(-1, 3).astype(np.int64), np.frombuffer(of, "<i8")
    order = np.argsort(of, kind="stable")
    cut = np.searchsorted(of[order], np.arange(1, len(faces)))
    return (np.frombuffer(y, "<f8").reshape(-1, 3).copy(), np.frombuffer(cells, "<i8").reshape(-1, 4).astype(np.int64),
            np.frombuffer(region, "<i8").astype(np.int64), np.split(f[order], cut), {"flips": flips, "nodes": added, "left": left})


def _least_volume(least, regions):
    count = int(regions.max()) + 1 if len(regions) else 0
    return (np.full(count, float(least)) if np.ndim(least) == 0 else np.asarray(least, dtype=float)).tolist()


def triangulate_facet(points, loops) -> FacetTriangulation:
    """Constrained Delaunay triangulation of one planar facet.

    ``loops`` lists index arrays into ``points``: the outer loop first, then holes,
    combined by the even-odd rule. The points must be exactly coplanar; loops must be
    simple and must not touch. Returns ``FacetTriangulation(triangles, axis)``: triangles
    (T, 3) wound like the outer loop, and the coordinate axis dropped for the in-plane
    predicates. Ties of cocircular points are broken by the same index-ordered
    perturbation as ``delaunay``.

    Raises ``InvalidPLC`` for an input the import validity rule refuses, with
    ``witness`` ``{"type": 1, "vertex": i}`` (a coordinate outside the kernel's range),
    ``{"type": 2, "facet": 0}`` (a point repeated in the loops) or ``{"type": 3,
    "facet": 0}`` (a loop with fewer than 3 points, points off the plane, a collinear or
    zero-area facet, loops that cross or touch), and ``ValueError`` for malformed input
    (no loops, an index that does not exist).
    """
    kernel = _require()
    p = _points(points)
    lp = [np.ascontiguousarray(x, dtype="<i8").tobytes() for x in loops]
    try:
        tris, axis = kernel.triangulate_facet(p.tobytes(), lp)
    except ValueError as e:
        if len(e.args) == 4:
            msg, wtype, kind, ids = e.args
            if wtype is None:
                raise ValueError(msg) from None
            raise InvalidPLC(msg, wtype, _witness(wtype, kind, list(ids), p)) from None
        raise
    return FacetTriangulation(np.frombuffer(tris, dtype="<i8").reshape(-1, 3).astype(np.int64), axis)


class InvalidPLC(ValueError):
    """A refused PLC. ``witness_type`` is the type of the import validity rule the
    refusal is a witness of (0 no facets, 1 a coordinate outside the kernel's range,
    2 a repeated vertex in a facet, 3 a degenerate, non-planar or non-simple facet,
    4 two facets with the same vertices, 5 two cells whose intersection is not a union
    of cells), or ``None`` for malformed arrays (an index that does not exist,
    coincident points).

    ``witness`` names what can be checked, or is ``None``: ``{"type": 0, "reason":
    "no facets"}``, ``{"type": 1, "vertex": i}``, ``{"type": 2 or 3, "facet": f}``,
    ``{"type": 4, "facets": (f, g)}`` or ``{"type": 5, "cells": (c, d), "point": p}``,
    where ``p`` is an exact point (three ``Fraction``) in both cells that lies in no
    cell contained in both. A cell is ``("facet", f)``, or ``("segment", (u, v))`` for
    a free segment that lies in no facet; when both are facets, ``"facets": (f, g)``
    repeats them."""

    def __init__(self, message: str, witness_type: int | None, witness: dict | None = None):
        super().__init__(message)
        self.witness_type = witness_type
        self.witness = witness


class MeshError(ValueError):
    """``mesh_plc`` produced no mesh for a PLC that passed ``check_plc``. ``kind`` is
    ``"NotClosed"``, ``"RecoveryFail"``, ``"RoundingFail"`` or ``"Internal"``."""

    kind = "Internal"


class NotClosed(MeshError):
    """With ``domain="parity"``: the surface is not closed. ``witness`` is ``{"type": 6,
    "segment": (u, v), "facets": (f, ...)}``: the elementary segment between input points
    u and v (a piece of a facet boundary) lies on the boundary of an odd number of facets
    (witness type 6 of the C14 validity rule)."""

    kind = "NotClosed"

    def __init__(self, message: str, witness: dict):
        super().__init__(message)
        self.witness = witness


class RecoveryError(MeshError):
    """Boundary recovery failed (a cavity without a filling, the depth limit)."""

    kind = "RecoveryFail"


class RefineError(MeshError):
    """Refinement failed: the point cap was reached, or an insertion failed."""

    kind = "RefineFail"


class RoundingError(MeshError):
    """Rounding to doubles made points equal or tetrahedra that repair cannot fix."""

    kind = "RoundingFail"


class RegionError(ValueError):
    """``region_points`` does not name the regions: a point outside every region or on a
    facet between regions, two names (or a name and a hole) in one region, or a region
    without a point. The message says which and where."""


def _sub(a, b):
    return [x - y for x, y in zip(a, b)]


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _seg_tri_points(a, b, t):
    """Endpoints of the exact intersection of segment a-b with the closed triangle t
    (Fraction coordinates); empty when they do not meet."""
    nrm = _cross(_sub(t[1], t[0]), _sub(t[2], t[0]))
    oa, ob = _dot(nrm, _sub(a, t[0])), _dot(nrm, _sub(b, t[0]))
    k = max(range(3), key=lambda i: abs(nrm[i]))  # dropped axis
    i, j = [(1, 2), (2, 0), (0, 1)][k]

    def o2(p, q, r):
        return (q[i] - p[i]) * (r[j] - p[j]) - (q[j] - p[j]) * (r[i] - p[i])

    sigma = 1 if o2(*t) > 0 else -1

    def at(s):
        return [x + s * (y - x) for x, y in zip(a, b)]

    if oa == 0 and ob == 0:  # coplanar: clip the parameter interval by the three edges
        lo, hi = Fraction(0), Fraction(1)
        for p, q in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            f0, f1 = sigma * o2(p, q, a), sigma * o2(p, q, b)
            if f0 < 0 and f1 < 0:
                return []
            if f0 < 0:
                lo = max(lo, f0 / (f0 - f1))
            elif f1 < 0:
                hi = min(hi, f0 / (f0 - f1))
        return [] if lo > hi else [at(lo), at(hi)]
    if (oa > 0 and ob > 0) or (oa < 0 and ob < 0):
        return []
    p = at(oa / (oa - ob))
    inside = all(sigma * o2(u, v, p) >= 0 for u, v in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])))
    return [p] if inside else []


def _witness_point(kind, ids, pts):
    """The exact witness point of a type-5 refusal from the pieces the kernel names."""
    q = [[Fraction(float(c)) for c in pts[v]] for v in ids]

    def mean(ps):
        return [sum(c) / len(ps) for c in zip(*ps)] if ps else None

    if kind == "centroid":
        return mean(q)
    if kind == "segseg":
        a, b, c, d = q
        d1, d2 = _sub(b, a), _sub(d, c)
        n = _cross(d1, d2)
        s = _dot(_cross(_sub(c, a), d2), n) / _dot(n, n)
        return [x + s * y for x, y in zip(a, d1)]
    if kind == "segtri":
        return mean(_seg_tri_points(q[0], q[1], q[2:]))
    if kind == "tritri":
        t, u = q[:3], q[3:]
        ps = []
        for x, y in ((t, u), (u, t)):
            for m in range(3):
                ps += _seg_tri_points(x[m], x[(m + 1) % 3], y)
        return mean(ps)
    return None


def _witness(wtype, kind, ids, pts):
    if wtype is None or not kind:
        return None
    if kind == "no facets":
        return {"type": 0, "reason": "no facets"}
    if kind == "vertex":
        return {"type": wtype, "vertex": ids[0]}
    if kind == "facet":
        return {"type": wtype, "facet": ids[0]}
    if kind == "facets":
        return {"type": wtype, "facets": (ids[0], ids[1])}
    point = _witness_point(kind, ids[4:], pts)
    if point is None:
        return None
    cells = [("facet", b) if a == -1 else ("segment", (a, b)) for a, b in (ids[0:2], ids[2:4])]
    w = {"type": wtype, "cells": tuple(cells), "point": tuple(point)}
    if all(kind == "facet" for kind, _ in cells):
        w["facets"] = (cells[0][1], cells[1][1])
    return w


def check_plc(points, segments, facets) -> dict:
    """Exact validity check of a piecewise linear complex.

    ``segments`` (m, 2) and ``facets`` (a list of facets, each a list of loops of point
    indices, outer loop first) describe the PLC; every loop edge is an edge too. Valid
    means: distinct points in the kernel's range, exactly planar facets with simple
    loops, and every two cells (points, edges, facets) meeting in a union of cells. So
    a point may lie inside an edge or a facet (a T-junction), an edge inside a facet,
    and a facet inside a coplanar facet; crossings, piercings, partial collinear
    overlaps and coplanar overlaps that no cell of both covers are refused.

    Raises ``InvalidPLC`` naming the first violation, with a witness that can be
    checked independently. Returns the edges, the elementary
    sub-segments (edges split at the points on them), the facet triangles (each facet
    triangulated with the points and sub-segments on it) with the facet of each, the
    sub-segments on the boundary of an odd number of facets (empty when the PLC is
    closed) and the number of candidate pairs tested.
    """
    kernel = _require()
    p = _points(points)
    s = np.ascontiguousarray(np.asarray(segments, dtype="<i8").reshape(-1, 2))
    f = [[np.ascontiguousarray(lp, dtype="<i8").tobytes() for lp in facet] for facet in facets]
    try:
        seg, sub, tris, owner, opened, pairs = kernel.check_plc(p.tobytes(), s.tobytes(), f)
    except ValueError as e:
        if len(e.args) == 4:
            msg, wtype, kind, ids = e.args
            raise InvalidPLC(msg, wtype, _witness(wtype, kind, list(ids), p)) from None
        raise

    def pairs_of(b):
        return np.frombuffer(b, dtype="<i8").reshape(-1, 2).astype(np.int64)

    return {"segments": pairs_of(seg), "subsegments": pairs_of(sub),
            "triangles": np.frombuffer(tris, dtype="<i8").reshape(-1, 3).astype(np.int64),
            "triangle_facet": np.frombuffer(owner, dtype="<i8").astype(np.int64),
            "open_subsegments": pairs_of(opened), "pairs_tested": pairs}
