# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Derived values of a saved result: point probes, integrals, averages, extrema, fluxes and plane sections.

One API for every result layout whose ``fields.npz`` holds ``node_coordinates`` with ``triangles`` ((T, 3) P1
or (T, 6) P2) or ``tetrahedra`` ((T, 4) P1 or (T, 10) P2), reading only ``fields.npz`` and ``summary.json``:

- a field is a saved array whose ``field_locations`` entry is ``nodes`` (a nodal P1 or P2 field) or the cells
  (``triangle_centroids``, ``tetrahedron_centroids``, ``triangles``, ``tetrahedra``: constant per element); a
  transient result's fields are taken at ``time_index`` (default the last stored time);
- regions are ``triangle_regions`` / ``tetrahedron_regions`` with the summary's ``region_names``;
- a planar 2D integral is per unit depth; an axisymmetric layout ((r, z) points) is integrated over the full
  revolution, with the weight 2 pi r;
- every length is in metres and every value in the field's SI unit.

``evaluate(result, requests)`` answers a list of requests (the ``results.derived`` entries of a document, in SI):

- ``probe``: ``points`` (P, d); a nodal field interpolated in the element that holds the point (P1 linear, P2 the
  6- or 10-node basis), a cell field the value of that element. Tetrahedra are located by galerkin's
  ``coupling.transfer3d.locate``: of the elements holding a point (barycentric coordinates >= -1e-12), the one it is
  deepest in, then the lowest index; triangles by the same rule. A point outside every element is refused.
- ``integral`` / ``average``: over the domain or ``regions``, with quadrature exact for the field as represented
  (P1, P2 and cell fields; times r in an axisymmetric layout); ``field`` ``"1"`` integrates the constant 1.
- ``maximum`` / ``minimum``: over the nodal values (P1, P2) or the cell values of the selected elements, with where.
- ``flux``: the normal component of a vector field through ``region_boundary`` (outward), ``interface`` [a, b] (from a
  to b), ``exterior`` (outward; optionally limited to ``regions``, and to the connected exterior surfaces nearest to
  ``points``) or a ``plane`` {point, normal} (optionally within ``regions``), integrated exactly for
  the field as represented on each flat face, edge or cut. A face lying in a cutting plane is taken once: from the
  element on the side the normal points to, or from the only element that has it.
- ``section`` (3D): the plane's cut through the elements, written to ``output`` as VTU (needs ``simcase[export]``):
  exact for P1 fields; a P2 field is cut on the 8 linear sub-tetrahedra of each 10-node tetrahedron, so it is exact
  at the P2 nodes and linear between them.

A vector field needs a ``component`` (its ``field_components`` names, or ``x``, ``y``, ``z``, ``magnitude``) for
everything but probes, fluxes and sections; the magnitude of a nodal vector field is only offered for maxima and
minima (it is not a polynomial). Complex fields, the edge-element layouts (cavity, driven guide, modes, eddy current,
TM0) and anything not described here are refused by name (``ValueError``).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

__all__ = ["DerivedError", "SavedResult", "load_result", "evaluate", "requests_of", "resolve_requests", "attach",
           "format_lines",
           "REQUEST_TYPES", "EDGE_ELEMENT_LAYOUTS"]

REQUEST_TYPES = ("probe", "integral", "average", "maximum", "minimum", "flux", "section")
#: layouts of results held in edge elements or as centroid samples only: refused by name
EDGE_ELEMENT_LAYOUTS = ("cavity3d-edge", "em-driven3d", "em-modes2d", "em-eddy-axisymmetric", "em-tm0-axisymmetric")
_CELL_LOCATIONS = ("triangle_centroids", "tetrahedron_centroids", "triangles", "tetrahedra")
#: barycentric coordinates down to this count as inside (galerkin coupling.transfer3d.EPS)
INSIDE = -1e-12
#: P2 edge nodes: vertices 0..k then the midpoints of these local edges (galerkin's ordering)
TET10_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
TRI6_EDGES = ((0, 1), (1, 2), (2, 0))
#: the 8 linear sub-tetrahedra of a 10-node tetrahedron (local node numbers), diagonal 6-8 (edges 20 and 13)
TET10_SUBTETS = ((0, 4, 6, 7), (4, 1, 5, 8), (6, 5, 2, 9), (7, 8, 9, 3),
                 (6, 8, 4, 5), (6, 8, 5, 9), (6, 8, 9, 7), (6, 8, 7, 4))
#: Dunavant's 7-point rule, exact for degree 5 on a triangle: (barycentric coordinates, weight)
_A, _B = 0.059715871789770, 0.470142064105115
_C, _D = 0.797426985353087, 0.101286507323456
_DUNAVANT7 = ([(1 / 3, 1 / 3, 1 / 3)] + [(_A, _B, _B), (_B, _A, _B), (_B, _B, _A)]
              + [(_C, _D, _D), (_D, _C, _D), (_D, _D, _C)],
              [0.225] + [0.132394152788506] * 3 + [0.125939180544827] * 3)


class DerivedError(ValueError):
    """A derived-value request that cannot be answered; the message names the request and the cause."""


@dataclass
class SavedResult:
    """A saved result read for derived values: ``nodes`` (N, d) in m, ``elements`` (E, k), ``dim`` 2 or 3, ``order``
    1 or 2, ``axisymmetric``, ``regions`` (E,) or None with ``region_names``, ``arrays`` and ``summary``."""

    directory: Path | None
    arrays: dict
    summary: dict
    layout: str
    nodes: np.ndarray
    elements: np.ndarray
    dim: int
    order: int
    axisymmetric: bool
    regions: np.ndarray | None
    region_names: list = field(default_factory=list)
    _cache: dict = field(default_factory=dict, repr=False)

    @property
    def corners(self) -> np.ndarray:
        return self.elements[:, :self.dim + 1]


def load_result(path) -> SavedResult:
    """A saved result from its directory (``fields.npz`` and ``summary.json``) or its ``fields.npz``."""
    path = Path(path)
    directory = path if path.is_dir() else path.parent
    fields_path = directory / "fields.npz" if path.is_dir() else path
    if not fields_path.exists():
        raise DerivedError(f"{directory}: no fields.npz (run the document with results.save_fields true)")
    with np.load(fields_path, allow_pickle=False) as archive:
        arrays = {key: archive[key] for key in archive.files}
    summary_path = directory / "summary.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8")) if summary_path.exists() else {}
    return from_arrays(arrays, summary, directory)


def from_arrays(arrays, summary, directory=None) -> SavedResult:
    """A ``SavedResult`` from in-memory saved arrays and summary (as ``fields.npz`` and ``summary.json`` hold them)."""
    layout = str(arrays.get("field_layout", summary.get("field_layout", "")))
    if any(layout.startswith(prefix) for prefix in EDGE_ELEMENT_LAYOUTS):
        raise DerivedError(f"layout {layout!r} holds edge-element or centroid-sample fields; derived values are offered "
                           f"for nodal P1/P2 and cell fields on triangles and tetrahedra only")
    if "node_coordinates" not in arrays or not ({"triangles", "tetrahedra"} & set(arrays)):
        raise DerivedError(f"layout {layout!r} has no node_coordinates with triangles or tetrahedra")
    nodes = np.asarray(arrays["node_coordinates"], dtype=float)
    if "tetrahedra" in arrays:
        elements, dim = np.asarray(arrays["tetrahedra"], dtype=np.int64), 3
        orders = {4: 1, 10: 2}
        regions = arrays.get("tetrahedron_regions")
    else:
        elements, dim = np.asarray(arrays["triangles"], dtype=np.int64), 2
        orders = {3: 1, 6: 2}
        regions = arrays.get("triangle_regions")
    if elements.ndim != 2 or elements.shape[1] not in orders or nodes.ndim != 2 or nodes.shape[1] != dim:
        raise DerivedError(f"layout {layout!r}: elements of shape {elements.shape} and nodes of shape {nodes.shape} are "
                           f"not {dim}D P1 or P2")
    components = summary.get("field_components", {}).get("node_coordinates")
    axisymmetric = list(components or []) == ["r", "z"] or "axisymmetric" in layout
    names = list(summary.get("region_names") or [])
    if regions is not None:
        regions = np.asarray(regions, dtype=np.int64)
        if not names:
            names = [f"region{i}" for i in range(int(regions.max()) + 1)]
    return SavedResult(Path(directory) if directory else None, arrays, summary, layout, nodes, elements, dim,
                       orders[elements.shape[1]], axisymmetric, regions, names)


# ---- fields ------------------------------------------------------------------------------------------------

def _stored_times(result):
    for key in ("time", "times"):
        values = result.arrays.get(key)
        if values is not None and np.ndim(values) == 1:
            return np.asarray(values, dtype=float)
    return None


def _field(result, request, name, time_index):
    """``(location, values (n,) or (n, c), unit, component names)`` of a field at one stored time."""
    where = f"request {request!r}"
    if name == "1":
        return "cells", np.ones(len(result.elements)), "1", None
    locations = result.summary.get("field_locations", {})
    if name not in result.arrays or name not in locations:
        available = sorted(k for k, v in locations.items()
                           if k in result.arrays and (v == "nodes" or v in _CELL_LOCATIONS) and k != "node_coordinates")
        raise DerivedError(f"{where}: unknown field {name!r}; the fields of this result are {available}")
    location = locations[name]
    if location == "nodes" and name != "node_coordinates":
        kind, count = "nodes", len(result.nodes)
    elif location in _CELL_LOCATIONS and name not in ("triangles", "tetrahedra"):
        kind, count = "cells", len(result.elements)
    else:
        raise DerivedError(f"{where}: field {name!r} is located at {location!r}; derived values take fields at nodes or "
                           f"cells only")
    values = np.asarray(result.arrays[name])
    if values.dtype.kind == "c":
        raise DerivedError(f"{where}: field {name!r} is complex; derived values take real fields only")
    if values.dtype.kind not in "iuf":
        raise DerivedError(f"{where}: field {name!r} is not numeric")
    if values.shape[:1] != (count,):
        times = _stored_times(result)
        axis = result.summary.get("field_time_axes", {}).get(name, "time")
        offset = 1 if axis == "time[1:]" else 0
        if times is None or values.ndim < 2 or values.shape[1] != count or values.shape[0] != len(times) - offset:
            raise DerivedError(f"{where}: field {name!r} of shape {values.shape} is not one value per {kind[:-1]}")
        index = len(times) - 1 if time_index is None else int(time_index)
        if index < 0:
            index += len(times)
        if not offset <= index < len(times):
            raise DerivedError(f"{where}: time_index {time_index} is outside the stored times "
                               f"{offset}..{len(times) - 1} of {name!r}")
        values = values[index - offset]
    elif time_index not in (None, -1, 0) and _stored_times(result) is not None:
        pass  # a static field of a transient result is the same at every time
    unit = result.summary.get("field_units", {}).get(name, "1")
    names = result.summary.get("field_components", {}).get(name)
    return kind, values.astype(float), unit, names


def _component(values, names, component, request, name, allow_nodal_magnitude, kind):
    where = f"request {request!r}"
    if values.ndim == 1:
        if component not in (None, "value"):
            raise DerivedError(f"{where}: field {name!r} is a scalar; it has no component {component!r}")
        return values
    width = values.shape[1]
    labels = list(names) if names and len(names) == width else ["x", "y", "z"][:width]
    if component is None:
        raise DerivedError(f"{where}: field {name!r} has {width} components {labels}; give component (one of them or "
                           f"magnitude)")
    if component == "magnitude":
        if kind == "nodes" and not allow_nodal_magnitude:
            raise DerivedError(f"{where}: the magnitude of the nodal vector field {name!r} is not a polynomial; it is "
                               f"offered for maximum and minimum only")
        return np.linalg.norm(values, axis=1)
    for options in (labels, ["x", "y", "z"][:width]):
        if component in options:
            return values[:, options.index(component)]
    raise DerivedError(f"{where}: field {name!r} has no component {component!r}; its components are {labels}")


def _selected(result, request, regions):
    """Indices of the elements of ``regions`` (all when None)."""
    if regions is None:
        return np.arange(len(result.elements))
    if result.regions is None:
        raise DerivedError(f"request {request!r}: this result has no regions; leave regions out")
    names = [regions] if isinstance(regions, str) else list(regions)
    unknown = [n for n in names if n not in result.region_names]
    if unknown:
        raise DerivedError(f"request {request!r}: unknown region {unknown[0]!r}; the regions are {result.region_names}")
    ids = [result.region_names.index(n) for n in names]
    return np.flatnonzero(np.isin(result.regions, ids))


# ---- shape functions and location ----------------------------------------------------------------------------

def _basis(order, dim, bary):
    """Shape function values (P, nodes per element) at barycentric coordinates (P, dim + 1)."""
    if order == 1:
        return bary
    edges = TET10_EDGES if dim == 3 else TRI6_EDGES
    vertex = bary * (2 * bary - 1)
    edge = np.column_stack([4 * bary[:, a] * bary[:, b] for a, b in edges])
    return np.hstack([vertex, edge])


def _barycentric(result, element_ids, points):
    """Barycentric coordinates of ``points`` (P, d) in the corner simplices ``element_ids`` (P,)."""
    corners = result.nodes[result.corners[element_ids]]                   # (P, d+1, d)
    edges = corners[:, 1:, :] - corners[:, :1, :]                          # (P, d, d)
    lam = np.linalg.solve(np.transpose(edges, (0, 2, 1)), (points - corners[:, 0, :])[..., None])[..., 0]
    return np.column_stack([1.0 - lam.sum(axis=1), lam])


def _locate(result, points):
    """The element holding each point (-1 outside): galerkin's rule (deepest, then the lowest index)."""
    points = np.asarray(points, dtype=float).reshape(-1, result.dim)
    if result.dim == 3:
        from galerkin.coupling.transfer3d import SourceIndex, locate
        from galerkin.mesh3d import Mesh3D
        index = result._cache.get("index")
        if index is None:
            index = result._cache["index"] = SourceIndex(Mesh3D(result.nodes, result.corners.copy()))
        return np.asarray(locate(index.mesh, points, index=index).tet, dtype=np.int64)
    return _locate_triangles(result, points)


def _locate_triangles(result, points):
    grid = result._cache.get("grid2d")
    corners = result.nodes[result.corners]                                 # (T, 3, 2)
    if grid is None:
        lo, hi = corners.min(axis=1), corners.max(axis=1)
        box_lo, box_hi = lo.min(axis=0), hi.max(axis=0)
        cells = max(1, int(math.sqrt(len(corners))))
        size = np.maximum((box_hi - box_lo) / cells, 1e-300)
        i0 = np.clip(((lo - box_lo) / size).astype(int), 0, cells - 1)
        i1 = np.clip(((hi - box_lo) / size).astype(int), 0, cells - 1)
        buckets = {}
        for t in range(len(corners)):
            for a in range(i0[t, 0], i1[t, 0] + 1):
                for b in range(i0[t, 1], i1[t, 1] + 1):
                    buckets.setdefault((a, b), []).append(t)
        grid = result._cache["grid2d"] = (box_lo, size, cells, {k: np.array(v) for k, v in buckets.items()})
    box_lo, size, cells, buckets = grid
    out = np.full(len(points), -1, dtype=np.int64)
    for p, point in enumerate(points):
        key = tuple(np.clip(((point - box_lo) / size).astype(int), 0, cells - 1))
        candidates = buckets.get(key)
        if candidates is None:
            continue
        bary = _barycentric(result, candidates, np.repeat(point[None], len(candidates), axis=0))
        depth = bary.min(axis=1)
        inside = depth >= INSIDE
        if not inside.any():
            continue
        best = depth[inside].max()
        tied = candidates[inside][np.abs(depth[inside] - best) <= -INSIDE]
        out[p] = int(tied.min())
    return out


# ---- quadrature ------------------------------------------------------------------------------------------------

def _measures(result, ids):
    corners = result.nodes[result.corners[ids]]
    edges = corners[:, 1:, :] - corners[:, :1, :]
    return np.abs(np.linalg.det(edges)) / (6.0 if result.dim == 3 else 2.0)


def _element_integrals(result, ids, kind, values):
    """Exact integral of the field over each element in ``ids`` (times 2 pi r when axisymmetric)."""
    measure = _measures(result, ids)
    if result.axisymmetric:
        bary = np.array(_DUNAVANT7[0])
        weights = np.array(_DUNAVANT7[1])
        corners = result.nodes[result.corners[ids]]                         # (E, 3, 2)
        r = np.einsum("qv,evj->eqj", bary, corners)[..., 0]                 # (E, Q)
        if kind == "cells":
            f = np.repeat(values[ids][:, None], len(weights), axis=1)
        else:
            f = np.einsum("qn,en->eq", _basis(result.order, 2, bary), values[result.elements[ids]])
        return 2 * np.pi * measure * np.einsum("q,eq->e", weights, f * r)
    if kind == "cells":
        return measure * values[ids]
    nodal = values[result.elements[ids]]
    if result.order == 1:
        return measure * nodal.mean(axis=1)
    if result.dim == 3:
        return measure * (-nodal[:, :4].sum(axis=1) / 20 + nodal[:, 4:].sum(axis=1) / 5)
    return measure * nodal[:, 3:].sum(axis=1) / 3


# ---- faces and cuts ------------------------------------------------------------------------------------------

def _faces(result):
    """All element faces (3D: triangles, 2D: edges): (element, local corner indices) with outward unit normals."""
    cached = result._cache.get("faces")
    if cached is not None:
        return cached
    d = result.dim
    local = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]] if d == 3 else [[1, 2], [0, 2], [0, 1]])
    corners = result.corners
    owner = np.repeat(np.arange(len(corners)), d + 1)
    nodes_of = corners[:, local].reshape(-1, d)
    key = np.sort(nodes_of, axis=1)
    _, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.reshape(-1)
    order = np.argsort(inverse, kind="stable")
    neighbour = np.full(len(owner), -1, dtype=np.int64)
    shared = order[counts[inverse[order]] == 2].reshape(-1, 2)
    neighbour[shared[:, 0]] = owner[shared[:, 1]]
    neighbour[shared[:, 1]] = owner[shared[:, 0]]
    cached = result._cache["faces"] = (owner, np.tile(np.arange(d + 1), len(corners)), local, neighbour)
    return cached


def _face_geometry(result, element, opposite):
    """Outward area vector (3D) or length times outward normal (2D) of the face opposite local corner ``opposite``."""
    corners = result.nodes[result.corners[element]]                         # (F, d+1, d)
    if result.dim == 3:
        local = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])[opposite]
        a, b, c = (corners[np.arange(len(element)), local[:, k]] for k in range(3))
        vector = 0.5 * np.cross(b - a, c - a)
    else:
        local = np.array([[1, 2], [0, 2], [0, 1]])[opposite]
        a, b = (corners[np.arange(len(element)), local[:, k]] for k in range(2))
        t = b - a
        vector = np.column_stack([t[:, 1], -t[:, 0]])
    away = corners[np.arange(len(element)), opposite]
    sign = np.sign(np.einsum("ij,ij->i", vector, a - away))
    return vector * sign[:, None], local


def _vector_values_at(result, kind, values, element, bary):
    """The vector field at barycentric points (F, Q, d+1) of elements (F,): (F, Q, c)."""
    if kind == "cells":
        return np.repeat(values[element][:, None, :], bary.shape[1], axis=1)
    basis = _basis(result.order, result.dim, bary.reshape(-1, bary.shape[2])).reshape(*bary.shape[:2], -1)
    return np.einsum("fqn,fnc->fqc", basis, values[result.elements[element]])


def _face_flux(result, kind, values, element, opposite, sign=1.0):
    """Exact flux of the vector field through each listed face (outward of ``element`` times ``sign``)."""
    if not len(element):
        return 0.0
    vector, local = _face_geometry(result, element, opposite)
    d = result.dim
    # quadrature points on the face, as barycentric coordinates of the element
    if d == 3:
        # edge midpoints of the face: exact for quadratics on a flat triangle (weights 1/3)
        pairs = [(0, 1), (1, 2), (2, 0)]
        bary = np.zeros((len(element), 3, 4))
        for q, (a, b) in enumerate(pairs):
            bary[np.arange(len(element)), q, local[:, a]] += 0.5
            bary[np.arange(len(element)), q, local[:, b]] += 0.5
        weights = np.full(3, 1 / 3)
    else:
        # Simpson on the edge: exact up to cubics (with the r weight)
        bary = np.zeros((len(element), 3, 3))
        for q, (wa, wb) in enumerate(((1.0, 0.0), (0.5, 0.5), (0.0, 1.0))):
            bary[np.arange(len(element)), q, local[:, 0]] += wa
            bary[np.arange(len(element)), q, local[:, 1]] += wb
        weights = np.array([1 / 6, 4 / 6, 1 / 6])
    v = _vector_values_at(result, kind, values, element, bary)              # (F, Q, c)
    normal_flux = np.einsum("fqc,fc->fq", v[..., :d], vector)               # area/length already in vector
    if result.axisymmetric:
        points = np.einsum("fqv,fvj->fqj", bary, result.nodes[result.corners[element]])
        normal_flux = normal_flux * 2 * np.pi * points[..., 0]
    return sign * math.fsum((normal_flux @ weights).tolist())


def _surfaces_near(result, name, pick, points):
    """Of the picked boundary faces, those in the connected surfaces (faces joined by an edge in 3D, a node in 2D)
    that hold the face nearest to each point."""
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != result.dim or not len(points):
        raise DerivedError(f"request {name!r}: points must be a list of coordinates")
    owner, opposite, local, _ = _faces(result)
    faces = np.flatnonzero(pick)
    if not len(faces):
        raise DerivedError(f"request {name!r}: no boundary face to choose from")
    vertices = result.corners[owner[faces][:, None], local[opposite[faces]]]            # (F, d)
    # union-find over faces sharing an edge (3D) or a node (2D)
    parent = np.arange(len(faces))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    keys = ([np.sort(vertices[:, [a, b]], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))] if result.dim == 3
            else [vertices[:, [k]] for k in range(2)])
    seen = {}
    for key in keys:
        for f, k in enumerate(map(tuple, key.tolist())):
            other = seen.setdefault(k, f)
            if other != f:
                a, b = root(f), root(other)
                if a != b:
                    parent[max(a, b)] = min(a, b)
    labels = np.array([root(f) for f in range(len(faces))])
    centres = result.nodes[vertices].mean(axis=1)
    chosen = {int(labels[np.argmin(np.linalg.norm(centres - point, axis=1))]) for point in points}
    out = np.zeros(len(pick), dtype=bool)
    out[faces[np.isin(labels, list(chosen))]] = True
    return out


def _signed(result, point, normal):
    normal = np.asarray(normal, dtype=float)
    length = np.linalg.norm(normal)
    if not length:
        raise DerivedError("the plane normal is zero")
    normal = normal / length
    distance = (result.nodes - np.asarray(point, dtype=float)) @ normal
    scale = max(float(np.abs(result.nodes).max()), 1e-300)
    distance[np.abs(distance) <= 1e-12 * scale] = 0.0
    return normal, distance


def _cut_pieces(result, ids, distance):
    """The plane's cut through the elements ``ids``: per piece (element, barycentric corners (k, d+1)) where the piece
    is a triangle (3D) or segment (2D) in the plane; a face lying in the plane comes once."""
    d = result.dim
    pieces = []
    owner, opposite, local, neighbour = _faces(result)
    corners = result.corners
    members = set(ids.tolist())
    for e in ids.tolist():
        dist = distance[corners[e]]
        zero = dist == 0
        if zero.sum() == d:                                                  # a face in the plane
            other = int(np.flatnonzero(~zero)[0])
            if dist[other] < 0:
                n = neighbour[e * (d + 1) + other]
                if n >= 0 and n in members:
                    continue                                                 # the + side element takes it
            verts = np.eye(d + 1)[np.flatnonzero(zero)]
            pieces.append((e, verts))
            continue
        if (dist > 0).all() or (dist < 0).all() or zero.sum() > d:
            continue
        if not ((dist > 0).any() and (dist < 0).any()):
            continue                                                         # touches at a vertex or an edge only
        points = [np.eye(d + 1)[i] for i in np.flatnonzero(zero)]
        for a in range(d + 1):
            for b in range(a + 1, d + 1):
                if dist[a] * dist[b] < 0:
                    t = dist[a] / (dist[a] - dist[b])
                    bary = np.zeros(d + 1)
                    bary[a], bary[b] = 1 - t, t
                    points.append(bary)
        points = np.array(points)
        if d == 2:
            pieces.append((e, points[:2]))
            continue
        if len(points) == 3:
            pieces.append((e, points))
        else:                                                                # a quadrilateral: order it, split it
            xyz = points @ result.nodes[corners[e]]
            centre = xyz.mean(axis=0)
            base = xyz[0] - centre
            normal = np.cross(xyz[1] - xyz[0], xyz[2] - xyz[0])
            angles = np.arctan2(np.cross(base, xyz - centre) @ normal / max(np.linalg.norm(normal), 1e-300),
                                (xyz - centre) @ base)
            points = points[np.argsort(angles)]
            pieces.append((e, points[[0, 1, 2]]))
            pieces.append((e, points[[0, 2, 3]]))
    return pieces


def _plane_flux(result, kind, values, ids, point, normal):
    unit_normal, distance = _signed(result, point, normal)
    total, area = [], 0.0
    for e, verts in _cut_pieces(result, ids, distance):
        xyz = verts @ result.nodes[result.corners[e]]
        if result.dim == 3:
            size = 0.5 * np.linalg.norm(np.cross(xyz[1] - xyz[0], xyz[2] - xyz[0]))
            bary = np.array([(verts[a] + verts[b]) / 2 for a, b in ((0, 1), (1, 2), (2, 0))])
            weights = np.full(3, size / 3)
        else:
            size = float(np.linalg.norm(xyz[1] - xyz[0]))
            bary = np.array([verts[0], (verts[0] + verts[1]) / 2, verts[1]])
            weights = size * np.array([1 / 6, 4 / 6, 1 / 6])
        v = _vector_values_at(result, kind, values, np.array([e]), bary[None])[0][:, :result.dim]
        g = v @ unit_normal
        if result.axisymmetric:
            g = g * 2 * np.pi * (bary @ result.nodes[result.corners[e]])[:, 0]
        total.append(float(weights @ g))
        area += size
    if area == 0.0:
        raise DerivedError("the plane cuts no element of the selection")
    return math.fsum(total)


# ---- requests ------------------------------------------------------------------------------------------------

def _unit_times_length(unit, power):
    """``unit`` times metre^power, cancelling a trailing ``/m`` or ``/m^k`` (``W/m^2`` times m is ``W/m``)."""
    import re
    match = re.fullmatch(r"(.+)/m(?:\^(\d+))?", unit)
    if match and not any(c in match.group(1) for c in "/()"):
        base, k = match.group(1), int(match.group(2) or 1)
        if k > power:
            rest = k - power
            return f"{base}/m" if rest == 1 else f"{base}/m^{rest}"
        unit, power = base, power - k
    if power == 0:
        return unit
    length = "m" if power == 1 else f"m^{power}"
    return length if unit in ("1", "") else f"{unit}*{length}"


def _one(result, request):
    try:
        return _answer(result, request)
    except DerivedError as exc:
        prefix = f"request {request.get('name')!r}"
        if str(exc).startswith(prefix):
            raise
        raise DerivedError(f"{prefix}: {exc}") from None


def _answer(result, request):
    name = request.get("name")
    kind = request.get("type")
    if kind not in REQUEST_TYPES:
        raise DerivedError(f"request {name!r}: type {kind!r} is not one of {list(REQUEST_TYPES)}")
    if kind != "section" and not request.get("field"):
        raise DerivedError(f"request {name!r}: give field")
    time_index = request.get("time_index")
    d = result.dim
    if kind == "section":
        return _section(result, request)
    location, values, unit, components = _field(result, name, request["field"], time_index)
    out = {"type": kind, "field": request["field"]}
    if request.get("component") is not None:
        out["component"] = request["component"]
    if kind == "probe":
        points = np.asarray(request.get("points"), dtype=float)
        if points.ndim != 2 or points.shape[1] != d or not len(points):
            raise DerivedError(f"request {name!r}: points must be a list of [{', '.join('xyz'[:d] if not result.axisymmetric else 'rz')}] "
                               f"coordinates")
        element = _locate(result, points)
        outside = np.flatnonzero(element < 0)
        if len(outside):
            raise DerivedError(f"request {name!r}: point {int(outside[0])} {points[outside[0]].tolist()} (m) is outside "
                               f"the mesh")
        if request.get("component") is not None:
            values = _component(values, components, request["component"], name, request["field"], True, location)
        if location == "cells":
            probed = values[element]
        else:
            basis = _basis(result.order, d, _barycentric(result, element, points))
            nodal = values[result.elements[element]]
            probed = np.einsum("pn,pn...->p...", basis, nodal)
        out.update(value=probed.tolist(), unit=unit, elements=element.tolist())
        return out
    if kind == "flux":
        if values.ndim != 2 or values.shape[1] < d:
            raise DerivedError(f"request {name!r}: flux needs a vector field; {request['field']!r} is a scalar")
        targets = [k for k in ("region_boundary", "interface", "exterior", "plane") if request.get(k) not in (None, False)]
        if len(targets) != 1:
            raise DerivedError(f"request {name!r}: give exactly one of region_boundary, interface, exterior and plane")
        owner, opposite, _, neighbour = _faces(result)
        target = targets[0]
        if target == "plane":
            plane = request["plane"]
            ids = _selected(result, name, request.get("regions"))
            total = _plane_flux(result, location, values, ids, plane["point"], plane["normal"])
        else:
            regions = result.regions
            if target == "exterior":
                pick = neighbour < 0
                if request.get("regions") is not None:
                    member = np.zeros(len(result.elements), dtype=bool)
                    member[_selected(result, name, request["regions"])] = True
                    pick &= member[owner]
                if request.get("points") is not None:
                    pick &= _surfaces_near(result, name, pick, request["points"])
            else:
                if regions is None:
                    raise DerivedError(f"request {name!r}: this result has no regions")
                if target == "region_boundary":
                    a = _selected(result, name, request["region_boundary"])
                    inside = np.zeros(len(result.elements), dtype=bool)
                    inside[a] = True
                    pick = inside[owner] & ((neighbour < 0) | ~inside[np.maximum(neighbour, 0)])
                else:
                    pair = request["interface"]
                    if not isinstance(pair, (list, tuple)) or len(pair) != 2:
                        raise DerivedError(f"request {name!r}: interface is a pair of region names [a, b]")
                    if pair[0] == pair[1]:
                        raise DerivedError(f"request {name!r}: an interface is between two different regions")
                    a = set(_selected(result, name, pair[0]).tolist())
                    b = set(_selected(result, name, pair[1]).tolist())
                    in_a = np.isin(owner, list(a))
                    in_b = np.isin(neighbour, list(b))
                    pick = in_a & in_b
                    if not pick.any():
                        raise DerivedError(f"request {name!r}: regions {pair[0]!r} and {pair[1]!r} share no face")
            total = _face_flux(result, location, values, owner[pick], opposite[pick])
        per_depth = d == 2 and not result.axisymmetric
        out.update(value=total, unit=_unit_times_length(unit, 2 if result.axisymmetric else d - 1))
        if per_depth:
            out["per_depth"] = True
        return out
    ids = _selected(result, name, request.get("regions"))
    if kind in ("maximum", "minimum"):
        scalar = _component(values, components, request.get("component"), name, request["field"], True, location)
        if location == "cells":
            candidates, where = ids, result.elements[ids]
            pool = scalar[ids]
            index = int(np.argmax(pool) if kind == "maximum" else np.argmin(pool))
            position = result.nodes[result.corners[candidates[index]]].mean(axis=0)
        else:
            nodes = np.unique(result.elements[ids])
            pool = scalar[nodes]
            index = int(np.argmax(pool) if kind == "maximum" else np.argmin(pool))
            position = result.nodes[nodes[index]]
        out.update(value=float(pool[index]), unit=unit, at=position.tolist())
        return out
    scalar = _component(values, components, request.get("component"), name, request["field"], False, location)
    total = math.fsum(_element_integrals(result, ids, location, scalar).tolist())
    per_depth = d == 2 and not result.axisymmetric
    power = 3 if result.axisymmetric else d
    if kind == "integral":
        out.update(value=total, unit=_unit_times_length(unit, power))
        if per_depth:
            out["per_depth"] = True
    else:
        measure = math.fsum(_element_integrals(result, ids, "cells", np.ones(len(result.elements))).tolist())
        out.update(value=total / measure, unit=unit)
    return out


def _section(result, request):
    name = request.get("name")
    if result.dim != 3:
        raise DerivedError(f"request {name!r}: sections are offered for 3D results only")
    plane, output = request.get("plane"), request.get("output")
    if not plane or not output:
        raise DerivedError(f"request {name!r}: a section needs plane and output (a .vtu path)")
    output = Path(output)
    if result.directory is not None and not output.is_absolute():
        output = result.directory / output
    if output.suffix.lower() != ".vtu":
        raise DerivedError(f"request {name!r}: output must end in .vtu")
    if output.exists():
        raise FileExistsError(f"{output} already exists; choose a new file name")
    fields = [request["field"]] if request.get("field") else sorted(
        k for k, v in result.summary.get("field_locations", {}).items()
        if k in result.arrays and (v == "nodes" or v in _CELL_LOCATIONS) and k != "node_coordinates"
        and np.asarray(result.arrays[k]).dtype.kind in "iuf")
    resolved = {f: _field(result, name, f, request.get("time_index")) for f in fields}
    ids = _selected(result, name, request.get("regions"))
    # cut the linear sub-cells (P2: the 8 sub-tetrahedra of each element on its P2 nodes)
    if result.order == 2:
        sub = result.elements[:, TET10_SUBTETS].reshape(-1, 4)
        parents = np.repeat(np.arange(len(result.elements)), 8)
        sub_ids = np.flatnonzero(np.isin(parents, ids))
    else:
        sub, parents, sub_ids = result.corners, np.arange(len(result.elements)), ids
    linear = SavedResult(None, {}, {}, result.layout, result.nodes, sub, 3, 1, False, None)
    unit_normal, distance = _signed(linear, plane["point"], plane["normal"])
    pieces = _cut_pieces(linear, sub_ids, distance)
    if not pieces:
        raise DerivedError(f"request {name!r}: the plane cuts no element of the selection")
    keys, points, weights, triangles, owners = {}, [], [], [], []
    for e, verts in pieces:
        row = []
        for bary in verts:
            support = tuple(sorted((int(linear.elements[e][i]), round(float(bary[i]), 15))
                                   for i in np.flatnonzero(bary > 0)))
            key = tuple(n for n, _ in support) if len(support) == 1 else support
            if key not in keys:
                keys[key] = len(points)
                points.append(bary @ result.nodes[linear.elements[e]])
                weights.append((linear.elements[e], bary))
            row.append(keys[key])
        triangles.append(row)
        owners.append(parents[e])
    points = np.array(points)
    point_data, cell_data = {}, {}
    for f, (location, values, unit, _) in resolved.items():
        if location == "nodes":
            point_data[f] = np.array([w @ values[nodes] for nodes, w in weights])
        else:
            cell_data[f] = [values[np.array(owners)]]
    from .export import _meshio
    meshio = _meshio()
    meshio.vtu.write(output, meshio.Mesh(points, [("triangle", np.array(triangles, dtype=np.int64))],
                                         point_data=point_data, cell_data=cell_data), binary=True, compression="zlib")
    tri = points[np.array(triangles)]
    area = math.fsum((0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)).tolist())
    return {"type": "section", "fields": fields, "output": str(output), "triangles": len(triangles), "area": area,
            "area_unit": "m^2", "sampling": "exact (P1)" if result.order == 1 else
            "the 8 linear sub-tetrahedra of each 10-node tetrahedron: exact at P2 nodes, linear between"}


def evaluate(result, requests) -> dict:
    """Answers to ``requests`` (dicts in SI, as ``results.derived`` resolves them), keyed by request name, in order.

    ``result`` is a ``SavedResult`` or a saved result's directory or ``fields.npz``."""
    if not isinstance(result, SavedResult):
        result = load_result(result)
    if not isinstance(requests, (list, tuple)):
        raise DerivedError("requests must be a list")
    out = {}
    for index, request in enumerate(requests):
        if not isinstance(request, dict) or not isinstance(request.get("name"), str) or not request["name"]:
            raise DerivedError(f"request {index}: give a name")
        if request["name"] in out:
            raise DerivedError(f"request {request['name']!r}: the name is used twice")
        out[request["name"]] = _one(result, request)
    return out


# ---- documents ------------------------------------------------------------------------------------------------

def requests_of(doc) -> list:
    """The ``results.derived`` requests of a format 0.3 document, in SI (an empty list without the key).

    Refused (``DerivedError``) for a multiphysics document and for one that does not save its fields."""
    data = doc.si if getattr(doc, "si", None) is not None else None
    results = (data or {}).get("results") or {}
    requests = results.get("derived")
    if not requests:
        return []
    if getattr(doc, "views", None) is not None:
        raise DerivedError("results.derived: derived values are offered for single-physics documents only")
    if results.get("save_fields") is False:
        raise DerivedError("results.derived: derived values are computed from the saved fields; set "
                           "results.save_fields to true")
    names = [r.get("name") for r in requests]
    for name in names:
        if names.count(name) > 1:
            raise DerivedError(f"results.derived: the request name {name!r} is used twice")
    return [dict(r) for r in requests]


def attach(result, requests) -> None:
    """After ``result.save(outdir)``, evaluate ``requests`` on the saved result, add them to ``summary.json`` as
    ``derived`` and keep them as ``result.derived``. Nothing changes without requests."""
    if not requests:
        return
    original = result.save

    def save(outdir, *args, **kwargs):
        written = original(outdir, *args, **kwargs)
        directory = Path(written) if written is not None else Path(outdir)
        if not directory.is_dir():
            directory = directory.parent
        values = evaluate(load_result(directory), requests)
        summary_path = directory / "summary.json"
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        summary["derived"] = values
        from .results_common import dumps_summary
        summary_path.write_text(dumps_summary(summary), encoding="utf-8")
        object.__setattr__(result, "derived", values)
        return written

    # instance attributes, not dataclass fields: also on frozen result classes, and outside their equality
    object.__setattr__(result, "save", save)


def stopped_note(result):
    """``"stopped at load factor x of y"`` for a saved partial path (its summary's ``stopped``), else None."""
    stopped = result.summary.get("stopped") if isinstance(result, SavedResult) else None
    if not isinstance(stopped, dict):
        return None
    def number(value):
        return float(value["value"] if isinstance(value, dict) else value)
    at, unit = ("control_displacement", " m") if "at_control_displacement" in stopped else ("load_factor", "")
    return (f"stopped at {at.replace('_', ' ')} {number(stopped['at_' + at]):.12g}{unit} of "
            f"{number(stopped['target']):.12g}{unit}")


def format_lines(values) -> list:
    """One printed line per derived value (the CLI's ``run`` and ``derive`` output)."""
    lines = []
    for name, entry in values.items():
        if entry["type"] == "section":
            lines.append(f"{name}: section of {', '.join(entry['fields'])}: {entry['triangles']} triangles, "
                         f"area {entry['area']:.6g} m^2 -> {entry['output']}")
            continue
        value = entry["value"]
        text = (", ".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in value)
                if isinstance(value, list) else f"{value:.12g}")
        what = entry["field"] + (f" ({entry['component']})" if entry.get("component") else "")
        depth = " (per unit depth)" if entry.get("per_depth") else ""
        lines.append(f"{name}: {entry['type']} of {what} = {text} {entry['unit']}{depth}")
    return lines


_REQUEST_KEYS = {"name", "type", "field", "component", "points", "regions", "region_boundary", "interface", "exterior",
                 "plane", "time_index", "output"}


def resolve_requests(raw) -> list:
    """Requests written as in a document (lengths as quantity strings such as ``"2 mm"``, or numbers in metres) in
    SI, for ``evaluate``; the form ``simcase derive`` and the MCP ``derive`` tool read."""
    from .quantities import q

    def length(value, where):
        if isinstance(value, bool) or not isinstance(value, (int, float, str)):
            raise DerivedError(f"{where}: expected a length (a quantity string such as \"2 mm\", or metres)")
        return float(value) if not isinstance(value, str) else q(value, "position")

    def vector(value, where, convert):
        if not isinstance(value, list) or not 2 <= len(value) <= 3:
            raise DerivedError(f"{where}: expected a list of 2 or 3 coordinates")
        return [convert(v, where) for v in value]

    def number(value, where):
        if isinstance(value, bool) or not isinstance(value, (int, float, str)):
            raise DerivedError(f"{where}: expected a number")
        return float(value) if not isinstance(value, str) else q(value, "normal_direction")

    if not isinstance(raw, list):
        raise DerivedError("derived requests must be a JSON list")
    out = []
    for index, request in enumerate(raw):
        where = f"request {index}"
        if not isinstance(request, dict):
            raise DerivedError(f"{where}: expected an object")
        unknown = sorted(set(request) - _REQUEST_KEYS)
        if unknown:
            raise DerivedError(f"{where}: unknown key {unknown[0]!r}; the keys are {sorted(_REQUEST_KEYS)}")
        resolved = dict(request)
        if "points" in request:
            if not isinstance(request["points"], list):
                raise DerivedError(f"{where}: points is a list of points")
            resolved["points"] = [vector(pt, f"{where}.points", length) for pt in request["points"]]
        if "plane" in request:
            plane = request["plane"]
            if not isinstance(plane, dict) or set(plane) != {"point", "normal"}:
                raise DerivedError(f"{where}: plane is {{\"point\": [...], \"normal\": [...]}}")
            resolved["plane"] = {"point": vector(plane["point"], f"{where}.plane.point", length),
                                 "normal": vector(plane["normal"], f"{where}.plane.normal", number)}
        if "time_index" in request and (isinstance(request["time_index"], bool)
                                        or not isinstance(request["time_index"], int) or request["time_index"] < 0):
            raise DerivedError(f"{where}: time_index is a stored-time index (0, 1, ...)")
        out.append(resolved)
    return out
