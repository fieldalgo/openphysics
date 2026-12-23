# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Boundary data of the 2D P2 solves on straight-sided or curved triangles.

Internal module, consistent units: not part of galerkin's public API. Used by ``_heat_p2`` and
``_elasticity_p2``.

- ``dof_points``: the point of every P2 unknown (the node, or the edge's straight or moved midpoint).
- ``tag_edges`` / ``edge_rule``: the selected exterior edges of a tag and the 6-point Gauss-Legendre rule
  along each quadratic edge ``x(s) = N_a x_a + N_b x_b + N_m x_m`` (``N_a = (1-s)(1-2s)``,
  ``N_b = s(2s-1)``, ``N_m = 4s(1-s)``), with weights ``w |x'(s)|`` (times ``2 pi r`` when axisymmetric) and
  the unit normal from ``x'(s)`` pointing away from the edge's one triangle.
- ``held``: the essential values of node keys and of tag keys (a scalar or a callback of the points).
"""
from collections.abc import Mapping

import numpy as np

from .core.backend import is_live
from ._p2_geometry import edge_shape

#: Gauss-Legendre points along an edge
EDGE_POINTS = 6
#: two values of one unknown closer than this count as the same value: relative to the larger of the two or, for
#: values near 0, to the largest given value where that is below 1 and to 1 otherwise
SAME_VALUE = 1e-12


def dof_points(mesh, space_):
    """(N + E, 2) point of every unknown: the nodes, then each edge's straight or moved midpoint."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    points = np.concatenate([nodes, nodes[space_.edges].mean(axis=1)])
    for dof, point in (space_.moved or {}).items():
        points[dof] = point
    return points


def _owners(space_):
    """{edge dof: the one triangle holding it} for the exterior edges, and the count of every edge dof."""
    edge_dofs = space_.cells[:, 3:].ravel()
    counts = np.bincount(edge_dofs - space_.nodes, minlength=space_.size - space_.nodes)
    owner = np.empty(space_.size - space_.nodes, dtype=int)
    owner[edge_dofs - space_.nodes] = np.repeat(np.arange(len(space_.cells)), 3)
    return owner, counts


def tag_edges(mesh, space_, tag, name):
    """(E, 2) node pairs and (E,) edge dofs of a tag of mesh.boundary_edges, checked."""
    if not isinstance(tag, str) or tag not in mesh.boundary_edges:
        raise ValueError(f"{name}: unknown boundary edge tag {tag!r}")
    edges = np.asarray(mesh.boundary_edges[tag])
    if edges.ndim != 2 or edges.shape[1] != 2 or not len(edges) or edges.dtype.kind not in "iu":
        raise ValueError(f"{name}: boundary_edges[{tag!r}] must be nonempty integer (E, 2)")
    dofs = []
    for a, b in edges:
        dof = space_.edge_dof.get((int(min(a, b)), int(max(a, b))))
        if dof is None or a == b:
            raise ValueError(f"{name}: boundary_edges[{tag!r}] lists a pair of nodes that is not a mesh edge")
        dofs.append(dof)
    return edges.astype(int), np.asarray(dofs, dtype=int)


def edge_rule(mesh, space_, points_of_dofs, selected, name, axisymmetric):
    """The quadrature of the exterior edges of ``selected`` = [(tag, value), ...] in that order.

    Returns a list of (tag, value, dofs (E, 3) start/end/midpoint, points (E, Q, 2), normals (E, Q, 2),
    weights (E, Q)) and the edge shapes (3, Q). An edge must have exactly one triangle and appear once over
    all of ``selected``.
    """
    owner, counts = _owners(space_)
    z, w = np.polynomial.legendre.leggauss(EDGE_POINTS)
    s, w = (z + 1)/2, w/2
    shape, slope = edge_shape(s), np.stack([4*s - 3, 4*s - 1, 4 - 8*s])
    nodes = np.asarray(mesh.nodes, dtype=float)
    cells = space_.cells
    out, seen = [], {}
    for tag, value in selected:
        edges, middle = tag_edges(mesh, space_, tag, name)
        for dof in middle:
            if counts[dof - space_.nodes] != 1:
                raise ValueError(f"{name}: tag {tag!r} holds an edge without exactly one incident triangle")
            if int(dof) in seen:
                raise ValueError(f"{name}: an edge of tag {tag!r} is already in tag {seen[int(dof)]!r}")
            seen[int(dof)] = tag
        dofs = np.column_stack([edges, middle])
        corners = points_of_dofs[dofs]                                              # (E, 3, 2)
        points = np.einsum("kq,eka->eqa", shape, corners)
        tangent = np.einsum("kq,eka->eqa", slope, corners)
        length = np.linalg.norm(tangent, axis=2)
        normals = np.stack([tangent[..., 1], -tangent[..., 0]], axis=-1)/length[..., None]
        centroid = nodes[cells[owner[middle - space_.nodes], :3]].mean(axis=1)       # (E, 2)
        middle_point = points_of_dofs[middle]
        flip = np.einsum("ea,ea->e", normals[:, EDGE_POINTS//2], centroid - middle_point) > 0
        normals[flip] *= -1
        weights = w[None, :]*length
        if axisymmetric:
            weights = weights*2*np.pi*points[..., 0]
        out.append((tag, value, dofs, points, normals, weights))
    return out, shape


def numbers(value, name):
    """``value`` as a float NumPy array; a JAX or PyTorch value is refused (the P2 solves are NumPy only)."""
    if is_live(value) or (isinstance(value, (list, tuple)) and any(is_live(v) for v in value)):
        raise TypeError(f"{name}: element_order=2 takes NumPy values only; a JAX or PyTorch value is not "
                        "supported")
    return np.asarray(value, dtype=float)


def sample(value, points, normals, name, components=None):
    """A boundary datum at the rule's points: a scalar (or (2,) vector) or callable(points, normals)."""
    count = points.shape[:2]
    want = count if components is None else (*count, components)
    if callable(value):
        out = numbers(value(points.reshape(-1, 2).copy(), normals.reshape(-1, 2).copy()), name)
        flat = (count[0]*count[1],) if components is None else (count[0]*count[1], components)
        if out.shape != flat:
            raise ValueError(f"{name} callback must return exactly shape {'(Q,)' if components is None else '(Q, 2)'}")
        out = out.reshape(want)
    else:
        out = numbers(value, name)
        if out.shape != (() if components is None else (components,)):
            raise ValueError(f"{name} constant must be {'scalar' if components is None else 'a (2,) vector'}")
        out = np.broadcast_to(out, want)
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be finite")
    return out


def _same(a, b, largest=1.0):
    return abs(a - b) <= SAME_VALUE*max(min(1.0, largest), abs(a), abs(b))


def _largest(values):
    """The largest magnitude of the given NumPy values (0 without one)."""
    return max((abs(float(v)) for v in values if not is_live(v)), default=0.0)


def check_repeats(repeats, values):
    """Refuse the repeats [(first value, second value, message)] that differ, judged by all given ``values``."""
    if repeats:
        largest = _largest(values)
        for first, second, message in repeats:
            if not _same(first, second, largest):
                raise ValueError(message)


def held(mesh, space_, points_of_dofs, node_values, tag_values, name, repeats):
    """{dof: value} of the essential data of one scalar unknown (a temperature or one displacement
    component).

    ``node_values`` {node: float} (node keys); ``tag_values`` [(tag, scalar or callable(points) -> (Q,))]
    (tag keys). A tag holds every node and edge unknown of its edges at the value at its point; an edge
    whose two endpoints are held and that no tag lists is held at the endpoints' mean. One unknown given
    two different values is refused; values too close to be judged without the other components' data are
    appended to ``repeats`` for ``check_repeats``.
    """
    out = {}

    def put(dof, value, where):
        if dof in out and out[dof] != value:
            message = f"{name}: {where} gives an unknown two different values"
            if not _same(out[dof], value):
                raise ValueError(message)
            repeats.append((out[dof], value, message))
        out.setdefault(dof, value)

    for node, value in node_values.items():
        put(int(node), float(value), f"node {node}")
    tagged = set()
    for tag, value in tag_values:
        edges, middle = tag_edges(mesh, space_, tag, name)
        dofs = np.unique(np.concatenate([edges.ravel(), middle]))
        tagged.update(int(d) for d in middle)
        points = points_of_dofs[dofs]
        if callable(value):
            values = numbers(value(points.copy()), f"{name}[{tag!r}]")
            if values.shape != (len(dofs),):
                raise ValueError(f"{name}[{tag!r}] callback must return exactly shape (Q,)")
        else:
            values = numbers(value, f"{name}[{tag!r}]")
            if values.shape != ():
                raise ValueError(f"{name}[{tag!r}] must be a scalar or a callback of the points")
            values = np.full(len(dofs), float(values))
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{name}[{tag!r}] must be finite")
        for dof, v in zip(dofs, values):
            put(int(dof), float(v), f"tag {tag!r}")
    for k, (a, b) in enumerate(space_.edges):
        dof = space_.nodes + k
        if dof in tagged or int(a) not in out or int(b) not in out:
            continue
        put(dof, 0.5*(out[int(a)] + out[int(b)]), f"the edge ({a}, {b}) between held nodes")
    return out


def split_keys(prescribed, name, key_kind):
    """Node keys and tag keys of a prescribed mapping.

    ``key_kind`` "scalar": keys are node indices or tags; "vector": (node, component) or (tag, component).
    Returns ({key: value} of node keys in their order, [(tag-key, value)] in their order).
    """
    if not isinstance(prescribed, Mapping):
        raise ValueError(f"{name} must be a mapping")
    nodes, tags = {}, []
    for key, value in prescribed.items():
        target = key if key_kind == "scalar" else (key[0] if isinstance(key, tuple) and len(key) == 2 else None)
        if isinstance(target, str):
            tags.append((key, value))
        else:
            nodes[key] = value
    return nodes, tags


def expand_tags(mesh, prescribed, name, key_kind):
    """A prescribed mapping with its tag keys replaced by node keys (the P1 solves): every node of the
    tag's edges at the value at the node. Node keys come first, unchanged and in their order; a node
    given two different values is refused."""
    node_keys, tag_keys = split_keys(prescribed, name, key_kind)
    if not tag_keys:
        return prescribed
    out, repeats = dict(node_keys), []
    nodes = np.asarray(mesh.nodes, dtype=float)
    for key, value in tag_keys:
        tag, component = (key, None) if key_kind == "scalar" else key
        if not isinstance(tag, str) or tag not in mesh.boundary_edges:
            raise ValueError(f"{name}: unknown boundary edge tag {tag!r}")
        edges = np.asarray(mesh.boundary_edges[tag])
        if edges.ndim != 2 or edges.shape[1] != 2 or not len(edges) or edges.dtype.kind not in "iu":
            raise ValueError(f"{name}: boundary_edges[{tag!r}] must be nonempty integer (E, 2)")
        ids = np.unique(edges)
        if callable(value):
            values = np.asarray(value(nodes[ids].copy()), dtype=float)
            if values.shape != (len(ids),):
                raise ValueError(f"{name}[{key!r}] callback must return exactly shape (Q,)")
        else:
            values = np.asarray(value, dtype=float)
            if values.shape != ():
                raise ValueError(f"{name}[{key!r}] must be a scalar or a callback of the points")
            values = np.full(len(ids), float(values))
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{name}[{key!r}] must be finite")
        for node, v in zip(ids, values):
            target = int(node) if component is None else (int(node), component)
            if target in out:
                first, message = (float(np.asarray(out[target], dtype=float)),
                                  f"{name}: tag {tag!r} gives node {int(node)} a second, different value")
                if not _same(first, float(v)):
                    raise ValueError(message)
                if first != float(v):
                    repeats.append((first, float(v), message))
                continue
            out[target] = float(v)
    check_repeats(repeats, out.values())
    return out
