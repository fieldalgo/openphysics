# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural boundary conditions on exterior edges of P1 triangle meshes.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).
"""
from collections.abc import Mapping

import numpy as np

from .backend import is_live, lift, namespace, scatter_add, to_numpy
from .checks import real_array, real_value
from .triangles import edge_table


class _EdgeOwners:
    """Owner lookup of mesh edges from the content-cached edge table: ``owners[(a, b)]``.

    Replaces the dict every call used to build over all triangles. ``slot`` is
    the flat 3*triangle+local edge index of the lowest triangle containing the
    edge, so the triangle is ``slot // 3`` and its opposite vertex
    ``(slot % 3 + 2) % 3``; ``count`` how many triangles contain the edge, 0 for
    a pair of nodes that is no edge.
    """

    def __init__(self, triangles, nodes):
        self.triangles = np.asarray(triangles)
        self.nodes = nodes
        edges, counts, slots = edge_table(self.triangles, nodes)
        # 64-bit keys, as edge_table builds them: the product passes 2**31 above 46,340 nodes
        self.keys = edges[:, 0].astype(np.int64)*int(nodes)+edges[:, 1]
        self.counts = counts
        self.first = slots[np.concatenate(([0], np.cumsum(counts)[:-1]))]

    def lookup(self, a, b):
        """(count, slot) of the edge with sorted ends a <= b."""
        key = int(a)*int(self.nodes)+int(b)         # Python integers: no fixed width
        index = np.searchsorted(self.keys, key)
        if index == len(self.keys) or self.keys[index] != key:
            return 0, -1
        return int(self.counts[index]), int(self.first[index])


def scalar_boundary_geometry(mesh, p, t, prescribed, outward_flux, convection, *,
                             flux_name="inward_heat_flux", prescribed_name="prescribed_temperature",
                             convection_name="convection"):
    """Validated geometry of the natural edges selected by ``outward_flux`` and ``convection``.

    Returns a list of (kind, tag, edges, points, normals, shape, weights) tuples,
    one per selected tag in mapping order (``outward_flux`` tags first): the
    (E,2) edge nodes, the (E*4,2) metre coordinates and (E*4,2) unit outward
    normals of the 4-point Gauss rule, the (4,2) P1 edge shape functions and the
    (E,4) length-weighted rule weights. Every selected edge identity is validated
    here, before any condition value is evaluated; the condition values are
    not inspected. ``flux_name`` and ``prescribed_name`` are the public names the
    refusals give the flux and the prescribed values (the caller's solver; the flux
    is the public inward quantity, negated by the public layer, and no message prints
    its values). ``convection_name`` is the name refusals give the ``convection`` mapping
    (the surface radiation of ``galerkin._radiation`` reuses this validation as "radiation").
    """
    owners = _EdgeOwners(t, len(p))
    x, w = np.polynomial.legendre.leggauss(4)
    x, w = (x+1)/2, w/2
    shape = np.column_stack((1-x, x))
    geometry = []
    for kind, data in (("outward_flux", outward_flux), ("convection", convection)):
        if data is None:
            continue
        label = flux_name if kind == "outward_flux" else convection_name
        if not isinstance(data, Mapping):
            raise ValueError(f"{label} must map boundary edge tags to conditions")
        seen = {}
        for tag in data:
            if tag not in mesh.boundary_edges:
                raise ValueError(f"{label}: unknown boundary edge tag {tag!r}")
            where = f"{label} tag {tag!r}"
            edges = np.asarray(mesh.boundary_edges[tag])
            if (edges.ndim != 2 or edges.shape[1] != 2 or not len(edges)
                    or edges.dtype.kind not in "iu"):
                raise ValueError(f"selected boundary edges must be nonempty integer (E,2) ({where})")
            normals = []
            for a, b in edges:
                if a == b or a < 0 or b < 0 or a >= len(p) or b >= len(p):
                    raise ValueError(f"invalid boundary edge node indices ({where})")
                key = tuple(sorted((int(a), int(b))))
                if key in seen:
                    raise ValueError(f"duplicate {label} edge, including reversed/tag duplicates "
                                     f"({where}: edge {list(key)} is already in tag {seen[key]!r})")
                seen[key] = tag
                count, slot = owners.lookup(*key)
                if count != 1:
                    raise ValueError(f"selected edge must have exactly one incident triangle ({where})")
                if int(a) in prescribed and int(b) in prescribed:
                    raise ValueError(f"{label} on tag {tag!r} overlaps an edge whose two nodes are both in "
                                     f"{prescribed_name}")
                v = p[b]-p[a]
                length = np.linalg.norm(v)
                if not np.isfinite(length) or length <= 0:
                    raise ValueError(f"boundary edge must have finite positive length ({where})")
                n = np.array([v[1], -v[0]])/length
                if n@(p[t[slot//3]].mean(axis=0)-(p[a]+p[b])/2) > 0:
                    n = -n
                normals.append(n)
            points = np.einsum("qa,ead->eqd", shape, p[edges])
            normal = np.repeat(np.asarray(normals), len(w), axis=0)
            length = np.linalg.norm(p[edges[:, 1]]-p[edges[:, 0]], axis=1)
            geometry.append((kind, tag, edges, points.reshape(-1, 2), normal, shape, length[:, None]*w))
    return geometry


def evaluate_scalar_boundary(geometry, outward_flux, convection, *, live=False, flux_name="inward_heat_flux"):
    """Sample condition values on validated ``scalar_boundary_geometry`` edges.

    ``outward_flux[tag]`` is a constant or callable(points, normals) and
    ``convection[tag]`` a pair (h, ambient) of the same kinds, looked up by the
    geometry's tags. Returns the (kind, edges, shape, weights, values) tuples of
    ``scalar_boundary_samples``; with live=True a JAX or PyTorch constant or
    callback result stays in its library (otherwise it is refused). ``flux_name``
    is the public name refusals give the flux (see ``scalar_boundary_geometry``).
    """
    samples = []
    for kind, tag, edges, points, normal, shape, weights in geometry:
        condition = (outward_flux if kind == "outward_flux" else convection)[tag]
        count = len(edges), shape.shape[0]

        def evaluate(value, name):
            check = real_value if live else real_array
            if callable(value):
                out = check(value(points.copy(), normal.copy()), name)
                if tuple(out.shape) != (count[0]*count[1],):
                    raise ValueError(f"{name} callback must return exactly shape (Q,)")
                return out.reshape(count)
            out = check(value, name)
            if tuple(out.shape) != ():
                raise ValueError(f"{name} constant must be scalar")
            if is_live(out):
                return namespace(out).broadcast_to(out, count)
            return np.full(count, float(out))
        if kind == "outward_flux":
            values = (evaluate(condition, f"{flux_name}[{tag!r}]"),)
        else:
            if not isinstance(condition, (tuple, list)) or len(condition) != 2:
                raise ValueError(f"convection[{tag!r}] must be a pair (heat_transfer_coefficient, ambient_temperature)")
            h = evaluate(condition[0], f"convection[{tag!r}] heat_transfer_coefficient")
            ambient = evaluate(condition[1], f"convection[{tag!r}] ambient_temperature")
            if np.any(to_numpy(h) < 0):
                raise ValueError(f"convection[{tag!r}] heat_transfer_coefficient must be nonnegative")
            values = (h, ambient)
        samples.append((kind, edges, shape, weights, values))
    return samples


def scalar_boundary_samples(mesh, p, t, prescribed, outward_flux, convection, *, live=False,
                            flux_name="inward_heat_flux", prescribed_name="prescribed_temperature"):
    """Sample scalar natural conditions on selected exterior edges (4-point Gauss rules).

    ``outward_flux`` maps boundary_edges tags to a constant or callable(points,
    normals); ``convection`` maps tags to (h, ambient) pairs of the same kinds.
    Selected edge identities are validated before any callable runs. Returns a
    list of (kind, edges, shape, weights, values) tuples. With live=True a JAX
    or PyTorch constant or callback result stays in its library (otherwise it
    is refused); sampled values are then arrays of that library.
    ``scalar_boundary_geometry`` and ``evaluate_scalar_boundary`` are the two
    halves, for callers that sample changing values on fixed edges. ``flux_name`` and
    ``prescribed_name`` are the public names refusals use.
    """
    geometry = scalar_boundary_geometry(mesh, p, t, prescribed, outward_flux, convection,
                                        flux_name=flux_name, prescribed_name=prescribed_name)
    return evaluate_scalar_boundary(geometry, outward_flux, convection, live=live, flux_name=flux_name)


def traction_load(mesh, p, triangles, traction, *, live=False):
    """Consistent Cartesian nodal line load (2N,), N/m of out-of-plane thickness.

    ``traction`` maps boundary_edges tags to a global (2,) vector in Pa or to
    callable(points, outward_normals) -> (Q,2); None or {} gives zero load.
    With live=True a JAX or PyTorch vector or callback result stays in its
    library (otherwise it is refused), and so does the load.
    """
    load = np.zeros((len(p), 2))
    if traction is None:
        return load.ravel()
    if not isinstance(traction, Mapping):
        raise ValueError("traction must map boundary edge tags to vectors or callables")
    if not traction:
        return load.ravel()
    if not isinstance(mesh.boundary_edges, Mapping):
        raise ValueError("traction requires mesh.boundary_edges")
    owners = _EdgeOwners(triangles, len(p))
    selected, seen = [], {}
    # Validate the complete selection before evaluating any user callbacks.
    for tag, field in traction.items():
        if not isinstance(tag, str) or tag not in mesh.boundary_edges:
            raise ValueError(f"traction tag {tag!r} has no boundary_edges definition")
        edges = np.asarray(mesh.boundary_edges[tag])
        if (edges.ndim != 2 or edges.shape[1] != 2 or not len(edges)
                or edges.dtype.kind not in "iu"):
            raise ValueError(f"boundary_edges[{tag!r}] must be nonempty integer (E, 2)")
        if np.any(edges < 0) or np.any(edges >= len(p)):
            raise ValueError(f"boundary_edges[{tag!r}] index out of range")
        opposite = []
        for a, b in edges:
            key = tuple(sorted((int(a), int(b))))
            if a == b:
                raise ValueError(f"traction edge must have nonzero length (traction tag {tag!r})")
            count, slot = owners.lookup(*key)
            if count != 1:
                raise ValueError(f"traction edges must be exterior triangle edges with one owner "
                                 f"(traction tag {tag!r})")
            if key in seen:
                raise ValueError(f"duplicate traction edge within or between selected tags (traction tag "
                                 f"{tag!r}: edge {list(key)} is already in tag {seen[key]!r})")
            seen[key] = tag
            opposite.append(int(owners.triangles[slot//3, (slot % 3+2) % 3]))
        selected.append((tag, edges, np.asarray(opposite), field))
    z, w = np.polynomial.legendre.leggauss(4)
    s, weights = (z+1)/2, w/2
    shape = np.column_stack([1-s, s])
    for tag, edges, opposite, field in selected:
        tangent = p[edges[:, 1]]-p[edges[:, 0]]
        length = np.linalg.norm(tangent, axis=1)
        normals = np.column_stack([tangent[:, 1], -tangent[:, 0]]) / length[:, None]
        # Point away from the unique owning triangle, including into holes.
        inward = np.einsum("ed,ed->e", normals, p[opposite]-p[edges[:, 0]]) > 0
        normals[inward] *= -1
        points = np.einsum("qa,ead->eqd", shape, p[edges])
        check = real_value if live else real_array
        if callable(field):
            value = check(field(points.reshape(-1, 2),
                                np.repeat(normals, len(weights), axis=0)), "traction callable")
            if tuple(value.shape) != (points.shape[0]*points.shape[1], 2):
                raise ValueError(f"traction callable must return shape (Q, 2) (traction tag {tag!r})")
            value = value.reshape(points.shape)
        else:
            value = check(field, "traction vector")
            if tuple(value.shape) != (2,):
                raise ValueError(f"constant traction must be a global Cartesian vector of shape (2,) "
                                 f"(traction tag {tag!r})")
            value = (namespace(value).broadcast_to(value, points.shape) if is_live(value)
                     else np.broadcast_to(value, points.shape))
        if is_live(value) or is_live(load):
            xp = namespace(value) if is_live(value) else namespace(load)
            fe = xp.einsum("qa,q,eqd,e->ead", *(lift(xp, a) for a in (shape, weights, value, length)))
            load = scatter_add(xp, len(p), edges.ravel(), xp.reshape(fe, (-1, 2)), base=lift(xp, load))
            continue
        fe = np.einsum("qa,q,eqd,e->ead", shape, weights, value, length)
        np.add.at(load, edges.ravel(), fe.reshape(-1, 2))
    if not np.all(np.isfinite(to_numpy(load))):
        raise ValueError("assembled traction load exceeds floating-point range")
    return load.reshape(-1)
