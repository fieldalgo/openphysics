# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-WAVELENGTH-MESH`` of an ``em.modes2d`` run whose loss the mesh makes wrong.

The loss of a mode is the small imaginary part of its index, so a mesh that gives the index to a thousandth can miss the loss by a
tenth. This estimates the error of the complex beta^2 of a mode x_h of the transpose-symmetric pencil P = A + beta^2 B
(galerkin's waveguide_formulation.md): with W the functions that the next order adds (two inside each triangle and one on each edge
for the transverse field, one on each edge for the longitudinal one) and r = P x_h tested with W,

    beta_true^2 - beta_h^2 = (r^T P_WW^-1 r - x_h^T (P - P_h) x_h) / x_h^T B x_h - the geometry of round interfaces,

nothing conjugated, so its imaginary part is the error of the loss, with its sign. P has the coefficients of the PML and of the
bend at the points of the quadrature, P_h those that the solve used, one for each triangle. The solved field is only read.

Not estimated: the PML and the window (the reflection of the layer, a wall in the field)."""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

#: the estimated relative error of a loss above which a run warns: 5 % is the aim, the rest is the estimate's own error
LIMIT = 0.04
#: smallest loss judged: dB/cm of a straight guide, dB per 90 degrees of a bent one. A smaller one is a lossless guide's rounding
SMALLEST = 1e-3
#: conjugate gradients on the edge functions stop when a step changes the error by less than this part of it, or after STEPS
SETTLED, STEPS = 0.02, 12
#: the largest turn between two edges of an interface that is taken for an arc and not for a corner
ARC = np.radians(46.0)

_A, _B = 0.445948490915965, 0.091576213509771                            # the six-point rule of degree 4
_POINTS = np.array([[1 - 2 * a, a, a] for a in (_A, _B)] + [[a, 1 - 2 * a, a] for a in (_A, _B)] + [[a, a, 1 - 2 * a] for a in (_A, _B)])
_WEIGHTS = np.array([0.223381589678011, 0.109951743655322] * 3)
_EDGES = ((0, 1), (1, 2), (2, 0))
_FACES = ((0, 1, 2), (1, 2, 0))                                          # l_k (l_i grad l_j - l_j grad l_i)
_BUBBLES = np.stack([_POINTS[:, i] * _POINTS[:, j] for i, j in _EDGES], axis=1)


def coordinate_factors(mesh, pml, bend, points):
    """(sx, sy, h) of ``galerkin``'s modal coordinates at any ``points`` (..., 2): what ``mode_coordinates`` takes at centroids."""
    bend = bend or {}
    lo, hi = mesh.nodes.min(axis=0), mesh.nodes.max(axis=0)
    strength, order = pml.get("strength", 3.0), pml.get("order", 2)
    stretch, mapped = np.ones(points.shape, complex), points.astype(complex)
    for dim, sides in enumerate((("left", "right"), ("bottom", "top"))):
        for sign, side in zip((-1, 1), sides):
            width = pml["thickness"].get(side, 0.0)
            if width > 0:
                start = lo[dim] + width if sign < 0 else hi[dim] - width
                depth = np.clip(sign * (points[..., dim] - start), 0, width) / width
                stretch[..., dim] -= 1j * strength * depth ** order
                mapped[..., dim] -= sign * 1j * strength * width / (order + 1) * depth ** (order + 1)
    h = np.ones(points.shape[:-1], complex)
    if bend.get("radius") is not None:
        h = 1 + (mapped[..., 0 if bend.get("axis", "x") == "x" else 1] - bend.get("origin", 0.0)) / bend["radius"]
    return stretch[..., 0], stretch[..., 1], h


def _cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def _whitney(i, j, gradients):
    """l_i grad l_j - l_j grad l_i at the points: (T, Q, 2)"""
    return _POINTS[None, :, i, None] * gradients[:, None, j] - _POINTS[None, :, j, None] * gradients[:, None, i]


class _Cells:
    """The geometry of ``mesh`` over the wavelength, its edges, and the material and coordinate coefficients."""

    def __init__(self, mesh, permittivity, wavelength, boundary, coordinates=None, pml=None, bend=None):
        self.triangles = t = np.asarray(mesh.triangles)
        self.nodes = np.asarray(mesh.nodes) / wavelength
        corners = self.nodes[t]
        a, b = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
        det = _cross(a, b)
        g1, g2 = np.column_stack([b[:, 1], -b[:, 0]]) / det[:, None], np.column_stack([-a[:, 1], a[:, 0]]) / det[:, None]
        self.gradients = np.stack([-g1 - g2, g1, g2], axis=1)
        self.weights = np.abs(det)[:, None] / 2 * _WEIGHTS
        n = mesh.num_nodes
        first = np.stack([np.minimum(t[:, i], t[:, j]) for i, j in _EDGES], axis=1)
        last = np.stack([np.maximum(t[:, i], t[:, j]) for i, j in _EDGES], axis=1)
        code, self.edge = np.unique(first * n + last, return_inverse=True)
        self.edge = self.edge.reshape(first.shape)
        self.ends, self.sign = np.column_stack([code // n, code % n]), np.where(t[:, [0, 1, 2]] == first, 1.0, -1.0)
        held = np.concatenate([np.sort(np.asarray(mesh.boundary_edges[s]), axis=1) for s, kind in boundary.items() if kind == "pec"]
                              or [np.zeros((0, 2), int)])
        self.free = ~np.isin(code, held[:, 0] * n + held[:, 1])
        self.eps = np.asarray(permittivity).astype(complex)
        ones = np.ones(len(t))
        self.node_h = np.ones(n) if coordinates is None else coordinates.node_h
        self.coarse = tuple(f[:, None] for f in ((ones, ones, ones) if coordinates is None else coordinates.factors.T))
        self.fine = self.coarse if coordinates is None else coordinate_factors(
            mesh, pml, bend, (_POINTS @ np.asarray(mesh.nodes)[t]))

    def edge_part(self, matrix, right, count):
        """r^T M^-1 r on the free edges and each triangle's share of it, ``matrix`` (T, 3 count, 3 count) and ``right`` (T, 3 count)
        with ``count`` unknowns on an edge: conjugate gradients preconditioned by the blocks of the edges."""
        E = len(self.ends)
        place = np.concatenate([self.edge + c * E for c in range(count)], axis=1)
        size = place.shape[1]
        M = sp.csr_array(sp.coo_array((matrix.ravel(), (np.repeat(place, size, axis=1).ravel(), np.tile(place, (1, size)).ravel())),
                                      shape=(count * E, count * E)))
        free = np.tile(self.free, count)
        r = np.bincount(place.ravel(), right.real.ravel(), count * E) + 1j * np.bincount(place.ravel(), right.imag.ravel(), count * E)
        r[~free] = 0
        blocks = np.empty((E, count, count), complex)
        for i in range(count):
            for j in range(count):
                blocks[:, i, j] = np.bincount(self.edge.ravel(), matrix[:, range(3 * i, 3 * i + 3), range(3 * j, 3 * j + 3)].real.ravel(), E) \
                    + 1j * np.bincount(self.edge.ravel(), matrix[:, range(3 * i, 3 * i + 3), range(3 * j, 3 * j + 3)].imag.ravel(), E)
        inverse = np.linalg.inv(blocks)

        def precondition(v):
            return np.einsum("eab,be->ae", inverse, v.reshape(count, E)).ravel() * free

        x, rest = np.zeros_like(r), r.copy()
        z = precondition(rest)
        p, rho, total = z, rest @ z, 0.0
        for _ in range(STEPS):
            if rho == 0:
                break
            q = (M @ p) * free
            alpha = rho / (p @ q)
            x, rest = x + alpha * p, rest - alpha * q
            step = alpha * (r @ p)
            total += step
            if abs(step.imag) <= SETTLED * abs(total.imag) and abs(step) <= SETTLED * abs(total):
                break
            z = precondition(rest)
            rho, before = rest @ z, rho
            p = z + rho / before * p
        return np.sum(right * x[place], axis=1)


def _round_edges(cells, regions):
    """Where an interface of two regions is an arc: ``(edge, triangle inside, triangle outside, area)`` with the area between the arc
    and its edge, on the outer side. An edge counts when the interface turns to the same side at both its ends by less than
    ``ARC``; the arc turns by the mean of the two."""
    E = len(cells.ends)
    order = np.argsort(cells.edge.ravel(), kind="stable")
    where, triangle = cells.edge.ravel()[order], order // 3
    twice = np.flatnonzero(where[1:] == where[:-1])
    pair = np.full((E, 2), -1)
    pair[where[twice]] = np.column_stack([triangle[twice], triangle[twice + 1]])
    on = np.flatnonzero((pair[:, 0] >= 0) & (regions[pair[:, 0]] != regions[pair[:, 1]]))
    if not len(on):
        return None
    pair = pair[on]
    pair = np.where((regions[pair[:, 0]] < regions[pair[:, 1]])[:, None], pair, pair[:, ::-1])
    ends = cells.ends[on].copy()
    middle = cells.nodes[ends].mean(axis=1)
    direction = cells.nodes[ends[:, 1]] - cells.nodes[ends[:, 0]]
    inside = _cross(direction, cells.nodes[cells.triangles[pair[:, 0]]].mean(axis=1) - middle) > 0
    ends[~inside] = ends[~inside][:, ::-1]                               # the first region lies to the left of every edge
    direction = cells.nodes[ends[:, 1]] - cells.nodes[ends[:, 0]]
    kind = regions[pair[:, 0]] * (regions.max() + 1) + regions[pair[:, 1]]
    N = len(cells.nodes)
    after = {int(k): i for i, k in enumerate(kind * N + ends[:, 0])}
    follows = np.array([after.get(int(k), -1) for k in kind * N + ends[:, 1]])
    turn_after = np.where(follows >= 0, np.arctan2(_cross(direction, direction[follows]), np.sum(direction * direction[follows], axis=1)), 0.0)
    turn_before = np.zeros(len(on))
    turn_before[follows[follows >= 0]] = turn_after[follows >= 0]
    arc = (turn_before * turn_after > 0) & (np.maximum(np.abs(turn_before), np.abs(turn_after)) < ARC)
    turn = (turn_before + turn_after)[arc] / 2
    if not len(turn):
        return None
    pair, length2 = pair[arc], np.sum(direction[arc] ** 2, axis=1)
    pair = np.where((turn > 0)[:, None], pair, pair[:, ::-1])            # a turn to the left: the first region is the inner one
    return on[arc], pair[:, 0], pair[:, 1], np.abs(turn) * length2 / 12


def vector_shares(cells, regions, neff, field, wavelength, modes, curved=True):
    """The estimated error of n_eff of the ``modes`` of a ``VectorField`` of a solve, as each triangle's share: (len(modes), T).
    ``curved``: the interfaces may be arcs drawn as polygons."""
    k, w, G = 2 * np.pi, cells.weights, cells.gradients
    T = len(w)
    eps = cells.eps[:, None]
    (sx, sy, h), (cx, cy, ch) = cells.fine, cells.coarse

    def coefficients(sx, sy, h):
        return h / (sx * sy), (eps * sy * h / sx, eps * sx * h / sy), (sy / (sx * h), sx / (sy * h)), eps * sx * sy / h

    curl, electric, inverse, axial = coefficients(sx, sy, h)
    curl0, electric0, inverse0, axial0 = coefficients(cx, cy, ch)
    gradient = np.stack([_POINTS[None, :, i, None] * G[:, None, j] + _POINTS[None, :, j, None] * G[:, None, i] for i, j in _EDGES], axis=2)
    faces = np.stack([_POINTS[None, :, m, None] * _whitney(i, j, G) for m, i, j in _FACES], axis=2)
    face_curls = np.stack([_cross(G[:, None, m], _whitney(i, j, G)) + 2 * _POINTS[None, :, m] * _cross(G[:, i], G[:, j])[:, None]
                           for m, i, j in _FACES], axis=2)
    # the functions of W: the transverse part has edge gradients and faces, the longitudinal one edge bubbles
    e = np.concatenate([gradient, np.zeros((T, 6, 3, 2)), faces], axis=2)                       # E_t
    s = np.concatenate([gradient, gradient, faces], axis=2)                                     # E_t + grad E_z

    def gram(f, weight):
        return np.swapaxes(f * weight[..., None], 1, 2) @ f

    fixed = -k ** 2 * (gram(e[..., 0], w * electric0[0]) + gram(e[..., 1], w * electric0[1]))
    fixed[:, 6:, 6:] += gram(face_curls, w * curl0)
    moving = gram(s[..., 0], w * inverse0[0]) + gram(s[..., 1], w * inverse0[1]) + 0j
    moving[:, 3:6, 3:6] -= k ** 2 * gram(np.broadcast_to(_BUBBLES, (T, 6, 3)), w * axial0)
    n_nodes = len(cells.nodes)
    code = field.edges @ np.array([n_nodes, 1])                          # from the lower node to the higher, as cells.ends
    order = np.argsort(code)
    to_field = order[np.searchsorted(code[order], cells.ends @ np.array([n_nodes, 1]))]
    arcs = _round_edges(cells, regions) if curved else None
    out = np.empty((len(modes), T), complex)
    for row, (mode, n) in enumerate(zip(modes, np.asarray(neff)[modes])):
        beta2 = (k * n) ** 2
        transverse = k * n * field.transverse[to_field, mode] / wavelength
        longitudinal = -1j * field.longitudinal[:, mode] * cells.node_h
        local, nodal = transverse[cells.edge] * cells.sign, longitudinal[cells.triangles]
        e_t = sum(local[:, a, None, None] * _whitney(i, j, G) for a, (i, j) in enumerate(_EDGES))
        curl_t = sum(2 * local[:, a] * _cross(G[:, i], G[:, j]) for a, (i, j) in enumerate(_EDGES))[:, None]
        e_z = nodal @ _POINTS.T
        both = e_t + np.einsum("tix,ti->tx", G, nodal)[:, None]
        density = curl * curl_t ** 2 - k ** 2 * (electric[0] * e_t[..., 0] ** 2 + electric[1] * e_t[..., 1] ** 2) \
            + beta2 * (inverse[0] * both[..., 0] ** 2 + inverse[1] * both[..., 1] ** 2 - k ** 2 * axial * e_z ** 2)
        density0 = curl0 * curl_t ** 2 - k ** 2 * (electric0[0] * e_t[..., 0] ** 2 + electric0[1] * e_t[..., 1] ** 2) \
            + beta2 * (inverse0[0] * both[..., 0] ** 2 + inverse0[1] * both[..., 1] ** 2 - k ** 2 * axial0 * e_z ** 2)
        norm = np.sum(w * (inverse0[0] * both[..., 0] ** 2 + inverse0[1] * both[..., 1] ** 2 - k ** 2 * axial0 * e_z ** 2))
        shares = -np.sum(w * (density - density0), axis=1)
        r = np.zeros((T, 8), complex)
        for d in (0, 1):
            r -= k ** 2 * np.einsum("tqa,tq->ta", e[..., d], w * electric[d] * e_t[..., d])
            r += beta2 * np.einsum("tqa,tq->ta", s[..., d], w * inverse[d] * both[..., d])
        r[:, 6:] += np.einsum("tqa,tq->ta", face_curls, w * curl * curl_t)
        r[:, 3:6] -= beta2 * k ** 2 * (w * axial * e_z) @ _BUBBLES
        P = fixed + beta2 * moving
        inner = np.linalg.solve(P[:, 6:, 6:], np.concatenate([r[:, 6:, None], P[:, 6:, :6]], axis=2))
        shares += np.sum(r[:, 6:] * inner[..., 0], axis=1)
        shares += cells.edge_part(P[:, :6, :6] - P[:, :6, 6:] @ inner[..., 1:],
                                  r[:, :6] - np.einsum("tab,tb->ta", P[:, :6, 6:], inner[..., 0]), 2)
        if arcs is not None:
            # the material between an arc and its chord is the outer one; E along the interface and D across it stay
            edge, inner_t, outer_t, area = arcs
            along = cells.nodes[cells.ends[edge, 1]] - cells.nodes[cells.ends[edge, 0]]
            length2 = np.sum(along ** 2, axis=1)
            e_along2 = transverse[edge] ** 2 / length2 + beta2 * longitudinal[cells.ends[edge]].mean(axis=1) ** 2
            normal = np.column_stack([along[:, 1], -along[:, 0]]) / np.sqrt(length2)[:, None]
            d_across = sum(cells.eps[t] * np.sum(e_t[t].mean(axis=1) * normal, axis=1) for t in (inner_t, outer_t)) / 2
            step = cells.eps[inner_t] - cells.eps[outer_t], 1 / cells.eps[inner_t] - 1 / cells.eps[outer_t]
            np.add.at(shares, inner_t, k ** 2 * area * (step[0] * e_along2 - step[1] * d_across ** 2))
        out[row] = shares / norm / (2 * k ** 2 * n)
    return out


def scalar_shares(cells, regions, neff, fields, modes, curved=True):
    """``vector_shares`` of the nodal ``fields`` (N, modes) of the scalar formulation: P = K - k^2 M(eps) + beta^2 M."""
    k, w, G = 2 * np.pi, cells.weights, cells.gradients
    T = len(w)
    eps = cells.eps[:, None]

    def coefficients(sx, sy, h):
        return (h * sy / sx, h * sx / sy), eps * h * sx * sy, sx * sy / h

    stiff, material, mass = coefficients(*cells.fine)
    stiff0, material0, mass0 = coefficients(*cells.coarse)
    gradient = np.stack([_POINTS[None, :, i, None] * G[:, None, j] + _POINTS[None, :, j, None] * G[:, None, i] for i, j in _EDGES], axis=2)
    bubbles = np.broadcast_to(_BUBBLES, (T, 6, 3))

    def gram(f, weight):
        return np.swapaxes(f * weight[..., None], 1, 2) @ f

    fixed = sum(gram(gradient[..., d], w * stiff0[d]) for d in (0, 1)) - k ** 2 * gram(bubbles, w * material0)
    moving = gram(bubbles, w * mass0)
    arcs = _round_edges(cells, regions) if curved else None
    out = np.empty((len(modes), T), complex)
    for row, (mode, n) in enumerate(zip(modes, np.asarray(neff)[modes])):
        beta2 = (k * n) ** 2
        nodal = np.asarray(fields)[cells.triangles, mode].astype(complex)
        slope, u = np.einsum("tix,ti->tx", G, nodal)[:, None], nodal @ _POINTS.T
        density, density0 = (a[0] * slope[..., 0] ** 2 + a[1] * slope[..., 1] ** 2 + (beta2 * c - k ** 2 * b) * u ** 2
                             for a, b, c in ((stiff, material, mass), (stiff0, material0, mass0)))
        shares = -np.sum(w * (density - density0), axis=1)
        r = (w * (beta2 * mass - k ** 2 * material) * u) @ _BUBBLES
        for d in (0, 1):
            r = r + np.einsum("tqa,tq->ta", gradient[..., d], w * stiff[d] * slope[..., d])
        shares = shares + cells.edge_part(fixed + beta2 * moving, r, 1)
        if arcs is not None:
            edge, inner_t, outer_t, area = arcs
            at = np.asarray(fields)[cells.ends[edge], mode].astype(complex).mean(axis=1)
            np.add.at(shares, inner_t, k ** 2 * area * (cells.eps[inner_t] - cells.eps[outer_t]) * at ** 2)
        out[row] = shares / np.sum(w * mass0 * u ** 2) / (2 * k ** 2 * n)
    return out


def loss_error(value, change):
    """The relative error of the loss of n_eff ``value`` whose mesh error is ``change``: |Im value / Im (value + change) - 1|, at most 1."""
    true = (value + change).imag
    return 1.0 if true * value.imag <= 0 else min(abs(value.imag / true - 1), 1.0)


def has_arcs(geometry) -> bool:
    """Whether a document's ``geometry`` draws a circle or an arc. A polygon that a user draws is what it is, however round."""
    if isinstance(geometry, dict):
        return geometry.get("type") == "circle" or "arc" in geometry or any(has_arcs(v) for v in geometry.values())
    return isinstance(geometry, (list, tuple)) and any(has_arcs(v) for v in geometry)


def judge(where, mesh, regions, permittivity, wavelength, inputs, result, curved=True):
    """The mode of one solve whose loss the mesh makes most wrong: ``(error, where, mode, loss, unit, region, length)``, or None where
    no mode has a loss to judge. ``mesh`` and ``wavelength`` have one unit, the micrometre here; ``inputs`` are the solver's own
    (``views.modes_inputs``), ``curved`` is ``has_arcs`` of the document, ``length`` the mean edge of the region that brings the largest part."""
    neff = np.asarray(result["neff"])
    if inputs.pml is None and not np.iscomplexobj(neff):
        return None
    loss = -40 * np.pi / np.log(10) * neff.imag / (wavelength * 1e-6) / 100                   # dB/cm; the kernel's loss is negative
    unit = "dB/cm"
    if inputs.bend is not None:
        loss, unit = loss * 100 * np.pi / 2 * inputs.bend["radius"] * 1e-6, "dB per 90 degrees"
    judged = np.flatnonzero(loss >= SMALLEST)
    if not len(judged):
        return None
    coordinates = None
    if inputs.pml is not None:
        from .physics_pml_modes import coordinates as modal
        coordinates = modal(mesh, inputs.pml, inputs.bend)
    cells = _Cells(mesh, permittivity, wavelength, inputs.boundary, coordinates, inputs.pml, inputs.bend)
    regions = np.asarray(regions)
    if "vector_field" in result:
        shares = vector_shares(cells, regions, neff, result["vector_field"], wavelength, judged, curved)
    else:
        shares = scalar_shares(cells, regions, neff, result["fields"], judged, curved)
    if not np.isfinite(shares).all():
        raise ArithmeticError("the estimate is not a finite number")
    errors = [loss_error(neff[j], change) for j, change in zip(judged, shares.sum(axis=1))]
    worst = int(np.argmax(errors))
    region = int(np.argmax(np.abs(np.bincount(regions, shares[worst].imag))))
    corners = np.asarray(mesh.nodes)[cells.triangles[regions == region]]
    length = float(np.mean(np.linalg.norm(corners - np.roll(corners, 1, axis=1), axis=2)))
    return errors[worst], where, int(judged[worst]), float(loss[judged[worst]]), unit, region, length


def finding(points, names):
    """The warning of a run from what ``judge`` gave for its study points, or None."""
    from physmat.units import Diagnostic
    points = [p for p in points if p is not None and p[0] > LIMIT]
    if not points:
        return None
    error, where, mode, loss, unit, region, length = max(points, key=lambda p: p[0])
    size = length * max(np.sqrt(0.4 * LIMIT / error), 0.25)
    at = "" if where == "single point" else f" at {where}"
    at += f" (and at {len(points) - 1} more of the study's points)" if len(points) > 1 else ""
    return Diagnostic("W-WAVELENGTH-MESH", "mesh.element_size", (
        f"the mesh is coarse for the loss of mode {mode + 1}{at}: {loss:.3g} {unit} may be off by about "
        f"{'100 % or more' if error >= 1 else f'{100 * error:.2g} %'}. The largest part comes from region {names[region]!r}, whose element "
        f"edges are {length:.2g} um long; try {size:.2g} um there and as much finer elsewhere, and compare"))
