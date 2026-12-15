# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field transfer between two tetrahedral meshes of one run (cad_document_v15.md section 9), on galerkin's
``coupling.transfer3d``.

``interpolate_nodal3d`` moves a nodal field (a temperature) by P1 interpolation; ``project_density3d`` moves a
density per tetrahedron (a heat source) by a degree-2 quadrature rescaled per body so that each body's total
is kept. Both locate each target point among the source tetrahedra of its own body; a point outside them
takes the nearest point of that body's source boundary when it lies within the body's limit (section 9.4)
and refuses the transfer with ``TransferRefused`` ``reason`` ``outside`` beyond it. Two meshes that do not
hold the same bodies refuse with ``reason`` ``bodies``. Meshes are galerkin ``Mesh3D`` in metres whose
``region_names`` name the bodies; limits are in metres per body name.

``TransferPlan3D`` does the same for a coupled loop that moves fields between the same two meshes at every
iterate: it locates the target points once, when first needed, and each later transfer reuses where they
lie, giving the values of the two functions bit for bit.
"""
from dataclasses import dataclass

import numpy as np

__all__ = ["TransferPlan3D", "TransferRefused", "interpolate_nodal3d", "project_density3d"]


class TransferRefused(ValueError):
    """A field that cannot be moved (cad_document_v15.md section 9.4): ``reason`` ``outside`` with ``body``
    (its name), ``point_m`` (the first point beyond the limit, in point order), ``distance_m`` and
    ``limit_m``; or ``reason`` ``bodies`` with ``bodies``, the bodies in one mesh only."""

    def __init__(self, reason, message, **params):
        super().__init__(message)
        self.reason = reason
        self.params = params
        for k, v in params.items():
            setattr(self, k, v)


@dataclass(frozen=True)
class Interpolation:
    """``values`` at the target nodes; ``nodes_outside`` the target nodes that took the rule of section 9.4
    and ``max_outside_m`` their largest distance (0 when none)."""
    values: np.ndarray
    nodes_outside: int
    max_outside_m: float


@dataclass(frozen=True)
class Projection:
    """``raw`` and ``density`` (rescaled) per target tetrahedron; ``bodies`` {name: {"total_source",
    "total_raw", "total_target"}} (W for a heat source density in W/m³); the totals over all bodies and
    both relative errors against the source total; ``points_outside`` the quadrature points that took the
    rule of section 9.4 and ``max_outside_m`` their largest distance."""
    raw: np.ndarray
    density: np.ndarray
    bodies: dict
    total_source: float
    total_raw: float
    total_target: float
    relative_error_raw: float
    relative_error: float
    points_outside: int
    max_outside_m: float


def _bodies(source, target):
    names = list(source.region_names or ())
    other = list(target.region_names or ())
    if names != other:
        only = sorted(set(names) ^ set(other)) or sorted(set(names))
        raise TransferRefused("bodies", "The two meshes do not hold the same bodies.", bodies=only)
    return names


def _limits(names, limits_m):
    return {i: float(limits_m.get(n, 0.0)) for i, n in enumerate(names)}


def _refused(error, names):
    """The first refused point of galerkin's ``TransferRefused`` as this module's refusal."""
    b = int(error.bodies[0])
    return TransferRefused("outside", "A point of the target mesh lies outside the source mesh beyond the limit.",
                           body=names[b], point_m=[float(x) for x in error.points[0]],
                           distance_m=float(error.distances[0]), limit_m=float(error.limits[0]))


def interpolate_nodal3d(source, values, target, limits_m):
    """The nodal field ``values`` of ``source`` at the nodes of ``target`` (section 9.2), each node in its
    body; ``limits_m`` {body name: metres} (section 9.4; a body left out has limit 0). Each value is
    ``v_0 + sum over i = 1..3 of lambda_i (v_i - v_0)`` in the tetrahedron that holds the node, the P1 value
    written so that a uniform field comes back exactly. Returns an ``Interpolation``; raises
    ``TransferRefused``."""
    return TransferPlan3D(source, target, limits_m).interpolate(values)


def project_density3d(source, density, target, limits_m):
    """The density ``density`` (one value per source tetrahedron) on the tetrahedra of ``target`` (section
    9.3): the quadrature's raw density, then each body rescaled to its source total. Returns a
    ``Projection``; raises ``TransferRefused``."""
    from galerkin.coupling import transfer3d as t
    names = _bodies(source, target)
    try:
        got = t.transfer_conservative(source, density, target, limit=_limits(names, limits_m))
    except t.TransferRefused as error:
        raise _refused(error, names) from None
    bodies = {names[b]: {k: float(v) for k, v in entry.items()} for b, entry in sorted(got.bodies.items())}
    return Projection(np.asarray(got.raw, dtype=float), np.asarray(got.density, dtype=float), bodies,
                      float(got.total_source), float(got.total_raw), float(got.total_target),
                      float(got.relative_error_raw), float(got.relative_error), int(got.points_outside),
                      float(got.max_outside))


class TransferPlan3D:
    """Repeated transfers from ``source`` to ``target`` (galerkin ``Mesh3D``, the same bodies) under
    ``limits_m`` {body name: metres}: ``interpolate(values)`` as ``interpolate_nodal3d`` and ``project(density)``
    as ``project_density3d``, with each set of target points (the nodes; the quadrature points of the
    tetrahedra) located on its first use. ``TransferRefused`` as the functions raise it, at that first use."""

    def __init__(self, source, target, limits_m):
        from galerkin.coupling import transfer3d as t
        self.source, self.target = source, target
        self.names = _bodies(source, target)
        self.limit = _limits(self.names, limits_m)
        self._prepared = t.Source(source)
        self._nodes = self._quadrature = None

    def _locate(self, points, bodies):
        from galerkin.coupling import transfer3d as t
        try:
            return t.evaluate_at(self._prepared, points, bodies, limit=self.limit)
        except t.TransferRefused as error:
            raise _refused(error, self.names) from None

    def interpolate(self, values):
        """The nodal ``values`` of the source at the target's nodes (``Interpolation``)."""
        from galerkin.coupling import transfer3d as t
        if self._nodes is None:
            tet, bary, dist = self._locate(self.target.nodes, t.node_bodies(self.target))
            self._nodes = (tet, bary, int((dist > 0).sum()), float(dist.max()) if len(dist) else 0.0)
        tet, bary, outside, worst = self._nodes
        values = np.asarray(values, dtype=float)
        corner = values[self.source.tets[tet]]
        # relative to the tetrahedron's first vertex: the same P1 value, exact for a uniform field (the
        # barycentric coordinates sum to 1 only to rounding, and a uniform temperature that came back off by
        # an ulp would strain a structure at its stress-free temperature)
        out = corner[:, 0] + np.einsum("na,na...->n...", bary[:, 1:], corner[:, 1:] - corner[:, :1])
        return Interpolation(out, outside, worst)

    def project(self, density):
        """The source ``density`` per tetrahedron on the target's tetrahedra, rescaled per body
        (``Projection``)."""
        from galerkin.coupling import transfer3d as t
        density = np.asarray(density, dtype=float)
        if density.shape != (len(self.source.tets),):
            raise ValueError(f"a density has one value per source tetrahedron ({len(self.source.tets)}), "
                             f"got {density.shape}")
        pts, wts = t.RULE2
        if self._quadrature is None:
            body = t.tet_bodies(self.target)
            corner = self.target.nodes[self.target.tets]
            tets, outside, worst = [], 0, 0.0
            chunk = max(1, t.BLOCK // len(pts))
            for s in range(0, len(self.target.tets), chunk):
                x = np.einsum("qa,tab->tqb", pts, corner[s:s + chunk]).reshape(-1, 3)
                tet, _, dist = self._locate(x, np.repeat(body[s:s + chunk], len(pts)))
                tets.append(tet.reshape(-1, len(pts)))
                outside += int((dist > 0).sum())
                worst = max(worst, float(dist.max()))
            vs, vt, sbody = t.volumes(self.source), t.volumes(self.target), t.tet_bodies(self.source)
            self._quadrature = (tets, chunk, body, outside, worst, vs, vt, sbody)
        tets, chunk, body, outside, worst, vs, vt, sbody = self._quadrature
        raw = np.empty(len(self.target.tets))
        for k, tet in enumerate(tets):
            raw[k * chunk:(k + 1) * chunk] = (density[tet] * wts).sum(axis=1)
        out = np.empty_like(raw)
        per = {}
        for b in sorted(set(body.tolist())):
            sb = float(vs[sbody == b] @ density[sbody == b])
            mask = body == b
            rb = float(vt[mask] @ raw[mask])
            scale = sb / rb if rb != 0.0 else (1.0 if sb == 0.0 else np.nan)
            out[mask] = raw[mask] * scale
            per[b] = {"total_source": sb, "total_raw": rb, "total_target": float(vt[mask] @ out[mask])}
        ts = sum(v["total_source"] for v in per.values())
        tr = sum(v["total_raw"] for v in per.values())
        tt = sum(v["total_target"] for v in per.values())
        rel = (lambda x: (x - ts) / ts if ts != 0.0 else 0.0)
        bodies = {self.names[b]: {k: float(v) for k, v in entry.items()} for b, entry in sorted(per.items())}
        return Projection(raw, out, bodies, float(ts), float(tr), float(tt), float(rel(tr)), float(rel(tt)),
                          outside, worst)
