# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Stranded solenoid coils of the 3D magnetic document kinds (format 0.3).

``em.induction_heating3d``, ``em.magnetostatics3d`` and ``em.eddy_current3d`` read the same ``coils`` entry: each
coil is a winding of ``turns`` turns spread uniformly over the annulus ``inner_radius <= r <= outer_radius`` around
the z-parallel axis through ``center``, between ``zmin`` and ``zmax``, carrying the real current amplitude
``current``. Its current density per ampere is ``galerkin.magnetostatics3d.curl_current_density`` of the field
``T = z_hat (turns / (zmax - zmin)) tau(r) chi(z)`` (``tau`` 1 inside the winding, falling linearly to 0 across it,
0 beyond; ``chi`` 1 on [zmin, zmax]): an azimuthal current inside the annulus, divergence free on the mesh by
construction.
"""

from __future__ import annotations

import math

import numpy as np

from . import thermal3d as t3
from .diagnostics import DocumentError

#: a coil whose moment on the mesh differs from the exact one by more than this fraction warns (W-COIL-RESOLUTION)
COIL_MOMENT_TOLERANCE = 2e-2
#: the most ports (coils and conductors) one document gives
MAXIMUM_PORTS = 8
#: a coil's current density must vanish in conducting tetrahedra to this fraction of its largest value (galerkin's)
COIL_LEAK = 1e-9
#: m, the grid of the geometry's coordinates
PICOMETRE = 1e-12
COIL_TYPES = ("solenoid",)
COIL_KEYS = ("type", "center", "inner_radius", "outer_radius", "zmin", "zmax", "turns", "current")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def coil_slots(p: str, *, required: bool) -> list[dict]:
    """The slots of ``<p>.coils`` (``p`` the physics pattern, such as ``physics.*{em.induction_heating3d}``)."""

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    c = "coils.*"
    coils = {"pattern": f"{p}.coils", "kind": "structural", "forms": ["OBJECT"]}
    if required:
        coils["required"] = True
    return [coils, {"pattern": f"{p}.{c}", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.{c}.type", "kind": "enum", "values": list(COIL_TYPES), "required": True},
            q(f"{c}.center", "position", ("SL",), required=True),
            q(f"{c}.inner_radius", "length", required=True), q(f"{c}.outer_radius", "length", required=True),
            q(f"{c}.zmin", "length", required=True), q(f"{c}.zmax", "length", required=True),
            q(f"{c}.turns", "turn_count", ("BC",), required=True),
            q(f"{c}.current", "current", required=True)]


def check_coil(where: str, spec: dict, *, signed: bool = False) -> None:
    """Refuse a coil whose values are out of range (``E-DOMAIN`` at the key). ``signed``: a DC current of either
    sign (its direction; not zero); otherwise a positive amplitude."""
    center = spec["center"]
    if len(center) != 2:
        _refuse("give the axis position [x, y] (two lengths)", f"{where}.center")
    if not 0 <= float(spec["inner_radius"]) < float(spec["outer_radius"]):
        _refuse("inner_radius must be at least 0 and below outer_radius", f"{where}.inner_radius", "E-DOMAIN")
    if not float(spec["zmin"]) < float(spec["zmax"]):
        _refuse("zmax must be above zmin", f"{where}.zmax", "E-DOMAIN")
    if not int(spec["turns"]) >= 1:
        _refuse("give at least one turn", f"{where}.turns", "E-DOMAIN")
    current = float(spec["current"])
    if signed:
        if not (math.isfinite(current) and current != 0):
            _refuse("give a nonzero current (its sign is the winding's direction)", f"{where}.current", "E-DOMAIN")
    elif not current > 0:
        _refuse("must be positive (the current amplitude)", f"{where}.current", "E-DOMAIN")


def winding_field(spec):
    """The field T of one solenoid (per ampere, A/m): ``z_hat n tau(r) chi(z)``; its curl is the winding."""
    cx, cy = (float(v) for v in spec["center"])
    b, c = float(spec["inner_radius"]), float(spec["outer_radius"])
    z0, z1 = float(spec["zmin"]), float(spec["zmax"])
    n = int(spec["turns"]) / (z1 - z0)

    def field(points):
        points = np.asarray(points, dtype=float)
        r = np.hypot(points[:, 0] - cx, points[:, 1] - cy)
        tau = np.clip((c - r) / (c - b), 0.0, 1.0)
        chi = ((points[:, 2] >= z0) & (points[:, 2] <= z1)).astype(float)
        out = np.zeros_like(points)
        out[:, 2] = n * tau * chi
        return out
    return field


def count(mask) -> int:
    return int(np.count_nonzero(mask))


def coil_current_densities(doc, mesh, sigma):
    """``{coil: (T, 3) A/m^2 per ampere}`` in document order, and the edge space; refused (``E-CONTRACT`` at the
    coil) when a winding's ends cut mesh edges, when it carries no current on the mesh or when it passes through a
    tetrahedron whose ``sigma`` is above 0."""
    from galerkin.eddy_current3d import EdgeSpace3D
    from galerkin.magnetostatics3d import curl_current_density
    name, p = next(iter(doc.si["physics"].items()))
    space = EdgeSpace3D(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    tets = np.asarray(mesh.tets)
    edges = np.unique(np.sort(tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), axis=1), axis=0)
    za, zb = nodes[edges[:, 0], 2], nodes[edges[:, 1], 2]
    middle = nodes[edges].mean(axis=1)
    # the geometry is on the integer picometre grid and the coil's ends are not: they may differ by half a picometre
    tolerance = max(1e-9 * float(np.ptp(nodes, axis=0).max()), PICOMETRE)
    out = {}
    for coil, spec in (p.get("coils") or {}).items():
        where = f"physics.{name}.coils.{coil}"
        cx, cy = (float(v) for v in spec["center"])
        inside = np.hypot(middle[:, 0] - cx, middle[:, 1] - cy) < float(spec["outer_radius"])
        for key in ("zmin", "zmax"):
            z = float(spec[key])
            crossing = inside & (np.minimum(za, zb) < z - tolerance) & (np.maximum(za, zb) > z + tolerance)
            if crossing.any():
                _refuse(f"{where}.{key}: {count(crossing)} mesh edge(s) inside the winding's outer radius cross "
                        f"z = {z:.6g} m; the winding's current would be wrong there. Put the coil's zmin and zmax on "
                        "mesh faces (give the coil region its own z range in the geometry) or extend the coil over "
                        "the whole height", f"{where}.{key}")
        density = curl_current_density(mesh, winding_field(spec), space)
        size = np.linalg.norm(density, axis=1)
        top = float(size.max(initial=0.0))
        if not top > 0:
            _refuse(f"{where}: the winding carries no current on the mesh; place the annulus and z range over "
                    "meshed tetrahedra", where)
        leak = (sigma > 0) & (size > COIL_LEAK * top)
        if leak.any():
            names = sorted({mesh.region_names[r] for r in np.asarray(mesh.regions)[leak].tolist()})
            _refuse(f"{where}: the winding passes through the conducting region(s) {t3.plain(names)}; a stranded "
                    "coil lies in non-conducting material", where)
        _moment_check(doc, where, spec, nodes, tets, density, size, top)
        out[coil] = density
    return out, space


def exact_moment(spec) -> float:
    """The magnetic moment (A m^2 per ampere) of the winding: uniform azimuthal current over the annulus,
    ``pi N (c^3 - b^3) / (3 (c - b))``."""
    b, c = float(spec["inner_radius"]), float(spec["outer_radius"])
    return math.pi * int(spec["turns"]) * (c ** 3 - b ** 3) / (3.0 * (c - b))


def mesh_moment(nodes, tets, density, center) -> float:
    """The z moment 1/2 int ((x - cx) J_y - (y - cy) J_x) dV of a per-tetrahedron current density."""
    p = nodes[tets]
    mid = p.mean(axis=1)
    volume = np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6.0
    cx, cy = center
    return 0.5 * float(np.sum(volume * ((mid[:, 0] - cx) * density[:, 1] - (mid[:, 1] - cy) * density[:, 0])))


def _moment_check(doc, where, spec, nodes, tets, density, size, top):
    """``W-COIL-RESOLUTION`` when the winding's moment on the mesh is off its exact value by more than
    ``COIL_MOMENT_TOLERANCE``: the mesh does not resolve the winding's cross-section."""
    from physmat.units import Diagnostic
    center = tuple(float(v) for v in spec["center"])
    ratio = mesh_moment(nodes, tets, density, center) / exact_moment(spec)
    if abs(ratio - 1.0) <= COIL_MOMENT_TOLERANCE:
        return
    carrying = tets[size > COIL_LEAK * top]
    p = nodes[carrying]
    h = float(np.mean([np.linalg.norm(p[:, i] - p[:, j], axis=1).mean()
                       for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))]))
    width = float(spec["outer_radius"]) - float(spec["inner_radius"])
    found = Diagnostic("W-COIL-RESOLUTION", where,
                       f"the winding's magnetic moment on the mesh is {ratio:.3g} times the exact one (the winding is "
                       f"{width:.3g} m wide, the cells carrying it {h:.3g} m on average): forces and fields scale with "
                       "it. Mesh the winding finer than its width, or widen the winding")
    _name, entry = next(iter((doc.data.get("physics") or {}).items()))
    reason = (entry.get("accept") or {}).get(found.code)
    if reason is not None:
        from .diagnostics import acknowledge
        found = acknowledge(found, reason)
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        doc.diagnostics.append(found)
