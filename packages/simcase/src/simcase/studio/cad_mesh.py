# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Mesh the named planar boundary of one replayed CAD body."""
import hashlib
import json
import math
import os
import subprocess
import sys
import threading
from collections import OrderedDict
from decimal import Decimal

import numpy as np

from simcase import DEFAULT_ELEMENT_COUNT_LIMIT, TETRAHEDRA_PER_VOLUME, mesh3d_from_mesher, point_cap
from . import cad_replay, mesh3d_jobs

ADAPTER_VERSION = 1
REL_TOL = 1e-6
_cache = OrderedDict()
_lock = threading.Lock()


def _match(measured, reference):
    if not math.isclose(measured, reference, rel_tol=REL_TOL):
        raise ValueError(f"Mesh measure {measured:g} differs from CAD {reference:g}.")


def _interior_point(points, facet_triangles):
    """A point inside the closed boundary, found without names or axes: beside the largest
    boundary triangle, on the side where a ray crosses the boundary an odd number of times."""
    tris = np.concatenate(facet_triangles)
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    normals = np.cross(b - a, c - a)
    areas = np.linalg.norm(normals, axis=1)
    k = int(areas.argmax())
    centre, normal = tris[k].mean(axis=0), normals[k] / areas[k]
    size = np.linalg.norm(points.max(axis=0) - points.min(axis=0))
    step = min(1e-4 * size, 0.1 * math.sqrt(areas[k] / 2))
    # A direction no face of an axis-aligned or regularly turned model lies along.
    ray = np.array([0.5772156649, 0.6180339887, 0.5338356420])
    ray /= np.linalg.norm(ray)

    def crossings(origin):
        # Moller-Trumbore against every triangle at once.
        e1, e2 = b - a, c - a
        p = np.cross(ray, e2)
        det = np.einsum("ij,ij->i", e1, p)
        ok = np.abs(det) > 1e-30
        inv = np.where(ok, 1 / np.where(ok, det, 1), 0)
        t = origin - a
        u = np.einsum("ij,ij->i", t, p) * inv
        q = np.cross(t, e1)
        v = (q @ ray) * inv
        w = np.einsum("ij,ij->i", e2, q) * inv
        return int(np.count_nonzero(ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (w > 0)))

    inside = [x for x in (centre - normal * step, centre + normal * step) if crossings(x) % 2 == 1]
    if len(inside) != 1:
        raise ValueError("No interior point found for the CAD body.")
    return inside[0]


def _shown(tag):
    """A face's name as shown and saved: its reference, or None for a face without one.

    cad_document_v5.md section 10: such a face (a merged face or a piece of a split face) is meshed
    under the worker's internal tag `?<body>/<n>`, which is never shown as a face name or saved.
    The volume mesh keeps the tag; the solve needs every boundary face.
    """
    return None if tag.startswith("?") else tag


def _build(solid, settings, key):
    import meshloom

    points = np.asarray(solid["plc"]["vertices_mm"], dtype=float) * 1e-3
    facets = solid["plc"]["facets"]
    # Meshing takes one body (cad_document_v5.md section 10). A face without a reference is
    # tagged ?<body>/<n> by the worker: meshed and solved as an insulated face, never a reference.
    (only,) = solid["bodies"]
    table = only["face_table"]
    tags = solid["plc"]["tags"]
    if not all(tags) or len(set(tags)) != len(tags) or len(tags) != len(facets) or len(tags) != len(table):
        raise ValueError("Each CAD facet needs a unique boundary name.")
    seed = _interior_point(points, [points[meshloom.triangulate_facet(points, f).triangles] for f in facets])

    body, measure = only["id"], only["measure"]
    raw = meshloom.generate3d(points, facets, h=settings["h_mm"] * 1e-3, facet_tags=tags,
                              region_points=[(seed, body)], quality=settings["quality"], alpha=settings["alpha"],
                              max_points=point_cap(DEFAULT_ELEMENT_COUNT_LIMIT))
    cells = raw["tetrahedra"]
    if not 0 < len(cells) <= DEFAULT_ELEMENT_COUNT_LIMIT:
        raise ValueError("CAD tetrahedron count is outside the Studio mesh limit.")
    xyz = raw["nodes"][cells]
    # Check orientation before handing anything to a consumer that may normalize it.
    volumes = np.linalg.det(xyz[:, 1:] - xyz[:, :1]) * (1e9 / 6)
    if not np.all(np.isfinite(volumes) & (volumes > 0)):
        raise ValueError("The CAD mesh contains a nonpositive or nonfinite tetrahedron.")
    mesh = mesh3d_from_mesher(raw)
    if mesh.region_names != [body] or not np.all(mesh.regions == 0) or set(mesh.tagged_faces) != set(tags):
        raise ValueError("The CAD body or named exterior faces are missing from the mesh.")
    problems = mesh.validate()
    if problems:
        raise ValueError(problems[0])

    volume = float(volumes.sum())
    _match(volume, measure["volume"])
    boundaries, triangles, owners = [], [], []
    for i, (tag, f) in enumerate(zip(tags, table)):
        face = mesh.tagged_faces[tag]
        a, b, c = mesh.nodes[face].transpose(1, 0, 2)
        area = float(np.linalg.norm(np.cross(b-a, c-a), axis=1).sum() * 5e5)
        _match(area, f["area_mm2"])
        boundaries.append(dict(name=_shown(tag), triangles=len(face), area_mm2=area, cad_area_mm2=f["area_mm2"]))
        triangles.append(face)
        owners.append(np.full(len(face), i))
    surface = np.concatenate(triangles)
    used, local = np.unique(surface, return_inverse=True)
    arrays = dict(nodes=mesh.nodes, surface_nodes=used, surface_triangles=local.reshape(-1, 3),
                  surface_faces=np.concatenate(owners), surface_regions=np.zeros(len(surface), dtype=int))
    lo, hi = np.array([measure["bbox"][k] for k in ("min", "max")]) * 0.001
    view = dict(origin_m=((hi+lo)/2).tolist(), half_extent_m=((hi-lo)/2).tolist(), metres_per_unit=0.001,
                unit="mm", regions=[dict(name=body, void=False)],
                faces=[dict(id=i, axis=None, minus=[body], plus=[], names=[tag] if _shown(tag) else [])
                       for i, tag in enumerate(tags)])
    stats = dict(nodes=mesh.num_nodes, tetrahedra=len(cells), volume_mm3=volume,
                 cad_volume_mm3=measure["volume"], min_signed_volume_mm3=float(volumes.min()))
    display = mesh3d_jobs.pack_surface_view(view, arrays, dict(region_names=[body], stats=stats,
                                             diagnostics=[], estimate=None), key)
    pack = cad_replay._packed
    return dict(stats=stats, boundaries=boundaries, display=display,
                volume_mesh=dict(nodes_m=pack(mesh.nodes, "<f8"), tetrahedra=pack(cells, "<u4"),
                                 regions=pack(mesh.regions, "<u4"), region_names=[body],
                                 boundary_faces={tag: pack(mesh.tagged_faces[tag], "<u4") for tag in tags}))


def generate(doc, h_mm=None, *, jobs):
    from .cad_heat import unresolved_refusal  # cad_heat imports this module
    blocked = unresolved_refusal(doc)  # cad_document_v4.md section 6: an unresolved condition blocks meshing
    if blocked:
        return blocked
    if isinstance(h_mm, bool) or not isinstance(h_mm, (int, float, Decimal)):
        return dict(ok=False, code="CAD_MESH_SIZE", refused="Provide a positive target size in mm.")
    h = float(h_mm)
    if not math.isfinite(h) or h <= 0:
        return dict(ok=False, code="CAD_MESH_SIZE", refused="Provide a positive target size in mm.")
    try:
        import meshloom
    except ImportError:
        return dict(ok=False, code="CAD_MESHER", refused="Install meshloom with its compiled kernel to generate a mesh.")
    if not meshloom.kernel_available():
        return dict(ok=False, code="CAD_MESHER", refused="The compiled meshloom kernel is unavailable.")
    solid = cad_replay.replay(doc, for_mesh=True)
    if not solid["ok"]:
        return solid
    # Sources left with no face do not refuse meshing (section 10); conditions that do not resolve
    # were refused by the worker, and unresolved conditions above.
    (only,) = solid["bodies"]
    if h < (only["measure"]["volume"] * TETRAHEDRA_PER_VOLUME / DEFAULT_ELEMENT_COUNT_LIMIT) ** (1/3):
        return dict(ok=False, code="CAD_MESH_LIMIT", refused="Estimated tetrahedron count exceeds the Studio limit.")
    versions = dict(cad_kernel=solid["kernel_commit"], cad_protocol=solid["protocol"],
                    adapter=ADAPTER_VERSION, meshloom=meshloom.__version__, meshloom_kernel=meshloom.kernel_version())
    settings = dict(h_mm=h, quality="practical", alpha=meshloom.ALPHA)
    identity = dict(versions=versions, settings=settings, body=only["id"], plc=solid["plc"],
                    tags=solid["plc"]["tags"])
    key = hashlib.sha256(json.dumps(identity, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    metadata = dict(key=key, versions=versions, settings=settings)
    owner = "cad-mesh-" + key
    with _lock:
        if key in _cache:
            _cache.move_to_end(key)
            return dict(**_cache[key], reused=True, **metadata)
        if not jobs.claim_slot(owner):
            return dict(ok=False, code="CAD_MESH_BUSY", refused="A 3D computation is running. Try again when it finishes.")
    try:
        # Spawn with the same package search path even when running Studio directly from a checkout.
        job = subprocess.run([sys.executable, "-m", __spec__.name], capture_output=True, timeout=180,
                             check=True, input=json.dumps([solid, settings, key]).encode(),
                             env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
        result = json.loads(job.stdout)
        if not result["ok"]:
            return result
        with _lock:
            _cache[key] = result
            if len(_cache) > mesh3d_jobs.MAX_KEPT:
                _cache.popitem(last=False)
        return dict(**result, reused=False, **metadata)
    except subprocess.TimeoutExpired:
        return dict(ok=False, code="CAD_MESH_TIMEOUT", refused="CAD volume meshing timed out.")
    except (ValueError, OSError, subprocess.CalledProcessError):
        return dict(ok=False, code="CAD_MESH", refused="The volume mesh worker did not finish.")
    finally:
        jobs.release_slot(owner)


if __name__ == "__main__":
    try:
        payload = dict(ok=True, **_build(*json.load(sys.stdin)))
    except (ValueError, ArithmeticError) as exc:
        payload = dict(ok=False, code="CAD_MESH", refused=str(exc))
    print(json.dumps(payload, separators=(",", ":"), allow_nan=False))
