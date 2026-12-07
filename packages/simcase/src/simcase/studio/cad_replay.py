# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Replay the versioned Studio CAD commands in a separate, pinned native worker."""
import base64
import json
import os
import shutil
import subprocess
import threading

import numpy as np

from simcase import reader

REVISION = "021f71592a29056834e713a49926b41980b15825"
MAX_BYTES = 128 * 1024
DOCUMENT_VERSION = 4  # docs/packages/simcase/cad_document_v4.md
_slots = threading.BoundedSemaphore(2)


def _packed(values, dtype):
    return base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode("ascii")


def _display(result):
    mesh = result.pop("mesh")
    body = result["body"]
    box = result["measure"]["bbox"]
    lo, hi = (np.asarray(box[key]) / 1000 for key in ("min", "max"))
    origin = (lo + hi) / 2
    xyz = np.asarray(mesh["vertices_mm"]) / 1000 - origin
    owners = np.asarray(mesh["owners"])
    order = np.argsort(owners, kind="stable")
    indices = np.asarray(mesh["triangles"])[order]
    faces, first = [], 0
    table = result["face_table"]
    if len(table) != result["measure"]["faces"] or any(f["index"] != i for i, f in enumerate(table)):
        raise ValueError("Incomplete CAD boundary table")
    if len(owners) != len(mesh["triangles"]) or np.any(owners < 0) or np.any(owners >= len(table)):
        raise ValueError("Invalid display triangle owner")
    for i, count in enumerate(np.bincount(owners, minlength=len(table))):
        reference = table[i]["reference"]
        faces.append(dict(id=i, axis=None, first_triangle=first, triangle_count=int(count),
                          minus=[body], plus=[], names=[reference] if reference else []))
        first += int(count)
    edges, owners_of_edges = [], []
    for line, adjacent in zip(mesh["edges_mm"], mesh["edge_faces"]):
        for p, q in zip(line, line[1:]):
            edges.extend((p, q))
            owners_of_edges.append(adjacent[0] if adjacent else 0)
    return dict(unit="mm", metres_per_unit=0.001, origin_m=origin.tolist(),
                half_extent_m=((hi-lo)/2).tolist(), regions=[dict(name=body, void=False)],
                faces=faces, positions=_packed(xyz, "<f4"), indices=_packed(indices, "<u4"),
                triangle_faces=_packed(owners[order], "<u4"),
                edges=_packed(np.asarray(edges).reshape(-1, 3)/1000-origin, "<f4"),
                edge_faces=_packed(owners_of_edges, "<u4"))


def conditions(doc):
    """The fixed faces {reference: kelvin} of a version 1-4 document and whether any condition is unresolved.

    The worker has checked the document before a caller relies on the faces."""
    if not isinstance(doc, dict):
        return {}, False
    if "conditions" in doc:
        items = doc["conditions"] if isinstance(doc["conditions"], list) else []
        fixed = {face: c["kelvin"] for c in items if isinstance(c, dict) for face in c.get("faces") or []}
        return fixed, any(isinstance(c, dict) and c.get("unresolved") for c in items)
    fixed = {c["face"]: c["kelvin"] for c in doc.get("fixed_temperatures") or []}
    return fixed, bool(doc.get("pending_temperatures"))


def check_document(doc):
    """Refuse a newer document version without starting a worker; the worker validates the rest."""
    version = doc.get("version") if isinstance(doc, dict) else None
    if isinstance(version, int) and not isinstance(version, bool) and version > DOCUMENT_VERSION:
        return dict(ok=False, code="CAD_VERSION_NEWER", path="/version",
                    refused=f"This CAD document is version {version}, newer than this Studio reads "
                            f"(version {DOCUMENT_VERSION}). Open it in a newer Studio.")
    return None


def replay(doc, *, for_mesh=False):
    def refused(code, message):
        return dict(ok=False, code=code, refused=message)

    problem = check_document(doc)
    if problem:
        return problem
    raw = reader.dumps(doc, separators=(",", ":"), ensure_ascii=False).encode()
    if len(raw) > MAX_BYTES:
        return refused("CAD_SIZE", "The CAD document exceeds 128 KiB.")
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker:
        return refused("CAD_WORKER", "The SolidCore worker is not installed on this Studio server.")
    if not _slots.acquire(blocking=False):
        return refused("CAD_BUSY", "The CAD worker is busy. Try again.")
    try:
        args = [worker, "--plc"] if for_mesh else [worker]
        job = subprocess.run(args, input=raw, capture_output=True, timeout=20, check=True)
        result = json.loads(job.stdout)
        if not result["ok"]:
            return result
        if result["protocol"] != 2 or result["kernel_commit"] != REVISION:
            return refused("CAD_VERSION", "The installed CAD worker has an incompatible version.")
        if for_mesh:
            if result.get("stage") in ("empty", "sketch"):
                return refused("CAD_MESH", "Extrude a solid before meshing.")
            if result.get("plc", {}).get("version") != 1:
                return refused("CAD_VERSION", "The installed CAD worker lacks the planar boundary adapter.")
        elif result.get("stage") not in ("empty", "sketch"):
            result["display"] = _display(result)
        return result
    except subprocess.TimeoutExpired:
        return refused("CAD_TIMEOUT", "CAD replay exceeded its time limit.")
    except (OSError, subprocess.CalledProcessError, ValueError, KeyError, TypeError, IndexError):
        return refused("CAD_WORKER", "The SolidCore worker could not return a valid body.")
    finally:
        _slots.release()
