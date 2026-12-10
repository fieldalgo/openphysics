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
PROTOCOL = 5
#: cad_document_v7.md section 10: a document without its files' text, as JSON, is at most this
MAX_BYTES = 128 * 1024
#: section 3: the files' text of a document together (checked by the document readers, not here)
FILE_BYTES = 10 * 1024 * 1024
#: section 10: a CAD request body, refused with HTTP 413 before it is parsed (the files' text as JSON
#: strings, whose escapes at most double it, plus the document)
REQUEST_BYTES = MAX_BYTES + 2 * FILE_BYTES
DOCUMENT_VERSION = 6  # docs/packages/simcase/cad_document_v6.md
_slots = threading.BoundedSemaphore(2)


def _packed(values, dtype):
    return base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode("ascii")


def _file_text_bytes(doc):
    """The UTF-8 bytes of the files' text that ``doc`` carries (version 7 section 3); 0 without files."""
    files = doc.get("files") if isinstance(doc, dict) else None
    if not isinstance(files, list):
        return 0
    return sum(len(f["text"].encode("utf-8", "surrogatepass")) for f in files
               if isinstance(f, dict) and isinstance(f.get("text"), str))


def _without_text(doc):
    """``doc`` with its file entries written without ``text``: what the 128 KiB limit measures."""
    files = doc.get("files") if isinstance(doc, dict) else None
    if not isinstance(files, list):
        return doc
    return dict(doc, files=[{k: v for k, v in f.items() if k != "text"} if isinstance(f, dict) else f
                            for f in files])


def time_limit(doc):
    """Seconds Studio waits for the worker on a request carrying ``doc``: 20 s plus 3 s per MiB of
    file text (cad_document_v7.md section 10)."""
    return 20 + 3 * _file_text_bytes(doc) / (1024 * 1024)


def _encoded(doc):
    """(request bytes, None) or (None, refusal): the document as the worker reads it, after the
    section 10 limit on its JSON without the files' text."""
    if len(reader.dumps(_without_text(doc), separators=(",", ":"), ensure_ascii=False).encode()) > MAX_BYTES:
        return None, dict(ok=False, code="CAD_SIZE",
                          refused="The CAD document, without its files' text, exceeds 128 KiB.")
    return reader.dumps(doc, separators=(",", ":"), ensure_ascii=False).encode(), None


def _timed_out():
    return dict(ok=False, code="CAD_WORKER", params=dict(reason="timeout"),
                refused="The CAD worker exceeded its time limit.")


def faces_of(result):
    """Every face of a protocol 4 reply in body order, each with the ID of its body.

    Display face IDs follow this order (cad_document_v5.md section 7)."""
    return [dict(face, body=body["id"]) for body in result["bodies"] for face in body["face_table"]]


def _display(result):
    bodies = result["bodies"]
    lo = np.min([np.asarray(b["measure"]["bbox"]["min"]) for b in bodies], axis=0) / 1000
    hi = np.max([np.asarray(b["measure"]["bbox"]["max"]) for b in bodies], axis=0) / 1000
    origin = (lo + hi) / 2
    faces, positions, indices, triangle_faces, edges, edge_owners = [], [], [], [], [], []
    first = offset = base = 0
    for body in bodies:
        mesh = body.pop("mesh")
        table = body["face_table"]
        if len(table) != body["measure"]["faces"] or any(f["index"] != i for i, f in enumerate(table)):
            raise ValueError("Incomplete CAD boundary table")
        owners = np.asarray(mesh["owners"])
        if len(owners) != len(mesh["triangles"]) or np.any(owners < 0) or np.any(owners >= len(table)):
            raise ValueError("Invalid display triangle owner")
        order = np.argsort(owners, kind="stable")
        xyz = np.asarray(mesh["vertices_mm"], dtype=float).reshape(-1, 3) / 1000 - origin
        positions.append(xyz)
        indices.append(np.asarray(mesh["triangles"]).reshape(-1, 3)[order] + offset)
        triangle_faces.append(owners[order] + base)
        for i, count in enumerate(np.bincount(owners, minlength=len(table))):
            reference = table[i]["reference"]
            faces.append(dict(id=base + i, axis=None, first_triangle=first, triangle_count=int(count),
                              minus=[body["id"]], plus=[], names=[reference] if reference else []))
            first += int(count)
        for line, adjacent in zip(mesh["edges_mm"], mesh["edge_faces"]):
            for p, q in zip(line, line[1:]):
                edges.extend((p, q))
                edge_owners.append(base + (adjacent[0] if adjacent else 0))
        offset += len(xyz)
        base += len(table)
    return dict(unit="mm", metres_per_unit=0.001, origin_m=origin.tolist(),
                half_extent_m=((hi-lo)/2).tolist(), regions=[dict(name=b["id"], void=False) for b in bodies],
                faces=faces, positions=_packed(np.concatenate(positions), "<f4"),
                indices=_packed(np.concatenate(indices), "<u4"),
                triangle_faces=_packed(np.concatenate(triangle_faces), "<u4"),
                edges=_packed(np.asarray(edges).reshape(-1, 3)/1000-origin, "<f4"),
                edge_faces=_packed(edge_owners, "<u4"))


def conditions(doc):
    """The fixed faces {reference: kelvin} of a version 1-6 document and whether any condition is unresolved.

    Only `fixed_temperature` conditions give faces; an unresolved item of any kind counts (version 6
    section 6). The worker has checked the document before a caller relies on the faces."""
    if not isinstance(doc, dict):
        return {}, False
    if "conditions" in doc:
        items = doc["conditions"] if isinstance(doc["conditions"], list) else []
        fixed = {face: c["kelvin"] for c in items if isinstance(c, dict) and c.get("kind") == "fixed_temperature"
                 for face in c.get("faces") or []}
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


def _check_sources(result):
    """Protocol 3 and 4: each reference is derived from the one source its face alone carries,
    over the faces of every body."""
    table, unresolved = faces_of(result), result["unresolved_sources"]
    if not (isinstance(unresolved, list) and all(isinstance(s, str) for s in unresolved)):
        raise ValueError("Invalid unresolved CAD sources")
    carried = {}
    for face in table:
        sources = face["sources"]
        if not (isinstance(sources, list) and all(isinstance(s, str) for s in sources)
                and sources == sorted(set(sources))):
            raise ValueError("Invalid CAD face sources")
        for source in sources:
            carried[source] = carried.get(source, 0) + 1
        if face["reference"] is not None and (len(sources) != 1 or sources[0] in unresolved):
            raise ValueError("A CAD face reference lacks one unique source")
    shared = {s for f in table if len(f["sources"]) > 1 for s in f["sources"]}
    if not shared | {s for s, n in carried.items() if n > 1} <= set(unresolved):
        raise ValueError("A shared CAD source is not reported as unresolved")


def upgrade(doc):
    """The checked version 6 form of a version 1-6 document: {ok: True, document} or a refusal.

    The worker reads and upgrades the document exactly as Studio does (cad_document_v6.md sections
    11 and 13) and writes every object's keys in the writer's order, which json.loads keeps. A
    document error is refused with its code and JSON pointer, as on replay."""
    def refused(code, message):
        return dict(ok=False, code=code, refused=message)

    problem = check_document(doc)
    if problem:
        return problem
    raw, too_large = _encoded(doc)
    if too_large:
        return too_large
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker:
        return refused("CAD_WORKER", "The SolidCore worker is not installed on this Studio server.")
    if not _slots.acquire(blocking=False):
        return refused("CAD_BUSY", "The CAD worker is busy. Try again.")
    try:
        job = subprocess.run([worker, "--upgrade"], input=raw, capture_output=True, timeout=time_limit(doc),
                             check=True)
        result = json.loads(job.stdout)
        if not result["ok"]:
            return result
        if result["protocol"] != PROTOCOL or result["kernel_commit"] != REVISION:
            return refused("CAD_VERSION", "The installed CAD worker has an incompatible version.")
        if not isinstance(result["document"], dict) or result["document"].get("version") != DOCUMENT_VERSION:
            raise ValueError("The CAD worker did not return a version 6 document")
        return dict(ok=True, document=result["document"])
    except subprocess.TimeoutExpired:
        return _timed_out()
    except (OSError, subprocess.CalledProcessError, ValueError, KeyError, TypeError):
        return refused("CAD_WORKER", "The SolidCore worker could not return a valid body.")
    finally:
        _slots.release()


def replay(doc, *, for_mesh=False, h_mm=None, curve_tolerance_mm=None):
    """Replay ``doc`` in the worker; with ``for_mesh``, ask for its PLC (version 6 section 8).

    ``h_mm`` is the run's target size and ``curve_tolerance_mm`` the optional chord tolerance on
    curved faces; both go to the worker's ``--plc`` request, which checks them.
    """
    def refused(code, message):
        return dict(ok=False, code=code, refused=message)

    problem = check_document(doc)
    if problem:
        return problem
    raw, too_large = _encoded(doc)
    if too_large:
        return too_large
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker:
        return refused("CAD_WORKER", "The SolidCore worker is not installed on this Studio server.")
    if not _slots.acquire(blocking=False):
        return refused("CAD_BUSY", "The CAD worker is busy. Try again.")
    try:
        args = [worker]
        if for_mesh:
            args.append("--plc")
            if h_mm is not None:
                args.append(f"--h-mm={float(h_mm)!r}")
            if curve_tolerance_mm is not None:
                args.append(f"--curve-tolerance-mm={float(curve_tolerance_mm)!r}")
        job = subprocess.run(args, input=raw, capture_output=True, timeout=time_limit(doc), check=True)
        result = json.loads(job.stdout)
        if not result["ok"]:
            return result
        if result["protocol"] != PROTOCOL or result["kernel_commit"] != REVISION:
            return refused("CAD_VERSION", "The installed CAD worker has an incompatible version.")
        if result.get("stage") not in ("empty", "sketch"):
            _check_sources(result)
        if for_mesh:
            if result.get("stage") in ("empty", "sketch"):
                return refused("CAD_MESH", "Extrude a solid before meshing.")
            if result.get("plc", {}).get("version") != 2:
                return refused("CAD_VERSION", "The installed CAD worker lacks the planar boundary adapter.")
        elif result.get("stage") not in ("empty", "sketch"):
            result["display"] = _display(result)
        return result
    except subprocess.TimeoutExpired:
        return _timed_out()
    except (OSError, subprocess.CalledProcessError, ValueError, KeyError, TypeError, IndexError):
        return refused("CAD_WORKER", "The SolidCore worker could not return a valid body.")
    finally:
        _slots.release()
