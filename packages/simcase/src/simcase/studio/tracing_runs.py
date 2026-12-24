# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's particles-and-rays page: ``POST /api/tracing/check``, ``POST /api/tracing/run``,
``GET /api/tracing/runs/{id}``, ``GET /api/tracing/runs/{id}/record`` and ``POST /api/tracing/runs/{id}/cancel``.

The page opens a document of ``simcase.tracing3d`` (``em.charged_particles3d``, ``flow.particles3d``, ``em.rays3d``),
runs it unchanged with ``simcase.run`` in a **spawn child process** (``Cancel`` ends it) and draws the paths. The run
bookkeeping is the 2D physics page's (``physics2d_runs.Physics2DRuns``): at most one run at a time, a few finished
ones kept. The page never edits a document.

The record is ``studio-tracing3d-run-v1``. Its **tables count every path**; its drawing holds at most ``MAX_PATHS``
paths and ``MAX_POINTS`` points, fewer when the record would pass ``RECORD_BYTES``. The paths drawn are then one of
every boundary reached, way to end and release, and the rest at even steps of their number (``kept_paths``);
the record says how many there are in all::

    {result, run, kind, document, document_sha256, seconds, result_sha256,
     what: "particles" | "rays", total, count_by_status, count_not_arrived, arrivals,
     release_names, statuses, boundary_names, time (s, or null for rays),
     paths: {count, id, release, status, boundary, value (end time or optical path length), end_speed,
             points (count), position, offsets (rays) | speed, speed_scale (particles)},
     surface: {nodes, triangles, groups: [{name, kind: "boundary" | "interface", first, count}]},
     diagnostics, summary, warnings (``run_warnings``: only when there is one)}

Arrays are little-endian base64: coordinates float32 in m, end values float64, indices uint32 or int32. A particle's
position is (S, P, 3) with the output times first. ``speed`` is uint16, a share of ``speed_scale`` (m/s): it only
colours the paths. The coordinates are those of the result, converted to float32 and nothing else.
"""
from __future__ import annotations

import copy
import hashlib
import json
import multiprocessing
import threading
import time
import uuid

import numpy as np
from fastapi import APIRouter, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse

from simcase import Document, DocumentError, run

from . import run_warnings
from .bodies import RequestRefused, exact_json, read_envelope
from .physics2d_runs import NO_STORE, Physics2DRuns, Refused, Run, _found, _refusal, b64, kind_of, text_of

router = APIRouter()
RECORD = "studio-tracing3d-run-v1"
RAYS = "em.rays3d"
TYPES = ("em.charged_particles3d", "flow.particles3d", RAYS)
RUN_PREFIX = "t3d-"
MAX_PATHS = 2_000
MAX_POINTS = 400_000
RECORD_BYTES = 8_000_000
#: base64 bytes of one stored point: float32 x, y, z and, for a particle, a uint16 speed
_POINT_BYTES = {"particles": 14 * 4 / 3, "rays": 12 * 4 / 3}
#: kept for the per-path arrays, the names and the JSON around them
_OTHER_BYTES = 400_000
BUSY = "A particle or ray run is running; wait for it to finish or cancel it."


def read(doc: dict) -> Document:
    """The document read and validated as ``simcase run`` does, or ``Refused`` in the kind's words and path."""
    kind = kind_of(doc)
    if kind not in TYPES:
        raise Refused(400, f"The Particles and rays page runs {', '.join(TYPES)} documents with one physics entry; this "
                           f"document's type is {kind!r}.", code="E-CONTRACT", path="physics")
    try:
        document = Document.from_dict(copy.deepcopy(doc))
        document.validate()
    except DocumentError as exc:
        raise Refused(400, str(exc), code=getattr(exc, "code", None), path=getattr(exc, "path", None)) from exc
    return document


def diagnostics_of(document) -> list:
    return [{"code": d.code, "path": d.path, "message": d.message} for d in document.diagnostics]


# ----------------------------------------------------------------------------- the record

def kept_paths(points: np.ndarray, budget: int, groups=()) -> np.ndarray:
    """The numbers of the paths to draw, given the points of each: all of them, or at most ``MAX_PATHS`` whose points
    stay within ``budget``. ``groups`` are arrays with one label per path (a negative label is none), the most important
    first: the first path of every label is taken before the rest are chosen at even steps of their number, so that a
    rare one is not left out in silence. Only when the labels alone pass a limit are the last of them left out."""
    total = len(points)
    if total <= MAX_PATHS and int(points.sum()) <= budget:
        return np.arange(total, dtype=np.int64)
    must = []
    for labels in groups:
        found, first = np.unique(labels, return_index=True)
        must += [int(k) for label, k in zip(found, first) if label >= 0]
    must = np.array(list(dict.fromkeys(must)) or [0], dtype=np.int64)[:MAX_PATHS]
    must = must[:max(1, int(np.searchsorted(np.cumsum(points[must]), budget, side="right")))]
    count = min(total, MAX_PATHS)
    while count > 0:
        chosen = np.union1d(must, np.arange(count, dtype=np.int64) * total // count)
        used = int(points[chosen].sum())
        if len(chosen) <= MAX_PATHS and used <= budget:
            return chosen
        count = min(count - max(1, len(chosen) - MAX_PATHS), count * budget // used)
    return np.sort(must)


def surface(result) -> dict:
    """The mesh's exterior faces by boundary name and the faces between two regions, on their own nodes."""
    mesh = result.mesh
    names = {tag: name for name, tag in result.tag_of.items()}
    parts = [(names.get(tag, tag), "boundary", np.asarray(faces, dtype=np.int64).reshape(-1, 3))
             for tag, faces in sorted(mesh.tagged_faces.items())]
    tets, regions = np.asarray(mesh.tets, dtype=np.int64), np.asarray(mesh.regions)
    if len(np.unique(regions)) > 1:
        faces = np.sort(np.concatenate([tets[:, c] for c in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])]), axis=1)
        owner = np.tile(regions, 4)
        order = np.lexsort(faces.T[::-1])
        faces, owner = faces[order], owner[order]
        pair = np.flatnonzero(np.all(faces[1:] == faces[:-1], axis=1) & (owner[1:] != owner[:-1]))
        if len(pair):
            parts.append(("between regions", "interface", faces[pair]))
    triangles = np.concatenate([p[2] for p in parts])
    used, index = np.unique(triangles, return_inverse=True)
    groups, first = [], 0
    for name, kind, faces in parts:
        groups.append({"name": name, "kind": kind, "first": first, "count": len(faces)})
        first += len(faces)
    return {"nodes": b64(np.asarray(mesh.nodes)[used], np.float32), "triangles": b64(index, np.uint32), "groups": groups}


def groups_of(result) -> tuple:
    """What a drawing must show one path of: every boundary reached, every way to end, every release."""
    return result.arrival_boundary, result.final_status, result.release_index


def record_of(result) -> dict:
    """The record of a ``simcase.tracing3d`` result, without what the run bookkeeping adds."""
    traced, summary = result.traced, result.summary()
    rays = result.physics_type == RAYS
    what = "rays" if rays else "particles"
    drawn = surface(result)
    room = RECORD_BYTES - _OTHER_BYTES - len(drawn["nodes"]) - len(drawn["triangles"]) - len(text_of(summary))
    budget = max(1, min(MAX_POINTS, int(room / _POINT_BYTES[what])))
    count = np.diff(traced.path_offsets) if rays else np.full(traced.position.shape[1], len(traced.time))
    keep = kept_paths(np.asarray(count, dtype=np.int64), budget, groups_of(result))
    paths = {"count": len(keep), "id": b64(keep, np.uint32), "release": b64(result.release_index[keep], np.uint32),
             "status": b64(result.final_status[keep], np.uint32),
             "boundary": b64(result.arrival_boundary[keep], np.int32)}
    if rays:
        rows = [np.arange(traced.path_offsets[k], traced.path_offsets[k + 1]) for k in keep]
        offsets = np.concatenate([[0], np.cumsum([len(r) for r in rows])])
        paths.update(points=int(offsets[-1]), offsets=b64(offsets, np.uint32),
                     position=b64(traced.path_points[np.concatenate(rows)], np.float32),
                     value=b64(traced.optical_path_length[keep], np.float64))
    else:
        speed = np.linalg.norm(traced.velocity[:, keep], axis=2)
        scale = float(speed.max())
        share = np.rint(speed / scale * 65535) if scale > 0 else np.zeros_like(speed)
        paths.update(points=int(speed.size), position=b64(traced.position[:, keep], np.float32),
                     value=b64(traced.end_time[keep], np.float64), end_speed=b64(speed[-1], np.float64),
                     speed=b64(share, np.uint16), speed_scale=scale)
    arrays = result.arrays()
    out = {"what": what, "total": int(summary[what]), "count_by_status": summary["count_by_status"],
           "count_not_arrived": summary["count_not_arrived"], "arrivals": summary["arrivals"],
           "release_names": summary["release_names"], "statuses": summary["statuses"],
           "boundary_names": summary["boundary_names"], "time": None if rays else np.asarray(traced.time).tolist(),
           "paths": paths, "surface": drawn, "diagnostics": diagnostics_of(result.doc),
           "summary": [result.doc.summary(), *result.result_lines()],
           "result_sha256": {k: hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
                             for k, a in arrays.items()}}
    return run_warnings.add(out, run_warnings.of(result))


# ----------------------------------------------------------------------------- the child and the runs

def child(doc, conn) -> None:
    """In a spawn child: read, run, the record; one message on ``conn``."""
    try:
        start = time.monotonic()
        record = record_of(run(read(doc), verbose=False))
        conn.send(("done", {"record": record, "seconds": time.monotonic() - start}))
    except (DocumentError, Refused) as exc:
        conn.send(("refused", {"detail": str(exc), "code": getattr(exc, "code", None),
                               "path": getattr(exc, "path", None)}))
    except Exception as exc:          # noqa: BLE001 - Studio's policy: a fixed message, the type kept
        conn.send(("failed", {"detail": "The run failed unexpectedly; see the server log.", "code": None,
                              "path": None, "type": type(exc).__name__, "message": str(exc)[:500]}))
    finally:
        conn.close()


class TracingRuns(Physics2DRuns):
    """The particle and ray runs of one server."""

    def __init__(self):
        super().__init__()
        self.context = multiprocessing.get_context("spawn")

    def start(self, doc: dict) -> dict:
        read(doc)
        run_id = RUN_PREFIX + uuid.uuid4().hex[:12]
        with self.lock:
            if any(r.status == "running" for r in self.runs.values()):
                raise Refused(429, BUSY)
            entry = Run(run_id, "tracing3d", copy.deepcopy(doc))
            self._prune()
            self.runs[run_id] = entry
            parent, child_end = self.context.Pipe(duplex=False)
            # The document goes as it came, its keys in their order: where two boundaries meet, the order in which
            # they are named decides whose value an edge takes.
            entry.process = self.context.Process(target=child, args=(entry.doc, child_end), daemon=True)
            entry.process.start()
            child_end.close()
        threading.Thread(target=self._wait, args=(entry, parent), daemon=True).start()
        return {"run": run_id, "status": "running"}

    def _record(self, entry, body):
        out = {"result": RECORD, "run": entry.id, "kind": kind_of(entry.doc), "document": entry.doc,
               "document_sha256": hashlib.sha256(text_of(entry.doc).encode("utf-8")).hexdigest(),
               "seconds": body["seconds"], **body["record"]}
        size = len(text_of(out))
        if size > RECORD_BYTES:           # the surface alone is too large: the paths were already cut to what is left
            entry.status = "failed"
            entry.error = {"detail": f"the record has {size} bytes; Studio keeps at most {RECORD_BYTES} (a larger "
                                     "mesh.element_size, or run the document with simcase run)",
                           "code": "E-MESH-COUNT", "path": "mesh.element_size"}
            return None
        return out


runs = TracingRuns()


# ----------------------------------------------------------------------------- routes

@router.post("/api/tracing/check")
async def tracing_check(request: Request):
    """The reader's verdict on a document: ``{ok, kind, summary, diagnostics}`` or the refusal."""
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"ok": False, "detail": _found(found)}, headers=NO_STORE)
    try:
        document = await run_in_threadpool(read, tree["doc"])
        return JSONResponse({"ok": True, "kind": kind_of(tree["doc"]), "summary": document.summary(),
                             "diagnostics": diagnostics_of(document)}, headers=NO_STORE)
    except Refused as exc:
        return JSONResponse({"ok": False, "detail": exc.message, "code": exc.code, "path": exc.path},
                            headers=NO_STORE)


@router.post("/api/tracing/run")
async def tracing_run(request: Request):
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"detail": _found(found)}, status_code=400, headers=NO_STORE)
    try:
        return JSONResponse(await run_in_threadpool(runs.start, tree["doc"]), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/tracing/runs/{run_id}")
def tracing_status(run_id: str):
    try:
        return JSONResponse(runs.status(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/tracing/runs/{run_id}/record")
def tracing_record(run_id: str):
    try:
        return exact_json(runs.record(run_id))
    except Refused as exc:
        return _refusal(exc)


@router.post("/api/tracing/runs/{run_id}/cancel")
def tracing_cancel(run_id: str):
    try:
        return JSONResponse(runs.cancel(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
