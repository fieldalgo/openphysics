# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's plates and shells: ``POST /api/shell/check``, ``POST /api/shell/run`` and ``/api/shell/runs/...``.

One route runs the two static document types ``mechanics.plate2d`` (an isotropic Mindlin plate or a laminate in its
rectangle) and ``mechanics.shell3d`` (a plane, cylinder or sphere shell over its rectangle, isotropic or laminated)
through the public simcase API (``Document`` and ``run``). The check answers the reader's verdict, the triangle count
of the structured grid (2 nx ny), with ``results.mesh_check`` that of the second grid, and an estimated time of the
solves from runs measured on one machine; a grid above ``MAX_TRIANGLES``, the second one included, is refused in
Studio's words before solving. At most one run runs; a few finished runs are kept for
their records.

A run's record (``RECORD``) holds the document, the summary's values, the mesh vertices (float64), the nodal fields
on the vertices (the first N rows of the result's vertex-then-midpoint arrays) and the per-triangle fields (float32,
little-endian base64), and for a shell each facet's frame (rows e1, e2, n). Shell per-triangle components are in each
facet's frame, as the engine gives them; the record says so.
"""
from __future__ import annotations

import base64
import copy
import hashlib
import json
import threading
import time
import uuid

import numpy as np
from fastapi import APIRouter, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse

from simcase import Document, DocumentError, run as simcase_run
from simcase.mechanics_mesh_check import estimate as solve_estimate
from simcase.mechanics_shell import checked_grid

from .bodies import RequestRefused, exact_json, read_envelope

router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
RECORD = "studio-shell-run-v1"
PLATE = "mechanics.plate2d"
SHELL = "mechanics.shell3d"
TYPES = (PLATE, SHELL)
MAX_TRIANGLES = 8192
RECORD_BYTES = 8_000_000
MAX_DONE, MAX_FAILED = 4, 4
RUN_PREFIX = "shell-"
BUSY = "A plate or shell run is running; wait for it to finish."
UNKNOWN = "No such run (finished runs are kept a short while; run again)."
#: keys of a laminate document Studio neither shows nor edits: refused by name before a run
LAMINATE_KEYS = ("laminate", "failure")
NOT_SHOWN = 'Studio does not show named laminates or ply failure yet: this document uses "{}". Run it with simcase.'
#: nodal fields (vertex rows): name -> components of a plate, of a shell (None: one value)
NODAL = {"deflection": (None, None), "displacement": (("x", "y"), ("x", "y", "z")),
         "rotation": (("x", "y"), ("x", "y", "z")), "applied_force": (None, ("x", "y", "z")),
         "reaction_force": (None, ("x", "y", "z"))}
#: per-triangle fields: name -> components of a plate, of a shell (facet frame)
TRIANGLE = {"curvature": (("xx", "yy", "xy"), None), "strain": (("xx", "yy", "xy"), None),
            "membrane_force_per_width": (("xx", "yy", "xy"), ("11", "22", "12")),
            "moment_per_width": (("xx", "yy", "xy"), ("11", "22", "12")),
            "shear_force_per_width": (("xz", "yz"), ("13", "23")),
            "transverse_shear_strain": (("xz", "yz"), None)}
#: shown units where the registry's canonical unit reads badly per width
SHOWN_UNITS = {"moment_per_width": "N m/m", "curvature": "1/m", "strain": "1", "transverse_shear_strain": "1"}


class Refused(Exception):
    def __init__(self, status, message, code=None, path=None):
        super().__init__(message)
        self.status, self.message, self.code, self.path = status, message, code, path


def _b64(array, dtype) -> str:
    return base64.b64encode(np.ascontiguousarray(np.asarray(array), dtype=np.dtype(dtype).newbyteorder("<"))
                            .tobytes()).decode("ascii")


def entry_of(doc) -> tuple:
    physics = doc.get("physics") if isinstance(doc, dict) else None
    if not isinstance(physics, dict) or len(physics) != 1:
        return None, None
    name, entry = next(iter(physics.items()))
    return name, entry if isinstance(entry, dict) else None


def kind_of(doc) -> str | None:
    return (entry_of(doc)[1] or {}).get("type")


def triangles_of(doc: dict) -> int | None:
    counts = (doc.get("mesh") or {}).get("subdivision_count")
    try:
        return 2 * int(counts[0]) * int(counts[1])
    except (TypeError, ValueError, IndexError, KeyError):
        return None


def second_triangles(d: Document) -> int | None:
    """The triangles of the second grid of a document read with ``results.mesh_check``; None without the check."""
    if not d.si["results"].get("mesh_check"):
        return None
    nx, ny = checked_grid(d).cells
    return 2 * nx * ny


def estimate(doc: dict, second: int | None = None) -> float | None:
    """Estimated seconds of the solve of the document's grid (one thread, the machine the registration measured) and,
    with ``second`` triangles, of the mesh check's."""
    count, kind = triangles_of(doc), kind_of(doc)
    if count is None or kind not in TYPES:
        return None
    layered = bool((entry_of(doc)[1] or {}).get("layers"))
    section = "shell" if kind == SHELL else "laminated_plate" if layered else "isotropic_plate"
    return sum(solve_estimate(section, n)[0] for n in (count, second) if n)


def read(doc: dict) -> Document:
    """The document as simcase reads it, or ``Refused`` (400) in the reader's words; another type by name; a grid
    over Studio's bound in Studio's words."""
    kind = kind_of(doc)
    if kind not in TYPES:
        raise Refused(400, f"Plates and shells runs {PLATE} and {SHELL} documents with one physics entry; this "
                           f"document's type is {kind!r}.", code="E-CONTRACT", path="physics")
    name, entry = entry_of(doc)
    for key in LAMINATE_KEYS:
        if key in entry:
            raise Refused(400, NOT_SHOWN.format(key), code="E-CONTRACT", path=f"physics.{name}.{key}")
    if isinstance(doc.get("study"), dict) and doc["study"].get("type") == "ply_discount":
        raise Refused(400, NOT_SHOWN.format("ply_discount"), code="E-CONTRACT", path="study.type")
    try:
        d = Document.from_dict(copy.deepcopy(doc))
        d.validate()
    except DocumentError as exc:
        raise Refused(400, str(exc), code=getattr(exc, "code", None), path=getattr(exc, "path", None)) from exc
    count = triangles_of(doc)
    if count is not None and count > MAX_TRIANGLES:
        raise Refused(400, f"the grid has {count} triangles; Studio solves at most {MAX_TRIANGLES} (64 x 64 cells). "
                           "Use fewer cells, or run the document with simcase.", code="E-MESH-COUNT",
                      path="mesh.subdivision_count")
    second = second_triangles(d)
    if second is not None and second > MAX_TRIANGLES:
        grid = checked_grid(d)
        raise Refused(400, f"the mesh check needs a second grid of {grid.cells[0]} x {grid.cells[1]} cells, {second} "
                           f"triangles ({grid.reason}); Studio solves at most {MAX_TRIANGLES}. Use even cell counts, "
                           "switch the check off, or run the document with simcase.", code="E-MESH-COUNT",
                      path="results.mesh_check")
    return d


def _text(tree) -> str:
    """Canonical JSON of a document (numbers as the floats ``json.loads`` gives)."""
    return json.dumps(tree, sort_keys=True, separators=(",", ":"), default=float)


def values(result) -> dict:
    """The summary's values the screen shows (SI value objects as the summary writes them)."""
    s = result.summary()
    keep = ("engine", "mesh", "strain_energy", "maximum_displacement", "reaction_force_total", "surface", "layers",
            "laminate", "mesh_check")
    return {k: s[k] for k in keep if k in s}


def record_of(run_id, doc_tree, result) -> dict:
    """The run's record: every number the screen draws, from the public result."""
    kind = result.physics_type
    a = result.arrays()
    units = result.summary()["field_units"]
    nodes = np.asarray(a["node_coordinates"], float)
    n = len(nodes)
    tris = np.asarray(a["triangles"])
    which = 0 if kind == PLATE else 1
    nodal, per_triangle = {}, {}
    for name, comps in NODAL.items():
        if name in a:
            v = np.asarray(a[name], float)[:n]
            nodal[name] = {"unit": units.get(name, "m"), "components": list(comps[which] or []),
                           "values": _b64(v, "f4")}
    for name, comps in TRIANGLE.items():
        if name in a:
            per_triangle[name] = {"unit": SHOWN_UNITS.get(name, units.get(name, "1")),
                                  "components": list(comps[which] or comps[0]), "values": _b64(a[name], "f4")}
    out = {"result": RECORD, "run": run_id, "kind": kind, "document": doc_tree,
           "document_sha256": hashlib.sha256(_text(doc_tree).encode("utf-8")).hexdigest(),
           "values": values(result),
           "mesh": {"nodes": _b64(nodes, "f8"), "dim": int(nodes.shape[1]), "triangles": _b64(tris, "u4"),
                    "node_count": int(n), "triangle_count": int(len(tris))},
           "nodal": nodal, "triangle": per_triangle,
           "frame": _b64(np.asarray(a["frame_transform"]).reshape(len(tris), 9), "f4") if kind == SHELL else None,
           "frame_note": "shell per-triangle components are in each facet's frame (e1, e2, n)" if kind == SHELL
           else None,
           "default_field": "deflection" if kind == PLATE else "displacement"}
    size = len(_text(out))
    if size > RECORD_BYTES:
        raise Refused(400, f"the record has {size} bytes; Studio keeps at most {RECORD_BYTES}", code="E-MESH-COUNT",
                      path="mesh.subdivision_count")
    return out


# ----------------------------------------------------------------------------- runs

class Run:
    def __init__(self, run_id, doc):
        self.id, self.doc, self.status, self.error, self.record = run_id, doc, "running", None, None
        self.result, self.started, self.seconds = None, time.monotonic(), None


class ShellRuns:
    """The plate and shell runs of one server: at most one running, a few finished."""

    def __init__(self, *, start_thread=None):
        self.lock = threading.Lock()
        self.runs: dict[str, Run] = {}
        self._start_thread = start_thread or (lambda target, args: threading.Thread(target=target, args=args,
                                                                                    daemon=True).start())

    def start(self, doc: dict) -> dict:
        second = second_triangles(read(doc))
        run_id = RUN_PREFIX + uuid.uuid4().hex[:12]
        with self.lock:
            if any(r.status == "running" for r in self.runs.values()):
                raise Refused(429, BUSY)
            run = Run(run_id, copy.deepcopy(doc))
            self._prune()
            self.runs[run_id] = run
        self._start_thread(self._work, (run,))
        return {"run": run_id, "status": "running", "estimated_seconds": estimate(doc, second)}

    def _prune(self) -> None:
        for wanted, limit in ((lambda r: r.status == "done", MAX_DONE),
                              (lambda r: r.status not in ("running", "done"), MAX_FAILED)):
            finished = [k for k, r in self.runs.items() if wanted(r)]
            for k in finished[:-limit] if len(finished) > limit else []:
                del self.runs[k]

    def _work(self, run: Run) -> None:
        try:
            doc = read(run.doc)
            result = simcase_run(doc, verbose=False)
            record = record_of(run.id, run.doc, result)
            with self.lock:
                run.result, run.record = result, record
                run.seconds = time.monotonic() - run.started
                run.status = "done"
        except Refused as exc:
            with self.lock:
                run.status, run.error = "failed", {"detail": exc.message, "code": exc.code, "path": exc.path}
        except DocumentError as exc:
            with self.lock:
                run.status, run.error = "failed", {"detail": str(exc), "code": getattr(exc, "code", None),
                                                   "path": getattr(exc, "path", None)}
        except Exception as exc:          # noqa: BLE001 - Studio's policy: a fixed message, the traceback logged
            import logging
            logging.getLogger(__name__).exception("plate or shell run failed")
            with self.lock:
                run.status, run.error = "failed", {"detail": "The run failed unexpectedly; see the server log.",
                                                   "code": None, "path": None, "type": type(exc).__name__}

    def get(self, run_id) -> Run:
        with self.lock:
            run = self.runs.get(run_id)
        if run is None:
            raise Refused(404, UNKNOWN)
        return run

    def status(self, run_id) -> dict:
        run = self.get(run_id)
        out = {"run": run.id, "status": run.status}
        if run.error:
            out["error"] = run.error
        if run.status == "done":
            out["seconds"] = run.seconds
        return out

    def record(self, run_id) -> dict:
        run = self.get(run_id)
        if run.status != "done":
            raise Refused(409, f"run {run_id} is {run.status}; its record exists once it is done")
        return run.record


runs = ShellRuns()


def _refusal(exc: Refused):
    body = {"detail": exc.message}
    if exc.code:
        body["code"] = exc.code
    if exc.path:
        body["path"] = exc.path
    return JSONResponse(body, status_code=exc.status, headers=NO_STORE)


def _found(found):
    return "; ".join(f"{d.path or '<document>'}: {d.message} ({d.code})" for d in found)


@router.post("/api/shell/run")
async def shell_run(request: Request):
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


@router.post("/api/shell/check")
async def shell_check(request: Request):
    """The reader's verdict on a document (the screen checks every edit): ``{ok, triangles, estimated_seconds}``, with
    the mesh check ``second_triangles`` too, or the refusal with its code and path."""
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"ok": False, "detail": _found(found)}, headers=NO_STORE)
    doc = tree["doc"]
    try:
        second = second_triangles(await run_in_threadpool(read, doc))
        answer = {"ok": True, "triangles": triangles_of(doc), "estimated_seconds": estimate(doc, second)}
        if second is not None:
            answer["second_triangles"] = second
        return JSONResponse(answer, headers=NO_STORE)
    except Refused as exc:
        return JSONResponse({"ok": False, "detail": exc.message, "code": exc.code, "path": exc.path,
                             "triangles": triangles_of(doc) if isinstance(doc, dict) else None}, headers=NO_STORE)


@router.get("/api/shell/runs/{run_id}")
def shell_status(run_id: str):
    try:
        return JSONResponse(runs.status(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/shell/runs/{run_id}/record")
def shell_record(run_id: str):
    try:
        return exact_json(runs.record(run_id))
    except Refused as exc:
        return _refusal(exc)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
