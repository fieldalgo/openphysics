# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's plates and shells: ``POST /api/shell/check``, ``POST /api/shell/run`` and ``/api/shell/runs/...``.

A third type, the load path of ``mechanics.shell_large_displacement3d``, runs on the same routes in a process of its own, with
``.../stop`` (end after this state and keep the states) and ``.../cancel`` (end now and keep nothing): see ``shell_path``.

One route runs the two static document types ``mechanics.plate2d`` (an isotropic Mindlin plate or a laminate in its
rectangle) and ``mechanics.shell3d`` (a plane, cylinder or sphere shell over its rectangle, isotropic or laminated)
through the public simcase API (``Document`` and ``run``). The check answers the reader's verdict, the triangle count
of the structured grid (2 nx ny) and an estimated solve time from runs measured on one machine; a grid above
``MAX_TRIANGLES`` is refused in Studio's words before solving. At most one run runs; a few finished runs are kept for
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
import logging
import multiprocessing
import threading
import time
import uuid

import numpy as np
from fastapi import APIRouter, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse

from simcase import Document, DocumentError, estimate_plate_shell_solve as solve_estimate, run as simcase_run

from . import run_warnings, shell_path
from .bodies import RequestRefused, exact_json, read_envelope
from .child_end import receive
from .child_end import stop as end_process

router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
RECORD = "studio-shell-run-v1"
PLATE = "mechanics.plate2d"
SHELL = "mechanics.shell3d"
PATH = shell_path.PATH
TYPES = (PLATE, SHELL, PATH)
#: the ends of a run that leave a record
FINISHED = ("done", "stopped")
CANCELLED = "The run was cancelled; nothing of it is kept."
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


def b64(array, dtype) -> str:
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


def estimate(doc: dict) -> float | None:
    """Estimated solve seconds of the document's grid (one thread, the machine the registration measured)."""
    count, kind = triangles_of(doc), kind_of(doc)
    if count is None or kind not in (PLATE, SHELL):
        return None
    layered = bool((entry_of(doc)[1] or {}).get("layers"))
    seconds, _megabytes = solve_estimate("shell" if kind == SHELL else "laminated_plate" if layered else "isotropic_plate",
                                         count)
    return seconds


def path_estimate(doc: dict) -> dict | None:
    """``shell_path.estimate`` of a load path's document; None for the static types."""
    if kind_of(doc) != PATH:
        return None
    nx, ny = (int(v) for v in doc["mesh"]["subdivision_count"])
    path = entry_of(doc)[1].get("path") or {}
    given = path.get("load_factors")
    given = given.get("values") if isinstance(given, dict) else given
    steps = len(given) if given else int((path.get("arc_length") or {}).get("max_steps", shell_path.MAX_STEPS))
    return shell_path.estimate(2 * nx * ny, (nx + 1) * (ny + 1), steps)


def read(doc: dict) -> Document:
    """The document as simcase reads it, or ``Refused`` (400) in the reader's words; another type by name; a grid
    over Studio's bound in Studio's words."""
    kind = kind_of(doc)
    if kind not in TYPES:
        raise Refused(400, f"Plates and shells runs {PLATE}, {SHELL} and {PATH} documents with one physics entry; this "
                           f"document's type is {kind!r}.", code="E-CONTRACT", path="physics")
    name, entry = entry_of(doc)
    for key in LAMINATE_KEYS:
        if key in entry:
            raise Refused(400, NOT_SHOWN.format(key), code="E-CONTRACT", path=f"physics.{name}.{key}")
    if isinstance(doc.get("study"), dict) and doc["study"].get("type") == "ply_discount":
        raise Refused(400, NOT_SHOWN.format("ply_discount"), code="E-CONTRACT", path="study.type")
    if isinstance(doc.get("results"), dict) and doc["results"].get("mesh_check") is True:
        raise Refused(400, "Studio does not show the mesh check yet: this document sets results.mesh_check. Run it with "
                           "simcase, or remove the key.", code="E-CONTRACT", path="results.mesh_check")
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
    return d


def _text(tree) -> str:
    """Canonical JSON of a document (numbers as the floats ``json.loads`` gives)."""
    return json.dumps(tree, sort_keys=True, separators=(",", ":"), default=float)


def values(result) -> dict:
    """The summary's values the screen shows (SI value objects as the summary writes them)."""
    s = result.summary()
    keep = ("engine", "mesh", "strain_energy", "maximum_displacement", "reaction_force_total", "supports", "surface", "layers",
            "laminate")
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
                           "values": b64(v, "f4")}
    for name, comps in TRIANGLE.items():
        if name in a:
            per_triangle[name] = {"unit": SHOWN_UNITS.get(name, units.get(name, "1")),
                                  "components": list(comps[which] or comps[0]), "values": b64(a[name], "f4")}
    out = {"result": RECORD, "run": run_id, "kind": kind, "document": doc_tree,
           "document_sha256": hashlib.sha256(_text(doc_tree).encode("utf-8")).hexdigest(),
           "values": values(result),
           "mesh": {"nodes": b64(nodes, "f8"), "dim": int(nodes.shape[1]), "triangles": b64(tris, "u4"),
                    "node_count": int(n), "triangle_count": int(len(tris))},
           "nodal": nodal, "triangle": per_triangle,
           "frame": b64(np.asarray(a["frame_transform"]).reshape(len(tris), 9), "f4") if kind == SHELL else None,
           "frame_note": "shell per-triangle components are in each facet's frame (e1, e2, n)" if kind == SHELL
           else None,
           "default_field": "deflection" if kind == PLATE else "displacement"}
    run_warnings.add(out, run_warnings.of(result))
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
        #: a load path: its process and the pipe to it, the newest state, and whether the user asked it to stop
        self.process, self.pipe, self.progress, self.stopping = None, None, None, False


class ShellRuns:
    """The plate and shell runs of one server: at most one running, a few finished."""

    def __init__(self, *, start_thread=None, seconds=shell_path.SECONDS, hard_seconds=shell_path.HARD_SECONDS):
        self.lock = threading.Lock()
        self.seconds, self.hard_seconds = seconds, hard_seconds
        self.runs: dict[str, Run] = {}
        self._start_thread = start_thread or (lambda target, args: threading.Thread(target=target, args=args,
                                                                                    daemon=True).start())

    def start(self, doc: dict) -> dict:
        read(doc)
        run_id = RUN_PREFIX + uuid.uuid4().hex[:12]
        with self.lock:
            if any(r.status == "running" for r in self.runs.values()):
                raise Refused(429, BUSY)
            run = Run(run_id, copy.deepcopy(doc))
            self._prune()
            self.runs[run_id] = run
        if kind_of(doc) == PATH:
            self._launch(run)
            return {"run": run_id, "status": "running", "path": path_estimate(doc)}
        self._start_thread(self._work, (run,))
        return {"run": run_id, "status": "running", "estimated_seconds": estimate(doc)}

    # -- a load path, in a process of its own

    def _launch(self, run: Run) -> None:
        context = multiprocessing.get_context("spawn")
        run.pipe, theirs = context.Pipe()
        run.process = context.Process(target=shell_path.child, args=(run.doc, theirs, self.seconds), daemon=True)
        run.process.start()
        theirs.close()
        threading.Thread(target=self._wait, args=(run,), daemon=True).start()

    def _wait(self, run: Run) -> None:
        """Take the messages of a path's process until its end, and end the process itself at the hard limit."""
        body, limit = None, run.started + self.hard_seconds
        try:
            while True:
                try:
                    kind, body = receive(run.pipe, run.process, max(0.0, limit - time.monotonic()))
                except TimeoutError:
                    end_process(run.process)
                    end = "failed", {"detail": shell_path.TOO_LONG.format(seconds=self.hard_seconds, asked=self.seconds),
                                     "code": None, "path": "mesh.subdivision_count"}
                    break
                if kind != "progress":
                    end = kind, body
                    break
                with self.lock:
                    run.progress = body
        except (EOFError, OSError):
            run.process.join(timeout=5)
            killed = (run.process.exitcode or 0) < 0
            end = "failed", {"detail": shell_path.KILLED if killed else "The run's process ended without a result.", "code": None,
                             "path": "mesh.subdivision_count" if killed else None}
        kind, body = end
        record = None
        if kind in FINISHED:
            record = {"result": RECORD, "run": run.id, "kind": PATH, "status": kind, "document": run.doc,
                      "document_sha256": hashlib.sha256(_text(run.doc).encode("utf-8")).hexdigest(), **body["body"]}
        with self.lock:
            if run.status == "running":                        # else cancelled meanwhile: nothing is kept
                if record is not None:
                    if run.stopping and record["path"]["stopped_by"] != "user":
                        record["stop_came_too_late"] = True
                    run.record, run.seconds, run.status = record, body["seconds"], kind
                else:
                    trace = body.pop("traceback", None)
                    if trace:
                        logging.getLogger(__name__).error("shell path %s failed unexpectedly:\n%s", run.id, trace)
                    run.status, run.error = "failed", body
        with self.lock:
            pipe, run.pipe = run.pipe, None
        pipe.close()
        run.process.join(timeout=5)

    def stop(self, run_id) -> dict:
        """Ask a load path to end after the state being solved and keep its states. Asking twice, or after the end, changes
        nothing."""
        run = self.get(run_id)
        with self.lock:
            if run.status == "running" and run.process is not None and not run.stopping:
                run.stopping = True
                try:
                    run.pipe.send("stop")
                except (OSError, AttributeError):              # it has just ended
                    pass
        return self.status(run_id)

    def cancel(self, run_id) -> dict:
        """End a load path at once and keep nothing."""
        run = self.get(run_id)
        with self.lock:
            if run.status != "running" or run.process is None:
                process = None
            else:
                process = run.process
                run.status, run.error = "cancelled", {"detail": CANCELLED, "code": None, "path": None}
        ended = process is None or end_process(process)
        return {**self.status(run_id), "alive": not ended}

    def _prune(self) -> None:
        for wanted, limit in ((lambda r: r.status in FINISHED, MAX_DONE),
                              (lambda r: r.status not in ("running", *FINISHED), MAX_FAILED)):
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
        if run.progress is not None:
            out["progress"] = run.progress
        if run.stopping:
            out["stopping"] = True
        if run.status in FINISHED:
            out["seconds"] = run.seconds
        return out

    def running(self) -> dict:
        """The run that keeps others from starting, or ``{"run": None}``: a page that was opened again, or another window, learns
        here what it may cancel (a load path only)."""
        with self.lock:
            run = next((r for r in self.runs.values() if r.status == "running"), None)
        if run is None:
            return {"run": None}
        return {**self.status(run.id), "kind": kind_of(run.doc), "name": run.doc.get("name"), "can_cancel": run.process is not None,
                "seconds": time.monotonic() - run.started}

    def record(self, run_id) -> dict:
        run = self.get(run_id)
        if run.status not in FINISHED:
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
    """The reader's verdict on a document (the screen checks every edit): ``{ok, triangles, estimated_seconds}`` or
    the refusal with its code and path."""
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"ok": False, "detail": _found(found)}, headers=NO_STORE)
    doc = tree["doc"]
    try:
        await run_in_threadpool(read, doc)
        return JSONResponse({"ok": True, "triangles": triangles_of(doc), "estimated_seconds": estimate(doc),
                             **({"path": path} if (path := path_estimate(doc)) else {})}, headers=NO_STORE)
    except Refused as exc:
        return JSONResponse({"ok": False, "detail": exc.message, "code": exc.code, "path": exc.path,
                             "triangles": triangles_of(doc) if isinstance(doc, dict) else None}, headers=NO_STORE)


@router.get("/api/shell/busy")
def shell_busy():
    return JSONResponse(runs.running(), headers=NO_STORE)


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


@router.post("/api/shell/runs/{run_id}/stop")
def shell_stop(run_id: str):
    try:
        return JSONResponse(runs.stop(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.post("/api/shell/runs/{run_id}/cancel")
def shell_cancel(run_id: str):
    try:
        return JSONResponse(runs.cancel(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
