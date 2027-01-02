# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The experimental Studio 3D heat run: ``POST /api/model3d/run`` and ``/api/model3d/runs/...``.

A run solves a document of a kind in ``run_kinds.RUN_KINDS`` (``thermal.steady3d``, and since T1
``thermal.transient3d``, whose reading, size check, solve child and answers at a study time are in
``heat3d_transient``) in two
steps, ``mesh`` and ``solve``. The mesh step is the 3D mesh job's (``mesh3d_jobs``): a request whose
reuse key matches the component's kept mesh takes it without a process; otherwise the job's spawn
child meshes (the kind's mesher, for ``thermal.steady3d`` ``simcase.build_thermal3d_mesh``) and keeps
the mesh for the component as Mesh does. The solve step runs the kind's solver (for
``thermal.steady3d`` ``simcase.solve_thermal3d``) on a server thread, on the kept mesh read back with
``simcase.mesh3d_from_arrays``. A document of a kind that is not in the table is refused before
anything starts (``E-CONTRACT``). One run at a time, and one mesh child per server: a run that needs a
mesh is refused (429) while a mesh job runs, as a second Mesh is; a run whose mesh is kept needs no child
and solves beside a running mesh job, except a transient run, whose solve child takes the one child slot
(refused while a mesh job runs; no mesh job starts while it solves). Cancel in the mesh step ends the
child; in a steady solve step (which cannot be interrupted) the run is marked cancelled and its result
discarded when the solve returns; a transient run's solve child is ended at once.

Before any process starts the document is read as the kind reads it and the mesh estimate is checked
against ``mesh.element_count_limit``; a refusal is answered in the reader's or the estimate's words. A
connected group of regions with no fixed temperature is refused naming its regions, from galerkin's own
check. The tetrahedra and the solution stay on the server; the answers are the values, the surface
map (T at the surface nodes), a cut by an axis plane (``heat3d_slice.cut``, exact for P1), a probe,
the CSV and JSON exports and the ``thermal-steady3d-run-v1`` record.
"""

from __future__ import annotations

import base64
import copy
import csv
import hashlib
import io
import json
import logging
import re
import tempfile
import threading
import time
import uuid
from dataclasses import dataclass, field, replace
from fractions import Fraction

import numpy as np
from fastapi import APIRouter, Request
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse, Response

from simcase import Document, DocumentError, GeometryError, check_csv_name, HomogenizedMaterialError, mesh3d_from_arrays, parse_geometry, reader, solve_with_warnings
from . import heat3d_slice, heat3d_transient, hexahedra3d_runs, joule3d_runs, material_api, mesh3d_jobs, run_kinds, run_warnings
from .bodies import RequestRefused, exact_json, read_envelope
from .thermal_regions_api import ENCLOSURE_REFUSED, TABLE_REFUSED, conductivity_table_path, enclosure_path

_log = logging.getLogger("simcase.studio")

STEPS = ("mesh", "solve", "done")
#: what each reader of a run's status does with it, one row per status and one column per reader (the page holds
#: the same statuses, ``workspace-model3d-view.mjs`` RUN_STATUSES):
#: ``busy`` (one run at a time; Cancel and shutdown take it), ``bucket`` (which pruning limit counts it: MAX_DONE
#: or MAX_FAILED), ``result`` (``has_result``; its answers, exports and record are given; the byte cap of the stepped
#: kinds counts it). ``stopped``: a load path that stopped, with its converged part (a kind whose answers say
#: ``PARTIAL = True``).
RUN_STATUSES = {
    "running": {"busy": True, "bucket": None, "result": False},
    "done": {"busy": False, "bucket": "done", "result": True},
    "stopped": {"busy": False, "bucket": "done", "result": True},
    "error": {"busy": False, "bucket": "failed", "result": False},
    "cancelled": {"busy": False, "bucket": "failed", "result": False},
    # 3D flow: a long solve waits to be confirmed. Not busy (it holds no process or slot: another run may start, and
    # shutdown and Cancel leave it: Cancel answers "cancelled": false as for any ended run); pruned with the failed
    # runs (it holds no result); its mesh stays kept in the mesh jobs, so "confirmed": true reuses it.
    "confirm": {"busy": False, "bucket": "failed", "result": False},
}


def _is(status: str, column: str):
    """A reader's column of ``RUN_STATUSES`` for a status; a status the table does not hold is a programming error."""
    return RUN_STATUSES[status][column]
BUSY = "Studio is already running one 3D heat model; wait for it or cancel it."
CANCELLED = "Run cancelled; nothing kept."
CONFIRM = ("This solve is estimated to take more than 2 minutes; confirm it to solve on the kept mesh, or make "
           "mesh.element_size larger.")
UNANCHORED = ("Fixed temperature is missing on the connected group of regions {regions}: each connected group "
              "of regions needs one (galerkin: each connected component of the mesh needs a Dirichlet node)")
#: finished runs kept for their answers, counted apart: done runs (the client keeps as many run records,
#: workspace-model3d-session.mjs MAX_RUNS) and failed or cancelled ones, so a failure never drops a result
MAX_DONE = 10
MAX_FAILED = 8
#: run ids whose transient results were dropped over ``heat3d_transient.HELD_BYTES``, with their times
MAX_DROPPED = 64
#: the bytes the finished runs of the stepped kinds (``STEPS = True``: a history per converged load factor) may
#: hold together; the oldest are freed first, the newest is always kept. A freed run answers as a pruned one
#: ("no such 3D heat run"): the page keeps its record and asks for a recompute.
HELD_STEP_BYTES = heat3d_transient.HELD_BYTES
STEADY_TIME = "time: a steady run has no study times"
NO_MODES = "mode: a {kind} run has no modes"
NO_STEPS = "step: a {kind} run has no load steps"
RUN_PREFIX = "h3d-"
_RUN_ID = re.compile(r"h3d-[0-9a-f]{12}")
#: a decimal number as JavaScript's String(Number) writes one ("0.5", "-3", "1e-7", "1.5e+21"), ASCII digits only
_DECIMAL = re.compile(r"[+-]?(?:(\d+)(?:\.(\d*))?|\.(\d+))(?:[eE]([+-]?\d+))?", re.ASCII)
#: the bound on a number the cut, probe and cut-export routes read, checked on its text before any
#: Fraction is built: every number within it is a finite float in metres (the largest length unit is 1 m)
MAX_NUMBER_CHARS = 64
MAX_POWER = 300
OUT_OF_RANGE = (f": the number is out of range (at most {MAX_NUMBER_CHARS} characters, with a power of ten "
                f"from -{MAX_POWER} to {MAX_POWER})")
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
_GALERKIN = re.compile(r"each connected component of the mesh needs a Dirichlet node or positive convection; "
                       r"components \[([0-9, ]*)\] have neither")

Refused = mesh3d_jobs.Refused


MESH_CHECK_REFUSED = ("results.mesh_check: Studio does not show the mesh check of a 3D document yet; run the document with simcase, "
                      "or remove the key")


def document_sha256(doc: dict) -> str:
    """SHA-256 of the whole document in the reuse key's canonical form (``reader.dumps``, keys sorted)."""
    text = reader.dumps(doc, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _b64(array, dtype: str) -> str:
    return base64.b64encode(np.ascontiguousarray(array, dtype=np.dtype(dtype).newbyteorder("<")).tobytes()).decode()


@dataclass
class Run:
    id: str
    key: str
    component: str
    doc: dict = field(repr=False)
    expected: float
    status: str = "running"
    step: str = "mesh"
    started: float = field(default_factory=time.monotonic)
    ended: float | None = None
    error: dict | None = None
    reused: bool = False
    route: str | None = None
    mesh_job: str | None = None
    cancel: bool = False
    result: object = field(default=None, repr=False)
    kept: object = field(default=None, repr=False)
    values: dict | None = field(default=None, repr=False)
    unit: str = "m"
    pm_per_unit: int = 10 ** 12
    solve_process: object = field(default=None, repr=False)     # a transient run's solve child
    solve_dir: str | None = None
    tri_tets: object = field(default=None, repr=False)          # J1: the tetrahedron of each surface triangle
    solve_estimate: dict | None = None                          # a kind's estimate before its solve child
    nbytes: int = 0                                             # the bytes of a stepped kind's held result
    confirmed: bool = False                                     # a long solve the person has agreed to (3D flow)


def held_bytes(value, depth: int = 0, seen=None) -> int:
    """The bytes of the numpy arrays a result holds: its own and those of the objects, mappings and sequences it
    refers to (to depth 5), each array once."""
    seen = set() if seen is None else seen
    if id(value) in seen or depth > 5:
        return 0
    seen.add(id(value))
    if isinstance(value, np.ndarray):
        return int(value.nbytes)
    if isinstance(value, (str, bytes, int, float, bool, type(None))):
        return 0
    if isinstance(value, dict):
        items = value.values()
    elif isinstance(value, (list, tuple)):
        items = value
    elif hasattr(value, "__dict__") or hasattr(value, "__slots__"):
        names = list(getattr(value, "__dict__", {})) + [n for n in getattr(type(value), "__slots__", ()) or ()]
        items = [getattr(value, n, None) for n in names]
    else:
        return 0
    return sum(held_bytes(v, depth + 1, seen) for v in items)


def _unanchored(mesh, message: str) -> str | None:
    """galerkin's refusal of an unanchored mesh component, in region names: its own labels are
    ``connected_components`` of the tetrahedra's edge graph, recomputed here the same way."""
    found = _GALERKIN.search(message)
    if not found:
        return None
    import scipy.sparse as sp
    from scipy.sparse.csgraph import connected_components
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(mesh.num_nodes,) * 2)
    _, labels = connected_components(graph, directed=False)
    groups = []
    for label in (int(v) for v in found.group(1).split(",") if v.strip()):
        tets = np.flatnonzero(labels[mesh.tets[:, 0]] == label)
        names = sorted({mesh.region_names[int(r)] for r in np.unique(mesh.regions[tets])})
        groups.append(UNANCHORED.format(regions=", ".join(repr(n) for n in names)))
    return "; ".join(groups)


def mesh_digest(mesh) -> str:
    """SHA-256 of the mesh itself: node coordinates (float64), tetrahedra (int64), each tetrahedron's region
    index (int64) and the region names, in that order. Equal digests: the same mesh, node for node, whatever
    document text made it; ``key`` (geometry and mesh text) stays the kept-mesh cache key."""
    h = hashlib.sha256()
    for a in (np.asarray(mesh.nodes, dtype=np.float64), np.asarray(mesh.tets, dtype=np.int64),
              np.asarray(mesh.regions, dtype=np.int64)):
        h.update(np.ascontiguousarray(a).tobytes())
    h.update(json.dumps(list(mesh.region_names)).encode())
    return h.hexdigest()


def bounded_number(text: str, what: str, words: str) -> None:
    """Read ``text`` (a query value, or ``str`` of a number the JSON reader gave) as the cut, probe and
    cut-export routes do: a decimal (``_DECIMAL``) or ``Refused`` (400) in ``words``; longer than
    ``MAX_NUMBER_CHARS`` or with a power of ten (the written exponent plus the place of the leading
    significant digit) outside +-``MAX_POWER``, ``Refused`` (400) "<what>: the number is out of range".
    The length is checked first, so the exponent read is short and no Fraction is built for it."""
    if len(text) > MAX_NUMBER_CHARS:
        raise Refused(400, what + OUT_OF_RANGE)
    found = _DECIMAL.fullmatch(text)
    if found is None:
        raise Refused(400, words)
    whole, fraction, only, exponent = found.groups()
    digits = (whole or "") + (fraction or only or "")
    lead = len(digits) - len(digits.lstrip("0"))
    if lead == len(digits):                                     # zero
        return
    power = len(whole or "") - 1 - lead + int(exponent or 0)
    if not -MAX_POWER <= power <= MAX_POWER:
        raise Refused(400, what + OUT_OF_RANGE)


#: the outward heat rate totals of a thermal.steady3d result that the values answer, each only when the
#: document gives its key (the summary names of ``simcase.thermal3d``; 2D results give the same totals)
OUTWARD_RATES = ("outward_convective_heat_rate", "outward_radiative_heat_rate", "outward_natural_convective_heat_rate")


def _answers(run):
    """The run's kind's answers module (``run_kinds.RunKind.answers``; J1: ``joule3d_runs``), or None."""
    row = run_kinds.for_document(run.doc)
    return row.answers if row is not None else None


def _child_kind(doc):
    """The module with ``size_refusal`` and ``held_from`` of a kind solved in a child: its answers module (the
    moisture kinds) or ``heat3d_transient``."""
    return run_kinds.for_document(doc).answers or heat3d_transient


def _timed(result) -> bool:
    """Whether a result answers at study times (``heat3d_transient.Held``, a transient thermoelectric run)."""
    return bool(getattr(result, "HELD_TIMES", False))


def _over(doc, kept) -> dict | None:
    """The refusal of a kind solved in a child on the run's mesh, before that child starts: over the values a run
    keeps (``size_refusal``) or, where the kind has one, over Studio's bounds of a solve (``mesh_refusal``)."""
    kind = _child_kind(doc)
    if hasattr(kind, "mesh_refusal"):
        component = next(iter(doc["geometry"]["components"]))
        return kind.mesh_refusal(doc, mesh3d_from_arrays(kept.mesh_arrays, copy.deepcopy(doc), component))
    words = kind.size_refusal(doc, len(kept.nodes))
    return {"message": words, "code": "E-CONTRACT"} if words else None


def _heat(run) -> bool:
    """Whether the run's kind has a temperature: every kind but those whose answers module says
    ``HEAT = False`` (E1, M1: ``elasticity3d_runs``, ``modes3d_runs``)."""
    return getattr(_answers(run), "HEAT", True)


def read_document(doc: dict) -> None:
    """Read ``doc`` as Run does before it starts anything: one physics entry of a kind in
    ``run_kinds.RUN_KINDS``, then the document as the kind reads it; ``Refused`` (400) in the reader's
    words. One entry of a kind not in the table is refused by name (``E-CONTRACT``). The builder's
    check calls this too, so Run's reason is known on every edit."""
    kind = run_kinds.kind_of(doc)
    if kind is None:
        raise Refused(400, run_kinds.no_kind())
    _face_names_checked(doc)
    if run_kinds.for_document(doc) is None:
        raise Refused(400, run_kinds.not_wired(kind), code="E-CONTRACT")
    table = None if getattr(run_kinds.for_document(doc).answers, "TABLES", False) else conductivity_table_path(doc)
    if table is not None:                           # no Studio payload for k(T) yet; refused by name
        raise Refused(400, table + TABLE_REFUSED, code="E-CONTRACT", path=table)
    enclosure = enclosure_path(doc)
    if enclosure is not None:                       # no Studio payload for radiation exchange yet
        raise Refused(400, enclosure + ENCLOSURE_REFUSED, code="E-CONTRACT", path=enclosure)
    results = doc.get("results")
    if isinstance(results, dict) and results.get("mesh_check") is True:     # no Studio payload, and no word about its cost
        raise Refused(400, MESH_CHECK_REFUSED, code="E-CONTRACT", path="results.mesh_check")
    if kind == heat3d_transient.PHYSICS:
        heat3d_transient.read(doc, Refused)         # Studio's guards and words, then the engine's reader
        return
    answers = run_kinds.for_document(doc).answers
    if answers is not None:
        answers.read(doc, Refused)                  # J1: the kind's reader words, with the refusal's path
        return
    try:
        Document.from_dict(copy.deepcopy(doc))
    except DocumentError as exc:
        raise Refused(400, str(exc), code=getattr(exc, "code", None)) from exc


class Heat3DRuns:
    """The 3D heat runs of one server: at most one running, a few finished."""

    def __init__(self, meshes: mesh3d_jobs.Mesh3DJobs, *, start_thread=None):
        self.meshes = meshes
        self.lock = threading.Lock()
        self.runs: dict[str, Run] = {}
        self.dropped: dict[str, list] = {}          # run id -> study times (s) of a dropped transient run
        self.solve_processes_started = 0
        self._start_thread = start_thread or (lambda target, args: threading.Thread(target=target, args=args,
                                                                                    daemon=True).start())

    # -- start
    def start(self, doc: dict, component: str | None = None, confirmed: bool = False) -> dict:
        try:
            mesh3d_jobs.bound(doc)                 # Studio's piece bound, before the document is read
        except GeometryError as exc:
            raise Refused(400, str(exc), code=exc.code) from exc
        read_document(doc)
        try:
            est = mesh3d_jobs.estimate(doc, component)
        except GeometryError as exc:
            raise Refused(400, str(exc), code=getattr(exc, "code", None)) from exc
        comp = est["component"]
        model_comp = parse_geometry(doc).components[comp]
        key = mesh3d_jobs.reuse_key(doc)
        run_id = RUN_PREFIX + uuid.uuid4().hex[:12]
        with self.lock:
            if any(_is(r.status, "busy") for r in self.runs.values()):
                raise Refused(429, BUSY)
            run = Run(run_id, key, comp, doc, est["seconds"], unit=str(model_comp.length_unit),
                      pm_per_unit=int(model_comp.pm_per_unit), confirmed=bool(confirmed))
            kept = self.meshes.kept_for(doc, comp)
            if kept is not None and run_kinds.for_document(doc).child_solve:
                answers = run_kinds.for_document(doc).answers
                over = None if hasattr(answers, "solve_check") else _over(doc, kept)
                if over:                                           # the mesh is kept: before any process
                    raise Refused(400, over.pop("message"), **over)
                if self.meshes.child_running():                    # its solve child needs the one child slot
                    raise Refused(429, mesh3d_jobs.BUSY)
            if kept is None:
                reply = self.meshes.start(doc, component)          # 429 while a mesh job runs
                if reply["reused"]:
                    kept = self.meshes.kept_for(doc, comp)
                else:
                    run.mesh_job = reply["job"]
            if kept is not None:
                run.reused, run.kept, run.step, run.route = True, kept, "solve", kept.route
            self._prune()
            self.runs[run_id] = run
        try:
            self._start_thread(self._work, (run,))
        except BaseException:
            with self.lock:
                self.runs.pop(run_id, None)
            if run.mesh_job:
                self.meshes.cancel_job(run.mesh_job)
            raise
        return {"run": run_id, "status": "running", "reused": run.reused, "estimate": est, "key": key,
                "mesh_job": run.mesh_job}

    def _prune(self) -> None:
        """Free the oldest finished runs beyond the newest MAX_DONE done and MAX_FAILED failed or
        cancelled runs; the caller holds the lock."""
        for wanted, limit in ((lambda r: _is(r.status, "bucket") == "done", MAX_DONE),
                              (lambda r: _is(r.status, "bucket") == "failed", MAX_FAILED)):
            finished = [k for k, r in self.runs.items() if wanted(r)]
            for k in finished[:-limit] if len(finished) > limit else []:
                del self.runs[k]

    # -- the worker thread
    def _work(self, run: Run) -> None:
        try:
            if run.kept is None:
                kept = self._mesh_step(run)
                if kept is None:
                    return
                with self.lock:
                    if run.status != "running":
                        return
                    run.kept, run.route, run.step = kept, kept.route, "solve"
            if run_kinds.for_document(run.doc).child_solve:
                self._solve_child(run)
            else:
                self._solve_step(run)
        except Exception:
            _log.warning("3D heat run %s failed", run.id, exc_info=True)
            self._finish(run, error={"message": "The run failed unexpectedly; the server log has the details.",
                                     "code": None})

    def _mesh_step(self, run: Run):
        while True:
            if run.cancel:
                return None
            status = self.meshes.status(run.mesh_job)
            if status["status"] == "done":
                break
            if status["status"] != "running":
                self._finish(run, error=status["error"] or {"message": "Meshing ended.", "code": None})
                return None
            time.sleep(0.05)
        kept = self.meshes.kept_for(run.doc, run.component)
        if kept is None:
            self._finish(run, error={"message": "The mesh was replaced by a later one; run again.", "code": None})
        return kept

    def _solve_step(self, run: Run) -> None:
        kept = run.kept
        doc = copy.deepcopy(run.doc)
        mesh = None                                     # a ValueError of mesh3d_from_arrays comes before it
        try:
            if hexahedra3d_runs.wanted(doc):
                result = run_kinds.for_document(doc).solver(doc, kept)
            else:
                mesh = mesh3d_from_arrays(kept.mesh_arrays, doc, run.component)
                result = solve_with_warnings(run_kinds.for_document(doc).solver, Document.from_dict(doc), mesh,
                                               verbose=False)
        except ValueError as exc:                           # DocumentError and GeometryError included
            answers = _answers(run)
            partial = getattr(exc, "partial", None) if getattr(answers, "PARTIAL", False) else None
            if partial is not None and isinstance(exc, DocumentError):
                self._stopped(run, exc, partial, kept)
                return
            if answers is not None and isinstance(exc, (DocumentError, GeometryError)):
                # J1: the engine's words, its keys as the tree's labels
                errors = [d for d in getattr(exc, "diagnostics", None) or [] if getattr(d, "severity", None) == "error"]
                words = answers.studio_words(run.doc, errors[0].message if len(errors) == 1 else str(exc))
                error = {"message": words, "code": getattr(exc, "code", None)}
                if getattr(answers, "ERROR_PATH", False):       # N1: the engine's path, for the tree's mark
                    error["path"] = errors[0].path if len(errors) == 1 else getattr(exc, "path", None)
                self._finish(run, error=error)
                return
            # a refusal of an unanchored group is said in region names: the kind's own check before the solve
            # (simcase.thermal3d.check_anchors, which carries them) or galerkin's (E-CONTRACT at physics.<n>)
            loose = getattr(exc, "unanchored_regions", None)
            if loose:
                words = "; ".join(UNANCHORED.format(regions=", ".join(repr(n) for n in names)) for names in loose)
            else:
                words = None if mesh is None else _unanchored(getattr(mesh, "mesh", mesh), str(exc))
            self._finish(run, error={"message": words or str(exc),
                                     "code": "E-CONTRACT" if words else getattr(exc, "code", None)})
            return
        values = self._values(run, result, kept)
        if getattr(_answers(run), "STEPS", False):
            run.nbytes = held_bytes(result)
        self._finish(run, result=result, values=values)
        if run.nbytes:
            self._hold_steps()

    def _stopped(self, run: Run, exc, partial, kept) -> None:
        """A load path that stopped (``E-PATH-STOPPED`` with ``partial``): the run keeps the converged part, its values
        say ``complete: false`` and ``stopped``, and ``error`` holds the kind's words, code and path."""
        errors = [d for d in getattr(exc, "diagnostics", None) or [] if getattr(d, "severity", None) == "error"]
        message = errors[0].message if len(errors) == 1 else str(exc)
        error = {"message": _answers(run).studio_words(run.doc, message), "code": getattr(exc, "code", None),
                 "path": errors[0].path if len(errors) == 1 else getattr(exc, "path", None)}
        values = self._values(run, partial, kept)
        run.nbytes = held_bytes(partial)
        self._finish(run, result=partial, values=values, error=error)
        self._hold_steps()

    def _solve_child(self, run: Run) -> None:
        """A transient run's solve: after the size check, ``heat3d_transient.child`` in a spawn child that
        holds the one child slot; Cancel ends it. The child's files are read back and removed."""
        kept = run.kept
        a = _answers(run)
        if hasattr(a, "solve_check"):               # a kind's own bound and estimate on the kept mesh (3D flow)
            try:
                over, est = a.solve_check(copy.deepcopy(run.doc), mesh3d_from_arrays(kept.mesh_arrays, copy.deepcopy(run.doc),
                                                                                     run.component))
            except (DocumentError, GeometryError) as exc:
                self._finish(run, error={"message": str(exc), "code": getattr(exc, "code", None),
                                         "path": getattr(exc, "path", None)})
                return
            if over:                                # a dict carries its own code and path (explicit dynamics)
                error = dict(over) if isinstance(over, dict) else {"message": over, "code": "E-MESH-COUNT",
                                                                   "path": "mesh.element_size"}
                with self.lock:
                    run.solve_estimate = est
                self._finish(run, error=error)
                return
            with self.lock:
                run.solve_estimate = est
            if est and est.get("confirm") and not run.confirmed:
                # a long solve asks once: the run stops here with its estimate, the mesh stays kept, and Run with
                # "confirmed": true solves on it
                self._finish(run, confirm={"message": CONFIRM, "code": "W-CONFIRM", "estimate": est})
                return
        else:
            over = _over(run.doc, kept)
            if over:                                # after the mesh step, before the solve child
                self._finish(run, error=over)
                return
        child = getattr(a, "child", heat3d_transient.child)
        held_from = _child_kind(run.doc).held_from
        with self.lock:                             # a run that was cancelled takes no slot any more
            if run.cancel:
                return
            claimed = self.meshes.claim_slot(run.id)
        if not claimed:
            self._finish(run, error={"message": BUSY, "code": None})
            return
        workdir, process, receive, outcome, finish = None, None, None, ("ended", None), None
        try:
            workdir = tempfile.mkdtemp(prefix="openphysics-solve3d-")
            np.savez(f"{workdir}/{heat3d_transient.MESH}", **kept.mesh_arrays)
            receive, send = self.meshes.ctx.Pipe(duplex=False)
            process = self.meshes.ctx.Process(target=child,
                                              args=(copy.deepcopy(run.doc), run.component, workdir, send),
                                              daemon=True, name=f"openphysics-solve3d-{run.id}")
            with self.lock:
                if run.cancel:
                    return
                process.start()
                run.solve_process, run.solve_dir = process, workdir
                self.solve_processes_started += 1
            send.close()
            while not run.cancel:
                try:
                    message = receive.recv() if receive.poll(0.1) else None
                except (EOFError, OSError):
                    break
                if message is not None and message[0] != "step":
                    outcome = message
                    break
                if message is None and not process.is_alive() and not receive.poll(0):
                    break
            if run.cancel:
                return
            value = outcome[1] or {}
            if outcome[0] == "done":
                held = held_from(workdir, kept.mesh_arrays, copy.deepcopy(run.doc), run.component)
                answers = _answers(run)
                finish = {"result": held, "values": self._values(run, held, kept)}
                if getattr(a, "TIMES", False):
                    run.nbytes = held.nbytes
                if hasattr(answers, "kept_for"):        # a contact's two sides: this run's own surface
                    finish["kept"] = answers.kept_for(kept, held)
            elif outcome[0] == "error" and value.get("message"):
                finish = {"error": {"message": value["message"], "code": value.get("code")}}
                if getattr(a, "ERROR_PATH", False) and value.get("path"):
                    finish["error"]["path"] = value["path"]
            elif outcome[0] == "error":
                _log.warning("3D heat run %s: the solve child failed: %s", run.id, value.get("detail"))
                finish = {"error": {"message": "The run failed unexpectedly; the server log has the details.",
                                    "code": None}}
            else:
                finish = {"error": {"message": f"The solve process ended unexpectedly (exit code {process.exitcode}).",
                                    "code": None}}
        finally:
            mesh3d_jobs._stop(process)
            if receive is not None:
                receive.close()
            mesh3d_jobs.remove_tree(workdir)
            self.meshes.release_slot(run.id)
        # only now publish: a finished run has no child, no directory and does not hold the slot
        self._finish(run, **finish)
        if "result" in finish:
            self._hold_steps() if getattr(a, "TIMES", False) else self._hold()

    def _hold_steps(self) -> None:
        """Keep the finished runs of the stepped kinds within ``HELD_STEP_BYTES``: the oldest are freed first;
        the newest is always kept."""
        with self.lock:
            held = [r for r in self.runs.values() if _is(r.status, "result") and r.nbytes]
            total = sum(r.nbytes for r in held)
            for r in held[:-1]:
                if total <= HELD_STEP_BYTES:
                    break
                total -= r.nbytes
                del self.runs[r.id]

    def _hold(self) -> None:
        """Keep the finished transient runs within ``heat3d_transient.HELD_BYTES``: the oldest go first
        (their answers then ask for a recompute); the newest is always kept. A flow run has no study times
        and is not counted."""
        with self.lock:
            held = [r for r in self.runs.values() if r.status == "done"
                    and getattr(r.result, "time", None) is not None and hasattr(r.result, "nbytes")]
            total = sum(r.result.nbytes for r in held)
            for r in held[:-1]:
                if total <= heat3d_transient.HELD_BYTES:
                    break
                total -= r.result.nbytes
                self.dropped[r.id] = np.asarray(getattr(r.result, "time", ())).tolist()   # none: a run without times
                del self.runs[r.id]
            while len(self.dropped) > MAX_DROPPED:
                del self.dropped[next(iter(self.dropped))]

    def _finish(self, run: Run, *, result=None, values=None, error=None, confirm=None, kept=None) -> None:
        """``done`` (a result), ``error`` (an error), ``stopped`` (both: a load path's converged part and the
        kind's words for the stop), or ``confirm`` (a long solve waiting to be confirmed, with its estimate)."""
        with self.lock:
            if run.cancel or run.status != "running":
                return                                      # a cancelled run keeps nothing
            run.ended = time.monotonic()
            if confirm is not None:
                run.status, run.error = "confirm", confirm
            elif result is not None and error is not None:
                run.status, run.step, run.result, run.values, run.error = "stopped", "done", result, values, error
            elif error is not None:
                run.status, run.error, run.kept = "error", error, None
            else:
                run.status, run.step, run.result, run.values = "done", "done", result, values
                run.kept = kept or run.kept
            self._prune()

    # -- values
    def _values(self, run: Run, result, kept) -> dict:
        if hasattr(_answers(run), "run_values") or _timed(result):
            stats = dict(kept.stats or {})
            return getattr(_answers(run), "run_values", lambda held, studio: heat3d_transient.values(
                held.summary, studio))(result, {
                "run": run.id, "component": run.component, "document_sha256": document_sha256(run.doc),
                "mesh": {**stats, "route": run.route, "reused": run.reused, "key": run.key,
                         "tetrahedra": int(result.mesh.num_tets), "nodes": int(result.mesh.num_nodes)}})
        answers = _answers(run)
        if not getattr(answers, "HEAT", True):           # E1, M1: a kind without a temperature
            mesh = result.mesh
            counts = {"tetrahedra": int(mesh.num_tets)} if not hexahedra3d_runs.wanted(run.doc) else {}
            return answers.values(result, run, {"run": run.id, "component": run.component,
                                                "document_sha256": document_sha256(run.doc)},
                                  {**dict(kept.stats or {}), "route": run.route, "reused": run.reused, "key": run.key,
                                   **counts, "nodes": int(mesh.num_nodes),
                                   "digest": mesh_digest(mesh)})
        mesh, T = result.mesh, np.asarray(result.temperature)
        joule = answers is not None
        summary = answers.balance_values(result) if joule else result.summary()
        balance = answers.heat_summary(result) if hasattr(answers, "heat_summary") else summary   # S1

        def extreme(i: int, name: str) -> dict:
            nodes, elements = _temperature_nodes(result)
            tets = np.flatnonzero(np.any(elements == i, axis=1))
            return {"value": float(T[i]), "unit": "K", "node": i, "position_m": nodes[i].tolist(),
                    "region": mesh.region_names[int(mesh.regions[tets[0]])], "quantity": name}
        stats = dict(kept.stats or {})
        out = {"run": run.id, "component": run.component, "document_sha256": document_sha256(run.doc),
               **(summary if joule else {}),          # J1: the engine's balance keys, then F3's heat keys
                "heat_rate_by_selection": {k: {"value": v, "unit": "W"} for k, v in result.heat_rates_by_boundary().items()},
                "heat_rate_rule": result.heat_rate_rule,
                "total_source": {"value": float(np.sum((answers.heat_of(result) if joule else result.solution).generated_heat_rate)),
                                 "unit": "W"},
                "balance_residual": balance["heat_rate_imbalance"],
                "relative_balance_residual": balance["relative_conservation_residual"],
                "temperature_min": extreme(int(np.argmin(T)), "minimum_temperature"),
                "temperature_max": extreme(int(np.argmax(T)), "maximum_temperature"),
                "mesh": {**stats, "route": run.route, "reused": run.reused, "key": run.key,
                         "tetrahedra": int(mesh.num_tets), "nodes": int(mesh.num_nodes), "digest": mesh_digest(mesh)}}
        if not joule:                                 # thermal.steady3d: the boundary condition totals it gives
            for key in OUTWARD_RATES:
                if key in summary:
                    out[key] = {"value": float(summary[key]["value"]), "unit": "W"}
        extra = getattr(answers, "extra_values", None)
        if extra is not None:                         # S1: the kind's values after F3's heat keys
            out.update(extra(result, run))
        return out

    # -- status, cancel
    def get(self, run_id: str, time=None) -> Run:
        if not isinstance(run_id, str) or not _RUN_ID.fullmatch(run_id):
            raise Refused(404, "no such 3D heat run")
        with self.lock:
            run = self.runs.get(run_id)
            times = self.dropped.get(run_id)
        if run is None and times is not None:
            try:
                i = heat3d_transient.time_index(times, time)
            except ValueError:
                raise Refused(404, heat3d_transient.GONE) from None
            raise Refused(404, heat3d_transient.RECOMPUTE.format(time=heat3d_transient.show_time(times[i], times)))
        if run is None:
            raise Refused(404, "no such 3D heat run")
        return run

    def status(self, run_id: str) -> dict:
        run = self.get(run_id)
        with self.lock:
            end = run.ended if run.ended is not None else time.monotonic()
            elapsed = end - run.started
            return {"run": run.id, "status": run.status, "step": run.step, "steps": list(STEPS),
                    "elapsed_s": round(elapsed, 3), "expected_s": run.expected,
                    # the expected time is the mesh step's estimate, so only the mesh step can run longer
                    "longer_than_estimate": run.status == "running" and run.step == "mesh"
                    and elapsed > 2 * run.expected,
                    "reused": run.reused, "route": run.route, "error": run.error,
                    "has_result": _is(run.status, "result"), "key": run.key, "mesh_job": run.mesh_job,
                    **({"solve_estimate": run.solve_estimate} if run.solve_estimate is not None else {})}

    def cancel(self, run_id: str) -> dict:
        run = self.get(run_id)
        with self.lock:
            if not _is(run.status, "busy"):
                return {"run": run.id, "status": run.status, "cancelled": False}
            run.cancel = True
            step = run.step
            run.status, run.ended, run.kept = "cancelled", time.monotonic(), None
            run.error = {"message": CANCELLED, "code": None}
        reply = {"run": run.id, "status": "cancelled", "cancelled": True, "message": CANCELLED, "step": step}
        if step == "mesh" and run.mesh_job:
            reply["mesh"] = self.meshes.cancel_job(run.mesh_job)
        if run.solve_process is None:                       # no child yet, and none is started any more
            self.meshes.release_slot(run.id)
        else:                                               # a transient run's solve child: end it now
            exited = mesh3d_jobs._stop(run.solve_process)
            mesh3d_jobs.remove_tree(run.solve_dir)
            if exited:        # free the one child slot now: the receiving thread may not see the pipe's end for a while
                self.meshes.release_slot(run.id)
            reply["solve"] = {"exited": exited}
        return reply

    def shutdown(self) -> None:
        with self.lock:
            running = [r.id for r in self.runs.values() if _is(r.status, "busy")]
        for run_id in running:
            self.cancel(run_id)

    def done(self, run_id: str, time=None) -> Run:
        run = self.get(run_id, time)
        if not _is(run.status, "result"):
            raise Refused(409, f"the 3D heat run is {run.status}; it has no result")
        return run

    def _at(self, run: Run, time, *, allow_all=False):
        """``(T at the request's study time, its index)``; a steady run takes no time (index None)."""
        if not _timed(run.result):
            if time is not None:
                raise Refused(400, STEADY_TIME)
            return np.asarray(run.result.temperature), None
        try:
            i = heat3d_transient.time_index(run.result.time, time, allow_all=allow_all)
        except ValueError as exc:
            raise Refused(400, str(exc)) from None
        return (run.result.temperature if i == "all" else run.result.temperature[i]), i

    def _field(self, run: Run, value) -> str:
        """The requested field (``temperature`` when none is named); a heat run takes temperature only."""
        try:
            name = (_answers(run) or joule3d_runs).field_of(value)
        except ValueError as exc:
            raise Refused(400, str(exc)) from None
        if name != "temperature" and _answers(run) is None:
            raise Refused(400, joule3d_runs.HEAT_ONLY)
        check = getattr(_answers(run), "check_field", None)
        if check is not None:                           # N1: a field kept at the end of the load path only
            try:
                check(run.result, name)
            except ValueError as exc:
                raise Refused(400, str(exc)) from None
        return name

    def _mode(self, run: Run, mode, time=None, step=None, *, allow_all=False) -> Run:
        """E1, M1: a kind without a temperature takes no study time; a kind with modes answers one mode
        (``mode``, 1-based; mode 1 when None): the run with that mode's view as its result. Any other kind
        refuses ``mode``. N1: a kind with load steps answers one converged load factor (``step``, 1-based;
        the last when None) the same way; any other kind refuses ``step``. X1: a kind with output times answers
        one (``time``, the index; the last when None)."""
        a = _answers(run)
        if getattr(a, "TIMES", False):
            if mode is not None:
                raise Refused(400, NO_MODES.format(kind=run_kinds.kind_of(run.doc)))
            if step is not None:
                raise Refused(400, NO_STEPS.format(kind=run_kinds.kind_of(run.doc)))
            try:
                view = a.at_time(run.result, time, allow_all=allow_all)
            except ValueError as exc:
                raise Refused(400, str(exc)) from None
            return replace(run, result=view, tri_tets=run.tri_tets)
        if not _heat(run) and time is not None:
            raise Refused(400, STEADY_TIME)
        if getattr(a, "STEPS", False):
            if mode is not None:
                raise Refused(400, NO_MODES.format(kind=run_kinds.kind_of(run.doc)))
            try:
                view = a.at_step(run.result, step)
            except ValueError as exc:
                raise Refused(400, str(exc)) from None
            return replace(run, result=view, tri_tets=run.tri_tets)
        if step is not None:
            raise Refused(400, NO_STEPS.format(kind=run_kinds.kind_of(run.doc)))
        if not getattr(a, "MODES", False):
            if mode is not None:
                raise Refused(400, NO_MODES.format(kind=run_kinds.kind_of(run.doc)))
            return run
        try:
            view = a.at_mode(run.result, mode)
        except ValueError as exc:
            raise Refused(400, str(exc)) from None
        return replace(run, result=view, tri_tets=run.tri_tets)

    def _at_interval(self, run: Run, name: str, time):
        """``(run, extra)``: a transient run's view for a field other than the temperature at a study time, with the
        answer's time keys; a steady run as it is."""
        if not _timed(run.result):
            return run, {}
        _, i = self._at(run, time)
        try:
            view = _answers(run).at_time(run.result, i)
        except ValueError as exc:
            raise Refused(400, str(exc)) from None
        return replace(run, result=view), {"time_index": i, "time": {"value": float(run.result.time[i]), "unit": "s"}}

    def _tri_tets(self, run: Run) -> np.ndarray:
        if run.tri_tets is None:
            run.tri_tets = _answers(run).triangle_tetrahedra(run.result.mesh, run.kept)
        return run.tri_tets

    def _field_surface(self, run: Run, name: str) -> np.ndarray:
        """A Joule run's field at the surface: per surface node or per surface triangle."""
        a = _answers(run)
        if a.FIELDS[name][0] == "nodes":
            return a.node_values(run.result, name)[run.kept.surface["surface_nodes"]]
        if a.FIELDS[name][0] == "triangle_corners":     # hexahedra: at the corners of each triangle, in its own cell
            return a.surface_values(run.result, name, run.kept, self._tri_tets(run))
        return a.tet_values(run.result, name)[self._tri_tets(run)]

    # -- answers
    def values(self, run_id: str) -> dict:
        return self.done(run_id).values

    def extremes(self, run_id: str, time=None) -> dict:
        """The regions around the nodes of Tmin and Tmax of a run this server holds: the distinct
        regions of the tetrahedra sharing the node, in the mesh's region order (a transient run's at
        the study time ``time``). An HTTP view only: the values answer, the exports and the stored
        record are unchanged."""
        run = self.done(run_id, time)
        if not _heat(run):                              # E1, M1: no temperature, no extremes of it
            raise Refused(400, "extremes: " + _answers(run).NO_TEMPERATURE)
        mesh = run.result.mesh
        _, i = self._at(run, time)
        _nodes, elements = _temperature_nodes(run.result)
        out = {"run": run.id}
        if i is not None:
            out["time_index"] = i
        for key in ("temperature_min", "temperature_max"):
            if i is None:
                node = run.values[key]["node"]
            else:
                where = "minimum_temperature_location" if key == "temperature_min" else "maximum_temperature_location"
                node = run.values[where][i]["node"]
            ids = sorted({int(r) for r in mesh.regions[np.any(elements == node, axis=1)]})
            out[key] = {"node": node, "regions": [mesh.region_names[i] for i in ids]}
        return out

    def surface(self, run_id: str, time=None, field=None, mode=None, step=None) -> dict:
        run = self._mode(self.done(run_id, time), mode, time, step)
        name = self._field(run, field)
        if name != "temperature":
            view, extra = self._at_interval(run, name, time)
            return {**self._surface_of(view, name), **extra}
        T, i = self._at(run, time)
        kept = run.kept
        answer = kept.answer
        t_surface = T[kept.surface["surface_nodes"]]
        keep = ("component", "unit", "origin_m", "faces", "regions", "region_names", "counts", "positions",
                "indices", "triangle_faces", "triangle_regions")
        out = {k: answer[k] for k in keep if k in answer}
        out.update({"ok": True, "run": run.id, "temperature": _b64(t_surface.astype(np.float32), "f4"),
                    "temperature_min": {"value": float(t_surface.min()), "unit": "K"},
                    "temperature_max": {"value": float(t_surface.max()), "unit": "K"}})
        if i is not None:
            out.update({"time_index": i, "time": {"value": float(run.result.time[i]), "unit": "s"}})
        return out

    def _geometry_of(self, run: Run) -> dict:
        """W1: the kept surface without a field (a driven run that saved no fields)."""
        answer = run.kept.answer
        keep = ("component", "unit", "origin_m", "faces", "regions", "region_names", "counts", "positions",
                "indices", "triangle_faces", "triangle_regions")
        return {**{k: answer[k] for k in keep if k in answer}, "ok": True, "run": run.id, "field": None}

    def _surface_of(self, run: Run, name: str) -> dict:
        """J1: the surface answer of a Joule run's field other than the temperature."""
        answer = run.kept.answer
        keep = ("component", "unit", "origin_m", "faces", "regions", "region_names", "counts", "positions",
                "indices", "triangle_faces", "triangle_regions")
        values = self._field_surface(run, name)
        where, unit, _ = _answers(run).FIELDS[name]
        out = {k: answer[k] for k in keep if k in answer}
        out.update({"ok": True, "run": run.id, "field": name, "location": where, "values": _b64(values.astype(np.float32), "f4"),
                    **_extremes(values, unit)})
        if getattr(_answers(run), "STEPS", False):          # N1: the load step answered
            out.update({"step": run.result.step, "steps": run.result.count, "load_factor": run.result.load_factor})
        if getattr(_answers(run), "TIMES", False):          # X1: the output time answered, and u to draw it deformed
            out.update(_answers(run).time_values(run.result))
            for key, values in _answers(run).surface_extra(run.result, run.kept).items():
                out[key] = _b64(values, "f4")
        return out

    def _frames(self, run: Run, frames) -> list[int]:
        """A transient record's kept surface maps: the first and last time and the requested ones."""
        count = len(run.result.time)
        chosen = {0, count - 1}
        for value in frames or []:
            try:
                chosen.add(heat3d_transient.time_index(run.result.time, value))
            except ValueError as exc:
                raise Refused(400, "frames: " + str(exc)) from None
        if len(chosen) > heat3d_transient.MAXIMUM_FRAMES:
            raise Refused(400, f"frames: a record keeps at most {heat3d_transient.MAXIMUM_FRAMES} surface maps "
                               "(the first and last time and up to ten more)")
        return sorted(chosen)

    def _surface_frames(self, run: Run, frames: list[int]) -> dict:
        out = self.surface(run.id, frames[0])
        for k in ("time_index", "time"):
            out.pop(k)
        t = run.result.temperature[np.ix_(frames, run.kept.surface["surface_nodes"])]
        out.update({"frames": frames, "time": {"values": [float(run.result.time[i]) for i in frames], "unit": "s"},
                    "temperature": _b64(t.astype(np.float32), "f4"),
                    "temperature_min": {"value": float(t.min()), "unit": "K"},
                    "temperature_max": {"value": float(t.max()), "unit": "K"}})
        return out

    def _metres(self, run: Run, value) -> float:
        return float(Fraction(str(value)) * run.pm_per_unit / 10 ** 12)

    def _cut(self, run: Run, axis: str, at, T=None):
        if axis not in heat3d_slice.AXES:
            raise Refused(400, "axis: the cut plane is x, y or z = const")
        at_m = self._metres(run, at)
        nodes = np.asarray(run.result.mesh.nodes)
        a = heat3d_slice.AXES.index(axis)
        lo, hi = float(nodes[:, a].min()), float(nodes[:, a].max())
        if not lo <= at_m <= hi:
            raise Refused(400, f"cut {axis} = {at} {run.unit} is outside the mesh ({lo * 10 ** 12 / run.pm_per_unit:g} "
                               f"to {hi * 10 ** 12 / run.pm_per_unit:g} {run.unit})")
        if T is None and not _heat(run):                # E1: a tetrahedron field's cut needs no node values
            T = np.zeros(len(nodes))
        values = run.result.temperature if T is None else T
        return heat3d_slice.cut(nodes, run.result.mesh.tets, values, axis, at_m), at_m

    def cut(self, run_id: str, axis: str, at, time=None, field=None, mode=None, step=None) -> dict:
        run = self._mode(self.done(run_id, time), mode, time, step)
        name = self._field(run, field)
        if name != "temperature":
            view, extra = self._at_interval(run, name, time)
            return {**self._cut_of(view, axis, at, name), **extra}
        T, i = self._at(run, time)
        cut, at_m = self._cut(run, axis, at, T)
        origin = np.asarray(run.kept.answer["origin_m"], dtype=np.float64)
        extra = {} if i is None else {"time_index": i, "time": {"value": float(run.result.time[i]), "unit": "s"}}
        return {"ok": True, "run": run.id, **extra, "axis": axis, "at": at, "at_m": at_m, "unit": run.unit,
                "origin_m": origin.tolist(),
                "counts": {"points": int(len(cut.points)), "triangles": int(len(cut.triangles))},
                "positions": _b64((cut.points - origin).astype(np.float32), "f4"),
                "indices": _b64(cut.triangles, "u4"), "temperature": _b64(cut.values.astype(np.float32), "f4"),
                "temperature_min": {"value": float(cut.values.min()), "unit": "K"} if len(cut.values) else None,
                "temperature_max": {"value": float(cut.values.max()), "unit": "K"} if len(cut.values) else None}

    def _cut_field(self, run: Run, axis: str, at, name: str):
        """J1: ``(cut, values, at_m)``: V's exact P1 slice (values per point), or a tetrahedron field per cut
        triangle (constant in each tetrahedron)."""
        a = _answers(run)
        if a.FIELDS[name][0] == "nodes":
            cut, at_m = self._cut(run, axis, at, a.node_values(run.result, name))
            if hasattr(a, "cut_values"):            # 3D flow: the P2 velocity in each point's tetrahedron
                return cut, a.cut_values(run.result, cut, name), at_m
            return cut, cut.values, at_m
        cut, at_m = self._cut(run, axis, at)
        if a.FIELDS[name][0] == "triangle_corners":
            return cut, a.cut_values(run.result, name, cut), at_m
        return cut, a.tet_values(run.result, name)[cut.tetrahedra], at_m

    def _cut_of(self, run: Run, axis: str, at, name: str) -> dict:
        cut, values, at_m = self._cut_field(run, axis, at, name)
        where, unit, _ = _answers(run).FIELDS[name]
        origin = np.asarray(run.kept.answer["origin_m"], dtype=np.float64)
        extra = {}
        if hasattr(_answers(run), "cut_extra"):     # 3D flow: arrows of the in-plane velocity
            extra = _answers(run).cut_extra(run.result, cut, axis, at_m, origin)
            if extra.get("arrows"):
                extra["arrows"] = {**extra["arrows"], "bases": _b64(extra["arrows"]["bases"], "f4"),
                                   "vectors": _b64(extra["arrows"]["vectors"], "f4")}
        if getattr(_answers(run), "TIMES", False):          # X1: the output time answered
            extra.update(_answers(run).time_values(run.result))
        return {"ok": True, "run": run.id, "field": name, "location": "points" if where == "nodes" else where,
                "axis": axis, "at": at, "at_m": at_m, "unit": run.unit, "origin_m": origin.tolist(),
                "counts": {"points": int(len(cut.points)), "triangles": int(len(cut.triangles))},
                "positions": _b64((cut.points - origin).astype(np.float32), "f4"),
                "indices": _b64(cut.triangles, "u4"), "values": _b64(np.asarray(values).astype(np.float32), "f4"),
                **_extremes(values, unit), **extra}

    def probe(self, run_id: str, point, time=None, mode=None, step=None) -> dict:
        run = self._mode(self.done(run_id, time), mode, time, step, allow_all=True)
        heat = _heat(run)
        mesh = run.result.mesh
        # E1, M1: a kind without a temperature finds the point with zeros and answers its own values only
        T, i = self._at(run, time, allow_all=True) if heat else (np.zeros(len(mesh.nodes)), None)
        p = np.array([self._metres(run, v) for v in point], dtype=np.float64)
        found = heat3d_slice.probe(mesh.nodes, mesh.tets, T[0] if i == "all" else T, p)
        if found is None:
            return {"ok": False, "point": point, "point_m": p.tolist(), "unit": run.unit,
                    "refused": f"the point ({', '.join(str(v) for v in point)}) {run.unit} is outside the meshed regions"}
        if not heat:
            value = {}
        elif i is None:
            value = {"temperature": {"value": found.value, "unit": "K"}}
        else:
            corners = mesh.tets[found.tetrahedron]
            rows = run.result.temperature[:, corners] if i == "all" else T[corners][None, :]
            series = [heat3d_transient.interpolate(found.barycentric, row) for row in rows]
            if i == "all":
                value = {"time_index": "all", "time": {"values": run.result.time.tolist(), "unit": "s"},
                         "temperature": {"values": series, "unit": "K"}}
            else:
                value = {"time_index": i, "time": {"value": float(run.result.time[i]), "unit": "s"},
                         "temperature": {"value": series[0], "unit": "K"}}
        if _answers(run) is not None:               # J1: the kind's values at the point (T, V, J for Joule)
            a = _answers(run)
            value.update(a.probe_at(run.result, found, i) if hasattr(a, "probe_at")
                         else a.probe_values(run.result, mesh, found))
        return {"ok": True, "run": run.id, "point": point, "point_m": p.tolist(), "unit": run.unit,
                **value, "tetrahedron": found.tetrahedron,
                "region": mesh.region_names[int(mesh.regions[found.tetrahedron])],
                "barycentric": found.barycentric.tolist()}

    def material(self, run_id: str) -> dict:
        """A periodic cell's run as a material (``material_api``'s answer), or its refusal in the command line's words."""
        run = self.done(run_id)
        make = getattr(_answers(run), "material", None)
        if make is None:
            raise Refused(400, f"material: a {run_kinds.kind_of(run.doc)} run is not a periodic cell")
        try:
            return material_api.answer(make(run.result))
        except HomogenizedMaterialError as exc:
            raise Refused(400, str(exc)) from exc

    # -- exports
    def _header(self, run: Run, first: str) -> list[str]:
        return [f"# {first}", f"# run: {run.id}", f"# document_sha256: {run.values['document_sha256']}"]

    def export(self, run_id: str, name: str, axis=None, at=None, time=None, point=None,
               field=None, mode=None, step=None) -> tuple[bytes, str, str]:
        run = self.done(run_id, time)
        if name in getattr(_answers(run), "EXPORTS", ()):   # M1: the kind's own exports (frequencies.csv), of the whole run
            return _answers(run).export(run, name, lambda first: self._header(run, first))
        run = self._mode(run, mode, time, step)
        transient = _timed(run.result)
        if name == "probe.csv" and getattr(_answers(run), "TIMES", False):
            return self._probe_times(run, point)
        chosen = self._field(run, field)
        if chosen != "temperature" and name in ("cut.csv", "surface.csv"):
            view, extra = self._at_interval(run, chosen, time)
            return self._export_field(view, name, chosen, axis, at, self._time_line(run, extra.get("time_index")))
        if name == "run.json":
            out = run_warnings.add({"values": run.values, "document": run.doc}, run_warnings.of(self.done(run_id).result))
            body = reader.dumps(out, ensure_ascii=True, allow_nan=False)
            return body.encode("utf-8"), "application/json", f"{run.id}.json"
        out = io.StringIO()
        w = csv.writer(out, lineterminator="\n")
        if name == "cut.csv":
            if at is None:
                raise Refused(400, "at: the cut plane's position, in the component's length unit")
            T, i = self._at(run, time)
            cut, at_m = self._cut(run, axis, at, T)
            for line in self._header(run, f"cut plane: {axis} = {at} {run.unit} ({at_m!r} m)") + self._time_line(run, i):
                out.write(line + "\n")
            w.writerow(["x_m", "y_m", "z_m", "temperature_K"])
            for p, v in zip(cut.points.tolist(), cut.values.tolist()):
                w.writerow([repr(p[0]), repr(p[1]), repr(p[2]), repr(v)])
            return out.getvalue().encode("utf-8"), "text/csv", f"{run.id}-cut-{axis}.csv"
        if name == "surface.csv":
            kept = run.kept
            nodes = np.asarray(run.result.mesh.nodes)[kept.surface["surface_nodes"]]
            T, i = self._at(run, time)
            T = np.asarray(T)[kept.surface["surface_nodes"]]
            faces = {f["id"]: f for f in kept.answer["faces"]}
            first = {}
            for tri, face in zip(kept.surface["surface_triangles"].tolist(), kept.surface["surface_faces"].tolist()):
                for n in tri:
                    first.setdefault(n, face)
            for line in self._header(run, "surface nodes; face: the provenance names of the face of the node's first "
                                          "surface triangle") + self._time_line(run, i):
                out.write(line + "\n")
            w.writerow(["x_m", "y_m", "z_m", "temperature_K", "face"])
            for i, (p, v) in enumerate(zip(nodes.tolist(), T.tolist())):
                w.writerow([repr(p[0]), repr(p[1]), repr(p[2]), repr(v), _face_name(faces[first[i]])])
            return out.getvalue().encode("utf-8"), "text/csv", f"{run.id}-surface.csv"
        if name == "probe.csv" and transient:
            if point is None:
                raise Refused(400, "point: x,y,z in the component's length unit")
            found = self.probe(run_id, point, "all")
            if not found["ok"]:
                raise Refused(400, found["refused"])
            words = ", ".join(str(v) for v in point)
            for line in self._header(run, f"probe over time: ({words}) {run.unit}") + [
                    f"# point_m: {', '.join(repr(v) for v in found['point_m'])}",
                    f"# region: {found['region']}"]:
                out.write(line + "\n")
            w.writerow(["time_s", "temperature_K"])
            for t, v in zip(found["time"]["values"], found["temperature"]["values"]):
                w.writerow([repr(float(t)), repr(float(v))])
            return out.getvalue().encode("utf-8"), "text/csv", f"{run.id}-probe.csv"
        if not _heat(run):
            raise Refused(404, _answers(run).NO_SUCH_EXPORT)
        if transient:
            raise Refused(404, "no such export: cut.csv, surface.csv, probe.csv or run.json")
        raise Refused(404, "no such export: cut.csv, surface.csv or run.json")

    def _export_field(self, run: Run, name: str, field: str, axis, at, times=()) -> tuple[bytes, str, str]:
        """J1: cut.csv and surface.csv of a Joule field: point rows for V, triangle-centroid rows for |J|
        and the Joule heat density; positions in metres."""
        where, unit, column = _answers(run).FIELDS[field]
        if column is None:                            # S1: a vector field has one column per component
            raise Refused(400, _answers(run).NO_CSV.format(field=field))
        out = io.StringIO()
        w = csv.writer(out, lineterminator="\n")
        if name == "cut.csv":
            if at is None:
                raise Refused(400, "at: the cut plane's position, in the component's length unit")
            cut, values, at_m = self._cut_field(run, axis, at, field)
            rows = cut.points if where == "nodes" else cut.points[cut.triangles]
            what = f"cut plane: {axis} = {at} {run.unit} ({at_m!r} m)"
            filename = f"{run.id}-cut-{axis}-{field}.csv"
        else:
            values = self._field_surface(run, field)
            nodes = np.asarray(run.result.mesh.nodes)
            used = run.kept.surface["surface_nodes"]
            rows = nodes[used] if where == "nodes" else nodes[used][run.kept.surface["surface_triangles"]]
            what = {"nodes": "surface nodes", "triangles": "surface triangles (centroids)",
                    "triangle_corners": "surface triangles (three corners each)"}[where]
            filename = f"{run.id}-surface-{field}.csv"
        if where == "triangles":
            rows = rows.mean(axis=1)
        elif where == "triangle_corners":
            rows = rows.reshape(-1, 3)
        place = {"nodes": "points", "triangles": "triangle centroids; constant in each tetrahedron",
                 "triangle_corners": "the corners of each triangle, in its own hexahedron; neighbours are not averaged"}[where]
        if hasattr(_answers(run), "field_header_lines"):        # a kind whose fields are not all of a mode
            more = [*times, *_answers(run).field_header_lines(run.result, field)]
        else:
            more = [*times, *getattr(_answers(run), "header_lines", lambda result: [])(run.result)]   # M1: the mode
        for line in self._header(run, what) + [f"# field: {field} ({unit}) at {place}"] + more:
            out.write(line + "\n")
        w.writerow(["x_m", "y_m", "z_m", column])
        for p, v in zip(np.asarray(rows).tolist(), np.asarray(values).tolist()):
            w.writerow([repr(p[0]), repr(p[1]), repr(p[2]), repr(v)])
        return out.getvalue().encode("utf-8"), "text/csv", filename

    def _probe_times(self, run: Run, point) -> tuple[bytes, str, str]:
        """X1: probe.csv over every output time: u and v at the point."""
        if point is None:
            raise Refused(400, "point: x,y,z in the component's length unit")
        found = self.probe(run.id, point, "all")
        if not found["ok"]:
            raise Refused(400, found["refused"])
        out = io.StringIO()
        w = csv.writer(out, lineterminator="\n")
        words = ", ".join(str(v) for v in point)
        for line in self._header(run, f"probe over time: ({words}) {run.unit}") + [
                f"# point_m: {', '.join(repr(v) for v in found['point_m'])}", f"# region: {found['region']}",
                "# interpolated: true where the output lies between two steps (linear in time)"]:
            out.write(line + "\n")
        w.writerow(["time_s", "interpolated", "u_x_m", "u_y_m", "u_z_m", "v_x_m_per_s", "v_y_m_per_s", "v_z_m_per_s"])
        flags = run.result.held.interpolated
        for t, flag, u, v in zip(found["time"]["values"], flags.tolist(), found["displacement"]["values"],
                                 found["velocity"]["values"]):
            w.writerow([repr(float(t)), "true" if flag else "false", *(repr(float(c)) for c in u),
                        *(repr(float(c)) for c in v)])
        return out.getvalue().encode("utf-8"), "text/csv", f"{run.id}-probe.csv"

    def _time_line(self, run: Run, i) -> list[str]:
        if i is None:
            return []
        return [f"# time: {float(run.result.time[i])!r} s (study time {i})"]

    def record(self, run_id: str, maps: str = "kept", frames=None) -> dict:
        run = self.done(run_id)
        if maps not in ("kept", "not kept"):
            raise Refused(400, "maps: \"kept\" or \"not kept\"")
        transient = _timed(run.result)
        if frames is not None and not transient:
            raise Refused(400, "frames: a steady run has no study times")
        out = {"result": run_kinds.for_document(run.doc).record, "run": run.id, "document": run.doc, "document_sha256": run.values["document_sha256"],
               "values": run.values, "mesh": run.values["mesh"], "maps": maps}
        if run.status == "stopped":                 # a load path's converged part; a done record has no status key
            out["status"], out["error"] = "stopped", run.error
        run_warnings.add(out, run_warnings.of(run.result))
        if transient:
            chosen = self._frames(run, frames) if maps == "kept" else []
            out["frames"] = chosen
            if maps == "kept":
                out["surface"] = self._surface_frames(run, chosen)
            else:
                out["counts"] = {"surface_nodes": int(len(run.kept.surface["surface_nodes"])),
                                 "surface_triangles": int(len(run.kept.surface["surface_triangles"]))}
            return out
        a = _answers(run)
        times = getattr(a, "TIMES", False)
        if maps == "kept":
            try:
                out["surface"] = self.surface(run_id)
            except Refused:
                if not hasattr(a, "record_menu"):
                    raise
                out["surface"] = self._geometry_of(run)     # W1: a driven run that saved no fields
            if hasattr(a, "record_menu"):                   # W1: every menu entry's fields at the surface
                arrays, extra = a.record_menu(run.result, run.kept, self._tri_tets(run))
                for name, values in arrays.items():
                    out["surface"][name] = _b64(values, "f4")
                out["surface"].update(extra)
            if _answers(run) is not None:           # J1: the approved fields, V per node and |J| per triangle
                last = self._mode(run, None) if times else run      # X1: the top level is the last output time
                fields = {name: self._field_surface(last, name).astype(np.float32) for name in _answers(run).RECORD_FIELDS}
                for name, values in fields.items():
                    out["surface"][name] = _b64(values, "f4")
                if hasattr(_answers(run), "record_ranges"):  # S1: the fields' ranges, as temperature_min/_max
                    out["surface"].update(_answers(run).record_ranges(fields))
                if hasattr(_answers(run), "record_surface"):  # M1: every mode's shape at the surface nodes
                    shapes, ranges = _answers(run).record_surface(run.result, run.kept)
                    out["surface"]["mode_shapes"] = _b64(shapes, "f4")
                    out["surface"].update(ranges)
        else:
            out["counts"] = {"surface_nodes": int(len(run.kept.surface["surface_nodes"])),
                             "surface_triangles": int(len(run.kept.surface["surface_triangles"]))}
        if times:                                   # X1: every output time, and the kept instants' surface fields
            out.update(a.record_time_axis(run.result, run.kept, maps == "kept"))
        return out


def _temperature_nodes(result):
    """``(nodes, tetrahedra)`` that the temperature's node numbers count: the mesh's, or at element_order 2 the
    ten-node space's (the mesh's nodes first, then the middle of each edge)."""
    space = getattr(result, "quadratic", None)
    space = result.mesh if space is None else space
    return np.asarray(space.nodes), np.asarray(space.tets)


def _extremes(values, unit: str) -> dict:
    """``minimum`` and ``maximum`` of a field's answered values over its finite entries (W1: a sound pressure level
    has none where the pressure is 0); None when there is none."""
    v = np.asarray(values, dtype=np.float64)
    finite = v[np.isfinite(v)]
    if not len(finite):
        return {"minimum": None, "maximum": None}
    return {"minimum": {"value": float(finite.min()), "unit": unit}, "maximum": {"value": float(finite.max()), "unit": unit}}


def _face_names_checked(doc: dict) -> None:
    """The feature and part names the face provenance names of surface.csv are built from (``feature.part.face``):
    one that a spreadsheet reads as a formula is refused with ``E-NAME-FORMULA`` before anything runs."""
    components = (doc.get("geometry") or {}).get("components") if isinstance(doc.get("geometry"), dict) else None
    for cname, comp in (components or {}).items():
        for i, feature in enumerate((comp or {}).get("features") or [] if isinstance(comp, dict) else []):
            if not isinstance(feature, dict):
                continue
            at = f"geometry.components.{cname}.features[{i}]"
            try:
                check_csv_name(feature.get("name"), f"{at}.name")
                for key, parts in feature.items():
                    if isinstance(parts, list):
                        for j, part in enumerate(parts):
                            if isinstance(part, dict):
                                check_csv_name(part.get("name"), f"{at}.{key}[{j}].name")
            except DocumentError as exc:
                raise Refused(400, str(exc), code=exc.code, path=exc.path) from None


def _face_name(face: dict) -> str:
    """The face's provenance names (``feature.part.face``, ``domain.<side>``), space-separated."""
    names = face.get("names") or []
    return " ".join(sorted(names)) if names else f"face {face['id']}"


# ----------------------------------------------------------------------------- the routes

router = APIRouter()
runs: Heat3DRuns | None = None


def bind(meshes: mesh3d_jobs.Mesh3DJobs) -> Heat3DRuns:
    """The server's runs, sharing the 3D mesh jobs' child slot and kept meshes."""
    global runs
    runs = Heat3DRuns(meshes)
    return runs


def _refusal(exc: Refused):
    return JSONResponse({"detail": exc.message, **exc.extra}, status_code=exc.status, headers=NO_STORE)


def _answer(fn, *args):
    try:
        return JSONResponse(fn(*args), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.post("/api/model3d/run")
async def model3d_run(request: Request):
    try:
        tree, found = read_envelope(await request.body(), optional=("component", "confirmed"))
        component = tree.get("component")
        if component is not None and not isinstance(component, str):
            raise RequestRefused("component: a component name is a string")
        confirmed = tree.get("confirmed", False)
        if not isinstance(confirmed, bool):
            raise RequestRefused("confirmed: true or false")
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"detail": "; ".join(f"{d.path or '<document>'}: {d.message} ({d.code})" for d in found)},
                            status_code=400, headers=NO_STORE)
    try:
        return JSONResponse(await run_in_threadpool(runs.start, tree["doc"], component, confirmed), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/model3d/runs/{run_id}")
def model3d_run_status(run_id: str):
    return _answer(runs.status, run_id)


@router.post("/api/model3d/runs/{run_id}/cancel")
def model3d_run_cancel(run_id: str):
    return _answer(runs.cancel, run_id)


@router.get("/api/model3d/runs/{run_id}/material")
def model3d_run_material(run_id: str):
    return _answer(runs.material, run_id)


@router.get("/api/model3d/runs/{run_id}/values")
def model3d_run_values(run_id: str):
    return _answer(runs.values, run_id)


@router.get("/api/model3d/runs/{run_id}/extremes")
def model3d_run_extremes(run_id: str, time: str | None = None):
    return _answer(runs.extremes, run_id, time)


@router.get("/api/model3d/runs/{run_id}/surface")
def model3d_run_surface(run_id: str, time: str | None = None, field: str | None = None, mode: str | None = None,
                        step: str | None = None):
    return _answer(runs.surface, run_id, time, field, mode, step)


@router.get("/api/model3d/runs/{run_id}/record")
def model3d_run_record(run_id: str, maps: str = "kept", frames: str | None = None):
    try:
        chosen = None if frames is None else [v.strip() for v in frames.split(",") if v.strip()]
        return exact_json(runs.record(run_id, maps, chosen))     # the document keeps its numbers as written
    except Refused as exc:
        return _refusal(exc)


async def _body(request: Request, keys):
    tree, found = reader.parse(await request.body())
    if tree is None or found:
        raise RequestRefused("the request is not readable JSON: " + "; ".join(d.message for d in found))
    if not isinstance(tree, dict) or set(tree) - set(keys):
        raise RequestRefused(f"the request body is a JSON object with the keys {', '.join(keys)}")
    return tree


def _number(value, what):
    if isinstance(value, bool) or not isinstance(value, (int, float)) and type(value).__name__ != "Decimal":
        raise RequestRefused(f"{what}: a number in the component's length unit")
    try:
        bounded_number(str(value), what, f"{what}: a number in the component's length unit")
    except Refused as exc:
        raise RequestRefused(exc.message) from exc
    return value


@router.post("/api/model3d/runs/{run_id}/cut")
async def model3d_run_cut(run_id: str, request: Request):
    try:
        tree = await _body(request, ("axis", "at", "time", "field", "mode", "step"))
        axis, at = tree.get("axis"), _number(tree.get("at"), "at")
        if axis not in ("x", "y", "z"):
            raise RequestRefused("axis: the cut plane is x, y or z = const")
    except RequestRefused as exc:
        return exc.reply()
    try:
        return exact_json(await run_in_threadpool(runs.cut, run_id, axis, at, tree.get("time"), tree.get("field"),
                                                  tree.get("mode"), tree.get("step")))
    except Refused as exc:
        return _refusal(exc)


@router.post("/api/model3d/runs/{run_id}/probe")
async def model3d_run_probe(run_id: str, request: Request):
    try:
        tree = await _body(request, ("point", "time", "mode", "step"))
        point = tree.get("point")
        if not isinstance(point, list) or len(point) != 3:
            raise RequestRefused("point: [x, y, z] in the component's length unit")
        point = [_number(v, "point") for v in point]
    except RequestRefused as exc:
        return exc.reply()
    try:
        return exact_json(await run_in_threadpool(runs.probe, run_id, point, tree.get("time"), tree.get("mode"),
                                                  tree.get("step")))
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/model3d/runs/{run_id}/export/{name}")
def model3d_run_export(run_id: str, name: str, axis: str | None = None, at: str | None = None,
                       time: str | None = None, point: str | None = None, field: str | None = None,
                       mode: str | None = None, step: str | None = None):
    try:
        if point is not None:
            try:
                point = [v.strip() for v in point.split(",")]
                if len(point) != 3:
                    raise ValueError
            except (TypeError, ValueError):
                raise Refused(400, "point: x,y,z in the component's length unit") from None
            for v in point:          # bounded as the cut, probe and cut-export routes read numbers (P-series)
                bounded_number(v, "point", "point: x,y,z in the component's length unit")
        if name == "cut.csv":
            if axis not in ("x", "y", "z"):
                raise Refused(400, "axis: the cut plane is x, y or z = const")
            if not isinstance(at, str):
                raise Refused(400, "at: the cut plane's position, a number in the component's length unit")
            bounded_number(at, "at", "at: the cut plane's position, a number in the component's length unit")
        body, media, filename = runs.export(run_id, name, axis, at, time, point, field, mode, step)
    except Refused as exc:
        return _refusal(exc)
    return Response(body, media_type=media,
                    headers={**NO_STORE, "Content-Disposition": f'attachment; filename="{filename}"'})
