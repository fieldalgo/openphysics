# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D magnetics: ``POST /api/magnetics2d/run`` and ``/api/magnetics2d/runs/...``.

One route runs five document types through the public simcase API: ``em.transient_eddy2d`` (planar or
axisymmetric eddy currents in time, ``simcase.transient_eddy2d_mesh`` then ``simcase.solve_transient_eddy2d``),
``em.eddy_current2d`` (planar eddy currents at frequencies), ``em.induction_heating_axisymmetric`` (one frequency and
the steady temperature) and the two machine types ``em.rotating_machine2d`` (transient) and ``em.rotating_machine_static2d`` (an angle sweep)
(``simcase.machine_meshes`` then ``simcase.solve_rotating_machine2d``). The mesh is built first; a mesh above
``MAX_NODES`` nodes is refused in Studio's words before the solve. At most one run runs; a few finished runs are
kept for their records.

A run's record (``RECORD``) holds the document, the summary's values, the mesh (rotor first for a machine, the
rotor in its own frame; the screen turns it by ``rotor_angle``), the time series at **every** instant, and the field
maps at the **kept instants** (amendment A3.1): every m-th instant from index 0 plus the last, m the smallest whole
number for which the encoded record fits ``RECORD_BYTES`` with at most ``MAX_KEPT`` instants kept; a static sweep
keeps every angle or is refused. Fields: A per node (Wb/m); |B|, B_x, B_y and J per triangle (T, A/m^2). For
eddy currents J is the engine's ``current_density``; for a machine, the windings' turns I / area per side region
(A3.2: the machine engine returns no current density of solid conductors). Field maps are float32 base64; the
mesh and the series float64 base64 (little-endian). The time-harmonic types have the frequencies, or nothing, on the axis
of a record (``axis``) and amplitudes in the maps: |A|, |J| and the largest |B(t)| of a period, the major semi-axis of the
ellipse B draws. A field with ``"frames": 1`` has one map for the run (the core loss over the last period). ``warnings`` (``run_warnings``) holds every warning of the reader
and of the run; a record without one does not have the key.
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

import simcase
from simcase import Document, DocumentError

from . import run_warnings
from .bodies import RequestRefused, exact_json, read_envelope

router = APIRouter()
NO_STORE = {"Cache-Control": "no-store", "X-Content-Type-Options": "nosniff"}
RECORD = "studio-magnetics2d-run-v1"
EDDY = "em.transient_eddy2d"
MACHINE = "em.rotating_machine2d"
STATIC = "em.rotating_machine_static2d"
HARMONIC = "em.eddy_current2d"
HEATING = "em.induction_heating_axisymmetric"
TYPES = (EDDY, MACHINE, STATIC, HARMONIC, HEATING)
MACHINES = (MACHINE, STATIC)
#: type: (mesh, solve) of the public API, by name
STAGES = {EDDY: ("transient_eddy2d_mesh", "solve_transient_eddy2d"), HARMONIC: ("eddy_current2d_mesh", "solve_eddy_current2d"),
          HEATING: ("induction_heating_axisymmetric_mesh", "solve_induction_heating_axisymmetric"),
          MACHINE: ("machine_meshes", "solve_rotating_machine2d"), STATIC: ("machine_meshes", "solve_rotating_machine2d")}
AXES = {STATIC: "angle", HARMONIC: "frequency", HEATING: "none"}
MAX_NODES = 50_000
MAX_KEPT = 401
RECORD_BYTES = 8_000_000
MAX_DONE, MAX_FAILED = 4, 4
RUN_PREFIX = "m2d-"
BUSY = "A 2D magnetics run is running; wait for it to finish."
UNKNOWN = "No such run (finished runs are kept a short while; run again)."
#: field name: (where, unit, title)
FIELDS = {"magnetic_flux_density_magnitude": ("triangles", "T", "|B|"),
          "magnetic_flux_density_x": ("triangles", "T", "B_x"),
          "magnetic_flux_density_y": ("triangles", "T", "B_y"),
          "magnetic_vector_potential": ("nodes", "Wb/m", "A"),
          "current_density": ("triangles", "A/m^2", "J")}
#: the maps of the time-harmonic types: amplitudes, and a peak value over the period for B
AMPLITUDES = {"magnetic_flux_density_magnitude": ("triangles", "T", "|B|, largest in a period"),
              "magnetic_vector_potential": ("nodes", "Wb/m", "|A|"),
              "current_density": ("triangles", "A/m^2", "|J|")}
CORE_LOSS = {"core_loss_density": ("triangles", "W/m^3", "Core loss density")}
HEAT = {"joule_power_density": ("triangles", "W/m^3", "Joule loss density"), "temperature": ("nodes", "K", "Temperature")}
DEFAULT_FIELD = "magnetic_flux_density_magnitude"


class Refused(Exception):
    def __init__(self, status, message, code=None, path=None):
        super().__init__(message)
        self.status, self.message, self.code, self.path = status, message, code, path


def _b64(array, dtype) -> str:
    return base64.b64encode(np.ascontiguousarray(np.asarray(array), dtype=np.dtype(dtype).newbyteorder("<"))
                            .tobytes()).decode("ascii")


def _b64_size(count, itemsize) -> int:
    return 4 * ((count * itemsize + 2) // 3)


def kind_of(doc) -> str | None:
    physics = doc.get("physics") if isinstance(doc, dict) else None
    if not isinstance(physics, dict) or len(physics) != 1:
        return None
    entry = next(iter(physics.values()))
    return entry.get("type") if isinstance(entry, dict) else None


def read(doc: dict) -> Document:
    """The document as simcase reads it, or ``Refused`` (400) in the reader's words; another type by name."""
    kind = kind_of(doc)
    if kind not in TYPES:
        raise Refused(400, f"2D magnetics runs {', '.join(TYPES[:-1])} and {TYPES[-1]} documents with one physics "
                           f"entry; this document's type is {kind!r}.", code="E-CONTRACT", path="physics")
    try:
        d = Document.from_dict(copy.deepcopy(doc))
        d.validate()
    except DocumentError as exc:
        raise Refused(400, str(exc), code=getattr(exc, "code", None), path=getattr(exc, "path", None)) from exc
    if "circuit" in next(iter(d.si["physics"].values())):
        raise Refused(400, "Transient magnetics does not run a document with a circuit yet. Run it with simcase.",
                      code="E-CONTRACT", path=f"physics.{next(iter(d.si['physics']))}.circuit")
    if kind == STATIC:
        angles = next(iter(d.si["physics"].values()))["rotor_angles"]
        if len(angles) > MAX_KEPT:
            raise Refused(400, f"Studio keeps at most {MAX_KEPT} rotor angles of a sweep; this document has "
                               f"{len(angles)}. Run it with simcase.", code="E-DOMAIN", path="physics")
    return d


def mesh(doc: Document):
    """``(meshed, node count)``: the region mesh with its materials, or a machine's (rotor, stator) meshes."""
    kind = kind_of(doc.data)
    meshed = getattr(simcase, STAGES[kind][0])(doc)
    return meshed, sum(len(part.nodes) for part in (meshed if kind in MACHINES else meshed[:1]))


def solve(doc: Document, meshed):
    return getattr(simcase, STAGES[kind_of(doc.data)][1])(doc, meshed)


# ----------------------------------------------------------------------------- derived fields

def _triangle_areas(nodes, triangles) -> np.ndarray:
    p = nodes[triangles]
    return 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))


def winding_density(result) -> np.ndarray:
    """(S+1, M) A/m^2 of a machine result: turns I / area of each winding side's region, 0 elsewhere."""
    a = result.arrays()
    nodes, tris, regions = a["node_coordinates"], a["triangles"], a["triangle_regions"]
    names = result.region_names
    area = _triangle_areas(nodes, tris)
    count = len(a["rotor_angle"])
    out = np.zeros((count, len(tris)))
    windings = result.solver_arguments.get("windings") or {}
    currents = a.get("current")
    static_current = result.solver_arguments.get("current") or {}
    for j, (w, sides) in enumerate(windings.items()):
        i = currents[:, j] if currents is not None else np.full(count, float(static_current.get(w, 0.0)))
        for region, turns in sides.items():
            here = regions == names.index(region)
            out[:, here] = (turns * i / area[here].sum())[:, None]
    return out


def largest_in_a_period(b) -> np.ndarray:
    """The largest |Re(B exp(-i omega t))| over a period of a complex (..., 2) phasor: the major semi-axis of its ellipse."""
    b = np.asarray(b)
    return np.sqrt(0.5 * (np.abs(b[..., 0]) ** 2 + np.abs(b[..., 1]) ** 2 + np.abs(b[..., 0] ** 2 + b[..., 1] ** 2)))


def field_table(result, kind) -> dict:
    """The fields of a run, ``FIELDS``-like."""
    core = CORE_LOSS if getattr(result, "core_loss", None) is not None else {}
    if kind in (HARMONIC, HEATING):
        return {**AMPLITUDES, **core, **(HEAT if kind == HEATING else {})}
    if getattr(result, "axisymmetric", False):                    # the plane is (r, z)
        named = {"magnetic_flux_density_x": "B_r", "magnetic_flux_density_y": "B_z"}
        return {**{k: (w, u, named.get(k, t)) for k, (w, u, t) in FIELDS.items()}, **core}
    return {**FIELDS, **core}


def fields(result, kind) -> dict:
    """Every field at every instant (frequency): {name: (S+1, N or M) float64}; (1, M) for one map of the run."""
    a = result.arrays()
    b = a["magnetic_flux_density"]
    if kind in (HARMONIC, HEATING):
        out = {"magnetic_flux_density_magnitude": largest_in_a_period(b),
               "magnetic_vector_potential": np.abs(a["magnetic_vector_potential"]),
               "current_density": np.abs(a["current_density"])}
        if kind == HEATING:
            return {k: v[None] for k, v in {**out, **{k: a[k] for k in HEAT}}.items()}
        return {**out, **{k: a[k] for k in CORE_LOSS if k in a}}
    out = {"magnetic_flux_density_magnitude": np.sqrt(b[..., 0] ** 2 + b[..., 1] ** 2),
           "magnetic_flux_density_x": b[..., 0], "magnetic_flux_density_y": b[..., 1],
           "magnetic_vector_potential": a["magnetic_vector_potential"],
           "current_density": a["current_density"] if kind == EDDY else winding_density(result)}
    out.update({k: a[k][None] for k in CORE_LOSS if k in a})
    return out


def series(result, kind) -> dict:
    """{name: {unit, labels, values (S+1, W) or (S+1,)}} at every instant."""
    a = result.arrays()
    out = {}
    if kind == HEATING:
        return out
    if kind == HARMONIC:                                   # graphs against frequency, from two on
        if len(a["frequency"]) < 2:
            return out
        names = list(result.impedance.conductors)
        for name in ("joule_power_per_depth", "core_loss_per_depth"):
            if name in a:
                out[name] = {"unit": "W/m", "labels": None, "values": a[name]}
        for name, unit in (("resistance_per_length", "Ohm/m"), ("inductance_per_length", "H/m")):
            out[name] = {"unit": unit, "labels": names, "values": np.diagonal(a[name], axis1=1, axis2=2)}
        return out
    if kind == EDDY:
        s = result.summary()
        key = "coils" if result.axisymmetric else "conductors"
        labels = list(s[key])
        drive, dunit = ("electric_potential", "V") if result.axisymmetric else ("electric_field", "V/m")
        out["current"] = {"unit": "A", "labels": labels, "values": a["current"]}
        out[drive] = {"unit": dunit, "labels": labels, "values": a[drive]}
        for name in ("joule_power", "joule_power_per_depth", "magnetic_energy", "magnetic_energy_per_depth"):
            if name in a:
                out[name] = {"unit": result.summary()["field_units"][name], "labels": None, "values": a[name]}
        return out
    labels = result.windings
    out["torque"] = {"unit": "N m", "labels": None, "values": a["torque"]}
    out["flux_linkage"] = {"unit": "Wb", "labels": labels, "values": a["flux_linkage"]}
    if kind == MACHINE:
        for name, unit in (("current", "A"), ("electric_potential", "V"), ("induced_voltage", "V")):
            out[name] = {"unit": unit, "labels": labels, "values": a[name]}
        out["joule_power"] = {"unit": "W", "labels": None, "values": a["joule_power"]}
    out["magnetic_energy"] = {"unit": "J", "labels": None, "values": a["magnetic_energy"]}
    if kind == STATIC:
        out["magnetic_coenergy"] = {"unit": "J", "labels": None, "values": a["magnetic_coenergy"]}
    return out


def kept_instants(count, nodes, triangles, fixed_bytes, per=None) -> list:
    """Every m-th instant from 0 plus the last, m the smallest for which the record fits (A3.1). ``per``: the bytes of one
    instant's maps, those of ``FIELDS`` when None."""
    per = _b64_size(nodes, 4) + 4 * _b64_size(triangles, 4) if per is None else per
    for m in range(1, count + 1):
        kept = list(range(0, count, m))
        if kept[-1] != count - 1:
            kept.append(count - 1)
        if len(kept) <= MAX_KEPT and fixed_bytes + per * len(kept) <= RECORD_BYTES:
            return kept
    raise Refused(400, f"one instant's field maps ({per} bytes) do not fit Studio's record of {RECORD_BYTES} bytes; "
                       "use a coarser mesh or run the document with simcase", code="E-MESH-COUNT", path="mesh")


def values(result, kind) -> dict:
    """The summary's values the screen shows (SI value objects as the summary writes them)."""
    s = result.summary()
    keep = ("steps", "time_integration", "angles", "torque_at_end", "largest_torque", "torque_note",
            "magnetic_energy_at_end", "joule_power_at_end", "largest_joule_power", "joule_power_per_depth_at_end",
            "largest_joule_power_per_depth", "magnetic_energy_per_depth_at_end", "windings", "conductors", "coils",
            "coordinate_system", "angular_divisions", "axial_length")
    if kind in (HARMONIC, HEATING):
        keep = ("frequency", "conductors", "coils", "return_conductor", "joule_power_per_depth", "joule_power",
                "magnetic_energy_per_depth", "magnetic_energy", "impedance_matrix", "skin_depth", "generated_heat_rate",
                "outward_heat_rate", "minimum_temperature", "maximum_temperature", "averages", "coupling",
                "coordinate_system")
    out = {k: s[k] for k in keep if k in s}
    out["mesh"] = s["mesh"]
    if kind == HEATING:
        out["regions"] = {name: {"joule_power": r["joule_power"]} for name, r in s["regions"].items()}
    if "core_loss" in s:
        out["core_loss"] = s["core_loss"]
    return out


def _text(tree) -> str:
    """Canonical JSON of a document: a tree read by ``bodies.read_envelope`` holds exact decimals, read here as the
    floats ``json.loads`` gives, so the digest of a document does not depend on how its numbers came in."""
    return json.dumps(tree, sort_keys=True, separators=(",", ":"), default=float)


def record_of(run_id, doc_tree, result, kind) -> dict:
    """The run's record (amendment A3.1); every number the screen draws, from the public result."""
    a = result.arrays()
    nodes, tris = np.asarray(a["node_coordinates"], float), np.asarray(a["triangles"])
    axis = AXES.get(kind, "time")
    instants = np.atleast_1d(result.summary()["frequency"]["value"] if kind == HEATING else
                             a[{"angle": "rotor_angle", "frequency": "frequency"}.get(axis, "time")])
    count = len(instants)
    sr = series(result, kind)
    mesh_part = {"nodes": _b64(nodes, "f8"), "triangles": _b64(tris, "u4"),
                 "triangle_regions": _b64(a["triangle_regions"], "u4"),
                 "region_names": list(result.region_names if kind in MACHINES else result.mesh.region_names),
                 "node_count": int(len(nodes)), "triangle_count": int(len(tris))}
    if kind in MACHINES:
        mesh_part["rotor_nodes"] = int(len(result.rotor.nodes))
        mesh_part["rotor_triangles"] = int(len(result.rotor.triangles))
    else:
        mesh_part["coordinate_system"] = "axisymmetric" if kind == HEATING or getattr(result, "axisymmetric", False) else "cartesian"
    table, f = field_table(result, kind), fields(result, kind)
    single = [name for name in table if len(f[name]) == 1 and count > 1]
    out = {"result": RECORD, "run": run_id, "kind": kind, "document": doc_tree,
           "document_sha256": hashlib.sha256(_text(doc_tree).encode("utf-8")).hexdigest(),
           "values": values(result, kind), "mesh": mesh_part, "axis": axis,
           "instants": _b64(instants, "f8"), "instant_count": int(count),
           "rotor_angle": _b64(a["rotor_angle"], "f8") if kind in MACHINES else None,
           "series": {k: {"unit": v["unit"], "labels": v["labels"], "shape": list(np.shape(v["values"])),
                          "values": _b64(v["values"], "f8")} for k, v in sr.items()},
           "fields": {k: {"where": w, "unit": u, "title": t, **({"frames": 1} if k in single else {})}
                      for k, (w, u, t) in table.items()},
           "default_field": DEFAULT_FIELD, "kept": [], "frames": {}}
    run_warnings.add(out, run_warnings.of(result))
    def size(names):
        return sum(_b64_size(f[name].shape[1], 4) for name in names)
    fixed, per = len(_text(out)) + 4096 + size(single), size(name for name in table if name not in single)
    if kind == STATIC:
        kept = list(range(count))
        if fixed + per * count > RECORD_BYTES:
            raise Refused(400, f"{count} angles of field maps do not fit Studio's record of {RECORD_BYTES} bytes; use "
                               "fewer angles or a coarser mesh, or run the document with simcase",
                          code="E-DOMAIN", path="physics")
    else:
        kept = kept_instants(count, len(nodes), len(tris), fixed, per)
    out["kept"] = kept
    out["frames"] = {name: [_b64(f[name][k], "f4") for k in ([0] if name in single else kept)] for name in table}
    return out


# ----------------------------------------------------------------------------- runs

class Run:
    def __init__(self, run_id, doc):
        self.id, self.doc, self.status, self.error, self.record = run_id, doc, "running", None, None
        self.result, self.meshed, self.started = None, None, time.monotonic()
        self.seconds = None


class Magnetics2DRuns:
    """The 2D magnetics runs of one server: at most one running, a few finished."""

    def __init__(self, *, start_thread=None):
        self.lock = threading.Lock()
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
        self._start_thread(self._work, (run,))
        return {"run": run_id, "status": "running"}

    def _prune(self) -> None:
        for wanted, limit in ((lambda r: r.status == "done", MAX_DONE),
                              (lambda r: r.status not in ("running", "done"), MAX_FAILED)):
            finished = [k for k, r in self.runs.items() if wanted(r)]
            for k in finished[:-limit] if len(finished) > limit else []:
                del self.runs[k]

    def _work(self, run: Run) -> None:
        try:
            doc = read(run.doc)
            meshed, nodes = mesh(doc)
            if nodes > MAX_NODES:
                raise Refused(400, f"the mesh has {nodes} nodes; Studio solves at most {MAX_NODES} (a coarser "
                                   "mesh.element_size or fewer divisions, or run the document with simcase)",
                              code="E-MESH-COUNT", path="mesh")
            result = solve(doc, meshed)
            record = record_of(run.id, run.doc, result, kind_of(run.doc))
            with self.lock:
                run.result, run.meshed, run.record = result, meshed, record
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
            logging.getLogger(__name__).exception("2D magnetics run failed")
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
            out["kept"] = len(run.record["kept"])
            out["instants"] = run.record["instant_count"]
        return out

    def record(self, run_id) -> dict:
        run = self.get(run_id)
        if run.status != "done":
            raise Refused(409, f"run {run_id} is {run.status}; its record exists once it is done")
        return run.record


runs = Magnetics2DRuns()


def _refusal(exc: Refused):
    body = {"detail": exc.message}
    if exc.code:
        body["code"] = exc.code
    if exc.path:
        body["path"] = exc.path
    return JSONResponse(body, status_code=exc.status, headers=NO_STORE)


@router.post("/api/magnetics2d/run")
async def magnetics2d_run(request: Request):
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"detail": "; ".join(f"{d.path or '<document>'}: {d.message} ({d.code})" for d in found)},
                            status_code=400, headers=NO_STORE)
    try:
        return JSONResponse(await run_in_threadpool(runs.start, tree["doc"]), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.post("/api/magnetics2d/check")
async def magnetics2d_check(request: Request):
    """The reader's verdict on a document (the screen checks every edit): ``{ok}`` or the refusal."""
    try:
        tree, found = read_envelope(await request.body())
    except RequestRefused as exc:
        return exc.reply()
    if found:
        return JSONResponse({"ok": False, "detail": "; ".join(f"{d.path or '<document>'}: {d.message} ({d.code})"
                                                              for d in found)}, headers=NO_STORE)
    try:
        await run_in_threadpool(read, tree["doc"])
        return JSONResponse({"ok": True}, headers=NO_STORE)
    except Refused as exc:
        return JSONResponse({"ok": False, "detail": exc.message, "code": exc.code, "path": exc.path},
                            headers=NO_STORE)


@router.get("/api/magnetics2d/runs/{run_id}")
def magnetics2d_status(run_id: str):
    try:
        return JSONResponse(runs.status(run_id), headers=NO_STORE)
    except Refused as exc:
        return _refusal(exc)


@router.get("/api/magnetics2d/runs/{run_id}/record")
def magnetics2d_record(run_id: str):
    try:
        return exact_json(runs.record(run_id))
    except Refused as exc:
        return _refusal(exc)


def install(app) -> None:
    for route in router.routes:
        app.add_api_route(route.path, route.endpoint, methods=list(route.methods), include_in_schema=False)
