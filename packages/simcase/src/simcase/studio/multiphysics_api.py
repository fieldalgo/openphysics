# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Studio routes for multiphysics documents (contract D2): validate, run with progress, results.

The workspace edits a multiphysics document as the document tree itself and sends it whole.
This module reads it as an ordinary consumer of the engine: ``simcase.reader`` checks it,
``simcase.multiphysics`` runs it (its ``on_event`` progress callback feeds the job's event
list) and ``simcase.providers`` lists the installed kinds and their ports as data. Studio never
loads code from a provider. Which outputs a kind sends to couplings is the engine's to say: a
coupling from one it does not send is reported by the check (``E-CONTRACT``) like any other.

Studio edits two kinds in a 2D multiphysics model: ``thermal.steady2d`` and ``em.modes2d``
(``STUDIO_TYPES``). A document with another type is validated and refused for running with a plain
reason. A document with one physics and no coupling is a format ``"0.3"`` document, and it runs through
``simcase.run``; its reply has the same layout as a multiphysics run's, with one group in the solve order
and no couplings.

A model on a 3D component whose physics are of the chain's three types (``multiphysics_chain3d``:
electric conduction, heat, thermal stress) runs through the same job and the same engine call. Its rules,
its size bound and its reply are that module's; a stop of such a run keeps the physics already solved.

Errors follow Studio's policy (``bodies``): a refusal written for users keeps its text, a loop
that does not settle keeps its residual history, and anything else replies with the fixed
message while the traceback goes to the server log.
"""

from __future__ import annotations

import threading
import time
import uuid
from pathlib import Path

import numpy as np

from simcase import Document, DocumentError, multiphysics, providers, reader, run as run_single
from . import multiphysics_chain3d as chain3d
from .bodies import USER_FACING, diagnostics as _diagnostics, unexpected
# A summary's exact decimals (Decimal) as the numbers their text reads as, as the thermal routes
# write them; default=str made 2.5 the string "2.5" in replies and session files.
from .thermal_api import json_value

TEMPLATE = Path(__file__).parent / "static" / "multiphysics-template.json"

#: the kinds Studio has settings for in a multiphysics model: label, the file-name prefix of a
#: new entry, and the entry a new physics starts with
STUDIO_TYPES = {
    "thermal.steady2d": {"label": "Heat transfer", "prefix": "heat",
                         "entry": {"type": "thermal.steady2d", "prescribed_temperature": {"bottom": "300 K"}}},
    "em.modes2d": {"label": "Optical modes", "prefix": "modes",
                   "entry": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1550 nm",
                             "mode_count": 1}},
}
#: compound kinds solve their own coupling; they stay start-page templates (contract D2.2)
COMPOUND_TYPES = frozenset({"joule.steady2d", "joule.temperature2d", "mechanics.thermoelastic2d"})
SWEEP_REFUSAL = ("Sweeps of coupled models cannot run in this view. Solve them on the sweep page (/sweep) or with "
                 "simcase run, or choose Single run.")
SINGLE_SWEEP_REFUSAL = ("This view runs one point. Sweep a model with one physics in its own application, or with "
                        "simcase run.")
NOTHING_KEPT = "Run stopped. No result was kept."
MAX_RUNNING = 2
MAX_FINISHED = 8


class Refused(Exception):
    """A request Studio refuses with a status and a message written for users."""

    def __init__(self, status: int, message: str):
        super().__init__(message)
        self.status, self.message = status, message


class Stopped(Exception):
    """Raised from the progress callback when the user stops a run."""


# -- kinds --------------------------------------------------------------------------------------

def capabilities() -> dict:
    """The installed providers and their kinds, as data: what Add physics lists. Each type has its
    ports and whether Studio can add it to a multiphysics model, with the reason when it cannot."""
    listing = []
    for p in providers.providers():
        entry = {"name": p.name, "version": p.version, "status": p.status, "error": p.error, "types": []}
        for kind_name, kind in ((p.manifest or {}).get("kinds") or {}).items():
            for type_name in kind["types"]:
                ports = []
                for port in kind["ports"]:
                    when = chain3d.port_condition(kind_name, type_name, port)
                    if when is False:
                        continue
                    item = {k: port[k] for k in ("name", "direction", "quantity", "unit", "location")}
                    if port["direction"] == "input":
                        item["combine"] = port.get("combine", "single")
                    if when is not None:
                        item["when"] = when
                    ports.append(item)
                studio = STUDIO_TYPES.get(type_name)
                chain = chain3d.TYPES.get(type_name)         # added to a model on a 3D component: under its own key
                if studio is not None:
                    reason = None
                elif type_name in COMPOUND_TYPES:
                    reason = "solves its own coupling; start it from its template on the start page"
                elif chain is not None:
                    reason = "is added to a model on a 3D component"
                else:
                    reason = "is not part of multiphysics models in Studio in this release"
                entry["types"].append({"type": type_name, "kind": kind_name, "field": kind["field"],
                                       "label": studio["label"] if studio else type_name, "ports": ports,
                                       "addable": studio is not None, "reason": reason,
                                       "prefix": studio["prefix"] if studio else None,
                                       "entry": studio["entry"] if studio else None,
                                       "chain3d": None if chain is None else
                                       {key: chain[key] for key in ("label", "prefix", "entry")}})
        listing.append(entry)
    return {"schema_version": 1, "envelope": multiphysics.ENVELOPE, "result": multiphysics.RESULT_FORMAT,
            "providers": listing, "transfers": ["same_mesh"],     # the one transfer of D2
            "limits": {"running_jobs": MAX_RUNNING, "chain3d_tetrahedra": chain3d.LIMIT_TETRAHEDRA,
                       "chain3d_surface_triangles": chain3d.LIMIT_SURFACE_TRIANGLES},
            "chain3d": {"types": list(chain3d.TYPES), "links": [list(link) for link in chain3d.LINKS],
                        "template": "chain3d"}}


def template(model: str | None = None) -> bytes:
    """The Heated silicon waveguide document, as shipped; ``model`` "chain3d" gives the shipped bar of the 3D
    chain instead."""
    if model is None:
        return TEMPLATE.read_bytes()
    if model == "chain3d":
        return chain3d.template()
    raise Refused(404, f'no multiphysics template is named "{model}"; the templates are the default one and '
                       '"chain3d"')


# -- validation ---------------------------------------------------------------------------------

class _Edge:
    def __init__(self, source, target):
        self.source, self.target = source, target


def derived_order(tree: dict) -> list[list[str]]:
    """The engine's solve order over the couplings that join two physics of the document; the
    other couplings are left out, so an order shows even while some coupling is wrong."""
    physics = tree.get("physics") if isinstance(tree.get("physics"), dict) else {}
    names = list(physics)
    couplings = tree.get("couplings") if isinstance(tree.get("couplings"), dict) else {}
    edges = []
    for c in couplings.values():
        if not isinstance(c, dict) or not isinstance(c.get("from"), str) or not isinstance(c.get("to"), str):
            continue
        source, target = c["from"].partition(".")[0], c["to"].partition(".")[0]
        if source in physics and target in physics and source != target:
            edges.append(_Edge(source, target))
    return multiphysics.solve_order(names, edges)


#: the types that only classic Studio runs, the second set with material regions only
CLASSIC_TYPES = frozenset({"thermal.transient2d"})
CLASSIC_REGION_TYPES = frozenset({"joule.steady2d", "joule.temperature2d"})


def _types(tree: dict) -> list:
    physics = tree.get("physics") if isinstance(tree.get("physics"), dict) else {}
    return [p.get("type") for p in physics.values() if isinstance(p, dict)]


def studio_refusal(tree: dict) -> str | None:
    """Why this view does not run this document (None when it does); the sweep page is named for a sweep of joined
    physics, whatever their kinds. A type that is not a name is the reader's to refuse (its diagnostics name it at its
    path), so it is left out here."""
    reason, study = _view_refusal(tree), tree.get("study")
    if reason is not None and reason != SWEEP_REFUSAL and isinstance(study, dict) and study.get("type") == "sweep" \
            and tree.get("openphysics") == multiphysics.ENVELOPE:
        return reason + " Its sweep is solved on the sweep page (/sweep)."
    return reason


def _view_refusal(tree: dict) -> str | None:
    if chain3d.concerns(tree):                    # a model of the 3D chain: its own rule, the ones below untouched
        study = tree.get("study") if isinstance(tree.get("study"), dict) else {}
        return chain3d.refusal(tree) or (SWEEP_REFUSAL if study.get("type") == "sweep" else None)
    others = sorted({t for t in _types(tree) if isinstance(t, str) and t not in STUDIO_TYPES})
    if others and len(_types(tree)) == 1:
        geometry = tree.get("geometry") if isinstance(tree.get("geometry"), dict) else {}
        regions = any(k in geometry for k in ("background", "shapes", "version"))
        classic = others[0] in CLASSIC_TYPES or (others[0] in CLASSIC_REGION_TYPES and regions)
        return (f"This workspace does not run {others[0]} documents. "
                + ("Open it in classic Studio (the page at /), or run it with simcase run." if classic
                   else "Run it with simcase run."))
    if others:
        return ("Studio runs heat transfer and optical modes in a multiphysics model; this model also has "
                + ", ".join(str(t) for t in others) + ". Run it with simcase run.")
    study = tree.get("study") if isinstance(tree.get("study"), dict) else {}
    if study.get("type") == "sweep":
        return SWEEP_REFUSAL if tree.get("openphysics") == multiphysics.ENVELOPE else SINGLE_SWEEP_REFUSAL
    return None


def validation_payload(tree: dict, found=()) -> dict:
    """Every diagnostic of the document (reader.check, the rules of simcase validate), the derived
    solve order, Studio's run refusal (None when it runs it) and, when valid, the document as sent."""
    diagnostics = list(found)
    doc = None
    if not found:
        doc, diagnostics = reader.check(tree)
    reply = {"ok": doc is not None, "diagnostics": _diagnostics(diagnostics),
             "solve_order": derived_order(tree), "run_refusal": studio_refusal(tree)}
    if doc is None and isinstance(tree, dict) and chain3d.concerns(tree):
        # the engine's limit on the mesh of a 3D chain: this page's bound is said with it
        for item, found_one in zip(reply["diagnostics"], diagnostics):
            item["message"] = chain3d.noted(item["message"], chain3d.limit_note(tree, [found_one]))
    if doc is not None:
        reply["doc"] = tree         # written back with reader.dumps: the digits as sent
    return reply


# -- jobs ---------------------------------------------------------------------------------------

class Jobs:
    """Multiphysics jobs of this server: one thread each, bounded in number, kept in memory."""

    def __init__(self):
        self.lock = threading.Lock()
        self.jobs: dict[str, dict] = {}
        #: the jobs that a stop has ended while their thread is still inside the mesher
        self.given_up: set[str] = set()

    def start(self, tree: dict, found, start_thread) -> dict:
        if found:
            raise Refused(400, str(DocumentError("the document is not readable JSON", diagnostics=found)))
        refusal = studio_refusal(tree)
        if refusal:
            raise Refused(400, refusal)
        chain = chain3d.concerns(tree)
        try:
            doc = Document.from_dict(tree)
        except DocumentError as exc:
            raise Refused(400, chain3d.refused_words(tree, exc) if chain else str(exc))
        if chain:                                 # too large for this page: said before anything is solved
            with self.lock:                       # the count can take a mesh: not for a run that cannot start
                self._refuse_busy()
            large = chain3d.size_refusal(tree)
            if large:
                raise Refused(400, large)
        job_id = "mp-" + uuid.uuid4().hex[:12]
        with self.lock:
            self._refuse_busy()
            finished = [k for k, j in self.jobs.items() if j["status"] != "running"]
            for key in finished[:-MAX_FINISHED] if len(finished) > MAX_FINISHED else []:
                del self.jobs[key]
            self.jobs[job_id] = {"status": "running", "events": [], "solving": None, "stop": False,
                                 "error": None, "result": None, "chain": chain, "partial": None,
                                 "order": derived_order(tree)}
            if chain and chain3d.iterates(tree):      # what a stop has to know of the loops: see _event and stop
                self.jobs[job_id]["loops"] = {"tolerance": chain3d.loop_tolerances(doc), "settled": []}
        try:
            start_thread(self.work, (job_id, doc))
        except Exception:
            with self.lock:
                del self.jobs[job_id]          # never a job that holds a slot and never runs
            raise
        return {"job": job_id, "solve_order": derived_order(tree)}

    def _refuse_busy(self):
        """Refuse another run while as many threads work: a stopped one counts until it is out of the mesher."""
        if sum(j["status"] == "running" for j in self.jobs.values()) + len(self.given_up) >= MAX_RUNNING:
            raise Refused(429, "Studio is still finishing the mesh of a run that was stopped, which can take half a minute; try again then."
                          if self.given_up else
                          f"Studio is already running {MAX_RUNNING} multiphysics models; wait for one to finish.")

    def _end(self, job_id, **values):
        """Write how a run ended, unless a stop has ended it already."""
        with self.lock:
            if job_id not in self.given_up:
                self.jobs[job_id].update(solving=None, **values)
                self.jobs[job_id].pop("preparing", None)

    def _event(self, job_id, event):
        with self.lock:
            if job_id in self.given_up:
                raise Stopped()
            job = self.jobs[job_id]
            if event["event"] == "physics_preparing":     # shown while it lasts; not one of the events a session file keeps
                if job["stop"]:
                    raise Stopped()
                job["preparing"] = event["physics"]
                return
            job.pop("preparing", None)
            job["events"].append(event)
            if event["event"] == "physics_started":
                job["solving"] = event["physics"]
            elif event["event"] == "loop_started":
                job["solving"] = list(event["physics"])
            stop = job["stop"]
            if stop and job.get("chain") and event["event"] == "physics_finished" and \
                    event["physics"] == job["order"][-1][-1]:
                stop = False                          # the last physics of a chain is solved: the run is whole
            loops = job.get("loops")
            if loops and isinstance(event["physics"], list):
                members = ",".join(sorted(event["physics"]))
                if event["event"] == "loop_iteration" and event["residual"] <= loops["tolerance"][members]:
                    stop = False                      # the loop has converged: its physics are handed over next, and kept
                elif event["event"] == "loop_finished":
                    loops["settled"].append(members)
                    if sorted(event["physics"]) == sorted(job["order"][-1]):
                        stop = False                  # a chain that ends in its loop is whole once that has converged
        if stop:
            raise Stopped()

    def work(self, job_id: str, doc: Document):
        try:
            self._work(job_id, doc)
        finally:
            with self.lock:
                self.given_up.discard(job_id)

    def _work(self, job_id: str, doc: Document):
        emit = lambda event: self._event(job_id, event)
        with self.lock:
            chain = bool(self.jobs[job_id].get("chain"))
        kept: dict = {}                               # a chain's physics as they are solved: what a stop keeps

        def keep(name, result):
            if not kept:                              # the first mesh: its real size, before the next physics
                large = chain3d.mesh_refusal(result.mesh)
                if large:
                    raise chain3d.TooLarge(large)
            kept[name] = result
        try:
            if chain:
                if chain3d.iterates(doc.data):        # nothing is handed over before a loop ends: its mesh is counted now
                    emit({"event": "physics_preparing", "physics": self.jobs[job_id]["order"][0][0]})
                    large = chain3d.loop_mesh_refusal(doc)
                    if large:
                        raise chain3d.TooLarge(large)
                result = multiphysics.run(doc, verbose=False, on_event=emit, on_result=keep)
                payload = result_payload(result)
            elif doc["openphysics"] == multiphysics.ENVELOPE:
                result = multiphysics.run(doc, verbose=False, on_event=emit)
                payload = result_payload(result)
            else:
                (name,) = list(doc.si["physics"])
                emit({"event": "physics_started", "physics": name})
                t0 = time.perf_counter()
                single = run_single(doc, verbose=False)
                emit({"event": "physics_finished", "physics": name, "seconds": time.perf_counter() - t0})
                payload = single_payload(doc, name, single)
            with self.lock:
                job = self.jobs[job_id]
                if job["stop"] and not chain:         # a chain that reached its end is whole: nothing to stop
                    raise Stopped()
                if job_id not in self.given_up:
                    job.update(status="done", result=payload, solving=None)
        except Stopped:
            if chain and kept:
                self._keep(job_id, doc, kept)
                return
            self._end(job_id, status="stopped", error={"message": NOTHING_KEPT})
        except chain3d.TooLarge as exc:               # refused once its mesh was known: nothing of it is kept
            self._end(job_id, status="error", error={"physics": None, "message": str(exc)})
        except Exception as exc:
            with self.lock:
                solving = self.jobs.get(job_id, {}).get("solving")          # a stopped run may be gone from the list
            error = {"physics": solving}
            if isinstance(exc, multiphysics.LoopNotConverged):
                error.update(message=str(exc), code="E-LOOP-DIVERGED", residuals=list(map(float, exc.history)),
                             unit=exc.unit)
            elif isinstance(exc, USER_FACING):
                # the engine's limit on a chain's mesh, met once the mesh is built: this page's bound is said with it
                error.update(message=chain3d.refused_words(doc.data, exc) if chain else str(exc),
                             diagnostics=_diagnostics(getattr(exc, "diagnostics", None) or []))
            else:
                error.update(message=unexpected(exc, "multiphysics job"))
            self._end(job_id, status="error", error=error)

    def _keep(self, job_id: str, doc: Document, kept: dict):
        """A stopped chain: the physics solved before the stop stay, as a run that is not complete."""
        with self.lock:
            events, order = list(self.jobs[job_id]["events"]), self.jobs[job_id]["order"]
        seconds = {e["physics"]: e["seconds"] for e in events if e["event"] == "physics_finished"}
        try:
            partial = chain3d.partial_payload(doc, kept, order, seconds, events)
            words = chain3d.stopped_words(partial["stopped"]["solved"], partial["stopped"]["not_solved"])
        except Exception as exc:                      # the run was stopped either way; say what happened to the rest
            partial, words = None, "Run stopped. " + unexpected(exc, "multiphysics job")
        self._end(job_id, status="stopped", partial=partial, error={"message": words})

    def get(self, job_id: str) -> dict:
        with self.lock:
            job = self.jobs.get(job_id)
            if job is None:
                raise Refused(404, "no such multiphysics job")
            return job

    def status(self, job_id: str, after: int = 0) -> dict:
        job = self.get(job_id)
        with self.lock:
            reply = {"job": job_id, "status": job["status"], "solving": job["solving"],
                     "events": job["events"][after:], "event_count": len(job["events"]),
                     "error": job["error"], "has_result": job["result"] is not None}
            if job.get("preparing") is not None:
                reply["preparing"] = job["preparing"]        # the physics whose mesh is being made
            if job.get("partial") is not None:
                reply["has_partial"] = True          # a stopped chain: its result route gives what was solved
            return reply

    def stop(self, job_id: str) -> dict:
        job = self.get(job_id)
        with self.lock:
            early = job["status"] == "running" and job.get("chain") and not job["events"]
            if job["status"] == "running":
                job["stop"] = True
            if early:
                # its meshes are being made, tens of seconds each inside the mesher, and nothing is solved: it ends now. Its
                # thread drops the mesh it is at and makes no other (``_event``)
                job.update(status="stopped", error={"message": NOTHING_KEPT})
                job.pop("preparing", None)
                self.given_up.add(job_id)
            reply = {"job": job_id, "status": job["status"], "stopping": job["stop"]}
            if job.get("chain"):
                reply["keeps"] = True                # the physics solved before the stop are kept
                if early:
                    reply["preparing"] = True        # nothing was solved
                elif job.get("loops") and isinstance(job["solving"], list):
                    # a loop is going: an iteration is a result only when it settles the loop. Once it has, and it was the
                    # last, the run ends with its result
                    settled = ",".join(sorted(job["solving"])) in job["loops"]["settled"]
                    reply["whole" if settled else "iterating"] = True
            return reply

    def result(self, job_id: str) -> dict:
        job = self.get(job_id)
        if job["status"] == "stopped" and job.get("partial") is not None:
            return job["partial"]
        if job["status"] != "done":
            raise Refused(409, f"the job is {job['status']}; it has no result")
        return job["result"]


# -- results ------------------------------------------------------------------------------------

def _mesh(res) -> dict:
    regions, names = _regions(res)
    return {"node_coordinates": np.asarray(res.node_coordinates).tolist(), "field_units": {"node_coordinates": "m"},
            "triangles": np.asarray(res.triangles).tolist(), "regions": np.asarray(regions).tolist(),
            "region_names": list(names)}


def _regions(res):
    """The region of each triangle and the names. A heat document on one rectangle has no named regions: it is one,
    under the name of its ``geometry.domain``."""
    for name in ("regions", "triangle_regions"):             # optical modes; heat on named regions
        regions = getattr(res, name, None)
        if regions is not None:
            return regions, res.region_names
    return np.zeros(len(res.triangles), dtype=int), ["domain"]


def _index_change(doc, res, temperature) -> list | None:
    """n - n0 per triangle, (dn/dT)(T - T_ref), from the whole document's SI values (``doc.si``; a
    physics' own view leaves out the keys another physics reads) and
    physmat's thermo-optic data for a library material: the law the engine applies, so the map of
    the change needs no unit parsing in the page. None when a material has no model."""
    import physmat
    per_region = []
    for region in res.region_names:
        ref = res.region_materials.get(region)
        if isinstance(ref, str) and ref.startswith("physmat:"):
            data = physmat.material(ref[len("physmat:"):]).properties.get("thermo_optic_dn_dT")
            if data is None:
                return None
            per_region.append((float(data.value), float(multiphysics.LIBRARY_REFERENCE_TEMPERATURE)))
        else:
            record = (doc.si.get("materials") or {}).get(ref) or {}
            if "thermo_optic_coefficient" not in record or "reference_temperature" not in record:
                return None
            per_region.append((float(record["thermo_optic_coefficient"]), float(record["reference_temperature"])))
    regions = np.asarray(res.regions)
    coefficient = np.array([c for c, _ in per_region])[regions]
    reference = np.array([t for _, t in per_region])[regions]
    return (coefficient * (np.asarray(temperature, dtype=float) - reference)).tolist()


def _physics_payload(type_name: str, res, doc) -> dict:
    summary = json_value(res.summary())
    if type_name not in ("thermal.steady2d", "em.modes2d"):    # a kind without Studio views: its summary
        return {"type": type_name, "summary": summary}
    if type_name == "thermal.steady2d":
        t = np.asarray(res.temperature, dtype=float)
        return {"type": type_name, "temperature": {"unit": "K", "location": "node", "values": t.tolist()},
                "range": {"min": float(t.min()), "max": float(t.max()), "unit": "K"}, "summary": summary}
    out = {"type": type_name, "effective_index": summary["effective_index"],
           "vacuum_wavelength": summary["vacuum_wavelength"], "summary": summary}
    coupled = getattr(res, "coupled_inputs", None) or {}
    if "temperature" in coupled:
        n = np.asarray(coupled["refractive_index"])[0]
        out["coupled"] = {"temperature": {"unit": "K", "location": "element",
                                          "values": np.asarray(coupled["temperature"], dtype=float).tolist()},
                          "refractive_index": {"location": "element", "n": n.real.tolist(),
                                               "k": n.imag.tolist() if np.iscomplexobj(n) else None},
                          "index_change": _index_change(doc, res, coupled["temperature"])}
    return out


def result_payload(result) -> dict:
    if chain3d.is_result(result.results):
        return chain3d.payload(result)
    summary = result.summary()
    first = next((r for r in result.results.values() if hasattr(r, "node_coordinates")), None)
    return {"result": summary["result"], "name": summary["name"], "solve_order": summary["solve_order"],
            "couplings": summary["couplings"], "loops": summary["loops"], "timing": summary["timing"],
            "diagnostics": summary["diagnostics"], "mesh": None if first is None else _mesh(first),
            "physics": {name: _physics_payload(result.doc.si["physics"][name]["type"], r, result.doc)
                        for name, r in result.results.items()}}


def single_payload(doc: Document, name: str, res) -> dict:
    """A one-physics document's result in the layout of a multiphysics reply."""
    summary = json_value(res.summary())
    return {"result": summary.get("result_format") or summary.get("field_layout"), "name": doc.si.get("name"),
            "solve_order": [[name]], "couplings": {}, "loops": [], "timing": {},
            "diagnostics": [d.as_dict() for d in doc.diagnostics], "mesh": _mesh(res),
            "physics": {name: _physics_payload(doc.si["physics"][name]["type"], res, doc)}}
