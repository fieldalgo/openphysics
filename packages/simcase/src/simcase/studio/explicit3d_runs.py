# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D explicit dynamics run: what ``heat3d_runs`` adds for a ``mechanics.explicit_dynamics3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``); the solve runs in a spawn child that **Cancel** ends.

- **The cost before the run.** ``check_on_mesh`` (the setup's check on a kept mesh) and ``solve_check`` (after the
  mesh step, before the solve child) both take the kind's own estimate, ``explicit_dynamics3d_cost``. The kind's
  refusals come first in its words (``E-EXPLICIT-COST``, a fixed step above the estimate, ``E-MESH-COUNT``); then
  Studio's bound, ``MAX_ELEMENT_STEPS`` (a choice of Studio's: roughly 5 min at the kind's rate).
- **Output times.** Every field answer is of one output time (``time``, the index 0 to S-1; the last when absent):
  ``at_time``. ``probe`` with ``time: "all"`` answers the series. The fields: |u| (the default) and its components,
  |v| and its components, and with contact the contact force magnitude per node.
- **Values.** The kind's summary keys (the cost against the run, the energy check, the final energies and momenta,
  the run maxima over every output), the history of every output (``history``: the kind's ``history.csv`` columns)
  and ``warnings`` (``W-EXPLICIT-ENERGY-BALANCE``, ``W-PENETRATION``, as the kind raised them, acknowledged or not;
  the energy one with the contact-step-limit hint in a contact run).
- **The record** ``mechanics-explicit-dynamics3d-run-v1`` carries the 2D page's time axis: ``time {values, unit}``
  and ``steps``, one entry per kept instant (u per surface node, with contact the contact force magnitude), the last
  instant at the top level. At most ``MAX_INSTANTS`` instants, and at most ``RECORD_BYTES`` of their encoded arrays:
  fewer are kept, evenly by index with the first and the last (*M of S times kept*). Run maxima come from the
  histories and the summary, which keep every output time, never from a kept instant.
- **Exports:** ``history.csv``, the bytes ``simcase.run``'s ``save()`` writes.
"""

from __future__ import annotations

import base64
import copy
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import simcase
from simcase import Document, DocumentError

from . import nonlinear3d_runs as common
from .flow3d_runs import HeldMesh
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.explicit_dynamics3d"
RECORD = "mechanics-explicit-dynamics3d-run-v1"
HEAT = False
ERROR_PATH = True
#: the field answers are of one output time (``time``), not of a load step or a mode
TIMES = True
#: Studio's bound on a run's work (element-steps): roughly 5 min at the kind's stated rate. Studio's choice
MAX_ELEMENT_STEPS = 200_000_000
#: the most instants a record keeps surface fields for, and the most bytes their encoded arrays may hold
MAX_INSTANTS = 101
RECORD_BYTES = 16 * 2 ** 20
HISTORY_FILE = "history.csv"
FIELDS = {"displacement": ("nodes", "m", "u_m"),
          "displacement_magnitude": ("nodes", "m", "u_magnitude_m"),
          **{f"displacement_{c}": ("nodes", "m", f"u_{c}_m") for c in "xyz"},
          "velocity_magnitude": ("nodes", "m/s", "v_magnitude_m_per_s"),
          **{f"velocity_{c}": ("nodes", "m/s", f"v_{c}_m_per_s") for c in "xyz"},
          "contact_force_magnitude": ("nodes", "N", "contact_force_magnitude_N")}
DEFAULT_FIELD = "displacement_magnitude"
RECORD_FIELDS = ("displacement_magnitude",)
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = ("field: displacement_magnitude, displacement_x, displacement_y, displacement_z, velocity_magnitude, "
                 "velocity_x, velocity_y, velocity_z or contact_force_magnitude (with contact)")
NO_CONTACT_FIELD = "field: contact_force_magnitude is answered for a run with contact only"
NO_TEMPERATURE = "an explicit dynamics run has no temperature"
EXPORTS = (HISTORY_FILE,)
NO_SUCH_EXPORT = f"no such export: cut.csv, surface.csv, probe.csv, run.json or {HISTORY_FILE}"
TIME_WORDS = "time: the index of an output time, 0 to {last}"
WARNINGS = ("W-EXPLICIT-ENERGY-BALANCE", "W-PENETRATION")
#: the kind's page sentence, shown with the energy warning in a contact run until the engine's contact step cap lands
CAP_HINT = ("In a contact run with this warning, lower contact_step_limit to 0.35 or 0.25. The energy is made where "
            "face nodes enter and leave contact, and it grows steeply with omega_c dt.")
STUDIO_BOUND = ("The run would take {work:,} element-steps ({steps:,} steps on {tets:,} tetrahedra), above Studio's "
                "bound of {bound:,} (roughly {minutes:.0f} min at the kind's rate). {fit} The document runs as it is "
                "with Python (simcase.run) or the command line, up to its maximum_element_steps.")
_INDEX = re.compile(r"[0-9]{1,6}", re.ASCII)
_AXES = {"x": 0, "y": 1, "z": 2}

studio_words = common.studio_words
POISSON_WORDS = ("Poisson ratio must be above −1 and at most 0.45 for explicit dynamics (linear tetrahedra lock as it "
                 "nears 0.5).")
PROPERTY_WORDS = {"youngs_modulus": "Young's modulus", "poisson_ratio": "Poisson ratio",
                  "mass_density": "Mass density"}
_MATERIAL_KEY = re.compile(r"^materials\.([^.]+)\.([a-z_]+)$")


def refusal(exc: DocumentError):
    """``(words, code, path)`` of the kind's refusal in Studio's words: a missing material property and a Poisson ratio
    above the kind's 0.45 by name; the kind's words otherwise."""
    words, code, path = common._refusal(exc)
    found = _MATERIAL_KEY.fullmatch(path or "")
    if found and code == "E-PROPERTY-MISSING" and found.group(2) in PROPERTY_WORDS:
        return f"{PROPERTY_WORDS[found.group(2)]} is missing for {found.group(1)}.", code, path
    if found and code == "E-DOMAIN" and found.group(2) == "poisson_ratio":
        return POISSON_WORDS, code, path
    return words, code, path


def read(doc: dict, refused) -> None:
    """Read the document as Run does: the engine's reader, Studio's words, the refusal's path."""
    try:
        Document.from_dict(copy.deepcopy(doc))
    except DocumentError as exc:
        words, code, path = refusal(exc)
        raise refused(400, words, code=code, path=path) from exc


# ----------------------------------------------------------------------------- the cost

def _kind():
    from simcase import mechanics_explicit3d
    return mechanics_explicit3d


def cost_on_mesh(doc: dict, mesh) -> dict:
    """The kind's estimate on ``mesh`` (``explicit_dynamics3d_cost``, its words included), after the checks the
    kind makes before its solve, in its order and words: the mesh size, the inputs (a component prescribed twice,
    nothing that moves), a fixed step above the estimate, ``maximum_element_steps``, the stored outputs and a
    contact node that starts inside its surface. Nothing is solved."""
    k = _kind()
    from simcase import mechanics3d as m3
    out = k.explicit_dynamics3d_cost(Document.from_dict(copy.deepcopy(doc)), mesh)
    trial, accepted, _route, built = m3._accepted(Document.from_dict(copy.deepcopy(doc)), mesh, "studio",
                                                  k.PHYSICS)
    m3.check_size(accepted)
    _run_mesh, kwargs, *_rest = k.explicit_inputs(trial, accepted, built)
    k.check_cost(trial, out)
    k._initial_contact(trial, accepted, built, kwargs)
    return out


def _fit(cost) -> str:
    """An end time or an element size that would fit Studio's bound (the work scales with the span and, at a
    fixed shape, with h^-4: h^-3 tetrahedra and h^-1 steps)."""
    ratio = MAX_ELEMENT_STEPS / cost["element_steps"]
    return (f"A run of {cost['span'] * ratio:.3g} s, or an element size about {ratio ** -0.25:.2f} times larger, "
            "would fit.")


def studio_refusal(cost) -> str | None:
    if cost["element_steps"] <= MAX_ELEMENT_STEPS:
        return None
    return STUDIO_BOUND.format(work=cost["element_steps"], steps=cost["steps"], tets=cost["tetrahedra"],
                               bound=MAX_ELEMENT_STEPS, minutes=MAX_ELEMENT_STEPS * _kind().SECONDS_PER_ELEMENT_STEP / 60,
                               fit=_fit(cost))


def estimate_answer(cost) -> dict:
    """What the status and the setup show: the kind's numbers and words."""
    keys = ("stable_time_step", "time_step", "automatic", "steps", "element_steps", "tetrahedra", "output_values",
            "seconds")
    cap = cost.get("contact_step_cap", math.inf)
    return {**{k: cost[k] for k in keys}, "words": cost["words"], "bound": MAX_ELEMENT_STEPS,
            "contact_step_cap": None if math.isinf(cap) else cap,
            "contact_step_limited": bool(cost.get("contact_step_limited", False))}


def solve_check(doc: dict, mesh):
    """After the mesh step and before the solve child: ``(refusal or None, estimate)``. A refusal is a dict with
    its words, code and path (the kind's, or Studio's bound)."""
    try:
        cost = cost_on_mesh(doc, mesh)
    except DocumentError as exc:
        words, code, path = refusal(exc)
        return {"message": words, "code": code, "path": path}, None
    over = studio_refusal(cost)
    if over:
        return {"message": over, "code": "E-EXPLICIT-COST", "path": "study.time"}, estimate_answer(cost)
    return None, estimate_answer(cost)


def check_on_mesh(doc: dict, mesh, refused) -> dict:
    """The setup's check on a kept mesh: the kind's refusals and Studio's bound in their words; the estimate."""
    try:
        cost = cost_on_mesh(doc, mesh)
    except DocumentError as exc:
        words, code, path = refusal(exc)
        raise refused(400, words, code=code, path=path) from exc
    over = studio_refusal(cost)
    if over:
        raise refused(400, over, code="E-EXPLICIT-COST", path="study.time")
    return estimate_answer(cost)


# ----------------------------------------------------------------------------- the child

ARRAYS = ("time", "interpolated", "displacement", "velocity", "contact_force")


def child(doc: dict, component: str, workdir: str, conn) -> None:
    """The solve child: read the kept mesh back, solve with the kind, write its arrays, summary, history and
    diagnostics (``held_from`` reads them)."""
    out = Path(workdir)
    try:
        with np.load(out / "mesh.npz", allow_pickle=False) as f:
            arrays = {k: f[k] for k in f.files}
        mesh = simcase.mesh3d_from_arrays(arrays, doc, component)
        conn.send(("step", "solving"))
        result = _kind().solve_explicit_dynamics3d(Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
        conn.send(("step", "writing"))
        s = result.solved
        saved = {"time": np.asarray(s.time, dtype=np.float64), "interpolated": np.asarray(s.interpolated, dtype=bool),
                 "displacement": np.asarray(s.displacement, dtype=np.float64),
                 "velocity": np.asarray(s.velocity, dtype=np.float64)}
        if result.has_contact:
            saved["contact_force"] = np.asarray(s.contact_force, dtype=np.float64)
        np.savez(out / "result.npz", **saved)
        header, rows = result.history_rows()
        diagnostics = [{"code": d.code, "path": d.path, "message": d.message, "acknowledged": d.acknowledged}
                       for d in result.doc.diagnostics]
        (out / "summary.json").write_text(json.dumps({"summary": result.summary(), "header": header, "rows": rows,
                                                      "diagnostics": diagnostics, "has_contact": result.has_contact},
                                                     default=float), encoding="utf-8")
        (out / HISTORY_FILE).write_text(result.history_csv(), encoding="utf-8")
        conn.send(("done", None))
    except DocumentError as exc:                    # E-SOLVE-STOPPED among them: the time reached and the element
        words, code, path = refusal(exc)
        conn.send(("error", {"message": words, "code": code, "path": path}))
    except ValueError as exc:
        conn.send(("error", {"message": str(exc), "code": None, "value_error": True}))
    except Exception as exc:  # the parent logs it; the page gets the fixed message
        conn.send(("error", {"message": None, "detail": f"{type(exc).__name__}: {exc}"}))
    finally:
        conn.close()


@dataclass
class Held:
    """A finished explicit run's results on the server: every output time's fields, the kind's summary, its
    history rows and its diagnostics."""
    mesh: object = field(repr=False)
    time: np.ndarray = field(repr=False)
    interpolated: np.ndarray = field(repr=False)
    displacement: np.ndarray = field(repr=False)        # (S, N, 3)
    velocity: np.ndarray = field(repr=False)            # (S, N, 3)
    contact_force: np.ndarray | None = field(repr=False)
    summary: dict = field(repr=False)
    header: list = field(repr=False)
    rows: list = field(repr=False)
    diagnostics: list = field(repr=False)
    history_bytes: bytes = field(repr=False)

    @property
    def nbytes(self) -> int:
        extra = 0 if self.contact_force is None else self.contact_force.nbytes
        return int(self.displacement.nbytes + self.velocity.nbytes + extra + self.mesh.nodes.nbytes
                   + self.mesh.tets.nbytes)

    @property
    def count(self) -> int:
        return int(len(self.time))


def held_from(workdir: str, kept_arrays, doc, component) -> Held:
    out = Path(workdir)
    with np.load(out / "result.npz", allow_pickle=False) as f:
        r = {k: f[k] for k in f.files}
    data = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    read_back = simcase.mesh3d_from_arrays(kept_arrays, doc, component)
    read_back = getattr(read_back, "mesh", read_back)          # a Mesh3DResult holds the galerkin.Mesh3D
    mesh = HeldMesh(np.asarray(read_back.nodes, dtype=np.float64), np.asarray(read_back.tets),
                    np.asarray(read_back.regions), list(read_back.region_names))
    return Held(mesh, r["time"], r["interpolated"], r["displacement"], r["velocity"], r.get("contact_force"),
                data["summary"], data["header"], data["rows"], data["diagnostics"],
                (out / HISTORY_FILE).read_bytes())


# ----------------------------------------------------------------------------- output times

class TimeView:
    """One output time of a held run, as the field functions read it: ``time_index``, ``count``, ``time``,
    ``interpolated``, that time's ``displacement``, ``velocity`` and ``contact_force``; every other name is the
    held run's. ``time_index == "all"`` is the whole series (the probe's)."""

    def __init__(self, held: Held, index):
        self.held = held
        self.time_index = index
        if index == "all":
            return
        self.time = float(held.time[index])
        self.interpolated = bool(held.interpolated[index])
        self.displacement = held.displacement[index]
        self.velocity = held.velocity[index]
        self.contact_force = None if held.contact_force is None else held.contact_force[index]

    def __getattr__(self, name):
        return getattr(self.__dict__["held"], name)


def time_of(held: Held, value, *, allow_all=False):
    """The output index a request names (a decimal integer, as text or a number; the last when None)."""
    last = held.count - 1
    if value is None:
        return last
    if allow_all and value == "all":
        return "all"
    text = str(value) if isinstance(value, (str, int)) and not isinstance(value, bool) else None
    if text is None or not _INDEX.fullmatch(text) or not 0 <= int(text) <= last:
        raise ValueError(TIME_WORDS.format(last=last))
    return int(text)


def at_time(held: Held, value, *, allow_all=False) -> TimeView:
    return TimeView(held, time_of(held, value, allow_all=allow_all))


def time_values(view: TimeView) -> dict:
    """The answer's words for its time: the index, the count, the time and whether it is interpolated."""
    if view.time_index == "all":
        return {"time_index": "all", "time": {"values": [float(t) for t in view.held.time], "unit": "s"},
                "times": view.held.count}
    return {"time_index": view.time_index, "times": view.held.count, "time": {"value": view.time, "unit": "s"},
            "interpolated": view.interpolated}


def time_lines(view: TimeView) -> list[str]:
    """The CSV line that names the output time of a field export."""
    mark = "; interpolated between two steps" if view.interpolated else ""
    return [f"# output time: {view.time_index} of {view.held.count - 1} (t = {view.time!r} s{mark})"]


header_lines = time_lines


# ----------------------------------------------------------------------------- fields

def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value


def check_field(view, field: str) -> None:
    if field == "contact_force_magnitude" and view.held.contact_force is None:
        raise ValueError(NO_CONTACT_FIELD)


def node_values(view: TimeView, field: str) -> np.ndarray:
    if field.startswith("displacement"):
        u = np.asarray(view.displacement, dtype=np.float64)
        if field == "displacement":
            return u
        return np.linalg.norm(u, axis=1) if field.endswith("magnitude") else np.ascontiguousarray(u[:, _AXES[field[-1]]])
    if field.startswith("velocity"):
        v = np.asarray(view.velocity, dtype=np.float64)
        return np.linalg.norm(v, axis=1) if field.endswith("magnitude") else np.ascontiguousarray(v[:, _AXES[field[-1]]])
    if field == "contact_force_magnitude":
        return np.linalg.norm(np.asarray(view.contact_force, dtype=np.float64), axis=1)
    raise KeyError(field)


def tet_values(view, field: str):
    raise KeyError(field)


def probe_values(view: TimeView, mesh, found) -> dict:
    corners = mesh.tets[found.tetrahedron]
    lam = found.barycentric
    if view.time_index == "all":
        u = np.einsum("c,scj->sj", lam, view.held.displacement[:, corners])
        v = np.einsum("c,scj->sj", lam, view.held.velocity[:, corners])
        return {**time_values(view), "displacement": {"values": u.tolist(), "unit": "m"},
                "displacement_magnitude": {"values": np.linalg.norm(u, axis=1).tolist(), "unit": "m"},
                "velocity": {"values": v.tolist(), "unit": "m/s"},
                "velocity_magnitude": {"values": np.linalg.norm(v, axis=1).tolist(), "unit": "m/s"}}
    u = lam @ np.asarray(view.displacement, dtype=np.float64)[corners]
    v = lam @ np.asarray(view.velocity, dtype=np.float64)[corners]
    return {**time_values(view), "displacement": {"value": [float(c) for c in u], "unit": "m"},
            "displacement_magnitude": {"value": float(np.linalg.norm(u)), "unit": "m"},
            "velocity": {"value": [float(c) for c in v], "unit": "m/s"},
            "velocity_magnitude": {"value": float(np.linalg.norm(v)), "unit": "m/s"}}


def record_ranges(fields: dict) -> dict:
    return common.ranges({name: (v, FIELDS[name][1]) for name, v in fields.items()})


# ----------------------------------------------------------------------------- values

def _column(held: Held, name: str) -> list:
    k = held.header.index(name)
    return [None if row[k] == "" else (row[k] == "true" if row[k] in ("true", "false") else float(row[k]))
            for row in held.rows]


def history(held: Held) -> dict:
    """Every output's history, as series against time (the 2D page's ``{x, series}``): the energy ledger and,
    with contact, the total contact force and the smallest gap. The numbers are the kind's ``history.csv``."""
    energies = ("kinetic_energy_J", "strain_energy_J", "external_work_J", "dissipated_energy_J", "contact_energy_J",
                "frictional_dissipated_energy_J", "rigid_surface_work_J", "energy_balance_error_J")
    out = {"x": {"values": _column(held, "time_s"), "unit": "s"},
           "series": {name[:-2]: {"values": _column(held, name), "unit": "J"} for name in energies},
           "interpolated": _column(held, "interpolated")}
    if held.contact_force is not None:
        out["series"].update({f"contact_force_{c}": {"values": _column(held, f"contact_force_{c}_N"), "unit": "N"}
                              for c in "xyz"})
        out["series"]["minimum_gap"] = {"values": _column(held, "minimum_gap_m"), "unit": "m"}
    return out


def warnings(held: Held) -> list[dict]:
    """The kind's warnings of the run, with the reason when ``accept`` acknowledges it; the energy warning of a
    contact run carries the kind's contact-step-limit sentence."""
    out = []
    for d in held.diagnostics:
        if d["code"] not in WARNINGS:
            continue
        row = dict(d)
        if d["code"] == "W-EXPLICIT-ENERGY-BALANCE" and held.contact_force is not None:
            row["hint"] = CAP_HINT
        out.append(row)
    return out


def values(held: Held, run, base: dict, mesh: dict) -> dict:
    s = held.summary
    keys = ("model", "cost", "step_count", "rollback_count", "engine_stable_time_step", "outputs",
            "interpolated_outputs", "energy", "final_energy", "final_linear_momentum", "final_angular_momentum",
            "maximum_displacement", "maximum_velocity", "contact", "supports")
    impulse = None
    if held.contact_force is not None:
        impulse = {"value": [float(_column(held, f"linear_momentum_{c}_kg_m_per_s")[-1]
                                   - _column(held, f"linear_momentum_{c}_kg_m_per_s")[0]) for c in "xyz"],
                   "unit": "N s", "note": "the change of the body's momentum over the run: the contact's impulse "
                                          "with any other loads; a sampled contact force on unstructured faces "
                                          "chatters, so its impulse is the quantity to use"}
    return {**base, **{k: s[k] for k in keys if k in s}, "history": history(held), "impulse": impulse,
            "warnings": warnings(held), "mesh": mesh}


# ----------------------------------------------------------------------------- the record's time axis

def _encoded(nbytes: int) -> int:
    return 4 * math.ceil(nbytes / 3)


def kept_instants(count: int, per_instant: int, cap: int | None = None, most: int | None = None) -> list[int]:
    """The instants a record keeps: at most ``most`` and at most ``cap`` bytes, evenly by index with the first and
    the last."""
    cap = RECORD_BYTES if cap is None else cap
    most = MAX_INSTANTS if most is None else most
    n = max(2, min(most, count, cap // max(per_instant, 1)))
    if count <= 2:
        return list(range(count))
    return sorted({int(round(v)) for v in np.linspace(0, count - 1, min(n, count))})


def _b64(values, dtype: str) -> str:
    return base64.b64encode(np.ascontiguousarray(values, dtype=np.dtype(dtype).newbyteorder("<")).tobytes()).decode()


def surface_extra(view: TimeView, kept) -> dict:
    """The surface answer's arrays besides the field: u per surface node, to draw the surface deformed."""
    nodes = np.asarray(kept.surface["surface_nodes"])
    return {"displacement": np.asarray(view.displacement, dtype=np.float64)[nodes].astype(np.float32)}


def record_time_axis(held: Held, kept, maps: bool = True, cap: int | None = None) -> dict:
    """The record's ``time`` and ``steps``: every output time, and the kept instants' surface fields (none when
    the record keeps no maps)."""
    nodes = np.asarray(kept.surface["surface_nodes"])
    contact = held.contact_force is not None
    per_instant = _encoded(len(nodes) * 12) + (_encoded(len(nodes) * 4) if contact else 0)
    chosen = kept_instants(held.count, per_instant, cap) if maps else []
    steps = []
    for i in chosen:
        entry = {"index": int(i), "time": float(held.time[i]), "interpolated": bool(held.interpolated[i]),
                 "displacement": _b64(held.displacement[i][nodes].astype(np.float32), "f4")}
        if contact:
            entry["contact_force_magnitude"] = _b64(
                np.linalg.norm(held.contact_force[i][nodes], axis=1).astype(np.float32), "f4")
        steps.append(entry)
    return {"time": {"values": [float(t) for t in held.time], "unit": "s"}, "steps": steps,
            "kept_instants": {"kept": len(chosen), "of": held.count,
                              "words": f"{len(chosen)} of {held.count} times kept"}}


# ----------------------------------------------------------------------------- exports

def export(run, name: str, header) -> tuple[bytes, str, str]:
    """``history.csv``: the bytes ``simcase.run``'s ``save()`` writes (the run's identity is in its name)."""
    return run.result.history_bytes, "text/csv", f"{run.id}-{HISTORY_FILE}"
