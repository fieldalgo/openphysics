# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D contact run along a load path (F1): what ``heat3d_runs`` adds for a ``mechanics.contact3d``
document with a Coulomb ``friction_coefficient`` (on the physics entry or on a pair) or with ``sliding: "large"``
(frictionless or not).

``run_kinds`` gives such a document this answers module and the record format
``mechanics-contact3d-friction-run-v1`` (``RunKind.variant``); a frictionless small-sliding contact document keeps
``contact3d_runs`` and ``mechanics-contact3d-run-v1``. The solve is ``simcase.solve_contact3d``, which runs the
path along the document's ``load_factors`` or ``load_path`` rows. A frictionless large-sliding row has no
tangential traction or slip: its state is 1 at the active nodes and 0 elsewhere, its traction and slip 0.

- Load steps (``STEPS = True``): every field answer (surface, cut, probe, CSV) is of one converged load factor,
  ``step`` (1 to the number of factors; the last when absent). The engine keeps every field at every step:
  the displacement and the stress (``history``) and the contact state of each pair (``engine.steps[k].contact``).
- Fields: Structure's, and per node ``contact_pressure`` (Pa), ``gap`` (m), ``contact_state`` (0 open,
  1 stick, 2 slip), ``tangential_traction`` (|t_t|, Pa) and ``slip`` (|s|, m): the engine's values at the slave
  multiplier nodes of every pair (a node two pairs share takes the larger value, the smaller gap) and 0 elsewhere.
- Values: Structure's; per pair (``contact``) the friction coefficient, the contact force and area, the stick
  area, the largest pressure and tangential traction, and the multiplier, active, stick and slip node counts; the
  bodies, the force imbalance and the load factors; one row per load factor (``steps``: its factor, Newton
  iterations, complementarity residual and per pair the contact force and the stick and slip counts, and the
  reaction force per support and prescribed name at that factor, ``reaction_force_by_support``, for the load-path
  curve). These are the result's own summary, its vectors written ``{"value": [...], "unit": ...}`` as Studio
  writes vectors.
- Record: ``displacement``, ``von_mises_stress``, ``contact_pressure`` and ``contact_state`` at the last load
  factor, with their ranges.
"""

from __future__ import annotations

import numpy as np

from . import contact3d_runs, nonlinear3d_runs as common, stress3d_runs
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.contact3d"
RECORD = "mechanics-contact3d-friction-run-v1"
HEAT = False
STEPS = True
ERROR_PATH = True
#: a large-sliding path that stops (E-PATH-STOPPED with its converged rows as ``error.partial``) ends the run as
#: ``stopped`` with those rows (``heat3d_runs``)
PARTIAL = True
STATE = "1"
FIELDS = {**contact3d_runs.FIELDS,
          "contact_state": ("nodes", STATE, "contact_state"),
          "tangential_traction": ("nodes", "Pa", "tangential_traction_Pa"),
          "slip": ("nodes", "m", "slip_m")}
DEFAULT_FIELD = "contact_pressure"
RECORD_FIELDS = ("displacement", "von_mises_stress", "contact_pressure", "contact_state")
NO_CSV = stress3d_runs.NO_CSV
UNKNOWN_FIELD = ("field: displacement, displacement_magnitude, displacement_x, displacement_y, displacement_z, "
                 "von_mises_stress, stress_xx, stress_yy, stress_zz, stress_xy, stress_yz, stress_xz, "
                 "contact_pressure, gap, contact_state, tangential_traction or slip")
NO_TEMPERATURE = "a contact run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = contact3d_runs.read
check_on_mesh = contact3d_runs.check_on_mesh
studio_words = contact3d_runs.studio_words
header_lines = common.step_lines
field_of = common.field_chooser(FIELDS, DEFAULT_FIELD, UNKNOWN_FIELD)


def frictional(doc: dict) -> bool:
    """Whether a ``mechanics.contact3d`` document gives a friction coefficient, on its entry or on a pair."""
    physics = doc.get("physics") if isinstance(doc, dict) else None
    entries = [p for p in physics.values() if isinstance(p, dict)] if isinstance(physics, dict) else []
    if len(entries) != 1:
        return False
    p = entries[0]
    pairs = p.get("contact") if isinstance(p.get("contact"), dict) else {}
    return p.get("friction_coefficient") is not None or any(
        isinstance(e, dict) and e.get("friction_coefficient") is not None for e in pairs.values())


def load_path(doc: dict) -> bool:
    """Whether a ``mechanics.contact3d`` document runs along a load path: with friction, or with large sliding."""
    physics = doc.get("physics") if isinstance(doc, dict) else None
    entries = [p for p in physics.values() if isinstance(p, dict)] if isinstance(physics, dict) else []
    return frictional(doc) or (len(entries) == 1 and entries[0].get("sliding") == "large")


def _von_mises(stress) -> np.ndarray:
    s = np.asarray(stress, dtype=np.float64)
    dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
    return np.sqrt(1.5 * np.einsum("tij,tij->t", dev, dev))


class StepView:
    """One load factor of a frictional result, as the field functions read it: ``step`` (1-based), ``count``,
    ``last``, ``load_factor``, ``displacement`` and ``stress`` (that step's ``history``); every other name is the
    result's. At the last step the von Mises stress is the result's own."""

    def __init__(self, result, step: int):
        self.result = result
        self.count = len(result.history)
        self.step = step
        self.last = step == self.count
        self.load_factor = float(np.asarray(result.load_factor, dtype=np.float64)[step - 1])
        h = result.history[step - 1]
        self.displacement = np.asarray(h.displacement, dtype=np.float64)
        self.stress = np.asarray(h.stress, dtype=np.float64)

    @property
    def von_mises_stress(self):
        return self.result.von_mises_stress if self.last else _von_mises(self.stress)

    def __getattr__(self, name):
        return getattr(self.__dict__["result"], name)


def _view(result) -> StepView:
    return result if isinstance(result, StepView) else StepView(result, len(result.history))


def at_step(result, value) -> StepView:
    count = len(result.history)
    if value is None:
        return StepView(result, count)
    text = str(value) if isinstance(value, (str, int)) and not isinstance(value, bool) else None
    if text is None or not common._STEP.fullmatch(text) or not 1 <= int(text) <= count:
        raise ValueError(common.STEP_WORDS.format(count=count))
    return StepView(result, int(text))


def step_contact(result, k: int) -> dict:
    """The contact arrays of load factor k (0-based) on the mesh's node numbers, as the result's
    ``contact_arrays`` writes them for the last one."""
    parts = {key: [] for key in ("ids", "state", "pressure", "gap", "traction", "slip")}
    for c, pr in zip(result.engine.steps[k].contact, result.pairs):
        nodes = result.bodies[pr.slave[0]][1]
        parts["ids"].append(nodes[np.asarray(c.nodes, dtype=int)])
        parts["pressure"].append(np.asarray(c.contact_pressure, dtype=float))
        parts["gap"].append(np.asarray(c.gap, dtype=float))
        if hasattr(c, "state"):
            parts["state"].append(np.asarray(c.state))
            parts["traction"].append(np.asarray(c.tangential_traction, dtype=float).reshape(-1, 3))
            parts["slip"].append(np.asarray(c.slip, dtype=float).reshape(-1, 3))
        else:                                       # a frictionless large-sliding row
            parts["state"].append(np.isin(np.asarray(c.nodes), np.asarray(c.active)).astype(np.int8))
            parts["traction"].append(np.zeros((len(c.nodes), 3)))
            parts["slip"].append(np.zeros((len(c.nodes), 3)))

    def cat(key, dtype, shape=(0,)):
        return np.concatenate(parts[key]).astype(dtype) if parts[key] else np.zeros(shape, dtype)
    return {"contact_node_ids": cat("ids", np.int64), "contact_state": cat("state", np.int8),
            "contact_pressure": cat("pressure", float), "gap": cat("gap", float),
            "tangential_traction": cat("traction", float, (0, 3)), "slip": cat("slip", float, (0, 3))}


def contact_nodes(view) -> dict:
    """Per node of the mesh at the view's step: pressure, gap, state, |t_t| and |s|; 0 away from the slave nodes."""
    c = step_contact(view.result, view.step - 1)
    ids = c["contact_node_ids"]
    n = len(view.result.mesh.nodes)
    out = {}
    for key, values in (("contact_pressure", c["contact_pressure"]), ("contact_state", c["contact_state"]),
                        ("tangential_traction", np.linalg.norm(c["tangential_traction"], axis=1)),
                        ("slip", np.linalg.norm(c["slip"], axis=1))):
        a = np.zeros(n)
        np.maximum.at(a, ids, np.asarray(values, dtype=np.float64))
        out[key] = a
    gap = np.full(n, np.inf)
    np.minimum.at(gap, ids, np.asarray(c["gap"], dtype=np.float64))
    gap[~np.isfinite(gap)] = 0.0
    out["gap"] = gap
    return out


def _studio(value):
    """A summary value in Studio's form: a tagged array ``{"unit", "values"}`` becomes ``{"value", "unit"}``."""
    if isinstance(value, dict):
        if set(value) == {"unit", "values"}:
            return {"value": list(value["values"]), "unit": value["unit"]}
        return {k: _studio(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_studio(v) for v in value]
    return value


def values(result, run, base: dict, mesh: dict) -> dict:
    summary = result.summary()
    return {**base, **common.base_values(result, run),
            "contact": _studio(summary["contact"]),
            "bodies": summary["bodies"],
            "force_imbalance": _studio(summary["force_imbalance"]),
            "load_factors": [float(f) for f in summary["load_factors"]],
            "steps": [{"step": k + 1, **_studio(s),
                       # O1 (the load-path curve): the reaction of each support and prescribed name at this factor
                       "reaction_force_by_support": {key: common.vector(f, "N") for key, f in
                                                     result._by_name(np.asarray(h.reaction_force)).items()}}
                      for k, (s, h) in enumerate(zip(summary["steps"], result.history))],
            "mesh": mesh,
            **({"complete": False, "stopped": {"row": int(result.stopped[0]), "rows": int(result.stopped[1])}}
               if getattr(result, "stopped", None) is not None else {})}


def node_values(result, field: str) -> np.ndarray:
    view = _view(result)
    if field in ("contact_pressure", "gap", "contact_state", "tangential_traction", "slip"):
        return contact_nodes(view)[field]
    return common.node_displacement(view, field)


def tet_values(result, field: str) -> np.ndarray:
    return stress3d_runs.tet_values(_view(result), field)


def probe_values(result, mesh, found) -> dict:
    view = _view(result)
    corners = mesh.tets[found.tetrahedron]
    nodes = contact_nodes(view)
    out = {**common.step_values(view), **common.probe_displacement(view, mesh, found),
           **common.probe_stress(view, found)}
    for key, unit in (("contact_pressure", "Pa"), ("tangential_traction", "Pa"), ("slip", "m")):
        out[key] = common.scalar(found.barycentric @ nodes[key][corners], unit)
    return out


def record_ranges(surface: dict) -> dict:
    return {**common.record_ranges_stress(surface),
            **common.ranges({"contact_pressure": (surface["contact_pressure"], "Pa")})}
