# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the Studio 3D runs of the nonlinear solid kinds share (N1): ``mechanics.contact3d``,
``mechanics.plasticity3d`` and ``mechanics.hyperelasticity3d``.

Each kind has its answers module (``contact3d_runs``, ``plasticity3d_runs``,
``hyperelasticity3d_runs``; ``run_kinds.RunKind.answers``). None has a temperature (``HEAT = False``);
the structure run's fields (displacement and stress) are answered the thermal stress run's way
(``stress3d_runs``), on the same result interface (``displacement``, ``stress``,
``von_mises_stress``, ``reaction_force_by_support``, ``maximum_displacement_node``).

- Reading and supports: the engine's reader and its public ``check_<kind>`` on a kept mesh, in the
  thermal stress run's words, plus "Yield stress is missing for <material>.".
- Load steps (``STEPS = True``: plasticity and large deformation): a field answer (surface, cut, probe,
  CSV) is of one converged load factor, chosen by ``step`` (1 to the converged step count; the last
  step when none is named). ``at_step`` gives the view of one step the field functions read. A field
  the engine keeps only at the end of the path is answered at the last step and refused at any other.
- Element order 2: the result's node arrays hold the corner nodes first (``QuadraticMesh3D``), so the
  surface and probe answer the corner values, linear in each tetrahedron, as Structure does.
- A refusal after the mesh step keeps the engine's path (``ERROR_PATH``).
"""

from __future__ import annotations

import copy
import re

import numpy as np

import simcase
from simcase import Document, DocumentError

from . import stress3d_runs

HEAT = False
ERROR_PATH = True
PROPERTY_WORDS = {**stress3d_runs.PROPERTY_WORDS, "yield_stress": "Yield stress"}
STEP_WORDS = "step: 1 to {count}"
END_ONLY = "field: {field} is kept at the end of the load path only; ask for step {count}"
_STEP = re.compile(r"[0-9]{1,4}", re.ASCII)
_AXES = stress3d_runs._AXES

studio_words = stress3d_runs.studio_words
record_ranges_stress = stress3d_runs.record_ranges


def _words(code, path, message) -> str:
    found = stress3d_runs._MATERIAL_KEY.fullmatch(path or "")
    if found and code == "E-PROPERTY-MISSING" and found.group(2) in PROPERTY_WORDS:
        return f"{PROPERTY_WORDS[found.group(2)]} is missing for {found.group(1)}."
    return stress3d_runs._words(code, path, message)


def _refusal(exc: DocumentError):
    errors = [d for d in getattr(exc, "diagnostics", None) or [] if getattr(d, "severity", None) == "error"]
    if len(errors) == 1:
        d = errors[0]
        return _words(d.code, d.path, d.message), d.code, d.path
    code, path = getattr(exc, "code", None), getattr(exc, "path", None)
    return _words(code, path, getattr(exc, "message", None) or str(exc)), code, path


def read(doc: dict, refused) -> None:
    """Read the document as Run does: the engine's reader, Studio's words, the refusal's path."""
    try:
        Document.from_dict(copy.deepcopy(doc))
    except DocumentError as exc:
        words, code, path = _refusal(exc)
        raise refused(400, words, code=code, path=path) from exc


def checker(name: str):
    """``check_on_mesh`` of a kind: the engine's public ``simcase.<name>`` on a kept mesh; nothing is solved."""
    def check_on_mesh(doc: dict, mesh, refused) -> None:
        try:
            getattr(simcase, name)(Document.from_dict(copy.deepcopy(doc)), mesh)
        except DocumentError as exc:
            words, code, path = _refusal(exc)
            raise refused(400, words, code=code, path=path) from exc
    return check_on_mesh


def base_values(result, run) -> dict:
    """The structure values every kind answers: the largest displacement, the largest von Mises stress
    per region and the reaction force per support (``stress3d_runs.extra_values``)."""
    return stress3d_runs.extra_values(result, run)


def vector(v, unit: str) -> dict:
    return {"value": [float(x) for x in np.asarray(v, dtype=np.float64)], "unit": unit}


def scalar(v, unit: str) -> dict:
    return {"value": float(v), "unit": unit}


# ----------------------------------------------------------------------------- load steps

class StepView:
    """One converged load factor of a plasticity or large-deformation result, as the field functions read
    it: ``step`` (1-based), ``count``, ``load_factor``, ``displacement`` (that step's history row) and
    ``last`` (whether it is the end of the path); every other name is the result's."""

    def __init__(self, result, step: int):
        self.result = result
        self.count = step_count(result)
        self.step = step
        self.last = step == self.count
        self.load_factor = float(np.asarray(result.solid.load_factor, dtype=np.float64)[step - 1])
        self.displacement = np.asarray(result.solid.displacement_history, dtype=np.float64)[step - 1]

    def __getattr__(self, name):
        return getattr(self.__dict__["result"], name)


def step_count(result) -> int:
    return int(len(np.asarray(result.solid.load_factor)))


def step_of(result, value) -> int:
    """The 1-based step a request names (a decimal integer, as text or a number; the last when None)."""
    count = step_count(result)
    if value is None:
        return count
    text = str(value) if isinstance(value, (str, int)) and not isinstance(value, bool) else None
    if text is None or not _STEP.fullmatch(text) or not 1 <= int(text) <= count:
        raise ValueError(STEP_WORDS.format(count=count))
    return int(text)


def at_step(result, value) -> StepView:
    return StepView(result, step_of(result, value))


def stepped_check(stepped: tuple):
    """``check_field(view, field)``: a field outside ``stepped`` is answered at the last step only."""
    def check_field(view, field: str) -> None:
        if isinstance(view, StepView) and not view.last and field not in stepped:
            raise ValueError(END_ONLY.format(field=field, count=view.count))
    return check_field


def step_lines(view) -> list[str]:
    """The CSV line that names the load step of a field export."""
    return [f"# load step: {view.step} of {view.count} (load factor {view.load_factor!r})"]


def step_values(view) -> dict:
    """The probe's step words: the step, the step count and the load factor."""
    return {"step": view.step, "steps": view.count, "load_factor": view.load_factor}


# ----------------------------------------------------------------------------- fields

def node_displacement(result, field: str) -> np.ndarray:
    u = np.asarray(result.displacement, dtype=np.float64)
    n = len(result.mesh.nodes)
    u = u[:n]                                          # element order 2: the corner nodes come first
    if field == "displacement":
        return u
    if field == "displacement_magnitude":
        return np.linalg.norm(u, axis=1)
    return np.ascontiguousarray(u[:, _AXES[field.rsplit("_", 1)[1]]])


def probe_displacement(result, mesh, found) -> dict:
    corners = mesh.tets[found.tetrahedron]
    u = found.barycentric @ np.asarray(result.displacement, dtype=np.float64)[corners]
    return {"displacement": {"value": [float(v) for v in u], "unit": "m"},
            "displacement_magnitude": {"value": float(np.linalg.norm(u)), "unit": "m"}}


def probe_stress(result, found) -> dict:
    t = found.tetrahedron
    s = np.asarray(result.stress, dtype=np.float64)[t]
    return {"stress": {"value": {c: float(s[a, b]) for c, (a, b) in stress3d_runs._PAIRS.items()}, "unit": "Pa"},
            "von_mises_stress": {"value": float(np.asarray(result.von_mises_stress)[t]), "unit": "Pa"}}


def field_chooser(fields: dict, default: str, words: str):
    def field_of(value) -> str:
        if value is None:
            return default
        if value not in fields:
            raise ValueError(words)
        return value
    return field_of


def ranges(values: dict) -> dict:
    """``{<field>_min, <field>_max}`` of record fields beside the stress ranges."""
    out = {}
    for name, (v, unit) in values.items():
        v = np.asarray(v, dtype=np.float64)
        out[f"{name}_min"] = {"value": float(v.min()) if len(v) else 0.0, "unit": unit}
        out[f"{name}_max"] = {"value": float(v.max()) if len(v) else 0.0, "unit": unit}
    return out
