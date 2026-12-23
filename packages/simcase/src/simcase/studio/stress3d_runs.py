# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D thermal stress run (S1): what ``heat3d_runs`` adds for a ``mechanics.thermoelastic3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``), with the names ``joule3d_runs`` has.

- Reading (``read``): the engine's reader. Four refusals read in Studio's words, keyed on the engine's
  code and path (B3, B4): a missing Young's modulus, Poisson ratio, thermal expansion coefficient or
  thermal conductivity ("Thermal expansion coefficient is missing for Cu."), and a Poisson ratio outside
  (-1, 0.5) ("Poisson ratio must be between −1 and 0.5."). Any other refusal reads in the engine's words,
  with its path for the tree's mark.
- Supports (B1, B2): the engine's rigid-motion refusal names the component's key; Studio says "Component
  1", the tree's name (``studio_words``, on the engine's exact sentence). ``check_on_mesh`` runs the
  engine's public ``check_thermoelastic3d_supports`` on a kept mesh, with no process, so the check route
  answers it on every edit once the component is meshed; otherwise Run refuses it after the mesh step and
  before the solve.
- Solving: ``simcase.solve_thermoelastic3d`` on a server thread, as steady heat solves; Cancel discards
  the result.
- Values (``extra_values``): the stress values of the approved record, after the steady heat values (F3)
  that ``heat3d_runs`` writes for every steady kind (``heat_summary`` gives F3's balance keys): the largest displacement with its node,
  position and region; the largest von Mises stress of each region with its tetrahedron and centroid;
  the reaction force of each support, by the document's own keys (Q1).
- Fields (B10): ``temperature``, ``displacement`` (the vector), ``displacement_magnitude`` and
  ``displacement_x``/``_y``/``_z`` per node (P1); ``von_mises_stress`` and the six stress components
  ``stress_xx``, ``stress_yy``, ``stress_zz``, ``stress_xy``, ``stress_yz``, ``stress_xz`` per tetrahedron
  (constant in each). A surface triangle takes its tetrahedron's value (B9). The record keeps the
  approved surface fields beside the temperature: ``displacement`` (surface nodes x 3) and
  ``von_mises_stress`` (per surface triangle), with their ranges in the shape of ``temperature_min`` /
  ``temperature_max``; any other field is answered by a run the server holds.
"""

from __future__ import annotations

import copy
import re

import numpy as np

import simcase
from simcase import Document, DocumentError

from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.thermoelastic3d"
COMPONENT = "Component 1"
_AXES = {"x": 0, "y": 1, "z": 2}
_PAIRS = {"xx": (0, 0), "yy": (1, 1), "zz": (2, 2), "xy": (0, 1), "yz": (1, 2), "xz": (0, 2)}
#: field -> (where it lives, unit, CSV column)
FIELDS = {"temperature": ("nodes", "K", "temperature_K"),
          "displacement": ("nodes", "m", None),                      # a vector: no CSV column of its own
          "displacement_magnitude": ("nodes", "m", "displacement_magnitude_m"),
          **{f"displacement_{a}": ("nodes", "m", f"displacement_{a}_m") for a in _AXES},
          "von_mises_stress": ("triangles", "Pa", "von_mises_stress_Pa"),
          **{f"stress_{c}": ("triangles", "Pa", f"stress_{c}_Pa") for c in _PAIRS}}
#: the surface fields a mechanics-thermoelastic3d-run-v1 record keeps beside the temperature (the approved format)
RECORD_FIELDS = ("displacement", "von_mises_stress")
HEAT_ONLY = "field: a heat run has temperature only"
NO_CSV = "field: {field} is a vector; export displacement_x, displacement_y and displacement_z"
UNKNOWN_FIELD = ("field: temperature, displacement, displacement_magnitude, displacement_x, displacement_y, "
                 "displacement_z, von_mises_stress, stress_xx, stress_yy, stress_zz, stress_xy, stress_yz or stress_xz")
PROPERTY_WORDS = {"youngs_modulus": "Young's modulus", "poisson_ratio": "Poisson ratio",
                  "linear_expansion_coefficient": "Thermal expansion coefficient",
                  "thermal_conductivity": "Thermal conductivity"}
POISSON_WORDS = "Poisson ratio must be between −1 and 0.5."
#: the engine's free-support refusal: it names the component by its document key, or a separate body "of" it
_RIGID = re.compile(r"^Supports leave (?:(?P<key>[^ ,]+)|.+?, a separate body of (?P<of>[^ ,]+),) free to move or turn")
_MATERIAL_KEY = re.compile(r"^materials\.([^.]+)\.([a-z_]+)$")


def _words(code, path, message) -> str:
    """Studio's words of an engine refusal, keyed on its code and path; the engine's otherwise."""
    found = _MATERIAL_KEY.fullmatch(path or "")
    if found and code == "E-PROPERTY-MISSING" and found.group(2) in PROPERTY_WORDS:
        return f"{PROPERTY_WORDS[found.group(2)]} is missing for {found.group(1)}."
    if found and code == "E-DOMAIN" and found.group(2) == "poisson_ratio":
        return POISSON_WORDS
    if code == "E-CONTRACT" and re.fullmatch(r"physics\.[^.]+\.(supports|prescribed_displacement)", path or ""):
        return _shown_component(message)
    return message


def _shown_component(message: str) -> str:
    """The engine's free-support sentence with the component's document key replaced by the tree's name;
    the rest (how many motions are free, what to fix) is the engine's. Other words unchanged."""
    found = _RIGID.match(message or "")
    if not found:
        return message
    group = "key" if found.group("key") else "of"
    return message[:found.start(group)] + COMPONENT + message[found.end(group):]


def refusal_of(exc: DocumentError, words):
    """``(words, code, path)`` of an engine refusal, in ``words(code, path, message)``: its first error diagnostic,
    with how many more there are, or the refusal itself when it has none. A refusal of several errors otherwise says
    only that the document is refused."""
    errors = [d for d in getattr(exc, "diagnostics", None) or [] if getattr(d, "severity", None) == "error"]
    if errors:
        d, more = errors[0], len(errors) - 1
        text = words(d.code, d.path, d.message)
        if more:
            text = f"{text} ({more} more {'error' if more == 1 else 'errors'} in the document; the first is shown)"
        return text, d.code, d.path
    code, path = getattr(exc, "code", None), getattr(exc, "path", None)
    return words(code, path, getattr(exc, "message", None) or str(exc)), code, path


def _refusal(exc: DocumentError):
    """``(words, code, path)`` of an engine refusal: its first error diagnostic (and the count of the rest), or the
    refusal itself."""
    return refusal_of(exc, _words)


def read(doc: dict, refused) -> None:
    """Read a ``mechanics.thermoelastic3d`` document as Run does: the engine's reader, Studio's words for
    the four refusals above, the refusal's path."""
    try:
        Document.from_dict(copy.deepcopy(doc))
    except DocumentError as exc:
        words, code, path = _refusal(exc)
        raise refused(400, words, code=code, path=path) from exc


def check_on_mesh(doc: dict, mesh, refused) -> None:
    """The supports on a kept mesh (B1): the engine's ``check_thermoelastic3d_supports``; nothing is solved."""
    try:
        simcase.check_thermoelastic3d_supports(Document.from_dict(copy.deepcopy(doc)), mesh)
    except DocumentError as exc:
        words, code, path = _refusal(exc)
        raise refused(400, words, code=code, path=path) from exc


def studio_words(doc: dict, message: str) -> str:
    """A solve-time refusal (the run's error after the mesh step): the rigid-motion sentence names the
    tree's component; other words unchanged."""
    return _shown_component(message)


def _region_of_node(mesh, node: int) -> str:
    tets = np.flatnonzero(np.any(np.asarray(mesh.tets) == node, axis=1))
    return mesh.region_names[int(mesh.regions[tets[0]])]


def balance_values(result) -> dict:
    """No balance keys of its own before F3's heat keys (Joule's slot): the stress values come after them."""
    return {}


def extra_values(result, run) -> dict:
    """The approved stress values, merged after F3's heat values by ``heat3d_runs``, as JSON values."""
    mesh = result.mesh
    i = int(result.maximum_displacement_node)
    vm = np.asarray(result.von_mises_stress, dtype=np.float64)
    nodes, tets, regions = np.asarray(mesh.nodes), np.asarray(mesh.tets), np.asarray(mesh.regions)
    by_region = {}
    for j, name in enumerate(mesh.region_names):
        mine = np.flatnonzero(regions == j)
        if not len(mine):
            continue
        t = int(mine[int(np.argmax(vm[mine]))])
        by_region[name] = {"value": float(vm[t]), "unit": "Pa", "tetrahedron": t,
                           "position_m": nodes[tets[t]].mean(axis=0).tolist()}
    orthotropic = any(isinstance(m, dict) and "orthotropic" in m for m in (result.doc.data.get("materials") or {}).values())
    note = result.summary().get("von_mises_note") if orthotropic else None
    return {**({"von_mises_note": note} if note else {}),
            "maximum_displacement": {"value": float(result.maximum_displacement), "unit": "m", "node": i,
                                     "position_m": nodes[i].tolist(), "region": _region_of_node(mesh, i)},
            "maximum_von_mises_stress_by_region": by_region,
            "reaction_force_by_support": {k: {"value": [float(v) for v in f], "unit": "N"}
                                          for k, f in result.reaction_force_by_support().items()}}


def heat_summary(result) -> dict:
    """The engine summary whose ``heat_rate_imbalance`` and ``relative_conservation_residual`` F3 writes as
    ``balance_residual`` and ``relative_balance_residual``."""
    return result.summary()


def heat_of(result):
    """The heat solution (its ``generated_heat_rate`` is the run's heat source, F3's ``total_source``)."""
    return result.heat


def node_values(result, field: str) -> np.ndarray:
    if field == "temperature":
        return np.asarray(result.temperature, dtype=np.float64)
    u = np.asarray(result.displacement, dtype=np.float64)
    if field == "displacement":
        return u
    if field == "displacement_magnitude":
        return np.linalg.norm(u, axis=1)
    return np.ascontiguousarray(u[:, _AXES[field.rsplit("_", 1)[1]]])


def tet_values(result, field: str) -> np.ndarray:
    if field == "von_mises_stress":
        return np.asarray(result.von_mises_stress, dtype=np.float64)
    a, b = _PAIRS[field.rsplit("_", 1)[1]]
    return np.ascontiguousarray(np.asarray(result.stress, dtype=np.float64)[:, a, b])


def record_ranges(surface: dict) -> dict:
    """The ranges of the record's surface fields, in the shape of ``temperature_min`` / ``temperature_max``."""
    u = np.asarray(surface["displacement"], dtype=np.float64).reshape(-1, 3)
    vm = np.asarray(surface["von_mises_stress"], dtype=np.float64)
    return {"displacement_max": {"value": float(np.linalg.norm(u, axis=1).max(initial=0.0)), "unit": "m"},
            "von_mises_stress_min": {"value": float(vm.min(initial=np.inf)) if len(vm) else 0.0, "unit": "Pa"},
            "von_mises_stress_max": {"value": float(vm.max(initial=0.0)), "unit": "Pa"}}


def probe_values(result, mesh, found) -> dict:
    """The probe's values beside T: u (P1 in the tetrahedron), its magnitude, the tetrahedron's stress
    (six components) and von Mises stress."""
    t = found.tetrahedron
    corners = mesh.tets[t]
    u = found.barycentric @ np.asarray(result.displacement, dtype=np.float64)[corners]
    s = np.asarray(result.stress, dtype=np.float64)[t]
    return {"displacement": {"value": [float(v) for v in u], "unit": "m"},
            "displacement_magnitude": {"value": float(np.linalg.norm(u)), "unit": "m"},
            "stress": {"value": {c: float(s[a, b]) for c, (a, b) in _PAIRS.items()}, "unit": "Pa"},
            "von_mises_stress": {"value": float(np.asarray(result.von_mises_stress)[t]), "unit": "Pa"}}


def field_of(value) -> str:
    if value is None:
        return "temperature"
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
