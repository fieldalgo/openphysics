# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D plasticity run (N1): what ``heat3d_runs`` adds for a ``mechanics.plasticity3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``); the shared parts are ``nonlinear3d_runs``.

- Solving: ``simcase.solve_plasticity3d`` on a server thread; Cancel discards the result. A path past
  the limit load ends in the engine's refusal, with its path (``physics.<name>.load_factors``).
- Load steps: every field answer is of one converged load factor (``step``, the last when absent).
  ``displacement*`` and ``equivalent_plastic_strain`` are kept at every step; the stress and the plastic
  strain at the end of the path only.
- Values: the structure values, the largest equivalent plastic strain, the yielded tetrahedra, the
  hardening moduli taken as 0, the force imbalance and one row per converged load factor (its factor,
  Newton updates, largest equivalent plastic strain and reaction force per support).
- Fields: the structure fields, ``equivalent_plastic_strain`` (dimensionless, per tetrahedron) and
  ``plastic_strain_xx`` ... ``_xz`` (per tetrahedron). The record keeps ``displacement``,
  ``von_mises_stress`` and ``equivalent_plastic_strain`` at the end of the path.
- The Chaboche and Drucker-Prager models and ``load_cases`` are refused by name (``read``).
"""

from __future__ import annotations

import numpy as np

from . import nonlinear3d_runs as common, stress3d_runs
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.plasticity3d"
HEAT = False
STEPS = True
ERROR_PATH = True
STRAIN = "1"
FIELDS = {**{k: v for k, v in stress3d_runs.FIELDS.items() if k != "temperature"},
          "equivalent_plastic_strain": ("triangles", STRAIN, "equivalent_plastic_strain"),
          **{f"plastic_strain_{c}": ("triangles", STRAIN, f"plastic_strain_{c}") for c in stress3d_runs._PAIRS}}
#: the fields kept at every converged load factor
STEPPED = ("displacement", "displacement_magnitude", "displacement_x", "displacement_y", "displacement_z",
           "equivalent_plastic_strain")
DEFAULT_FIELD = "equivalent_plastic_strain"
RECORD_FIELDS = ("displacement", "von_mises_stress", "equivalent_plastic_strain")
NO_CSV = stress3d_runs.NO_CSV
UNKNOWN_FIELD = ("field: displacement, displacement_magnitude, displacement_x, displacement_y, displacement_z, "
                 "von_mises_stress, stress_xx, stress_yy, stress_zz, stress_xy, stress_yz, stress_xz, "
                 "equivalent_plastic_strain or plastic_strain_xx, _yy, _zz, _xy, _yz, _xz")
NO_TEMPERATURE = "a plasticity run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

#: the keys of a document Studio has no form and no payload for yet
NOT_WIRED = "Studio runs J2 plasticity along one load path; run the document with simcase.run or `simcase run`"


def read(doc: dict, refused) -> None:
    """``nonlinear3d_runs.read``, then the refusal of another model and of load cases, by name."""
    common.read(doc, refused)
    (name, entry), = doc["physics"].items()
    if entry.get("load_cases") is not None:
        raise refused(400, f"physics.{name}.load_cases: {NOT_WIRED}", code="E-CONTRACT", path=f"physics.{name}.load_cases")
    if entry.get("model") is not None and entry["model"]["type"] != "j2":
        raise refused(400, f"physics.{name}.model: {NOT_WIRED}", code="E-CONTRACT", path=f"physics.{name}.model")


check_on_mesh = common.checker("check_plasticity3d")
studio_words = common.studio_words
at_step = common.at_step
check_field = common.stepped_check(STEPPED)
header_lines = common.step_lines
field_of = common.field_chooser(FIELDS, DEFAULT_FIELD, UNKNOWN_FIELD)


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.solid
    ep = np.asarray(s.equivalent_plastic_strain, dtype=np.float64)
    history = np.asarray(s.equivalent_plastic_strain_history, dtype=np.float64)
    reactions = np.asarray(s.reaction_force_history, dtype=np.float64)
    steps = []
    for k, factor in enumerate(np.asarray(s.load_factor, dtype=np.float64)):
        steps.append({"step": k + 1, "load_factor": float(factor),
                      "newton_updates": max(len(s.residual_history[k]) - 1, 0),
                      "maximum_equivalent_plastic_strain": common.scalar(history[k].max(initial=0.0), STRAIN),
                      "reaction_force_by_support": {key: common.vector(f, "N")
                                                    for key, f in result._by_name(reactions[k]).items()}})
    applied = np.asarray(s.applied_force, dtype=np.float64)
    summary = result.summary()                    # the public result's own keys (simcase's, not re-derived here)
    return {**base, **common.base_values(result, run),
            "maximum_equivalent_plastic_strain": common.scalar(ep.max(initial=0.0), STRAIN),
            "yielded_tetrahedra": int(np.count_nonzero(ep > 0)),
            "hardening_taken_as_zero": summary["hardening_taken_as_zero"],
            "load_factors": [float(f) for f in summary["load_factors"]],
            "steps": steps,
            "force_imbalance": common.vector((applied * float(s.load_factor[-1]) + reactions[-1]).sum(axis=0), "N"),
            "mesh": mesh}


def node_values(view, field: str) -> np.ndarray:
    return common.node_displacement(view, field)


def tet_values(view, field: str) -> np.ndarray:
    if field == "equivalent_plastic_strain":
        if isinstance(view, common.StepView):
            return np.asarray(view.solid.equivalent_plastic_strain_history, dtype=np.float64)[view.step - 1]
        return np.asarray(view.solid.equivalent_plastic_strain, dtype=np.float64)
    if field.startswith("plastic_strain_"):
        a, b = stress3d_runs._PAIRS[field.rsplit("_", 1)[1]]
        return np.ascontiguousarray(np.asarray(view.solid.plastic_strain, dtype=np.float64)[:, a, b])
    return stress3d_runs.tet_values(view, field)


def probe_values(view, mesh, found) -> dict:
    out = {**common.step_values(view), **common.probe_displacement(view, mesh, found),
           "equivalent_plastic_strain": common.scalar(tet_values(view, "equivalent_plastic_strain")[found.tetrahedron],
                                                      STRAIN)}
    if view.last:
        out.update(common.probe_stress(view, found))
    return out


def record_ranges(surface: dict) -> dict:
    return {**common.record_ranges_stress(surface),
            **common.ranges({"equivalent_plastic_strain": (surface["equivalent_plastic_strain"], STRAIN)})}
