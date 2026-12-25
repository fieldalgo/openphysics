# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D finite-strain plasticity run: what ``heat3d_runs`` adds for a ``mechanics.finite_strain_plasticity3d``
document.

The kind's answers module (``run_kinds.RunKind.answers``); the shared parts are ``nonlinear3d_runs``.

- Solving: ``simcase.solve_finite_strain_plasticity3d`` on a server thread; Cancel discards the result when the
  solve returns. A path that stops (``E-PATH-STOPPED`` with the converged part as ``error.partial``,
  ``PARTIAL = True``) ends the run as ``stopped``: its answers are those of the converged part, its values say
  ``complete: false`` and ``stopped``. A stop before the first converged factor carries no partial and is an
  ordinary error.
- Load steps: every field answer is of one converged load factor (``step``, the last when absent).
  ``displacement*``, ``equivalent_plastic_strain`` and ``volume_ratio`` (det F) are kept at every factor; the
  Cauchy stress (``von_mises_stress``, ``stress_*``), the first Piola-Kirchhoff stress, the deformation gradient
  and Cp^-1 at the last converged factor only.
- Values: the structure values (the stress is the Cauchy stress), the kind's summary (``complete``, ``stopped``,
  the element order, the mean dilatation, the curved cavities, the largest equivalent plastic strain, the smallest
  and largest volume ratio, the yielded tetrahedra, ``p1_locking``), one row per converged factor (``steps``),
  the force imbalance, ``table`` (the kind's ``force_displacement.csv`` rows) and ``warnings`` (``W-P1-LOCKING``
  as the kind raised it, acknowledged or not).
- Exports: ``force_displacement.csv``, the bytes ``simcase.run``'s ``save()`` writes.
"""

from __future__ import annotations

import numpy as np

from . import nonlinear3d_runs as common, stress3d_runs
from .contact_friction3d_runs import _studio
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.finite_strain_plasticity3d"
RECORD = "mechanics-finite-strain-plasticity3d-run-v1"
HEAT = False
STEPS = True
ERROR_PATH = True
#: a path that stops ends the run as ``stopped`` with the converged part (``heat3d_runs``)
PARTIAL = True
RATIO = "1"
#: the kind's table, written by its result's ``force_displacement_csv()`` (the bytes its ``save()`` writes)
FORCE_DISPLACEMENT_FILE = "force_displacement.csv"
_T = ("xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz")
_FULL = {c: ("xyz".index(c[0]), "xyz".index(c[1])) for c in _T}
#: the tensors kept at the last converged factor only, besides the Cauchy stress: field prefix -> (array, unit,
#: components)
TENSORS = {"first_piola_kirchhoff_stress": ("first_piola_kirchhoff_stress", "Pa", _FULL),
           "deformation_gradient": ("deformation_gradient", RATIO, _FULL),
           "inverse_plastic_right_cauchy_green": ("inverse_plastic_right_cauchy_green", RATIO, stress3d_runs._PAIRS)}
FIELDS = {**{k: v for k, v in stress3d_runs.FIELDS.items() if k != "temperature"},
          "equivalent_plastic_strain": ("triangles", RATIO, "equivalent_plastic_strain"),
          "volume_ratio": ("triangles", RATIO, "volume_ratio"),
          **{f"{name}_{c}": ("triangles", unit, f"{name}_{c}" + ("_Pa" if unit == "Pa" else ""))
             for name, (_a, unit, comps) in TENSORS.items() for c in comps}}
#: the fields kept at every converged load factor
STEPPED = ("displacement", "displacement_magnitude", "displacement_x", "displacement_y", "displacement_z",
           "equivalent_plastic_strain", "volume_ratio")
DEFAULT_FIELD = "equivalent_plastic_strain"
RECORD_FIELDS = ("displacement", "von_mises_stress", "equivalent_plastic_strain", "volume_ratio")
NO_CSV = stress3d_runs.NO_CSV
UNKNOWN_FIELD = ("field: displacement, displacement_magnitude, displacement_x, displacement_y, displacement_z, "
                 "von_mises_stress, stress_xx, stress_yy, stress_zz, stress_xy, stress_yz, stress_xz, "
                 "equivalent_plastic_strain, volume_ratio, first_piola_kirchhoff_stress_xx ... _zz, "
                 "deformation_gradient_xx ... _zz or inverse_plastic_right_cauchy_green_xx, _yy, _zz, _xy, _yz, _xz")
NO_TEMPERATURE = "a finite-strain plasticity run has no temperature"
EXPORTS = (FORCE_DISPLACEMENT_FILE,)
NO_SUCH_EXPORT = f"no such export: cut.csv, surface.csv, run.json or {FORCE_DISPLACEMENT_FILE}"
#: the kind's summary keys a run's values carry as they are
SUMMARY_KEYS = ("complete", "stopped", "element_order", "mean_dilatation", "curved_cavities",
                "hardening_taken_as_zero", "load_factors", "maximum_equivalent_plastic_strain",
                "maximum_equivalent_plastic_strain_tetrahedron", "maximum_equivalent_plastic_strain_region",
                "minimum_volume_ratio", "minimum_volume_ratio_tetrahedron", "maximum_volume_ratio",
                "yielded_tetrahedra", "p1_locking", "mean_dilatation_softness", "load_step_error")
WARNINGS = ("W-P1-LOCKING", "W-MEAN-DILATATION-SOFT", "W-LOAD-STEPS", "W-PLASTIC-BIFURCATION", "W-CURVED-VOLUME")

read = common.read
check_on_mesh = common.checker("check_finite_strain_plasticity3d")
studio_words = common.studio_words
at_step = common.at_step
check_field = common.stepped_check(STEPPED)
field_of = common.field_chooser(FIELDS, DEFAULT_FIELD, UNKNOWN_FIELD)


def stopped_line(result) -> list[str]:
    """``# stopped at load factor x of y`` for a stopped path's exports, else nothing."""
    stopped = getattr(result, "stopped", None)
    if stopped is None:
        return []
    return [f"# stopped at load factor {float(stopped[0])!r} of {float(stopped[1])!r} (the converged part)"]


def header_lines(view) -> list[str]:
    return common.step_lines(view) + stopped_line(view)


def warnings(result) -> list[dict]:
    """The kind's warnings of the run (``WARNINGS``), with the reason when ``accept`` acknowledges it."""
    return [{"code": d.code, "path": d.path, "message": d.message, "acknowledged": d.acknowledged}
            for d in result.doc.diagnostics if d.code in WARNINGS]


def table(result) -> dict:
    """The kind's force-displacement table: ``header`` and ``rows`` (one per converged load factor)."""
    rows = result.table()
    return {"header": list(rows[0]), "rows": [[float(v) for v in row] for row in rows[1:]]}


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.solid
    summary = result.summary()                    # the public result's own keys (simcase's, not re-derived here)
    reactions = np.asarray(s.reaction_force_history, dtype=np.float64)
    applied = np.asarray(s.applied_force, dtype=np.float64)
    steps = [{"step": k + 1, **_studio(step)} for k, step in enumerate(summary["steps"])]
    return {**base, **common.base_values(result, run),
            **{key: _studio(summary[key]) for key in SUMMARY_KEYS if key in summary},
            "steps": steps,
            "force_imbalance": common.vector((applied * float(s.load_factor[-1]) + reactions[-1]).sum(axis=0), "N"),
            "table": table(result),
            "warnings": warnings(result),
            "mesh": mesh}


def node_values(view, field: str) -> np.ndarray:
    return common.node_displacement(view, field)


def tet_values(view, field: str) -> np.ndarray:
    solid = view.solid
    stepped = isinstance(view, common.StepView)
    if field == "equivalent_plastic_strain":
        if stepped:
            return np.asarray(solid.equivalent_plastic_strain_history, dtype=np.float64)[view.step - 1]
        return np.asarray(solid.equivalent_plastic_strain, dtype=np.float64)
    if field == "volume_ratio":
        if stepped:
            return np.asarray(solid.jacobian_history, dtype=np.float64)[view.step - 1]
        return np.asarray(solid.jacobian, dtype=np.float64)
    for name, (array, _unit, comps) in TENSORS.items():
        if field.startswith(name + "_"):
            a, b = comps[field[len(name) + 1:]]
            return np.ascontiguousarray(np.asarray(getattr(solid, array), dtype=np.float64)[:, a, b])
    return stress3d_runs.tet_values(view, field)


def probe_values(view, mesh, found) -> dict:
    t = found.tetrahedron
    out = {**common.step_values(view), **common.probe_displacement(view, mesh, found),
           "equivalent_plastic_strain": common.scalar(tet_values(view, "equivalent_plastic_strain")[t], RATIO),
           "volume_ratio": common.scalar(tet_values(view, "volume_ratio")[t], RATIO)}
    if view.last:
        out.update(common.probe_stress(view, found))
    return out


def record_ranges(surface: dict) -> dict:
    return {**common.record_ranges_stress(surface),
            **common.ranges({"equivalent_plastic_strain": (surface["equivalent_plastic_strain"], RATIO),
                             "volume_ratio": (surface["volume_ratio"], RATIO)})}


def export(run, name: str, header) -> tuple[bytes, str, str]:
    """``force_displacement.csv``: the bytes ``simcase.run``'s ``save()`` writes, with no header of its own (the
    file is the kind's; the run's identity is in its name)."""
    return run.result.force_displacement_csv(), "text/csv", f"{run.id}-{FORCE_DISPLACEMENT_FILE}"
