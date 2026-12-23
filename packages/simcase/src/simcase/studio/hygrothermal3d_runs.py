# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D swelling stress run: what ``heat3d_runs`` adds for a ``mechanics.hygrothermal3d`` document.

The kind's answers module, ``moisture3d_runs`` with the stresses at every stored time:

- Fields: the moisture run's, ``displacement_magnitude`` per node, ``von_mises_stress`` and the six global stress
  components per tetrahedron.
- Values: the moisture run's, the largest displacement and von Mises stress per menu entry, where and when the von
  Mises stress is largest, the reaction force per support at the last time and, with orthotropic materials, the
  engine's note that von Mises stress does not judge their failure.
- The record (``mechanics-hygrothermal3d-run-v1``) keeps the humidity and |u| per surface node and the concentration
  and the von Mises stress per surface triangle, at every menu entry; a stress component needs the server's run.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from . import heat3d_transient, moisture3d_runs as moisture, stress3d_runs, wave3d_common as w
from .moisture3d_runs import (EXPORTS, NO_CSV, NO_SUCH_EXPORT, at_mode, check_on_mesh, header_lines, read, reading_warnings,  # noqa: F401
                              size_refusal, studio_words, triangle_tetrahedra)

PHYSICS = "mechanics.hygrothermal3d"
RECORD = "mechanics-hygrothermal3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
COMPONENTS = tuple(stress3d_runs._PAIRS)
FIELDS = {"von_mises_stress": stress3d_runs.FIELDS["von_mises_stress"],
          "displacement_magnitude": stress3d_runs.FIELDS["displacement_magnitude"], **moisture.FIELDS,
          **{f"stress_{c}": stress3d_runs.FIELDS[f"stress_{c}"] for c in COMPONENTS}}
DEFAULT_FIELD = "von_mises_stress"
RECORD_FIELDS = ()
UNKNOWN_FIELD = ("field: von_mises_stress, displacement_magnitude, relative_humidity, moisture_concentration, stress_xx, "
                 "stress_yy, stress_zz, stress_xy, stress_yz or stress_xz")
NO_TEMPERATURE = "a swelling stress run solves no temperature"
ARRAYS = (*moisture.ARRAYS, "displacement", "von_mises_stress", "stress")


def write(out: Path, result) -> None:
    """The vertices' displacement and the six stress components (``COMPONENTS``) of every stored time."""
    arrays = {name: getattr(result, name) for name in ARRAYS}
    arrays["displacement"] = arrays["displacement"][:, :result.mesh.num_nodes]
    arrays["stress"] = np.stack([result.stress[:, :, i, j] for i, j in stress3d_runs._PAIRS.values()], axis=2)
    heat3d_transient.write_arrays(out, arrays, result.summary())


def held_from(workdir: str, mesh_arrays: dict, doc: dict, component: str):
    return moisture.read_files(workdir, mesh_arrays, doc, component, ARRAYS)


def node_values(view, name: str) -> np.ndarray:
    if name == "displacement_magnitude":
        return np.linalg.norm(view["displacement"], axis=1)
    return moisture.node_values(view, name)


def tet_values(view, name: str) -> np.ndarray:
    if name == "von_mises_stress":
        return view["von_mises_stress"]
    if name.startswith("stress_"):
        return np.ascontiguousarray(view["stress"][:, COMPONENTS.index(name[len("stress_"):])])
    return moisture.tet_values(view, name)


def probe_values(view, mesh, found) -> dict:
    t = found.tetrahedron
    u = found.barycentric @ view["displacement"][np.asarray(mesh.tets)[t]]
    return {**moisture.probe_values(view, mesh, found),
            "displacement": {"value": [float(v) for v in u], "unit": "m"},
            "displacement_magnitude": w.quantity(np.linalg.norm(u), "m"),
            "von_mises_stress": w.quantity(view["von_mises_stress"][t], "Pa"),
            "stress": {"value": {c: float(v) for c, v in zip(COMPONENTS, view["stress"][t])}, "unit": "Pa"}}


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.summary
    out = moisture.values(result, run, base, {})
    del out["mesh"]
    out["peak_von_mises_stress"] = s["peak_von_mises_stress"]
    out["reaction_force_by_support"] = {k: {"value": v["values"][-1], "unit": v["unit"]}
                                        for k, v in s["reaction_force_by_support"].items()}
    if "von_mises_note" in s:
        out["von_mises_note"] = s["von_mises_note"]
    return {**out, "mesh": mesh}


def record_menu(result, kept, tri_tets) -> tuple[dict, dict]:
    return moisture.record_fields(result, kept, tri_tets, ("displacement_magnitude", "relative_humidity"),
                                  ("von_mises_stress", "moisture_concentration"), node_values, tet_values, FIELDS)


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
