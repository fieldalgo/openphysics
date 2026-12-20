# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D large-deformation run (N1): what ``heat3d_runs`` adds for a ``mechanics.hyperelasticity3d``
document.

The kind's answers module (``run_kinds.RunKind.answers``); the shared parts are ``nonlinear3d_runs``.

- Solving: ``simcase.solve_hyperelasticity3d`` on a server thread; Cancel discards the result.
- Load steps: every field answer is of one converged load factor (``step``, the last when absent).
  ``displacement*`` is kept at every step; the stresses, the deformation gradient and what follows from
  it at load factor 1 only.
- Values: the structure values (the stress is the Cauchy stress), the strain energy, the smallest and
  largest volume ratio and stretch, the force imbalance and one row per converged load factor (its
  factor, Newton updates and strain energy).
- Fields: the structure fields, ``stretch`` (the largest principal stretch sqrt(λmax(FᵀF)), per
  tetrahedron) and ``volume_ratio`` (J = det F, per tetrahedron), both dimensionless. The record keeps
  ``displacement``, ``von_mises_stress`` and ``stretch`` at load factor 1.
"""

from __future__ import annotations

import numpy as np

from . import nonlinear3d_runs as common, stress3d_runs
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.hyperelasticity3d"
HEAT = False
STEPS = True
ERROR_PATH = True
RATIO = "1"
FIELDS = {**{k: v for k, v in stress3d_runs.FIELDS.items() if k != "temperature"},
          "stretch": ("triangles", RATIO, "stretch"),
          "volume_ratio": ("triangles", RATIO, "volume_ratio")}
STEPPED = ("displacement", "displacement_magnitude", "displacement_x", "displacement_y", "displacement_z")
DEFAULT_FIELD = "stretch"
RECORD_FIELDS = ("displacement", "von_mises_stress", "stretch")
NO_CSV = stress3d_runs.NO_CSV
UNKNOWN_FIELD = ("field: displacement, displacement_magnitude, displacement_x, displacement_y, displacement_z, "
                 "von_mises_stress, stress_xx, stress_yy, stress_zz, stress_xy, stress_yz, stress_xz, stretch or "
                 "volume_ratio")
NO_TEMPERATURE = "a large-deformation run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

read = common.read
check_on_mesh = common.checker("check_hyperelasticity3d")
studio_words = common.studio_words
at_step = common.at_step
check_field = common.stepped_check(STEPPED)
header_lines = common.step_lines
field_of = common.field_chooser(FIELDS, DEFAULT_FIELD, UNKNOWN_FIELD)


def stretch(result) -> np.ndarray:
    """The largest principal stretch of each tetrahedron: sqrt of the largest eigenvalue of C = FᵀF."""
    F = np.asarray(result.solid.deformation_gradient, dtype=np.float64)
    C = np.einsum("tki,tkj->tij", F, F)
    return np.sqrt(np.linalg.eigvalsh(C)[:, -1])


def values(result, run, base: dict, mesh: dict) -> dict:
    s = result.solid
    J = np.asarray(s.jacobian, dtype=np.float64)
    lam = stretch(result)
    energy = np.asarray(s.strain_energy_history, dtype=np.float64)
    steps = [{"step": k + 1, "load_factor": float(f), "newton_updates": max(len(s.residual_history[k]) - 1, 0),
              "strain_energy": common.scalar(energy[k], "J")}
             for k, f in enumerate(np.asarray(s.load_factor, dtype=np.float64))]
    applied = np.asarray(s.applied_force, dtype=np.float64)
    reaction = np.asarray(s.reaction_force, dtype=np.float64)
    return {**base, **common.base_values(result, run),
            "strain_energy": common.scalar(s.strain_energy, "J"),
            "minimum_volume_ratio": common.scalar(J.min(), RATIO), "maximum_volume_ratio": common.scalar(J.max(), RATIO),
            "minimum_stretch": common.scalar(lam.min(), RATIO), "maximum_stretch": common.scalar(lam.max(), RATIO),
            "steps": steps,
            "force_imbalance": common.vector((applied + reaction).sum(axis=0), "N"),
            **{k: v for k, v in result.summary().items() if k == "model"},   # F1: the document's model, when given
            "mesh": mesh}


def node_values(view, field: str) -> np.ndarray:
    return common.node_displacement(view, field)


def tet_values(view, field: str) -> np.ndarray:
    if field == "stretch":
        return stretch(view)
    if field == "volume_ratio":
        return np.asarray(view.solid.jacobian, dtype=np.float64)
    return stress3d_runs.tet_values(view, field)


def probe_values(view, mesh, found) -> dict:
    out = {**common.step_values(view), **common.probe_displacement(view, mesh, found)}
    if view.last:
        t = found.tetrahedron
        out.update(common.probe_stress(view, found))
        out["stretch"] = common.scalar(tet_values(view, "stretch")[t], RATIO)
        out["volume_ratio"] = common.scalar(tet_values(view, "volume_ratio")[t], RATIO)
    return out


def record_ranges(surface: dict) -> dict:
    return {**common.record_ranges_stress(surface), **common.ranges({"stretch": (surface["stretch"], RATIO)})}
