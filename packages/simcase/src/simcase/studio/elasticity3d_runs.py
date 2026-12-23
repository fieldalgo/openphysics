# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D structure run (E1): what ``heat3d_runs`` adds for a ``mechanics.elasticity3d`` document.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``): the
run's values, its default field, the surface, cut, probe and CSV answers and the record's surface come
from here. Everything else is the thermal stress run's (``stress3d_runs``), on the same result interface
(``displacement``, ``stress``, ``von_mises_stress``, ``reaction_force_by_support``):

- Reading (``read``): the engine's reader, with the thermal stress run's words for a missing Young's
  modulus or Poisson ratio and a Poisson ratio outside (-1, 0.5); any other refusal in the engine's
  words, with its path.
- Supports: ``check_on_mesh`` runs the engine's public ``check_elasticity3d`` on a kept mesh (supports
  that leave a body free to move or turn, the load rules, the size bound); the rigid-motion sentence
  names "Component 1".
- Solving: ``simcase.solve_elasticity3d`` on a server thread; Cancel discards the result.
- Values: the run, component and document digest, the stress values of the thermal stress run (largest
  displacement, largest von Mises stress per region, reaction force per support), the strain energy and
  the force imbalance, and the mesh.
- Fields: ``displacement`` (the vector), ``displacement_magnitude`` (the default), ``displacement_x``/
  ``_y``/``_z`` per node; ``von_mises_stress`` and the six stress components per tetrahedron. The record
  keeps ``displacement`` (surface nodes x 3) and ``von_mises_stress`` (per surface triangle) with their
  ranges.
"""

from __future__ import annotations

import copy

import numpy as np

import simcase
from simcase import Document, DocumentError

from . import stress3d_runs
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.elasticity3d"
HEAT = False
#: field -> (where it lives, unit, CSV column): the thermal stress run's fields without the temperature
FIELDS = {k: v for k, v in stress3d_runs.FIELDS.items() if k != "temperature"}
DEFAULT_FIELD = "displacement_magnitude"
RECORD_FIELDS = stress3d_runs.RECORD_FIELDS
NO_CSV = stress3d_runs.NO_CSV
UNKNOWN_FIELD = ("field: displacement, displacement_magnitude, displacement_x, displacement_y, displacement_z, "
                 "von_mises_stress, stress_xx, stress_yy, stress_zz, stress_xy, stress_yz or stress_xz")
NO_TEMPERATURE = "a structure run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"

node_values = stress3d_runs.node_values
tet_values = stress3d_runs.tet_values
record_ranges = stress3d_runs.record_ranges
probe_values = stress3d_runs.probe_values
studio_words = stress3d_runs.studio_words


def refuse_connections(doc: dict, refused) -> None:
    """The 3D model draws no bolts, links or springs, and its values would leave out what they carry."""
    for name, entry in (doc.get("physics") or {}).items():
        for key in ("bolts", "connections"):
            if isinstance(entry, dict) and entry.get(key):
                raise refused(400, f"The 3D model does not run a document with {key} yet. Run it with simcase run.",
                              code="E-CONTRACT", path=f"physics.{name}.{key}")


def read(doc: dict, refused) -> None:
    """Read a ``mechanics.elasticity3d`` document as Run does: the engine's reader, Studio's words."""
    stress3d_runs.read(doc, refused)
    refuse_connections(doc, refused)


def check_on_mesh(doc: dict, mesh, refused) -> None:
    """The supports and loads on a kept mesh: the engine's ``check_elasticity3d``; nothing is solved."""
    try:
        simcase.check_elasticity3d(Document.from_dict(copy.deepcopy(doc)), mesh)
    except DocumentError as exc:
        words, code, path = stress3d_runs._refusal(exc)
        raise refused(400, words, code=code, path=path) from exc


def values(result, run, base: dict, mesh: dict) -> dict:
    """The run's values: ``base`` (run, component, document digest), the stress values, the strain energy,
    the force imbalance, then ``mesh``; as JSON values."""
    applied = np.asarray(result.solid.applied_force, dtype=np.float64)
    reaction = np.asarray(result.reaction_force, dtype=np.float64)
    return {**base, **stress3d_runs.extra_values(result, run),
            "strain_energy": {"value": float(result.strain_energy), "unit": "J"},
            "force_imbalance": {"value": [float(v) for v in (applied + reaction).sum(axis=0)], "unit": "N"},
            "mesh": mesh}


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
