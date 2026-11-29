# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The document kinds the Studio 3D run takes, in one table: each kind's record format, mesher and solver.

The run route (``heat3d_runs``; a ``child_solve`` kind's solve runs in ``heat3d_transient.child``),
the run part of ``/api/model3d/check`` (``model3d_api._run_part``, which reads documents as the run
route does) and the 3D mesh child (``mesh3d_jobs.child``) look a document's kind up here; nothing else in them names a kind's mesher or solver. A document whose one
physics entry is of a kind that is not in the table is refused in plain words before anything starts
(``E-CONTRACT``). A mesh-only document (no physics, as the Mesh route takes) meshes with the
``thermal.steady3d`` mesher, as it did before the table.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import simcase

from . import joule3d_runs, stress3d_runs


@dataclass(frozen=True)
class RunKind:
    physics: str                #: the ``physics.<name>.type`` this row runs
    record: str                 #: the run record format (``GET /api/model3d/runs/<id>/record``)
    mesher: Callable            #: ``mesher(document, component)``: the mesh the kind solves on
    solver: Callable            #: ``solver(Document, mesh, verbose=False)``: the kind's solve on that mesh
    child_solve: bool = False   #: solve in a spawn child that Cancel ends (``heat3d_transient``), not a thread
    answers: object = None      #: a module with the kind's reading, values, fields and probe (J1: ``joule3d_runs``)


#: the kinds the Studio 3D run takes
RUN_KINDS: dict[str, RunKind] = {
    "thermal.steady3d": RunKind("thermal.steady3d", "thermal-steady3d-run-v1",
                                simcase.build_thermal3d_mesh, simcase.solve_thermal3d),
    "thermal.transient3d": RunKind("thermal.transient3d", "thermal-transient3d-run-v1",
                                   simcase.build_thermal3d_mesh, simcase.solve_transient_thermal3d,
                                   child_solve=True),
    "joule.steady3d": RunKind("joule.steady3d", "joule-steady3d-run-v1",
                              simcase.build_joule3d_mesh, simcase.solve_joule3d, answers=joule3d_runs),
    "mechanics.thermoelastic3d": RunKind("mechanics.thermoelastic3d", "mechanics-thermoelastic3d-run-v1",
                                         simcase.build_thermal3d_mesh, simcase.solve_thermoelastic3d,
                                         answers=stress3d_runs),
}
#: the kind whose mesher meshes a document without a wired kind (the Mesh route takes mesh-only documents)
MESH_DEFAULT = "thermal.steady3d"
NOT_WIRED = "Studio's 3D run does not take {kind} documents yet; it takes {wired}."


def kind_of(doc) -> str | None:
    """The type of the document's one physics entry, or None when it has no single dict entry."""
    physics = doc.get("physics") if isinstance(doc, dict) else None
    types = [p.get("type") for p in physics.values() if isinstance(p, dict)] if isinstance(physics, dict) else []
    return types[0] if len(types) == 1 else None


def for_document(doc) -> RunKind | None:
    """The table row of the document's kind, or None when the kind is not wired."""
    kind = kind_of(doc)
    return RUN_KINDS.get(kind) if isinstance(kind, str) else None


def not_wired(kind) -> str:
    """The refusal of a document whose one physics entry is of a kind not in the table."""
    return NOT_WIRED.format(kind=kind, wired=", ".join(sorted(RUN_KINDS)))


def mesher_for(doc) -> Callable:
    """The mesher of the document's kind; for a document without a wired kind, the default one."""
    row = for_document(doc)
    return (row or RUN_KINDS[MESH_DEFAULT]).mesher
