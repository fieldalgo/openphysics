# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The document kinds the Studio 3D run takes, in one table: each kind's record format, mesher and solver.

The run route (``heat3d_runs``), the run part of ``/api/model3d/check`` (``model3d_api._run_part``,
which reads documents as the run route does) and the 3D mesh child (``mesh3d_jobs.child``) look a
document's kind up here; nothing else in them names a kind's mesher or solver. A document whose one
physics entry is of a kind that is not in the table is refused in plain words before anything starts
(``E-CONTRACT``). A mesh-only document (no physics, as the Mesh route takes) meshes with the
``thermal.steady3d`` mesher, as it did before the table.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import simcase
from simcase import reader


@dataclass(frozen=True)
class RunKind:
    physics: str                #: the ``physics.<name>.type`` this row runs
    record: str                 #: the run record format (``GET /api/model3d/runs/<id>/record``)
    mesher: Callable            #: ``mesher(document, component)``: the mesh the kind solves on
    solver: Callable            #: ``solver(Document, mesh, verbose=False)``: the kind's solve on that mesh


#: the kinds the Studio 3D run takes; T1 adds thermal.transient3d
RUN_KINDS: dict[str, RunKind] = {
    "thermal.steady3d": RunKind("thermal.steady3d", "thermal-steady3d-run-v1",
                                simcase.build_thermal3d_mesh, simcase.solve_thermal3d),
}
#: the kind whose mesher meshes a document without a wired kind (the Mesh route takes mesh-only documents)
MESH_DEFAULT = "thermal.steady3d"
NOT_WIRED = "Studio's 3D run does not take {kind} documents yet; it takes {wired}."
NOT_A_NAME = ("Studio's 3D run takes a physics type written as a name in quotes; this entry's type is {shown}. "
              "It takes {wired}.")
NO_KIND = "Run takes a {kinds} document (one physics entry of type {types})"
#: the longest part of a non-string type the refusal shows, as JSON
SHOWN = 40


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
    """The refusal of a document whose one physics entry is of a kind not in the table; a type that is
    not a string is shown as JSON (cut to ``SHOWN`` characters), never as a Python repr."""
    wired = ", ".join(sorted(RUN_KINDS))
    if not isinstance(kind, str):
        shown = reader.dumps(kind, ensure_ascii=False, allow_nan=False)
        return NOT_A_NAME.format(shown=shown if len(shown) <= SHOWN else shown[:SHOWN] + "…", wired=wired)
    return NOT_WIRED.format(kind=kind, wired=wired)


def no_kind() -> str:
    """The refusal of a document with no single physics entry, naming the kinds in the table."""
    names = sorted(RUN_KINDS)
    return NO_KIND.format(kinds=" or ".join(names), types=" or ".join(f"'{name}'" for name in names))


def mesher_for(doc) -> Callable:
    """The mesher of the document's kind; for a document without a wired kind, the default one."""
    row = for_document(doc)
    return (row or RUN_KINDS[MESH_DEFAULT]).mesher
