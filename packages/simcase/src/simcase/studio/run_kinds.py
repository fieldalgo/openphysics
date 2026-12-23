# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The document kinds the Studio 3D run takes, in one table: each kind's record format, mesher and solver.

The run route (``heat3d_runs``; a ``child_solve`` kind's solve runs in ``heat3d_transient.child``),
the run part of ``/api/model3d/check`` (``model3d_api._run_part``, which reads documents as the run
route does) and the 3D mesh child (``mesh3d_jobs.child``) look a document's kind up here; nothing else in them names a kind's mesher or solver. A document whose one
physics entry is of a kind that is not in the table is refused in plain words before anything starts
(``E-CONTRACT``). A mesh-only document (no physics, as the Mesh route takes) meshes with the
``thermal.steady3d`` mesher, as it did before the table. ``mechanics.elasticity3d`` and
``mechanics.modes3d`` have no temperature: their answers modules say ``HEAT = False``; so do the nonlinear
solid kinds ``mechanics.contact3d``, ``mechanics.plasticity3d`` and ``mechanics.hyperelasticity3d`` (N1), the
last two of which answer one load step at a time (``STEPS = True``), as does ``mechanics.finite_strain_plasticity3d``,
whose path that stops ends the run as ``stopped`` with its converged part (``PARTIAL = True``). A ``mechanics.contact3d`` document with a
friction coefficient, or with ``sliding: "large"``, takes the row's ``variant`` (F1, ``FRICTION``):
``contact_friction3d_runs``, a load path, and the record ``mechanics-contact3d-friction-run-v1``. W1: the electromagnetic and acoustic kinds ``em.driven3d``,
``em.induction_heating3d``, ``acoustics.pressure3d`` and ``acoustics.modes3d`` mesh as ``thermal.steady3d`` and
solve with their public ``simcase.solve_*`` on the kept mesh; a driven port, a frequency or a mode is their menu
entry (``MODES = True``). 3D flow: ``flow.stokes3d`` and ``flow.navier_stokes3d`` (``simcase.solve_flow3d``) solve in
a spawn child that Cancel ends, with their own bound and estimate (``flow3d_runs``). M2: ``em.magnetostatics3d`` and ``em.eddy_current3d`` (``simcase.solve_magnetic3d``),
``piezoelectric.modes3d`` and ``piezoelectric.harmonic3d`` likewise; a piezoelectric mode or frequency is the menu
entry. R12: ``mechanics.topology3d`` (``simcase.solve_topology3d``) likewise, without a menu. X1:
``mechanics.explicit_dynamics3d`` (``simcase.solve_explicit_dynamics3d``) solves in a spawn child
that Cancel ends, after its cost and Studio's bound on it (``explicit3d_runs``); it answers one output time at a
time (``TIMES = True``). ``em.moving_conductor3d`` (``simcase.solve_moving_conductor3d``) solves in a spawn child
that Cancel ends, after Studio's bound on the kept mesh's edges (``moving_conductor3d_runs``).
``moisture.transient3d`` and ``mechanics.hygrothermal3d`` (``simcase.solve_moisture3d``): a stored time is the menu
entry, and the solve runs in a child, as the transient heat run's does. ``thermoelectric.steady3d``
and ``thermoelectric.transient3d`` (``simcase.solve_thermoelectric3d``) both solve in that child, and so
does ``mechanics.rotating_modes3d``, whose modes at one speed are the menu, and
``mechanics.prestressed_modes3d``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import simcase
from simcase import reader

from . import (acoustic_modes3d_runs, acoustics3d_runs, conjugate3d_runs, contact3d_runs, contact_friction3d_runs,
               driven3d_runs, eddy_current3d_runs, elasticity3d_runs, hexahedra3d_runs, homogenization3d_heat_runs, homogenization3d_runs, explicit3d_runs, finite_plasticity3d_runs,
               flow3d_runs,
               hygrothermal3d_runs,
               hyperelasticity3d_runs, induction3d_runs, joule3d_runs,
               magnetostatics3d_runs, modes3d_runs, moving_conductor3d_runs, moisture3d_runs, piezo_harmonic3d_runs, piezo_modes3d_runs,
               plasticity3d_runs,
               prestressed_modes3d_runs, rotating3d_runs, stress3d_runs, thermoelectric3d_runs, topology3d_runs)


@dataclass(frozen=True)
class RunKind:
    physics: str                #: the ``physics.<name>.type`` this row runs
    record: str                 #: the run record format (``GET /api/model3d/runs/<id>/record``)
    mesher: Callable            #: ``mesher(document, component)``: the mesh the kind solves on
    solver: Callable            #: ``solver(Document, mesh, verbose=False)``: the kind's solve on that mesh
    child_solve: bool = False   #: solve in a spawn child that Cancel ends (``heat3d_transient``), not a thread
    answers: object = None      #: a module with the kind's reading, values, fields and probe (J1: ``joule3d_runs``)
    variant: Callable | None = None   #: ``variant(document)``: another row for some documents of the kind, or None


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
    "mechanics.elasticity3d": RunKind("mechanics.elasticity3d", "mechanics-elasticity3d-run-v1",
                                      simcase.build_thermal3d_mesh, simcase.solve_elasticity3d,
                                      answers=elasticity3d_runs,
                                      variant=lambda doc: HEXAHEDRA["mechanics.elasticity3d"] if hexahedra3d_runs.wanted(doc) else None),
    "mechanics.modes3d": RunKind("mechanics.modes3d", "mechanics-modes3d-run-v1",
                                 simcase.build_thermal3d_mesh, simcase.solve_modes3d, answers=modes3d_runs,
                                 variant=lambda doc: HEXAHEDRA["mechanics.modes3d"] if hexahedra3d_runs.wanted(doc) else None),
    "mechanics.contact3d": RunKind("mechanics.contact3d", "mechanics-contact3d-run-v1",
                                   simcase.build_thermal3d_mesh, simcase.solve_contact3d, answers=contact3d_runs,
                                   variant=lambda doc: FRICTION if contact_friction3d_runs.load_path(doc) else None),
    "mechanics.plasticity3d": RunKind("mechanics.plasticity3d", "mechanics-plasticity3d-run-v1",
                                      simcase.build_thermal3d_mesh, simcase.solve_plasticity3d,
                                      answers=plasticity3d_runs),
    "mechanics.hyperelasticity3d": RunKind("mechanics.hyperelasticity3d", "mechanics-hyperelasticity3d-run-v1",
                                           simcase.build_thermal3d_mesh, simcase.solve_hyperelasticity3d,
                                           answers=hyperelasticity3d_runs),
    "mechanics.finite_strain_plasticity3d": RunKind("mechanics.finite_strain_plasticity3d",
                                                    finite_plasticity3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                                    simcase.solve_finite_strain_plasticity3d,
                                                    answers=finite_plasticity3d_runs),
    # W1: the electromagnetic and acoustic kinds
    "em.driven3d": RunKind("em.driven3d", driven3d_runs.RECORD, simcase.build_thermal3d_mesh,
                           simcase.solve_em_driven3d, answers=driven3d_runs),
    "em.induction_heating3d": RunKind("em.induction_heating3d", induction3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                      simcase.solve_induction_heating3d, answers=induction3d_runs),
    "acoustics.pressure3d": RunKind("acoustics.pressure3d", acoustics3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                    simcase.solve_acoustics3d, answers=acoustics3d_runs),
    "acoustics.modes3d": RunKind("acoustics.modes3d", acoustic_modes3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                 simcase.solve_acoustics3d, answers=acoustic_modes3d_runs),
    # M2: the magnetic and piezoelectric dynamic kinds
    "em.magnetostatics3d": RunKind("em.magnetostatics3d", magnetostatics3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                   simcase.solve_magnetic3d, answers=magnetostatics3d_runs),
    "em.eddy_current3d": RunKind("em.eddy_current3d", eddy_current3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                 simcase.solve_magnetic3d, answers=eddy_current3d_runs),
    "piezoelectric.modes3d": RunKind("piezoelectric.modes3d", piezo_modes3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                     simcase.solve_piezoelectric_modes3d, answers=piezo_modes3d_runs),
    "piezoelectric.harmonic3d": RunKind("piezoelectric.harmonic3d", piezo_harmonic3d_runs.RECORD,
                                        simcase.build_thermal3d_mesh, simcase.solve_piezoelectric_harmonic3d,
                                        answers=piezo_harmonic3d_runs),
    "mechanics.topology3d": RunKind("mechanics.topology3d", topology3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                    simcase.solve_topology3d, answers=topology3d_runs),
    # the conjugate heat kind: the flow, then the temperature, on the kept mesh
    "thermal.conjugate3d": RunKind("thermal.conjugate3d", conjugate3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                   simcase.solve_conjugate_heat3d, answers=conjugate3d_runs),
    # 3D steady flow: meshed as thermal.steady3d, solved by simcase.solve_flow3d in a spawn child that Cancel ends
    "flow.stokes3d": RunKind("flow.stokes3d", flow3d_runs.RECORDS["flow.stokes3d"], simcase.build_thermal3d_mesh,
                             simcase.solve_flow3d, child_solve=True, answers=flow3d_runs),
    "flow.navier_stokes3d": RunKind("flow.navier_stokes3d", flow3d_runs.RECORDS["flow.navier_stokes3d"],
                                    simcase.build_thermal3d_mesh, simcase.solve_flow3d, child_solve=True,
                                    answers=flow3d_runs),
    # steady moving conductors: in a spawn child that Cancel ends, after Studio's bound on the kept mesh's edges
    "em.moving_conductor3d": RunKind("em.moving_conductor3d", moving_conductor3d_runs.RECORD,
                                     simcase.build_moving_conductor3d_mesh, simcase.solve_moving_conductor3d,
                                     child_solve=True, answers=moving_conductor3d_runs),
    # X1: explicit dynamics, in a spawn child that Cancel ends, after its cost and Studio's bound on it
    "mechanics.explicit_dynamics3d": RunKind("mechanics.explicit_dynamics3d", explicit3d_runs.RECORD,
                                             simcase.build_thermal3d_mesh,
                                             simcase.solve_explicit_dynamics3d,
                                             child_solve=True, answers=explicit3d_runs),
    # the moisture kinds: a stored time is the menu entry; solved in a child that Cancel ends
    "moisture.transient3d": RunKind("moisture.transient3d", moisture3d_runs.RECORD, simcase.build_thermal3d_mesh,
                                    simcase.solve_moisture3d, child_solve=True, answers=moisture3d_runs),
    "mechanics.hygrothermal3d": RunKind("mechanics.hygrothermal3d", hygrothermal3d_runs.RECORD,
                                        simcase.build_thermal3d_mesh, simcase.solve_moisture3d, child_solve=True,
                                        answers=hygrothermal3d_runs),
    "mechanics.prestressed_modes3d": RunKind("mechanics.prestressed_modes3d", prestressed_modes3d_runs.RECORD,
                                             simcase.build_thermal3d_mesh, simcase.solve_prestressed_modes3d,
                                             child_solve=True, answers=prestressed_modes3d_runs),
    # a periodic cell: a unit load is the menu entry; solved in a child that Cancel ends
    "mechanics.homogenization3d": RunKind("mechanics.homogenization3d", homogenization3d_runs.RECORD,
                                          simcase.build_thermal3d_mesh, homogenization3d_runs.solve, child_solve=True,
                                          answers=homogenization3d_runs),
    "thermal.homogenization3d": RunKind("thermal.homogenization3d", homogenization3d_heat_runs.RECORD,
                                        simcase.build_thermal3d_mesh, homogenization3d_heat_runs.solve, child_solve=True,
                                        answers=homogenization3d_heat_runs),
    # the thermoelectric kinds: both solve in the child, so Cancel ends the solve
    **{kind: RunKind(kind, record, simcase.build_thermal3d_mesh, simcase.solve_thermoelectric3d, child_solve=True,
                     answers=thermoelectric3d_runs) for kind, record in thermoelectric3d_runs.RECORDS.items()},
    # a spinning component: a mode at mode_shape_speed is the menu entry; solved in a child that Cancel ends
    "mechanics.rotating_modes3d": RunKind("mechanics.rotating_modes3d", rotating3d_runs.RECORD,
                                          simcase.build_thermal3d_mesh, simcase.solve_rotating_modes3d, child_solve=True,
                                          answers=rotating3d_runs),
}
#: F1: a mechanics.contact3d document with a friction coefficient: a load path, its own answers and record format
FRICTION = RunKind("mechanics.contact3d", contact_friction3d_runs.RECORD, simcase.build_thermal3d_mesh,
                   simcase.solve_contact3d, answers=contact_friction3d_runs)
#: mesh.element_type "hexahedron": the mesh and the solve are ``hexahedra3d_runs``'s own (``solver(document, kept mesh)``)
HEXAHEDRA = {
    "mechanics.elasticity3d": RunKind("mechanics.elasticity3d", hexahedra3d_runs.STRUCTURE_RECORD, simcase.build_hexahedra3d,
                                      hexahedra3d_runs.solve, answers=hexahedra3d_runs.STRUCTURE),
    "mechanics.modes3d": RunKind("mechanics.modes3d", hexahedra3d_runs.MODES_RECORD, simcase.build_hexahedra3d,
                                 hexahedra3d_runs.solve, answers=hexahedra3d_runs.FREQUENCIES)}
#: the kind whose mesher meshes a document without a wired kind (the Mesh route takes mesh-only documents)
MESH_DEFAULT = "thermal.steady3d"
NOT_WIRED = "Studio's 3D run does not take {kind} documents yet; it takes {wired}."
NOT_A_NAME = ("Studio's 3D run takes a physics type written as a name in quotes; this entry's type is {shown}. "
              "It takes {wired}.")
NO_KIND = "Run takes {article} {kinds} document (one physics entry of type {types})"
#: the longest part of a non-string type the refusal shows, as JSON
SHOWN = 40


def kind_of(doc) -> str | None:
    """The type of the document's one physics entry, or None when it has no single dict entry."""
    physics = doc.get("physics") if isinstance(doc, dict) else None
    types = [p.get("type") for p in physics.values() if isinstance(p, dict)] if isinstance(physics, dict) else []
    return types[0] if len(types) == 1 else None


def for_document(doc) -> RunKind | None:
    """The table row of the document's kind (or the row's variant for this document, F1), or None when the kind is
    not wired."""
    kind = kind_of(doc)
    row = RUN_KINDS.get(kind) if isinstance(kind, str) else None
    if row is not None and row.variant is not None:
        row = row.variant(doc) or row
    return row


def not_wired(kind) -> str:
    """The refusal of a document whose one physics entry is of a kind not in the table; a type that is
    not a string is shown as JSON (cut to ``SHOWN`` characters), never as a Python repr."""
    wired = kinds_words(sorted(RUN_KINDS), "list")
    if not isinstance(kind, str):
        shown = reader.dumps(kind, ensure_ascii=False, allow_nan=False)
        return NOT_A_NAME.format(shown=shown if len(shown) <= SHOWN else shown[:SHOWN] + "…", wired=wired)
    return NOT_WIRED.format(kind=kind, wired=wired)


def kinds_words(names, form: str) -> str:
    """The table's kinds in words, the one place every refusal takes them from: ``form`` "list" gives
    "a", "a, b", "a, b, c"; "or" gives "a", "a or b", "a, b or c"."""
    names = list(names)
    if form == "list" or len(names) < 2:
        return ", ".join(names)
    return f"{', '.join(names[:-1])} or {names[-1]}"


def no_kind() -> str:
    """The refusal of a document with no single physics entry, naming the kinds in the table."""
    names = sorted(RUN_KINDS)
    kinds = kinds_words(names, "or")
    return NO_KIND.format(article="an" if kinds[:1] in "aeiou" else "a", kinds=kinds,
                          types=kinds_words((f"'{n}'" for n in names), "or"))


def mesher_for(doc) -> Callable:
    """The mesher of the document's kind; for a document without a wired kind, the default one."""
    row = for_document(doc)
    return (row or RUN_KINDS[MESH_DEFAULT]).mesher
