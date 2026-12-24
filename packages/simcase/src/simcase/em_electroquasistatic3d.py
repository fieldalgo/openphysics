# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.transient_electroquasistatic3d`` and ``em.electroquasistatic3d``: conduction and polarization together on a ``3d``
component, in time or at given frequencies.

The documents of ``em_electroquasistatic2d`` on the meshes and conductors of ``em.electrostatics3d``, solved with
``galerkin.electroquasistatic3d`` on linear (P1) tetrahedra. The physics entry, the materials, the warnings and the results
are those of the 2D types; every integrated value is a total. A conductor is the exterior faces a name selects, the wall of a
void feature included. At most ``MAXIMUM_NODES`` nodes, checked on the mesh before the solve.
See docs/packages/simcase/em_electroquasistatic3d.md.
"""

from __future__ import annotations

import time as clock
from dataclasses import dataclass

import numpy as np

from . import em_axisymmetric as common
from . import em_electroquasistatic2d as eqs
from . import em_electrostatics3d as electrostatics
from . import em_transient_eddy2d as drives
from . import em_harmonic as harmonic
from . import mechanics3d as m3
from . import results_common
from . import thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TRANSIENT = "em.transient_electroquasistatic3d"
HARMONIC = "em.electroquasistatic3d"
RESULT_FORMATS = {TRANSIENT: "em.transient_electroquasistatic3d-result-v1", HARMONIC: "em.electroquasistatic3d-result-v1"}
FIELD_LAYOUTS = {TRANSIENT: "em-transient-electroquasistatic3d-p1-v1", HARMONIC: "em-electroquasistatic3d-p1-v1"}
KEY = eqs.KEY
#: the most mesh nodes a document solves: the engine's largest validated mesh has 71,771
MAXIMUM_NODES = 75_000
_refuse = eqs._refuse


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", "the 3D electroquasistatic types take a version 1 geometry block with exactly one component, of "
                            "dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", "the 3D electroquasistatic types take a 3d component")
    return None


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{TRANSIENT} and {HARMONIC} read format 0.3 documents only ("openphysics": "0.3")', "openphysics",
                "E-FORMAT")
    _name, p, path = common.entry(doc)
    kind = p["type"]
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'mesh.element_size: required by {kind} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, kind=kind)
    materials = doc.si.get("materials") or {}
    for region, mname in plan.regions.items():
        if mname != common.VACUUM and (mname is None or mname not in materials):
            _refuse(f"materials.{mname}: region {region!r} names material {mname!r}, which is not \"{common.VACUUM}\" or a "
                    "name of materials", f"materials.{mname}", "E-MATERIAL-UNKNOWN")
    eqs._check_materials(doc, plan.regions.values(), kind)
    if not p.get(KEY):
        _refuse(f"{path}.{KEY}: name at least one boundary held at a potential (a grounded electrode is 0 V)",
                f"{path}.{KEY}", "E-KEY-MISSING")
    for boundary, spec in p[KEY].items():
        at = f"{path}.{KEY}.{boundary}"
        m3._check_name(plan, doc.component, boundary, at, "A conductor")
        (drives._check_drive if eqs.in_time(kind) else harmonic.check_phasor)(spec, at)
    eqs._check_run(doc, p, path)


def solver_arguments(doc, mesh, built):
    """``(arguments of the galerkin call, corner nodes taken, {name: faces})``: a harmonic document's without its
    frequency."""
    _name, p, _path = common.entry(doc)
    conductors, taken, faces = electrostatics.conductor_nodes(doc, mesh, built, eqs._signal(p["type"]))
    return ({**eqs._tables(doc, t3._region_materials(doc, mesh), p["type"]), "conductors": conductors, **eqs._steps(doc, p)},
            taken, faces)


def _edges(faces) -> dict:
    """``{name: its mesh edges}``: two conductors meet along an edge; a common corner alone leaves the charge finite."""
    out = {}
    for tag, f in faces.items():
        f = np.sort(np.asarray(f, dtype=np.int64).reshape(-1, 3), axis=1)
        out[tag] = set(map(tuple, np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [0, 2]]]).tolist()))
    return out


def run(doc, verbose=True):
    from galerkin import electroquasistatic3d as engine
    from .geometry_document import GeometryError
    doc.validate()
    _name, p, path = common.entry(doc)
    kind, start = p["type"], clock.perf_counter()
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    nodes = int(mesh.num_nodes)
    if nodes > MAXIMUM_NODES:
        _refuse(f"mesh.element_size: {nodes:,} nodes; the limit of {kind} is {MAXIMUM_NODES:,}. Use a larger "
                "mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")
    kwargs, taken, faces = solver_arguments(doc, mesh, built)
    electrostatics._insulated(doc, mesh, faces, "no current crosses them")
    eqs._size_guard(doc, p, path, nodes, int(mesh.num_tets), 3)
    solve, args = (eqs._solve_transient, (engine.solve_transient_electroquasistatic_3d,
                                          TransientElectroquasistatic3DRunResult)) if eqs.in_time(kind) else \
        (eqs._solve_harmonic, (engine.solve_harmonic_electroquasistatic_3d, engine.admittance_matrix_3d,
                               HarmonicElectroquasistatic3DRunResult))
    meshed = clock.perf_counter()
    result = solve(doc, mesh, t3._region_materials(doc, mesh), kwargs, taken, _edges(faces), *args)
    result.timings, result.route = {"mesh": meshed - start, "solve": clock.perf_counter() - meshed}, route
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


class _Solid:
    """What a 3D result has in place of the 2D one's: tetrahedra, totals, tagged faces and the mesh route."""

    CELL = ("tetrahedron", "tetrahedra")
    #: higher than in 2D, where the estimate is closer to the error
    FIELD_LIMIT = 0.03
    route = None

    @property
    def totals(self) -> bool:
        return True

    @property
    def cells(self) -> np.ndarray:
        """(M, 4) the corners of the tetrahedra."""
        return np.asarray(self.mesh.tets)

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.kind]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.kind]

    def _measure(self) -> np.ndarray:
        """(M,) the volumes of the tetrahedra."""
        return np.asarray(self.mesh.volumes(), dtype=float)

    def _boundary_tags(self) -> list:
        return sorted(self.mesh.tagged_faces)

    def _head(self) -> dict:
        return {**super()._head(), "mesh_route": self.route}


@dataclass
class TransientElectroquasistatic3DRunResult(_Solid, eqs.TransientElectroquasistatic2DRunResult):
    """An em.transient_electroquasistatic3d result in SI, totals; index 0 is the state just after the potentials act."""
    kind = TRANSIENT


@dataclass
class HarmonicElectroquasistatic3DRunResult(_Solid, eqs.HarmonicElectroquasistatic2DRunResult):
    """An em.electroquasistatic3d result in SI, totals: complex peak phasors under exp(-i omega t), the frequency first."""
    kind = HARMONIC
    INDUCTANCE = ("the inductance of the currents in its conducting parts, which is left out, may make a reactance of up "
                  "to about {:.2g} % of the impedance between the conductors (judged from their size across the current)")

    def inductive_part(self):
        """As in 2D, but estimated: each body of joined conducting regions counts ``omega mu0 |kappa| D^2 / 3`` of its complex
        power, with D its bounding box's longest side across the current. That is exact to first order for a layer between
        electrodes fed at one end; for a loop it is too large."""
        from scipy.constants import epsilon_0, mu_0
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import connected_components
        x, nodes, regions = self.node_coordinates, self._region_nodes(), np.asarray(self.mesh.regions)
        names = self.mesh.region_names
        sigma = np.array([self.solver_arguments["electrical_conductivity"][r] for r in names])
        eps = np.array([complex(self.solver_arguments["relative_permittivity"][r]) for r in names]) * epsilon_0
        volumes, mu = self._measure(), np.array([self.relative_permeability.get(r, 1.0) for r in names]) * mu_0

        def power(solved, frequency):
            omega = 2.0 * np.pi * frequency
            conducting = np.flatnonzero(sigma + omega * eps.imag > omega * eps.real)
            if not len(conducting):
                return 0.0
            member = csr_matrix((np.ones(sum(len(nodes[i]) for i in conducting)),
                                 (np.concatenate([np.full(len(nodes[i]), j) for j, i in enumerate(conducting)]),
                                  np.concatenate([nodes[i] for i in conducting]))), (len(conducting), len(x)))
            bodies, label = connected_components(member @ member.T, directed=False)
            kappa, total = np.abs(sigma - 1j * omega * eps), 0.0
            square = np.abs(np.asarray(solved.electric_field)) ** 2 * volumes[:, None]
            for body in range(bodies):
                mine = conducting[label == body]
                sides = np.ptp(x[np.unique(np.concatenate([nodes[i] for i in mine]))], axis=0)
                across = np.array([max(np.delete(sides, d)) for d in range(3)])
                for i in mine:
                    total += omega * mu[i] * kappa[i] ** 2 / 6.0 * float(square[regions == i].sum(axis=0) @ across ** 2)
            return total
        return power


def _kind(name, precedence, result):
    return register(PhysicsKind(
        name=name, types=frozenset({name}), precedence=precedence,
        validate=validate, run=run, summary=eqs.summary_text, result_types=(result,), fresh_output=True,
        stage_refusal="{stage} is not a stage of " + name + "; use run(document)",
        slots=eqs._slots(name), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))


#: the kinds this module registers; the built-in provider openphysics-fem reads them here
KIND = _kind(TRANSIENT, 110, TransientElectroquasistatic3DRunResult)
KINDS = (KIND, _kind(HARMONIC, 111, HarmonicElectroquasistatic3DRunResult))
