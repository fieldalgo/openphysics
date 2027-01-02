# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.electrostatics3d``: the electrostatic potential of conductors held at fixed potentials in linear
dielectrics on a ``3d`` component, and optionally their Maxwell capacitance matrix.

A format 0.3 document with one version 1 component of dimension ``3d``, meshed on the routes of
``thermal.steady3d`` (``meshine.extrude`` for a lone slab ``layers`` feature, meshloom otherwise: boxes,
prisms, cylinders and spheres), is solved with ``galerkin.electrostatics3d.solve_electrostatics_3d`` on
linear (P1) tetrahedra: ``-div(eps0 eps_r grad V) = 0``.

Materials are local records or ``"physmat:vacuum"`` and give a real ``relative_permittivity`` (> 0, default
1), per region. The physics entry gives ``prescribed_electric_potential``: ``{boundary: volts}``, at least
one. Each name is one conductor: the nodes of the exterior faces it selects (a domain side or tag, a feature
id or a part name on the meshloom routes). A void feature is a hole; its wall, named by the feature id, is a
solid conductor. Every exterior face no name holds is insulated (zero normal D), reported per mesh tag as
``I-DEFAULT-BOUNDARY``. A node two names hold takes the potential of the name written first; the later
conductor leaves it out (``corner_nodes_taken_from``), and ``W-POTENTIAL-JUMP`` warns where the two potentials differ.

``capacitance_matrix: {"ground": [name, ...]}`` asks for ``galerkin.electrostatics3d.capacitance_matrix_3d``
on the same node sets: the ground names are names of ``prescribed_electric_potential`` and form the 0 V
reference; the matrix conductors are the other names, in the order written.

Not taken here (galerkin-only, refused by name): free charge, element_order, an open boundary or a
half-space plane, a reference potential. Interior surfaces (zero-thickness sheets) are not taken as
conductors. See docs/packages/simcase/em_electrostatics3d.md.
"""

from __future__ import annotations

import time

import numpy as np

from . import em_axisymmetric as common
from . import mechanics3d as m3
from . import results_common
from . import thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TYPE = "em.electrostatics3d"
RESULT_FORMAT = "em.electrostatics3d-result-v1"
FIELD_LAYOUT = "em-electrostatics3d-p1-node-tet-regions-v1"
KEY = "prescribed_electric_potential"
MATRIX = "capacitance_matrix"
#: the most mesh nodes a document solves: every solve factors the scalar stiffness (SuperLU); the engine's
#: largest validated mesh has 72,258 nodes (1.89 GiB peak)
MAXIMUM_NODES = 100_000
#: ``solver`` of a document; absent: the direct solve
SOLVERS = ("direct", "amg-pcg")
#: the most mesh nodes with ``"solver": "amg-pcg"``, which factors nothing: 1,347,921 nodes took 6.6 GiB. Above
#: MAXIMUM_NODES an iteration that is not accepted is refused instead of factored
MAXIMUM_ITERATED_NODES = 1_500_000
#: keys of galerkin's solvers that a document does not take, with the reason
_REFUSED = {
    "free_charge_density": "free charge is not taken in documents (conductors in charge-free dielectrics only); "
                           "use galerkin.electrostatics3d.solve_electrostatics_3d",
    "element_order": f"{TYPE} solves on linear (P1) tetrahedra only",
    "open_boundary": "an open boundary is not taken in documents; bound the domain with conductors or insulated "
                     "sides, or use galerkin.electrostatics3d_open",
    "plane": "a half-space plane is not taken in documents; use galerkin.electrostatics3d_open",
    "reference_electric_potential": "a reference potential is not taken; every body needs a conductor at a "
                                    "prescribed potential",
    "relative_permittivity": f"{TYPE} takes relative_permittivity from materials.<m>",
}
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "electric_potential": ("electric_potential", "nodes", None),
    "electric_field": ("electric_field", "tetrahedra", ["x", "y", "z"]),
    "electric_flux_density": ("electric_flux_density", "tetrahedra", ["x", "y", "z"]),
    "relative_permittivity": ("relative_permittivity", "tetrahedra", None),
    "capacitance": ("capacitance", "conductor_pairs", None),          # with capacitance_matrix only
}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def electrostatics3d_slots():
    """The physics slots of em.electrostatics3d (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.{KEY}", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.{KEY}.*", "kind": "quantity", "quantity": "prescribed_electric_potential",
            "forms": ["QS", "AV"]},
           {"pattern": f"{p}.{MATRIX}", "kind": "structural", "forms": ["OBJECT"], "default": None,
            "default_reason": "absent: no capacitance matrix (the summary gives each conductor's charge)"},
           {"pattern": f"{p}.{MATRIX}.ground", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{p}.{MATRIX}.ground[]", "kind": "string"},
           {"pattern": f"{p}.solver", "kind": "enum", "values": list(SOLVERS)}]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["relative_permittivity"]}},
            {"pattern": "materials.*.relative_permittivity", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: vacuum (relative_permittivity 1)"}]
    return tuple(out + common.common_slots(TYPE, True))


def _refuse_03(tree):
    """An em.electrostatics3d document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _check_materials(doc, plan):
    """Every material a region uses is ``"physmat:vacuum"`` or a local record with a real, positive
    ``relative_permittivity`` (default 1)."""
    materials = doc.si.get("materials") or {}
    for region, mname in plan.regions.items():
        if mname == common.VACUUM:
            continue
        if mname is None or mname not in materials:
            _refuse(f"materials.{mname}: region {region!r} names material {mname!r}, which is not "
                    f"\"{common.VACUUM}\" or a name of materials", f"materials.{mname}", "E-MATERIAL-UNKNOWN")
        at = f"materials.{mname}.relative_permittivity"
        if common.authored_is_complex(doc, mname, "relative_permittivity"):
            _refuse(f"{at}: {TYPE} takes a real relative_permittivity (a static, lossless dielectric); write one "
                    "number", at, "E-VALUE-FORM")
        eps = materials[mname].get("relative_permittivity", 1)
        if isinstance(eps, list):
            _refuse(f"{at}: {TYPE} takes one relative_permittivity per material (an isotropic dielectric)", at,
                    "E-VALUE-FORM")
        if np.iscomplexobj(eps) and np.imag(eps) != 0:
            _refuse(f"{at}: {TYPE} takes a real relative_permittivity (got {eps})", at, "E-VALUE-FORM")
        if not float(np.real(eps)) > 0:
            _refuse(f"{at}: must be > 0 (got {eps})", at, "E-DOMAIN")


def matrix_names(p):
    """``(conductor names, ground names)`` of the capacitance matrix, in the order written."""
    ground = list((p.get(MATRIX) or {}).get("ground") or [])
    return [k for k in p[KEY] if k not in ground], ground


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {TYPE} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, kind=TYPE)
    comp = doc.component
    _check_materials(doc, plan)
    if not p.get(KEY):
        _refuse(f"{path}.{KEY}: name at least one boundary held at a potential (a grounded conductor is 0 V); "
                "without one the potential is not fixed", f"{path}.{KEY}", "E-KEY-MISSING")
    for boundary in p[KEY]:
        m3._check_name(plan, comp, boundary, f"{path}.{KEY}.{boundary}", "A conductor")
    if p.get(MATRIX) is not None:
        conductors, ground = matrix_names(p)
        if not ground:
            _refuse(f"{path}.{MATRIX}.ground: name at least one boundary of {KEY} as the ground",
                    f"{path}.{MATRIX}.ground", "E-KEY-MISSING")
        for i, g in enumerate(ground):
            where = f"{path}.{MATRIX}.ground[{i}]"
            if g not in p[KEY]:
                _refuse(f"{where}: {g!r} is not a name of {KEY}; the ground is one of the conductors held at a "
                        "potential", where)
            if g in ground[:i]:
                _refuse(f"{where}: {g!r} is listed twice", where)
        if not conductors:
            _refuse(f"{path}.{MATRIX}.ground: every name of {KEY} is ground; the matrix needs at least one other "
                    "conductor", f"{path}.{MATRIX}.ground")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- solving

def conductor_nodes(doc, mesh, built, value=float):
    """``({name: (node ids, volts)}, {name: {earlier name: count}}, {name: faces})``: each name's conductor is
    the nodes of the exterior faces it selects; a node an earlier name holds stays with that name (the first
    written keeps it). Two names that share a face and give it different potentials are refused."""
    from .thermal3d_natural import face_keys, selection_faces
    _name, p, path = common.entry(doc)
    claimed, out, taken, faces_by, keys_by = {}, {}, {}, {}, {}
    for tag, volts in p[KEY].items():
        where = f"{path}.{KEY}.{tag}"
        if built is None:
            faces = selection_faces(doc, mesh, None, tag)
        else:
            faces = selection_faces(doc, built.mesh, built, tag, f"{KEY}.{tag}")
        if not len(faces):
            _refuse(f"{where}: {tag!r} selects no mesh face", where, "E-SELECTION-UNKNOWN")
        faces_by[tag] = faces
        keys = face_keys(faces)
        for other, held in keys_by.items():
            shared = held & keys
            if shared and p[KEY][other] != volts:
                _refuse(f"{where}: {tag!r} and {other!r} share {len(shared)} mesh face(s) and give them different potentials; "
                        "give the shared faces one value (or one name)", where)
        keys_by[tag] = keys
        counts, own = {}, []
        for node in np.unique(faces).tolist():
            owner = claimed.get(node)
            if owner is None:
                own.append(node)
                claimed[node] = tag
            else:
                counts[owner] = counts.get(owner, 0) + 1
        if counts:
            taken[tag] = counts
        if not own:
            _refuse(f"{where}: every node of {tag!r} is held by a name written before it; it holds no node of "
                    "its own", where)
        out[tag] = (np.array(own, dtype=np.int64), value(volts))
    return out, taken, faces_by


def solver_arguments(doc, mesh, built):
    """``(keyword arguments of solve_electrostatics_3d, capacitance_matrix_3d's or None, corner nodes taken,
    {name: faces})`` of a validated document on its mesh."""
    _name, p, _path = common.entry(doc)
    conductors, taken, faces = conductor_nodes(doc, mesh, built)
    table = t3._region_materials(doc, mesh)
    eps = {r: float(np.real(v)) for r, v in common.region_table(doc, table, "relative_permittivity", 1.0).items()}
    kwargs = {"relative_permittivity": eps, "conductors": conductors}
    matrix = None
    if p.get(MATRIX) is not None:
        names, ground = matrix_names(p)
        matrix = {"relative_permittivity": eps, "conductors": {k: conductors[k][0] for k in names},
                  "ground": np.concatenate([conductors[g][0] for g in ground])}
    return kwargs, matrix, taken, faces


def _flag_potential_jump(doc, faces_by):
    """``W-POTENTIAL-JUMP`` where the faces of two names at different potentials share a mesh edge (a common vertex
    alone leaves the charge finite), and, for the capacitance matrix, where two of its conductors do, or one and the
    ground: a column holds them 1 V apart whatever potentials are written."""
    _name, p, path = common.entry(doc)
    volts = {tag: float(v) for tag, v in p[KEY].items()}
    edges = {}
    for tag, faces in faces_by.items():
        f = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
        edges[tag] = set(map(tuple, np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [0, 2]]]).tolist()))
    common.warn_potential_jump(doc, f"{path}.{KEY}",
                               common.meeting_potentials({t: (edges[t], v) for t, v in volts.items()}), volts, "charge",
                               "their charges, the stored energy and the largest field")
    if p.get(MATRIX) is None:
        return
    from physmat.units import Diagnostic
    names, ground = matrix_names(p)
    apart = {**{g: (edges[g], 0.0) for g in ground}, **{n: (edges[n], 1.0 + k) for k, n in enumerate(names)}}
    pairs = common.meeting_potentials(apart)
    if pairs:
        found = Diagnostic(
            "W-POTENTIAL-JUMP", f"{path}.{MATRIX}",
            "these conductors meet with no gap between them: " + ", ".join(f"{a!r} and {b!r}" for a, b in pairs)
            + ". The matrix holds them 1 V apart, and the charge near their common edge grows without bound as the "
              "elements shrink, so their capacitances are values of this mesh, not of the problem. Leave a gap "
              "between them, or put both in one conductor or in the ground")
        if found not in list(doc.diagnostics):
            doc.diagnostics.append(found)


def _insulated(doc, mesh, faces_by, meaning="they are insulated (zero normal electric flux density D)"):
    """``I-DEFAULT-BOUNDARY`` for each mesh tag with an exterior face no conductor holds."""
    from physmat.units import Diagnostic
    from .thermal3d_natural import face_keys
    name, _p, _path = common.entry(doc)
    held = set().union(*(face_keys(f) for f in faces_by.values())) if faces_by else set()
    for tag, faces in sorted(mesh.tagged_faces.items()):
        free = face_keys(np.asarray(faces, dtype=int).reshape(-1, 3)) - held
        if free:
            where = f"physics.{name}.{KEY}.{tag}"
            found = Diagnostic("I-DEFAULT-BOUNDARY", where,
                               f"{len(free)} exterior face(s) of tag {tag!r} have no potential: {meaning}; "
                               "name the boundary to hold it at a potential")
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)


def check_solver(doc):
    """Refuse, before any mesh, a ``solver`` whose optional dependency is not installed."""
    from importlib.util import find_spec
    _name, p, path = common.entry(doc)
    if p.get("solver") == "amg-pcg" and find_spec("pyamg") is None:
        _refuse('solver amg-pcg needs PyAMG, an optional dependency: pip install "galerkin[amg]"', f"{path}.solver")


def check_size(mesh, solver="direct", path=None):
    n = int(mesh.num_nodes)
    if solver == "amg-pcg":
        if n > MAXIMUM_ITERATED_NODES:
            _refuse(f"mesh.element_size: {n:,} nodes; the limit of {TYPE} with solver amg-pcg is "
                    f"{MAXIMUM_ITERATED_NODES:,}. Use a larger mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")
        return
    if n > MAXIMUM_NODES:
        other = "" if path is None or n > MAXIMUM_ITERATED_NODES else \
            f', or set {path}.solver to "amg-pcg" (up to {MAXIMUM_ITERATED_NODES:,} nodes; needs galerkin[amg])'
        _refuse(f"mesh.element_size: {n:,} nodes; the limit of {TYPE} is {MAXIMUM_NODES:,} (every solve factors the "
                f"stiffness). Use a larger mesh.element_size{other}.", "mesh.element_size", "E-MESH-COUNT")


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    check_solver(doc)
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_electrostatics3d(doc, mesh, verbose=True):
    """Solve an ``em.electrostatics3d`` document on an existing mesh (``build_thermal3d_mesh``'s result for the
    document, or its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_electrostatics3d", TYPE)
    check_solver(doc)
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.electrostatics3d import (ElectrostaticFactor3D, capacitance_matrix_3d,
                                           solve_electrostatics_3d)
    _name, p, path = common.entry(doc)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    solver = p.get("solver", "direct")
    check_size(mesh, solver, path)
    how = {} if solver == "direct" else {"solver": solver, "direct_fallback": mesh.num_nodes <= MAXIMUM_NODES}
    kwargs, matrix_kwargs, taken, faces = solver_arguments(doc, mesh, built)
    _insulated(doc, mesh, faces)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    # the matrix and the check of the mesh hold the same nodes (their conductors and ground are all the conductors of the
    # solve) in the same dielectric: one factor serves all
    factor, matrix, fallen = ElectrostaticFactor3D(), None, False
    try:
        solved = solve_electrostatics_3d(mesh, **kwargs, **how, shared_factor=factor)
        if matrix_kwargs is not None:
            matrix = np.asarray(capacitance_matrix_3d(mesh, **matrix_kwargs, **how, shared_factor=factor))
            fallen = factor.direct_fallbacks > 0
    except ValueError as exc:
        common.solver_refusal(exc, path)
    _flag_potential_jump(doc, faces)
    result = Electrostatics3DRunResult(doc, mesh, route, built, kwargs, taken, solved, matrix,
                                       {"mesh": t_mesh, "solve": time.perf_counter() - t0}, faces)
    result.matrix_fell_back = fallen
    _flag_mesh(doc, result, factor)
    del factor
    from .thermal import log_lines_03
    printed = [doc.summary(), *result.result_lines()]
    if result.solver_report is not None:
        report = result.solver_report
        printed.append("solver amg-pcg: not accepted; solved by the direct factorization instead"
                       if report["path"] == "direct-fallback" else
                       f"solver amg-pcg: {report['iterations']} iteration(s), last correction "
                       f"{report['last_correction']:.3g}")
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


#: The check of the mesh needs each conductor alone at 1 V. After an iteration that is iterated to this relative residual, for all
#: conductors at most this part of the iterations of the solve; it is counted, not timed, so that a run gives the same on every machine.
LOOSE, SHARE = 1e-2, 1 / 3
#: At a flat electrode's rim the estimate reads low. Measured on 77 documents of one or two flat pads and close pairs against
#: an independent spectral reference (2027-01-02): the true error over the estimate, by elements across the electrode
#: (``flat_rims``), as (the 95th percentile, the largest, what gave the largest).
RIM_LOW = {"at least two": (2.4, 2.6, "a capacitance"), "fewer than two": (3.2, 32.7, "the charge of a less driven electrode")}


def _flag_mesh(doc, result, factor):
    """``W-FIELD-RESOLUTION``, as the electroquasistatic documents give it. ``factor``: what the solves shared: the matrix's columns, the
    factor or the hierarchy of the iteration. ``W-CHARGE-NOT-JUDGED`` names the conductors that the iterations did not suffice for; the
    smallest charges, whose relative errors are the largest, come first."""
    from . import em_harmonic as harmonic
    from galerkin.kernels import conductors_alone
    from ._electroquasistatic_errors import SMALL, electrostatic_mesh_errors, flat_rims
    from .em_electroquasistatic2d import _flag_field
    charge = {n: abs(float(q)) for n, q in result.solved.charge.items()}
    judged = SMALL * max(charge.values())                         # a smaller charge is not judged in any case
    held = {n: result.solver_arguments["conductors"][n][0] for n in sorted(charge, key=lambda n: (charge[n] <= judged, charge[n]))}
    left = []

    def estimate(found):
        info = result.solved.solver_info
        alone, _used = conductors_alone(factor, held, rtol=LOOSE, iterations=0 if info is None else int(SHARE * info["iterations"]))
        left.extend(n for n in held if n not in alone and charge[n] > judged)
        return electrostatic_mesh_errors(found, alone)

    def rims():
        """The words on a flat electrode's rim, or none."""
        found = flat_rims(result.mesh, {n: np.asarray(ids) for n, (ids, _v) in result.solver_arguments["conductors"].items()},
                          elements=False)
        if not found:
            return ""
        name, (_elements, across) = min(found.items(), key=lambda item: item[1][1])
        typical, largest, what = RIM_LOW["at least two" if across >= 2 else "fewer than two"]
        return (f"At the rim of a flat electrode on an insulated face ({name!r}, {across:.2f} elements across), the true "
                f"error was up to {typical:g} times this estimate in 95 % of the documents measured, and up to {largest:g} "
                f"times in one ({what}).")
    _flag_field(doc, result, estimate, rims)
    if left:
        names, (name, _p, path) = ", ".join(map(repr, left)), common.entry(doc)
        result.field_error_of = f"{result.field_error_of}; not judged, to save time: the charge of {names}"
        harmonic.warn(doc, "W-CHARGE-NOT-JUDGED", path, (
            f"to save time the mesh was not judged for the charge of {names}: it can be off by more than 5 % without a word. Ask for "
            f"{path}.capacitance_matrix, and all are judged, or solve again on a finer mesh and compare"))


# ----------------------------------------------------------------------------- results

class Electrostatics3DRunResult:
    """An em.electrostatics3d result in SI: ``solved`` is galerkin's ``Electrostatics3DResult`` (charges in C,
    energy in J); ``capacitance_matrix`` is the Maxwell matrix in F (or None), in ``matrix_conductors`` order."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    #: the largest error the mesh is estimated to leave, relative, and what it is of
    field_error, field_error_of = None, None

    def __init__(self, doc, mesh, route, built, solver_arguments, taken, solved, matrix, timings, conductor_faces):
        self.doc, self.mesh, self.route, self.built = doc, mesh, route, built
        self.solver_arguments, self.corner_nodes_taken_from = solver_arguments, taken
        self.solved, self.capacitance_matrix, self.timings = solved, matrix, timings
        self.conductor_faces = conductor_faces       # {name: (F, 3) faces}
        self.log, self.matrix_fell_back = [], False

    @property
    def node_coordinates(self) -> np.ndarray:
        return np.asarray(self.mesh.nodes, dtype=float)

    @property
    def cells(self) -> np.ndarray:
        """(T, 4) the tetrahedra."""
        return np.asarray(self.mesh.tets, dtype=int)

    def _measure(self) -> np.ndarray:
        return np.asarray(self.mesh.volumes())

    @property
    def solver_report(self) -> dict | None:
        """What an ``amg-pcg`` document's solve did: ``path`` ("amg-pcg", or "direct-fallback" when the solve or a
        column of the matrix was factored), and the solve's ``iterations`` and ``last_correction``; None for a direct
        one."""
        info = self.solved.solver_info
        if info is None:
            return None
        accepted = info["path"] == "amg-pcg"
        return {"path": info["path"] if not self.matrix_fell_back else "direct-fallback",
                "iterations": int(info["iterations"]),
                "last_correction": float(info["last_correction"]) if accepted else None}

    @property
    def matrix_conductors(self) -> list:
        _name, p, _path = common.entry(self.doc)
        return matrix_names(p)[0] if self.capacitance_matrix is not None else []

    @property
    def electric_potential(self) -> np.ndarray:
        """(N,) V at the nodes."""
        return np.asarray(self.solved.electric_potential)

    @property
    def electric_field(self) -> np.ndarray:
        """(T, 3) V/m per tetrahedron."""
        return np.asarray(self.solved.electric_field)

    @property
    def electric_flux_density(self) -> np.ndarray:
        """(T, 3) C/m^2 per tetrahedron."""
        return np.asarray(self.solved.electric_flux_density)

    @property
    def charge(self) -> dict:
        """{conductor: C}."""
        from . import shared_nodes
        out = {k: float(v) for k, v in self.solved.charge.items()}
        if self.corner_nodes_taken_from:         # names at one potential that meet divide their nodes between them
            volts = {t: v for t, (_nodes, v) in self.solver_arguments["conductors"].items()}
            faces = {t: np.asarray(self.conductor_faces[t], dtype=int).reshape(-1, 3) for t in volts}
            sizes = {t: shared_nodes.measures(self.mesh.nodes, f) for t, f in faces.items()}
            out.update(shared_nodes.divided(faces, sizes, self.solved.reaction_charge, volts))
        return out

    @property
    def stored_energy(self) -> float:
        """J."""
        return float(self.solved.stored_energy)

    def result_lines(self) -> list:
        e = np.linalg.norm(self.electric_field, axis=1)
        out = [f"mesh: {self.mesh.num_nodes} nodes, {self.mesh.num_tets} tetrahedra (P1), route {self.route}",
               f"potential {float(self.electric_potential.min()):.8g} to {float(self.electric_potential.max()):.8g} V;"
               f" |E| up to {float(e.max()):.8g} V/m; stored energy {self.stored_energy:.8g} J",
               "charge: " + ", ".join(f"{t} {q:.8g} C" for t, q in self.charge.items())]
        if self.capacitance_matrix is not None:
            names = self.matrix_conductors
            out.append("capacitance matrix (F), " + ", ".join(names) + ": " + "; ".join(
                " ".join(f"{v:.8g}" for v in row) for row in self.capacitance_matrix))
        return out

    def arrays(self) -> dict:
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "electric_potential": self.electric_potential, "electric_field": self.electric_field,
                "electric_flux_density": self.electric_flux_density,
                "relative_permittivity": np.asarray(self.solved.relative_permittivity, dtype=float),
                **({} if self.capacitance_matrix is None else {"capacitance": self.capacitance_matrix})}

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        table = t3._region_materials(doc, self.mesh)
        eps = self.solver_arguments["relative_permittivity"]
        vol = self.mesh.volumes()
        e = np.linalg.norm(self.electric_field, axis=1)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "mesh_route": self.route,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                               "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume"),
                               "relative_permittivity": vo(eps[r], "relative_permittivity")}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                        "boundary_tags": sorted(self.mesh.tagged_faces)},
               "study": {"type": "single"},
               "conductors": {t: {"nodes": int(len(ids)), "electric_potential": vo(float(v), "electric_potential")}
                              for t, (ids, v) in self.solver_arguments["conductors"].items()},
               "corner_nodes_taken_from": self.corner_nodes_taken_from,
               "other_boundaries": "insulated (zero normal D)",
               "minimum_electric_potential": vo(float(self.electric_potential.min()), "electric_potential"),
               "maximum_electric_potential": vo(float(self.electric_potential.max()), "electric_potential"),
               "maximum_electric_field": vo(float(e.max()), "electric_field"),
               "charge": {t: vo(q, "charge") for t, q in self.charge.items()},
               "stored_energy": vo(self.stored_energy, "stored_energy"),
               "estimated_mesh_error": self.field_error, "estimated_mesh_error_of": self.field_error_of}
        if self.capacitance_matrix is not None:
            _names, ground = matrix_names(p)
            out["capacitance_conductors"] = self.matrix_conductors
            out["capacitance_ground"] = ground
            out["capacitance"] = {"unit": results_common.value_object(0.0, "capacitance")["unit"],
                                  "values": [[float(v) for v in row] for row in self.capacitance_matrix]}
            out["matrix_layout"] = ("[i][j]: the charge on conductor i of capacitance_conductors for 1 V on conductor "
                                    "j, every other conductor and the ground at 0 V")
        if self.solver_report is not None:
            out["solver"] = {"requested": "amg-pcg", **self.solver_report}
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as the 3D mechanics types write them."""
        return m3._SolidResult.save(self, outdir)


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    held = ", ".join(f"{t} {shown(doc, f'{path}.{KEY}.{t}')}" for t in p[KEY])
    out = [f"{doc.si['name']} (openphysics 0.3)",
           f"  physics {name}: {TYPE}, electrostatics in linear dielectrics on a 3d component, P1",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{shown(doc, 'mesh.element_size')}",
           f"  conductors: {held}; other exterior faces insulated; a node two names hold takes the first name's "
           "potential"]
    if p.get(MATRIX) is not None:
        names, ground = matrix_names(p)
        out.append(f"  capacitance matrix of {', '.join(names)} against ground {', '.join(ground)}")
    out.append("  output: potential (V), E (V/m), D (C/m^2), charge per conductor (C), stored energy (J)")
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=52,
    validate=validate, run=run, summary=summary_text, result_types=(Electrostatics3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not an electrostatics stage; use run(document) for em.electrostatics3d",
    slots=electrostatics3d_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
