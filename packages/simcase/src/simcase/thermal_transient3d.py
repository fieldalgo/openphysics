# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.transient3d``: transient heat on a ``3d`` geometry component (format 0.3).

The geometry, the mesh routes (``meshine.extrude`` for a lone slab ``layers`` component, otherwise
``build_mesh3d``: meshloom or meshloom's builder shapes) and the boundary selector rules are those of
``thermal.steady3d`` (``simcase.thermal3d``). Each region's ``thermal_conductivity`` and
``volumetric_heat_capacity`` come from ``materials.<m>``. The physics entry takes a uniform
``initial_temperature``, ``prescribed_temperature`` (constant, equal to the initial temperature),
``heat_source_density`` with an optional ``heat_source_window`` [t_on, t_off] whose ends are study
times, ``inward_heat_flux`` and ``convection``; every other exterior face is insulated. The study is
``{"type": "transient", "time": {"unit": "s", "values": [...]}}``. The solve is
``galerkin.transient_heat3d.solve_transient_heat_3d``; the result (``thermal.transient3d-result-v1``)
is saved as ``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``.
See docs/packages/simcase/thermal_transient3d.md.
"""

from __future__ import annotations

import copy
import time

import numpy as np

from . import thermal3d
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

PHYSICS = "thermal.transient3d"
RESULT_FORMAT = "thermal.transient3d-result-v1"
FIELD_LAYOUT = "thermal3d-transient-p1-node-tet-regions-v1"
ALLOWED_KEYS = frozenset({"type", "initial_temperature", "prescribed_temperature", "heat_source_density",
                          "heat_source_window", "inward_heat_flux", "convection"})
#: the most study times a document takes, and the most temperature values (times x nodes) a run holds
MAXIMUM_TIMES = 200
MAXIMUM_VALUES = 20_000_000
NATURAL = {"inward_heat_flux": "Heat flux", "convection": "Convection"}
REACTION_SIGN = ("reaction_heat_rate: heat the prescribed-temperature constraint injects into the body; "
                 "outward_reaction_heat_rate = -sum(reaction_heat_rate)")
OUTWARD_SIGN = ("outward_*_heat_rate and outward_heat_rate_by_boundary: positive leaves the body; "
                "generated_heat_rate: positive enters the body")
BALANCE_EQUATION = ("heat_storage_rate = generated_heat_rate + sum(reaction_heat_rate) - outward_prescribed_heat_rate "
                    "- outward_convective_heat_rate; heat_rate_imbalance is the left side minus the right side")
STORED_HEAT_DEFINITION = "stored_heat = 1^T M T with the consistent P1 capacity matrix M; J, zero at 0 K"
#: array name -> (registry quantity or None for a structural array, location, time axis, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "time": ("time", "requested_times", "time", None),
    "temperature": ("temperature", "nodes", "time", None),
    "stored_heat": ("stored_heat", "domain", "time", None),
    "generated_heat_rate": ("generated_heat_rate", "nodes", "time[1:]", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", "time[1:]", None),
    "outward_prescribed_heat_rate": ("outward_prescribed_heat_rate", "nodes", "time[1:]", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", "time[1:]", None),
    "heat_storage_rate": ("heat_storage_rate", "nodes", "time[1:]", None),
    "residual_heat_rate": ("residual_heat_rate", "nodes", "time[1:]", None),
    "prescribed_node_ids": (None, "prescribed_nodes", None, None),
    "prescribed_temperature": ("prescribed_temperature", "prescribed_nodes", None, None),
}
RATES = ("generated_heat_rate", "reaction_heat_rate", "outward_prescribed_heat_rate",
         "outward_convective_heat_rate", "heat_storage_rate", "residual_heat_rate")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def _slots():
    from .steady_boundary_contract import heat_slots
    out = []
    for e in heat_slots(PHYSICS, transient=True):
        pattern = e["pattern"]
        if ".initial_temperature." in pattern:
            continue                                       # uniform initial temperature only
        e = dict(e)
        if pattern.endswith(".initial_temperature"):
            e["forms"] = ["QS", "AV"]
        elif pattern.endswith(".prescribed_temperature"):
            e.pop("required", None)
            e.update(default={}, default_reason="structural default: no fixed temperature; every exterior face "
                                                "without a condition is insulated")
        elif pattern.endswith(".prescribed_temperature.*"):
            e["forms"] = ["QS", "AV"]                       # constant in time
        out.append(e)
    out.append({"pattern": "physics.*{" + PHYSICS + "}.heat_source_window", "kind": "quantity", "quantity": "time",
                "forms": ["SL"], "range": True})
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                f"{PHYSICS} takes a 3d component; 2d and axisymmetric regions take thermal.transient2d")
    return None


def _entry(doc):
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    for key in ("thermal_conductivity", "volumetric_heat_capacity"):
        if key in p:
            _refuse(f"{path}.{key}: {PHYSICS} takes {key} from materials.<m>", f"{path}.{key}")
    extra = sorted(set(p) - ALLOWED_KEYS)
    if extra:
        _refuse(f"{path}.{extra[0]}: {PHYSICS} does not take {extra[0]}; it takes "
                f"{', '.join(sorted(ALLOWED_KEYS - {'type'}))}", f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    return name, p, path


def _check_name(plan, comp, key, where, label):
    """A boundary name of one of the three condition maps, by thermal.steady3d's selector rules."""
    try:
        if plan.route == "extrude":
            if key not in thermal3d.EXTRUDE_TAGS:
                _refuse(f"{where}: no tag of that name on the extrude route; expected one of "
                        f"{list(thermal3d.EXTRUDE_TAGS)}", where, "E-SELECTION-UNKNOWN")
        elif plan.route == "builder":
            thermal3d._builder_names(plan, comp, key, where)
        else:
            thermal3d._boundary_faces(plan, comp, key, where)
    except DocumentError as exc:
        if label == "Fixed temperature" or "Fixed temperature needs an outer face" not in str(exc):
            raise
        raise DocumentError(str(exc).replace("Fixed temperature", label, 1), path=where, code=exc.code) from None


def study_times(doc):
    from .transient_thermal_contract import study_times_03
    times = study_times_03(doc)
    if len(times) > MAXIMUM_TIMES:
        _refuse(f"study.time: {len(times)} times; {PHYSICS} takes at most {MAXIMUM_TIMES}", "study.time")
    return times


def validate_transient3d(doc) -> None:
    from physmat.units import Diagnostic
    from .thermal import _authored
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {PHYSICS} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {PHYSICS} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    if "initial_temperature" not in p:
        _refuse(f'{path}.initial_temperature: required by {PHYSICS} (for example "300 K")',
                f"{path}.initial_temperature", "E-KEY-MISSING")
    times = study_times(doc)
    plan = thermal3d._plan(doc)
    comp = doc.component
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give",
                    where, "E-MATERIAL-UNKNOWN")
        for key in ("thermal_conductivity", "volumetric_heat_capacity"):
            if key not in materials[mname]:
                _refuse(f"{where}.{key}: required by {PHYSICS} (material {mname!r} of region {region!r})",
                        f"{where}.{key}", "E-PROPERTY-MISSING")
    initial = float(p["initial_temperature"])
    prescribed = p.get("prescribed_temperature") or {}
    for key, value in prescribed.items():
        where = f"{path}.prescribed_temperature.{key}"
        _check_name(plan, comp, key, where, "Fixed temperature")
        if float(value) != initial:
            _refuse(f"Initial temperature {_authored(doc, f'{path}.initial_temperature', 'K')} differs from Fixed "
                    f"temperature {_authored(doc, where, 'K')} on {key}; at t = 0 they must agree.", where)
    named = set(prescribed)
    for kind, label in NATURAL.items():
        for key in p.get(kind) or {}:
            where = f"{path}.{kind}.{key}"
            _check_name(plan, comp, key, where, label)
            if key in prescribed:
                _refuse(f"{where}: {key} has a fixed temperature; a {label.lower()} cannot act on a fully "
                        "prescribed-temperature face", where)
            named.add(key)
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        for region in source:
            if region not in plan.regions:
                _refuse(f"{path}.heat_source_density.{region}: no meshed region of that name; expected one of "
                        f"{sorted(plan.regions)}", f"{path}.heat_source_density.{region}", "E-SELECTION-UNKNOWN")
    window = p.get("heat_source_window")
    if window is not None:
        where = f"{path}.heat_source_window"
        if window[0] is None:
            _refuse(f"{where}: a source window is [t_on, t_off], both times, for example [\"1 s\", \"3 s\"]",
                    f"{where}[0]", "E-VALUE-FORM")
        if source is None:
            _refuse(f"{where}: a source window needs heat_source_density", where)
        authored = doc.authored(where) or window
        grid = {float(t) for t in times}
        for i, t in enumerate(window):
            if float(t) not in grid:
                _refuse(f"Source window end {authored[i]} is not a study time; add it to study.time.",
                        f"{where}[{i}]")
    steps = len(set(np.diff(np.asarray(times, dtype=float)).tolist()))
    if steps > 1:
        found = Diagnostic("I-STEP-SIZES", "study.time",
                           f"{steps} distinct step sizes; each of up to 8 keeps its own factorization")
        if not any(d.code == found.code for d in doc.diagnostics):
            doc.diagnostics.append(found)
    for tag in sorted(plan.tags - named):
        where = f"{path}.prescribed_temperature.{tag}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where, f"boundary {tag!r} has no condition: it is insulated")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- solving

def _selection_faces(doc, mesh, built, key):
    """The (F, 3) exterior faces a boundary name selects, on the route the mesh was made by."""
    if built is None:                                        # extrude route: its tags
        return np.asarray(mesh.tagged_faces.get(key, np.zeros((0, 3))), dtype=int).reshape(-1, 3)
    if built.complex is None:                                # builder route: tags and part names
        if key in mesh.tagged_faces:
            return np.asarray(mesh.tagged_faces[key], dtype=int).reshape(-1, 3)
        if key in built.provenance_faces:
            return np.asarray(built.provenance_faces[key], dtype=int).reshape(-1, 3)
        faces = [np.asarray(v).reshape(-1, 3) for part, v in built.provenance_faces.items()
                 if part.split(".", 1)[0] == key]
        return np.concatenate(faces).astype(int) if faces else np.zeros((0, 3), dtype=int)
    from .geometry_engine3d import _resolve_boundary
    chosen = _resolve_boundary(built.complex, doc.component, key, key, ())
    faces = [np.asarray(built.facet_faces[fi]).reshape(-1, 3) for fi, fidx in enumerate(built.face_of_facet)
             if fidx in chosen]
    return np.concatenate(faces).astype(int) if faces else np.zeros((0, 3), dtype=int)


def _natural(doc, mesh, built):
    """``(mesh with a face tag per natural-condition name, inward_heat_flux, convection, {name: faces})``.
    A name's faces are found by ``thermal.steady3d``'s selector rules. When every name is a face tag of
    exactly its faces the mesh is returned as it is; otherwise a copy is retagged so that each name is a
    tag (``joule.steady3d``'s rule: a claimed face moves from its tag to the name). A name on faces that
    another name or a fixed temperature holds is refused, coded, at its path; one name in both maps acts
    on its faces twice, as a tag does."""
    from .joule3d import _keys, _tagged
    name, p = next(iter(doc.si["physics"].items()))
    fixed = {}
    for key in p.get("prescribed_temperature") or {}:
        for f in _keys(_selection_faces(doc, mesh, built, key)):
            fixed.setdefault(f, key)
    flux, conv, claims, owner, where_of = {}, {}, {}, {}, {}
    for kind, label in NATURAL.items():
        for key, value in (p.get(kind) or {}).items():
            where = f"physics.{name}.{kind}.{key}"
            faces = _selection_faces(doc, mesh, built, key)
            if not len(faces):
                _refuse(f"{where}: selects no mesh face", where, "E-SELECTION-UNKNOWN")
            keys = _keys(faces)
            held = next((fixed[f] for f in keys if f in fixed), None)
            if held is not None:
                _refuse(f"{where}: {key} names faces that {held} holds at a fixed temperature; a {label.lower()} "
                        "cannot act on a fully prescribed-temperature face", where)
            for f in keys:
                other = owner.setdefault(f, key)
                if other != key:
                    _refuse(f"{other} and {key} share faces; give each outer face one heat flux or convection key.",
                            where)
            claims[key] = faces
            if kind == "inward_heat_flux":
                flux[key] = float(value)
            else:
                conv[key] = (float(value["heat_transfer_coefficient"]), float(value["ambient_temperature"]))
            where_of[(kind, key)] = key
    solver_mesh = _tagged(mesh, claims)
    faces_of = {k: np.asarray(solver_mesh.tagged_faces[key], dtype=int).reshape(-1, 3) for k, key in where_of.items()}
    return solver_mesh, flux, conv, faces_of


def solver_inputs(doc, mesh, built):
    """``(solver mesh, keyword arguments of solve_transient_heat_3d, fixed nodes by key, natural faces)``."""
    name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = thermal3d._region_materials(doc, mesh)
    kappa = {r: float(materials[m]["thermal_conductivity"]) for r, m in table.items()}
    capacity = {r: float(materials[m]["volumetric_heat_capacity"]) for r, m in table.items()}
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        source = {r: float(source.get(r, 0.0)) for r in mesh.region_names}
    elif source is not None:
        source = float(source)
    window = p.get("heat_source_window")
    if window is not None and source is not None:
        on, off = float(window[0]), float(window[1])
        zero = {r: 0.0 for r in source} if isinstance(source, dict) else 0.0
        on_value = source

        def source(midpoint):                               # every window end is a study time
            return on_value if on < midpoint < off else zero
    fixed, by_key = thermal3d.prescribed_nodes(doc, mesh, built)
    solver_mesh, flux, conv, faces_of = _natural(doc, mesh, built)
    times = np.array(doc.si["study"]["time"], dtype=float)
    kwargs = {"thermal_conductivity": kappa, "volumetric_heat_capacity": capacity, "time": times,
              "initial_temperature": np.full(mesh.num_nodes, float(p["initial_temperature"])),
              "prescribed_temperature": fixed, "heat_source_density": source,
              "inward_heat_flux": flux or None, "convection": conv or None}
    return solver_mesh, kwargs, by_key, faces_of


def check_size(doc, mesh):
    """Refuse, before solving, a run whose temperature history (times x nodes) exceeds the limit."""
    s, n = len(doc.si["study"]["time"]), int(mesh.num_nodes)
    if s * n > MAXIMUM_VALUES:
        def e(v, spec):
            return format(v, spec).replace("e+0", "e").replace("e+", "e")
        _refuse(f"study.time: {s} times × {n:,} nodes = {e(s * n, '.3g')} temperature values; the limit is "
                f"{e(MAXIMUM_VALUES, '.0e')}", "study.time", "E-MESH-ESTIMATE")


def run_transient3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = thermal3d.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_transient_thermal3d(doc, mesh, verbose=True):
    """Solve a ``thermal.transient3d`` document on an existing mesh: ``build_thermal3d_mesh``'s result
    for the document, or that mesh read back by ``mesh3d_from_arrays``. The result is
    ``simcase.run``'s, bit for bit, with no mesh time. A mesh of the other route, or of another
    component, is refused."""
    doc.validate()
    if doc.sole_physics()[1].get("type") != PHYSICS:
        raise DocumentError(f"solve_transient_thermal3d takes a {PHYSICS} document", path="physics",
                            code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = thermal3d._accept(doc, mesh)
    return _solve(doc, mesh, route, built, 0.0, verbose)


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.transient_heat3d import solve_transient_heat_3d
    name, _p = doc.sole_physics()
    doc.diagnostics.extend(thermal3d.mesh_diagnostics(doc, mesh, route, built))
    check_size(doc, mesh)
    t0 = time.perf_counter()
    solver_mesh, kwargs, by_key, faces_of = solver_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solution = solve_transient_heat_3d(solver_mesh, **kwargs)
    except ValueError as exc:
        raise ValueError(f"physics.{name} ({PHYSICS}): {exc}") from exc
    t_solve = time.perf_counter() - t0
    from galerkin.transient_heat3d import uniform_shift_terms
    from .transient_checks import check_transient_result
    capacity, convective, coupling = uniform_shift_terms(
        solver_mesh, **{k: kwargs[k] for k in ("thermal_conductivity", "volumetric_heat_capacity",
                                               "prescribed_temperature", "convection")})
    rates = [np.asarray(getattr(solution, k)).sum(axis=1) for k in
             ("heat_storage_rate", "generated_heat_rate", "reaction_heat_rate", "outward_prescribed_heat_rate",
              "outward_convective_heat_rate")]
    storage, generated, reaction, prescribed, convected = rates
    check_transient_result(name, solution.time, solution.temperature, mesh.nodes,
                           imbalance=storage - generated - reaction + prescribed + convected,
                           level_rate=capacity / np.diff(np.asarray(solution.time, dtype=float)) + convective + coupling)
    result = Transient3DRunResult(doc, mesh, solution, route, kwargs, by_key, faces_of,
                                  {"mesh": t_mesh, "solve": t_solve}, built)
    T = solution.temperature
    printed = [doc.summary(),
               f"transient heat: {len(solution.time)} times, {mesh.num_nodes} nodes; temperature "
               f"{T.min():.12g} K to {T.max():.12g} K; stored heat {solution.stored_heat[0]:.12g} J to "
               f"{solution.stored_heat[-1]:.12g} J"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


# ----------------------------------------------------------------------------- the result

NOT_FINITE = "the gross heat rate is not finite (inputs near the limits of a double)"


def _terms(storage, generated, reaction, prescribed, convective):
    return [np.asarray(a, dtype=float) for a in (storage, generated, reaction, prescribed, convective)]


def _gross(terms) -> float:
    gross = float(np.max(sum(np.abs(t).sum(axis=1) for t in terms), initial=0.0))
    if not np.isfinite(gross):
        raise ValueError(NOT_FINITE)
    return gross


def _relative(terms, gross):
    s, g, r, p, c = (t.sum(axis=1) for t in terms)
    imbalance = s - g - r + p + c
    if gross == 0.0:
        return np.zeros_like(imbalance)
    return np.abs(imbalance) / gross


def largest_gross_heat_rate(storage, generated, reaction, prescribed, convective) -> float:
    """D (W): per interval, the sum over nodes of |storage| + |generated| + |reaction| + |prescribed| +
    |convective| (the per-node rates, shape (S-1, N)); the maximum over intervals. 0 for no interval;
    ``ValueError`` when it is not finite (rates near the limits of a double, which no document reaches)."""
    return _gross(_terms(storage, generated, reaction, prescribed, convective))


def relative_conservation_residual(storage, generated, reaction, prescribed, convective):
    """The ledger's relative residual per interval, from the per-node rates (W, shape (S-1, N)) of the
    five terms:

    - imbalance_k = storage - generated - reaction + prescribed + convective, each the interval's total
      over the nodes (the summary's ``heat_rate_imbalance``);
    - D_k = sum over nodes of |storage| + |generated| + |reaction| + |prescribed| + |convective|, the
      interval's gross heat rate: flows of opposite sign, on two faces or inside one, add instead of
      cancelling as the totals do;
    - relative_conservation_residual_k = |imbalance_k| / D with D = max_k D_k, the run's largest gross
      heat rate (``largest_gross_heat_rate``); 0 on every interval when D is 0 (then every term, and so
      the imbalance, is 0); ``ValueError`` when D is not finite.

    On a correct solve the imbalance is the rounding of the conduction terms, while D falls as the steps
    get longer, so the key of a correct run grows with the step. A run-level scale also means that a
    large relative error on an interval whose own flows are small reads small."""
    terms = _terms(storage, generated, reaction, prescribed, convective)
    return _relative(terms, _gross(terms))


def _node_regions(mesh):
    """node -> sorted region names of the tetrahedra holding it (a function over a CSR table)."""
    flat = np.asarray(mesh.tets).ravel()
    order = np.argsort(flat, kind="stable")
    starts = np.searchsorted(flat[order], np.arange(mesh.num_nodes + 1))
    tet_of = order // 4
    names = list(mesh.region_names)

    def regions(node):
        ids = np.unique(np.asarray(mesh.regions)[tet_of[starts[node]:starts[node + 1]]])
        return sorted(names[i] for i in ids)
    return regions


class Transient3DRunResult:
    """The result of a ``thermal.transient3d`` run: the mesh (``galerkin.Mesh3D``, metres), the
    solution (``galerkin.transient_heat3d.TransientHeat3DResult``) and the route it was meshed on."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, mesh, solution, route, inputs, by_key, faces_of, timings, built=None):
        self.doc = doc
        self.mesh = mesh
        self.solution = solution
        self.route = route
        self.inputs = inputs
        self.by_key = by_key
        self.faces_of = faces_of
        self.timings = timings
        self.built = built
        self.log = []

    @property
    def time(self):
        return self.solution.time

    @property
    def temperature(self):
        return self.solution.temperature

    @property
    def stored_heat(self):
        return self.solution.stored_heat

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def __getattr__(self, name):
        if name in RATES:
            return getattr(self.__dict__["solution"], name)
        raise AttributeError(name)

    def arrays(self) -> dict:
        fixed = self.inputs["prescribed_temperature"]
        s = self.solution
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "time": np.asarray(s.time, dtype=float),
               "temperature": np.asarray(s.temperature, dtype=float),
               "stored_heat": np.asarray(s.stored_heat, dtype=float)}
        out.update({k: np.asarray(getattr(s, k), dtype=float) for k in RATES})
        out["prescribed_node_ids"] = np.array(sorted(fixed), dtype=np.int64)
        out["prescribed_temperature"] = np.array([fixed[k] for k in sorted(fixed)], dtype=float)
        return out

    def outward_heat_rate_by_boundary(self) -> dict:
        """W per interval, positive out of the body: minus the reaction on the nodes of each
        ``prescribed_temperature`` key (a node fixed by two keys counts under the first), -q A on
        each ``inward_heat_flux`` name and h (integral of T dA - T_a A) at the interval end on each
        ``convection`` name."""
        _name, p = next(iter(self.doc.si["physics"].items()))
        reaction = np.asarray(self.solution.reaction_heat_rate)
        T = np.asarray(self.solution.temperature)[1:]
        out, seen = {}, set()
        for key, nodes in self.by_key.items():
            mine = [n for n in nodes.tolist() if n not in seen]
            seen.update(mine)
            out[key] = -reaction[:, mine].sum(axis=1)
        nodes = np.asarray(self.mesh.nodes)
        for (kind, key), faces in self.faces_of.items():
            pts = nodes[faces]
            area = 0.5 * np.linalg.norm(np.cross(pts[:, 1] - pts[:, 0], pts[:, 2] - pts[:, 0]), axis=1)
            if kind == "inward_heat_flux":
                rate = np.full(len(T), -float(p[kind][key]) * float(area.sum()))
            else:
                h, ambient = (float(p[kind][key][k]) for k in ("heat_transfer_coefficient", "ambient_temperature"))
                mean = T[:, faces].mean(axis=2)                         # (S-1, F)
                rate = h * (mean @ area - ambient * float(area.sum()))
            out[key] = out.get(key, 0.0) + rate
        return out

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        s = self.solution
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "time_axis": FIELDS[k][2], "components": FIELDS[k][3]} for k, a in arrays.items()}
        materials = doc.si["materials"]
        table = thermal3d._region_materials(doc, self.mesh)
        pts = self.mesh.nodes[self.mesh.tets]
        vol = np.abs(np.einsum("ti,ti->t", pts[:, 1] - pts[:, 0],
                               np.cross(pts[:, 2] - pts[:, 0], pts[:, 3] - pts[:, 0]))) / 6
        totals = {k: np.asarray(getattr(s, k)).sum(axis=1) for k in RATES}
        generated, reaction = totals["generated_heat_rate"], totals["reaction_heat_rate"]
        prescribed, convective = totals["outward_prescribed_heat_rate"], totals["outward_convective_heat_rate"]
        storage = totals["heat_storage_rate"]
        imbalance = storage - generated - reaction + prescribed + convective
        T = np.asarray(s.temperature)
        regions_of = _node_regions(self.mesh)

        def location(node):
            return {"node": int(node), "position": ta(self.mesh.nodes[node].tolist(), "position"),
                    "regions": regions_of(int(node))}
        lo, hi = np.argmin(T, axis=1), np.argmax(T, axis=1)
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **results_common.field_maps(fields),
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": {m: {key: vo(v, key) if isinstance(v, (int, float)) and not isinstance(v, bool)
                                    else copy.deepcopy(v) for key, v in spec.items()}
                                for m, spec in materials.items()},
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "transient", "time": ta(s.time.tolist(), "time")},
                  "time": ta(s.time.tolist(), "time"),
                  "initial_temperature": vo(p["initial_temperature"], "initial_temperature"),
                  "prescribed_temperature": {t: vo(v, "prescribed_temperature")
                                             for t, v in (p.get("prescribed_temperature") or {}).items()}}
        source = p.get("heat_source_density")
        if isinstance(source, dict):
            result["heat_source_density"] = {r: vo(v, "heat_source_density") for r, v in source.items()}
        elif source is not None:
            result["heat_source_density"] = vo(source, "heat_source_density")
        if p.get("heat_source_window") is not None:
            result["heat_source_window"] = ta(p["heat_source_window"], "time")
        result["inward_heat_flux"] = {t: vo(v, "inward_heat_flux") for t, v in (p.get("inward_heat_flux") or {}).items()}
        result["convection"] = {t: {"heat_transfer_coefficient": vo(c["heat_transfer_coefficient"],
                                                                    "heat_transfer_coefficient"),
                                    "ambient_temperature": vo(c["ambient_temperature"], "ambient_temperature")}
                                for t, c in (p.get("convection") or {}).items()}
        default = f"physics.{name}.prescribed_temperature."
        result["insulated"] = sorted({d.path[len(default):] for d in doc.diagnostics
                                      if d.code == "I-DEFAULT-BOUNDARY" and str(d.path).startswith(default)})
        result["prescribed_nodes"] = len(arrays["prescribed_node_ids"])
        result["minimum_temperature"] = ta(T.min(axis=1).tolist(), "minimum_temperature")
        result["maximum_temperature"] = ta(T.max(axis=1).tolist(), "maximum_temperature")
        result["minimum_temperature_location"] = [location(n) for n in lo]
        result["maximum_temperature_location"] = [location(n) for n in hi]
        result["stored_heat"] = ta(s.stored_heat.tolist(), "stored_heat")
        result["generated_heat_rate"] = ta(generated.tolist(), "generated_heat_rate")
        result["heat_storage_rate"] = ta(storage.tolist(), "heat_storage_rate")
        result["outward_heat_rate"] = ta((prescribed + convective - reaction).tolist(), "outward_heat_rate")
        result["outward_heat_rate_by_boundary"] = {key: ta(np.asarray(v).tolist(), "outward_heat_rate")
                                                   for key, v in self.outward_heat_rate_by_boundary().items()}
        result["outward_reaction_heat_rate"] = ta((-reaction).tolist(), "outward_reaction_heat_rate")
        result["outward_prescribed_heat_rate"] = ta(prescribed.tolist(), "outward_prescribed_heat_rate")
        result["outward_convective_heat_rate"] = ta(convective.tolist(), "outward_convective_heat_rate")
        result["heat_rate_imbalance"] = ta(imbalance.tolist(), "heat_rate_imbalance")
        terms = _terms(*(getattr(s, k) for k in ("heat_storage_rate", "generated_heat_rate", "reaction_heat_rate",
                                                 "outward_prescribed_heat_rate", "outward_convective_heat_rate")))
        gross = _gross(terms)                           # D once for the key and its own entry
        result["relative_conservation_residual"] = ta(_relative(terms, gross).tolist(),
                                                      "relative_conservation_residual")
        result["largest_gross_heat_rate"] = vo(gross, "largest_gross_heat_rate")
        result.update({"reaction_sign": REACTION_SIGN, "outward_sign": OUTWARD_SIGN,
                       "balance_equation": BALANCE_EQUATION, "stored_heat_definition": STORED_HEAT_DEFINITION,
                       "save_fields": doc.si["results"]["save_fields"]})
        results_common.dumps_summary(result)            # finite JSON only
        return result

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as the steady 3D kind writes them."""
        from . import results_common
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete thermal result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                arrays = dict(self.arrays(), result_format=self.result_format, field_layout=self.field_layout,
                              metadata_json=results_common.metadata_json(summary))
                for key, value in arrays.items():
                    a = np.asarray(value)
                    if a.dtype.kind in "iuf" and not np.isfinite(a).all():
                        raise ValueError(f"thermal raw array {key} must be finite")
                owned.write("fields.npz", lambda f: np.savez_compressed(f, **arrays))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def summary_transient3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if thermal3d.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    times = doc.si["study"]["time"]
    out = [f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: transient heat on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}",
           f"  initial_temperature {_authored(doc, f'{where}.initial_temperature', 'K')}; {len(times)} study times "
           f"from {times[0]:.12g} s to {times[-1]:.12g} s"]
    temperatures = {t: _authored(doc, f"{where}.prescribed_temperature.{t}")
                    for t in (p.get("prescribed_temperature") or {})}
    natural = sorted(set(p.get("inward_heat_flux") or {}) | set(p.get("convection") or {}))
    out.append(f"  prescribed_temperature {temperatures}; inward_heat_flux or convection on {natural}; "
               "other exterior faces insulated")
    source = p.get("heat_source_density")
    window = p.get("heat_source_window")
    out.append("  no heat_source_density" if source is None else
               "  heat_source_density given" + ("" if window is None else f", on from {window[0]:.12g} s to "
                                                                          f"{window[1]:.12g} s"))
    out.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=PHYSICS, types=frozenset({PHYSICS}), precedence=36,
    validate=validate_transient3d, run=run_transient3d, summary=summary_transient3d,
    result_types=(Transient3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for thermal.transient3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
