# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.transient3d``: transient heat on a ``3d`` geometry component (format 0.3).

The geometry, the mesh routes (``meshine.extrude`` for a lone slab ``layers`` component, otherwise
``build_mesh3d``: meshloom or meshloom's builder shapes) and the boundary selector rules are those of
``thermal.steady3d`` (``simcase.thermal3d``). Each region's ``thermal_conductivity`` and
``volumetric_heat_capacity`` come from ``materials.<m>``. The physics entry takes a uniform
``initial_temperature``, ``prescribed_temperature`` (constant, equal to the initial temperature),
``heat_source_density`` with an optional ``heat_source_window`` [t_on, t_off] whose ends are study
times, ``inward_heat_flux``, ``convection`` and ``radiation`` (``{name: {"emissivity",
"ambient_temperature"}}``, constants, as ``thermal.steady3d`` takes it); every other exterior face is
insulated. The study is ``{"type": "transient", "time": {"unit": "s", "values": [...]}}``. The solve is
``galerkin.transient_heat3d.solve_transient_heat_3d``; the result (``thermal.transient3d-result-v2``, or
``thermal.transient3d-result-v3`` with a nonempty ``radiation``) is saved as ``summary.json``,
``fields.npz``, ``model.json`` and ``log.txt``.
See docs/packages/simcase/thermal_transient3d.md.
"""

from __future__ import annotations

import time

import numpy as np

from . import anisotropic3d, thermal3d, thermal3d_natural
from .diagnostics import DocumentError, guarded_check
from .heat_range import add_range_note, add_time_note, diffusivities
from .registry import PhysicsKind, register

PHYSICS = "thermal.transient3d"
RESULT_FORMAT = "thermal.transient3d-result-v2"     # v2: outward_heat_rate_by_boundary splits shared nodes
#: the format of a result with radiation: v2 plus the radiation inputs and the outward radiative heat rate
RESULT_FORMAT_RADIATION = "thermal.transient3d-result-v3"
FIELD_LAYOUT = "thermal3d-transient-p1-node-tet-regions-v1"
ALLOWED_KEYS = frozenset({"type", "initial_temperature", "prescribed_temperature", "heat_source_density",
                          "heat_source_window", "inward_heat_flux", "convection", "radiation", "material_axes",
                          "check_resolution"})
#: the most study times a document takes, and the most temperature values (times x nodes) a run holds
MAXIMUM_TIMES = 200
MAXIMUM_VALUES = 20_000_000
NATURAL = thermal3d_natural.NATURAL
#: the natural-condition maps of a document with a nonempty radiation, and the words a refusal uses for each
NATURAL_RADIATING = {**NATURAL, "radiation": "Radiation"}
REACTION_SIGN = ("reaction_heat_rate: heat the prescribed-temperature constraint injects into the body; "
                 "outward_reaction_heat_rate = -sum(reaction_heat_rate)")
OUTWARD_SIGN = ("outward_*_heat_rate and outward_heat_rate_by_boundary: positive leaves the body; "
                "generated_heat_rate: positive enters the body")
BALANCE_EQUATION = ("heat_storage_rate = generated_heat_rate + sum(reaction_heat_rate) - outward_prescribed_heat_rate "
                    "- outward_convective_heat_rate; heat_rate_imbalance is the left side minus the right side")
BALANCE_EQUATION_RADIATION = ("heat_storage_rate = generated_heat_rate + sum(reaction_heat_rate) - "
                              "outward_prescribed_heat_rate - outward_convective_heat_rate - "
                              "outward_radiative_heat_rate; heat_rate_imbalance is the left side minus the right side")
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
    "outward_radiative_heat_rate": ("outward_radiative_heat_rate", "nodes", "time[1:]", None),   # with radiation only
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
    # surface radiation, constants as thermal.steady3d takes them (an emissivity outside [0, 1] and an
    # ambient temperature at or below 0 K are refused by the reader's quantity ranges)
    p = "physics.*{" + PHYSICS + "}"
    out += [{"pattern": f"{p}.radiation", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.radiation.*", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.radiation.*.emissivity", "kind": "quantity", "quantity": "emissivity",
             "forms": ["BD", "AV"], "required": True},
            {"pattern": f"{p}.radiation.*.ambient_temperature", "kind": "quantity", "quantity": "ambient_temperature",
             "forms": ["QS", "AV"], "required": True}]
    out.append({"pattern": f"{p}.check_resolution", "kind": "bool"})
    return tuple(out + anisotropic3d.physics_slots(p))


def natural_groups(p) -> dict:
    """The natural-condition maps an SI physics entry is checked and tagged with: ``NATURAL``, plus
    ``radiation`` when it is nonempty (an empty object is the same as an absent key)."""
    return NATURAL_RADIATING if p.get("radiation") else NATURAL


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
    from .thermal_nonlinear import ENCLOSURE, refuse_enclosure
    refuse_enclosure(p, path, _refuse, "the transient solve does not take it")
    extra = sorted(set(p) - ALLOWED_KEYS - {ENCLOSURE})          # an empty object is an absent key
    if extra:
        _refuse(f"{PHYSICS} does not take {extra[0]}; it takes "
                f"{', '.join(sorted(ALLOWED_KEYS - {'type'}))}", f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    if "check_resolution" in p and not isinstance(p["check_resolution"], bool):
        _refuse(f"{path}.check_resolution: expected true or false, got {p['check_resolution']!r}",
                f"{path}.check_resolution", "E-VALUE-FORM")
    return name, p, path


def _check_name(plan, comp, key, where, label):
    """A boundary name of one of the three condition maps, by thermal.steady3d's selector rules."""
    try:
        if plan.route == "extrude":
            if key not in thermal3d.EXTRUDE_TAGS:
                _refuse(f"no tag of that name on the extrude route; expected one of "
                        f"{thermal3d.plain(thermal3d.EXTRUDE_TAGS)}", where, "E-SELECTION-UNKNOWN")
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
        _refuse(f'required by {PHYSICS} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"{PHYSICS} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    if "initial_temperature" not in p:
        _refuse(f'required by {PHYSICS} (for example "300 K")',
                f"{path}.initial_temperature", "E-KEY-MISSING")
    times = study_times(doc)
    plan = thermal3d._plan(doc)
    comp = doc.component
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"region {region} names material {mname}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        for key in ("thermal_conductivity", "volumetric_heat_capacity"):
            if key not in materials[mname]:
                _refuse(thermal3d.property_missing(key, mname, region, PHYSICS), f"{where}.{key}",
                        "E-PROPERTY-MISSING")
    anisotropic3d.check_axes(doc, plan, path, directional=anisotropic3d.check_conductivity(doc, plan, path),
                             records=False, turns="a thermal_conductivity of three values")
    initial = float(p["initial_temperature"])
    prescribed = p.get("prescribed_temperature") or {}
    for key, value in prescribed.items():
        where = f"{path}.prescribed_temperature.{key}"
        _check_name(plan, comp, key, where, "Fixed temperature")
        if float(value) != initial:
            _refuse(f"Initial temperature {_authored(doc, f'{path}.initial_temperature', 'K')} differs from Fixed "
                    f"temperature {_authored(doc, where, 'K')} on {key}; at t = 0 they must agree.", where)
    named = set(prescribed)
    for kind, label in natural_groups(p).items():
        for key in p.get(kind) or {}:
            where = f"{path}.{kind}.{key}"
            _check_name(plan, comp, key, where, label)
            if key in prescribed:
                _refuse(f"{where}: {key} has a fixed temperature; a {label.lower()} cannot act on a fully "
                        "prescribed-temperature face", where)
            named.add(key)
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        thermal3d.source_keys(comp, plan.route, set(plan.regions), plan.complex, source, path)
    window = p.get("heat_source_window")
    if window is not None:
        where = f"{path}.heat_source_window"
        if window[0] is None:
            _refuse('a source window is [t_on, t_off], both times, for example ["1 s", "3 s"]',
                    f"{where}[0]", "E-VALUE-FORM")
        if source is None:
            _refuse(f"{where}: a source window needs heat_source_density", where)
        authored = doc.authored(where) or window
        grid = {float(t) for t in times}
        for i, t in enumerate(window):
            if float(t) not in grid:
                _refuse(f"Source window end {authored[i]} is not a study time; add it to study.time.",
                        f"{where}[{i}]")
    # galerkin's own factorization cache run over the times: before a mesh exists it cannot know
    # whether any node is free, so the solve builds "up to" that many (none if every node is fixed).
    from galerkin.transient_heat3d import transient_heat_3d_factorization_plan
    counts = transient_heat_3d_factorization_plan(time=np.asarray(times, dtype=float))
    if counts.step_size_groups > 1:
        found = Diagnostic("I-STEP-SIZES", "study.time",
                           f"{counts.step_size_groups} distinct step sizes (sizes that differ only by rounding "
                           f"count as one); the solve builds up to {counts.factorizations} factorizations and "
                           f"keeps at most {counts.held_at_most} at a time")
        if not any(d.code == found.code for d in doc.diagnostics):
            doc.diagnostics.append(found)
    for tag, what in thermal3d.open_tags(plan, comp, named, path):
        where = f"{path}.prescribed_temperature.{tag}"
        found = Diagnostic("I-DEFAULT-BOUNDARY", where, f"{what} has no condition: it is insulated")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- solving

def solver_inputs(doc, mesh, built):
    """``(solver mesh, keyword arguments of solve_transient_heat_3d, fixed nodes by key, natural faces)``."""
    name, p = next(iter(doc.si["physics"].items()))
    materials = doc.si["materials"]
    table = thermal3d._region_materials(doc, mesh)
    kappa = anisotropic3d.conductivities(doc, table)
    capacity = {r: float(materials[m]["volumetric_heat_capacity"]) for r, m in table.items()}
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        source = thermal3d.source_density(doc, mesh, built, source, f"physics.{name}")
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
    solver_mesh, faces_of = thermal3d_natural.natural(doc, mesh, built, groups=natural_groups(p))
    flux = {k: float(v) for k, v in (p.get("inward_heat_flux") or {}).items()}
    conv = {k: (float(c["heat_transfer_coefficient"]), float(c["ambient_temperature"]))
            for k, c in (p.get("convection") or {}).items()}
    times = np.array(doc.si["study"]["time"], dtype=float)
    kwargs = {"thermal_conductivity": kappa, "volumetric_heat_capacity": capacity, "time": times,
              "initial_temperature": np.full(mesh.num_nodes, float(p["initial_temperature"])),
              "prescribed_temperature": fixed, "heat_source_density": source,
              "inward_heat_flux": flux or None, "convection": conv or None}
    if p.get("radiation"):                      # absent or empty: galerkin is called as before
        from .thermal_nonlinear import nonlinear_inputs
        kwargs["radiation"] = nonlinear_inputs({"radiation": p["radiation"]})["radiation"]
    return solver_mesh, kwargs, by_key, faces_of


def check_size(doc, mesh):
    """Refuse, before solving, a run whose temperature history (times x nodes) exceeds the limit."""
    s, n = len(doc.si["study"]["time"]), int(mesh.num_nodes)
    if s * n > MAXIMUM_VALUES:
        _refuse(f"{s} times × {n:,} nodes = {s * n:,} temperature values; the limit is {MAXIMUM_VALUES:,}. "
                "Use fewer study times or a larger mesh.element_size.", "study.time", "E-MESH-ESTIMATE")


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
    ``simcase.run``'s, bit for bit, with no mesh time. A mesh of the other route, and
    one of another body than the component's, is refused (``thermal3d._accept``)."""
    doc.validate()
    if doc.sole_physics()[1].get("type") != PHYSICS:
        raise DocumentError(f"solve_transient_thermal3d takes a {PHYSICS} document", path="physics",
                            code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = thermal3d._accept(doc, mesh, builder="build_thermal3d_mesh")
    return _solve(doc, mesh, route, built, 0.0, verbose)


def conductivity_of(doc, mesh, arguments):
    """``f(temperature of the cells (T,)) -> (T,) or (T, 3, 3)`` W/(m K): the conductivity of each cell of ``arguments``."""
    from .thermal_conductivity_table import is_table, table_arrays
    regions, table = np.asarray(mesh.regions), thermal3d._region_materials(doc, mesh)
    given = arguments["thermal_conductivity"]
    written = {r: doc.si["materials"][table[r]]["thermal_conductivity"] for r in mesh.region_names if r in table}
    tables = {r: table_arrays(k) for r, k in written.items() if is_table(k)}
    plain = {r: np.asarray(given[r], dtype=float) for r in mesh.region_names if r in written and r not in tables}
    directional = any(k.ndim for k in plain.values())

    def at(temperature):
        out = np.zeros((len(regions), 3, 3) if directional else len(regions))
        for i, r in enumerate(mesh.region_names):
            cells = regions == i
            k = np.interp(temperature[cells], *tables[r]) if r in tables else plain.get(r, np.array(0.0))
            out[cells] = (np.multiply.outer(k, np.eye(3)) if k.ndim < 2 else k) if directional else k
        return out
    return at


def last_step_source(mesh, kwargs, solution):
    """``(t_N, f_N (T,), s (T, 4))`` W/m^3 of the last step of backward Euler: the last time, the source of that step in
    each tetrahedron, and the heat stored over it, s = -rho c (T_N - T_{N-1}) / dt at each tetrahedron's vertices (in the
    order of ``mesh.tets``), linear inside it."""
    times = np.asarray(solution.time, dtype=float)
    T = np.asarray(solution.temperature, dtype=float)
    cells = np.asarray(mesh.tets, dtype=int)
    capacity = np.array([kwargs["volumetric_heat_capacity"][r] for r in mesh.region_names])[np.asarray(mesh.regions)]
    stored = -capacity[:, None] * ((T[-1] - T[-2]) / (times[-1] - times[-2]))[cells]
    generated = np.array(per_cell(mesh, kwargs.get("heat_source_density"), 0.5 * (times[-1] + times[-2])), dtype=float)
    return float(times[-1]), generated, stored


@guarded_check("The element size")
def flag_last_step(doc, mesh, built, solver_mesh, kwargs, solution) -> None:
    """``W-HEAT-RESOLUTION`` of ``thermal.steady3d`` on the last step of the run, the heat stored over that step taken off
    the source (linear inside each tetrahedron). It judges the mesh, not the step: the rate is the run's own.
    ``W-SOURCE-RESOLUTION`` is not made here: it does not read a source per tetrahedron or per vertex."""
    from . import heat_resolution3d
    if len(solution.time) < 2:
        return
    name, entry = next(iter(doc.si["physics"].items()))
    t_last, generated, stored = last_step_source(solver_mesh, kwargs, solution)
    arguments = {key: kwargs[key] for key in ("thermal_conductivity", "inward_heat_flux", "convection", "radiation")
                 if kwargs.get(key) is not None}
    arguments["heat_source_density"] = generated
    temperature = np.asarray(solution.temperature, dtype=float)[-1]
    heat_resolution3d.flag(doc, solver_mesh, arguments, temperature, lambda: thermal3d.prescribed_faces(doc, mesh, built),
                           dict(entry.get("prescribed_temperature") or {}), entry.get("check_resolution", True),
                           last_time=(t_last, float(entry["initial_temperature"]), stored))


def per_cell(mesh, source, midpoint):
    """(T,) W/m^3 of the ``heat_source_density`` of galerkin's transient solve in the interval of ``midpoint``."""
    value = source(midpoint) if callable(source) else source
    if isinstance(value, dict):
        value = np.array([float(value.get(r, 0.0)) for r in mesh.region_names])[np.asarray(mesh.regions)]
    return np.broadcast_to(np.asarray(0.0 if value is None else value, dtype=float), (mesh.num_tets,))


def _solve(doc, mesh, route, built, t_mesh, verbose, given=None, switches=None, mesh_check=True):
    """``given``: further arguments of galerkin's solve, the heat of a current that a multiphysics document couples in;
    ``switches``: the times at which that heat is switched (the document's own window when None); ``mesh_check`` False
    leaves out the mesh check of the last step (``flag_last_step``), for a kind that has not been judged with it."""
    from galerkin.transient_heat3d import solve_transient_heat_3d
    name, _p = doc.sole_physics()
    doc.diagnostics.extend(thermal3d.mesh_diagnostics(doc, mesh, route, built))
    check_size(doc, mesh)
    t0 = time.perf_counter()
    solver_mesh, kwargs, by_key, faces_of = solver_inputs(doc, mesh, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    from galerkin.thermal3d import HeatNewtonError
    from .thermal_conductivity_table import input_refusal
    refusal = input_refusal(kwargs, thermal3d._region_materials(doc, solver_mesh), doc.si.get("materials") or {},
                            solver_mesh)
    if refusal is not None:
        raise refusal
    times = [float(t) for t in kwargs.get("time", ())]
    given = dict(given or {})
    from . import heat_contact
    conducts = conductivity_of(doc, solver_mesh, kwargs)
    watch, sources = heat_contact.Watch(solver_mesh, thermal3d.prescribed_faces(doc, mesh, built), conducts(
        np.full(solver_mesh.num_tets, kwargs["initial_temperature"][0])), kwargs), []
    if watch and "interval_iteration" in given:            # the heat that a loop ends with in each interval
        iteration = given["interval_iteration"]

        def remembering(index, start, attempt):
            def noted(density):
                sources[index:] = [density]
                return attempt(density)
            return iteration(index, start, noted)
        given["interval_iteration"] = remembering
    try:
        solution = solve_transient_heat_3d(solver_mesh, **{**kwargs, **given})
    except DocumentError:                              # of the coupled current
        raise
    except HeatNewtonError as exc:
        from .thermal_conductivity_table import bound_words, is_table, range_refusal
        from .thermal_nonlinear import newton_refusal
        materials = doc.si.get("materials") or {}
        tables = any(is_table(r.get("thermal_conductivity")) for r in materials.values() if isinstance(r, dict))
        regions = thermal3d._region_materials(doc, solver_mesh)
        raise (range_refusal(exc, regions, materials, solver_mesh, times, **bound_words(doc, name, PHYSICS, bool(given)))
               or newton_refusal(name, PHYSICS, exc, tables=tables)) from exc
    except ValueError as exc:
        from .thermal_conductivity_table import bound_words, range_refusal
        refusal = range_refusal(exc, thermal3d._region_materials(doc, solver_mesh), doc.si.get("materials") or {},
                                solver_mesh, times, **bound_words(doc, name, PHYSICS, bool(given)))
        raise (refusal or thermal3d.solver_refusal(name, PHYSICS, exc)) from exc
    t_solve = time.perf_counter() - t0
    if watch:
        written = given.get("heat_source_density", kwargs.get("heat_source_density"))
        capacity = np.array([kwargs["volumetric_heat_capacity"][r] for r in solver_mesh.region_names])[np.asarray(solver_mesh.regions)]
        watch.history(doc, solution, conducts, capacity,
                      (lambda k: sources[k]) if sources else lambda k: per_cell(solver_mesh, written, 0.5 * (times[k] + times[k + 1])))
    from . import conductivity_resolution, convection_corner
    convection_corner.flag(doc, solver_mesh, kwargs, solution.temperature)
    # the steady measure of a conductivity the elements cannot follow, on the last stored time
    conductivity_resolution.flag(doc, solver_mesh, kwargs, np.asarray(solution.temperature)[-1],
                                 thermal3d._region_materials(doc, solver_mesh))
    if mesh_check and not given:
        flag_last_step(doc, mesh, built, solver_mesh, kwargs, solution)
    elif mesh_check:                                       # a coupled source is its chain's to check: said in one line
        from physmat.units import Diagnostic
        from .diagnostics import report_late
        from .heat_resolution import SKIPPED
        report_late(doc, Diagnostic(SKIPPED, f"physics.{doc.sole_physics()[0]}", (
            "the mesh was not checked against quadratic elements: its heat source is brought in by a multiphysics "
            "coupling. Compare a run on a mesh refined once more, with half the element size")))
    from galerkin.transient_heat3d import uniform_shift_terms
    from .transient_checks import check_transient_result
    shift = {k: kwargs[k] for k in ("thermal_conductivity", "volumetric_heat_capacity", "prescribed_temperature",
                                    "convection")}
    # the level-error scale takes constant k: a temperature table's smallest k, which gives the smallest
    # fixed coupling and so the strictest check
    from .thermal_conductivity_table import is_table, table_arrays
    k_of = {r: doc.si["materials"][m]["thermal_conductivity"]
            for r, m in thermal3d._region_materials(doc, solver_mesh).items()}
    shift["thermal_conductivity"] = {r: (float(table_arrays(k_of[r])[1].min()) if is_table(k_of.get(r)) else k)
                                     for r, k in kwargs["thermal_conductivity"].items()}
    capacity, convective, coupling = uniform_shift_terms(solver_mesh, **shift)
    rates = [np.asarray(getattr(solution, k)).sum(axis=1) for k in
             ("heat_storage_rate", "generated_heat_rate", "reaction_heat_rate", "outward_prescribed_heat_rate",
              "outward_convective_heat_rate")]
    storage, generated, reaction, prescribed, convected = rates
    imbalance = storage - generated - reaction + prescribed + convected
    if "radiation" in kwargs:
        imbalance = imbalance + np.asarray(solution.outward_radiative_heat_rate).sum(axis=1)
    check_transient_result(name, solution.time, solution.temperature, mesh.nodes,
                           imbalance=imbalance,
                           level_rate=capacity / np.diff(np.asarray(solution.time, dtype=float)) + convective + coupling)
    result = Transient3DRunResult(doc, mesh, solution, route, kwargs, by_key, faces_of,
                                  {"mesh": t_mesh, "solve": t_solve}, built)
    T = solution.temperature
    entry = next(iter(doc.si["physics"].values()))
    add_range_note((doc,), {**entry, "heat_source_density": 1.0} if given else entry, solution.time, T, solver_mesh.nodes, solver_mesh.tets,
                   diffusivities(doc.si["materials"], thermal3d._region_materials(doc, solver_mesh), solver_mesh))
    add_time_note((doc,), next(iter(doc.si["physics"].values())), solution.time, T, solver_mesh.nodes,
                  diffusivities(doc.si["materials"], thermal3d._region_materials(doc, solver_mesh), solver_mesh),
                  list(kwargs.get("prescribed_temperature") or {}), switches=switches)
    printed = [doc.summary(),
               f"transient heat: {len(solution.time)} times, {mesh.num_nodes} nodes; temperature "
               f"{T.min():.6g} K to {T.max():.6g} K; stored heat {solution.stored_heat[0]:.6g} J to "
               f"{solution.stored_heat[-1]:.6g} J"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


# ----------------------------------------------------------------------------- the result

NOT_FINITE = "the gross heat rate is not finite (inputs near the limits of a double)"


def _terms(storage, generated, reaction, prescribed, convective, radiative=None):
    return [np.asarray(a, dtype=float) for a in (storage, generated, reaction, prescribed, convective)
            + (() if radiative is None else (radiative,))]


def _gross(terms) -> float:
    gross = float(np.max(sum(np.abs(t).sum(axis=1) for t in terms), initial=0.0))
    if not np.isfinite(gross):
        raise ValueError(NOT_FINITE)
    return gross


def _relative(terms, gross):
    s, g, r, p, c, *radiated = (t.sum(axis=1) for t in terms)
    imbalance = s - g - r + p + c
    for rate in radiated:                               # the outward radiative rate, when given
        imbalance = imbalance + rate
    if gross == 0.0:
        return np.zeros_like(imbalance)
    return np.abs(imbalance) / gross


def largest_gross_heat_rate(storage, generated, reaction, prescribed, convective, radiative=None) -> float:
    """D (W): per interval, the sum over nodes of |storage| + |generated| + |reaction| + |prescribed| +
    |convective| (+ |radiative| when the outward radiative rate is given; the per-node rates, shape
    (S-1, N)); the maximum over intervals. 0 for no interval; ``ValueError`` when it is not finite (rates
    near the limits of a double, which no document reaches)."""
    return _gross(_terms(storage, generated, reaction, prescribed, convective, radiative))


def relative_conservation_residual(storage, generated, reaction, prescribed, convective, radiative=None):
    """The ledger's relative residual per interval, from the per-node rates (W, shape (S-1, N)) of the
    five terms, or six with ``radiative`` (the outward radiative rate, added to the imbalance and to D as the
    convective rate is):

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
    terms = _terms(storage, generated, reaction, prescribed, convective, radiative)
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

    #: how ``outward_heat_rate_by_boundary`` reads a fixed name that shares an edge (``thermal3d.heat_rates_by_name``)
    heat_rate_rule = thermal3d.HEAT_RATE_RULE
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
    def radiating(self) -> bool:
        """Whether the document gives a nonempty radiation (the result is then ``RESULT_FORMAT_RADIATION``)."""
        return "radiation" in self.inputs

    @property
    def result_format(self):
        return RESULT_FORMAT_RADIATION if self.radiating else RESULT_FORMAT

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
        if self.radiating:
            out["outward_radiative_heat_rate"] = np.asarray(s.outward_radiative_heat_rate, dtype=float)
        return out

    def outward_heat_rate_by_boundary(self) -> dict:
        """W per interval, positive out of the body: minus the reaction on the nodes of each
        ``prescribed_temperature`` key (keys that share nodes split them: ``thermal3d.heat_rates_by_name``), -q A on
        each ``inward_heat_flux`` name, h (integral of T dA - T_a A) at the interval end on each
        ``convection`` name and emissivity sigma (integral of T^4 dA - T_a^4 A) at the interval end on each
        ``radiation`` name (T the linear interpolant on each face, integrated exactly: A/15 times the sum of
        the fourth-degree monomials of the three nodal temperatures)."""
        _name, p = next(iter(self.doc.si["physics"].items()))
        reaction = np.asarray(self.solution.reaction_heat_rate)
        T = np.asarray(self.solution.temperature)[1:]
        out = {key: -rate for key, rate in
               thermal3d.fixed_heat_rates(self.doc, self.mesh, self.built, self.by_key, reaction).items()}
        nodes = np.asarray(self.mesh.nodes)
        for (kind, key), faces in self.faces_of.items():
            pts = nodes[faces]
            area = 0.5 * np.linalg.norm(np.cross(pts[:, 1] - pts[:, 0], pts[:, 2] - pts[:, 0]), axis=1)
            if kind == "inward_heat_flux":
                rate = np.full(len(T), -float(p[kind][key]) * float(area.sum()))
            elif kind == "radiation":
                from scipy.constants import Stefan_Boltzmann
                emissivity, ambient = (float(p[kind][key][k]) for k in ("emissivity", "ambient_temperature"))
                a, b, c = (T[:, faces[:, i]] for i in range(3))             # (S-1, F) each
                quartic = (a ** 4 + b ** 4 + c ** 4 + a ** 3 * (b + c) + b ** 3 * (a + c) + c ** 3 * (a + b)
                           + a * a * b * b + a * a * c * c + b * b * c * c + a * b * c * (a + b + c)) / 15.0
                rate = emissivity * Stefan_Boltzmann * (quartic @ area - ambient ** 4 * float(area.sum()))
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
        radiative = np.asarray(s.outward_radiative_heat_rate).sum(axis=1) if self.radiating else None
        if radiative is not None:
            imbalance = imbalance + radiative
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
                  "materials": results_common.material_summary(materials),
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
        if self.radiating:
            from .thermal_nonlinear import summary_inputs
            result.update(summary_inputs({"radiation": p["radiation"]}, vo))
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
        outward = prescribed + convective - reaction
        if radiative is not None:
            outward = outward + radiative
        result["outward_heat_rate"] = ta(outward.tolist(), "outward_heat_rate")
        result["outward_heat_rate_by_boundary"] = {key: ta(np.asarray(v).tolist(), "outward_heat_rate")
                                                   for key, v in self.outward_heat_rate_by_boundary().items()}
        result["outward_reaction_heat_rate"] = ta((-reaction).tolist(), "outward_reaction_heat_rate")
        result["outward_prescribed_heat_rate"] = ta(prescribed.tolist(), "outward_prescribed_heat_rate")
        result["outward_convective_heat_rate"] = ta(convective.tolist(), "outward_convective_heat_rate")
        if radiative is not None:
            result["outward_radiative_heat_rate"] = ta(radiative.tolist(), "outward_radiative_heat_rate")
        result["heat_rate_imbalance"] = ta(imbalance.tolist(), "heat_rate_imbalance")
        terms = _terms(*(getattr(s, k) for k in ("heat_storage_rate", "generated_heat_rate", "reaction_heat_rate",
                                                 "outward_prescribed_heat_rate", "outward_convective_heat_rate")),
                       s.outward_radiative_heat_rate if self.radiating else None)
        gross = _gross(terms)                           # D once for the key and its own entry
        result["relative_conservation_residual"] = ta(_relative(terms, gross).tolist(),
                                                      "relative_conservation_residual")
        result["largest_gross_heat_rate"] = vo(gross, "largest_gross_heat_rate")
        result.update({"reaction_sign": REACTION_SIGN, "outward_sign": OUTWARD_SIGN,
                       "balance_equation": BALANCE_EQUATION_RADIATION if self.radiating else BALANCE_EQUATION,
                       "stored_heat_definition": STORED_HEAT_DEFINITION,
                       "save_fields": doc.si["results"]["save_fields"]})
        from .thermal_conductivity_table import describe, is_table
        tables = {m: describe(materials[m]["thermal_conductivity"]) for m in sorted(set(table.values()))
                  if is_table(materials[m].get("thermal_conductivity"))}
        if tables:
            result["thermal_conductivity_model"] = tables
            result["newton_residuals"] = [[float(r) for r in step] for step in (s.newton_residuals or ())]
        result.update(anisotropic3d.summary_entries(
            doc, table, anisotropic3d.directional_regions(doc, table, "thermal_conductivity")))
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
                    if a.dtype.kind in "iuf" and not np.isfinite(a).all() and key not in getattr(
                            self, "unbounded_arrays", ()):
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
           f"from {times[0]:.6g} s to {times[-1]:.6g} s"]
    temperatures = thermal3d.plain(f"{t} {thermal3d.authored_entry(doc, f'{where}.prescribed_temperature', t)}"
                                   for t in (p.get("prescribed_temperature") or {}))
    natural = thermal3d.plain(sorted(set(p.get("inward_heat_flux") or {}) | set(p.get("convection") or {})))
    out.append(f"  prescribed_temperature {temperatures}; inward_heat_flux or convection on {natural}; "
               "other exterior faces insulated")
    if p.get("radiation"):
        out.append(f"  radiation on {thermal3d.plain(p['radiation'])}")
    source = p.get("heat_source_density")
    window = p.get("heat_source_window")
    out.append("  no heat_source_density" if source is None else
               "  heat_source_density given" + ("" if window is None else f", on from {window[0]:.6g} s to "
                                                                          f"{window[1]:.6g} s"))
    out += anisotropic3d.conductivity_lines(doc)
    out.append(f"  result: {RESULT_FORMAT_RADIATION if p.get('radiation') else RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    return "\n".join(out)


def _coupling_solve(state, inputs, verbose):
    raise RuntimeError("thermal.transient3d is solved by the transient study of a multiphysics document")


def _coupling_check(view, name, coupled, materials):
    """``thermal.steady3d``'s checks: one heat source, and no conductivity given as a table of the temperature."""
    for found in thermal3d._coupling_check(view, name, coupled, materials):
        yield found


def _coupling():
    """``thermal.transient3d`` in a multiphysics document, where a transient study solves it (``multiphysics_transient``)."""
    from .multiphysics import CouplingHook
    return CouplingHook(prepare=thermal3d._coupling_prepare, solve=_coupling_solve, check=_coupling_check,
                        outputs=frozenset({"temperature"}), as_sent=frozenset({"heat_source_density"}))


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=PHYSICS, types=frozenset({PHYSICS}), precedence=36,
    validate=validate_transient3d, run=run_transient3d, summary=summary_transient3d,
    result_types=(Transient3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for thermal.transient3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True, coupling=_coupling()))


# ----------------------------------------------------------------------------- a mesh-level solve

def solve_transient_heat3d(mesh, time, initial_temperature, prescribed_temperature, thermal_conductivity,
                           volumetric_heat_capacity, heat_source_density=None, inward_heat_flux=None,
                           convection=None, interval_iteration=None):
    """Transient heat on ``mesh`` (``mesh3d_from_mesher``, metres): backward Euler on the times ``time``
    (s, increasing), from ``initial_temperature`` (K, one value per node), with a fixed temperature in K
    per node (``prescribed_temperature``; the initial temperature of a fixed node must equal it), a
    conductivity (W/(m K)) and a volumetric heat capacity (J/(m³ K)) per region, an optional heat source
    density (W/m³: a number, one per region or one per tetrahedron) and an optional inward heat flux
    (W/m²) and convection (h in W/(m² K), ambient in K) per boundary name; faces without data are
    insulated. Studio's CAD transient routes solve every body of a model with this.

    The solve is galerkin's ``transient_heat3d.solve_transient_heat_3d``; its temperature history is
    then checked as ``thermal.transient3d`` checks it (``transient_checks``): every value finite and above
    0 K, and each interval's energy balance, whose imbalance over the heat rate that raises every free
    node by 1 K (``uniform_shift_terms``) is the interval's level error in K. Returns ``(solution,
    solver_version, level_error)``: galerkin's solution (``time``, ``temperature``, ``stored_heat`` and the
    per-node rate histories), galerkin's version and the level error of each interval (K, shape (S - 1,)).
    A history that is not finite or reaches 0 K raises ``ValueError``; an interval whose level error
    exceeds ``transient_checks.BALANCE_BOUND`` (1e-6) times the largest absolute temperature raises
    ``ValueError`` with ``balance_error`` (that ratio for the worst interval) and ``interval`` (the first
    interval over the bound, from 0).

    ``interval_iteration`` (without ``heat_source_density``) is galerkin's: each interval's source is chosen by
    the callback's attempts against the solve's own factorizations, one per step size, as the coupled loops of
    ``coupled3d`` use it; the checks then run once, on the accepted intervals."""
    from galerkin import __version__ as solver_version
    from galerkin.transient_heat3d import solve_transient_heat_3d
    extra = {} if interval_iteration is None else dict(interval_iteration=interval_iteration)
    solution = solve_transient_heat_3d(mesh, thermal_conductivity=thermal_conductivity,
                                       volumetric_heat_capacity=volumetric_heat_capacity, time=time,
                                       initial_temperature=initial_temperature,
                                       prescribed_temperature=prescribed_temperature,
                                       heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux,
                                       convection=convection, **extra)
    return solution, solver_version, _checked(mesh, solution, thermal_conductivity, volumetric_heat_capacity,
                                              prescribed_temperature, convection)


def _iterated_heat3d(mesh, time, initial_temperature, prescribed_temperature, thermal_conductivity,
                     volumetric_heat_capacity, interval_iteration, inward_heat_flux=None, convection=None):
    """``solve_transient_heat3d`` with ``interval_iteration`` (the coupled loops of coupled3d)."""
    return solve_transient_heat3d(mesh, time, initial_temperature, prescribed_temperature, thermal_conductivity,
                                  volumetric_heat_capacity, inward_heat_flux=inward_heat_flux, convection=convection,
                                  interval_iteration=interval_iteration)


def _checked(mesh, solution, thermal_conductivity, volumetric_heat_capacity, prescribed_temperature, convection):
    """The checks of ``solve_transient_heat3d`` on a solution; the level error of each interval."""
    from galerkin.transient_heat3d import uniform_shift_terms
    from .transient_checks import BALANCE_BOUND
    T = np.asarray(solution.temperature, dtype=float)
    if not np.isfinite(T).all():
        raise ValueError("the solved temperature is not finite; use shorter intervals or check the inputs")
    if float(T.min()) <= 0.0:
        raise ValueError(f"the solved temperature falls to {float(T.min()):.6g} K; check the heat leaving the body")
    capacity, convective, coupling = uniform_shift_terms(
        mesh, thermal_conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
        prescribed_temperature=prescribed_temperature, convection=convection)
    storage, generated, reaction, prescribed, convected = (np.asarray(getattr(solution, k), dtype=float).sum(axis=1)
                                                           for k in ("heat_storage_rate", "generated_heat_rate",
                                                                     "reaction_heat_rate",
                                                                     "outward_prescribed_heat_rate",
                                                                     "outward_convective_heat_rate"))
    rate = capacity / np.diff(np.asarray(solution.time, dtype=float)) + convective + coupling
    level = np.abs(storage - generated - reaction + prescribed + convected) / np.where(rate > 0.0, rate, np.inf)
    largest = float(np.max(np.abs(T)))
    over = np.flatnonzero(level > BALANCE_BOUND * largest)
    if over.size:
        exc = ValueError(f"the energy balance of interval {int(over[0])} leaves a temperature level error of "
                         f"{float(level[over[0]]):.6g} K, over {BALANCE_BOUND:g} of the largest temperature")
        exc.balance_error = float(level.max()) / largest
        exc.interval = int(over[0])
        raise exc
    return level
