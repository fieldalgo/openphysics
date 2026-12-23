# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.state_space3d``: a small state-space model of a vibrating ``3d`` component (format 0.3).

Geometry, mesh routes, boundary names, materials and ``supports`` are those of ``mechanics.harmonic3d``. The entry adds
rigid ``interfaces`` (each gives six forces in and six motions out), named ``inputs`` (``traction``, ``body_force``), named
``outputs`` (``displacement`` at a point) and the ``frequency_limit`` the model must serve: the run finds how many modes that
takes. The reduction is ``galerkin.structural_state_space3d.reduce_structure_3d``; the result
(``mechanics.state_space3d-result-v1``) holds ``summary.json`` and the model files of ``thermal.state_space3d``.
See docs/packages/simcase/state_space3d.md.
"""

from __future__ import annotations

import time
import warnings

import numpy as np

from . import mechanics3d as m3
from . import state_space_documents as ssd
from . import thermal3d as t3
from . import thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .thermal_state_space3d import FIELD_LAYOUT

PHYSICS = "mechanics.state_space3d"
RESULT_FORMAT = "mechanics.state_space3d-result-v1"
#: the most displacement components (3 x every node): a solid quadratic cube of 46,875 takes 6 minutes and 3.2 GB on one
#: core, and one of 73,167 does not fit in 10 GB
MAXIMUM_UNKNOWNS = 50_000
#: the search for the number of modes starts with this many and doubles
FIRST_MODES, MAXIMUM_MODES = 5, 200
#: an estimated error of a pair of input and output above this is a warning
ERROR_NOTICE = 0.01
DAMPING = ("mass_proportional_damping_coefficient", "stiffness_proportional_damping_coefficient", "modal_damping_ratio")
INPUT_KEYS = {"traction": (("boundary", "direction"), (), ()), "body_force": (("direction",), ("region",), ())}
OUTPUT_KEYS = {"displacement": (("position", "direction"), (), ())}


def _slots():
    p = "physics.*{" + PHYSICS + "}"
    face, entry, record = f"{p}.interfaces.*", f"{p}.inputs.*", f"{p}.outputs.*"
    varies = "a load that varies is an input here: give inputs.<name> of type {}"

    def optional(key):
        return ssd.member(p, key, default={}, default_reason=f"structural default: no {key}")

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           optional("supports"), {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
           optional("interfaces"), {"pattern": face, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{face}.boundary", "kind": "string", "required": True},
           ssd.slot(face, "position", "position", ("SL",)),
           optional("inputs"), {"pattern": entry, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{entry}.type", "kind": "enum", "values": list(INPUT_KEYS), "required": True,
            "refused_values": {"prescribed_displacement": "a motion is not an input; an interface takes forces and "
                                                          "gives motions", "force": "point loads are not supported; "
                               "give an interface, whose force_x acts at its position, or a traction"}},
           {"pattern": f"{entry}.boundary", "kind": "string"}, {"pattern": f"{entry}.region", "kind": "string"},
           ssd.slot(entry, "direction", "load_direction", ("SL",)),
           optional("outputs"), {"pattern": record, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{record}.type", "kind": "enum", "values": list(OUTPUT_KEYS), "required": True,
            "refused_values": {"stress": "the model gives motions; rebuild the field in Python for a stress"}},
           ssd.slot(record, "position", "position", ("SL",)), ssd.slot(record, "direction", "load_direction", ("SL",)),
           ssd.slot(p, "frequency_limit", "frequency", required=True),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS), "default": 2,
            "default_reason": "linear tetrahedra are far too stiff in bending"},
           {"pattern": f"{p}.accept", "kind": "accept"},
           ssd.refused(p, "mode_count", "give frequency_limit, the highest frequency you need; the run finds the modes"),
           ssd.refused(p, "traction", varies.format("traction")), ssd.refused(p, "gauge_pressure", varies.format("traction")),
           ssd.refused(p, "body_force_density", varies.format("body_force")),
           ssd.refused(p, "frequency", "give frequency_limit; responses at frequencies are computed on the model")]
    out += [ssd.slot(p, key, key, ("BD", "AV") if key == "modal_damping_ratio" else ("QS", "AV"), default=None,
                     default_reason="absent: none") for key in DAMPING]
    out += [ssd.refused(p, key, f"{PHYSICS} takes it from materials.<m>") for key in m3.MODES_KEYS]
    out.append({"pattern": "materials.*", "kind": "override", "library": "none", "reads": {PHYSICS: list(m3.MODES_KEYS)}})
    return tuple(out + ssd.results_slots(PHYSICS))


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{PHYSICS} takes a 3d component")
    return None


def _vector(record, key, where):
    if key in record and len(record[key]) != 3:
        ssd.refuse(f"a {key} has three components", f"{where}.{key}", "E-VALUE-FORM")


def validate_state_space3d(doc) -> None:
    _name, p, path = ssd.check_document(doc, PHYSICS)
    plan, comp = t3._plan(doc, PHYSICS), doc.component
    m3.check_materials(doc, plan, m3.MODES_KEYS, PHYSICS)
    supports, interfaces, inputs, outputs = (p.get(k) or {} for k in ("supports", "interfaces", "inputs", "outputs"))
    for key in supports:
        m3._check_name(plan, comp, key, f"{path}.supports.{key}", "A support")
    if not supports and not interfaces:
        ssd.refuse("nothing holds the body: give supports, or interfaces for a body that can move freely",
                   f"{path}.supports", "E-KEY-MISSING")
    for key, found, what in (("inputs", inputs, "force"), ("outputs", outputs, "motion")):
        if not found and not interfaces:
            ssd.refuse(f"the model has no {what}: give an entry of {key}, or an interface", f"{path}.{key}", "E-KEY-MISSING")
    for key, found, bound in (("inputs", inputs, ssd.MAXIMUM_INPUTS), ("outputs", outputs, ssd.MAXIMUM_OUTPUTS)):
        if len(found) + 6 * len(interfaces) > bound:
            ssd.refuse(f"{len(found) + 6 * len(interfaces)} {key}, six of them for each interface; the limit is {bound}",
                       f"{path}.{key}")
    ssd.check_names({"interfaces": interfaces, "inputs": inputs, "outputs": outputs}, path)
    named, used = set(supports), {}
    for key, record in interfaces.items():
        where = f"{path}.interfaces.{key}"
        m3._check_name(plan, comp, record["boundary"], f"{where}.boundary", "An interface")
        _vector(record, "position", where)
        if record["boundary"] in supports:
            ssd.refuse(f"{record['boundary']} has a support; an interface moves with the forces on it", f"{where}.boundary")
        if record["boundary"] in used:
            ssd.refuse(f"{record['boundary']} is already the interface {used[record['boundary']]}", f"{where}.boundary")
        used[record["boundary"]] = key
        named.add(record["boundary"])
    for group, records, takes in (("inputs", inputs, INPUT_KEYS), ("outputs", outputs, OUTPUT_KEYS)):
        for key, record in records.items():
            where = f"{path}.{group}.{key}"
            ssd.check_keys(record, where, takes)
            _vector(record, "position", where)
            _vector(record, "direction", where)
            if not any(record["direction"]):
                ssd.refuse("a direction must not be zero", f"{where}.direction", "E-DOMAIN")
            if "region" in record:
                ssd.check_region(record["region"], plan.regions, f"{where}.region")
            if "boundary" in record:
                m3._check_name(plan, comp, record["boundary"], f"{where}.boundary", "A traction")
                if supports.get(record["boundary"]) == "fixed":
                    ssd.refuse(f"{record['boundary']} is fixed; a traction on it moves nothing", f"{where}.boundary")
                named.add(record["boundary"])
    if not p["frequency_limit"] > 0:
        ssd.refuse("frequency_limit must be positive", f"{path}.frequency_limit", "E-DOMAIN")
    if p.get("modal_damping_ratio") is not None:
        both = next((key for key in DAMPING[:2] if p.get(key) is not None), None)
        if both is not None:
            ssd.refuse(f"give {both} or modal_damping_ratio, not both", f"{path}.modal_damping_ratio")
        if not 0 < p["modal_damping_ratio"] < 1:
            ssd.refuse("modal_damping_ratio lies between 0 and 1", f"{path}.modal_damping_ratio", "E-DOMAIN")
    m3.support_notes(doc, plan, comp, sorted(named), path)


def check_size(nodes) -> None:
    if 3 * nodes > MAXIMUM_UNKNOWNS:
        ssd.refuse(f"{nodes:,} nodes x 3 = {3 * nodes:,} displacement components; {PHYSICS} takes at most "
                   f"{MAXIMUM_UNKNOWNS:,}, since it factors the mesh at several frequencies. Use a larger mesh.element_size, or "
                   "cut the body at its symmetry planes", "mesh.element_size", "E-MESH-COUNT")


def _loads_off_supports(doc, mesh, built, p, path) -> None:
    """Refuse a traction that shares faces with a support of another name: names alone do not show that."""
    faces = {key: thermal3d_natural.face_keys(thermal3d_natural.selection_faces(doc, mesh, built, key)) for key in p["supports"]}
    for key, record in p["inputs"].items():
        name = record.get("boundary")
        if name is None:
            continue
        mine = thermal3d_natural.face_keys(thermal3d_natural.selection_faces(doc, mesh, built, name))
        for support, held in faces.items():
            if support != name and mine & held:
                ssd.refuse(f"{len(mine & held)} of the {len(mine)} faces of {name} belong to the support {support} "
                           f"({p['supports'][support]}); use names that do not overlap, or the same name for both on a roller",
                           f"{path}.inputs.{key}.boundary")


def solver_inputs(doc, mesh, built, route):
    """``(solver mesh, engine mesh, keyword arguments of reduce_structure_3d without mode_count, {(node, component): 0} of
    the body with its interfaces held)`` of a validated document on its mesh."""
    from galerkin import QuadraticMesh3D
    from galerkin.structural_state_space3d import BodyForceInput, PointDisplacementOutput, RigidInterface, TractionInput
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    named = {f"{path}.{group}.{key}.boundary": record["boundary"] for group in ("interfaces", "inputs")
             for key, record in p[group].items() if "boundary" in record}
    solver_mesh = ssd.tagged_mesh(doc, mesh, built, named)
    _loads_off_supports(doc, mesh, built, p, path)
    second = int(p["element_order"]) == 2
    engine_mesh = QuadraticMesh3D(solver_mesh) if second else solver_mesh
    check_size(int(engine_mesh.num_nodes))
    ssd.check_points(mesh, {f"{path}.outputs.{key}.position": r["position"] for key, r in p["outputs"].items()})
    fixed, by_key, _axes = m3.support_inputs(doc, mesh, built, engine_mesh if second else None)
    held, owner = dict(fixed), {node: f"support {key}" for key, pairs in by_key.items() for node, _c in pairs}
    for key, record in p["interfaces"].items():
        nodes = np.unique(engine_mesh.tagged_faces[record["boundary"]]).tolist()
        other = next((owner[n] for n in nodes if n in owner), None)
        if other is not None:
            ssd.refuse(f"{record['boundary']} touches the {other}: a rigid interface must not share an edge or a point with "
                       "another interface or a support", f"{path}.interfaces.{key}.boundary")
        owner.update(dict.fromkeys(nodes, f"interface {key}"))
        held.update({(n, c): 0.0 for n in nodes for c in range(3)})
    vertices = int(mesh.num_nodes)
    m3.check_rigid_motions(doc, mesh, {pair: 0.0 for pair in held if pair[0] < vertices}, route)

    def numbers(record, key):
        return [float(x) for x in record[key]]

    materials, table = doc.si["materials"], t3._region_materials(doc, mesh)
    kwargs = {key: {r: float(materials[m][key]) for r, m in table.items()} for key in m3.MODES_KEYS}
    kwargs |= {
        "rigid_interfaces": {k: RigidInterface(r["boundary"], position=numbers(r, "position") if "position" in r else None)
                             for k, r in p["interfaces"].items()},
        "inputs": {k: TractionInput(r["boundary"], direction=numbers(r, "direction")) if r["type"] == "traction"
                   else BodyForceInput(direction=numbers(r, "direction"), region=r.get("region")) for k, r in p["inputs"].items()},
        "outputs": {k: PointDisplacementOutput(position=numbers(r, "position"), direction=numbers(r, "direction"))
                    for k, r in p["outputs"].items()},
        "prescribed_displacement": fixed,
        **{key: None if p.get(key) is None else float(p[key]) for key in DAMPING}}
    return solver_mesh, engine_mesh, kwargs, held


def modes_needed(mesh, kwargs, held, limit, path) -> int:
    """The fewest modes with which the model serves ``limit`` (Hz): the engine offers a model up to ``USABLE`` times the
    lowest frequency, with all interfaces held, that it leaves out."""
    from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
    from galerkin.structural_state_space3d import USABLE
    count = FIRST_MODES
    while True:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")               # the reduction gives them again
            found = solve_prestressed_modes_3d(mesh, prescribed_displacement=held, mode_count=count + 1,
                                               **{key: kwargs[key] for key in m3.MODES_KEYS})
        offered = USABLE * np.asarray(found.frequency)
        enough = np.flatnonzero(offered[1:] >= limit * (1 + 1e-9))
        if len(enough):
            return int(enough[0]) + 1
        if count == MAXIMUM_MODES:
            ssd.refuse(f"{limit:.6g} Hz needs more than {MAXIMUM_MODES} modes; {MAXIMUM_MODES} serve up to {offered[-1]:.6g} Hz. "
                       "Lower frequency_limit", f"{path}.frequency_limit", "E-DOMAIN")
        count = min(2 * count, MAXIMUM_MODES)


def resonances_unchecked(model) -> bool:
    """A natural frequency lies in the range of an undamped model: the engine compares with full solves between them only."""
    first = model.rigid_mode_count
    natural, damping = np.asarray(model.natural_frequency)[first:], np.asarray(model.damping_rate)[first:]
    return bool(np.any(natural <= model.frequency_limit) and not np.all(damping > 0))


def _engine_warnings(doc, name, caught, model) -> None:
    """The engine's warnings and a large estimated error as diagnostics of the document."""
    from galerkin.structural_modes3d import FrequencyRoundingWarning, LockingWarning
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    path = f"physics.{name}"
    reasons = ssd.reasons_of(doc, name)

    def texts(category):
        return list(dict.fromkeys(str(w.message) for w in caught if issubclass(w.category, category)))

    found = []
    locking = [text.split(" Use a QuadraticMesh3D")[0].rstrip(".:, ") for text in texts(LockingWarning)]
    if locking:
        found.append(Diagnostic("W-P1-LOCKING", f"{path}.element_order", ". ".join(locking) + ". Use element_order 2"))
    for text in texts(FrequencyRoundingWarning):
        found.append(Diagnostic("W-FREQUENCY-ROUNDING", path, text))
    found += ssd.no_effect(caught, path)
    errors = np.asarray(model.estimated_relative_error)
    if not np.all(np.isfinite(errors)):               # nan is above no bound, so it would pass as a good model
        ssd.refuse("the error of the reduction could not be estimated; the model is not given", path)
    if errors.max() > ERROR_NOTICE:
        i, j = np.unravel_index(np.argmax(errors), errors.shape)
        found.append(Diagnostic("W-MODEL-ERROR", f"{path}.frequency_limit", (
            f"the estimated error of {model.output_names[i]} for {model.input_names[j]} is {errors[i, j]:.1%} of their largest "
            f"responses; {int(np.sum(errors > ERROR_NOTICE))} of {errors.size} pairs are above {ERROR_NOTICE:.0%}. "
            "The estimate is an order of magnitude. In a very slender body, or a stiff one on a soft support, the full solve compared "
            "with can be the inaccurate one. Try a higher frequency_limit, which keeps more modes; if the number stays, compare the lowest "
            "natural frequency with a measured or a hand-calculated one")))
    if resonances_unchecked(model):
        found.append(Diagnostic("I-RESONANCES-UNCHECKED", path, "no damping: the estimated error was not checked at the resonances, where the "
                                "response has no bound; give a damping for a check there"))
    doc.diagnostics.extend(d if d.code not in reasons else acknowledge(d, reasons[d.code]) for d in found)


def run_state_space3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _reduce(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_on(document, mesh, verbose=True):
    """``simcase.solve_state_space3d`` for this kind."""
    doc, mesh, route, built = m3._accepted(document, mesh, "solve_state_space3d", PHYSICS)
    return _reduce(doc, mesh, route, built, 0.0, verbose)


def check_on(document, mesh) -> int:
    """``simcase.check_state_space3d`` for this kind."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_state_space3d", PHYSICS)
    return 3 * int(solver_inputs(doc, mesh, built, route)[1].num_nodes)


def _reduce(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.structural_state_space3d import reduce_structure_3d
    t0 = time.perf_counter()
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    solver_mesh, engine_mesh, kwargs, held = solver_inputs(doc, mesh, built, route)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        count = modes_needed(engine_mesh, kwargs, held, float(p["frequency_limit"]), path)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            model = reduce_structure_3d(engine_mesh, mode_count=count, **kwargs)
    except MemoryError as exc:
        raise DocumentError(str(exc) or "not enough memory", path="mesh.element_size", code="E-MESH-COUNT") from exc
    except DocumentError:
        raise
    except ValueError as exc:
        raise (ssd.engine_refusal(exc, path) or DocumentError(f"the reduction cannot use these inputs ({exc})", path=path,
                                                              code="E-CONTRACT")) from exc
    _engine_warnings(doc, name, caught, model)
    result = StructureStateSpaceRunResult(doc, solver_mesh, model, route,
                                          {"mesh": t_mesh, "solve": time.perf_counter() - t0}, {})
    result.mode_count, result.unknowns = count, 3 * int(engine_mesh.num_nodes)
    printed = [doc.summary(), f"state-space model: {model.order} states from {result.unknowns} displacement components, {count} modes "
                              f"with the interfaces held; serves up to {model.frequency_limit:.6g} Hz; largest estimated relative "
                              f"error {np.max(model.estimated_relative_error):.2g}"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving
    return result


class StructureStateSpaceRunResult(ssd.StateSpaceRunResult):
    """The result of a ``mechanics.state_space3d`` run; ``model`` is a
    ``galerkin.structural_state_space3d.StructuralStateSpaceModel``."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        name, p = next(iter(self.doc.si["physics"].items()))
        model = self.model
        result = self.common_summary(name, PHYSICS, t3._region_materials(self.doc, self.mesh))
        for group in ("inputs", "outputs"):
            for row in result[group]:
                interface, point, _component = row["name"].partition(".")
                if point:
                    row.update(type="interface", interface=interface)
                    continue
                record = p[group][row["name"]]
                row.update({k: record[k] for k in ("type", "boundary", "region") if k in record})
                row["direction"] = [float(x) for x in record["direction"]]
                if "position" in record:
                    row["position"] = ta([float(x) for x in record["position"]], "position")
        result["element_order"] = int(p["element_order"])
        result["displacement_components"] = self.unknowns
        result["frequency_limit"] = {"asked": vo(p["frequency_limit"], "frequency"), "served": vo(model.frequency_limit, "frequency")}
        result["mode_count"] = self.mode_count
        result["resonances_checked"] = not resonances_unchecked(model)
        result["rigid_mode_count"] = int(model.rigid_mode_count)
        natural = np.asarray(model.natural_frequency)[model.rigid_mode_count:]
        result["natural_frequency"] = ta(natural[natural <= model.frequency_limit].tolist(), "frequency")
        result["supports"] = dict(p["supports"])
        result["interfaces"] = {key: {"boundary": p["interfaces"][key]["boundary"],
                                      "position": ta(np.asarray(value).tolist(), "position")}
                                for key, value in model.interface_position.items()}
        for key in DAMPING:
            if p.get(key) is not None:
                result[key] = vo(float(p[key]), key)
        results_common.dumps_summary(result)            # finite JSON only
        return result


def summary_state_space3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp, path = doc.component, f"physics.{name}"
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    damping = ", ".join(f"{key} {_authored(doc, f'{path}.{key}')}" for key in DAMPING if p.get(key) is not None)
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)', f"  physics {name}: a state-space model of the vibrations of a 3d component",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {p['element_order']}",
        f"  supports {dict(p['supports']) or 'none'}; interfaces {', '.join(p['interfaces']) or 'none'}; inputs "
        f"{', '.join(p['inputs']) or 'none'}; outputs {', '.join(p['outputs']) or 'none'}",
        f"  frequency_limit {_authored(doc, f'{path}.frequency_limit')}; {damping or 'no damping'}",
        f"  result: {RESULT_FORMAT}; files: {', '.join(ssd.asked_files(doc))}"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=PHYSICS, types=frozenset({PHYSICS}), precedence=98,
    validate=validate_state_space3d, run=run_state_space3d, summary=summary_state_space3d,
    result_types=(StructureStateSpaceRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.state_space3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
