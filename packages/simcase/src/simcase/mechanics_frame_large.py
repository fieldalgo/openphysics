# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.frame_large_displacement3d``: the static path of a 3D frame under large displacements and rotations,
written as a format 0.3 document and solved by ``galerkin.frame3d.solve_frame_3d_nonlinear``.

The geometry is the ``geometry.frame`` block of ``mechanics.frame3d``, read and built by the same code
(``simcase.mechanics_frame``). The physics entry holds the supports, the reference nodal loads q (dead forces, and
fixed-axis moments in planar models only) and the path: load control with increasing load factors, or arc length.
The result is the converged path: a state per load factor, the critical points, and the largest fibre stress at the
section points. The material stays linear elastic. See ``docs/packages/simcase/frame_large_displacement3d.md``.
"""

from __future__ import annotations

import math
import re
import time
import warnings

import numpy as np

from . import mechanics_frame as mf
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TYPE = "mechanics.frame_large_displacement3d"
TYPES = (TYPE,)
KIND_NAME = "frame_large_displacement3d"
RESULT_FORMAT = "mechanics.frame_large_displacement3d-result-v1"
FIELD_LAYOUT = "frame3d-path-v1"
ENGINE = "solve_frame_3d_nonlinear"
BLOCK = mf.BLOCK
COMPONENTS = mf.COMPONENTS
ENTRY_KEYS = frozenset({"type", "held", "nodal_loads", "path", "critical_points"})
ARC_KEYS = ("initial", "minimum", "maximum", "max_steps", "desired_iterations", "stop_load_factor",
            "stop_displacement")
#: the most load factors one document gives
MAX_LOAD_FACTORS = 10_000
#: the keys of the linear frame types this kind refuses by name (E-KEY-UNKNOWN), in the kind's words
REFUSED_KEYS = {
    "member_loads": f"{TYPE} takes nodal loads only: member loads would have to follow the deformed member, and "
                    "the engine has none in this version; put a node at the load",
    "springs": f"{TYPE} takes no springs in this version (a rotational spring needs a large-rotation definition); "
               "hold the component instead",
    "prescribed": f"{TYPE} takes no prescribed displacements in this version; hold the component instead",
    "gravitational_acceleration": f"{TYPE} takes no gravity: it would be a member load; put the weight on the nodes",
    "station_count": f"{TYPE} reports the nodes and the member ends of every state; station_count belongs to "
                     "mechanics.frame3d",
    "mode_count": f"{TYPE} follows a load path; mode_count belongs to mechanics.frame_modes3d and "
                  "mechanics.frame_buckling3d",
}
#: the engine's words for a moment in a model that is not planar (galerkin.frame3d)
MOMENT_WORDS = ("only fixed-axis moments in planar models are supported (all nodes in one plane, forces in it, "
                "moments normal to it, beam orientations in it or normal to it); a fixed-axis moment in 3D does no "
                "conservative work, and semi-tangential moments are not supported in this version")
#: the planarity tolerance of the engine's check
PLANAR_TOLERANCE = 1e-9
#: the engine's two jump warnings of a load-controlled step (a jump in the increment per unit load, a secant check)
_JUMPS = ("the displacement increment per unit load factor is", "the path jumped")
#: the engine's words for critical-point indicators that changed in a load-controlled step
_INDICATORS = "the critical-point indicators changed since load factor"
#: the engine's words for a critical point whose bisection stopped before the engine's placement tolerance
_UNPLACED = "could not be placed to"
#: the engine's words for an arc-length path out of max_steps before its stop condition (E-PATH-STOPPED here)
_MAX_STEPS = "arc-length steps at load factor"
#: the engine's words for an arc-length step that failed the branch-continuity test at the minimum arc length
_BRANCH = "(the branch-continuity test failed)"
_BRANCH_WORDS = re.compile(r"^arc-length step (?P<step>\d+) between load factors (?P<a>\S+) and (?P<b>\S+): at the "
                           r"minimum arc length (?P<ds>\S+) ")
#: the engine's words for an arc-length state that came back to an earlier state of its path (R4)
_RETURN_WORDS = re.compile(r"^arc-length state (?P<i>\d+) came back within (?P<d>\S+) of state (?P<j>\d+) \(load "
                           r"factor (?P<lam>\S+)\) after leaving it by (?P<far>\S+), in the scaled norm ")
_INDICATOR_WORDS = re.compile(r"since load factor (?P<a>\S+) \(negative eigenvalues of the symmetric tangent "
                              r"(?P<na>-?\d+) -> (?P<nb>-?\d+), sign of det K (?P<sa>-?\d+) -> (?P<sb>-?\d+)\)")
_UNPLACED_WORDS = re.compile(r"^after step (?P<after>\d+): .*? by bisection \((?P<why>.*)\); the bracket reached")
#: the engine's words for a frame that is a mechanism before the path starts (solve_frame_3d's mechanism test)
_MECHANISM = "the frame is a mechanism or not supported enough"


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity, forms=("QS",), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def lst(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"], **extra}

    def leaf(key, slot_kind, **extra):
        return {"pattern": f"{p}.{key}", "kind": slot_kind, **extra}

    a = "path.arc_length"
    out = [leaf("type", "enum", values=[TYPE], required=True),
           obj("held"), lst("held.*"), leaf("held.*[]", "enum", values=[*COMPONENTS, "clamped", "pinned"]),
           lst("nodal_loads"), obj("nodal_loads[]"), leaf("nodal_loads[].node", "id", required=True),
           q("nodal_loads[].force", "force", ("SL", "TA")),
           q("nodal_loads[].moment", "applied_moment", ("SL", "TA")),
           obj("path", required=True),
           leaf("path.control", "enum", values=["load", "arc_length"], required=True),
           # a list of any length, bare or as {"values": [...]}: not the short-vector form SL (at most 3 values)
           leaf("path.load_factors", "structural", forms=["LIST", "OBJECT"]),
           q("path.load_factors[]", "load_path_factor", ("BD",)),
           lst("path.load_factors.values", required=True), q("path.load_factors.values[]", "load_path_factor", ("BD",)),
           {"pattern": f"{p}.path.load_factors.unit", "kind": "refused", "code": "E-UNIT-NOT-ACCEPTED",
            "message": "load factors are dimensionless: give the bare numbers, [0.5, 1] or {\"values\": [0.5, 1]}, "
                       "without a unit"},
           obj(a),
           q(f"{a}.initial", "length"), q(f"{a}.minimum", "length"), q(f"{a}.maximum", "length"),
           q(f"{a}.max_steps", "load_step_count", ("BC",)),
           q(f"{a}.desired_iterations", "iteration_limit", ("BC",)),
           q(f"{a}.stop_load_factor", "load_path_factor", ("BD",)),
           obj(f"{a}.stop_displacement"),
           leaf(f"{a}.stop_displacement.node", "id", required=True),
           leaf(f"{a}.stop_displacement.component", "enum", values=["ux", "uy", "uz"], required=True),
           q(f"{a}.stop_displacement.value", "displacement", required=True),
           leaf("critical_points", "bool", default=True,
                default_reason="structural default: the critical points are found and placed")]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-KEY-UNKNOWN", "message": message}
            for key, message in REFUSED_KEYS.items()]
    return out


def all_slots():
    """The physics slots of the type and the document entries it shares (``simcase.slots``), data only."""
    out = _slots()
    out += [{"pattern": "materials.*", "kind": "override", "library": "any",
             "library_properties": ["youngs_modulus", "poisson_ratio", "mass_density", "linear_expansion_coefficient"],
             "reads": {TYPE: [*mf.MATERIAL_KEYS, "yield_stress"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of frame documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of frame documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of frame documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one load path"}]
    return tuple(out)


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}"


def _beam_nodes(block):
    out = set()
    for rec in block["members"].values():
        if rec.get("kind", "beam") == "beam":
            out.update((rec["start"], rec["end"]))
    return out


def _check_held(block, p, path):
    beams = _beam_nodes(block)
    for node, comps in (p.get("held") or {}).items():
        comps = set(comps)
        if comps & {"clamped", "pinned"}:
            continue
        if node in beams and len(comps & {"rx", "ry", "rz"}) == 1:
            _refuse(f"{path}.held.{node}: exactly one rotation component is held; under large rotation that is not "
                    "a constraint on any rotation coordinate (hold none, two or three)", f"{path}.held.{node}")


def _check_loads(doc, block, p, path):
    loads = p.get("nodal_loads") or []
    if not loads:
        _refuse(f"{path}.nodal_loads: {TYPE} follows the path of λ times the nodal loads; give at least one",
                f"{path}.nodal_loads", "E-KEY-MISSING")
    if not any(np.any(np.asarray(load.get(k, (0, 0, 0)), dtype=float)) for load in loads for k in ("force", "moment")):
        _refuse(f"{path}.nodal_loads: the reference load is zero: give a force or a moment", f"{path}.nodal_loads",
                "E-DOMAIN")
    beams = _beam_nodes(block)
    for i, load in enumerate(loads):
        if np.any(np.asarray(load.get("moment", (0, 0, 0)), dtype=float)) and load["node"] not in beams:
            _refuse(f"{path}.nodal_loads[{i}].moment: node {load['node']} is met by truss bars only; it has no "
                    "rotations to take a moment", f"{path}.nodal_loads[{i}].moment")


def _check_planar(doc, block, p, path):
    """The engine's planarity rule for moments, checked before the solve, with the engine's words."""
    loads = p.get("nodal_loads") or []
    moments = [(i, np.asarray(load["moment"], dtype=float)) for i, load in enumerate(loads)
               if "moment" in load and np.any(np.asarray(load["moment"], dtype=float))]
    if not moments:
        return
    first, _ = moments[0]
    where = f"{path}.nodal_loads[{first}].moment"
    model = mf.build_model(doc)
    x = np.asarray(model.nodes, dtype=float)
    tol = PLANAR_TOLERANCE
    scale = float(np.max(np.abs(x - x.mean(axis=0)))) or 1.0
    _, sv, vt = np.linalg.svd((x - x.mean(axis=0)) / scale)
    m_dir = moments[0][1] / np.linalg.norm(moments[0][1])

    def refuse(why, at=where):
        _refuse(f"{at}: moment: {MOMENT_WORDS} ({why})", at)

    if len(sv) > 1 and sv[1] > tol * sv[0]:
        if len(sv) > 2 and sv[2] > tol * sv[0]:
            refuse("the nodes are not in one plane")
        normal = vt[2]
    else:
        if abs(float(m_dir @ vt[0])) > tol:
            refuse("the moments are not normal to the line of the nodes")
        normal = m_dir
    for i, m in moments:
        if np.linalg.norm(np.cross(m, normal)) > tol * np.linalg.norm(m):
            refuse("a moment is not normal to the plane of the nodes", f"{path}.nodal_loads[{i}].moment")
    for i, load in enumerate(loads):
        f = np.asarray(load.get("force", (0, 0, 0)), dtype=float)
        if np.any(f) and abs(float(f @ normal)) > tol * np.linalg.norm(f):
            refuse("a force is not in the plane of the nodes", f"{path}.nodal_loads[{i}].force")
    axes = mf.frame_member_axes(doc, model)
    for j, mname in enumerate(model.member_names):
        if block["members"][mname].get("kind", "beam") != "beam":
            continue
        ey = axes[j][1]
        if not (abs(float(ey @ normal)) < tol or np.linalg.norm(np.cross(ey, normal)) < tol):
            refuse(f"member {mname}: its orientation is neither in the plane nor normal to it",
                   f"{BLOCK}.members.{mname}.orientation")


def load_factor_list(spec):
    """The SI load factors of a resolved ``path``: ``load_factors`` written as a list or as ``{"values": [...]}``."""
    value = spec["load_factors"]
    return list(value["values"] if isinstance(value, dict) else value)


def _check_path(block, p, path):
    spec = p["path"]
    where = f"{path}.path"
    control = spec["control"]
    if control == "load":
        if "arc_length" in spec:
            _refuse(f"{where}.arc_length: arc_length is for control arc_length; load control takes load_factors",
                    f"{where}.arc_length")
        if "load_factors" not in spec:
            _refuse(f"{where}.load_factors: load control needs load_factors, an increasing list of load factors > 0",
                    f"{where}.load_factors", "E-KEY-MISSING")
        factors = [float(v) for v in load_factor_list(spec)]
        if not factors:
            _refuse(f"{where}.load_factors: give at least one load factor", f"{where}.load_factors", "E-DOMAIN")
        if len(factors) > MAX_LOAD_FACTORS:
            _refuse(f"{where}.load_factors: at most {MAX_LOAD_FACTORS} load factors", f"{where}.load_factors",
                    "E-DOMAIN")
        for k, v in enumerate(factors):
            if not math.isfinite(v):
                _refuse(f"{where}.load_factors[{k}]: every load factor must be finite", f"{where}.load_factors[{k}]",
                        "E-DOMAIN")
            if k == 0 and not v > 0:
                _refuse(f"{where}.load_factors[0]: the load factors start above 0 (the path starts from the "
                        "undeformed state at 0)", f"{where}.load_factors[0]", "E-DOMAIN")
            if k > 0 and not v > factors[k - 1]:
                _refuse(f"{where}.load_factors[{k}]: the load factors must increase ({v:.12g} after "
                        f"{factors[k - 1]:.12g}); to pass a limit point, use control arc_length",
                        f"{where}.load_factors[{k}]", "E-DOMAIN")
        return
    if "load_factors" in spec:
        _refuse(f"{where}.load_factors: load_factors are for control load; arc length takes arc_length",
                f"{where}.load_factors")
    arc = spec.get("arc_length") or {}
    at = f"{where}.arc_length"
    for key in ("initial", "minimum", "maximum"):
        if key in arc and not (math.isfinite(arc[key]) and arc[key] > 0):
            _refuse(f"{at}.{key}: an arc length is a positive length", f"{at}.{key}", "E-DOMAIN")
    for a, b in (("minimum", "initial"), ("initial", "maximum"), ("minimum", "maximum")):
        if a in arc and b in arc and arc[a] > arc[b]:
            _refuse(f"{at}.{b}: {a} must not exceed {b}", f"{at}.{b}", "E-DOMAIN")
    for key in ("max_steps", "desired_iterations"):
        if key in arc and not (float(arc[key]) == int(arc[key]) and int(arc[key]) >= 1):
            _refuse(f"{at}.{key}: give a whole number of at least 1", f"{at}.{key}", "E-DOMAIN")
    if "stop_load_factor" in arc and not (math.isfinite(arc["stop_load_factor"]) and arc["stop_load_factor"] != 0):
        _refuse(f"{at}.stop_load_factor: give a finite load factor other than 0 (the path starts at 0)",
                f"{at}.stop_load_factor", "E-DOMAIN")
    stop = arc.get("stop_displacement")
    if stop is not None:
        if stop["node"] not in block["nodes"]:
            mf._unknown("node", stop["node"], block["nodes"], f"{at}.stop_displacement.node")
        if not (math.isfinite(stop["value"]) and stop["value"] != 0):
            _refuse(f"{at}.stop_displacement.value: give a displacement other than 0 (the path starts at 0)",
                    f"{at}.stop_displacement.value", "E-DOMAIN")
        comps = list((p.get("held") or {}).get(stop["node"]) or ())
        held = set(comps) | ({"ux", "uy", "uz"} if comps and comps[0] in ("clamped", "pinned") else set())
        if stop["component"] in held:
            _refuse(f"{at}.stop_displacement.component: {stop['component']} of node {stop['node']} is held "
                    f"(held.{stop['node']}: {', '.join(comps)}), so it stays 0 and the path would never reach the "
                    "stop; give a free component or another node", f"{at}.stop_displacement.component")


def _check_yield(doc, block):
    for mname, rec in block["members"].items():
        m = mf._material(doc, rec["material"])
        if "yield_stress" not in m:
            continue
        where = f"materials.{rec['material']}.yield_stress"
        value = m["yield_stress"]
        if isinstance(value, (dict, list, bool)) or not isinstance(value, (int, float)):
            _refuse(f"{where}: a frame member takes one constant yield_stress", where)
        if not (math.isfinite(float(value)) and float(value) > 0):
            _refuse(f"{where}: must be positive", where, "E-DOMAIN")


def validate_frame_large(doc) -> None:
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p, path = _entry(doc)
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", path)
    for key in sorted(set(p) - ENTRY_KEYS):
        if key in REFUSED_KEYS:
            _refuse(f"{path}.{key}: {REFUSED_KEYS[key]}", f"{path}.{key}", "E-KEY-UNKNOWN")
        _refuse(f"{TYPE} does not take {key}", f"{path}.{key}", "E-KEY-UNKNOWN")
    if doc.data.get("mesh"):
        _refuse(f"mesh: a frame document meshes nothing; split members with {BLOCK}.subdivision_count (or a "
                "member's own subdivision_count)", "mesh", "E-CONTRACT")
    block = mf._block(doc)
    mf._check_names(doc, block, None)
    for mname, rec in block["members"].items():
        if any(rec.get("released") or {}):
            _refuse(f"{BLOCK}.members.{mname}.released: {TYPE} has no end releases (the engine has none in this "
                    "version); model the hinge with a separate node and a short member, or use mechanics.frame3d",
                    f"{BLOCK}.members.{mname}.released")
    total = sum(mf._counts(block, m, rec) for m, rec in block["members"].items())
    if total > mf.MAX_ELEMENTS:
        _refuse(f"at most {mf.MAX_ELEMENTS} galerkin members per document ({total} here)", f"{BLOCK}.subdivision_count",
                "E-DOMAIN")
    mf._check_entry(doc, block, TYPE, p, path)
    _check_held(block, p, path)
    _check_loads(doc, block, p, path)
    _check_path(block, p, path)
    mf._check_materials(doc, block, TYPE, p, path)
    _check_yield(doc, block)
    _check_planar(doc, block, p, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; plots=true is not supported", "results.plots")
    mf._node_on_member(doc, block)


# ----------------------------------------------------------------------------- the solve

def solver_inputs(doc, model):
    """The keyword arguments of the ``solve_frame_3d_nonlinear`` call for a validated document and its model: the
    document's SI values and nothing else (the engine's own defaults for everything the document does not give)."""
    _name, p, _path = _entry(doc)
    kw = {"held": mf._held(p, model)}
    force, moment = {}, {}
    for load in p.get("nodal_loads") or []:
        a = model.node_index[load["node"]]
        if "force" in load:
            force[a] = np.asarray(load["force"], dtype=float)
        if "moment" in load:
            moment[a] = np.asarray(load["moment"], dtype=float)
    if force:
        kw["force"] = force
    if moment:
        kw["moment"] = moment
    spec = p["path"]
    kw["control"] = spec["control"]
    if spec["control"] == "load":
        kw["load_factors"] = np.asarray([float(v) for v in load_factor_list(spec)], dtype=float)
    else:
        arc = {}
        for key, value in (spec.get("arc_length") or {}).items():
            if key in ("max_steps", "desired_iterations"):
                arc[key] = int(value)
            elif key == "stop_displacement":
                arc[key] = (model.node_index[value["node"]], value["component"], float(value["value"]))
            else:
                arc[key] = float(value)
        kw["arc_length"] = arc
    kw["critical_points"] = bool(p.get("critical_points", True))
    return kw


def _engine():
    import galerkin.frame3d as gf
    return gf.solve_frame_3d_nonlinear


def _target(doc, kw, solved):
    """``(target dict, words)``: where the path was going when it stopped."""
    from .results_common import value_object as vo
    _name, p, _path = _entry(doc)
    if kw["control"] == "load":
        factors = list(kw["load_factors"])
        k = min(len(solved.load_factor) - 1, len(factors) - 1)
        return {**vo(float(factors[k]), "load_factor"), "condition": "load_factor"}, f"{float(factors[k]):.12g}"
    arc = (p["path"].get("arc_length") or {})
    if "stop_load_factor" in arc:
        v = float(arc["stop_load_factor"])
        return {**vo(v, "load_factor"), "condition": "stop_load_factor"}, f"stop_load_factor {v:.12g}"
    if "stop_displacement" in arc:
        s = arc["stop_displacement"]
        return ({**vo(float(s["value"]), "displacement"), "condition": "stop_displacement", "node": s["node"],
                 "component": s["component"]},
                f"stop_displacement {s['component']} = {float(s['value']):.12g} m at node {s['node']}")
    steps = int(kw["arc_length"].get("max_steps", 100))
    return {"value": steps, "unit": "1", "condition": "max_steps"}, f"max_steps {steps}"


def _state_events(on_event):
    """The engine's ``on_state`` for ``run``'s ``on_event``: one ``state_converged`` event per converged state; a
    non-empty str the callback returns ends the path there (``stop``, its words, says so). None without on_event."""
    if on_event is None:
        return None, None
    stop = []

    def on_state(index, load_factor):
        from .runner import _EventError
        try:
            words = on_event({"event": "state_converged", "state": int(index), "load_factor": float(load_factor)})
        except Exception as exc:
            raise _EventError() from exc
        if isinstance(words, str) and words:
            stop.append(words)
            return words
        return None
    return on_state, stop


def run_frame_large(doc, verbose=True, on_event=None):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    name, p, path = _entry(doc)
    from galerkin.frame3d import FrameNonlinearError
    t0 = time.perf_counter()
    model = mf.build_model(doc)
    kw = solver_inputs(doc, model)
    t_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    stopped = None
    on_state, stop = _state_events(on_event)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)     # the result carries them; they become diagnostics
            if on_state is None:
                solved = _engine()(model.nodes, model.members, **kw)
            else:
                solved = _engine()(model.nodes, model.members, on_state=on_state, **kw)
    except FrameNonlinearError as exc:
        solved = exc.path
        where, reason = mf.translate_refusal(str(exc), model, path)
        if len(solved.load_factor) == 1 and _MECHANISM in str(exc):
            # a mechanism before the path starts is a refusal of the document, not a stopped path
            raise DocumentError(f"{where}: the {TYPE} solve refused the document: {reason}", path=where,
                                code="E-CONTRACT") from exc
        stopped = [float(solved.load_factor[-1]), None, reason]
    except ValueError as exc:
        raise mf._refused_solve(exc, model, path, TYPE) from exc
    arc = kw.get("arc_length") or {}
    given = "stop_load_factor" in arc or "stop_displacement" in arc
    if stopped is None and solved.stop_reason == "caller":                   # on_event asked to end the path
        stopped = [float(solved.load_factor[-1]), None, stop[-1]]
    if stopped is None and solved.stop_reason == "max_steps" and given:      # out of steps before the target
        steps = int(arc.get("max_steps", 100))
        stopped = [float(solved.load_factor[-1]), None, f"max_steps ({steps}) reached before the stop condition"]
    target = None
    if stopped is not None:
        target, words = _target(doc, kw, solved)
        stopped[1] = target
    result = FrameLargeRunResult(doc, model, solved, kw, {"mesh": t_build, "solve": time.perf_counter() - t0},
                                 None if stopped is None else tuple(stopped))
    _diagnostics(doc, result, path)
    printed = [doc.summary(), result.headline()]
    back = getattr(solved, "path_return", None)
    if back is not None and back["log"]:
        printed.append(back["log"])
    if stopped is not None:
        printed.append(f"stopped at load factor {stopped[0]:.12g} (target {words}): {stopped[2]}")
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    if stopped is not None:
        from .mechanics_nonlinear3d import PathStoppedError
        where = f"{path}.path.load_factors" if kw["control"] == "load" else f"{path}.path.arc_length"
        exc = PathStoppedError(f"{where}: the path stopped at load factor {stopped[0]:.12g} on its way to {words} "
                               f"({stopped[2]}); the converged part is kept with this error (error.partial; simcase "
                               "run saves it)", path=where, code="E-PATH-STOPPED")
        exc.partial = result
        raise exc
    return result


# ----------------------------------------------------------------------------- warnings

def _load_factor_index(result, message, used):
    """k in ``path.load_factors`` of an engine message that starts "load factor <λ>:" (not in ``used``), or None."""
    if result.inputs["control"] != "load" or not message.startswith("load factor "):
        return None
    factors = [float(v) for v in result.inputs["load_factors"]]
    text = message[len("load factor "):].split(":", 1)[0]
    return next((i for i, v in enumerate(factors) if f"{v:.9g}" == text and i not in used), None)


def _engine_warnings(result):
    """Every engine warning, in the engine's order, as ``(what, k or None, engine message)``: what is "rate" or
    "secant" (the two jump warnings of a load-controlled step), "indicators" (critical-point indicators that changed
    in a load-controlled step), "unplaced" (a critical point not placed to the engine's tolerance; k its index in
    ``critical_points()``), "max_steps" (arc length out of steps before its stop condition: E-PATH-STOPPED),
    "branch" (a step that failed the branch-continuity test at the minimum arc length), "returned" (an arc-length state
    that came back to an earlier state of its path) or "other" (words this kind does not know). k of the
    load-controlled ones is the index in ``path.load_factors``."""
    out, used = [], {"rate": set(), "secant": set(), "indicators": set()}
    points = result.critical_points()
    placed = set()
    for message in result.solved.warnings:
        what = ("rate" if _JUMPS[0] in message else "secant" if _JUMPS[1] in message
                else "indicators" if _INDICATORS in message else "unplaced" if _UNPLACED in message
                else "max_steps" if message.startswith("the path ended after max_steps") and _MAX_STEPS in message
                else "branch" if _BRANCH in message and _BRANCH_WORDS.match(message)
                else "returned" if _RETURN_WORDS.match(message)
                else "other")
        k = None
        if what in used:
            k = _load_factor_index(result, message, used[what])
            if k is None:
                what = "other"
            else:
                used[what].add(k)
        elif what == "unplaced":
            found = _UNPLACED_WORDS.match(message)
            after = int(found.group("after")) if found else None
            k = next((i for i, c in enumerate(points)
                      if i not in placed and not c.refined and c.after_step == after), None)
            if k is None:
                what = "other"
            else:
                placed.add(k)
        out.append((what, k, message))
    return out


def _jumps(doc, result):
    """``[(k, load factor, engine message, jumped)]`` of the engine's jump warnings, one per load factor, k the index
    in ``path.load_factors``: jumped when the engine's secant check reports that the path jumped (its message), else
    (the increment ratio alone: a jump, or a path that softens fast near a critical point) False and the ratio's
    message."""
    factors = [float(v) for v in result.inputs.get("load_factors", ())]
    found = {}
    for what, k, message in _engine_warnings(result):
        if what in ("rate", "secant") and (k not in found or what == "secant" and not found[k][3]):
            found[k] = (k, factors[k], message, what == "secant")
    return [found[k] for k in sorted(found)]


def _first_limit(result):
    points = result.critical_points()
    return next((c for c in points if c.kind == "limit"), None)


def _bifurcation_below_load(result):
    """The first bifurcation in path order between λ = 0 and the full load (0 < λ_b < 1), or None. Not W-LOAD-ABOVE-
    LIMIT: a perfect structure still carries the full load on its unbuckled branch past a bifurcation (unstable there),
    so "does not carry the load" would not be true of it."""
    return next((c for c in result.critical_points() if c.kind == "bifurcation" and 0.0 < c.load_factor < 1.0), None)


def _load_above_limit(result):
    """The §3 facts when the path's first limit point lies below the full load (λ_c < 1), else None."""
    c = _first_limit(result)
    if c is None or not c.load_factor < 1.0:
        return None
    lam = np.asarray(result.solved.load_factor, dtype=float)
    before = lam[:c.after_step + 1]
    j = int(np.argmax(before))
    again = next((k for k in range(c.after_step + 1, len(lam)) if lam[k] >= 1.0), None)
    return {"limit": float(c.load_factor), "after_step": int(c.after_step), "largest_before": float(before[j]),
            "largest_state": j, "again": None if again is None else (again, float(lam[again]))}


def _straight_runs(block):
    """The document beams grouped into straight runs: beams joined end to end at a node that only those two members
    meet, along one line (a column drawn as several members is one run)."""
    members = block["members"]
    beams = [m for m, rec in members.items() if rec.get("kind", "beam") == "beam"]
    parent = {m: m for m in beams}

    def find(m):
        while parent[m] != m:
            parent[m] = parent[parent[m]]
            m = parent[m]
        return m

    def direction(m):
        rec = members[m]
        d = np.subtract(block["nodes"][rec["end"]], block["nodes"][rec["start"]], dtype=float)
        return d / np.linalg.norm(d)

    meeting = {}
    for m, rec in members.items():
        for end in ("start", "end"):
            meeting.setdefault(rec[end], []).append(m)
    for node, ms in meeting.items():
        if len(ms) == 2 and all(m in parent for m in ms) and abs(float(direction(ms[0]) @ direction(ms[1]))) >= 1 - 1e-9:
            parent[find(ms[0])] = find(ms[1])
    runs = {}
    for m in beams:
        runs.setdefault(find(m), []).append(m)
    return list(runs.values())


def _coarse_compressed(result):
    """``[(run, elements, (state, N))]``: the straight runs of beams in compression at some state (N below
    -1e-9 of the largest |N| of the path) with fewer galerkin elements than
    ``galerkin.frame3d.BUCKLING_ELEMENTS_PER_MEMBER``, and the most compressive state of each."""
    from galerkin.frame3d import BUCKLING_ELEMENTS_PER_MEMBER as needed
    m = result.model
    normal = np.asarray(result.solved.normal_force, dtype=float)
    floor = 1e-9 * float(np.max(np.abs(normal), initial=0.0))
    out = []
    for run in _straight_runs(mf._block(result.doc)):
        elements = [i for name in run for i in m.elements_of[name]]
        n = normal[:, elements]
        if len(elements) >= needed or not np.any(n < -floor):
            continue
        st, _ = np.unravel_index(int(np.argmin(n)), n.shape)
        out.append((run, len(elements), (int(st), float(n.min()))))
    return out, needed


def end_state(result):
    """The stability of the path's last state, from the engine's negative-eigenvalue count of the symmetric tangent:
    ``{"stability": "stable" | "unstable" | "not determined", "count": n or None, "state": S-1}``. "not determined"
    when the count was not computed (critical_points false) or could not be verified (the engine's flag)."""
    s = result.solved
    count = int(s.negative_eigenvalue_count[-1])
    flag = s.negative_eigenvalue_count_determined
    known = count >= 0 and (flag is None or bool(flag[-1]))
    stability = "not determined" if not known else "stable" if count == 0 else "unstable"
    return {"stability": stability, "count": count if known else None, "state": int(len(s.load_factor) - 1)}


def _end_unstable(result):
    """R1: the end state of an arc-length path that reached its stop condition or the full load, when it is unstable
    while the path started stable, or when its stability was not determined although the critical points were
    searched; None otherwise (load control: W-CRITICAL-POINT-PASSED says it there)."""
    s = result.solved
    if result.inputs["control"] != "arc_length" or not result.complete:
        return None
    if s.stop_reason not in ("stop_load_factor", "stop_displacement") and float(s.load_factor[-1]) < 1.0:
        return None
    end = end_state(result)
    if end["stability"] == "unstable" and int(s.negative_eigenvalue_count[0]) == 0:
        return end
    if end["stability"] == "not determined" and result.inputs["critical_points"]:
        return end
    return None


#: L3: the tolerance of a state's load factor against the placed limit points around it is this times the largest
#: |λ| of the path, plus the larger load-factor width of the two limit points' brackets
LIMIT_TOLERANCE = 1e-9


def _indicators_changed(count, sign, a, b):
    """The engine's test (``changed``) on the stored indicators of states a and b."""
    if count[a] < 0 or count[b] < 0:
        return sign[a] != sign[b]
    return count[a] != count[b] or sign[a] != sign[b]


def limit_contradictions(result):
    """L3, on the stored states only (no solve): ``{"a": (state, words) or None, "b": (state, words) or None}``.

    L3a: every state between two consecutive placed limit points (by ``after_step``) has its load factor within
    their two load factors when one is a maximum and the other a minimum; at most the larger when both are maxima
    (a minimum lies between them, placed or not: see unplaced_limits), at least the smaller when both are minima; to
    LIMIT_TOLERANCE max |λ| plus the larger bracket width. After the last placed limit λ stays on its side (at most it
    after a maximum, at least it after a minimum); before the first, at most it when it is a maximum. A limit is a
    maximum when its load factor is at least the mean of the two states it lies between.
    L3b: a state s where λ turns (Δλ changes sign) with no change of the negative-eigenvalue count or the sign of
    det K from s − 1 to s + 1, and no limit point placed in those two steps, is a reversal. Each gives its first
    state. Arc length with the critical points searched only (else there are no indicators to read)."""
    out = {"a": None, "b": None}
    s = result.solved
    if result.inputs["control"] != "arc_length" or not result.inputs["critical_points"]:
        return out
    lam = np.asarray(s.load_factor, dtype=float)
    count = np.asarray(s.negative_eigenvalue_count, dtype=int)
    sign = np.asarray(s.determinant_sign, dtype=int)
    last = len(lam) - 1
    tau = LIMIT_TOLERANCE * float(np.max(np.abs(lam)))
    limits = sorted((c for c in result.critical_points() if c.kind == "limit"), key=lambda c: c.after_step)
    found = []

    def width(c):
        lo, hi = (float(v) for v in c.bracket_load_factor)
        return abs(hi - lo)

    def maximum(c):
        a = int(c.after_step)
        return float(c.load_factor) >= 0.5 * (lam[a] + lam[min(a + 1, last)])

    def beyond(states, low, high, tol):
        for k in states:
            if low is not None and lam[k] < float(low.load_factor) - tol:
                return k, "below", low
            if high is not None and lam[k] > float(high.load_factor) + tol:
                return k, "above", high
        return None

    if limits:
        first = limits[0]
        if maximum(first):
            found.append(beyond(range(0, int(first.after_step) + 1), None, first, tau + width(first)))
        for p, q in zip(limits, limits[1:]):
            low, high = (p, q) if float(p.load_factor) <= float(q.load_factor) else (q, p)
            if maximum(p) and maximum(q):
                low = None                              # a minimum lies between two maxima
            elif not maximum(p) and not maximum(q):
                high = None                             # a maximum lies between two minima
            found.append(beyond(range(int(p.after_step) + 1, int(q.after_step) + 1), low, high,
                                tau + max(width(p), width(q))))
        end = limits[-1]
        side = (None, end) if maximum(end) else (end, None)
        found.append(beyond(range(int(end.after_step) + 1, last + 1), *side, tau + width(end)))
    found = [f for f in found if f is not None]
    if found:
        k, where, c = min(found, key=lambda f: f[0])
        out["a"] = (k, f"state {k} (λ {lam[k]:.6g}) lies {where} the limit point at {float(c.load_factor):.8g} "
                       f"placed after state {int(c.after_step)}")
    placed = {int(c.after_step) for c in limits}
    for k in range(1, last):
        if (lam[k] - lam[k - 1]) * (lam[k + 1] - lam[k]) < 0 and not (
                _indicators_changed(count, sign, k - 1, k) or _indicators_changed(count, sign, k, k + 1)
                or (k - 1) in placed or k in placed):
            out["b"] = (k, f"λ turns at state {k} (λ {lam[k]:.6g}) with no change of the critical-point indicators "
                           f"(negative-eigenvalue count {count[k]}, sign of det K {sign[k]}, from state {k - 1} to "
                           f"{k + 1}): the path reversed its direction or a limit point was missed")
            break
    return out


def unplaced_limits(result):
    """The first two placed limit points of the same class in a row, on the stored states only (no solve):
    ``(state, words)`` or None. Two maxima in a row have a minimum between them that the path did not place, and two
    minima a maximum; the words name the lowest (highest) state strictly between them, whatever its depth. Arc
    length with the critical points searched only, and the same class test as limit_contradictions."""
    s = result.solved
    if result.inputs["control"] != "arc_length" or not result.inputs["critical_points"]:
        return None
    lam = np.asarray(s.load_factor, dtype=float)
    last = len(lam) - 1
    limits = sorted((c for c in result.critical_points() if c.kind == "limit"), key=lambda c: c.after_step)

    def maximum(c):
        a = int(c.after_step)
        return float(c.load_factor) >= 0.5 * (lam[a] + lam[min(a + 1, last)])

    for p, q in zip(limits, limits[1:]):
        a, b = int(p.after_step), int(q.after_step)
        if maximum(p) != maximum(q) or b <= a:
            continue
        between = range(a + 1, b + 1)
        k = min(between, key=lambda i: lam[i]) if maximum(p) else max(between, key=lambda i: lam[i])
        verb, what = ("falls", "minimum") if maximum(p) else ("rises", "maximum")
        return a, (f"between the limit points placed after states {a} and {b} the load factor {verb} to "
                   f"{lam[k]:.6g} (state {k}): a {what} there is not placed")
    return None


def _return_reason(result):
    """(c)'s words after W-PATH-DOUBLED-BACK: what the rerun with half the step found, or why none was made."""
    back = getattr(result.solved, "path_return", None)
    if back is None or back["reason"] is None:
        return ""
    if not back["rerun"]:
        if back["reason"].startswith("no rerun with half the step was made:"):
            return ". " + back["reason"][0].upper() + back["reason"][1:]
        return ". No rerun with half the step was made (the engine's confirm_returns was off)"
    return (f". {back['reason'][0].upper()}{back['reason'][1:]} (the rerun cost {back['factorizations']} "
            f"factorizations and {back['rerun_states']} states)")


def _diagnostics(doc, result, path):
    from physmat.units import Diagnostic
    coarse, needed = _coarse_compressed(result)
    if len(coarse) == 1:
        (run, count, (st, n)), = coarse
        names = ", ".join(run)
        doc.diagnostics.append(Diagnostic("W-COARSE-COMPRESSED-MEMBER", f"{BLOCK}.members.{run[0]}", (
            f"member{'s' if len(run) > 1 else ''} {names} {'are' if len(run) > 1 else 'is'} in compression (N = "
            f"{n:.6g} N at state {st}) and split into {count} element{'s' if count != 1 else ''} along "
            f"{'their' if len(run) > 1 else 'its'} straight run; galerkin.frame3d needs {needed} per member for a "
            f"buckling or limit load within 1 %; give subdivision_count {needed} or more")))
    elif coarse:
        # one warning per document: a polygonal arch has a straight run per chord, and one warning each would bury
        # the rest
        runs = "; ".join(f"{', '.join(run)} ({count})" for run, count, _ in coarse)
        run, _count, (st, n) = min(coarse, key=lambda c: c[2][1])
        doc.diagnostics.append(Diagnostic("W-COARSE-COMPRESSED-MEMBER", f"{BLOCK}.members.{coarse[0][0][0]}", (
            f"{len(coarse)} straight runs of beams are in compression with fewer than {needed} elements each "
            f"(members, and elements per run): {runs}; the most compressed is {', '.join(run)} (N = {n:.6g} N at "
            f"state {st}). galerkin.frame3d needs {needed} elements per member for a buckling or limit load within "
            f"1 %; give subdivision_count {needed} or more. A curved member drawn as straight chords counts each "
            "chord as a run of its own, so the warning cannot tell whether the chords together resolve its "
            f"buckling: compare with the chords split in {needed}")))
    for k, lam, message, jumped in _jumps(doc, result):
        engine = message.split(": ", 1)[1]
        doc.diagnostics.append(Diagnostic("W-PATH-JUMP", f"{path}.path.load_factors[{k}]", (
            f"load factor {lam:.12g}: the converged state lies on another branch of the path: the step jumped "
            f"(the engine: {engine}); follow the path with control arc_length" if jumped else
            f"load factor {lam:.12g}: the step may have jumped to another branch of the path: its displacement "
            "increment per unit load factor stands out against the previous step's, as after a jump, but also on "
            "a path that softens fast near a critical point, and the engine's secant check found the step "
            f"continuous (the engine: {engine}); compare with control arc_length")))
    points = result.critical_points()
    for what, k, message in _engine_warnings(result):
        if what == "indicators":
            lam = float(result.inputs["load_factors"][k])
            found = _INDICATOR_WORDS.search(message)
            how = ("" if found is None else
                   f" (negative eigenvalues of the symmetric tangent {found.group('na')} -> {found.group('nb')}, "
                   f"sign of det K {found.group('sa')} -> {found.group('sb')})")
            since = "the previous load factor" if found is None else f"load factor {float(found.group('a')):.12g}"
            doc.diagnostics.append(Diagnostic("W-CRITICAL-POINT-PASSED", f"{path}.path.load_factors[{k}]", (
                f"load factor {lam:.12g}: the critical-point indicators changed since {since}{how}: a limit point or "
                "a bifurcation lies between the two, and load control neither places nor classifies it, so the "
                "summary lists no critical point there; the states from here on may lie past it, on an unstable or "
                "another branch. Follow the path with control arc_length to place it")))
        elif what == "unplaced":
            c = points[k]
            lo, hi = (float(v) for v in c.bracket_load_factor)
            found = _UNPLACED_WORDS.match(message)
            why = f" ({found.group('why')})" if found else ""
            doc.diagnostics.append(Diagnostic("W-CRITICAL-POINT-UNPLACED", f"{path}.path", (
                f"the {c.kind} point after state {c.after_step} could not be placed to the engine's tolerance: the "
                f"bisection stopped{why} with the bracket at load factors {lo:.12g} to {hi:.12g} "
                f"({float(c.bracket_width):.3g} m in the engine's scaled displacement), and its load factor "
                f"{float(c.load_factor):.12g} is interpolated in that bracket (summary critical_points[{k}].bracket). "
                "A bracket the bisection cannot enter can mean that the arc-length step crossed to another branch "
                "of the path: run the path again with a smaller path.arc_length.maximum and compare the two")))
        elif what == "branch":
            found = _BRANCH_WORDS.match(message)
            doc.diagnostics.append(Diagnostic("W-PATH-BRANCH-UNSURE", f"{path}.path", (
                f"the arc-length step to state {found.group('step')}, between load factors "
                f"{float(found.group('a')):.12g} and {float(found.group('b')):.12g}, may have changed branch: at the "
                f"minimum arc length ({float(found.group('ds')):.3g} m in the engine's scaled displacement) no state "
                "lies near the middle of its chord. The test is a sign, not a proof. Rerun with a smaller "
                "path.arc_length.minimum and maximum, and compare with control load below the first limit point")))
        elif what == "returned":
            found = _RETURN_WORDS.match(message)
            doc.diagnostics.append(Diagnostic("W-PATH-DOUBLED-BACK", f"{path}.path", (
                f"state {found.group('i')} came back within {float(found.group('d')):.3g} m of state "
                f"{found.group('j')} at load factor {float(result.solved.load_factor[int(found.group('j'))]):.12g} "
                f"after leaving it (the path went "
                f"{float(found.group('far')):.3g} m away from it in between; distances in the engine's scaled norm "
                "of the displacement and the load factor): the path may have doubled back onto a branch it already "
                "followed, or the equilibrium path may be a closed loop; check with a smaller "
                f"path.arc_length.maximum{_return_reason(result)}")))
        elif what == "other":
            doc.diagnostics.append(Diagnostic("W-FRAME-ENGINE", path, f"the engine warned: {message}"))
    l3 = limit_contradictions(result)
    if l3["a"] is not None or l3["b"] is not None:
        first = sorted((f for f in (l3["a"], l3["b"]) if f is not None), key=lambda f: f[0])
        words = first[0][1] + "".join(f"; also, {f[1]}" for f in first[1:])
        doc.diagnostics.append(Diagnostic("W-LIMIT-POINT-CONTRADICTED", f"{path}.path", (
            f"{words}. The path's own states contradict its placed limit points: it may have reversed onto a "
            "branch it already followed or left its branch, or a limit point was missed; check with a smaller "
            "path.arc_length.maximum (the check reads the stored states only)")))
    unplaced = unplaced_limits(result)
    if unplaced is not None:
        doc.diagnostics.append(Diagnostic("I-LIMIT-POINT-UNPLACED", f"{path}.path", (
            f"{unplaced[1]}. The list of limit points is incomplete there; place it with a smaller "
            "path.arc_length.maximum (the check reads the stored states only)")))
    end = _end_unstable(result)
    if end is not None:
        lam = float(result.solved.load_factor[-1])
        doc.diagnostics.append(Diagnostic("W-PATH-END-UNSTABLE", f"{path}.path", (
            f"the final state's stability was not determined (state {end['state']}, load factor {lam:.12g}): the "
            "engine could not verify the negative-eigenvalue count of its symmetric tangent; it is not known to be "
            "stable. Compare with control load below the first limit point and with a smaller "
            "path.arc_length.maximum" if end["count"] is None else
            f"the final state is unstable: a real structure held by this load would not stay there; the path may "
            f"also have changed branch (state {end['state']}, load factor {lam:.12g}: {end['count']} negative "
            f"eigenvalue{'s' if end['count'] != 1 else ''} of the symmetric tangent, 0 at the start). An unstable "
            "end can be right, for example a path stopped on a descending branch. To check the branch, rerun with a "
            "smaller path.arc_length.maximum, and compare with control load below the first limit point")))
    above = _load_above_limit(result)
    if above is not None:
        again = (f"λ = 1 is reached again at state {above['again'][0]} (load factor {above['again'][1]:.12g}), after "
                 "the limit (snap-through)" if above["again"] is not None
                 else "λ = 1 is not reached on the computed path")
        doc.diagnostics.append(Diagnostic("W-LOAD-ABOVE-LIMIT", f"{path}.nodal_loads", (
            f"This frame does not carry the load you gave it: the path reaches a limit point at load factor "
            f"{above['limit']:.12g} (< 1) after state {above['after_step']}; the largest load factor before it is "
            f"{above['largest_before']:.12g} at state {above['largest_state']}; {again}")))
    b = _bifurcation_below_load(result)
    if b is not None:
        doc.diagnostics.append(Diagnostic("W-BIFURCATION-BELOW-LOAD", f"{path}.nodal_loads", (
            f"the path passes a bifurcation at load factor {float(b.load_factor):.12g} (< 1) after state "
            f"{b.after_step}: the load you gave is {1.0 / float(b.load_factor):.6g} times this buckling load. The "
            "perfect structure carries the full load only on its unbuckled branch, which is unstable past the "
            "bifurcation; a structure with any imperfection buckles near it and follows another path. To follow "
            "the buckled path, add a small imperfection (for example a sideways load of 1e-3 of the load at the "
            "loaded node)")))
    y = result.yield_exceeded()
    if y is not None:
        point = "" if y["section_point"] is None else f", section point {y['section_point']}"
        kind = {"section points": "fibre stress", "axial (truss bar)": "axial stress |N/A| (a truss bar)",
                "axial only (no section points)": "axial stress |N/A| (its section has no section points, so the "
                                                  "bending stress is left out: a lower bound)"}[y["basis"]]
        others = [n for n in y["members_over"] if n != y["member"]]
        also = f"; also over yield there: {', '.join(others)}" if others else ""
        doc.diagnostics.append(Diagnostic("W-YIELD-EXCEEDED", f"materials.{y['material']}.yield_stress", (
            f"a stress exceeds yield_stress first at state {y['state']} (load factor {y['load_factor']:.12g}): "
            f"the largest there, against its yield_stress, is the {kind} {y['stress']:.6g} Pa of member "
            f"{y['member']} at node {y['node']}{point}, over yield_stress {y['yield_stress']:.6g} Pa of material "
            f"{y['material']}{also}; {TYPE} keeps the material linear elastic, so the result past this state is not "
            "physical for that material")))


# ----------------------------------------------------------------------------- the result

#: result array -> (registry quantity or None for a structural array, location)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes"),
    "member_connectivity": (None, "members"),
    "member_of_element": (None, "members"),
    "load_factor": ("load_factor", "states"),
    "displacement": ("displacement", "states"),
    "rotation": ("rotation", "states"),
    "reaction_force": ("reaction_force", "states"),
    "reaction_moment": ("reaction_moment", "states"),
    "frame_transform": (None, "states"),
    "end_force": ("end_force", "states"),
    "end_moment": ("end_moment", "states"),
    "maximum_normal_stress": ("maximum_normal_stress", "states"),
    "critical_point_load_factor": ("critical_point_load_factor", "critical_points"),
    "critical_point_kind": (None, "critical_points"),
    "critical_point_displacement": ("critical_point_displacement", "critical_points"),
    "negative_eigenvalue_count": ("negative_eigenvalue_count", "states"),
}

NOTES = {
    "end_stable": (
        "The end state (state {state}) is stable: the symmetric tangent there has no negative eigenvalue.",
        "끝 상태(상태 {state})는 안정합니다: 그곳의 대칭 접선에는 음의 고유값이 없습니다."),
    "end_unstable": (
        "The end state (state {state}) is unstable: the symmetric tangent there has {count} negative eigenvalue(s).",
        "끝 상태(상태 {state})는 불안정합니다: 그곳의 대칭 접선에는 음의 고유값이 {count}개 있습니다."),
    "end_not_determined": (
        "The stability of the end state (state {state}) was not determined: its negative-eigenvalue count was not "
        "computed (critical_points false) or could not be verified.",
        "끝 상태(상태 {state})의 안정성은 정해지지 않았습니다: 음의 고유값 수를 계산하지 않았거나(critical_points "
        "false) 확인할 수 없었습니다."),
    "elastic": (
        "The material stays linear elastic in this kind: no yield is modelled. largest_fibre_stress is the largest "
        "|σ| = |N/A + My z/Iy − Mz y/Iz| at the member ends and section points; W-YIELD-EXCEEDED marks the first state "
        "past a material's yield_stress, beyond which the result is not physical for that material.",
        "이 종류에서 재료는 선형 탄성으로 남습니다. 항복은 모델링하지 않습니다. largest_fibre_stress는 부재 끝과 단면점에서 "
        "가장 큰 |σ| = |N/A + My z/Iy − Mz y/Iz|입니다. W-YIELD-EXCEEDED는 재료의 yield_stress를 처음 넘는 상태를 "
        "표시하며, 그 뒤의 결과는 그 재료에서 물리적이지 않습니다."),
    "bifurcation": (
        "The path passes a bifurcation at load factor {lam} (after state {after}) and stays on its primary branch: "
        "a perfect structure stays on this path, so a perfect straight column stays straight here. A small sideways "
        "load (an imperfection, for example 1e-3 of the load across the member at the loaded node) shows the "
        "buckled path.",
        "경로가 하중 계수 {lam}(상태 {after} 다음)에서 분기점을 지나며 주 경로에 머뭅니다. 완전한 구조는 이 경로에 "
        "남으므로, 곧은 완전 기둥은 여기서 곧게 남습니다. 작은 옆 하중(불완전성, 예: 하중 절점에서 부재를 가로지르는 "
        "하중의 1e-3)을 주면 좌굴한 경로가 보입니다."),
    "limit": (
        "This frame does not carry the full load: the path reaches a limit point at load factor {lam} (< 1) after "
        "state {after}. The largest load factor on the path before the limit is {big} at state {state}. {again}",
        "이 골조는 주어진 하중 전체를 견디지 못합니다: 경로가 상태 {after} 다음, 하중 계수 {lam}(< 1)에서 극한점에 "
        "이릅니다. 극한점 전 경로의 가장 큰 하중 계수는 상태 {state}의 {big}입니다. {again_ko}"),
    "jump": (
        "The converged state at load factor {lam} (path.load_factors[{k}]) lies on another branch of the path: the "
        "step jumped past a limit point. Follow the path with control arc_length.",
        "하중 계수 {lam}(path.load_factors[{k}])에서 수렴한 상태는 경로의 다른 가지에 있습니다: 단계가 극한점을 건너 "
        "뛰었습니다. control arc_length로 경로를 따라가십시오."),
    "possible_jump": (
        "The step to load factor {lam} (path.load_factors[{k}]) may have jumped to another branch of the path: its "
        "displacement per unit load factor stands out against the previous step's, but the engine's secant check "
        "found it continuous; a path that softens fast near a critical point does the same. Compare with control "
        "arc_length.",
        "하중 계수 {lam}(path.load_factors[{k}])로 가는 단계는 경로의 다른 가지로 건너뛰었을 수 있습니다: 단위 하중 "
        "계수당 변위가 앞 단계보다 두드러지지만, 엔진의 할선 검사는 이 단계를 연속으로 보았습니다. 임계점 가까이에서 빠르게 "
        "물러지는 경로도 그렇습니다. control arc_length와 비교하십시오."),
}


class FrameLargeRunResult:
    """The result of a large-displacement frame document: the model (``simcase.mechanics_frame.FrameModel``), the
    engine's ``FrameNonlinearResult`` (``solved``; of the converged part when the path stopped), the engine's keyword
    arguments, the timings and ``stopped`` ((load factor reached, target, reason) or None)."""

    def __init__(self, doc, model, solved, inputs, timings, stopped=None):
        self.doc = doc
        self.model = model
        self.solved = solved
        self.function = ENGINE
        self.inputs = inputs
        self.timings = timings
        self.stopped = stopped
        self.log = []
        self._summary = None
        self._stress = None
        self.physics_type = TYPE
        self.result_format = RESULT_FORMAT
        self.field_layout = FIELD_LAYOUT

    @property
    def complete(self) -> bool:
        return self.stopped is None

    def critical_points(self):
        """The engine's critical points in path order."""
        return tuple(sorted(self.solved.critical_points, key=lambda c: (c.after_step, c.bracket_width)))

    # -- the largest fibre stress

    def fibre_stress(self):
        """``(sigma (S,) or None, where [(element, end, point)] per state, missing member names)``: the signed σ of
        the largest |σ| = |N/A + My z/Iy − Mz y/Iz| over every galerkin member with section points, both ends and the
        points, from the engine's end forces (the same section points ``mechanics.frame3d`` uses)."""
        if self._stress is None:
            m, s = self.model, self.solved
            ends = np.asarray(s.end_forces, dtype=float)
            count = ends.shape[0]
            best = np.zeros(count)
            place = np.full((count, 3), -1, dtype=np.int64)          # (element, end 0/1, point) per state
            missing = []
            have = False
            for mname in m.member_names:
                if not len(m.members[m.elements_of[mname][0]].section.section_points):
                    missing.append(mname)
            for i, member in enumerate(m.members):
                sec = member.section
                pts = np.asarray(sec.section_points, dtype=float).reshape(-1, 2)
                if not len(pts):
                    continue
                have = True
                iy, iz = sec.second_moment_of_area
                for end, base in (("start", 0), ("end", 6)):
                    n, my, mz = ends[:, i, base], ends[:, i, base + 4], ends[:, i, base + 5]
                    sigma = (n[:, None] / sec.cross_section_area + my[:, None] * pts[None, :, 1] / iy
                             - mz[:, None] * pts[None, :, 0] / iz)
                    if end == "start":
                        sigma = -sigma                   # the section's own sign at the start face
                    k = np.argmax(np.abs(sigma), axis=1)
                    value = sigma[np.arange(count), k]
                    take = (place[:, 0] < 0) | (np.abs(value) > np.abs(best))
                    best[take] = value[take]
                    place[take] = np.stack([np.full(count, i), np.full(count, base // 6), k], axis=1)[take]
            where = [None if row[0] < 0 else (int(row[0]), ("start", "end")[int(row[1])], int(row[2]))
                     for row in place]
            self._stress = (best if have else None, where, missing)
        return self._stress

    def _stress_place(self, st):
        m = self.model
        i, end, point = self.fibre_stress()[1][st]
        node = m.members[i].start if end == "start" else m.members[i].end
        return {"member": m.member_names[m.element_member[i]], "node": m.node_names[node], "section_point": point,
                "element": i, "end": end}

    def _member_stress(self, i):
        """``(|σ| (S,), (end, section point or None) per state, basis)`` of galerkin member i: the largest |σ| over
        both ends and the section points of a beam with points ("section points"); |N/A| at both ends of a truss bar,
        which carries the axial force only ("axial (truss bar)"), and of a beam without points, a lower bound that
        leaves the bending out ("axial only (no section points)")."""
        member = self.model.members[i]
        ends = np.asarray(self.solved.end_forces, dtype=float)[:, i, :]
        sec = member.section
        pts = np.asarray(sec.section_points, dtype=float).reshape(-1, 2)
        truss = getattr(member, "kind", "beam") == "truss"
        if truss or not len(pts):
            sigma = np.abs(ends[:, [0, 6]]) / sec.cross_section_area
            end = np.argmax(sigma, axis=1)
            return (sigma[np.arange(len(end)), end], [(("start", "end")[e], None) for e in end],
                    "axial (truss bar)" if truss else "axial only (no section points)")
        iy, iz = sec.second_moment_of_area
        sigma = np.stack([np.abs(ends[:, base][:, None] / sec.cross_section_area
                                 + ends[:, base + 4][:, None] * pts[None, :, 1] / iy
                                 - ends[:, base + 5][:, None] * pts[None, :, 0] / iz) for base in (0, 6)], axis=1)
        flat = sigma.reshape(len(sigma), -1)
        k = np.argmax(flat, axis=1)
        return (flat[np.arange(len(k)), k], [(("start", "end")[j // len(pts)], int(j % len(pts))) for j in k],
                "section points")

    def yield_exceeded(self):
        """The first state where |σ| of a member exceeds its material's ``yield_stress``, with the member most over
        its yield stress at that state (the largest |σ| / yield_stress): |σ| at the section points of a beam, |N/A|
        of a truss bar and, as a lower bound, of a beam without section points (``_member_stress``)."""
        m, s = self.model, self.solved
        materials = self.doc.si["materials"]
        block = mf._block(self.doc)
        rows = []
        for i in range(len(m.members)):
            mname = m.member_names[m.element_member[i]]
            mat = block["members"][mname]["material"]
            limit = (materials.get(mat) or {}).get("yield_stress")
            if limit is not None:
                rows.append((i, mname, mat, float(limit), *self._member_stress(i)))
        if not rows:
            return None
        ratio = np.stack([sigma / limit for _i, _m, _mat, limit, sigma, _w, _b in rows], axis=1)     # (S, rows)
        over = np.flatnonzero((ratio > 1.0).any(axis=1))
        if not len(over):
            return None
        st = int(over[0])
        i, mname, mat, limit, sigma, where, basis = rows[int(np.argmax(ratio[st]))]
        end, point = where[st]
        member = m.members[i]
        node = member.start if end == "start" else member.end
        return {"state": st, "load_factor": float(s.load_factor[st]), "stress": float(sigma[st]),
                "yield_stress": limit, "material": mat, "member": mname, "node": m.node_names[node],
                "section_point": point, "basis": basis,
                "members_over": sorted({rows[j][1] for j in np.flatnonzero(ratio[st] > 1.0)})}

    # -- arrays

    def arrays(self) -> dict:
        m, s = self.model, self.solved
        ends = np.asarray(s.end_forces, dtype=float).reshape(len(s.load_factor), len(m.members), 2, 2, 3)
        points = self.critical_points()
        out = {"node_coordinates": np.asarray(m.nodes, dtype=float),
               "member_connectivity": np.array([[x.start, x.end] for x in m.members], dtype=np.int64),
               "member_of_element": np.asarray(m.element_member, dtype=np.int64),
               "load_factor": np.asarray(s.load_factor, dtype=float),
               "displacement": np.asarray(s.displacement, dtype=float),
               "rotation": np.asarray(s.rotation, dtype=float),
               "reaction_force": np.asarray(s.reaction_force, dtype=float),
               "reaction_moment": np.asarray(s.reaction_moment, dtype=float),
               "frame_transform": np.asarray(s.frame, dtype=float),
               "end_force": np.ascontiguousarray(ends[:, :, :, 0, :]),
               "end_moment": np.ascontiguousarray(ends[:, :, :, 1, :]),
               "negative_eigenvalue_count": np.asarray(s.negative_eigenvalue_count, dtype=np.int64)}
        sigma = self.fibre_stress()[0]
        if sigma is not None:
            out["maximum_normal_stress"] = np.asarray(sigma, dtype=float)
        out["critical_point_load_factor"] = np.array([c.load_factor for c in points], dtype=float)
        out["critical_point_kind"] = np.array([c.kind for c in points], dtype="<U11")
        out["critical_point_displacement"] = np.asarray([np.asarray(c.displacement, dtype=float) for c in points],
                                                        dtype=float).reshape(len(points), len(m.nodes), 3)
        return out

    def critical_point_search(self) -> str:
        """How the path looked for critical points: "placed" (arc length, critical_points true), "not searched"
        (critical_points false) or "not placed under load control" (the indicators are checked at each load factor,
        W-CRITICAL-POINT-PASSED, but no point is placed or listed)."""
        if not self.inputs["critical_points"]:
            return "not searched"
        return "placed" if self.inputs["control"] == "arc_length" else "not placed under load control"

    def headline(self) -> str:
        m, s = self.model, self.solved
        size = f"{len(m.member_names)} members ({len(m.members)} galerkin members), {len(m.node_names)} nodes"
        search = self.critical_point_search()
        points = (", ".join(f"{c.kind} {c.load_factor:.6g}" for c in self.critical_points()) or "none"
                  if search == "placed" else search)
        end = end_state(self)
        stability = end["stability"] + ("" if end["count"] is None else
                                        f" ({end['count']} negative eigenvalue{'s' if end['count'] != 1 else ''})")
        if _end_unstable(self) is not None:
            stability += ", W-PATH-END-UNSTABLE"
        return (f"{ENGINE}: {size}; {len(s.load_factor)} converged states, last load factor "
                f"{float(s.load_factor[-1]):.6g}; critical points: {points}; end state: {stability}")

    def summary(self) -> dict:
        """The result's summary, computed once (treat it as read-only)."""
        if self._summary is None:
            self._summary = self._make_summary()
        return self._summary

    def _make_summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, m, s = self.doc, self.model, self.solved
        name, p, path = _entry(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape)}
                  for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        lam = np.asarray(s.load_factor, dtype=float)
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
                  **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "engine": f"galerkin.frame3d.{ENGINE}",
                  "frame": {"nodes": m.doc_nodes, "interior_nodes": len(m.node_names) - m.doc_nodes,
                            "members": len(m.member_names), "galerkin_members": len(m.members),
                            "node_names": list(m.node_names), "member_names": list(m.member_names)},
                  "study": {"type": "single"}}
        used = sorted({rec["material"] for rec in mf._block(doc)["members"].values()})
        result["materials"] = results_common.material_summary({k: doc.si["materials"][k] for k in used
                                                               if k in doc.si["materials"]})
        result["material_model"] = "linear elastic"
        result["control"] = self.inputs["control"]
        result["complete"] = self.complete
        if not self.complete:
            reached, target, reason = self.stopped
            result["stopped"] = {"at_load_factor": vo(reached, "load_factor"), "target": target, "reason": reason}
        result["state_count"] = int(len(lam))
        result["last_load_factor"] = vo(float(lam[-1]), "load_factor")
        result["full_load_reached"] = bool(np.any(lam >= 1.0))
        last = np.linalg.norm(np.asarray(s.displacement[-1], dtype=float), axis=1)
        a = int(np.argmax(last))
        result["maximum_displacement"] = {**vo(float(last[a]), "maximum_displacement"),
                                          "at": {"node": m.node_names[a]}, "state": int(len(lam) - 1),
                                          "over": "nodes at the last state"}
        points = []
        for c in self.critical_points():
            u = np.linalg.norm(np.asarray(c.displacement, dtype=float), axis=1)
            b = int(np.argmax(u))
            points.append({"kind": c.kind, "load_factor": vo(float(c.load_factor), "load_factor"),
                           "after_step": int(c.after_step), "refined": bool(c.refined),
                           "bracket": {"load_factor": ta([float(v) for v in c.bracket_load_factor], "load_factor"),
                                       "length": vo(float(c.bracket_width), "length")},
                           "largest_displacement": {**vo(float(u[b]), "displacement"), "node": m.node_names[b]}})
        result["critical_points"] = points
        result["critical_point_search"] = self.critical_point_search()
        end = end_state(self)
        result["end_state"] = {"stability": end["stability"], "state": end["state"],
                               "negative_eigenvalue_count": end["count"]}
        sigma, _where, missing = self.fibre_stress()
        if sigma is None:
            result["largest_fibre_stress"] = "not available"
        else:
            st = int(np.argmax(np.abs(sigma)))
            place = self._stress_place(st)
            result["largest_fibre_stress"] = {**vo(float(sigma[st]), "maximum_normal_stress"), "state": st,
                                              "load_factor": vo(float(lam[st]), "load_factor"),
                                              "member": place["member"], "node": place["node"],
                                              "end": place["end"], "section_point": place["section_point"],
                                              "over": "every member end and section point, every state"}
        if missing:
            result["largest_fibre_stress_not_available"] = missing
        notes = [{"topic": "elastic", "en": NOTES["elastic"][0], "ko": NOTES["elastic"][1]}]
        words = dict(state=end["state"], count=end["count"])
        topic = "end_" + end["stability"].replace(" ", "_")
        notes.append({"topic": topic, "en": NOTES[topic][0].format(**words), "ko": NOTES[topic][1].format(**words)})
        above = _load_above_limit(self)
        if above is not None:
            if above["again"] is not None:
                again = (f"λ = 1 is reached again at state {above['again'][0]} (load factor "
                         f"{above['again'][1]:.12g}), after the limit: the frame snaps through.")
                again_ko = (f"극한점 뒤 상태 {above['again'][0]}(하중 계수 {above['again'][1]:.12g})에서 λ = 1에 다시 "
                            "이릅니다: 골조가 뛰어 넘습니다(snap-through).")
            else:
                again = "λ = 1 is not reached on the computed path."
                again_ko = "계산한 경로에서는 λ = 1에 이르지 않습니다."
            words = dict(lam=f"{above['limit']:.12g}", after=above["after_step"], big=f"{above['largest_before']:.12g}",
                         state=above["largest_state"], again=again, again_ko=again_ko)
            notes.append({"topic": "limit", "en": NOTES["limit"][0].format(**words),
                          "ko": NOTES["limit"][1].format(**words)})
            result["load_above_limit"] = {
                "limit_load_factor": vo(above["limit"], "load_factor"), "after_step": above["after_step"],
                "largest_load_factor_before": {**vo(above["largest_before"], "load_factor"),
                                               "state": above["largest_state"]},
                "full_load_reached_again": (None if above["again"] is None else
                                            {"state": above["again"][0],
                                             **vo(above["again"][1], "load_factor")})}
        b = _bifurcation_below_load(self)
        if b is not None:
            result["bifurcation_below_full_load"] = {"load_factor": vo(float(b.load_factor), "load_factor"),
                                                     "after_step": int(b.after_step)}
        for c in self.critical_points():
            if c.kind == "bifurcation":
                words = dict(lam=f"{c.load_factor:.12g}", after=c.after_step)
                notes.append({"topic": "bifurcation", "en": NOTES["bifurcation"][0].format(**words),
                              "ko": NOTES["bifurcation"][1].format(**words)})
                break
        jumps = _jumps(doc, self)
        for k, value, _message, jumped in jumps:
            words = dict(lam=f"{value:.12g}", k=k)
            topic = "jump" if jumped else "possible_jump"
            notes.append({"topic": topic, "en": NOTES[topic][0].format(**words),
                          "ko": NOTES[topic][1].format(**words)})
        result["path_jumps"] = [{"index": k, **vo(value, "load_factor")} for k, value, *_ in jumps]
        result["notes"] = notes
        result["engine_warnings"] = list(s.warnings)
        reactions = {}
        held = set(p.get("held") or {})
        for node in [n for n in m.node_names if n in held]:
            b = m.node_index[node]
            reactions[node] = {"force": ta(s.reaction_force[-1, b], "reaction_force"),
                               "moment": ta(s.reaction_moment[-1, b], "reaction_moment")}
        result["reactions"] = {"state": int(len(lam) - 1), "nodes": reactions}
        results_common.dumps_summary(result)
        return result

    def _array_items(self):
        yield from self.arrays().items()

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``; a stopped path's partial result is saved the same way."""
        from . import results_common
        from .joule3d import _write_npz
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete frame result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": self.result_format, "field_layout": self.field_layout,
                         "metadata_json": results_common.metadata_json(summary)}
                owned.write("fields.npz", lambda f: _write_npz(f, self._array_items(), extra))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def summary_frame_large(doc) -> str:
    doc.validate()
    name, p, path = _entry(doc)
    block = mf._block(doc)
    n = block.get("subdivision_count", 1)
    spec = p["path"]
    if spec["control"] == "load":
        factors = load_factor_list(spec)
        how = f"load control, {len(factors)} load factors to {float(factors[-1]):.6g}"
    else:
        how = "arc length"
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {TYPE}, {len(block['nodes'])} nodes, {len(block['members'])} members "
           f"(each in {n} part{'s' if n != 1 else ''} unless it says otherwise), {len(block['sections'])} sections",
           "  held " + (", ".join(f"{node} {'/'.join(comps)}" for node, comps in (p.get('held') or {}).items())
                        or "nothing"),
           f"  path: {how}; nodal loads at {', '.join(load['node'] for load in p.get('nodal_loads') or [])}",
           f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}"]
    return "\n".join(out)


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=107,
    validate=validate_frame_large, run=run_frame_large, summary=summary_frame_large,
    result_types=(FrameLargeRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for the frame types",
    slots=all_slots(), forms_03=frozenset({"frame"}), accepts_on_event=True))
KINDS = (KIND,)
