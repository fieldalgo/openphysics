# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.shell_large_displacement3d``: the static path of a shell under large displacements and rotations, through
buckling, written as a format 0.3 document and solved by ``galerkin.shell_path.solve_laminated_shell_path``.

The rectangle, surface, section, supports and loads are those of ``mechanics.shell3d``, read by the same code
(``simcase.mechanics_shell``). The physics entry adds the ``path``, in the words of
``mechanics.frame_large_displacement3d``, and an ``imperfection``. The result has one row per converged state. See
``docs/packages/simcase/shell_large_displacement3d.md``.
"""

from __future__ import annotations

import math
import time
import warnings

import numpy as np

from . import mechanics_shell as shell
from .diagnostics import Diagnostic, DocumentError
from .mechanics_frame_large import load_factor_list, state_events
from .registry import PhysicsKind, register

TYPE = "mechanics.shell_large_displacement3d"
TYPES = (TYPE,)
KIND_NAME = "shell_large_displacement3d"
RESULT_FORMAT = "mechanics.shell_large_displacement3d-result-v1"
FIELD_LAYOUT = "shell3d-path-v1"
#: what the load factor multiplies
LOADS = ("gauge_pressure", "traction", "point_forces")
OWN_KEYS = ("path", "pressure_load", "imperfection")
ENTRY_KEYS = shell.ENTRY_KEYS[shell.SHELL] - {"failure"} | set(OWN_KEYS)
#: ``path.arc_length`` key -> argument of the engine
ARC_KEYS = {"initial_load_factor": "first_load_factor_step", "maximum": "largest_step", "max_steps": "step_limit",
            "stop_load_factor": "stop_load_factor", "stop_displacement": "stop_displacement"}
MAX_STEPS = 200
#: the most triangles one document solves: every step factors the shell's stiffness several times
MAX_TRIANGLES = 20_000
#: seconds and bytes that a state takes per triangle, measured with 8,192 and 20,000 of them on one core; the summary says so
#: from this many triangles on
SECONDS_PER_TRIANGLE, BYTES_PER_TRIANGLE, LARGE = 4e-3, 3e5, 2000
MAX_LOAD_FACTORS = 10_000
#: a state at a load factor this close below 1 carries the full load
FULL = 1.0 - 1e-9
PRESSURE_NOTE = ("the pressure keeps its direction and acts on the undeformed area; a pressure that follows the surface can "
                 "give another path")
REFUSED_KEYS = {
    "failure": f"{TYPE} evaluates no ply failure; remove failure, a ply_discount study and the strengths, or use "
               "mechanics.shell3d, whose deflections are small",
    "critical_points": f"{TYPE} always looks for the critical points; remove critical_points"}
REFUSED_ARC_KEYS = {
    "initial": "this engine's first step goes to a load factor, not along a length: give initial_load_factor",
    "minimum": "this engine shortens its steps by itself; remove minimum",
    "desired_iterations": "this engine sizes its steps by how far the path turns; remove desired_iterations"}
#: cells per half-wave of an imperfection: with fewer its crests fall between the vertices
CELLS_PER_HALF_WAVE = 4
#: the drop of the force that drives held values, over its largest value, that counts as a fall
FORCE_DROP = 1e-6
#: the beginnings of the engine's sentences that a diagnostic of this kind says in the document's words
TOLD = ("the path is unstable from", "at steps ", "state ", "the path ended early")
#: and those passed on as they are: beginning -> (code, path under the document or None for the physics entry)
PASSED_ON = {"before any load, as the temperatures": ("W-UNSTABLE-BEFORE-LOAD", None),
             "as the temperatures come up, the path": ("W-PATH-BRANCH-UNSURE", None),
             "the largest strain is": ("W-SMALL-STRAIN", None),
             "a point turned by": ("W-FACET-ROTATION", "mesh.subdivision_count")}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}"


# ----------------------------------------------------------------------------- slots

def all_slots():
    """The physics slots of the type and the document entries it shares (``simcase.slots``), data only."""
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity, forms=("QS",), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def leaf(key, slot_kind, **extra):
        return {"pattern": f"{p}.{key}", "kind": slot_kind, **extra}

    def obj(key, **extra):
        return leaf(key, "structural", forms=["OBJECT"], **extra)

    a, stop = "path.arc_length", "path.arc_length.stop_displacement"
    out = [slot for slot in shell.physics_slots(TYPE) if not slot["pattern"].startswith(f"{p}.failure")]
    out += [leaf("pressure_load", "enum", values=["fixed_direction"]),
            obj("path"), leaf("path.control", "enum", values=["load", "arc_length"], required=True),
            leaf("path.load_factors", "structural", forms=["LIST", "OBJECT"]),
            q("path.load_factors[]", "load_path_factor", ("BD",)),
            leaf("path.load_factors.values", "structural", forms=["LIST"], required=True),
            q("path.load_factors.values[]", "load_path_factor", ("BD",)),
            leaf("path.load_factors.unit", "refused", code="E-UNIT-NOT-ACCEPTED",
                 message="load factors are dimensionless: give the bare numbers, [0.5, 1] or {\"values\": [0.5, 1]}, "
                         "without a unit"),
            obj(a), q(f"{a}.initial_load_factor", "load_path_factor", ("BD",)), q(f"{a}.maximum", "length"),
            q(f"{a}.max_steps", "load_step_count", ("BC",)), q(f"{a}.stop_load_factor", "load_path_factor", ("BD",)),
            obj(stop), q(f"{stop}.position", "position", ("SL",), required=True),
            leaf(f"{stop}.component", "enum", values=["ux", "uy", "uz"], required=True),
            q(f"{stop}.value", "displacement", required=True),
            obj("imperfection"), q("imperfection.amplitude", "imperfection_amplitude", required=True),
            obj("imperfection.half_waves", required=True),
            *[q(f"imperfection.half_waves.{axis}", "half_wave_count", ("BC",)) for axis in "xy"]]
    out += [leaf(key, "refused", code="E-KEY-UNKNOWN", message=message) for key, message in REFUSED_KEYS.items()]
    out += [leaf(f"{a}.{key}", "refused", code="E-KEY-UNKNOWN", message=message)
            for key, message in REFUSED_ARC_KEYS.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {TYPE: ["youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of plate and shell documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of plate and shell documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of plate and shell documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one load path"}]
    return tuple(out)


# ----------------------------------------------------------------------------- validation

def _values(p):
    """``[(side, component, value)]`` of the held values that are not zero."""
    return [(side, c, float(v)) for side, comps in (p.get("held") or {}).items() if isinstance(comps, dict)
            for c, v in comps.items() if float(v) != 0.0]


def _check_drive(p, path):
    """The load factor multiplies loads or held values."""
    if "gauge_pressure" in p and "pressure_load" not in p:
        _refuse('write "pressure_load": "fixed_direction" with a gauge_pressure: ' + PRESSURE_NOTE, f"{path}.pressure_load",
                "E-KEY-MISSING")
    if "pressure_load" in p and "gauge_pressure" not in p:
        _refuse("pressure_load goes with a gauge_pressure", f"{path}.pressure_load")
    loaded = [key for key in LOADS if key in p and np.any(np.asarray(
        [force["force"] for force in p[key]] if key == "point_forces" else p[key], dtype=float))]
    moved = _values(p)
    if loaded and moved:
        side, component, _ = moved[0]
        _refuse(f"the load factor multiplies the loads or the held values, not both: {loaded[0]} and {component} of {side} "
                "are given; hold the component at 0 or remove the load", f"{path}.held.{side}.{component}")
    if not loaded and not moved:
        _refuse(f"{TYPE} follows a load factor: give a {', '.join(LOADS[:-1])} or point force that is not zero, or a held "
                "value that is not zero (temperatures act in full from the start)", path)


def _check_path(p, path):
    if "path" not in p:
        return
    spec, where = p["path"], f"{path}.path"
    if spec["control"] == "load":
        if "arc_length" in spec:
            _refuse("arc_length is for control arc_length; load control takes load_factors", f"{where}.arc_length")
        at = f"{where}.load_factors"
        if "load_factors" not in spec:
            _refuse("load control needs load_factors, an increasing list of load factors above 0", at, "E-KEY-MISSING")
        factors = [float(v) for v in load_factor_list(spec)]
        if not 0 < len(factors) <= MAX_LOAD_FACTORS:
            _refuse(f"give 1 to {MAX_LOAD_FACTORS} load factors", at, "E-DOMAIN")
        for k, (before, value) in enumerate(zip([0.0, *factors], factors)):
            if not (math.isfinite(value) and value > before):
                _refuse(f"the load factors must increase from above 0 ({value:.12g} after {before:.12g}); to pass a limit "
                        "point, use control arc_length", f"{at}[{k}]", "E-DOMAIN")
        return
    if "load_factors" in spec:
        _refuse("load_factors are for control load; arc length takes arc_length", f"{where}.load_factors")
    arc, at = spec.get("arc_length") or {}, f"{where}.arc_length"
    for key in ("initial_load_factor", "maximum"):
        if key in arc and not (math.isfinite(arc[key]) and arc[key] > 0):
            _refuse("must be positive", f"{at}.{key}", "E-DOMAIN")
    if "max_steps" in arc and int(arc["max_steps"]) < 1:
        _refuse("give a whole number of at least 1", f"{at}.max_steps", "E-DOMAIN")
    if "stop_load_factor" in arc and not (math.isfinite(arc["stop_load_factor"]) and arc["stop_load_factor"] != 0):
        _refuse("give a load factor other than 0, where the path starts", f"{at}.stop_load_factor", "E-DOMAIN")
    stop = arc.get("stop_displacement")
    if stop is not None:
        if len(stop["position"]) != 3:
            _refuse("give [x, y, z]", f"{at}.stop_displacement.position")
        if not (math.isfinite(stop["value"]) and stop["value"] != 0):
            _refuse("give a displacement other than 0, where the path starts", f"{at}.stop_displacement.value", "E-DOMAIN")


def _check_imperfection(doc, p, path):
    if "imperfection" not in p:
        return
    where, given = f"{path}.imperfection", p["imperfection"]
    waves = given["half_waves"]
    if not (math.isfinite(given["amplitude"]) and given["amplitude"] != 0):
        _refuse("give an amplitude other than 0, or no imperfection", f"{where}.amplitude", "E-DOMAIN")
    if not waves:
        _refuse('give the half-waves along at least one direction, such as {"x": 1}; along the other the imperfection is '
                "constant", f"{where}.half_waves", "E-DOMAIN")
    for axis, count in waves.items():
        if int(count) < 1:
            _refuse("give a whole number of at least 1", f"{where}.half_waves.{axis}", "E-DOMAIN")
        cells = int(doc.si["mesh"]["subdivision_count"]["xy".index(axis)])
        needed = CELLS_PER_HALF_WAVE * int(count)
        if needed > cells:
            _refuse(f"{int(count)} half-waves need at least {needed} cells along {axis} ({cells} here): with fewer the crests "
                    "fall between the vertices",
                    f"{where}.half_waves.{axis}", "E-DOMAIN")
    u, _, closed = shell.surface_ranges(doc)
    if closed and int(waves.get("y", 2)) % 2:
        _refuse("the surface closes on itself around y, so an odd number of half-waves would crease it at the seam; give an "
                "even number", f"{where}.half_waves.y")
    surface = p["surface"]
    if surface["type"] == "sphere" and "x" not in waves and (u[0] == 0 or u[1] == np.pi * float(surface["radius"])):
        _refuse("a sphere's pole is one point, so the imperfection must vanish there: give half_waves.x too",
                f"{where}.half_waves")


def validate_shell_path(doc) -> None:
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    shell.check_entry(doc, {TYPE: ENTRY_KEYS})
    _, p, path = _entry(doc)
    nx, ny = (int(n) for n in doc.si["mesh"]["subdivision_count"])
    if 2 * nx * ny > MAX_TRIANGLES:
        _refuse(f"mesh.subdivision_count: at most {MAX_TRIANGLES} triangles for a load path ({2 * nx * ny} here)",
                "mesh.subdivision_count", "E-DOMAIN")
    _check_drive(p, path)
    _check_path(p, path)
    _check_imperfection(doc, p, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'{TYPE} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- the solve

def _imperfect(doc, mesh):
    """The mesh whose vertices the document's ``imperfection`` has moved along the surface's normal."""
    from galerkin.mesh import ShellMesh
    p = _entry(doc)[1]
    if "imperfection" not in p:
        return mesh
    x, surface, waves = np.asarray(mesh.nodes, dtype=float), p["surface"], p["imperfection"]["half_waves"]
    if surface["type"] == "plane":
        at, normal = x[:, :2], np.array([0.0, 0.0, 1.0])
    else:
        radius = float(surface["radius"])
        if surface["type"] == "cylinder":
            normal = x * [0.0, 1.0, 1.0] / radius
            at = np.stack([x[:, 0], radius * np.arctan2(x[:, 1], x[:, 2])], 1)
        else:
            normal = x / radius
            at = radius * np.stack([np.arctan2(np.hypot(x[:, 0], x[:, 1]), x[:, 2]), np.arctan2(x[:, 1], x[:, 0])], 1)
    move = np.full(len(x), float(p["imperfection"]["amplitude"]))
    for k, (axis, (start, end)) in enumerate(zip("xy", shell.surface_ranges(doc)[:2])):
        if axis in waves:
            move *= np.sin(int(waves[axis]) * np.pi * (at[:, k] - start) / (end - start))
    return ShellMesh(x + move[:, None] * normal, mesh.triangles, mesh.boundary_edges)


def _any_axis(mesh):
    """A direction for the material axis of an isotropic section, whose result does not depend on it: along x, or where a
    facet lies across x the one of 13 directions that no facet lies across."""
    corners = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1),
            (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]
    along = [float(np.abs(normal @ np.asarray(a, dtype=float)).max()) / math.sqrt(sum(c * c for c in a)) for a in axes]
    return tuple(float(c) for c in axes[0 if along[0] < 0.9 else int(np.argmin(along))])


def solver_inputs(doc, mesh):
    """The keyword arguments of the ``solve_laminated_shell_path`` call for a validated document and its perfect mesh."""
    from galerkin.laminated_plate import IsotropicPly
    _, p, path = _entry(doc)
    _, kw = shell.solver_inputs(doc, mesh)
    if "layers" not in kw:
        kw["layers"] = [IsotropicPly(thickness=kw.pop("thickness"), youngs_modulus=kw.pop("youngs_modulus"),
                                     poisson_ratio=kw.pop("poisson_ratio"))]
        kw["material_axis"] = _any_axis(mesh)
    if "pressure_load" in p:
        kw["pressure_load"] = p["pressure_load"]
    spec = p.get("path") or {"control": "arc_length"}
    if spec["control"] == "load":
        kw["load_factors"] = [float(v) for v in load_factor_list(spec)]
        return kw
    arc = spec.get("arc_length") or {}
    for key, argument in ARC_KEYS.items():
        if key in arc and key != "stop_displacement":
            kw[argument] = int(arc[key]) if key == "max_steps" else float(arc[key])
    if "stop_displacement" in arc:
        stop, at = arc["stop_displacement"], f"{path}.path.arc_length.stop_displacement"
        vertex = shell.vertex_at(mesh, stop["position"], f"{at}.position")
        for side, edges in mesh.boundary_edges.items():
            held = p["held"].get(side, [])
            fixed = "clamped" in held or stop["component"] in held
            if vertex in edges and fixed and not (isinstance(held, dict) and float(held[stop["component"]])):
                _refuse(f"{stop['component']} is held at 0 on the side {side}, so the path would never reach the stop; give a "
                        "free component or another place", f"{at}.component")
        kw["stop_displacement"] = (vertex, stop["component"], float(stop["value"]))
        kw.setdefault("stop_load_factor", None)
    return kw


def _target(p, reached=-math.inf):
    """``(target dict, words)``: where the path was going when it stopped at the load factor ``reached``, or at all."""
    from .results_common import value_object as vo
    spec = p.get("path") or {"control": "arc_length"}
    if spec["control"] == "load":
        factors = [float(v) for v in load_factor_list(spec)]
        value = next((v for v in factors if v > reached and reached >= 0), factors[-1])
        return {**vo(value, "load_factor"), "condition": "load_factor"}, f"{value:.12g}"
    arc = spec.get("arc_length") or {}
    stop = arc.get("stop_displacement")
    if stop is not None:
        return ({**vo(float(stop["value"]), "displacement"), "condition": "stop_displacement",
                 "position": [float(v) for v in stop["position"]], "component": stop["component"]},
                f"stop_displacement {stop['component']} = {float(stop['value']):.12g} m")
    value = float(arc.get("stop_load_factor", 1.0))
    return {**vo(value, "load_factor"), "condition": "stop_load_factor"}, f"stop_load_factor {value:.12g}"


def run_shell_path(doc, verbose=True, on_event=None):
    from galerkin.shell_path import ShellPathWarning, solve_laminated_shell_path
    doc.validate()
    doc = doc.copy()
    doc.validate()
    _, p, path = _entry(doc)
    t0 = time.perf_counter()
    perfect = shell.build_mesh(doc)
    kw = solver_inputs(doc, perfect)
    mesh = _imperfect(doc, perfect)
    t_mesh = time.perf_counter() - t0
    t0 = time.perf_counter()
    said = []
    on_state, _ = state_events(on_event)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solved = solve_laminated_shell_path(mesh, on_state=on_state, **kw)
    except ValueError as exc:
        raise DocumentError(f"{path}: the {TYPE} solve refused the document: {exc}", path=path, code="E-CONTRACT") from exc
    for w in caught:
        if issubclass(w.category, ShellPathWarning):
            said.append(str(w.message))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    stopped = None
    if solved.end in ("step_limit", "not_converged", "caller"):
        reached = float(solved.load_factor[-1])
        stopped = (reached, *_target(p, reached), solved.end_reason)
    moved = float(np.linalg.norm(np.asarray(mesh.nodes) - np.asarray(perfect.nodes), axis=1).max())
    result = ShellPathRunResult(doc, mesh, solved, kw, {"mesh": t_mesh, "solve": time.perf_counter() - t0}, stopped, said, moved)
    for text in _diagnostics(doc, result, path):               # simcase.engine_warnings gives these W-ENGINE
        warnings.warn(text, ShellPathWarning, stacklevel=2)
    printed = [doc.summary(), result.headline()]
    if stopped is not None:
        printed.append(f"stopped at load factor {stopped[0]:.12g} (target {stopped[2]}): {stopped[3]}")
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    if stopped is not None:
        from .mechanics_nonlinear3d import PathStoppedError
        where = f"{path}.path" + ("" if "path" not in p else
                                  ".load_factors" if p["path"]["control"] == "load" else ".arc_length")
        error = PathStoppedError(f"{where}: the path stopped at load factor {stopped[0]:.12g} on its way to {stopped[2]} "
                                 f"({stopped[3]}); the converged part is kept with this error (error.partial; simcase run "
                                 "saves it)", path=where, code="E-PATH-STOPPED")
        error.partial = result
        raise error
    return result


# ----------------------------------------------------------------------------- what the path says

def _below_full(result, kinds):
    """The first critical point of these kinds at which the shell turns unstable before it ever carried the full load. A
    bracket that contains the full load counts: the point may lie below it."""
    lam = np.asarray(result.solved.load_factor)
    if result.solved.negative_eigenvalue_count[0]:             # it is unstable before any load: W-UNSTABLE-BEFORE-LOAD
        return None
    for c in result.solved.critical_points:
        before, after = c.negative_eigenvalue_counts
        if c.kind in kinds and after > before and lam[c.step] >= 0:
            return c if lam[:c.step + 1].max() < FULL else None
    return None


def _again(result, c):
    """The first state after ``c`` that carries the full load, or None."""
    lam = np.asarray(result.solved.load_factor)
    return next((k for k in range(c.step + 1, len(lam)) if lam[k] >= FULL), None)


def _force_past_peak(result):
    """``(m, a, b)`` when the force that drives the held values falls: it peaks between the states a and b, which follow each
    other, and of the two it is larger at m; else None. The force is the slope of the strain energy over the load factor,
    followed while the shell is stable and the load factor grows. It falls at a state where its own slope is negative, or within
    a step whose mean force does not lie between the forces at its two ends."""
    s = result.solved
    if not result.moved:
        return None
    lam, work, slope = (np.asarray(v) for v in (s.load_factor, s.prescribed_value_work, s.prescribed_value_stiffness))
    ends = np.flatnonzero((np.asarray(s.negative_eigenvalue_count) > 0) | (np.diff(lam, prepend=-np.inf) <= 0))
    last = int(ends[0]) if len(ends) else len(lam)
    if last < 2:
        return None
    mean = np.diff(np.asarray(s.strain_energy)[:last]) / np.diff(lam[:last])
    least = FORCE_DROP * max(np.abs(work[:last]).max(), np.abs(mean).max())
    falls = (slope[1:last] < -FORCE_DROP * np.abs(slope[:last]).max()) | (work[:last - 1] - mean > least) | (mean - work[1:last] > least)
    if not np.any(falls):
        return None
    k = int(np.argmax(falls))
    return k + int(work[k + 1] > work[k]), k, k + 1


def _between(c):
    a, b = sorted(c.load_factors)
    return f"load factors {a:.6g} and {b:.6g}"


def _diagnostics(doc, result, path):
    """Append the document's diagnostics; returns the engine's sentences that none of them says."""
    s, p = result.solved, _entry(doc)[1]
    lam = np.asarray(s.load_factor)

    def note(code, where, text):
        doc.diagnostics.append(Diagnostic(code, where, text))
    drive = f"{path}.held" if result.moved else f"{path}.{next(key for key in LOADS if key in p)}"
    unstable = bool(s.negative_eigenvalue_count[0])            # W-UNSTABLE-BEFORE-LOAD
    c = _below_full(result, ("limit", "both"))
    if c is not None:
        unstable, again = True, _again(result, c)
        note("W-LOAD-ABOVE-LIMIT", drive, (
            "This shell cannot be moved slowly to the held values you gave it: it jumps on the way" if result.moved else
            "This shell does not carry the load you gave it") + f": the path reaches a limit point after state {c.step}, near "
            f"{_between(c)}; the largest load factor of a stable state before it is "
            f"{float(s.highest_stable_load_factor):.12g}; " + (
                f"λ = 1 is reached again at state {again}, after the limit (snap-through)" if again is not None else
                "λ = 1 is not reached on the computed path"))
    b = _below_full(result, ("bifurcation", "both"))
    if b is not None:
        unstable = True
        small = sum(ply.thickness for ply in result.inputs["layers"]) / 100
        note("W-BIFURCATION-BELOW-LOAD", drive, (
            f"the path passes a bifurcation after state {b.step}, between {_between(b)}. The shell as drawn follows "
            "the computed path only in theory: past this point it is unstable, and a real shell buckles near it into another "
            "shape. " + ("This one already has an imperfection, which does not lead to that shape: try other half_waves"
                         if "imperfection" in p else 'To follow the buckled shape give it one, such as '
                         f'"imperfection": {{"amplitude": "{1e3 * small:.3g} mm", "half_waves": {{"x": 1, "y": 1}}}} (a '
                         "hundredth of the thickness), with the half-waves of the shape you expect")))
    factors = result.inputs.get("load_factors")

    def listed(state):
        """The index of the given load factor that the step to ``state`` belongs to."""
        return min(int(np.searchsorted(factors, lam[state] * (1 - 1e-12))), len(factors) - 1)
    if factors is not None:
        advice = "Follow the path with control arc_length" + (
            ", or give several load factors on the way" if len(factors) == 1 else "")
        passed = {}
        for c in s.critical_points:
            passed.setdefault(listed(c.step + 1), []).append(c)
        for k, points in () if s.negative_eigenvalue_count[0] else passed.items():
            unstable = True
            note("W-CRITICAL-POINT-PASSED", f"{path}.path.load_factors[{k}]", (
                f"load factor {factors[k]:.12g}: on the way there a limit point or a bifurcation lies between "
                + ", and one between ".join(_between(c) for c in points) + f" (negative eigenvalues "
                f"{points[0].negative_eigenvalue_counts[0]} -> {points[-1].negative_eigenvalue_counts[1]}). At given load "
                "factors the two look the same, and the states from here on may be unstable or lie on another branch; the "
                f"largest load factor of a stable state before the first is {float(s.highest_stable_load_factor):.12g}. " + advice))
        for k in dict.fromkeys(listed(state) for state in s.unsure_steps):
            note("W-PATH-JUMP", f"{path}.path.load_factors[{k}]", (
                f"load factor {factors[k]:.12g}: on the way there the path may have jumped to another branch, or its stability is "
                "not certain: even the shortest step had no state halfway between its ends. " + advice))
    unsure = s.unsure_steps if factors is None else ()
    if unsure or s.came_back is not None:
        what = []
        if unsure:
            what.append(f"at the steps to the states {', '.join(map(str, unsure[:5]))}{' and others' if len(unsure) > 5 else ''} "
                        "the path may have changed branch, or their stability is not certain")
        if s.came_back is not None:
            what.append(f"state {s.came_back[0]} came back to state {s.came_back[1]} after the path had left it: it may have "
                        "turned back onto itself, or the equilibrium path may be a closed loop")
        note("W-PATH-BRANCH-UNSURE", f"{path}.path" if "path" in p else path, "; ".join(what)
             + (". Compare with a smaller path.arc_length.maximum" if factors is None else ""))
    end = result.end_state()
    if result.complete and end["stability"] == "unstable" and factors is None:
        unstable = True
        n = end["negative_eigenvalue_count"]
        note("W-PATH-END-UNSTABLE", f"{path}.path" if "path" in p else path, (
            f"the final state is unstable: a real shell held by this load would not stay there (state {end['state']}, load "
            f"factor {lam[-1]:.12g}: {n} negative eigenvalue{'s' if n != 1 else ''} of the stiffness). An unstable end can be "
            "right, for example a path stopped on a descending branch"))
    peak = _force_past_peak(result)
    if peak is not None:
        m, a, b = peak
        note("W-FORCE-PAST-PEAK", drive, (
            f"the force that drives the held values peaks between the states {a} and {b} (load factors {lam[a]:.6g} and "
            f"{lam[b]:.6g}) and then falls. The states are stable only while the values are held: a shell pushed there by a force "
            f"jumps at the peak. The summary's force_past_peak gives the support forces at state {m}, the largest of the states"
            + (". Give more load factors to find the peak itself" if factors is not None else "")))
    left = []
    for text in result.engine_warnings:
        code, where = next((told for head, told in PASSED_ON.items() if text.startswith(head)), (None, None))
        if code is not None:
            if code == "W-UNSTABLE-BEFORE-LOAD" and "imperfection" not in p:
                text += ". An imperfection leads the shell into its buckled shape as it warms up"
            note(code, where or path, text)
        elif text.startswith(TOLD[0]) and not unstable:
            note("W-CRITICAL-POINT-PASSED", f"{path}.path" if "path" in p else path, text)
        elif not text.startswith(TOLD):
            left.append(text)
    return left


NOTES = {
    "elastic": (
        "The material stays linear elastic: no failure or yield is modelled. The loads keep their direction and act on the "
        "undeformed area.",
        "재료는 선형 탄성으로 남습니다. 파손이나 항복은 모델링하지 않습니다. 하중은 방향을 유지하고 변형 전 면적에 작용합니다."),
    "end_stable": (
        "The end state (state {state}) is stable.", "끝 상태(상태 {state})는 안정합니다."),
    "end_unstable": (
        "The end state (state {state}) is unstable: the stiffness there has {count} negative eigenvalue(s).",
        "끝 상태(상태 {state})는 불안정합니다: 그곳의 강성에는 음의 고유값이 {count}개 있습니다."),
    "limit": (
        "This shell does not carry the full load: after state {after} the path reaches a limit point below it. The largest load "
        "factor of a stable state before it is {highest}. {again}",
        "이 쉘은 주어진 하중 전체를 견디지 못합니다: 상태 {after} 다음에 경로가 그보다 낮은 극한점에 이릅니다. 그 앞의 안정한 상태 가운데 "
        "가장 큰 하중 계수는 {highest}입니다. {again_ko}"),
    "bifurcation": (
        "After state {after} the path passes a bifurcation and stays on the shape without buckles. Past it a real shell buckles "
        "into another shape; an imperfection leads the path there.",
        "상태 {after} 다음에 경로가 분기점을 지나며 좌굴하지 않은 모양에 머뭅니다. 그 뒤 실제 쉘은 다른 모양으로 좌굴합니다. imperfection을 "
        "주면 경로가 그 모양을 따라갑니다."),
    "no_instability": (
        "The path met no unstable state, so highest_stable_load_factor says how far it went and is not a strength.",
        "경로가 불안정한 상태를 만나지 않았으므로 highest_stable_load_factor는 경로가 간 데까지이며 강도가 아닙니다."),
    "step_not_certain": (
        "highest_stable_load_factor counts only the states up to {k}: the step to state {next} is not certain, and the shell may have "
        "jumped there.",
        "highest_stable_load_factor는 상태 {k}까지만 셉니다. 상태 {next}(으)로 간 걸음이 확실하지 않아 쉘이 그곳에서 뛰어넘었을 수 있습니다."),
    "unstable_before_load": (
        "The shell is unstable at its temperatures before any load, so there is no stable load factor to give.",
        "쉘이 하중을 받기 전, 온도만으로 이미 불안정하므로 안정한 하중 계수를 줄 수 없습니다."),
    "force_past_peak": (
        "The force that drives the held values peaks between the states {a} and {b} and then falls: a shell pushed by a force jumps "
        "there. highest_stable_load_factor holds only while the values are held and is not a strength.",
        "값을 준 변을 움직이는 힘이 상태 {a}와 {b} 사이에서 가장 커졌다가 줄어듭니다. 힘으로 미는 쉘은 그곳에서 뛰어넘습니다. "
        "highest_stable_load_factor는 값을 붙들고 있는 동안에만 맞으며 강도가 아닙니다."),
}


# ----------------------------------------------------------------------------- the result

#: result array -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    **{key: shell.FIELDS[key] for key in ("node_coordinates", "triangles", "edges")},
    "load_factor": ("load_factor", "states", None),
    "displacement": ("displacement", "states", None),
    "rotation": ("rotation", "states", None),
    "maximum_displacement": ("maximum_displacement", "states", None),
    "membrane_force_per_width": ("membrane_force_per_width", "states", None),
    "moment_per_width": ("moment_per_width", "states", None),
    "shear_force_per_width": ("shear_force_per_width", "states", None),
    "support_force": ("support_force", "states", None),
    "support_moment": ("support_moment", "states", None),
    "strain_energy": ("strain_energy", "states", None),
    "prescribed_value_work": ("prescribed_value_work", "states", None),
    "prescribed_value_stiffness": ("prescribed_value_stiffness", "states", None),
    "largest_strain": ("largest_strain", "states", None),
    "largest_facet_rotation": ("largest_facet_rotation", "states", None),
    "negative_eigenvalue_count": ("negative_eigenvalue_count", "states", None),
    "critical_point_after_step": (None, "critical_points", None),
    "critical_point_kind": (None, "critical_points", None),
}


class ShellPathRunResult:
    """The result of a shell load path: the solved ``mesh`` (with its imperfection), galerkin's ``ShellPath`` (``solved``),
    the engine's keyword arguments, the timings, ``stopped`` ((load factor reached, target, its words, reason) or None), the
    engine's warnings and the largest move (m) of a vertex by the imperfection."""

    def __init__(self, doc, mesh, solved, inputs, timings, stopped=None, engine_warnings=(), imperfect_by=0.0):
        self.doc = doc
        self.mesh = mesh
        self.solved = solved
        self.function = "solve_laminated_shell_path"
        self.inputs = inputs
        self.timings = timings
        self.stopped = stopped
        self.engine_warnings = list(engine_warnings)
        self.imperfect_by = imperfect_by
        self.log = []
        self.physics_type = TYPE
        self.result_format = RESULT_FORMAT
        self.field_layout = FIELD_LAYOUT

    @property
    def complete(self) -> bool:
        return self.stopped is None

    @property
    def moved(self) -> bool:
        """Whether the load factor multiplies held values instead of loads."""
        return bool(_values(_entry(self.doc)[1]))

    @property
    def support_names(self) -> tuple:
        """The sides in the order of the arrays ``support_force`` and ``support_moment``."""
        return tuple(self.solved.support_force)

    def end_state(self) -> dict:
        count = int(self.solved.negative_eigenvalue_count[-1])
        return {"stability": "unstable" if count else "stable", "state": len(self.solved.load_factor) - 1,
                "negative_eigenvalue_count": count}

    def laminate_axis(self):
        """(T, 2): the cosine and sine from each triangle's e1 to the document's ``material_axis`` laid onto the triangle, with which
        the forces and moments per width turn into components along and across it. None for an isotropic section, whose axis is
        the program's choice."""
        from galerkin.shell import ShellGeometry
        entry = _entry(self.doc)[1]
        if "material_axis" not in entry:
            return None
        along = np.einsum("tkc,c->tk", ShellGeometry(self.mesh).frame[:, :2], np.asarray(entry["material_axis"], dtype=float))
        return along / np.linalg.norm(along, axis=1)[:, None]

    def arrays(self) -> dict:
        s = self.solved
        vertices = np.asarray(s.displacement)[:, :len(self.mesh.nodes)]
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64), "edges": np.asarray(s.edges, dtype=np.int64)}
        for key in FIELDS:
            if key.startswith("prescribed_value") and s.prescribed_value_work is None:
                continue
            if key == "maximum_displacement":
                out[key] = np.linalg.norm(vertices, axis=2).max(axis=1)
            elif key in ("support_force", "support_moment"):
                out[key] = np.stack([getattr(s, key)[name] for name in self.support_names], axis=1)
            elif key == "negative_eigenvalue_count":
                out[key] = np.asarray(s.negative_eigenvalue_count, dtype=np.int64)
            elif key == "critical_point_after_step":
                out[key] = np.array([c.step for c in s.critical_points], dtype=np.int64)
            elif key == "critical_point_kind":
                out[key] = np.array([c.kind for c in s.critical_points], dtype="U24")
            elif key not in out:
                out[key] = np.asarray(getattr(s, key), dtype=float)
        return out

    def headline(self) -> str:
        s, end = self.solved, self.end_state()
        highest = float(s.highest_stable_load_factor)
        points = ", ".join(f"{c.kind} near {_between(c)}" for c in s.critical_points) or "none"
        return (f"solve_laminated_shell_path: {len(self.mesh.triangles)} triangles, {len(s.load_factor)} states to load factor "
                f"{float(s.load_factor[-1]):.6g}; critical points: {points}; "
                + ("no stable state" if math.isnan(highest) else f"largest load factor of a stable state {highest:.6g}")
                + f"; the end state is {end['stability']}")

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, s = self.doc, self.solved
        name, p, _ = _entry(doc)
        arrays = self.arrays()
        maps = results_common.field_maps({k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                                              "components": FIELDS[k][2]} for k, a in arrays.items()})
        del maps["field_time_axes"]
        lam, last = np.asarray(s.load_factor, dtype=float), len(s.load_factor) - 1
        end = self.end_state()
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps, "engine": f"galerkin.shell_path.{self.function}",
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "edges": int(len(s.edges))},
               "study": {"type": "single"}, "surface": dict(p["surface"]), "material_model": "linear elastic",
               "control": (p.get("path") or {"control": "arc_length"})["control"],
               "load_factor_scales": "held values" if self.moved else "loads",
               "stable_while": "the values are held" if self.moved else "the loads act", "complete": self.complete}
        if "gauge_pressure" in p:
            out.update(pressure_load=p["pressure_load"], pressure_load_note=PRESSURE_NOTE)
        if "imperfection" in p:
            out["imperfection"] = {"amplitude": vo(float(p["imperfection"]["amplitude"]), "imperfection_amplitude"),
                                   "half_waves": {axis: int(n) for axis, n in p["imperfection"]["half_waves"].items()},
                                   "largest_vertex_move": vo(self.imperfect_by, "length")}
        if not self.complete:
            reached, target, _, reason = self.stopped
            out["stopped"] = {"at_load_factor": vo(reached, "load_factor"), "target": target, "reason": reason}
        highest = float(s.highest_stable_load_factor)
        out.update(
            state_count=len(lam), last_load_factor=vo(float(lam[-1]), "load_factor"),
            full_load_reached=bool(np.any(lam >= FULL)),
            highest_stable_load_factor=None if math.isnan(highest) else vo(highest, "highest_stable_load_factor"),
            maximum_displacement={**vo(float(arrays["maximum_displacement"][-1]), "maximum_displacement"), "state": last,
                                  "over": "vertices at the last state"},
            critical_points=[self._point(c) for c in s.critical_points],
            critical_point_search="between two states" if "load_factors" not in self.inputs
            else "between two states, not told apart under load control",
            temperature_critical_points=[self._point(c) for c in s.temperature_critical_points],
            unsure_steps=list(map(int, s.unsure_steps)), came_back=None if s.came_back is None else list(map(int, s.came_back)),
            end_state=end)
        notes = [("elastic", {}), (f"end_{end['stability']}", dict(state=last, count=end["negative_eigenvalue_count"]))]
        if math.isnan(highest):
            notes.append(("unstable_before_load", {}))
        elif s.unsure_steps and not np.any(np.asarray(s.negative_eigenvalue_count)[:s.unsure_steps[0]] > 0):
            notes.append(("step_not_certain", dict(k=int(s.unsure_steps[0]) - 1, next=int(s.unsure_steps[0]))))
        elif not np.any(np.asarray(s.negative_eigenvalue_count) > 0) and _force_past_peak(self) is None:
            notes.append(("no_instability", {}))
        peak = _force_past_peak(self)
        if peak is not None:
            k, *between = peak
            notes.append(("force_past_peak", dict(a=between[0], b=between[1])))
            out["force_past_peak"] = {"state": k, "load_factor": vo(float(lam[k]), "load_factor"),
                                      "bracket": {"load_factor": ta([float(lam[j]) for j in between], "load_factor")},
                                      "support_force": {side: ta(s.support_force[side][k], "support_force")
                                                        for side in self.support_names}}
        c = _below_full(self, ("limit", "both"))
        if c is not None:
            again = _again(self, c)
            out["load_above_limit"] = {**self._point(c), "full_load_reached_again": None if again is None else
                                       {"state": again, **vo(float(lam[again]), "load_factor")}}
            notes.append(("limit", dict(
                after=c.step, highest=f"{highest:.6g}",
                again="λ = 1 is not reached on the computed path." if again is None else
                f"λ = 1 is reached again at state {again}: the shell snaps through.",
                again_ko="계산한 경로에서는 λ = 1에 이르지 않습니다." if again is None else
                f"상태 {again}에서 λ = 1에 다시 이릅니다: 쉘이 뛰어 넘습니다(snap-through).")))
        b = _below_full(self, ("bifurcation", "both"))
        if b is not None:
            out["bifurcation_below_full_load"] = self._point(b)
            notes.append(("bifurcation", dict(after=b.step)))
        out["notes"] = [{"topic": topic, "en": NOTES[topic][0].format(**words), "ko": NOTES[topic][1].format(**words)}
                        for topic, words in notes]
        out["engine_warnings"] = self.engine_warnings
        out["supports"] = {"state": last, "sides": {side: {"support_force": ta(s.support_force[side][-1], "support_force"),
                                                           "support_moment": ta(s.support_moment[side][-1], "support_moment")}
                                                    for side in self.support_names}}
        out["support_names"] = list(self.support_names)
        results_common.dumps_summary(out)
        return out

    @staticmethod
    def _point(c) -> dict:
        from .results_common import tagged_array
        return {"kind": c.kind, "after_step": int(c.step), "refined": False,
                "bracket": {"load_factor": tagged_array([float(v) for v in c.load_factors], "load_factor")},
                "negative_eigenvalue_counts": [int(v) for v in c.negative_eigenvalue_counts]}

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``), ``model.json``
        and ``log.txt``; a stopped path's partial result is saved the same way."""
        from . import results_common
        from .joule3d import _write_npz
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete shell path result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": self.result_format, "field_layout": self.field_layout,
                         "metadata_json": results_common.metadata_json(summary)}
                owned.write("fields.npz", lambda f: _write_npz(f, self.arrays().items(), extra))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def summary_shell_path(doc) -> str:
    lines = shell.summary_lines(doc)
    p = _entry(doc)[1]
    spec = p.get("path") or {"control": "arc_length"}
    if spec["control"] == "load":
        factors = load_factor_list(spec)
        how = f"load control, {len(factors)} load factors to {float(factors[-1]):.6g}"
    else:
        how = f"arc length to {_target(p)[1]}"
    own = [f"  path: {how}"]
    if "imperfection" in p:
        own.append(f"  imperfection: {float(p['imperfection']['amplitude']):.6g} m, half-waves "
                   + ", ".join(f"{n} along {axis}" for axis, n in p["imperfection"]["half_waves"].items()))
    triangles = 2 * int(np.prod([int(n) for n in doc.si["mesh"]["subdivision_count"]]))
    if triangles >= LARGE:
        seconds, memory = (float(f"{v:.1g}") for v in (SECONDS_PER_TRIANGLE * triangles, BYTES_PER_TRIANGLE * triangles / 1e9))
        own.append(f"  about {seconds:g} s and {memory:g} GB of memory a state on one core; a path has some 10 to 100 states")
    return "\n".join([*lines, *own, f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}"])


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=116,
    validate=validate_shell_path, run=run_shell_path, summary=summary_shell_path,
    result_types=(ShellPathRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for " + TYPE,
    slots=all_slots(), forms_03=frozenset({"rect"}), accepts_on_event=True))
KINDS = (KIND,)
