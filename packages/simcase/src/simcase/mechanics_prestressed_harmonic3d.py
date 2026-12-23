# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.prestressed_harmonic3d`` documents (format 0.3): the steady harmonic response of a supported ``3d``
component that carries the stress of static loads.

It calls ``galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d``. Two sets of loads act, each in a place of its
own: ``static_load`` stays constant and gives the stress (mechanical loads, a steady temperature field, or both, as
``mechanics.prestressed_modes3d`` takes them), and ``harmonic_load`` holds the in-phase amplitudes of the loads that
shake the body, as ``mechanics.harmonic3d`` takes them. The supports of both solves, materials, element orders and
size bounds are those of ``mechanics.prestressed_modes3d``; frequencies and damping those of ``mechanics.harmonic3d``.

Each group of loads is read by the code of those types, on a view of the document that has the group's keys on the
entry (``_viewed``); what it refuses or notes is moved to the group's own path.
"""

from __future__ import annotations

import copy
import dataclasses
import re
import time
from contextlib import contextmanager

import numpy as np

from . import mechanics3d as m3, mechanics_dynamics3d as dyn, mesh3d_locking, prestress_notes, thermal3d as t3
from .diagnostics import DiagnosticList, DocumentError
from .registry import PhysicsKind, register

KIND_NAME = "prestressed_harmonic3d"
PHYSICS = "mechanics.prestressed_harmonic3d"
RESULT_FORMAT = "mechanics.prestressed_harmonic3d-result-v1"
FIELD_LAYOUT = "prestressed-harmonic3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_P2 = "prestressed-harmonic3d-p2-node-tet-regions-v1"
STATIC, HARMONIC = "static_load", "harmonic_load"
HEAT_KEYS = ("stress_free_temperature", *m3.BUCKLING_HEAT_KEYS)
GROUPS = {STATIC: (*m3.BUCKLING_LOADS, *HEAT_KEYS), HARMONIC: m3.BUCKLING_LOADS}
#: saved name -> (the engine's name, registry quantity, location, components)
FIELDS = {
    **{key: (key, *m3.HARMONIC_FIELDS[key]) for key in ("frequency", "displacement", "stress", "reaction_force",
                                                        "relative_residual")},
    "static_displacement": ("static_displacement", "static_displacement", "nodes", dyn._XYZ),
    "static_stress": ("static_stress", "static_stress", "tetrahedra", dyn._T),
}
VIBRATION_ONLY = ("displacement, stress and reaction_force are the amplitudes of the vibration alone; the static ones are "
                  "static_displacement and static_stress and are not added")
BETA_NOTE = ("stiffness_proportional_damping_coefficient multiplies the elastic stiffness, not the stiffness that the static "
             "stress gives")
#: what to do about a shaft whose ends are held across its axis only
SLIDING = ("hold that direction on one face. A shaft on two pinned ends is written as half of its length with the middle face held "
           "along the axis; that model answers only loads that are symmetric about the middle")
_refuse = m3._refuse


# ----------------------------------------------------------------------------- slots

def _slots():
    p, old = "physics.*{" + PHYSICS + "}", "physics.*{" + dyn.PRESTRESSED + "}."

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    def obj(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **more}

    grouped = {*GROUPS[STATIC], "force", "absolute_pressure", "gravitational_acceleration", "outward_heat_flux"}
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [PHYSICS], "required": True},
           obj(STATIC, required=True), obj(HARMONIC, required=True)]
    for row in dyn._slots_prestressed():
        key = row["pattern"][len(old):]
        first = key.split(".")[0]
        if "message" in row:
            row = {**row, "message": row["message"].replace(dyn.PRESTRESSED, PHYSICS).replace(m3.BUCKLING, PHYSICS)}
        if first in grouped:
            out.append({**row, "pattern": f"{p}.{STATIC}.{key}"})
            if first not in HEAT_KEYS and first != "outward_heat_flux":
                out.append({**row, "pattern": f"{p}.{HARMONIC}.{key}"})
        elif key not in ("type", "mode_count", "excitation_direction"):
            out.append({**row, "pattern": f"{p}.{key}"})
    out += [{"pattern": f"{p}.frequency", "kind": "quantity", "quantity": "frequency", "forms": ["QS", "AV", "TA"],
             "required": True}]
    out += [{"pattern": f"{p}.{key}", "kind": "quantity", "quantity": key, "forms": ["QS", "AV"], "default": None,
             "default_reason": f"absent: no {key.split('_')[0]}-proportional damping"} for key in m3.DAMPING_KEYS]
    out += [refused(key, f"{PHYSICS} has two sets of loads: give {key} in {STATIC} (constant, gives the stress) or in "
                    f"{HARMONIC} (the amplitude that shakes the body)") for key in m3.BUCKLING_LOADS]
    out += [refused(key, f"{PHYSICS} takes the heat of a thermal prestress in {STATIC}.{key}") for key in HEAT_KEYS]
    out += [refused(f"{HARMONIC}.{key}", f"a temperature that varies in time is not taken; the heat of a thermal prestress "
                    f"belongs to {STATIC}") for key in HEAT_KEYS]
    out += [refused("mode_count", f"{PHYSICS} answers at the given frequencies; mode_count belongs to {dyn.PRESTRESSED}"),
            refused("excitation_direction", f"{PHYSICS} is shaken by {HARMONIC}, not at its supports"),
            refused("modal_damping_ratio", f"{PHYSICS} solves without modes; give the Rayleigh coefficients "
                    f"{' and '.join(m3.DAMPING_KEYS)}")]
    return tuple(out + dyn._overrides({PHYSICS: list(m3.MODES_KEYS + m3.BUCKLING_THERMAL_MATERIAL_KEYS)}))


def _refuse_03(tree):
    physics = tree.get("physics") if isinstance(tree, dict) else None
    geometry = tree.get("geometry") if isinstance(tree, dict) else None
    components = geometry.get("components") if isinstance(geometry, dict) else None
    if not isinstance(components, dict) or len(components) != 1:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (name, component), = components.items()
    if not isinstance(component, dict) or component.get("dimension") != "3d":
        return (f"geometry.components.{name}.dimension", f"{PHYSICS} takes a 3d component")
    if not isinstance(physics, dict) or len(physics) != 1:
        return None
    (name, entry), = physics.items()
    static = entry.get(STATIC) if isinstance(entry, dict) else None
    found = m3.thermal_halves({name: static}, PHYSICS) if isinstance(static, dict) else None
    return None if found is None else (_moved(found[0], name, STATIC), _moved(found[1], name, STATIC), *found[2:])


# ----------------------------------------------------------------------------- the views on the two groups

def _moved(text, name, group):
    """``physics.<name>.<load key>`` in ``text`` as ``physics.<name>.<group>.<load key>``."""
    keys = "|".join(GROUPS[group])
    return re.sub(rf"physics\.{re.escape(name)}\.({keys})\b", rf"physics.{name}.{group}.\1", text or "")


def _on_entry(tree, name, group):
    entry = tree["physics"][name]
    kept = {key: value for key, value in entry.items() if key not in GROUPS}
    return {**tree, "physics": {name: {**kept, **(entry.get(group) or {})}}}


@contextmanager
def _viewed(doc, group):
    """The document with the keys of ``group`` on its entry, for the readers of the types that have them there. Paths
    in a refusal, and in the diagnostics that a reader adds, become those of the group."""
    (name,) = doc.si["physics"]
    view = copy.copy(doc)
    view.si, view.data = _on_entry(doc.si, name, group), _on_entry(doc.data, name, group)
    view.authored = lambda path: doc.authored(_moved(path, name, group))
    before = list(doc.diagnostics)
    view.diagnostics = DiagnosticList(before)
    try:
        yield view
    except DocumentError as exc:
        found = [dataclasses.replace(d, path=_moved(d.path, name, group), message=_moved(d.message, name, group))
                 for d in exc.diagnostics]
        raise DocumentError(_moved(exc.message, name, group), path=_moved(exc.path, name, group) or None, code=exc.code,
                            diagnostics=found if len(found) > 1 else ()) from exc
    seen = {(d.code, d.path) for d in before}
    for d in list(view.diagnostics)[len(before):]:
        d = dataclasses.replace(d, path=_moved(d.path, name, group), message=_moved(d.message, name, group))
        if (d.code, d.path) not in seen:
            doc.diagnostics.append(d)


# ----------------------------------------------------------------------------- validation

def validate(doc) -> None:
    if doc.si is None:
        _refuse(f"{PHYSICS} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'mesh.element_size: required by {PHYSICS} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {PHYSICS} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan, comp = t3._plan(doc), doc.component
    m3.check_materials(doc, plan, m3.MODES_KEYS, PHYSICS)
    named = m3.check_supports(plan, comp, p, path, PHYSICS)
    empty = [key for key in dyn.STATIC_KEYS if key in p and not p[key]]
    if empty:
        where = f"{path}.{empty[0]}"
        _refuse(f"{where}: name what holds the static solve, or leave the key out to use the supports of the vibration", where,
                "E-KEY-MISSING")
    if dyn.static_keys(p) == dyn.STATIC_KEYS:
        m3.check_supports(plan, comp, p, path, PHYSICS, dyn.STATIC_KEYS)
    for group in GROUPS:
        with _viewed(doc, group) as view:
            loads = view.si["physics"][name]
            for key, need in (("traction", "A load"), ("gauge_pressure", "Pressure")):
                for boundary in loads.get(key) or {}:
                    m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
                    named.append(boundary)
            m3._validate_loads(loads, path)
            thermal = group == STATIC and m3.buckling_thermal(view)
            if thermal:
                m3._validate_heat_keys(view, loads, path, plan, comp, PHYSICS)
            given = m3._mechanical_load(loads) or thermal
        if not given:
            where = f"{path}.{group}"
            _refuse(f"{where}: " + (
                "give the constant loads that stress the body: a traction, a gauge_pressure, a body_force_density or a "
                "thermal prestress (stress_free_temperature with prescribed_temperature, inward_heat_flux, convection or "
                "heat_source_density); without one use mechanics.harmonic3d" if group == STATIC else
                "give the load that shakes the body: a traction, a gauge_pressure or a body_force_density (each is the "
                "amplitude of an in-phase load)"), where, "E-KEY-MISSING")
    m3.check_frequencies_and_damping(p, path)
    m3.support_notes(doc, plan, comp, list(dict.fromkeys(named)), path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study.type: {PHYSICS} supports only {{"type": "single"}} (list the frequencies in '
                "physics.<name>.frequency)", "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {PHYSICS} is headless; plots=true is not supported", "results.plots")
    dyn.warn_released(doc, p)


# ----------------------------------------------------------------------------- the solve

def _load_tags(mesh, *loaded):
    """One mesh for several sets of loads, each ``(traction by tag, the mesh of its tags)``: its exterior faces are
    tagged so that every set is constant on every tag. Returns the mesh and the tractions on its tags."""
    if all(m is mesh for _t, m in loaded):
        return mesh, [traction for traction, _m in loaded]
    named = [{tuple(sorted(face)): tag for tag, faces in m.tagged_faces.items() for face in np.asarray(faces).tolist()}
             for _t, m in loaded]
    split, tractions = {}, [{} for _ in loaded]
    for tag, faces in mesh.tagged_faces.items():
        for face in np.asarray(faces).tolist():
            tags = [names[tuple(sorted(face))] for names in named]
            here = " & ".join(dict.fromkeys(tags))
            split.setdefault(here, []).append(face)
            for (traction, _m), own, out in zip(loaded, tags, tractions):
                if own in traction:
                    out[here] = traction[own]
    out = copy.copy(mesh)
    out.tagged_faces = {tag: np.array(faces, dtype=np.int64) for tag, faces in split.items()}
    out.boundary = {tag: np.unique(faces) for tag, faces in out.tagged_faces.items()}
    return out, [dict(sorted(t.items())) for t in tractions]


def _body(p):
    body = p.get("body_force_density")
    return None if body is None else [float(v) for v in body]


def _prepared(doc, mesh, route, built):
    """Everything before the solves: ``(quadratic mesh or None, the solve's mesh, engine keyword arguments, heat inputs
    or None, supports, prestress supports)``. The static loads are checked against the static supports, the harmonic ones
    against those of the vibration."""
    name, p = next(iter(doc.si["physics"].items()))
    keys, quadratic = dyn.static_keys(p), None
    if m3.element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        m3.check_size(mesh, min(m3.MAXIMUM_UNKNOWNS_P2, m3.MAXIMUM_FACTORED_UNKNOWNS_P2), quadratic=quadratic)
    else:
        m3.check_size(mesh, m3._modes_bound())
    count = len(m3.harmonic_frequencies(p))
    values = count * (6 * int((quadratic or mesh).num_nodes) + 9 * int(mesh.num_tets))
    if values > m3.MAXIMUM_HARMONIC_VALUES:
        where = f"physics.{name}.frequency"
        _refuse(f"{where}: {count} frequencies on this mesh hold {values:,} complex values in the displacement, reaction and "
                f"stress arrays, above {m3.MAXIMUM_HARMONIC_VALUES:,}; give fewer frequencies or a coarser mesh", where,
                "E-DOMAIN")
    fixed, supports, axes = m3.displacement_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route, sliding=SLIDING)
    held, held_by, static_axes = m3.displacement_inputs(doc, mesh, built, keys=keys)
    if keys == dyn.STATIC_KEYS:
        m3.check_rigid_motions(doc, mesh, held, route, keys, sliding=SLIDING)
        dyn.warn_released_on_mesh(doc, p, axes, static_axes)
    heat = None
    with _viewed(doc, STATIC) as view:
        static = m3._load_inputs(view, mesh, built, static_axes)
        if m3.buckling_thermal(view):
            heat = m3.prestress_heat_inputs(view, mesh, route, built, quadratic)
    with _viewed(doc, HARMONIC) as view:
        shaking = m3._load_inputs(view, mesh, built, axes)
    solve_mesh, (static_traction, traction) = _load_tags(mesh, static, shaking)
    if quadratic is not None:                    # every ten-node dof of a support's faces
        fixed, supports, _axes = m3.displacement_inputs(doc, mesh, built, quadratic)
        held, held_by, _axes = m3.displacement_inputs(doc, mesh, built, quadratic, keys)
        solve_mesh = QuadraticMesh3D(solve_mesh)
    table, materials = t3._region_materials(doc, mesh), doc.si["materials"]
    kwargs = {**{key: {r: float(materials[m][key]) for r, m in table.items()} for key in m3.MODES_KEYS},
              "prescribed_displacement": fixed, "prestress_displacement": held if keys == dyn.STATIC_KEYS else None,
              "frequency": np.array(m3.harmonic_frequencies(p), dtype=float),
              "static_load": {"traction": static_traction or None, "body_force_density": _body(p[STATIC])},
              "traction": traction or None, "body_force_density": _body(p[HARMONIC]),
              **{key: None if p.get(key) is None else float(p[key]) for key in m3.DAMPING_KEYS}}
    return quadratic, solve_mesh, kwargs, heat, supports, held_by


@mesh3d_locking.reported
def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.prestressed_harmonic3d import solve_prestressed_harmonic_3d
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic, solve_mesh, kwargs, heat_inputs, supports, held_by = _prepared(doc, mesh, route, built)
    mesh3d_locking.warn(doc, mesh if quadratic is None else quadratic, kwargs["prescribed_displacement"],
                        "use element_order 2" if quadratic is None else m3.THIN_PLATE)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    heat = None
    if heat_inputs is not None:
        with _viewed(doc, STATIC) as view:
            heat, thermal = m3.solve_prestress_heat(view, mesh, *heat_inputs, quadratic)
        kwargs["static_load"].update(thermal)
    try:
        response = solve_prestressed_harmonic_3d(solve_mesh, **kwargs)
    except ValueError as exc:
        text = str(exc)
        if "negative eigenvalue" in text:
            _refuse(f"{path}.{STATIC}: the static loads are at or above the buckling load: the loaded stiffness is not positive "
                    "definite, so the body does not vibrate about this state. Lower the loads; mechanics.buckling3d gives the "
                    "buckling load", f"{path}.{STATIC}", "E-DOMAIN")
        if "no positive definite stiffness" in text:
            _refuse(f"{path}.{STATIC}: the loaded stiffness has no factorization: the static loads are at the buckling load, or "
                    "the stiffness is numerically singular (very different moduli, or a nearly loose part). Change the loads; "
                    "mechanics.buckling3d gives the buckling load", f"{path}.{STATIC}", "E-DOMAIN")
        if "singular" in text:
            _refuse(f"{path}.frequency: {text} (a natural frequency of the loaded body without damping; move the frequency or "
                    f"give damping; {dyn.PRESTRESSED} gives the frequencies)", f"{path}.frequency", "E-DOMAIN")
        dyn._engine_refusal(path, exc, "harmonic solve under static load")
    if not all(np.isfinite(np.asarray(getattr(response, key))).all() for key in ("displacement", "stress", "reaction_force")):
        _refuse(f"{path}: the harmonic solve is not finite; check the materials, the loads, the frequencies and the damping",
                path, "E-DOMAIN")
    prestress_notes.warn_unstable(doc, name, dyn.given_keys(p, dyn.STATIC_KEYS), response.unstable_static_modes)
    result = PrestressedHarmonic3DRunResult(doc, mesh, response, route, supports,
                                            {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built, None, held_by,
                                            quadratic, heat)
    return dyn._finish(doc, result, [f"{f:.12g} Hz: max |u| {a:.6g} m" for f, a in
                                     zip(response.frequency, result.maximum_displacement_amplitude)], verbose)


def solve_prestressed_harmonic3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.prestressed_harmonic3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or its
    ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_prestressed_harmonic3d", PHYSICS)
    return _solve(doc, mesh, route, built, 0.0, verbose)


def check_prestressed_harmonic3d(document, mesh) -> None:
    """Refuse a ``mechanics.prestressed_harmonic3d`` document on a mesh as ``run`` refuses it before the solves. Static
    loads at or above the buckling load, and an undamped resonance, are known only in the solve."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_prestressed_harmonic3d", PHYSICS)
    _prepared(doc, mesh, route, built)


# ----------------------------------------------------------------------------- the result

class PrestressedHarmonic3DRunResult(dyn._PrestressResult):
    """The result of a ``mechanics.prestressed_harmonic3d`` run: the mesh, galerkin's ``PrestressedHarmonic3DResult``
    (``response``; its arrays are also attributes of this result) and the route. ``quadratic`` is the ten-node mesh of
    ``element_order`` 2, ``heat`` the steady heat result of a thermal prestress."""

    result_format = RESULT_FORMAT
    layouts = (FIELD_LAYOUT, FIELD_LAYOUT_P2)

    def engine_fields(self) -> dict:
        return FIELDS

    @property
    def maximum_displacement_amplitude(self) -> np.ndarray:
        """m, per frequency: the largest |u| over the nodes, |u| = sqrt(sum_i |u_i|^2)."""
        return np.linalg.norm(self.response.displacement, axis=2).max(axis=1)

    def reaction_force_by_support(self) -> dict:
        """N, per support of the vibration in document order: (F, 3) complex, the sum on the components it holds."""
        reaction, out = np.asarray(self.response.reaction_force), {}
        for key, pairs in self.supports.items():
            total = np.zeros((len(reaction), 3), dtype=complex)
            for node, c in pairs:
                total[:, c] += reaction[:, node, c]
            out[key] = total
        return out

    def arrays(self) -> dict:
        out = super().arrays()
        out["stress"] = out["stress"].reshape(*out["stress"].shape[:2], 9)         # as mechanics.harmonic3d saves it
        return out

    def summary(self) -> dict:
        from . import results_common
        vo, r = results_common.value_object, self.response
        result, p = self._common_summary(PHYSICS)
        result["time_convention"] = results_common.TIME_CONVENTION
        result.update(m3.supports_echo(p, dyn.static_keys(p), dyn.STATIC_KEYS))
        result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        for group in GROUPS:
            result[group] = {key: copy.deepcopy(p[group][key]) for key in m3.BUCKLING_LOADS if p[group].get(key) is not None}
        if self.heat is not None:
            result[STATIC].update(m3.thermal_echo(p[STATIC], self.temperature))
        for key in m3.DAMPING_KEYS:
            result[key] = vo(0.0 if p.get(key) is None else float(p[key]), key)
        if p.get("stiffness_proportional_damping_coefficient"):
            result["damping_note"] = BETA_NOTE
        size, nodes = np.linalg.norm(r.displacement, axis=2), np.asarray(self.nodal_mesh.nodes)
        by_support = self.reaction_force_by_support()
        result["frequencies"] = [
            {"index": j + 1, "frequency": vo(float(f), "frequency"),
             "maximum_displacement_amplitude": vo(float(size[j].max()), "displacement"),
             "maximum_displacement_node": int(size[j].argmax()),
             "position": results_common.tagged_array(nodes[int(size[j].argmax())], "position"),
             "reaction_force_by_support": {key: results_common.complex_array(force[j], "reaction_force")
                                           for key, force in by_support.items()},
             "relative_residual": float(r.relative_residual[j])} for j, f in enumerate(r.frequency)]
        result["maximum_relative_residual"] = float(np.max(r.relative_residual))
        result["amplitude_note"] = VIBRATION_ONLY
        result["static_state"] = self.static_state()
        result["unstable_static_modes"] = int(r.unstable_static_modes)
        results_common.dumps_summary(result)
        return result


def summary(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    loads = {group: [key for key in m3.BUCKLING_LOADS if p[group].get(key) is not None] for group in GROUPS}
    if "stress_free_temperature" in p[STATIC]:
        loads[STATIC].append("steady heat, stress free at " + _authored(doc, f"physics.{name}.{STATIC}.stress_free_temperature", "K"))
    static = (f"the static solve is held by {m3.supports_words(p, dyn.STATIC_KEYS)}"
              if dyn.static_keys(p) == dyn.STATIC_KEYS else "the static solve has the same supports")
    damping = ", ".join(f"{key} {_authored(doc, f'physics.{name}.{key}')}" for key in m3.DAMPING_KEYS
                        if p.get(key) is not None) or "no damping"
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the steady harmonic response of a supported 3d component under static load, at "
        f"{len(m3.harmonic_frequencies(p))} frequency value(s); time convention exp(-i omega t)",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {p['element_order']}",
        f"  {m3.supports_words(p)}; {static}; other exterior faces free",
        f"  static loads: {', '.join(loads[STATIC])}",
        f"  harmonic loads: {', '.join(loads[HARMONIC])} (in-phase amplitudes); {damping}",
        f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT_P2 if p['element_order'] == 2 else FIELD_LAYOUT}"])


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PHYSICS}), precedence=34, validate=validate, run=dyn._run(_solve), summary=summary,
    result_types=(PrestressedHarmonic3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for structural dynamics documents",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
