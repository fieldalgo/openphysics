# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.cyclic_elasticity3d``: static displacement and stress of a wheel from one of its equal sectors (format 0.3).

The sector, its cut faces, its supports and the loads that repeat in every sector are those of ``mechanics.cyclic_modes3d``. In addition
``wheel_traction`` and ``wheel_body_force_density`` load the sectors differently, in the fixed axes of the document. The engine is
``galerkin.cyclic_symmetry3d.solve_cyclic_elasticity_3d``. See docs/packages/simcase/mechanics_cyclic3d.md.
"""

from __future__ import annotations

import math
import time
import warnings

import numpy as np

from . import _small_strain, cyclic_sector, mesh_file
from . import mechanics3d as m3
from . import mechanics_cyclic3d as mc
from . import mechanics_dynamics3d as md
from . import stress_maxima
from . import thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

KIND_NAME, STATIC = "cyclic_wheel_static3d", "mechanics.cyclic_elasticity3d"
RESULT_FORMAT = "mechanics.cyclic_elasticity3d-result-v1"
LAYOUTS = ("cyclic-elasticity3d-p1-node-regions-v1", "cyclic-elasticity3d-p2-node-regions-v1")
WHEEL_LOADS = ("wheel_traction", "wheel_body_force_density")
ALL = "all"
#: values of the saved arrays of all sectors: 400 MB
MAXIMUM_VALUES = 50_000_000

WHEEL_NOTE = ("wheel_traction and wheel_body_force_density are in the fixed axes of the document; sector 0 is the one that is drawn, and the numbers run "
              "in the sense of rotation_axis")
SPIN_NOTE = ("with angular_velocity the wheel loads turn with the wheel. A force that is fixed in space, such as the weight across the axis, makes a "
             "spinning wheel vibrate; this static result does not cover that")

#: saved array -> (registry quantity, location, components)
FIELDS = {
    "displacement": ("displacement", "sectors_nodes", list(md.AXES)),
    "stress": ("stress", "sectors_tetrahedra", m3.FIELDS["stress"][2]),
    "von_mises_stress": ("von_mises_stress", "sectors_tetrahedra", None),
    "applied_force": ("applied_force", "sectors_nodes", list(md.AXES)),
    "reaction_force": ("reaction_force", "sectors_nodes", list(md.AXES)),
    "harmonic_index": ("harmonic_index", "loaded_harmonic_indices", None),
}


def _slots():
    p = "physics.*{" + STATIC + "}"

    def q(key, quantity, forms=("QS", "AV"), **more):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **more}

    def obj(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **more}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [STATIC], "required": True},
           q("sector_count", "sector_count", ("BC",), required=True),
           q("rotation_axis", "rotation_axis", ("SL",), required=True),
           q("position", "position", ("SL", "TA"), required=True),
           obj("supports", required=True), {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None, default_reason="absent: no body force (no value is assumed)"),
           q("angular_velocity", "angular_velocity", default=None, default_reason="absent: the wheel is at rest"),
           obj("wheel_traction"), obj("wheel_traction.*"), q("wheel_traction.*.*", "traction", ("SL", "TA")),
           obj("wheel_body_force_density"), q("wheel_body_force_density.*", "body_force_density", ("SL", "TA")),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS), "required": True},
           refused("cut_faces", "the two cut faces are found from the geometry: the solid must fill 360/sector_count degrees about the axis"),
           refused("rotation", f"{STATIC} takes rotation_axis, position and angular_velocity on the entry"),
           refused("prescribed_displacement", f"{STATIC} takes supports: {{boundary: \"fixed\" | \"roller\"}}; a support holds its components at zero"),
           refused("force", "point loads are not supported; give a wheel_traction on a boundary of one sector"),
           refused("gravitational_acceleration", "give the weight density as wheel_body_force_density: {\"all\": [x, y, z]}"),
           refused("mode_count", "a static type has no modes; mechanics.cyclic_modes3d finds the natural frequencies"),
           refused("harmonic_indices", "every harmonic index that carries load is solved"),
           refused("plane", f"{STATIC} solves the 3d body; plane is a 2D key")]
    out += [refused(key, f"{STATIC} takes it from materials.<m>") for key in mc.MATERIAL_KEYS]
    out += [refused(key, f"{STATIC} has no thermal strain; mechanics.cyclic_modes3d takes a temperature_rise, mechanics.thermoelastic3d solves the whole "
                    "wheel") for key in ("temperature_rise", "stress_free_temperature", mc.EXPANSION, *m3.BUCKLING_HEAT_KEYS, "outward_heat_flux")]
    out.append({"pattern": "materials.*", "kind": "override", "library": "none", "reads": {STATIC: list(mc.MATERIAL_KEYS)}})
    out += [{"pattern": "name", "kind": "override", "default": "untitled", "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True, "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"}, "default_reason": "structural default: one solve"}]
    return tuple(out)


# ----------------------------------------------------------------------------- validation

def by_sector(entry, count, where, quantity) -> np.ndarray:
    """(N, 3) of ``{"all": vector}`` or ``{"0": vector, "4": vector}``; sectors that are not named carry nothing."""
    if not entry:
        mc._refuse(f'{where}: give {{"all": [x, y, z]}} for every sector alike, or {{"0": [x, y, z], ...}} by the number of the sector', where, "E-KEY-MISSING")
    if ALL in entry and len(entry) > 1:
        mc._refuse(f'{where}: "all" and single sectors together are not clear; give every sector by its number', where)
    out = np.zeros((count, 3))
    for key, vector in entry.items():
        at = f"{where}.{key}"
        if key != ALL and not (key.isdecimal() and str(int(key)) == key and int(key) < count):
            mc._refuse(f'{at}: give "all" or the number of a sector, "0" to "{count - 1}"', at, "E-KEY-UNKNOWN")
        out[slice(None) if key == ALL else int(key)] = m3._vector3(vector, at, quantity)
    return out


def wheel_loads(p, path):
    """``({face: (N, 3) Pa}, (N, 3) N/m^3 or None)``."""
    count = int(p["sector_count"])
    traction = {face: by_sector(entry, count, f"{path}.wheel_traction.{face}", "traction") for face, entry in (p.get("wheel_traction") or {}).items()}
    body = p.get("wheel_body_force_density")
    return traction, None if body is None else by_sector(body, count, f"{path}.wheel_body_force_density", "body_force_density")


def validate_static(doc) -> None:
    given = next(iter(((doc.si or {}).get("physics") or {}).values()), {})
    spins = bool(given.get("angular_velocity"))
    _name, p, path, check_cut = mc.check_sector(doc, STATIC, m3.ELASTIC_KEYS + (("mass_density",) if spins else ()),
                                                ("supports", "traction", "gauge_pressure", "wheel_traction"))
    if not p["supports"]:
        mc._refuse(f'{path}.supports: give at least one support, such as {{"bore": "fixed"}}', f"{path}.supports", "E-KEY-MISSING")
    m3._validate_loads(p, path)
    speed = p.get("angular_velocity")
    if speed is not None and not (math.isfinite(speed) and speed >= 0):
        mc._refuse(f"{path}.angular_velocity: give a finite speed of at least 0; the centrifugal force is the same for both senses", f"{path}.angular_velocity",
                   "E-DOMAIN")
    traction, body = wheel_loads(p, path)
    vectors = [*(p.get("traction") or {}).values(), p.get("body_force_density") or [0.0], *traction.values(), 0.0 if body is None else body,
               [float(v) for v in (p.get("gauge_pressure") or {}).values()], [float(speed or 0.0)]]
    if not any(np.any(np.asarray(v, dtype=float)) for v in vectors):
        mc._refuse(f"{path}: no load, or only zeros, so that every displacement and stress would be zero; give angular_velocity, traction, gauge_pressure, "
                   "body_force_density, wheel_traction or wheel_body_force_density", path, "E-KEY-MISSING")
    check_cut()


# ----------------------------------------------------------------------------- running

def solve_cyclic_elasticity3d(document, mesh, verbose=True):
    """Solve a ``mechanics.cyclic_elasticity3d`` document on its mesh (``build_cyclic_sector``'s result): ``simcase.run``'s result, bit for bit,
    with no mesh time."""
    return _solve(mc.given_mesh(document, mesh, STATIC), mesh, 0.0, verbose)


def run_static(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh = mc.build(doc)
    return _solve(doc, mesh, time.perf_counter() - t0, verbose)


def _check_size(p, nodes, tets):
    mc.check_nodes(nodes)
    count = int(p["sector_count"])
    values = count * (9 * nodes + 10 * tets)
    if values > MAXIMUM_VALUES:
        mc._refuse(f"mesh.element_size: the arrays of {count} sectors with {nodes:,} nodes and {tets:,} tetrahedra hold {values:,} values, more than "
                   f"{MAXIMUM_VALUES:,}; use a larger mesh.element_size", "mesh.element_size", "E-MESH-COUNT")
    single = any(key != ALL for entry in ((p.get("wheel_traction") or {}).values()) for key in entry) or any(
        key != ALL for key in p.get("wheel_body_force_density") or {})
    solves = count // 2 + 1 if single else 2 if any(p.get(key) for key in WHEEL_LOADS) else 1
    seconds = mc.SECONDS * solves * nodes ** 2
    if seconds > mc.MAXIMUM_SECONDS:
        fits = int(math.sqrt(mc.MAXIMUM_SECONDS / mc.SECONDS / solves))
        mc._refuse(f"mesh.element_size: {solves} harmonic indices and {nodes:,} nodes would take about {seconds / 3600:.1f} hours; the limit is "
                   f"{mc.MAXIMUM_SECONDS / 3600:.0f}. A mesh of {fits:,} nodes would pass", "mesh.element_size", "E-MESH-COUNT")


def _axis(p):
    direction = np.array([float(v) for v in p["rotation_axis"]])
    return direction / math.hypot(*direction)


def _turn(p, sector):
    """The rotation that takes the drawn sector to ``sector`` (its number), as a matrix."""
    a = 2 * math.pi * sector / int(p["sector_count"])
    x, y, z = axis = _axis(p)
    if x or y:                                                  # of a mesh file
        cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        return math.cos(a) * np.eye(3) + math.sin(a) * cross + (1 - math.cos(a)) * np.outer(axis, axis)
    a *= z
    return np.array([[math.cos(a), -math.sin(a), 0.0], [math.sin(a), math.cos(a), 0.0], [0.0, 0.0, 1.0]])


def solver_inputs(doc, mesh):
    """``(ten-node mesh or None, the solve's mesh, keyword arguments of solve_cyclic_elasticity_3d, {support: held (node, component)})``."""
    from galerkin.cyclic_symmetry3d import WheelLoad3D
    name, p = next(iter(doc.si["physics"].items()))
    path, quadratic = f"physics.{name}", None
    if m3.element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
    _check_size(p, int((mesh if quadratic is None else quadratic).num_nodes), int(mesh.num_tets))
    held, supports, axes = m3.support_inputs(doc, mesh, None, quadratic)
    traction, load_mesh = m3._load_inputs(doc, mesh, None, axes)
    loads, wheel_body = wheel_loads(p, path)
    from .thermal3d_natural import face_keys
    faces = {(key, face): np.asarray(mesh.tagged_faces.get(face, np.empty((0, 3), dtype=int))) for key in ("wheel_traction",) for face in loads}
    for (key, face), found in faces.items():
        if not len(found):
            mc._refuse("selects no mesh face", f"{path}.{key}.{face}", "E-SELECTION-UNKNOWN")
    # A load on a held component does nothing but add to the reaction: judged in the axes that turn with each sector, as the supports do.
    own = {(key, face): np.abs([_turn(p, j).T @ v for j, v in enumerate(loads[face])]).max(axis=0) for key, face in faces}
    own = {k: np.where(v > 1e-12 * v.max(initial=0.0), v, 0.0) for k, v in own.items()}
    m3.refuse_held_loads(path, faces, own, axes, {key: face_keys(np.asarray(mesh.tagged_faces[key])) for key in axes})
    table, body = t3._region_materials(doc, mesh), p.get("body_force_density")

    def by_region(key):
        return {region: float(doc.si["materials"][m][key]) for region, m in table.items()}
    kwargs = {"youngs_modulus": by_region("youngs_modulus"), "poisson_ratio": by_region("poisson_ratio"), "prescribed_displacement": held, "cut_faces": cyclic_sector.CUT, "sector_count": int(p["sector_count"]), "rotation_axis": [float(v) for v in p["rotation_axis"]],
              "position": [float(v) for v in p["position"]], "traction": traction or None,
              "body_force_density": None if body is None else [float(v) for v in body]}
    if p.get("angular_velocity"):
        kwargs.update(angular_velocity=float(p["angular_velocity"]), mass_density=by_region("mass_density"))
    if loads or wheel_body is not None:
        kwargs["wheel_load"] = WheelLoad3D(traction=loads or None, body_force_density=wheel_body)
    solve_mesh = load_mesh
    if quadratic is not None:
        solve_mesh = quadratic if load_mesh is mesh else QuadraticMesh3D(load_mesh)
    return quadratic, solve_mesh, kwargs, supports


def _solve(doc, mesh, t_mesh, verbose):
    from galerkin.cyclic_symmetry3d import solve_cyclic_elasticity_3d
    name, _p = next(iter(doc.si["physics"].items()))
    path, t0 = f"physics.{name}", time.perf_counter()
    quadratic, solve_mesh, kwargs, supports = solver_inputs(doc, mesh)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solid = solve_cyclic_elasticity_3d(solve_mesh, **kwargs)
    except ValueError as exc:
        text = str(exc).replace("prescribed_displacement", "supports")
        where = f"{path}.supports" if "rigid motion" in text or "can move without strain" in text else path
        raise DocumentError(f"{where}: {text}", path=where, code="E-CONTRACT") from exc
    result = CyclicElasticity3DRunResult(doc, mesh, solid, supports, {"mesh": t_mesh, "solve": time.perf_counter() - t0}, quadratic)
    _small_strain.note_cells(doc, mesh.nodes, mesh.tets, solid.displacement[result.largest_displacement()[0], :mesh.num_nodes])
    stress_maxima.note(doc, mesh, kwargs, result.von_mises_stress[result.largest_stress()[0]], solve_mesh,
                       cuts=[mesh.tagged_faces[c] for c in cyclic_sector.CUT])
    return md._finish(doc, result, result.report(), verbose)


def _largest(values) -> tuple:
    """(sector, place, value) of the largest of (sector, place); of sectors that differ by rounding only, the first."""
    best = values.max(axis=1)
    j = int(np.argmax(best >= best.max() * (1 - 1e-9)))
    n = int(np.argmax(values[j]))
    return j, n, float(values[j, n])


class CyclicElasticity3DRunResult(md._ModalResult):
    """The result of a ``mechanics.cyclic_elasticity3d`` run. ``solid`` is galerkin's ``CyclicElasticity3DResult``, whose arrays are attributes of this
    result too: fields of every sector (first axis) in the axes of the document. ``wheel()`` gives the whole wheel."""

    result_format = RESULT_FORMAT

    def __init__(self, doc, mesh, solid, supports, timings, quadratic):
        super().__init__(doc, mesh, solid, "file" if mesh_file.is_file(doc.component) else "extrude", supports, timings, None, None)
        self.solid, self.quadratic = solid, quadratic
        shape = np.asarray(solid.stress).shape
        self.von_mises_stress = m3.von_mises(np.asarray(solid.stress).reshape(-1, 3, 3)).reshape(shape[:2])
        self._wheel = None

    def __getattr__(self, name):
        if name in FIELDS and "solid" in self.__dict__:
            return getattr(self.solid, name)
        raise AttributeError(name)

    @property
    def field_layout(self):
        return LAYOUTS[self.quadratic is not None]

    def engine_fields(self) -> dict:
        return {key: (key, *spec) for key, spec in FIELDS.items()}

    def wheel(self):
        """The whole wheel with its displacement and stress (``galerkin``'s ``CyclicWheel3D``)."""
        if self._wheel is None:
            self._wheel = self.solid.wheel()
        return self._wheel

    def largest_displacement(self) -> tuple:
        """(sector, node, metres)."""
        return _largest(np.linalg.norm(self.solid.displacement, axis=2))

    def largest_stress(self) -> tuple:
        """(sector, tetrahedron, Pa) of the von Mises stress; of ten-node tetrahedra the mean over the element."""
        return _largest(self.von_mises_stress)

    def place(self, sector, points):
        """Points of the drawn sector, in metres, where ``sector`` has them."""
        p = next(iter(self.doc.si["physics"].values()))
        axis = np.array([float(v) for v in p["position"]])
        return axis + (np.asarray(points) - axis) @ _turn(p, sector).T

    def total_force(self, name) -> tuple:
        """(force, moment about the axis) of the whole wheel from ``applied_force`` or ``reaction_force``: a node that sectors share counts once."""
        p = next(iter(self.doc.si["physics"].values()))
        _, once = np.unique(self.wheel().node_index.ravel(), return_index=True)
        force = np.asarray(getattr(self.solid, name)).reshape(-1, 3)[once]
        away = np.concatenate([self.place(j, self.nodal_mesh.nodes) for j in range(int(p["sector_count"]))])[once] - [float(v) for v in p["position"]]
        return force.sum(axis=0), float(np.cross(away, force).sum(axis=0) @ _axis(p))

    def report(self) -> list:
        (j, _n, u), (k, _t, s) = self.largest_displacement(), self.largest_stress()
        return [f"largest displacement {u:.9g} m in sector {j}, largest von Mises stress {s:.9g} Pa in sector {k}",
                f"reaction force of the wheel {[float(f'{v:.9g}') for v in self.total_force('reaction_force')[0]]} N; harmonic indices with load: "
                f"{[int(n) for n in self.solid.harmonic_index]}"]

    def summary(self) -> dict:
        import copy

        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        result, p = self._common_summary(STATIC)
        for key in (*m3.BUCKLING_LOADS, *WHEEL_LOADS):
            if p.get(key) is not None:
                result[key] = copy.deepcopy(p[key])
        result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        wheel_load = any(p.get(key) for key in WHEEL_LOADS)
        notes = [mc.LOADS_TURN] * bool(set(m3.BUCKLING_LOADS) & {k for k in p if p[k]} or p["supports"]) + [WHEEL_NOTE] * wheel_load
        result.update(mc.wheel_entries(self.doc, self.mesh, p), angular_velocity=vo(p.get("angular_velocity") or 0.0, "angular_velocity"),
                      harmonic_indices=[int(n) for n in self.solid.harmonic_index],
                      notes=notes + [SPIN_NOTE] * bool(wheel_load and p.get("angular_velocity")))
        (j, n, u), (k, t, s) = self.largest_displacement(), self.largest_stress()
        nodes = np.asarray(self.nodal_mesh.nodes)
        result["maximum_displacement"] = {"value": vo(u, "maximum_displacement"), "sector": j, "node": n, "position": ta(self.place(j, nodes[n]), "position")}
        result["maximum_von_mises_stress"] = {"value": vo(s, "maximum_von_mises_stress"), "sector": k, "tetrahedron": t,
                                              "centroid": ta(self.place(k, np.asarray(self.mesh.nodes)[self.mesh.tets[t]].mean(axis=0)), "position")}
        reaction, moment = self.total_force("reaction_force")
        applied, turning = self.total_force("applied_force")
        result["reaction_force"], result["reaction_moment_about_axis"] = ta(reaction, "reaction_force"), vo(moment, "torque")
        result["applied_force"], result["applied_moment_about_axis"] = ta(applied, "applied_force"), vo(turning, "torque")
        result["force_imbalance"] = ta(applied + reaction, "force_imbalance")
        results_common.dumps_summary(result)
        return result


def summary_static(doc) -> str:
    doc.validate()
    name, p = next(iter(doc.si["physics"].items()))
    loads = ["centrifugal force"] * bool(p.get("angular_velocity")) + [key for key in m3.BUCKLING_LOADS if p.get(key) is not None]
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: static stress of a wheel of {p['sector_count']} equal sectors, at {float(p.get('angular_velocity') or 0.0):.6g} rad/s",
        f"{mc.sector_line(doc)}; element_order {p['element_order']}",
        f"  axis {[float(v) for v in p['rotation_axis']]} through {[float(v) for v in p['position']]} m; supports in every sector: {dict(p['supports'])}",
        f"  loads in every sector: {', '.join(loads) or 'none'}; loads by sector: {', '.join(k for k in WHEEL_LOADS if p.get(k)) or 'none'}",
        f"  result: {RESULT_FORMAT}; layout: {LAYOUTS[m3.element_order(doc) - 1]}"])


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({STATIC}), precedence=114, validate=validate_static, run=run_static, summary=summary_static,
    result_types=(CyclicElasticity3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for cyclic wheel documents",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=lambda tree: mc.refuse_03(tree, STATIC), geometry_3d=True))
