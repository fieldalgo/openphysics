# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A ``3d`` solid that vibrates in an unbounded fluid, and the sound it radiates (format 0.3): the kind
``vibroacoustic_exterior3d``.

``mechanics.vibroacoustic_exterior3d`` calls ``galerkin.vibroacoustics3d_exterior.solve_vibroacoustic_exterior_3d``. The
geometry is the solid alone; the fluid around it is a material of the document that no region uses, named by
``surrounding_material``. Geometry, mesh routes, supports, loads, frequencies and damping are those of
``mechanics.harmonic3d``, but no support is needed. The engine's arrays are saved unchanged: a run and the direct engine
call on the same mesh agree bit for bit.

Every warning of the engine becomes a diagnostic of the document in the engine's own words (``WARNINGS``); one this module
does not know keeps its text under ``W-EXTERIOR-ACOUSTICS``.
"""

from __future__ import annotations

import copy
import math
import time
import warnings

import numpy as np

from . import _response_points, mechanics3d as m3, thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

KIND_NAME = "vibroacoustic_exterior3d"
TYPE = "mechanics.vibroacoustic_exterior3d"
RESULT_FORMAT = "mechanics.vibroacoustic_exterior3d-result-v1"
FIELD_LAYOUTS = {1: "vibroacoustic-exterior3d-p1-node-tet-regions-v1", 2: "vibroacoustic-exterior3d-p2-node-tet-regions-v1"}
MATERIAL_KEYS = m3.SOLID_KEYS
LOADS = m3.BUCKLING_LOADS
#: the element order of a document that gives none: linear tetrahedra are too stiff in bending for a sound estimate
DEFAULT_ORDER = 2
MAXIMUM_POINTS = 1000
#: the complex values the per-frequency arrays may hold: about 640 MB at 16 bytes each
MAXIMUM_VALUES = 40_000_000
#: a point is in the solid or on its surface when no barycentric coordinate in a tetrahedron is below minus this
BARYCENTRIC_TOLERANCE = 1e-9
#: W, the reference of the sound power level
REFERENCE_POWER = 1e-12
UNKNOWN_WARNING = "W-EXTERIOR-ACOUSTICS"
#: words of an engine warning -> (its code, the key it is reported at; None is ``mesh.element_size``). The first match
#: counts
WARNINGS = (("the solid's longest edge", "W-SOLID-WAVELENGTH-MESH", None),
            ("of the wavelength", "W-FLUID-WAVELENGTH-MESH", None),
            ("two bodies are", "W-NARROW-GAP-MESH", None),
            ("facing surfaces of one body", "W-NARROW-GAP-MESH", None),
            ("sides with one element across", "W-WET-SURFACE-MESH", None),
            ("flat faces change its volume", "W-WET-SURFACE-MESH", None),
            ("dissipation from the far field", "W-WET-SURFACE-MESH", None),
            ("too coarse for this response", "W-RESPONSE-MESH", None),
            ("fluid-solid iteration", "W-SLOW-COUPLING", "frequency"),
            ("closer to the surface than", "W-POINT-NEAR-SURFACE", "observation_points"))
CODES = tuple(dict.fromkeys([code for _words, code, _key in WARNINGS] + [UNKNOWN_WARNING]))
_XYZ = ["x", "y", "z"]
#: saved array -> (registry quantity or None, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", _XYZ),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "frequency": ("frequency", "frequencies", None),
    "displacement": ("displacement", "frequencies_nodes", _XYZ),
    "wet_node_ids": (None, "wet_nodes", None),
    "wet_triangles": (None, "wet_triangle_connectivity", None),
    "acoustic_pressure": ("acoustic_pressure", "frequencies_wet_nodes", None),
    "input_power": ("input_power", "frequencies", None),
    "dissipated_power": ("dissipated_power", "frequencies", None),
    "radiated_power": ("radiated_power", "frequencies", None),
    "relative_residual": ("relative_residual", "frequencies", None),
    "iteration_count": ("iteration_count", "frequencies", None),
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}
#: saved with observation points only
POINT_FIELDS = {
    "observation_point_coordinates": ("position", "observation_points", _XYZ),
    "observation_point_pressure": ("acoustic_pressure", "frequencies_observation_points", None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _entry(doc):
    return next(iter(doc.si["physics"].items()))


# ----------------------------------------------------------------------------- slots

def _slots():
    p, old = "physics.*{" + TYPE + "}", "physics.*{" + m3.HARMONIC + "}."

    def refused(key, message):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}

    # supports, loads, frequencies, damping and their refusals are the rows of mechanics.harmonic3d
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True}]
    for row in m3._slots_harmonic():
        key = row["pattern"][len(old):]
        if key in ("type", "element_order"):                   # the order has a default of its own here
            continue
        row = {**row, "pattern": f"{p}.{key}"}
        if "message" in row:
            row["message"] = row["message"].replace(m3.HARMONIC, TYPE)
        out.append(row)
    wave = f"{p}.incident_plane_wave"
    out += [{"pattern": f"{p}.surrounding_material", "kind": "string", "required": True},
            {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS), "default": DEFAULT_ORDER,
             "default_reason": "absent: ten-node tetrahedra; four-node ones are too stiff in bending"},
            {"pattern": f"{p}.fluid_loading", "kind": "bool", "default": True,
             "default_reason": "absent: the radiated sound pushes back on the solid"},
            {"pattern": wave, "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{wave}.direction", "kind": "quantity", "quantity": "propagation_direction", "forms": ["SL"],
             "required": True},
            {"pattern": f"{wave}.acoustic_pressure", "kind": "quantity", "quantity": "acoustic_pressure",
             "forms": ["QS", "AV"], "required": True},
            {"pattern": f"{p}.observation_points", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{p}.observation_points.*", "kind": "quantity", "quantity": "position", "forms": ["SL", "TA"]},
            refused("speed_of_sound", f"{TYPE} takes it from the material that surrounding_material names")]
    out += [refused(key, f"{TYPE} has an unbounded fluid; a condition on the fluid's own boundary belongs to {m3.VIBRO}")
            for key in m3.ACOUSTIC_KEYS]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {TYPE: list(dict.fromkeys(m3.SOLID_KEYS + m3.FLUID_KEYS))}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one study"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _check_media(doc, plan, path, p):
    """The regions are solids, and ``surrounding_material`` is a fluid that no region uses."""
    materials = doc.si["materials"]
    where, fluid = f"{path}.surrounding_material", p["surrounding_material"]
    if fluid not in materials:
        _refuse(f"{where}: materials does not give {fluid!r}; give it with speed_of_sound and mass_density", where,
                "E-MATERIAL-UNKNOWN")
    for region, mname in plan.regions.items():
        if mname == fluid:
            _refuse(f"{where}: region {region!r} is made of {fluid!r}. The geometry is the solid only, and the surrounding "
                    f"fluid is not meshed; a fluid inside the solid belongs to {m3.VIBRO}", where)
        if mname in materials and "speed_of_sound" in materials[mname]:
            _refuse(f"materials.{mname}: region {region!r} is a fluid (it gives speed_of_sound); {TYPE} takes solid regions "
                    f"only. A fluid inside the solid belongs to {m3.VIBRO}", f"materials.{mname}")
    m3.check_materials(doc, plan, MATERIAL_KEYS, TYPE)
    for key in ("youngs_modulus", "poisson_ratio"):
        if key in materials[fluid]:
            _refuse(f"materials.{fluid}: the surrounding material gives {key}, a solid's property; give a fluid "
                    "(speed_of_sound, mass_density)", f"materials.{fluid}")
    for key in m3.FLUID_KEYS:
        if key not in materials[fluid]:
            _refuse(f"materials.{fluid}.{key}: {fluid} gives no {key.replace('_', ' ')}; {TYPE} needs it for the "
                    "surrounding fluid", f"materials.{fluid}.{key}", "E-PROPERTY-MISSING")


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = _entry(doc)
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    if "element_size" not in (doc.si.get("mesh") or {}):
        _refuse(f'mesh.element_size: required by {TYPE} (for example "0.1 m")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    _check_media(doc, plan, path, p)
    held = []
    if p.get("supports") or p.get("prescribed_displacement"):                      # a free body is held by its inertia
        held = m3.check_supports(plan, comp, p, path, TYPE)
    for key, need in m3._ELASTIC_BOUNDARY_KEYS[1:]:
        for boundary in p.get(key) or {}:
            m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    m3._validate_loads(p, path)
    wave = p.get("incident_plane_wave")
    if wave is not None:
        where = f"{path}.incident_plane_wave.direction"
        if not math.hypot(*m3._vector3(wave["direction"], where, "direction")) > 0:
            _refuse(f"{where}: the direction is zero; give a vector such as [0, 0, 1]", where, "E-DOMAIN")
        if wave["acoustic_pressure"] == 0:
            where = f"{path}.incident_plane_wave.acoustic_pressure"
            _refuse(f"{where}: the wave has no amplitude; give one or leave incident_plane_wave out", where, "E-DOMAIN")
    loaded = any(p.get(key) and any(np.any(np.asarray(v, dtype=float)) for v in p[key].values()) for key in m3.LOAD_KEYS)
    loaded = loaded or (p.get("body_force_density") is not None and any(p["body_force_density"]))
    if not loaded and wave is None:
        _refuse(f"{path}: nothing drives the solid: give a nonzero traction, gauge_pressure or body_force_density (each is "
                "the amplitude of an in-phase load) or an incident_plane_wave", path, "E-KEY-MISSING")
    where, f = f"{path}.frequency", m3.harmonic_frequencies(p)
    if not 1 <= len(f) <= m3.MAXIMUM_FREQUENCIES:
        _refuse(f"{where}: give 1 to {m3.MAXIMUM_FREQUENCIES} frequencies (found {len(f)})", where, "E-DOMAIN")
    if any(not (v > 0 and math.isfinite(v)) for v in f):
        _refuse(f"{where}: every frequency is finite and above 0 Hz (a static load belongs to {m3.ELASTIC})", where,
                "E-DOMAIN")
    if len(set(f)) != len(f):
        _refuse(f"{where}: each frequency once (a value is repeated)", where, "E-DOMAIN")
    for key in m3.DAMPING_KEYS:
        if p.get(key) is not None and not (p[key] >= 0 and math.isfinite(p[key])):
            _refuse(f"{path}.{key}: a damping coefficient is finite and at least 0", f"{path}.{key}", "E-DOMAIN")
    points = p.get("observation_points") or {}
    if len(points) > MAXIMUM_POINTS:
        where = f"{path}.observation_points"
        _refuse(f"{where}: give at most {MAXIMUM_POINTS:,} points (found {len(points):,})", where, "E-DOMAIN")
    for point, position in points.items():
        m3._vector3(position, f"{path}.observation_points.{point}", "position")
    _response_points.validate(p, path)
    m3.support_notes(doc, plan, comp, held + [k for key in m3.LOAD_KEYS for k in p.get(key) or {}], path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}} (list the frequencies in physics.<name>.frequency)',
                "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- the engine's inputs

def _solid_angles(corners, point):
    """The signed solid angles of the triangles ``corners`` (F, 3, 3) seen from ``point``, sr."""
    a, b, c = (corners[:, i] - point for i in range(3))
    la, lb, lc = (np.linalg.norm(v, axis=1) for v in (a, b, c))
    top = np.einsum("fi,fi->f", a, np.cross(b, c))
    bottom = (la * lb * lc + np.einsum("fi,fi->f", a, b) * lc + np.einsum("fi,fi->f", b, c) * la
              + np.einsum("fi,fi->f", c, a) * lb)
    return 2.0 * np.arctan2(top, bottom)


def observation_points(doc, mesh):
    """``(names, (M, 3) positions in m)``; a point in the solid, on its surface or in a closed cavity is refused."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    name, p = _entry(doc)
    points = {k: np.asarray(v, dtype=float) for k, v in (p.get("observation_points") or {}).items()}
    if not points:
        return [], np.zeros((0, 3))
    corners = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)]
    inverse = np.linalg.inv((corners[:, 1:] - corners[:, :1]).transpose(0, 2, 1))
    faces = np.asarray(mesh.outward_boundary_faces())
    pairs = coo_matrix((np.ones(2 * len(faces)), (faces[:, :2].ravel(), faces[:, 1:].ravel())),
                       shape=(len(mesh.nodes),) * 2)
    part = connected_components(pairs, directed=False)[1][faces[:, 0]]
    for key, point in points.items():
        local = np.einsum("tij,tj->ti", inverse, point - corners[:, 0])
        least = np.minimum(local.min(axis=1), 1.0 - local.sum(axis=1))
        where = f"physics.{name}.observation_points.{key}"
        if least.max() >= -BARYCENTRIC_TOLERANCE:
            _refuse(f"{where}: this point is in the solid or on its surface, where there is no fluid. The pressure on the "
                    "surface is acoustic_pressure at the wet nodes", where, "E-DOMAIN")
        around = np.bincount(part, _solid_angles(np.asarray(mesh.nodes)[faces], point))
        if around.max() > 2.0 * np.pi:                                 # 4 pi inside a closed surface, 0 outside
            _refuse(f"{where}: this point is in a closed cavity of the solid; the cavity is a vacuum here", where, "E-DOMAIN")
    return list(points), np.array(list(points.values()))


def _prepared(doc, mesh, route, built):
    """``(the solver's mesh, its quadratic space or None, the engine's keyword arguments, supports, point names, points,
    {response point: node})``; the size, the supports, the loads and the points are checked here."""
    name, p = _entry(doc)
    quadratic = None
    if p["element_order"] == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        m3.check_size(mesh, m3.MAXIMUM_FACTORED_UNKNOWNS_P2, quadratic)
    else:
        m3.check_size(mesh, m3._modes_bound())
    f = m3.harmonic_frequencies(p)
    wet = len(np.unique(mesh.outward_boundary_faces()))
    values = len(f) * (3 * int((quadratic or mesh).num_nodes) + wet)
    if values > MAXIMUM_VALUES:
        where = f"physics.{name}.frequency"
        _refuse(f"{where}: {len(f)} frequencies on this mesh hold {values:,} complex values in the displacement and pressure "
                f"arrays, above {MAXIMUM_VALUES:,}; give fewer frequencies or a coarser mesh", where, "E-DOMAIN")
    fixed, supports, axes = m3.displacement_inputs(doc, mesh, built, quadratic)
    traction, load_mesh = m3._load_inputs(doc, mesh, built, axes)
    names, points = observation_points(doc, mesh)
    watched = _response_points.nodes(doc, mesh if quadratic is None else quadratic,
                                     ". For the sound at a place in the fluid, use observation_points")
    space = load_mesh if quadratic is None else QuadraticMesh3D(load_mesh)
    if quadratic is not None and not np.array_equal(space.nodes, quadratic.nodes):
        raise RuntimeError("the ten-node space of the loads differs from that of the supports")
    materials, table = doc.si["materials"], t3._region_materials(doc, mesh)
    fluid = materials[p["surrounding_material"]]
    body = p.get("body_force_density")
    kwargs = {"frequency": np.array(f, dtype=float),
              **{key: {r: float(materials[m][key]) for r, m in table.items()} for key in MATERIAL_KEYS},
              "fluid_mass_density": float(fluid["mass_density"]), "speed_of_sound": float(fluid["speed_of_sound"]),
              "prescribed_displacement": fixed or None, "traction": traction or None,
              "body_force_density": None if body is None else [float(v) for v in body],
              **{key: None if p.get(key) is None else float(p[key]) for key in m3.DAMPING_KEYS},
              "fluid_loading": bool(p["fluid_loading"])}
    return space, quadratic, kwargs, supports, names, points, watched


def _incident(p):
    from galerkin.acoustics3d_boundary import PlaneWave
    wave = p.get("incident_plane_wave")
    return None if wave is None else PlaneWave(direction=tuple(float(v) for v in wave["direction"]),
                                               acoustic_pressure=float(wave["acoustic_pressure"]))


# ----------------------------------------------------------------------------- running

def _warn(doc, name, code, where, text) -> None:
    """Append a warning found by the solve; ``accept`` of the value at ``where`` or of the entry acknowledges it."""
    from physmat.units import Diagnostic
    from .diagnostics import acknowledge
    accepts = getattr(getattr(doc, "_resolution", None), "accepts", None) or {}
    reason = {**(accepts.get(f"physics.{name}") or {}), **(accepts.get(where) or {})}.get(code)
    found = Diagnostic(code, where, text)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def report(doc, caught) -> None:
    """The warnings ``caught`` of the engine as diagnostics of ``doc``, each text once, in the engine's words. A warning
    that is not the engine's own (another category) is raised again."""
    name = _entry(doc)[0]
    seen = set()
    for w in caught:
        if w.category is not UserWarning:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
            continue
        text = str(w.message)
        code, key = next(((code, key) for words, code, key in WARNINGS if words in text), (UNKNOWN_WARNING, ""))
        where = "mesh.element_size" if key is None else f"physics.{name}.{key}" if key else f"physics.{name}"
        if (code, text) not in seen:
            seen.add((code, text))
            _warn(doc, name, code, where, text)


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_vibroacoustic_exterior3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.vibroacoustic_exterior3d`` document on an existing mesh (``build_thermal3d_mesh``'s result, or
    its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_vibroacoustic_exterior3d", TYPE)
    return _solve(doc, mesh, route, built, 0.0, verbose)


def check_vibroacoustic_exterior3d(document, mesh) -> None:
    """Refuse a ``mechanics.vibroacoustic_exterior3d`` document on a mesh as ``run`` refuses it before the solve: the size
    bounds, the supports, the loads and the observation points. The memory of the fluid's matrices is checked by the engine
    at the start of the solve."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_vibroacoustic_exterior3d", TYPE)
    _prepared(doc, mesh, route, built)


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.vibroacoustics3d_exterior import solve_vibroacoustic_exterior_3d
    name, p = _entry(doc)
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    space, quadratic, kwargs, supports, names, points, watched = _prepared(doc, mesh, route, built)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            response = solve_vibroacoustic_exterior_3d(space, incident=_incident(p), **kwargs)
            pressure = np.array([part.acoustic_pressure_at(points) for part in response.exterior]) if names else None
        except MemoryError as exc:
            text = str(exc).split(";")[0].replace("over memory_limit =", "over the limit of")
            _refuse(f"mesh.element_size: {text}; give a larger element_size, or lower the highest frequency (it sets the "
                    "number of directions of the far field)", "mesh.element_size", "E-MESH-COUNT")
        except ValueError as exc:
            _engine_refusal(path, exc, [str(w.message) for w in caught if w.category is UserWarning])
    report(doc, caught)
    if not all(np.isfinite(np.asarray(a)).all() for a in (response.displacement, response.acoustic_pressure,
                                                           response.radiated_power)):
        _refuse(f"{path}: the solve is not finite; check the materials, the loads and the frequencies", path, "E-DOMAIN")
    result = VibroacousticExterior3DRunResult(doc, mesh, response, route, supports,
                                              {"mesh": t_mesh, "solve": time.perf_counter() - t0}, quadratic, names, points,
                                              pressure, watched)
    printed = [doc.summary(), *result.report()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def _engine_refusal(path, exc, said=()):
    """The engine's refusal at its key, with the warnings ``said`` before it: a refused run keeps no diagnostics."""
    text = "; also: ".join([str(exc), *dict.fromkeys(said)])
    where = f"{path}.frequency"
    if "did not converge" in text or "singular" in text:
        _refuse(f"{where}: {text}", where, "E-DOMAIN")
    if "surface" in text or "bodies" in text or "a body lies inside" in text:
        _refuse(f"geometry: the surface that the fluid touches is refused: {text}", "geometry")
    if "nonfinite" in text or "not finite" in text:
        _refuse(f"{path}: the solve is not finite; check the materials, the loads and the frequencies", path, "E-DOMAIN")
    raise DocumentError(f"{path}: the solve failed: {text}", path=path, code="E-CONTRACT") from exc


# ----------------------------------------------------------------------------- the result

class VibroacousticExterior3DRunResult:
    """The result of a ``mechanics.vibroacoustic_exterior3d`` run: the mesh, the engine's
    ``VibroacousticExterior3DResult`` as ``response`` (its names are attributes here too) and the pressure at the
    observation points, (F, M) complex Pa, or None."""

    result_format = RESULT_FORMAT
    save = m3._SolidResult.save

    def __init__(self, doc, mesh, response, route, supports, timings, quadratic=None, point_names=(), points=None,
                 point_pressure=None, response_nodes=None):
        self.doc, self.mesh, self.response, self.route = doc, mesh, response, route
        self.supports, self.timings, self.quadratic = supports, timings, quadratic
        self.point_names, self.points, self.observation_point_pressure = list(point_names), points, point_pressure
        self.response_nodes = dict(response_nodes or {})           # {response point: node}
        self.field_layout = FIELD_LAYOUTS[1 if quadratic is None else 2]
        self.log = []

    def __getattr__(self, name):
        response = self.__dict__.get("response")
        if response is None or name.startswith("_"):
            raise AttributeError(name)
        return getattr(response, name)

    @property
    def extra_files(self) -> tuple:
        """The names of the files beside the standard ones, as ``simcase run`` lists them."""
        return tuple(self.point_files())

    def point_files(self) -> dict:
        """``{file name: bytes}``: ``response_points.csv`` when the document names response points."""
        if not self.response_nodes:
            return {}
        return {_response_points.FILE_NAME: _response_points.harmonic_csv(
            self.response_nodes, self.response.frequency, np.asarray(self.response.displacement))}

    @property
    def maximum_displacement_amplitude(self) -> np.ndarray:
        """m, per frequency: the largest |u| over the nodes, |u| = sqrt(sum_i |u_i|^2)."""
        return np.sqrt((np.abs(self.response.displacement) ** 2).sum(axis=2)).max(axis=1)

    @property
    def maximum_pressure_amplitude(self) -> np.ndarray:
        """Pa, per frequency: the largest |p| over the wet nodes."""
        return np.abs(self.response.acoustic_pressure).max(axis=1)

    @property
    def sound_power_level(self) -> np.ndarray:
        """dB re 1 pW, per frequency; NaN where the net radiated power is not positive (a wave feeds the solid)."""
        power = np.asarray(self.response.radiated_power, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(power > 0, 10.0 * np.log10(np.where(power > 0, power, 1.0) / REFERENCE_POWER), np.nan)

    def report(self) -> list:
        lines = []
        for f, u, p, w, level in zip(self.response.frequency, self.maximum_displacement_amplitude,
                                     self.maximum_pressure_amplitude, self.response.radiated_power, self.sound_power_level):
            said = "no level: the net power is not positive" if math.isnan(level) else f"{level:.4g} dB re 1 pW"
            lines.append(f"{f:.12g} Hz: max |u| {u:.6g} m, max |p| on the surface {p:.6g} Pa, radiated power {w:.6g} W "
                         f"({said})")
        return lines

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        r, space = self.response, self.quadratic or self.mesh
        out = {"node_coordinates": np.asarray(space.nodes, dtype=float),
               "tetrahedra": np.asarray(space.tets, dtype=np.int64),
               "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "wet_node_ids": np.asarray(r.wet_nodes, dtype=np.int64),
               "wet_triangles": np.asarray(r.wet_nodes, dtype=np.int64)[np.asarray(r.surface.triangles)],
               **{key: np.asarray(getattr(r, key)) for key in (
                   "frequency", "displacement", "acoustic_pressure", "input_power", "dissipated_power", "radiated_power",
                   "relative_residual", "iteration_count")},
               "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
               "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}
        if self.point_names:
            out["observation_point_coordinates"] = np.asarray(self.points, dtype=float)
            out["observation_point_pressure"] = np.asarray(self.observation_point_pressure)
        return out

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc, r = self.doc, self.response
        name, p = _entry(doc)
        table_of = {**FIELDS, **POINT_FIELDS}
        maps = results_common.field_maps({k: {"quantity": table_of[k][0], "location": table_of[k][1], "shape": list(a.shape),
                                              "components": table_of[k][2]} for k, a in self.arrays().items()})
        del maps["field_time_axes"]
        table, vol = t3._region_materials(doc, self.mesh), self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
                  **maps,
                  "time_convention": results_common.TIME_CONVENTION,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {g: {"material": table[g], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, g in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(doc.si["materials"]),
                  "surrounding_material": p["surrounding_material"],
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "wet_nodes": len(r.wet_nodes), "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"},
                  "element_order": int(p["element_order"]), "fluid_loading": bool(p["fluid_loading"]),
                  **m3.supports_echo(p)}
        for key in (*LOADS, "incident_plane_wave"):
            if p.get(key) is not None:
                result[key] = copy.deepcopy(p[key])
        for key in m3.DAMPING_KEYS:
            result[key] = vo(0.0 if p.get(key) is None else float(p[key]), key)
        size = np.sqrt((np.abs(r.displacement) ** 2).sum(axis=2))
        level = self.sound_power_level
        result["frequencies"] = [
            {"index": j + 1, "frequency": vo(float(f), "frequency"),
             "maximum_displacement_amplitude": vo(float(size[j].max()), "displacement"),
             "maximum_displacement_node": int(size[j].argmax()),
             "maximum_surface_pressure_amplitude": vo(float(self.maximum_pressure_amplitude[j]), "acoustic_pressure"),
             **{key: vo(float(getattr(r, key)[j]), key) for key in ("input_power", "dissipated_power", "radiated_power")},
             "sound_power_level": vo(float(level[j]), "sound_power_level"),
             "power_balance": float(r.power_balance[j]), "dissipation_correction": float(r.dissipation_correction[j]),
             "iteration_count": int(r.iteration_count[j]), "relative_residual": float(r.relative_residual[j]),
             **({"observation_points": {point: results_common.complex_value(self.observation_point_pressure[j, m],
                                                                            "acoustic_pressure")
                                        for m, point in enumerate(self.point_names)}} if self.point_names else {})}
            for j, f in enumerate(r.frequency)]
        result["maximum_relative_residual"] = float(np.max(r.relative_residual))
        if self.response_nodes:
            result["response_points"] = {point: _response_points.harmonic_summary(
                doc, (self.quadratic or self.mesh).nodes, point, node, r.displacement) for point, node in self.response_nodes.items()}
        results_common.dumps_summary(result)
        return result


def summary(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = _entry(doc)
    comp, f = doc.component, m3.harmonic_frequencies(p)
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    drives = [key for key in (*LOADS, "incident_plane_wave") if p.get(key)]
    damping = ", ".join(f"{key} {_authored(doc, f'physics.{name}.{key}')}" for key in m3.DAMPING_KEYS
                        if p.get(key) is not None) or "no damping"
    held = m3.supports_words(p) if p.get("supports") or p.get("prescribed_displacement") else "no support (a free body)"
    fluid = "both ways" if p["fluid_loading"] else "one way: the radiated sound does not act on the solid"
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: the vibration of a solid 3d component in an unbounded fluid and the sound around it at {len(f)} "
        "frequency value(s); time convention exp(-i omega t)",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {p['element_order']}",
        f"  surrounded by {p['surrounding_material']}, coupled {fluid}",
        f"  {held}; driven by {', '.join(drives)}; {damping}; {len(p.get('observation_points') or {})} observation point(s)",
        *([f"  response points {', '.join(p['response_points'])}"] if p.get("response_points") else []),
        f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUTS[p['element_order']]}"])


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=119,
    validate=validate, run=run, summary=summary, result_types=(VibroacousticExterior3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for " + TYPE,
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
