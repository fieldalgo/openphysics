# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.crack3d``: J, K_I, K_II and K_III along the front of a planar crack in a box (format 0.3).

The document gives a box of one isotropic material, one crack in it (``crack``), supports and loads on the box's
sides. The run builds the mesh (``crack_mesh3d``: elements that repeat along the crack front), solves small-strain
elasticity on ten-node tetrahedra and evaluates ``galerkin.fracture3d.crack_front_integrals``.

- ``crack.shape`` "elliptical": centre ``position`` and ``semi_axes``. A centre inside the box is an embedded crack, one
  on a side a surface crack. On an edge it is one of these cut by a symmetry plane, so one of the two sides needs a
  roller.
- ``crack.shape`` "through": from ``mouth_face`` inwards by ``length``, across the whole width.
- Motions the supports leave free are held at corners of the box when the loads balance along them.
- ``published_comparison``: K_I of Newman and Raju's equation for a surface crack in tension, only for a document
  within the equation's range; otherwise the reason why there is none.
- ``results.crack_growth``: the fatigue life of the crack, from solves at more crack lengths (``crack_life``).

See docs/packages/simcase/mechanics_crack3d.md.
"""

from __future__ import annotations

import time
import warnings

import numpy as np
from physmat.kernels import told_apart

from . import crack_life, crack_mesh3d
from . import em_axisymmetric as common
from . import mechanics3d as m3
from . import results_common
from .diagnostics import DocumentError
from .engine_warnings import CODES
from .registry import PhysicsKind, register

TYPE = "mechanics.crack3d"
KIND_NAME = "crack3d"
RESULT_FORMAT = "mechanics.crack3d-result-v1"
FIELD_LAYOUT = "crack3d-p2-node-tet-front-v1"
MATERIAL_KEYS = ("youngs_modulus", "poisson_ratio")
SHAPES = ("elliptical", "through")
SIDES = ("x0", "x1", "y0", "y1", "z0", "z1")
LOADS = ("traction", "gauge_pressure")
#: the outer radius of the default tubes: at most these parts of the smaller semi-axis (or the length), of the front's
#: smallest radius of curvature, and of the distance to the nearest side the front does not end on
TUBE = {"size": 0.6, "curvature": 0.85, "side": 0.9}
#: the largest count of displacement unknowns the solve may factor when the iteration does not converge. A plate of
#: 139,125 took 4.5 GB and 3.5 minutes on one thread; mechanics3d's bound is set on a compact cube, which costs more but
#: converges by iteration here
MAXIMUM_FACTORED_UNKNOWNS = 140_000
#: the largest count of displacement unknowns the run takes. Above ``MAXIMUM_FACTORED_UNKNOWNS`` only the iteration
#: solves; in a compact box it solved 350,000 in 13 minutes (1.4 GB) and failed on 760,000 after 25
MAXIMUM_UNKNOWNS = 360_000
#: a lower bound of the nodes of the quadratic mesh for each vertex of the linear one (6.4 to 7.5 were counted)
NODES_PER_VERTEX = 6
#: K of the two default tubes may differ by this part of the largest |K| before the run warns
TUBE_AGREEMENT = 5e-3
#: the engine's warnings of a front, diagnostics at ``physics.<n>.crack`` with the codes of ``engine_warnings``
OF_A_FRONT = ("CrackClosureWarning", "CrackCurvatureWarning", "CrackEndWarning")
TUBES = "W-CRACK-TUBES"
#: the default tubes tried, as parts of the first, where elements reach the front's centre of curvature
SMALLER_TUBES = (1.0, 0.88, 0.76, 0.66, 0.6)
#: a pair of face vertices whose opening is below minus this part of the largest relative displacement of the pairs overlaps
FACE_OVERLAP = 0.02
OVERLAP = "W-CRACK-FACES-OVERLAP"
#: loads are balanced along a free motion within this part of the largest nodal force sum
BALANCED = 1e-9
#: the condition of each end of the front: the code of the array ``front_end_condition``
END_CONDITIONS = ("not_an_end", "symmetry_plane", "free_surface", "loaded_face", "unevenly_held_face")
_MODES = ("opening", "sliding", "tearing")
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "displacement": ("displacement", "nodes", ["x", "y", "z"]),
    "stress": m3.FIELDS["stress"],
    "von_mises_stress": m3.FIELDS["von_mises_stress"],
    "applied_force": m3.FIELDS["applied_force"],
    "reaction_force": m3.FIELDS["reaction_force"],
    "residual_force": m3.FIELDS["residual_force"],
    "prescribed_node_ids": m3.FIELDS["prescribed_node_ids"],
    "prescribed_components": m3.FIELDS["prescribed_components"],
    "front_node_ids": (None, "front_vertices", None),
    "front_position": ("front_position", "front_vertices", ["x", "y", "z"]),
    "front_arc_length": ("front_arc_length", "front_vertices", None),
    "front_end_condition": (None, "front_vertices", None),
    "integration_annulus_radii": ("integration_annulus_radii", "integration_tubes", ["inner", "outer"]),
    "j_integral": ("j_integral", "integration_tubes_front_vertices", None),
    **{f"{m}_stress_intensity_factor": (f"{m}_stress_intensity_factor", "integration_tubes_front_vertices", None)
       for m in _MODES},
    "energy_release_rate": ("energy_release_rate", "integration_tubes_front_vertices", None),
    **{key: (quantity, location, None) for key, (quantity, location) in crack_life.FIELDS.items()},
}
_ON_FRONT = ("j_integral", *(f"{m}_stress_intensity_factor" for m in _MODES), "energy_release_rate")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity=None, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity or key.rsplit(".", 1)[-1],
                "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           obj("crack", required=True),
           {"pattern": f"{p}.crack.shape", "kind": "enum", "values": list(SHAPES), "required": True},
           {"pattern": f"{p}.crack.normal", "kind": "enum", "values": ["x", "y", "z"], "required": True},
           q("crack.position", "position", ("SL", "TA")),
           obj("crack.semi_axes"), q("crack.semi_axes.*", "length"),
           {"pattern": f"{p}.crack.mouth_face", "kind": "enum", "values": list(SIDES)},
           q("crack.mouth_position", "position", ("SL", "TA")),
           q("crack.length", "length"),
           q("crack.integration_annulus_radii", "integration_annulus_radii", ("TA",)),
           obj("supports"),
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           refused("body_force_density", f"{TYPE} takes no body force: the J-integral needs a body without one"),
           refused("prescribed_displacement", f"{TYPE} takes supports: {{side: \"fixed\" | \"roller\"}} and loads as "
                   "traction or gauge_pressure"),
           refused("element_order", f"{TYPE} always solves on ten-node (second-order) tetrahedra"),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                   "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("crack.pressure", f"{TYPE} takes no load on the crack faces"),
           refused("crack.gauge_pressure", f"{TYPE} takes no load on the crack faces")]
    out += [refused(key, f"{TYPE} takes it from materials.<m>") for key in MATERIAL_KEYS + crack_life.MATERIAL_KEYS]
    out += [refused(key, f"{TYPE} is isothermal; it takes no heat") for key in (
        "stress_free_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
        "heat_source_density")]
    reason = "structural default of mechanics documents"
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {TYPE: list(MATERIAL_KEYS + crack_life.MATERIAL_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": reason},
            {"pattern": "results.save_fields", "kind": "override", "default": True, "default_reason": reason},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": reason + " (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one static solve"}]
    return tuple(out)


def _refuse_03(tree):
    """A document of this kind has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- the box and the crack

def _box(doc):
    d = doc.si["geometry"]["components"][doc.component.name]["domain"]
    return np.array([float(d[a + "min"]) for a in "xyz"]), np.array([float(d[a + "max"]) for a in "xyz"])


def _point(value, path):
    if len(value) != 3:
        _refuse(f"{path}: give the position [x, y, z]", path, "E-VALUE-FORM")
    out = np.array([float(v) for v in value])
    if not np.isfinite(out).all():
        _refuse(f"{path}: every coordinate is finite", path, "E-DOMAIN")
    return out


def _length(value, path):
    if not (np.isfinite(float(value)) and float(value) > 0):
        _refuse(f"{path}: must be above 0", path, "E-DOMAIN")
    return float(value)


def _need(crack, where, keys, others, shape):
    for key in keys:
        if key not in crack:
            _refuse(f"{where}.{key}: a crack of shape {shape!r} needs {key}", f"{where}.{key}", "E-KEY-MISSING")
    for key in others:
        if key in crack:
            _refuse(f"{where}.{key}: a crack of shape {shape!r} takes {', '.join(keys)}, not {key}", f"{where}.{key}")


def box_crack(doc):
    """``(crack_mesh3d.BoxCrack, the sides the crack opens into)`` of a document, checked against its box."""
    _name, p, path = common.entry(doc)
    crack, where = p["crack"], f"{path}.crack"
    low, high = _box(doc)
    axis, near = "xyz".index(crack["normal"]), crack_mesh3d.ON_SIDE * float((high - low).max())
    plane = [a for a in range(3) if a != axis]
    keys = ("position", "semi_axes"), ("mouth_face", "mouth_position", "length")

    def on_plane(centre, at):
        if not low[axis] + near < centre[axis] < high[axis] - near:
            told = told_apart(centre[axis], low[axis], high[axis], spec=".9g")
            _refuse(f"{at}: the crack plane {'xyz'[axis]} = {told[0]} m must lie inside the box "
                    f"({told[1]} to {told[2]} m); half a body with the crack plane as its symmetry plane "
                    "is not taken", at, "E-DOMAIN")

    if crack["shape"] == "elliptical":
        _need(crack, where, *keys, "elliptical")
        centre = _point(crack["position"], f"{where}.position")
        wanted = {"xyz"[a] for a in plane}
        if set(crack["semi_axes"]) != wanted:
            _refuse(f"{where}.semi_axes: give the lengths along {' and '.join(sorted(wanted))}, the axes of the crack "
                    "plane", f"{where}.semi_axes", "E-KEY-MISSING")
        axes = {a: _length(crack["semi_axes"]["xyz"[a]], f"{where}.semi_axes.{'xyz'[a]}") for a in plane}
        on_plane(centre, f"{where}.position")
        mouths = []
        for a in plane:
            for side, room in (("0", centre[a] - low[a]), ("1", high[a] - centre[a])):
                name = "xyz"[a] + side
                if abs(room) <= near:
                    mouths.append(name)
                    centre[a] = low[a] if side == "0" else high[a]
                elif room < 0:
                    _refuse(f"{where}.position: the centre lies outside the box, beyond {name}", f"{where}.position",
                            "E-DOMAIN")
                elif room <= axes[a] * (1 + 1e-9):
                    _refuse(f"{where}.semi_axes.{'xyz'[a]}: the crack reaches {name}, {room:.9g} m from its centre; "
                            "only a side the centre lies on may cut the crack", f"{where}.semi_axes.{'xyz'[a]}",
                            "E-DOMAIN")
        rollers = [m for m in mouths if (p.get("supports") or {}).get(m) == "roller"]
        if len(mouths) == 2 and not rollers:
            _refuse(f"{where}.position: the centre lies on the edge of {mouths[0]} and {mouths[1]}. A corner crack is "
                    "not taken; half or a quarter of a crack needs a roller on the side that is its symmetry plane",
                    f"{where}.position")
        return crack_mesh3d.BoxCrack(tuple(low), tuple(high), axis, tuple(centre), tuple(axes.items())), mouths
    _need(crack, where, *reversed(keys), "through")
    face = crack["mouth_face"]
    grow, side = "xyz".index(face[0]), face[1]
    if grow == axis:
        _refuse(f"{where}.mouth_face: {face} is parallel to the crack plane (normal {crack['normal']})",
                f"{where}.mouth_face")
    mouth = _point(crack["mouth_position"], f"{where}.mouth_position")
    value = low[grow] if side == "0" else high[grow]
    if abs(mouth[grow] - value) > near:
        _refuse(f"{where}.mouth_position: must lie on {face} ({face[0]} = {value:.9g} m)", f"{where}.mouth_position",
                "E-DOMAIN")
    on_plane(mouth, f"{where}.mouth_position")
    length = _length(crack["length"], f"{where}.length")
    if length >= (high - low)[grow] * (1 - 1e-9):
        _refuse(f"{where}.length: the crack cuts the box ({(high - low)[grow]:.9g} m) in two", f"{where}.length",
                "E-DOMAIN")
    direction, across = (1 if side == "0" else -1), 3 - axis - grow
    centre = mouth.copy()
    centre[grow] = value + direction * length
    centre[across] = (low[across] + high[across]) / 2
    box = crack_mesh3d.BoxCrack(tuple(low), tuple(high), axis, tuple(centre), across=across, direction=direction)
    return box, [face]


def _halves(p, mouths):
    """The sides through the crack that are its symmetry planes: rollers."""
    return [m for m in mouths if (p.get("supports") or {}).get(m) == "roller"]


def _outer_radius(crack):
    """The outer radius of the default tubes (``TUBE``)."""
    low, high, centre = (np.array(v) for v in (crack.lower, crack.upper, crack.centre))
    sides = [centre[crack.axis] - low[crack.axis], high[crack.axis] - centre[crack.axis]]
    if crack.across is None:
        axes = dict(crack.semi_axes)
        small, large = min(axes.values()), max(axes.values())
        sides += [r - axes[a] for a in axes for r in (centre[a] - low[a], high[a] - centre[a]) if r > axes[a]]
        return min(TUBE["size"] * small, TUBE["curvature"] * small ** 2 / large, TUBE["side"] * min(sides))
    grow = 3 - crack.axis - crack.across
    behind, ahead = centre[grow] - low[grow], high[grow] - centre[grow]
    behind, ahead = (behind, ahead) if crack.direction > 0 else (ahead, behind)
    return min(TUBE["size"] * behind, TUBE["side"] * min(*sides, ahead))


def largest_element_size(crack):
    """The largest element size at the front whose first layer, sqrt(2) h or a little more, stays inside the default
    tubes."""
    return _outer_radius(crack) / 2 / np.sqrt(2)


# ----------------------------------------------------------------------------- validation

def validate_crack3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {TYPE}: the size at the crack front (for example "0.5 mm")',
                "mesh.element_size", "E-KEY-MISSING")
    for key in doc.data.get("mesh") or {}:
        if key != "element_size":
            _refuse(f"mesh.{key}: {TYPE} takes only element_size, the size at the crack front", f"mesh.{key}",
                    "E-KEY-UNKNOWN")
    comp, at = doc.component, f"geometry.components.{doc.component.name}"
    if comp.features:
        _refuse(f"{at}.features: {TYPE} takes a plain box: the domain with a background material and no features",
                f"{at}.features")
    material = (comp.background or {}).get("material")
    if material is None:
        _refuse(f"{at}.background.material: {TYPE} fills the domain with the background material; name one",
                f"{at}.background.material", "E-KEY-MISSING")
    if material not in doc.si["materials"]:
        _refuse(f"materials.{material}: the background names material {material!r}, which materials does not give",
                f"materials.{material}", "E-MATERIAL-UNKNOWN")
    record = doc.si["materials"][material]
    for key in MATERIAL_KEYS:
        if key not in record:
            _refuse(f"materials.{material}.{key}: {TYPE} needs {key}; the material is isotropic",
                    f"materials.{material}.{key}", "E-PROPERTY-MISSING")
    if not float(record["youngs_modulus"]) > 0:
        _refuse("youngs_modulus: expected a positive modulus", f"materials.{material}.youngs_modulus", "E-DOMAIN")
    if not -1 < float(record["poisson_ratio"]) < 0.5:
        _refuse("poisson_ratio: must lie in (-1, 0.5)", f"materials.{material}.poisson_ratio", "E-DOMAIN")
    for key in ("supports", *LOADS):
        for side in p.get(key) or {}:
            if side not in SIDES:
                _refuse(f"{path}.{key}.{side}: expected one of {list(SIDES)}", f"{path}.{key}.{side}",
                        "E-SELECTION-UNKNOWN")
    for side, vector in (p.get("traction") or {}).items():
        m3._vector3(vector, f"{path}.traction.{side}", "traction")
        if side in (p.get("gauge_pressure") or {}):
            _refuse(f"{path}.gauge_pressure.{side}: {side!r} also has a traction; give that side one entry",
                    f"{path}.gauge_pressure.{side}")
    loads = loads_by_side(p)
    if not any(np.any(t != 0) for t in loads.values()):
        _refuse(f"{path}.traction: give at least one nonzero traction or gauge_pressure", f"{path}.traction",
                "E-KEY-MISSING")
    for side, kind in (p.get("supports") or {}).items():
        held = (0, 1, 2) if kind == "fixed" else ("xyz".index(side[0]),)
        for c in held:
            if side in loads and loads[side][c] != 0:
                key = "traction" if side in (p.get("traction") or {}) else "gauge_pressure"
                _refuse(f"{path}.{key}.{side}: loads the {'xyz'[c]} component, which the support {side!r} holds",
                        f"{path}.{key}.{side}")
    crack, mouths = box_crack(doc)
    if crack.across is None:
        for side in (m for m in mouths if m not in _halves(p, mouths)):
            if side in loads and np.any(loads[side] != 0):
                key = "traction" if side in (p.get("traction") or {}) else "gauge_pressure"
                _refuse(f"{path}.{key}.{side}: the surface crack opens into {side!r}, and a load on that side reaches "
                        "the ends of its front, where K cannot be evaluated then. Load other sides",
                        f"{path}.{key}.{side}")
    radii = p["crack"].get("integration_annulus_radii")
    if radii is not None:
        r = np.asarray(radii, dtype=float)
        if r.ndim != 2 or r.shape[1] != 2 or not len(r) or not np.isfinite(r).all() or not np.all(r[:, 0] < r[:, 1]) \
                or not np.all(r > 0):
            _refuse(f"{path}.crack.integration_annulus_radii: give pairs [inner, outer] of positive lengths, inner "
                    "below outer", f"{path}.crack.integration_annulus_radii", "E-DOMAIN")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; plots=true is not supported", "results.plots")
    crack_life.validate(doc, mouths, _halves(p, mouths))


def loads_by_side(p) -> dict:
    """{side: traction (3,) Pa}: the tractions, and each gauge pressure as its traction on the side."""
    out = {side: np.array([float(v) for v in t]) for side, t in (p.get("traction") or {}).items()}
    for side, pressure in (p.get("gauge_pressure") or {}).items():
        t = np.zeros(3)
        t["xyz".index(side[0])] = float(pressure) if side[1] == "0" else -float(pressure)
        out[side] = t
    return out


# ----------------------------------------------------------------------------- mesh and solver input

def build_mesh(doc):
    """``(galerkin.QuadraticMesh3D, front vertices)`` of a validated document."""
    from galerkin import QuadraticMesh3D
    crack, _mouths = box_crack(doc)
    h, outer = float(doc.si["mesh"]["element_size"]), _outer_radius(crack)
    given = doc.si["physics"][common.entry(doc)[0]]["crack"].get("integration_annulus_radii")
    inner = outer / 2 if given is None else float(np.min(np.asarray(given, dtype=float)[:, 0]))
    # the first layer of the elements of size h reaches sqrt(2) h, or a little more
    if h > inner / np.sqrt(2):
        _refuse(f"mesh.element_size: {h:.6g} m is too coarse for this crack: the integration tubes start "
                f"{inner:.6g} m from the front, and the first layer of elements must stay inside. Give at most "
                f"{0.98 * inner / np.sqrt(2):.3g} m", "mesh.element_size", "E-DOMAIN")
    def check(count, about=""):
        if count > MAXIMUM_UNKNOWNS:
            _refuse(f"mesh.element_size: {about}{count:,} displacement unknowns; the limit is {MAXIMUM_UNKNOWNS:,}, about the "
                    "largest model the iterative solve was seen to finish. Use a larger mesh.element_size, symmetry "
                    "planes or a smaller box", "mesh.element_size", "E-MESH-COUNT")
    # ten-node tetrahedra from these prisms have more than NODES_PER_VERTEX nodes a vertex; a mesh far too large for the
    # memory is refused before it is made
    vertices = crack_mesh3d.vertex_count(crack, h, MAXIMUM_UNKNOWNS)
    check(3 * NODES_PER_VERTEX * vertices, "more than ")
    mesh, front = crack_mesh3d.box_crack_mesh(crack, h)
    quadratic = QuadraticMesh3D.from_mesh(mesh)
    check(3 * int(quadratic.num_nodes))
    return quadratic, front


def _on_side(quadratic, side):
    """Every vertex and edge midpoint of a side."""
    on = np.zeros(quadratic.linear_mesh.num_nodes, dtype=bool)
    on[np.unique(quadratic.linear_mesh.tagged_faces[side])] = True
    return np.concatenate([np.flatnonzero(on), len(on) + np.flatnonzero(on[quadratic.edges].all(axis=1))])


def held_components(doc, quadratic):
    """``({(node, component): 0.0}, the pairs that only hold the body's free motions)``. The motions the supports
    leave free are held at the box's corners; the loads must balance along them."""
    _name, p, path = common.entry(doc)
    fixed = {}
    for side, kind in (p.get("supports") or {}).items():
        for c in (0, 1, 2) if kind == "fixed" else ("xyz".index(side[0]),):
            fixed.update({(int(n), c): 0.0 for n in _on_side(quadratic, side)})
    nodes, (low, high) = quadratic.linear_mesh.nodes, _box(doc)
    centre, scale = (low + high) / 2, float((high - low).max())
    rows = np.zeros((0, 6))
    if fixed:
        pairs = np.array(list(fixed))
        rows = m3._modes((quadratic.nodes[pairs[:, 0]] - centre) / scale, pairs[:, 1])
    basis = np.linalg.svd(rows, full_matrices=True) if len(rows) else (None, np.zeros(0), np.eye(6))
    rank = int(np.sum(basis[1] > m3.RIGID_RANK_TOLERANCE * max(basis[1].max(initial=0.0), 1.0)))
    free = basis[2][rank:]
    if not len(free):
        return fixed, []
    force, size = np.zeros(6), 0.0
    for side, t in loads_by_side(p).items():
        a, value = "xyz".index(side[0]), (low if side[1] == "0" else high)["xyz".index(side[0])]
        area, middle = np.prod(np.delete(high - low, a)), centre.copy()
        middle[a] = value
        for c in range(3):
            force += t[c] * area * m3._modes(((middle - centre) / scale)[None], np.array([c]))[0]
            size = max(size, abs(t[c]) * area)
    if np.abs(free @ force).max() > BALANCED * size:
        _refuse(f"{path}.supports: the supports leave the box free to move or turn in {len(free)} independent way(s), "
                "and the loads push it that way. Add a support, or balance the loads", f"{path}.supports")
    corners = [int(np.argmin(np.abs(nodes - np.where([i & 1, i & 2, i & 4], high, low)).sum(axis=1))) for i in range(8)]
    points = [(n, c) for n in corners for c in range(3) if (n, c) not in fixed]
    left, extra = free, []
    while len(left):                                      # the pair that stops the most of what is still free
        stops = np.array([left @ m3._modes((nodes[[n]] - centre) / scale, np.array([c]))[0] for n, c in points])
        best = int(np.argmax(np.linalg.norm(stops, axis=1)))
        extra.append(points[best])
        left = np.linalg.svd(stops[best][None], full_matrices=True)[2][1:] @ left
    fixed.update({pair: 0.0 for pair in extra})
    return fixed, extra


def tubes(doc):
    """(R, 2) m: the document's ``integration_annulus_radii``, or two default tubes."""
    given = common.entry(doc)[1]["crack"].get("integration_annulus_radii")
    if given is not None:
        return np.asarray(given, dtype=float)
    outer = _outer_radius(box_crack(doc)[0])
    return np.array([[outer / 2, outer], [outer / 2, 0.75 * outer]])


# ----------------------------------------------------------------------------- a published equation

def newman_raju(a, c, t, b, phi):
    """K_I / (sigma sqrt(m)) of a semi-elliptical surface crack in a plate under tension, a <= c: Newman and Raju, NASA
    TM-83200 (1981), equations (2a), (10), (11) and (16)-(21). ``phi`` is the parametric angle, 0 at the surface."""
    r, d = a / c, a / t
    m1, m2 = 1.13 - 0.09 * r, -0.54 + 0.89 / (0.2 + r)
    m3_ = 0.5 - 1 / (0.65 + r) + 14 * (1 - r) ** 24
    g = 1 + (0.1 + 0.35 * d ** 2) * (1 - np.sin(phi)) ** 2
    angle = (r ** 2 * np.cos(phi) ** 2 + np.sin(phi) ** 2) ** 0.25
    width = np.sqrt(1 / np.cos(np.pi * c / (2 * b) * np.sqrt(d)))
    return (m1 + m2 * d ** 2 + m3_ * d ** 4) * g * angle * width * np.sqrt(np.pi * a / (1 + 1.464 * r ** 1.65))


#: a / t from which Newman and Raju's equation for bending is told to read low, for a / c of 0.2 to 0.6 and away from the surface (their table I, NASA TP-1578)
DEEP_IN_BENDING = 0.6


def published_comparison(doc):
    """``({a, c, t, b, tension, depth axis, surface axis}, None)`` when the document is a case of Newman and Raju's
    equation, else ``(None, why not)``."""
    _name, p, _path = common.entry(doc)
    crack, mouths = box_crack(doc)
    if crack.across is not None:
        return None, "no equation is built in for a crack across the whole width"
    supports, halved = p.get("supports") or {}, _halves(p, mouths)
    surface = [m for m in mouths if m not in halved]
    if len(surface) != 1:
        return None, "no equation is built in for an embedded crack in a box"
    low, high, centre = (np.array(v) for v in (crack.lower, crack.upper, crack.centre))
    depth = "xyz".index(surface[0][0])
    along = 3 - crack.axis - depth
    axes = dict(crack.semi_axes)
    a, c, t = axes[depth], axes[along], (high - low)[depth]
    arms = [centre[along] - low[along], high[along] - centre[along]]
    b = max(arms)
    names = ["xyz"[along] + s for s in "01"]
    if set(supports) - set(halved):
        return None, "the equation is for a plate held by nothing but its symmetry plane; other supports are given"
    if not halved and abs(arms[0] - arms[1]) > 1e-9 * b:
        return None, "the equation needs the crack in the middle of the plate's width"
    ends = ["xyz"[crack.axis] + s for s in "01"]
    loads = {side: t_ for side, t_ in loads_by_side(p).items() if np.any(t_ != 0)}
    pull = np.zeros(3)
    pull[crack.axis] = loads.get(ends[1], np.zeros(3))[crack.axis]
    if (set(loads) != set(ends) or not np.array_equal(loads[ends[1]], pull)
            or not np.array_equal(loads[ends[0]], -pull) or not pull[crack.axis] > 0):
        deep = (". For bending the authors have another equation (NASA TP-1578), which is not built in: in a crack this deep, with a/c of 0.2 to 0.6, "
                "it gives a K_I away from the surface that is up to 6.5 % of the largest one below their own finite-element results" if a / t >= DEEP_IN_BENDING else "")
        return None, f"the equation needs equal tension on {ends[0]} and {ends[1]} and no other load{deep}"
    if min(centre[crack.axis] - low[crack.axis], high[crack.axis] - centre[crack.axis]) < b * (1 - 1e-9):
        return None, (f"the equation is for a long plate; here {ends[0]} or {ends[1]} is nearer to the crack than half "
                      f"the plate's width ({names[0]} to {names[1]})")
    if a > c * (1 + 1e-9):
        return None, "only the equation for cracks no deeper than half their surface length (a <= c) is built in"
    if not c / b < 0.5:
        return None, f"the equation needs c/b < 0.5 (half surface length over half width); here it is {c / b:.4g}"
    if not a / c > 0.2:
        return None, (f"the equation is built in for a/c > 0.2 only (depth over half surface length); here it "
                      f"is {a / c:.4g}")
    return {"a": a, "c": c, "t": t, "b": b, "tension": float(pull[crack.axis]), "depth": depth, "along": along}, None


# ----------------------------------------------------------------------------- the run

def run_crack3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    start = time.perf_counter()
    quadratic, front = build_mesh(doc)
    longer = crack_life.prepare(doc)
    return _solve(doc, quadratic, time.perf_counter() - start, verbose, longer)


def solver_arguments(doc, quadratic):
    """``(keyword arguments of solve_elasticity_3d, those of crack_front_integrals, the pairs held at corners)``."""
    _name, p, _path = common.entry(doc)
    record = doc.si["materials"][doc.component.background["material"]]
    material = {key: float(record[key]) for key in MATERIAL_KEYS}
    fixed, extra = held_components(doc, quadratic)
    traction = {side: tuple(t.tolist()) for side, t in loads_by_side(p).items()}
    small = 3 * quadratic.num_nodes <= MAXIMUM_FACTORED_UNKNOWNS
    return (dict(prescribed_displacement=fixed, traction=traction, direct_fallback=small, **material),
            # the elements repeat along the front, so single vertices do not scatter and an average would only blur K
            dict(crack_faces=("crack_upper", "crack_lower"), integration_annulus_radii=tubes(doc),
                 front_averaging_length=0.0, traction=traction, body_force_density=(0.0, 0.0, 0.0), **material), extra)


def _solve(doc, quadratic, mesh_seconds, verbose, longer=()):
    """The run on a mesh; ``longer`` are the documents and meshes ``crack_life.prepare`` made."""
    from physmat.units import Diagnostic
    result = _solved(doc, quadratic, mesh_seconds)
    where, told = f"{common.entry(doc)[2]}.crack", []
    for code, text in result.coded:
        doc.diagnostics.append(Diagnostic(code, where, text))

    def solve(document, mesh):
        other = _solved(document, mesh, 0.0)
        told.append([(code, text) for code, text in other.coded if code != "W-CRACK-END"])
        return other
    result.growth = crack_life.grow(doc, result, longer, solve)
    for code in dict.fromkeys(code for size in told for code, _text in size):          # one of each code, with its first text
        texts = [[text for c, text in size if c == code] for size in told]
        text = (f"at {sum(map(bool, texts))} of the {len(told)} other crack sizes solved for the growth: "
                f"{next(t[0] for t in texts if t)}")
        result.warnings.append(text)
        doc.diagnostics.append(Diagnostic(code, where, text))
    if result.growth is not None:
        result.timings["solve"] += result.growth.seconds
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def _solved(doc, quadratic, mesh_seconds):
    from galerkin.elasticity3d import iteration_time_limit, solve_elasticity_3d
    name, _p, path = common.entry(doc)
    start = time.perf_counter()
    solve, integrals, extra = solver_arguments(doc, quadratic)
    # the small elements at the front keep the diagonal iteration from converging, or make it slower than the factor of dense fronts:
    # where the system may be factored, it is
    at_once = iteration_time_limit(duration=0.0 if solve["direct_fallback"] else None)
    try:
        with at_once:
            solid = solve_elasticity_3d(quadratic, **solve)
    except ValueError as exc:
        if "direct_fallback is off" in str(exc):
            count = 3 * int(quadratic.num_nodes)
            raise DocumentError(
                f"mesh.element_size: {count:,} displacement unknowns are above {MAXIMUM_FACTORED_UNKNOWNS:,}, "
                "where the elastic system is solved by iteration alone, and the iteration did not solve this model. "
                "Use a larger mesh.element_size, symmetry planes or a smaller box; thin boxes make the iteration slow",
                path="mesh.element_size", code="E-MESH-COUNT") from exc
        raise DocumentError(f"{path}: the elastic solve failed: {exc}", path=path, code="E-CONTRACT") from exc
    if not (np.isfinite(solid.displacement).all() and np.isfinite(solid.stress).all()):
        _refuse(f"{path}: the elastic solve is not finite; check youngs_modulus and the loads", path, "E-DOMAIN")
    m3._check_solved(name, solid, solve["prescribed_displacement"], m3._load_scale(quadratic.linear_mesh, solid))
    try:
        front, caught = _front(doc, solid, quadratic, integrals)
        beside = None if len(integrals["integration_annulus_radii"]) > 1 else _second_tube(solid, quadratic, integrals)
    except ValueError as exc:
        at = f"{path}.crack.integration_annulus_radii"
        raise DocumentError(f"{at}: {exc}", path=at, code="E-CONTRACT") from exc
    coded = [(CODES[w.category.__name__], str(w.message)) for w in caught if w.category.__name__ in OF_A_FRONT]
    for w in caught:
        if w.category.__name__ not in OF_A_FRONT:             # for engine_warnings.collecting, which stands around the run
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    if not any(code == OVERLAP for code, _text in coded):
        behind = overlap_behind_the_front(quadratic, solid.displacement)
        coded += [(OVERLAP, behind)] if behind else []
    return Crack3DRunResult(doc, quadratic, solid, front, solve, extra, coded, beside,
                            {"mesh": mesh_seconds, "solve": time.perf_counter() - start})


def _apart(k):
    """The largest difference of K (3, R, P) between the tubes, over the largest |K|."""
    largest = float(np.nanmax(np.abs(k)))
    return float(np.nanmax(np.ptp(k, axis=1))) / largest if largest > 0 else 0.0


def _front(doc, solid, quadratic, integrals):
    """``(crack_front_integrals, its warnings)`` with the document's tubes or the default ones; where elements around these reach the
    front's centre of curvature and the K of the two differ, with the largest smaller ones that keep clear of it."""
    from galerkin.fracture3d import CrackCurvatureWarning, crack_front_integrals
    _name, p, _path = common.entry(doc)
    radii, layer = integrals["integration_annulus_radii"], 0.0
    outer = float(radii[0][1])
    for part in SMALLER_TUBES:
        inner = max(part * outer / 2, 1.0001 * layer)
        if part * outer < 1.2 * inner:
            break
        if part < 1:
            radii = np.array([[inner, part * outer], [inner, (inner + part * outer) / 2]])
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            front = crack_front_integrals(solid, quadratic, **{**integrals, "integration_annulus_radii": radii})
        near = any(issubclass(w.category, CrackCurvatureWarning) for w in caught)
        if p["crack"].get("integration_annulus_radii") is not None or not near:
            return front, caught
        if part == 1 and _apart(np.array([getattr(front, f"{m}_stress_intensity_factor") for m in _MODES])) <= TUBE_AGREEMENT:
            return front, [w for w in caught if not issubclass(w.category, CrackCurvatureWarning)]
        layer = float(front.front_element_size.max())
    size = float(f"{0.6 * outer / 2 / np.sqrt(2):.2g}")
    _refuse(f"mesh.element_size: too coarse for the ends of this flat crack: the elements around the integration tubes reach the "
            f"front's centre of curvature, where K cannot be evaluated. Give at most about {size:g} m", "mesh.element_size", "E-DOMAIN")


def overlap_behind_the_front(quadratic, displacement):
    """What is said of crack faces that pass through each other away from the front, or None: the opening of a pair of
    face vertices is below -``FACE_OVERLAP`` of the largest relative displacement of the pairs."""
    mesh = quadratic.linear_mesh
    upper, lower = (np.unique(mesh.tagged_faces[f"crack_{side}"]) for side in ("upper", "lower"))
    upper, lower = np.setdiff1d(upper, lower), np.setdiff1d(lower, upper)          # without the front, which they share
    upper, lower = (ids[np.lexsort(mesh.nodes[ids].T)] for ids in (upper, lower))  # the pairs lie at the same places
    if not len(upper) or not np.array_equal(mesh.nodes[upper], mesh.nodes[lower]):
        raise AssertionError("the vertices of the two crack faces do not pair")
    apart = np.asarray(displacement, dtype=float)[upper] - np.asarray(displacement, dtype=float)[lower]
    axis = int(np.argmin(np.ptp(mesh.nodes[upper], axis=0)))
    worst = int(np.argmin(apart[:, axis]))
    if not apart[worst, axis] < -FACE_OVERLAP * np.linalg.norm(apart, axis=1).max():
        return None
    at = ", ".join(f"{v:.3g}" for v in mesh.nodes[upper[worst]])
    return (f"the crack faces overlap by up to {-apart[worst, axis]:.3g} m at ({at}) m, although K_I is not negative at the "
            "front: contact between them is not modelled")


def _second_tube(solid, quadratic, integrals):
    """(3, P) K_I, K_II and K_III of a thinner tube, to compare a document's only pair of radii with; None when the mesh
    has no room for it."""
    from galerkin.fracture3d import crack_front_integrals
    inner, outer = integrals["integration_annulus_radii"][0]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            front = crack_front_integrals(solid, quadratic, **{
                **integrals, "integration_annulus_radii": np.array([[inner, (inner + outer) / 2]])})
    except ValueError:
        return None
    return np.array([getattr(front, f"{m}_stress_intensity_factor")[0] for m in _MODES])


class Crack3DRunResult:
    """The result of a ``mechanics.crack3d`` run: ``mesh`` (``galerkin.QuadraticMesh3D``, metres), ``solid``
    (``Elasticity3DResult``) and ``front`` (``CrackFrontResult``, values at single vertices). An end of the front at a
    free surface has no K: its values are nan. ``growth`` is the ``crack_life.CrackGrowth`` a document with
    ``results.crack_growth`` asks for, else None; everything else is of the document's own crack length."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT
    unbounded_arrays = _ON_FRONT
    save = m3._SolidResult.save
    growth = None

    def __init__(self, doc, mesh, solid, front, solver_arguments_, held_at_corners, coded, second_tube, timings):
        self.doc, self.mesh, self.solid, self.front = doc, mesh, solid, front
        self.solver_arguments, self.held_at_corners, self.timings = solver_arguments_, held_at_corners, timings
        self.second_tube = second_tube
        self.von_mises_stress = m3.von_mises(solid.stress)
        #: (code, text) of what becomes a diagnostic of the document; ``warnings`` holds every text
        self.coded = [*coded, *((TUBES, text) for text in self._tube_warnings())]
        self.warnings = [*(text for code, text in self.coded if code != "W-CRACK-END"), *self._ends_without_k()]
        self.log = []

    @property
    def front_end_condition(self):
        """(P,) codes into ``END_CONDITIONS``. An end is judged by the largest tube."""
        f = self.front
        code = np.where(f.front_end, END_CONDITIONS.index("free_surface"), 0)
        code[f.on_symmetry_plane] = END_CONDITIONS.index("symmetry_plane")
        code[f.end_loaded.any(axis=0)] = END_CONDITIONS.index("loaded_face")
        code[f.end_held_unevenly.any(axis=0)] = END_CONDITIONS.index("unevenly_held_face")
        return code.astype(np.int64)

    def _tube_warnings(self):
        k = np.array([getattr(self.front, f"{m}_stress_intensity_factor") for m in _MODES])
        out = []
        given = ""
        if k.shape[1] == 1 and self.second_tube is None:
            out.append("the only pair of integration_annulus_radii could not be compared with a second tube; give two "
                       "pairs, or leave the key out")
        elif k.shape[1] == 1:
            k, given = np.stack([k[:, 0], self.second_tube], axis=1), " (the given one and one of half its thickness)"
        if k.shape[1] > 1:
            apart = _apart(k)
            if apart > TUBE_AGREEMENT:
                out.append(f"K differs by {100 * apart:.2g} % between the integration tubes{given} (more than "
                           f"{100 * TUBE_AGREEMENT:g} %); refine mesh.element_size")
        return out

    def _ends_without_k(self):
        condition, out = self.front_end_condition, []
        words = {"free_surface": "on a free surface, where the singularity is not the square-root one and K has no "
                                 "meaning", "loaded_face": "on a loaded face", "unevenly_held_face":
                 "on a face held at a displacement that varies"}
        for code, text in words.items():
            count = int(np.sum(condition == END_CONDITIONS.index(code)))
            if count:
                out.append(f"no K at {count} end(s) of the crack front {text}; the largest K leaves them out")
        return out

    def arrays(self) -> dict:
        f, s = self.front, self.solid
        held = sorted(self.solver_arguments["prescribed_displacement"])
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "displacement": np.asarray(s.displacement, dtype=float),
                "stress": np.asarray(s.stress, dtype=float),
                "von_mises_stress": np.asarray(self.von_mises_stress, dtype=float),
                "applied_force": np.asarray(s.applied_force, dtype=float),
                "reaction_force": np.asarray(s.reaction_force, dtype=float),
                "residual_force": np.asarray(s.residual_force, dtype=float),
                "prescribed_node_ids": np.array([n for n, _ in held], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in held], dtype=np.int64),
                "front_node_ids": np.asarray(f.front_nodes, dtype=np.int64),
                "front_position": np.asarray(f.position, dtype=float),
                "front_arc_length": np.asarray(f.arc_length, dtype=float),
                "front_end_condition": self.front_end_condition,
                "integration_annulus_radii": np.asarray(f.integration_annulus_radii, dtype=float),
                **{key: np.asarray(getattr(f, key), dtype=float) for key in _ON_FRONT},
                **(self.growth.arrays() if self.growth is not None else {})}

    def largest(self, key):
        """(value, front vertex) of the largest ``|key|`` on the front, first tube; ends without K are left out."""
        values = np.asarray(getattr(self.front, key))[0]
        i = int(np.nanargmax(np.abs(values)))
        return float(values[i]), i

    def comparison(self):
        """The summary's ``published_comparison``."""
        case, why = published_comparison(self.doc)
        if case is None:
            return {"available": False, "reason": why}
        x = self.front.position - np.array(box_crack(self.doc)[0].centre)
        phi = np.arctan2(np.abs(x[:, case["depth"]]) / case["a"], np.abs(x[:, case["along"]]) / case["c"])
        k = case["tension"] * newman_raju(*(case[key] for key in ("a", "c", "t", "b")), phi)
        ours = self.front.opening_stress_intensity_factor[0]
        deep = phi >= np.pi / 8 * (1 - 1e-9)
        return {"available": True,
                "source": "Newman and Raju, NASA TM-83200 (1981), tension; the authors state agreement within about "
                          "5 % of their finite-element results, except near the free surface",
                "opening_stress_intensity_factor": results_common.tagged_array(k, "opening_stress_intensity_factor"),
                "largest_relative_difference": float(np.nanmax(np.abs(ours / k - 1)[deep])),
                "judged_where": "parametric angle from pi/8 to pi/2 (0 at the free surface)"}

    def result_lines(self) -> list:
        f = self.front
        out = [f"mesh: {self.mesh.num_nodes} nodes, {self.mesh.num_tets} ten-node tetrahedra; crack front: "
               f"{len(f.front_nodes)} vertices, {float(self._front_length()):.6g} m"]
        for m, name in zip(_MODES, ("K_I", "K_II", "K_III")):
            value, i = self.largest(f"{m}_stress_intensity_factor")
            at = ", ".join(f"{v:.6g}" for v in f.position[i])
            out.append(f"{name}: largest {value:.6g} N/m^(3/2) at ({at}) m")
        comparison = self.comparison()
        out.append(f"published equation (Newman and Raju): K_I within "
                   f"{100 * comparison['largest_relative_difference']:.2g} %" if comparison["available"]
                   else f"no published equation to compare with: {comparison['reason']}")
        if self.growth is not None:
            out += self.growth.lines()
        return out + [f"warning: {text}" for text in self._ends_without_k()]          # the others are diagnostics

    def _front_length(self):
        f = self.front
        closed = not f.front_end.any()
        return f.arc_length[-1] + (np.linalg.norm(f.position[-1] - f.position[0]) if closed else 0.0)

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, f = self.doc, self.front
        name, p, _path = common.entry(doc)
        arrays = self.arrays()
        maps = results_common.field_maps({k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1],
                                              "shape": list(a.shape), "components": FIELDS[k][2]}
                                          for k, a in arrays.items()})
        del maps["field_time_axes"]
        crack, mouths = box_crack(doc)
        halves = _halves(p, mouths)
        condition = arrays["front_end_condition"]
        s = self.solid
        total = np.asarray(s.applied_force).sum(axis=0) + np.asarray(s.reaction_force).sum(axis=0)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                        "boundary_tags": sorted(self.mesh.linear_mesh.tagged_faces)},
               "study": {"type": "single"},
               "supports": dict(p.get("supports") or {}),
               "components_held_at_corners": len(self.held_at_corners),
               "traction": {side: ta(t, "traction") for side, t in (p.get("traction") or {}).items()},
               "gauge_pressure": {side: vo(v, "gauge_pressure") for side, v in (p.get("gauge_pressure") or {}).items()},
               "crack": {"shape": p["crack"]["shape"], "normal": p["crack"]["normal"],
                         "opens_into": [m for m in mouths if m not in halves], "halved_by_symmetry_plane": halves,
                         "front_vertices": len(f.front_nodes), "front_length": vo(self._front_length(), "length"),
                         "front_is_closed": not bool(f.front_end.any())},
               "front_end_conditions": {str(i): text for i, text in enumerate(END_CONDITIONS)},
               "front_ends": [{"front_vertex": int(i), "condition": END_CONDITIONS[condition[i]],
                               "position": ta(f.position[i], "position")} for i in np.flatnonzero(f.front_end)],
               "integration_annulus_radii": [ta(r, "integration_annulus_radii") for r in f.integration_annulus_radii]}
        for key in _ON_FRONT:
            value, i = self.largest(key)
            out[f"largest_{key}"] = {**vo(value, key), "front_vertex": i, "position": ta(f.position[i], "position")}
        out["front_vertices_without_values"] = int(np.isnan(f.j_integral[0]).sum())
        out["crack_faces_overlap"] = any(code == OVERLAP for code, _text in self.coded)
        out["published_comparison"] = self.comparison()
        out["maximum_displacement"] = vo(float(np.linalg.norm(s.displacement, axis=1).max()), "maximum_displacement")
        out["force_imbalance"] = ta(total, "force_imbalance")
        if self.growth is not None:
            out["crack_growth"] = self.growth.summary()
        out["warnings"] = list(self.warnings)
        results_common.dumps_summary(out)
        return out


def summary_crack3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, path = common.entry(doc)
    crack, mouths = p["crack"], box_crack(doc)[1]
    where = f"{path}.crack"
    if crack["shape"] == "elliptical":
        axes = ", ".join(f"{a} {_authored(doc, f'{where}.semi_axes.{a}')}" for a in crack["semi_axes"])
        text = f"elliptical at {_authored(doc, where + '.position')}, semi-axes {axes}"
    else:
        text = f"across the whole width, {_authored(doc, where + '.length')} deep from {crack['mouth_face']}"
    loads = {side: [float(v) for v in t] for side, t in loads_by_side(p).items()}
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: stress intensity factors along a crack front, in a box",
        f"  component {doc.component.name}: element_size {_authored(doc, 'mesh.element_size')} at the crack front",
        f"  crack normal to {crack['normal']}: {text}; opens into "
        f"{[m for m in mouths if m not in _halves(p, mouths)] or 'no side'}, halved by {_halves(p, mouths) or 'none'}",
        f"  supports {dict(p.get('supports') or {})}; tractions {loads} Pa",
        *crack_life.summary_lines(doc),
        f"  result: {RESULT_FORMAT}"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=85,
    validate=validate_crack3d, run=run_crack3d, summary=summary_crack3d,
    result_types=(Crack3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.crack3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
