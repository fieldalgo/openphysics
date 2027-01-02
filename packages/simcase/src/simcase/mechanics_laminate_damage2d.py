# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.laminate_damage2d`` (experimental): a flat laminate pulled in its plane until it breaks (headless).

One version 1 ``2d`` component, its background material a laminate, meshed by the region route and solved by
``galerkin.laminate_crack_band.solve_crack_band_shell`` with bending held. One side is a grip that moves; the result
is its force along the path, the first damage and the damage at the end.

The engine's strengths were 16 to 29 % above tests for coupons with 6 and 10 mm holes; every result with damage says so.
See docs/packages/simcase/mechanics_laminate_damage2d.md.
"""
from __future__ import annotations

import copy
import time
import warnings

import numpy as np

from . import em_axisymmetric as common
from . import mechanics3d as m3
from . import _edge_stress_check, mechanics_laminate, mechanics_shell, results_common
from .registry import PhysicsKind, register
from .schema import Document

KIND_NAME = "laminate_damage2d"
DAMAGE = "mechanics.laminate_damage2d"
RESULT_FORMAT = DAMAGE + "-result-v1"
FIELD_LAYOUT = "laminate-damage2d-cell-plies-v1"
CRITERIA = ("hashin_rotem", "maximum_stress")
#: criteria of the other laminate documents, refused with the reason
REFUSED_CRITERIA = tuple(c for c in mechanics_laminate.CRITERIA if c not in CRITERIA)
ENERGIES = ("fiber_tension_fracture_energy", "fiber_compression_fracture_energy", "matrix_tension_fracture_energy",
            "matrix_compression_fracture_energy", "shear_fracture_energy")
#: the engine's order of the modes of ``size_ratio`` and ``largest_facet_extent``; an event's number is its place here
MODES = ("fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear")
OPTIONS = {"load_factor_window": 0.0, "end_load_ratio": 0.5, "step_limit": 10000}
MAXIMUM_TRIANGLES = 60_000
#: a smaller tooth_count is refused; below the engine's RELIABLE_TOOTH_COUNT a run warns W-TOOTH-COUNT
FEWEST_TEETH = 10
#: a ply with more cracks side by side than this gets W-CRACKS-SIDE-BY-SIDE
MOST_PARALLEL_CRACKS = 1.5
#: the tag of every edge of the mesh, for the components that would bend it (no boundary can have this name)
EVERY = "every edge"
#: what the engine gave against the coupon tests of NASA 20070035071
MEASURED = ("Compare the force with this record before you use it: for [90/0/+-45]3s IM7/8552 coupons the engine with 10 teeth "
            "was 5 to 10 % above the tests with a 2 mm hole, 16 to 29 % above with a 6 mm hole and 27 to 28 % above with a 10 mm "
            "hole. More teeth make it worse: 18 % above with 80 teeth and the 2 mm hole, about 20 % in the end. "
            "It has not been compared with tests of any other laminate")
FORCE_SIGN = ("force: along the displacement of the moving side, positive when the grip pulls that way; it contains the "
              "force of the held temperature change")
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y"]),
    "triangles": (None, "triangle_connectivity", None, None),
    "load_factor": ("load_factor", "load_steps", None, None),
    "displacement": ("displacement", "load_steps", "load_factor", None),
    "force": ("force", "load_steps", "load_factor", None),
    "external_work": ("external_work", "load_steps", "load_factor", None),
    "strain_energy": ("strain_energy", "load_steps", "load_factor", None),
    "dissipated_energy": ("dissipated_energy", "load_steps", "load_factor", None),
    "released_energy": ("released_energy", "load_steps", "load_factor", None),
    "fiber_damage": ("fiber_damage", "triangles", None, None),
    "matrix_damage": ("matrix_damage", "triangles", None, None),
    "event_step": (None, "events", None, None), "event_triangle": (None, "events", None, None),
    "event_ply": (None, "events", None, None), "event_mode": (None, "events", None, None)}


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + DAMAGE + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def leaf(key, kind, **extra):
        return {"pattern": f"{p}.{key}", "kind": kind, **extra}

    def refused(key, message):
        return leaf(key, "refused", code="E-CONTRACT", message=message)

    out = [leaf("type", "enum", values=[DAMAGE], required=True),
           q("material_axis", "material_axis", ("SL",), required=True),
           leaf("failure", "structural", forms=["OBJECT"], required=True),
           leaf("failure.criterion", "enum", values=[*CRITERIA, *REFUSED_CRITERIA], required=True),
           q("tooth_count", "tooth_count", ("BC",), required=True),
           leaf("oversized_facets", "enum", values=["refuse", "lower_strength"], default="refuse",
                default_reason="a triangle too large for the fracture energies is refused"),
           q("load_factor_window", "load_factor_window", ("BD",), default=OPTIONS["load_factor_window"],
             default_reason="only triangles at the same load factor are damaged together"),
           q("end_load_ratio", "end_load_ratio", ("BD",), default=OPTIONS["end_load_ratio"],
             default_reason="the path ends when the load stays below half of its maximum"),
           q("step_limit", "load_step_count", ("BC",), default=OPTIONS["step_limit"],
             default_reason="the engine's limit of steps"),
           leaf("prescribed_displacement", "structural", forms=["OBJECT"], required=True),
           q("prescribed_displacement.*", "prescribed_displacement", ("SL", "TA", "CO"), components=["x", "y"]),
           leaf("held", "structural", forms=["OBJECT"]), leaf("held.*", "structural", forms=["LIST", "OBJECT"]),
           q("held.*.x", "prescribed_displacement"), q("held.*.y", "prescribed_displacement"),
           leaf("held.*[]", "enum", values=["x", "y"]),
           leaf("symmetry", "structural", forms=["LIST"]), leaf("symmetry[]", "string"),
           q("temperature_change", "temperature_change")]
    for key in ("traction", "gauge_pressure", "point_forces", "body_force_density"):
        out.append(refused(key, f"{DAMAGE} is loaded by the displacement of one side (prescribed_displacement)"))
    for key in ("layers", "laminate"):
        out.append(refused(key, f"{DAMAGE} takes its laminate as the background material of the component"))
    out.append(refused("temperature_gradient", f"{DAMAGE} does not bend; give a uniform temperature_change"))
    out.append(refused("plane", f"{DAMAGE} is a laminate in its plane; it takes no plane"))
    default = "structural default of mechanics documents"
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {DAMAGE: ["youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": default},
            {"pattern": "results.save_fields", "kind": "override", "default": True, "default_reason": default},
            {"pattern": "results.plots", "kind": "override", "default": False, "default_reason": default+" (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one load path"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{DAMAGE} takes a version 1 geometry block with exactly one component, of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", f"{DAMAGE} takes a 2d component")
    if comp.get("depth") is not None:
        return (f"geometry.components.{cname}.depth", "the plies give the thickness; set depth to null")
    return None


# ----------------------------------------------------------------------------- the laminate

def _laminate_name(doc):
    from .thermal_regions import handoff_03
    return handoff_03(doc).background.get("material")


def written_plies(doc):
    """``[(path, ply)]`` as written, bottom to top, the symmetry written out."""
    return mechanics_laminate.stack(doc, {"laminate": _laminate_name(doc)}, "materials")


def _axis_angle(p):
    x, y = (float(v) for v in p["material_axis"])
    return float(np.arctan2(y, x))


def solved_plies(plies):
    """``([(path, ply)], [index of the summed ply of every written one])``: plies of one material and angle as one.

    Without bending they have the same strain, so they fail together."""
    out, place, index = [], {}, []
    for where, ply in plies:
        turn = float(ply.get("rotation", 0.0)) % np.pi
        key = (ply["material"], round(turn / 1e-9) % round(np.pi / 1e-9))
        if key not in place:
            place[key] = len(out)
            out.append((where, dict(ply)))
        else:
            record = out[place[key]][1]
            record["thickness"] = float(record["thickness"]) + float(ply["thickness"])
        index.append(place[key])
    return out, index


def _energies(doc, plies):
    from galerkin.laminate_crack_band import PlyFractureEnergy
    out = []
    for _, ply in plies:
        name = ply["material"]
        given = doc.si["materials"][name].get("fracture_energy")
        if given is None:
            _refuse(f"{DAMAGE} needs the fracture energies of {name!r}, the material of a ply",
                    f"materials.{name}.fracture_energy", "E-PROPERTY-MISSING")
        for key in ENERGIES:
            if key not in given:
                _refuse(f"{DAMAGE} needs {key} of {name!r}", f"materials.{name}.fracture_energy.{key}",
                        "E-PROPERTY-MISSING")
            if not float(given[key]) > 0:
                _refuse(f"{key}: must be > 0", f"materials.{name}.fracture_energy.{key}", "E-DOMAIN")
        out.append(PlyFractureEnergy(**{key: float(given[key]) for key in ENERGIES}))
    return out


def engine_material(doc):
    """The engine's ``layers``, ``strengths``, ``fracture_energies`` and ``criterion`` of the summed plies."""
    _name, p, _path = common.entry(doc)
    plies, _index = solved_plies(written_plies(doc))
    criterion = p["failure"]["criterion"]
    return {"layers": [mechanics_shell._ply(doc, where, ply) for where, ply in plies],
            "strengths": mechanics_laminate.strengths(doc, plies, criterion),
            "fracture_energies": _energies(doc, plies), "criterion": criterion}


def _same_angle(a, b):
    d = (a - b) % np.pi
    return min(d, np.pi - d) < 1e-9


def _mirrored(plies, axis):
    """Whether the stack is its own mirror image across a side along x or y, total thicknesses compared."""
    summed, _ = solved_plies(plies)
    entries = [(ply["material"], axis + float(ply.get("rotation", 0.0)), float(ply["thickness"])) for _, ply in summed]
    return all(abs(sum(t for m, a, t in entries if m == material and _same_angle(a, -angle)) - thickness)
               <= 1e-9 * thickness for material, angle, thickness in entries)


# ----------------------------------------------------------------------------- validation

def _number(p, key, path, low, high):
    if key in p and not low <= float(p[key]) < high:
        _refuse(f"{key}: must lie in [{low:g}, {high:g})", f"{path}.{key}", "E-DOMAIN")


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{DAMAGE} reads format 0.3 only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    _name, p, path = common.entry(doc)
    if not doc.is_version_1:
        _refuse(f"geometry: {DAMAGE} takes a version 1 geometry block with one 2d component", "geometry")
    where = f"geometry.components.{doc.component.name}"
    region_mesh_settings_03(doc, f"a {DAMAGE} document")
    h = handoff_03(doc)
    laminate = h.background.get("material")
    if laminate is None:
        _refuse(f"{DAMAGE} needs a laminate as background material; a hole is a feature with material null",
                f"{where}.background.material", "E-KEY-MISSING")
    others = [r for r in h.regions() if r["material"] not in (None, laminate)]
    if others:
        _refuse(f"{DAMAGE} takes one laminate for the whole component; region {others[0]['name']!r} has another "
                "material", f"{where}.features")
    dropped = dropped_features(h)
    if dropped:
        _refuse(" ".join(dropped) + f" A {DAMAGE} document refuses a feature that contributes nothing.",
                f"{where}.features")
    mesh_controls_03(doc, h)
    materials = doc.si.get("materials") or {}
    if laminate not in materials:
        _refuse(f"material {laminate!r} is not in materials", f"{where}.background.material", "E-MATERIAL-UNKNOWN")
    if "laminate" not in materials[laminate]:
        _refuse(f"material {laminate!r} is a ply material, not a laminate; to use one ply, make a laminate of it",
                f"{where}.background.material")
    plies = written_plies(doc)
    mechanics_laminate.check_materials(doc, plies)
    axis = p["material_axis"]
    if len(axis) != 2 or not np.hypot(*(float(v) for v in axis)) > 0:
        _refuse("material_axis: give the direction [x, y] of the fibre angle zero", f"{path}.material_axis",
                "E-DOMAIN")
    for low, high in zip(plies, plies[::-1]):
        a, b = low[1], high[1]
        if a["material"] != b["material"] or abs(float(a["thickness"]) - float(b["thickness"])) > 1e-9 * float(
                a["thickness"]) or not _same_angle(float(a.get("rotation", 0.0)), float(b.get("rotation", 0.0))):
            _refuse("the stack is not symmetric about its middle: it would bend when it is pulled, and this document "
                    "holds it flat", f"materials.{laminate}.laminate.plies")
    if p["failure"]["criterion"] not in CRITERIA:
        _refuse(f"{DAMAGE} takes the criteria {' and '.join(CRITERIA)}: a fracture energy needs a failure mode that one "
                f"stress drives, and {p['failure']['criterion']} mixes stresses in a mode or names none", f"{path}.failure.criterion")
    if int(p["tooth_count"]) < FEWEST_TEETH:
        _refuse(f"tooth_count: at least {FEWEST_TEETH}, and 28 for a largest force: against 80 teeth the largest force of a coupon "
                "with a hole was 42 % too low with 2 teeth, 15 % with 5 and 8 % with 7", f"{path}.tooth_count", "E-DOMAIN")
    _number(p, "load_factor_window", path, 0, 1)
    _number(p, "end_load_ratio", path, 0, 1)
    if int(p.get("step_limit", 1)) < 1:
        _refuse("step_limit: at least 1", f"{path}.step_limit", "E-DOMAIN")
    mechanics_shell._check_expansion(doc, p, plies)
    engine_material(doc)
    _check_sides(doc, p, path, h, plies)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {DAMAGE} takes {{"type": "single"}}; the path follows from the damage', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {DAMAGE} is headless; set results.plots to false", "results.plots")


def _check_sides(doc, p, path, h, plies):
    allowed, axis = common.boundary_choices(h)
    interior, owner = common.interior_selections(h), {}

    def claim(name, key, at):
        common.check_boundary_name(name, at, allowed, axis, what=key, interior=interior)
        if name in owner:
            _refuse(f"{at}: {name!r} is also in {owner[name]}; give each side one condition", at)
        owner[name] = key

    moving = p["prescribed_displacement"]
    if not moving:
        _refuse("prescribed_displacement: name the side that moves", f"{path}.prescribed_displacement", "E-KEY-MISSING")
    for i, (side, vector) in enumerate(moving.items()):
        at = f"{path}.prescribed_displacement.{side}"
        if i:
            _refuse(f"{at}: exactly one side moves, so that the force is that of this side; put a side that stays into "
                    "held", at)
        claim(side, "prescribed_displacement", at)
        if isinstance(vector, dict):
            if not vector or set(vector) - {"x", "y"}:
                _refuse(f'{at}: name x, y or both, such as {{"y": "0.01 mm"}}; a component that is not named stays free', at,
                        "E-KEY-MISSING")
        elif len(vector) != 2:
            _refuse(f'{at}: give the displacement [x, y] at load factor 1, or an object such as {{"y": "0.01 mm"}} that leaves '
                    "the other component free", at, "E-VALUE-FORM")
        if not np.hypot(*moving_side(p)[1]) > 0:
            _refuse(f"{at}: the displacement is zero; put a side that stays into held", at, "E-DOMAIN")
    for side, components in (p.get("held") or {}).items():
        at = f"{path}.held.{side}"
        claim(side, "held", at)
        if isinstance(components, dict):
            if not components:
                _refuse(f'{at}: name x, y or both, such as {{"x": "0 mm", "y": "0 mm"}}', at, "E-KEY-MISSING")
            for c, value in components.items():
                if float(value) != 0:
                    _refuse(f"{at}.{c}: a held side stays, so its values are 0; one side moves, in prescribed_displacement",
                            f"{at}.{c}", "E-DOMAIN")
        elif not components or len(set(components)) != len(components):
            _refuse(f'{at}: give ["x"], ["y"] or ["x", "y"]', at)
    for i, side in enumerate(p.get("symmetry") or []):
        at = f"{path}.symmetry[{i}]"
        claim(side, "symmetry", at)
        if not _mirrored(plies, _axis_angle(p)):
            _refuse(f"{at}: the laminate is not its own mirror image across {side!r}: a ply at an angle needs one of the "
                    "same material and thickness at the opposite angle. Model the whole part", at)


# ----------------------------------------------------------------------------- the mesh

def _shell_mesh(mesh):
    from galerkin.mesh import ShellMesh
    nodes, tri = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int).copy()
    a, b = nodes[tri[:, 1]] - nodes[tri[:, 0]], nodes[tri[:, 2]] - nodes[tri[:, 0]]
    turned = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0] < 0                 # normals along +z: angles run from x to y
    tri[turned] = tri[turned][:, [0, 2, 1]]
    edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
    return ShellMesh(np.column_stack([nodes, np.zeros(len(nodes))]), tri, {**mesh.boundary_edges, EVERY: edges})


def _extents(mesh, angles):
    """(triangles, plies, 2) m: extent of each triangle along the fibres and across them."""
    corners = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles, dtype=int)]
    c, s = np.cos(angles), np.sin(angles)
    along = corners[..., :1] * c + corners[..., 1:] * s                # (triangles, corners, plies)
    across = -corners[..., :1] * s + corners[..., 1:] * c
    return np.stack([np.ptp(along, axis=1), np.ptp(across, axis=1)], axis=-1)


def side_by_side(corners, triangles, turned, triangle, ply, family, teeth, plies):
    """(plies, 2): the number of cracks side by side in each ply's fibre and matrix family, 0 without damage.

    ``corners`` (triangles, 3, plies, 2) m are the coordinates along and across the fibres, ``turned`` twice the areas;
    each event is a tooth of ``teeth`` that a ``triangle`` lost. A triangle of area A and extent h across the crack holds a
    crack of length (teeth lost / teeth) A / h, spread over its extent along the crack. Added over damaged triangles that share edges this gives n(s) cracks at the place s; the value is the mean of n weighted by
    crack length. Cracks with an intact triangle between them count apart."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    low, high = corners.min(axis=1), corners.max(axis=1)              # (triangles, plies, 2)
    lost = np.zeros((len(triangles), plies, 2))
    np.add.at(lost, (triangle, ply, family), 1.0 / teeth)
    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(len(triangles)), 3)
    order = np.lexsort(edges.T)
    same = (edges[order][1:] == edges[order][:-1]).all(axis=1)
    first, second = owner[order][:-1][same], owner[order][1:][same]    # the two triangles of every inner edge
    out = np.zeros((plies, 2))
    for i, f in np.ndindex(plies, 2):
        hit = lost[:, i, f] > 0
        if not hit.any():
            continue
        both = hit[first] & hit[second]
        _, part = connected_components(coo_matrix((np.ones(both.sum()), (first[both], second[both])),
                                                  shape=(len(hit),) * 2), directed=False)
        across, along = (0, 1) if f == 0 else (1, 0)                  # a fibre crack runs across the fibres
        length = lost[hit, i, f] * 0.5 * turned[hit] / (high - low)[hit, i, across]
        a, b = low[hit, i, along], high[hit, i, along]
        density = length / (b - a)
        whole = square = 0.0
        for piece in np.unique(part[hit]):
            inside = part[hit] == piece
            place = np.concatenate([a[inside], b[inside]])
            step = np.concatenate([density[inside], -density[inside]])
            order_s = np.argsort(place, kind="stable")
            n, ds = np.cumsum(step[order_s])[:-1], np.diff(place[order_s])
            whole, square = whole + float(n @ ds), square + float(n * n @ ds)
        out[i, f] = square / whole
    return out


def _worst(doc, mesh, material):
    """``(ratio of each triangle, place of the worst (triangle, ply, mode), its extent, allowed (plies, 5))``."""
    from galerkin.laminate_crack_band import largest_facet_extent
    _name, p, _path = common.entry(doc)
    angles = _axis_angle(p) + np.array([float(ply.rotation) if hasattr(ply, "rotation") else 0.0
                                        for ply in material["layers"]])
    extent = _extents(mesh, angles)[..., [0, 0, 1, 1, 1]]
    allowed = largest_facet_extent(**material)
    ratio = extent / allowed
    at = np.unravel_index(int(np.argmax(ratio)), ratio.shape)
    return ratio.max(axis=(1, 2)), at, float(extent[at]), allowed


def _with_element_size(doc, size):
    tree = copy.deepcopy(doc.data)
    tree["mesh"]["element_size"] = f"{size * 1e3:.6g} mm"
    return Document.from_dict(tree)


def fitting_element_size(doc, ratio, count, material):
    """The largest ``mesh.element_size`` (m, two digits) tried whose mesh fits every triangle, or None if it would need
    too many triangles; each candidate is meshed and checked."""
    size = float(doc.si["mesh"]["element_size"])
    candidate = size / ratio
    for _ in range(12):
        power = 10.0 ** (np.floor(np.log10(candidate)) - 1)
        candidate = np.floor(candidate / power * (1 + 1e-12)) * power
        if count * (size / candidate) ** 2 > 2 * MAXIMUM_TRIANGLES:
            return None
        trial = _with_element_size(doc, candidate)
        mesh = common.mesh(trial)[0]
        if len(mesh.triangles) > MAXIMUM_TRIANGLES:
            return None
        if _worst(trial, mesh, material)[0].max() <= 1 + 1e-12:
            return float(candidate)
        candidate *= 0.95
    return None


def _check_mesh(doc, mesh):
    _name, p, path = common.entry(doc)
    if len(mesh.triangles) > MAXIMUM_TRIANGLES:
        _refuse(f"{len(mesh.triangles)} triangles; {DAMAGE} solves at most {MAXIMUM_TRIANGLES}", "mesh.element_size",
                "E-DOMAIN")
    nodes = np.asarray(mesh.nodes, dtype=float)
    for key in ("prescribed_displacement", "held", "symmetry"):
        for i, side in enumerate(p.get(key) or []):
            at = f"{path}.{key}[{i}]" if key == "symmetry" else f"{path}.{key}.{side}"
            if side not in mesh.boundary_edges:
                _refuse(f"{at}: no mesh edge lies on {side!r}", at, "E-SELECTION-UNKNOWN")
            if key == "symmetry" and _normal(nodes, mesh.boundary_edges[side]) is None:
                _refuse(f"{at}: {side!r} is not straight along x or y; a symmetry side is", at)
    _check_resistance(p, path, mesh, nodes)
    if p.get("oversized_facets", "refuse") == "lower_strength":
        return
    material = engine_material(doc)
    ratio, (t, ply, mode), extent, allowed = _worst(doc, mesh, material)
    if ratio.max() <= 1 + 1e-12:
        return
    plies, _index = solved_plies(written_plies(doc))
    x, y = nodes[np.asarray(mesh.triangles)[t]].mean(axis=0) * 1e3
    record = plies[ply][1]
    limits = {}
    for row, (_, each) in zip(allowed, plies):
        limits[each["material"]] = min(limits.get(each["material"], np.inf), float(row.min()))
    fits = fitting_element_size(doc, float(ratio.max()), len(mesh.triangles), material)
    advice = (f"mesh.element_size {fits * 1e3:.6g} mm fits everywhere" if fits else
              f"no mesh.element_size with at most {MAXIMUM_TRIANGLES} triangles was found that fits everywhere; refine "
              'by mesh.controls where the part breaks and set oversized_facets to "lower_strength"')
    _refuse(f"{int((ratio > 1 + 1e-12).sum())} of {len(ratio)} triangles are too large for the fracture energies. The "
            f"worst is at ({x:.4g}, {y:.4g}) mm: ply of {record['material']!r} at "
            f"{np.rad2deg(float(record.get('rotation', 0.0))):.4g} deg, {MODES[mode]}, {extent * 1e3:.3g} mm across the "
            f"crack where {allowed[ply, mode] * 1e3:.3g} mm are allowed. {advice}. Smallest limit of each ply material: "
            + ", ".join(f"{name} {v * 1e3:.3g} mm" for name, v in limits.items()), "mesh.element_size", "E-DOMAIN")


def _check_resistance(p, path, mesh, nodes):
    """Some side must hold a component in which the grip moves, and none that touches the grip may."""
    side, vector = moving_side(p)
    moved = {c for c, v in zip(("ux", "uy"), vector) if v}
    holding = [(f"{path}.held.{k}", k, {"u" + c for c in v}) for k, v in (p.get("held") or {}).items()]
    holding += [(f"{path}.symmetry[{i}]", k, {_normal(nodes, mesh.boundary_edges[k])})
                for i, k in enumerate(p.get("symmetry") or [])]
    if not any(moved & held for _at, _k, held in holding):
        _refuse(f"no side holds the part against the displacement of {side!r}: it would move along without a force. Hold "
                f"{' or '.join(c[1] for c in sorted(moved))} on another side", f"{path}.held", "E-KEY-MISSING")
    grip = np.unique(mesh.boundary_edges[side])
    for at, name, held in holding:
        both = sorted(moved & held)
        if both and np.isin(grip, mesh.boundary_edges[name]).any():
            _refuse(f"{at}: {name!r} holds {both[0][1]} at zero and touches {side!r}, which moves in {both[0][1]}; their "
                    "common corner cannot do both", at)


def _normal(nodes, edges):
    """The normal component "ux" or "uy" of a side along y or x, None for another side."""
    points = nodes[np.unique(np.asarray(edges))]
    spread = np.ptp(points, axis=0)
    flat = spread <= 1e-9 * np.ptp(nodes, axis=0).max()
    return None if flat[0] == flat[1] else ("ux" if flat[0] else "uy")


def laminate_damage2d_mesh(doc):
    """The region mesh that ``run`` solves on."""
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    mesh, _region_materials, _seconds = common.mesh(doc)
    _check_mesh(doc, mesh)
    return mesh


# ----------------------------------------------------------------------------- the solve

def moving_side(p):
    """The first side in ``prescribed_displacement`` (a document has one) and its displacement (2,), 0 where it is free."""
    side, vector = next(iter(p["prescribed_displacement"].items()))
    return side, np.array([float(v) for v in ((vector.get("x", 0.0), vector.get("y", 0.0)) if isinstance(vector, dict)
                                              else vector)])


def given_components(p):
    """("x",), ("y",) or ("x", "y"): the components that the moving side is given."""
    vector = p["prescribed_displacement"][moving_side(p)[0]]
    return tuple(c for c in ("x", "y") if c in vector) if isinstance(vector, dict) else ("x", "y")


def solver_arguments(doc, mesh) -> dict:
    """The keyword arguments of the engine call (SI)."""
    _name, p, _path = common.entry(doc)
    held = {EVERY: ("uz", "rx", "ry")}
    for side, components in (p.get("held") or {}).items():
        held[side] = (*("u" + c for c in components), *(["rz"] if len(components) == 2 and not isinstance(components, dict) else []))
    for side in p.get("symmetry") or []:
        held[side] = (_normal(np.asarray(mesh.nodes, dtype=float), mesh.boundary_edges[side]), "rz")
    side, vector = moving_side(p)
    move = np.array([*vector, 0.0])
    x, y = (float(v) for v in p["material_axis"])
    out = {**engine_material(doc), "tooth_count": int(p["tooth_count"]), "material_axis": (x, y, 0.0), "held": held,
           "oversized_facets": p.get("oversized_facets", "refuse"),
           "prescribed": {side: {"u" + c: float(v) for c, v in p["prescribed_displacement"][side].items()}
                          if isinstance(p["prescribed_displacement"][side], dict)
                          else (lambda points: np.tile(move, (len(points), 1)), np.zeros_like)},
           "load_factor_window": float(p.get("load_factor_window", OPTIONS["load_factor_window"])),
           "end_load_ratio": float(p.get("end_load_ratio", OPTIONS["end_load_ratio"])),
           "step_limit": int(p.get("step_limit", OPTIONS["step_limit"]))}
    if "temperature_change" in p:
        out["temperature_change"] = float(p["temperature_change"])
    return out


def engine():
    """``solve_crack_band_shell`` with where a strength is reached first at a vertex: ``(result, (load factor, vertex) or None)``."""
    from galerkin.kernels import crack_band_path
    return crack_band_path


def solve(doc, mesh):
    """``(what ``engine()`` gives, keyword arguments, texts of every warning the engine gave)``."""
    path = common.entry(doc)[2]
    kwargs = solver_arguments(doc, mesh)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solved = engine()(_shell_mesh(mesh), **kwargs)
        except ValueError as exc:
            common.solver_refusal(exc, path)
    return solved, kwargs, list(dict.fromkeys(f"{w.category.__name__}: {w.message}" for w in caught))


def _diagnose(doc, result, texts, at_vertices):
    """The diagnostics of a run. All but the last follow from the result; the last passes on whatever the engine said."""
    _name, p, path = common.entry(doc)
    s = result.solved
    if len(s.load_factor):
        mechanics_laminate.note(doc, "W-LAMINATE-DAMAGE-EXPERIMENTAL", path, "this kind is experimental. " + MEASURED)
        mechanics_laminate.note(doc, "W-ULTIMATE-LOAD-MESH", "mesh.element_size", "the largest force depends on the mesh and on "
              f"tooth_count. This run used {len(result.mesh.triangles)} triangles and {result.solver_arguments['tooth_count']} "
              "teeth; repeat it with a smaller element_size and with twice the teeth")
        if np.isin(s.event_mode, MODES[2:]).any():
            mechanics_laminate.note(doc, "W-CRACK-MESH-LINES", "mesh", "plies cracked along their fibres, and this mesh follows no fibre "
                  "direction. A shear crack that crosses the mesh lines can cost several times its fracture energy, which "
                  "makes the part too strong")
        from galerkin.laminate_crack_band import RELIABLE_TOOTH_COUNT
        teeth = result.solver_arguments["tooth_count"]
        if teeth < RELIABLE_TOOTH_COUNT:
            mechanics_laminate.note(doc, "W-TOOTH-COUNT", f"{path}.tooth_count", f"{teeth} teeth are fewer than "
                f"{RELIABLE_TOOTH_COUNT}: the largest force of a coupon with a 2 mm hole was 10 % too low with 10 teeth, 9 % with 14, "
                "5.5 % with 20 and 4 % with 28, against 80 teeth. So the force can look closer to a test than the method is. The "
                "error falls about as one over the count from 20 teeth on: run two such counts and extrapolate")
        cracks, energy = result.parallel_cracks(), result.dissipated_estimate()
        wide = [(value, i, family) for (i, family), value in np.ndenumerate(cracks)
                if value > MOST_PARALLEL_CRACKS]
        if wide:
            plies = solved_plies(written_plies(doc))[0]
            mechanics_laminate.note(doc, "W-CRACKS-SIDE-BY-SIDE", "mesh", "damage is wider than one crack: "
                  + "; ".join(f"{value:.2g} {('fibre', 'matrix')[family]} cracks side by side in the ply of "
                              f"{plies[i][1]['material']} at {np.rad2deg(float(plies[i][1].get('rotation', 0.0))):.4g} deg "
                              f"({100 * energy[i, family] / energy.sum():.2g} % of the dissipated energy)"
                              for value, i, family in sorted(wide, reverse=True))
                  + ". Each of them cost its full fracture energy. Real cracks can lie this close, but so does one crack that "
                  "cannot follow the mesh lines, and then the force can be too high, the more the larger the share of the energy. This calculation cannot tell them apart")
        if s.ultimate_load_factor is None:
            mechanics_laminate.note(doc, "W-ULTIMATE-NOT-REACHED", path, f"the path ended before the force had passed its largest value: "
                  f"{s.end_reason}")
        if result.solver_arguments["load_factor_window"] > 0:
            mechanics_laminate.note(doc, "W-WINDOW-ENERGY", f"{path}.load_factor_window", "triangles within the window lose stiffness "
                  "together, so dissipated_energy may count many cracks where the stress is nearly uniform")
    for hole in result.holes_at_first_damage():
        length = f"the mesh edges there are {1e3 * hole['edge_length']:.3g} mm long"
        if hole["ratio"] is not None:
            length += f", {hole['ratio']:.2g} of its radius"
        mechanics_laminate.note(doc, "I-FIRST-DAMAGE-AT-HOLE", hole["path"], f"the first damage is at the edge of {hole['name']!r} and "
              f"depends on the triangle that lies there: {length}. Between two models of one coupon with a hole of 1 mm "
              "radius it differed by -7 to +6 % over five meshes with elements of 0.25 to 0.5 mm. Compare more than one mesh")
    _edge_stress_check.first_damage(doc, result, at_vertices)
    if s.lowered_facets:
        plies, _index = solved_plies(written_plies(doc))
        least = {}
        for (_, ply), row in zip(plies, np.asarray(s.strength_factor)):
            least[ply["material"]] = min(least.get(ply["material"], 1.0), float(row.min()))
        mechanics_laminate.note(doc, "W-STRENGTH-LOWERED", f"{path}.oversized_facets", f"{s.lowered_facets} of {len(result.mesh.triangles)} "
              f"triangles ({100 * s.lowered_facets / len(result.mesh.triangles):.3g} %) are too large for the fracture "
              "energies and have lower strengths, at the least "
              + ", ".join(f"{100 * v:.3g} % of a strength of {name}" for name, v in least.items())
              + ". Damage starts too early there")
    for text in texts:
        mechanics_laminate.note(doc, "W-LAMINATE-ENGINE", path, text)


def run(doc, verbose=True):
    doc.validate()
    mesh, _region_materials, mesh_seconds = common.mesh(doc)
    _check_mesh(doc, mesh)
    start = time.perf_counter()
    (solved, at_vertices), kwargs, texts = solve(doc, mesh)
    result = LaminateDamageResult(doc, mesh, kwargs, solved,
                                  {"mesh": mesh_seconds, "solve": time.perf_counter() - start})
    _diagnose(doc, result, texts, at_vertices)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

class LaminateDamageResult:
    """A ``mechanics.laminate_damage2d`` result in SI; ``solved`` is galerkin's ``CrackBandFailure``."""

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, mesh, solver_arguments, solved, timings):
        self.doc, self.mesh, self.solver_arguments, self.solved = doc, mesh, solver_arguments, solved
        self.timings, self.log, self._parallel = timings, [], None

    save = m3._SolidResult.save

    @property
    def grip_displacement(self):
        """(S,) m: the displacement of the moving side at every step."""
        return self.solved.load_factor * float(np.hypot(*moving_side(common.entry(self.doc)[1])[1]))

    @property
    def force(self):
        """(S,) N along the displacement of the moving side, the held temperature change's force included."""
        return self.solved.load_carried * self.solved.intact_load / float(
            np.hypot(*moving_side(common.entry(self.doc)[1])[1]))

    @property
    def thermal_force(self):
        """N: the force before the side moves. The part is undamaged up to its first step, so the path is a line."""
        s, d = self.solved, float(np.hypot(*moving_side(common.entry(self.doc)[1])[1]))
        return float((s.load_carried[0] - s.load_factor[0]) * s.intact_load / d) if len(s.load_factor) else None

    def arrays(self) -> dict:
        s = self.solved
        return {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
                "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
                "load_factor": s.load_factor, "displacement": self.grip_displacement, "force": self.force,
                "external_work": s.external_work, "strain_energy": s.strain_energy,
                "dissipated_energy": s.dissipated_energy, "released_energy": s.released_energy,
                "fiber_damage": s.fiber_damage, "matrix_damage": s.matrix_damage,
                "event_step": s.event_step.astype(np.int64), "event_triangle": s.event_facet.astype(np.int64),
                "event_ply": s.event_ply.astype(np.int64),
                "event_mode": np.array([MODES.index(m) for m in s.event_mode], dtype=np.int64)}

    def first_damage(self):
        """The first event: factor, force, place, ply and mode, and whether its triangle or one beside it touches a grip."""
        s = self.solved
        if not len(s.load_factor):
            return None
        _name, p, _path = common.entry(self.doc)
        vo = results_common.value_object
        if not len(s.event_step):                                      # the step limit came before the first drop
            return {"load_factor": vo(float(s.load_factor[0]), "load_factor"), "force": vo(float(self.force[0]), "force")}
        t, i = int(s.event_facet[0]), int(s.event_ply[0])
        corners = np.asarray(self.mesh.triangles)[t]
        grips = [*([moving_side(p)[0]] if len(given_components(p)) == 2 else []), *(k for k, v in (p.get("held") or {}).items() if len(v) == 2)]
        # a grip disturbs the row of triangles beside it and the next one, where a sheared strip breaks first
        rows = np.asarray(self.mesh.triangles)
        near = [g for g in grips if np.isin(corners, rows[np.isin(rows, self.mesh.boundary_edges[g]).any(axis=1)]).any()]
        ply = solved_plies(written_plies(self.doc))[0][i][1]
        return {"load_factor": vo(float(s.load_factor[0]), "load_factor"), "force": vo(float(self.force[0]), "force"),
                "position": results_common.tagged_array(np.asarray(self.mesh.nodes)[corners].mean(axis=0), "position"),
                "triangle": t, "ply": i, "material": ply["material"],
                "rotation": vo(float(ply.get("rotation", 0.0)), "rotation"), "mode": str(s.event_mode[0]),
                "at_grip": near[0] if near else None}

    def _along_and_across(self):
        """(triangles, 3, solved plies, 2) m: the corners along and across the fibres; and twice the triangles' areas."""
        nodes, t = np.asarray(self.mesh.nodes, dtype=float), np.asarray(self.mesh.triangles, dtype=int)
        angles = _axis_angle(common.entry(self.doc)[1]) + np.array(
            [float(getattr(layer, "rotation", 0.0)) for layer in self.solver_arguments["layers"]])
        x, y, c, s = nodes[t][..., :1], nodes[t][..., 1:], np.cos(angles), np.sin(angles)
        a, b = nodes[t[:, 1]] - nodes[t[:, 0]], nodes[t[:, 2]] - nodes[t[:, 0]]
        return np.stack([x * c + y * s, y * c - x * s], axis=-1), np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])

    def parallel_cracks(self):
        """(solved plies, 2): the number of cracks side by side in the fibre and the matrix family (``side_by_side``)."""
        if self._parallel is None:
            s, (corners, turned) = self.solved, self._along_and_across()
            self._parallel = side_by_side(
                corners, np.asarray(self.mesh.triangles, dtype=int), turned, s.event_facet, s.event_ply,
                np.isin(s.event_mode, MODES[2:]).astype(int), self.solver_arguments["tooth_count"], corners.shape[2])
        return self._parallel

    def dissipated_estimate(self):
        """(solved plies, 2) J: the energy that each ply's fibre and matrix cracks dissipated, from the teeth lost. A
        triangle that broke in several modes counts at the mean fracture energy of its teeth."""
        s, teeth, (corners, turned) = self.solved, self.solver_arguments["tooth_count"], self._along_and_across()
        each = np.array([[getattr(g, name) for name in ENERGIES] for g in self.solver_arguments["fracture_energies"]])
        mode = np.array([MODES.index(m) for m in s.event_mode], dtype=int)
        at, shape = (s.event_facet, s.event_ply, (mode > 1).astype(int)), (*s.matrix_damage.shape, 2)
        count, cost = np.zeros(shape), np.zeros(shape)
        np.add.at(count, at, 1)
        np.add.at(cost, at, each[s.event_ply, mode])
        left = 1.0 - np.stack([s.fiber_damage, s.matrix_damage], axis=-1)
        with np.errstate(divide="ignore", invalid="ignore"):             # the strain at which the softening line ends
            last = 1.0 + ((1.0 - count / teeth) / left - 1.0) * teeth / count
        last = np.where((count > 0) & (count < teeth), last, 1.0)
        partial, whole = np.zeros(shape), np.zeros(shape)
        for k in range(teeth):
            strain, after = 1.0 + k / teeth * (last - 1.0), 1.0 + (k + 1) / teeth * (last - 1.0)
            tooth = ((1.0 - k / teeth) / strain - (1.0 - (k + 1) / teeth) / after) * strain ** 2
            whole, partial = whole + tooth, partial + np.where(k < count, tooth, 0.0)
        lost = np.where(count < teeth, partial / whole, 1.0)
        thickness = np.array([[layer.thickness] for layer in self.solver_arguments["layers"]])
        return (lost * cost / np.maximum(count, 1) * 0.5 * turned[:, None, None] / np.ptp(corners, axis=1)).sum(axis=0) * thickness

    def holes_at_first_damage(self) -> list:
        """The void features whose edge the first damaged triangle touches: name, path, mean length (m) of the mesh edges
        on them and, for a circle, that length over the radius."""
        if not len(self.solved.event_step):
            return []
        corners, nodes = np.asarray(self.mesh.triangles)[int(self.solved.event_facet[0])], np.asarray(self.mesh.nodes)
        component, out = self.doc.component.name, []
        for i, feature in enumerate(self.doc.si["geometry"]["components"][component].get("features") or []):
            edges = (self.mesh.provenance_edges or {}).get(f"{feature['name']}.boundary")
            if feature.get("material", "") is not None or edges is None or not np.isin(corners, edges).any():
                continue
            length = float(np.linalg.norm(nodes[edges[:, 0]] - nodes[edges[:, 1]], axis=1).mean())
            out.append({"name": feature["name"], "path": f"geometry.components.{component}.features[{i}]",
                        "edge_length": length,
                        "ratio": length / float(feature["r"]) if feature["type"] == "circle" else None})
        return out

    def result_lines(self) -> list:
        s = self.solved
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles; {len(s.load_factor)} steps; "
                 f"end: {s.end}, {s.end_reason}"]
        if len(s.load_factor):
            first, k = self.first_damage(), int(np.argmax(self.force))
            if "mode" in first:
                x, y = (1e3 * float(v) for v in first["position"]["values"])
                lines.append(f"first damage at {first['force']['value']:.6g} N: {first['mode']} in the ply of "
                             f"{first['material']} at {np.rad2deg(first['rotation']['value']):.4g} deg, at ({x:.4g}, "
                             f"{y:.4g}) mm" + (f", at the grip {first['at_grip']}" if first["at_grip"] else ""))
            said = "largest force" if s.ultimate_load_factor is not None else "largest force so far"
            lines.append(f"{said} {self.force[k]:.6g} N at a displacement of {1e3 * self.grip_displacement[k]:.6g} mm")
        return lines + [f"{d.code} {d.path}: {d.message}" for d in self.doc.diagnostics
                        if d.code.startswith("W-") or d.code == "I-FIRST-DAMAGE-AT-HOLE"]

    def summary(self) -> dict:
        vo = results_common.value_object
        doc, s, kwargs = self.doc, self.solved, self.solver_arguments
        name, p, _path = common.entry(doc)
        written = written_plies(doc)
        plies, index = solved_plies(written)
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "time_axis": FIELDS[k][2],
                      "shape": list(a.shape), "components": FIELDS[k][3]} for k, a in self.arrays().items()}

        def listed(ply):
            return {"material": ply["material"], "thickness": vo(float(ply["thickness"]), "thickness"),
                    "rotation": vo(float(ply.get("rotation", 0.0)), "rotation")}
        side, _vector = moving_side(p)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": DAMAGE, "experimental": True,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(fields), "coordinate_system": "cartesian",
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "criterion": kwargs["criterion"], "tooth_count": kwargs["tooth_count"],
               "plies": [dict(listed(ply), solved_ply=i) for (_, ply), i in zip(written, index)],
               "solved_plies": [listed(ply) for _, ply in plies],
               "mode_numbers": {str(i): m for i, m in enumerate(MODES)},
               "moving_side": side, "moving_side_free": [c for c in "xy" if c not in given_components(p)], "force_sign": FORCE_SIGN,
               "modelled_part": ("the force is that of the modelled part; a symmetry side leaves out the rest"
                                 if p.get("symmetry") else "the whole part"),
               "steps": int(len(s.load_factor)), "end": s.end, "end_reason": s.end_reason,
               "first_damage": self.first_damage(),
               "size_ratio": [{m: float(v) for m, v in zip(MODES, row)} for row in s.size_ratio],
               "parallel_cracks": [dict(zip(("fiber", "matrix"), map(float, row))) for row in self.parallel_cracks()],
               "lowered_triangles": int(s.lowered_facets)}
        if len(s.load_factor):
            k = int(np.argmax(self.force))
            key = "largest_force" if s.ultimate_load_factor is not None else "largest_force_so_far"
            out[key] = {"force": vo(float(self.force[k]), "force"),
                        "displacement": vo(float(self.grip_displacement[k]), "displacement"),
                        "load_factor": vo(float(s.load_factor[k]), "load_factor"), "how_far_to_trust_it": MEASURED}
            out["force_of_the_temperature"] = vo(self.thermal_force, "force")
            for key in ("external_work", "strain_energy", "dissipated_energy", "released_energy"):
                out[key] = vo(float(getattr(s, key)[-1]), key)
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    side, _vector = moving_side(p)
    at, given = f"{path}.prescribed_displacement.{side}", p["prescribed_displacement"][side]
    moves = shown(doc, at) if not isinstance(given, dict) else ", ".join(f"{c} {shown(doc, f'{at}.{c}')}" for c in given) + "".join(
        f", {c} free" for c in "xy" if c not in given)
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {DAMAGE} (experimental), a laminate pulled in its plane until it breaks",
             f"  laminate {_laminate_name(doc)}: {len(written_plies(doc))} {'ply' if len(written_plies(doc)) == 1 else 'plies'}; {p['failure']['criterion']}, "
             f"{int(p['tooth_count'])} teeth, oversized_facets {p.get('oversized_facets', 'refuse')}",
             f"  {side} moves by {moves} at load factor 1"]
    for key in ("held", "symmetry"):
        if p.get(key):
            lines.append(f"  {key}: " + ", ".join(f"{k} {'+'.join(p[key][k])}{', free to turn' if isinstance(p[key][k], dict) else ''}" if key == "held" else k for k in p[key]))
    if "temperature_change" in p:
        lines.append(f"  temperature_change {shown(doc, f'{path}.temperature_change')}, held while the side moves")
    lines.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    lines.append(f"  mesh: element_size {shown(doc, 'mesh.element_size')}")
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({DAMAGE}), precedence=99, validate=validate, run=run, summary=summary_text,
    result_types=(LaminateDamageResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of laminate damage documents; use run(document)", slots=_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
