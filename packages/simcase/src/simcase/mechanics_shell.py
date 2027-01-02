# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.plate2d`` and ``mechanics.shell3d``: plates and shells on a rectangle document (format 0.3).

The rectangle (geometry form ``rect``, ``mesh.subdivision_count`` [nx, ny]) is meshed by galerkin's structured grid:

- ``mechanics.plate2d``: the rectangle is the plate's mid-surface, ``galerkin.rectangle_mesh`` as
  ``mechanics.elasticity2d`` builds it. Without ``layers`` the isotropic Reissner-Mindlin plate
  (``galerkin.mindlin_plate.solve_mindlin_plate``); with ``layers`` the laminated plate
  (``galerkin.laminated_plate.solve_laminated_plate``).
- ``mechanics.shell3d``: the rectangle is the parameter domain (u along x, v along y, both lengths) of a
  ``surface`` (plane, cylinder about x, sphere), meshed by ``galerkin.mesh.parametric_shell_mesh``. Without
  ``layers`` ``galerkin.shell.solve_shell``; with ``layers`` and ``material_axis``
  ``galerkin.shell.solve_laminated_shell``.

The sides are left/right/bottom/top on both. An isotropic section gives ``youngs_modulus``, ``poisson_ratio`` and
``thickness`` on the physics entry (as every rectangle document gives its material); a laminate gives ``layers``
whose plies name ``materials`` records (isotropic, or ``orthotropic``). See
``docs/packages/simcase/mechanics_shell.md``.
"""

from __future__ import annotations

import math
import time

import numpy as np

from . import _edge_stress_check, _layer_shear_check, _plate_mesh_check, _shell_mesh_check, _thermal_buckling_shell
from . import mechanics_laminate, mechanics_mesh_check, rectangle_mesh_check, views
from .diagnostics import Diagnostic, DocumentError, report_late
from .registry import PhysicsKind, register

PLATE = "mechanics.plate2d"
SHELL = "mechanics.shell3d"
TYPES = (PLATE, SHELL)
KIND_NAME = "mechanics_shell"
RESULT_FORMATS = {PLATE: "mechanics.plate2d-result-v1", SHELL: "mechanics.shell3d-result-v1"}
FIELD_LAYOUTS = {PLATE: "plate2d-p2-tri-v1", SHELL: "shell3d-p2-facet-v1"}
SIDES = ("left", "right", "bottom", "top")
PLATE_SUPPORTS = ("clamped", "simply_supported", "simply_supported_soft")
#: the words of other programs for a side of a plate, and what to write here
OTHER_WORDS = {"pinned": 'write "simply_supported": the side is held up and may turn',
               "fixed": 'write "clamped": the side is held up and may not turn',
               "free": "leave the side out of supports: a side without a name is free"}
#: thickness over radius from which a shell's pressure is told to act on the middle surface, and from which it is no shell any more
THICK_SHELL, BODY_SHELL = 0.1, 0.4
#: how far the displacement under outer pressure, and the stress on a sphere, can be too low, over that ratio (3D elasticity and Lame)
OUTSIDE, SPHERE_STRESS = 0.8, 1.4
#: a pressure whose load is below this part of the other loads does not decide the answer
SMALL_PRESSURE = 0.1
#: the largest von Mises stress in the cells at a force P along the surface, times thickness and cell over P
ALONG = 0.43
#: halvings of the cells within which the stress at a point force is to pass the largest one, to be told
FINER_STEPS = 2
MEMBRANE_SUPPORTS = ("fixed", "normal", "tangential")
SHELL_COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")
ROTATIONS = SHELL_COMPONENTS[3:]
SURFACES = ("plane", "cylinder", "sphere")
#: a point force's position must be a mesh vertex to this fraction of the domain's largest extent
VERTEX_TOLERANCE = 1e-9
#: the most triangles one document meshes
MAX_TRIANGLES = 200_000
#: the largest mesh on which the buckling of a heated plate or shell is found a second time
MOST_FINER = 40_000
#: a cylinder or sphere whose ends leave a gap below this fraction of the circumference is refused as a mistyped seam
SEAM_GAP = 1e-3
#: a sphere with a hole of radius below this part of R at a pole is refused: a hundred times the largest hole whose thin
#: triangles spoiled an answer or stopped the eigensolver
POLE_HOLE = 1e-3
#: an end this close to +-pi R (or 0, at a sphere's pole) means it: a document's lengths are whole picometres (m)
SEAM_TOLERANCE = 1e-12
#: the same as a part of pi R: a number rounded to twelve digits is off by up to this part of itself
SEAM_ROUNDING = 5e-12
#: with ``"closed": true`` ymin and ymax may be rounded: each within this part of pi R of -pi R and pi R
CLOSED_TOLERANCE = 1e-2
ENTRY_KEYS = {
    PLATE: frozenset({"type", "accept", "youngs_modulus", "poisson_ratio", "thickness", "shear_correction_factor", "layers",
                      "laminate", "failure", "supports", "membrane_supports", "gauge_pressure", "point_forces", "temperature_change",
                      "temperature_gradient"}),
    SHELL: frozenset({"type", "surface", "youngs_modulus", "poisson_ratio", "thickness", "shear_correction_factor",
                      "layers", "laminate", "failure", "material_axis", "held", "gauge_pressure", "traction", "point_forces",
                      "temperature_change", "temperature_gradient"})}
#: the reserve factor of a triangle that no load brings to the criterion is infinite
INFINITE = ("mechanical_reserve_factor",)
#: a run warns W-FORCE-BALANCE when the supports and the loads differ by more than this share of their size
FORCE_BALANCE_LIMIT = 1e-6
#: a plate warns W-PLATE-THICK when it is thicker than this share of the length between its held sides (registered before
#: measuring: below it a simply supported plate under a sine load was within 10 % of exact elasticity for 199 of 200 random
#: plates, the last 16 % off; from 1 on all 200 were 18 % or more off)
THICKNESS_LIMIT = 0.5
#: result array -> (registry quantity or None for a structural array, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None),
    "triangles": (None, "triangle_connectivity", None),
    "edges": (None, "edge_connectivity", None),
    "deflection": ("deflection", "nodes", None),
    "rotation": ("rotation", "p2_nodes", None),
    "displacement": ("displacement", "p2_nodes", None),
    "curvature": ("curvature", "triangle_centroids", ["xx", "yy", "xy"]),
    "strain": ("strain", "triangle_centroids", ["xx", "yy", "xy"]),
    "membrane_force_per_width": ("membrane_force_per_width", "triangle_centroids", None),
    "moment_per_width": ("moment_per_width", "triangle_centroids", None),
    "shear_force_per_width": ("shear_force_per_width", "triangle_centroids", None),
    "transverse_shear_strain": ("transverse_shear_strain", "triangle_centroids", None),
    "frame_transform": (None, "triangles", None),
    "applied_force": ("applied_force", "nodes", None),
    "reaction_force": ("reaction_force", "nodes", None),
    **mechanics_laminate.FIELDS,
}


def _values(held):
    """{component: value} of a side's ``held``, a list of components at zero or an object with values."""
    return dict(held) if isinstance(held, dict) else dict.fromkeys(SHELL_COMPONENTS if "clamped" in held else held, 0.0)


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- reading

def physics_slots(kind):
    """The slots of one type's physics entry; every type but ``PLATE`` is a shell."""
    p = "physics.*{" + kind + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def lst(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["LIST"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           {"pattern": f"{p}.youngs_modulus", "kind": "material_property", "quantity": "youngs_modulus",
            "forms": ["QS", "AV"]},
           {"pattern": f"{p}.poisson_ratio", "kind": "material_property", "quantity": "poisson_ratio",
            "forms": ["BD", "AV"]},
           q("thickness", "thickness"), q("shear_correction_factor", "shear_correction_factor", ("BD",)),
           lst("layers"), obj("layers[]"),
           {"pattern": f"{p}.layers[].material", "kind": "ref", "required": True},
           q("layers[].thickness", "thickness", required=True),
           q("layers[].rotation", "rotation", default="0 rad", default_reason="a ply along the reference axis"),
           q("gauge_pressure", "gauge_pressure"),
           q("temperature_change", "temperature_change"), q("temperature_gradient", "temperature_gradient"),
           *mechanics_laminate.physics_slots(p, kind),
           lst("point_forces"), obj("point_forces[]"),
           q("point_forces[].position", "position", ("SL",), required=True)]
    if kind == PLATE:
        out += [q("point_forces[].force", "force", required=True),
                obj("supports", required=True),
                {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(PLATE_SUPPORTS), "refused_values": OTHER_WORDS},
                obj("membrane_supports"),
                {"pattern": f"{p}.membrane_supports.*", "kind": "enum", "values": list(MEMBRANE_SUPPORTS)},
                refused("surface", f"a {PLATE} lies in its rectangle; a surface belongs to {SHELL}"),
                refused("held", f"{PLATE} takes supports (and membrane_supports); held components belong to "
                        f"{SHELL}"),
                refused("traction", f"{PLATE} takes a gauge_pressure; a surface traction belongs to {SHELL}"),
                refused("material_axis", f"{PLATE} measures ply rotations from x; material_axis belongs to {SHELL}")]
    else:
        out += [q("point_forces[].force", "force", ("SL",), required=True),
                obj("surface", required=True),
                {"pattern": f"{p}.surface.type", "kind": "enum", "values": list(SURFACES), "required": True},
                q("surface.radius", "radius"),
                {"pattern": f"{p}.surface.closed", "kind": "bool"},
                q("material_axis", "material_axis", ("SL",)),
                q("traction", "traction", ("SL",)),
                obj("held", required=True),
                {"pattern": f"{p}.held.*", "kind": "structural", "forms": ["LIST", "OBJECT"]},
                *[q(f"held.*.{c}", "rotation" if c in ROTATIONS else "prescribed_displacement") for c in SHELL_COMPONENTS],
                {"pattern": f"{p}.held.*[]", "kind": "enum", "values": [*SHELL_COMPONENTS, "clamped"]},
                refused("supports", f"{SHELL} holds global components per side (held); plate supports belong to "
                        f"{PLATE}"),
                refused("membrane_supports", f"{SHELL} holds global components per side (held)")]
    out += [refused("element_order", f"{kind} uses galerkin's plate and shell elements; element_order is not "
                    "taken"),
            refused("prescribed_displacement", f"{kind} holds components at zero; a prescribed displacement is not "
                    "supported in this release"),
            refused("body_force_density", f"{kind} is loaded per mid-surface area; give a gauge_pressure"
                    + (" or a traction" if kind == SHELL else "")),
            refused("frequency", f"{kind} is static")]
    return out


def all_slots():
    """The physics slots of both types and the document entries they share (``simcase.slots``), data only."""
    out = physics_slots(PLATE) + physics_slots(SHELL)
    reads = {t: ["youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"] for t in TYPES}
    out += mechanics_laminate.study_slots()
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": reads},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of plate and shell documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of plate and shell documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of plate and shell documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one static solve"}]
    return tuple(out)


def _entry(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return name, p, f"physics.{name}", p["type"]


def check_rectangle(doc, kind):
    """The rectangle checks (flat block or a homogeneous version 1 2d component compiled to it)."""
    from .steady_boundary_contract import rect_geometry_03
    base, flat, _depth = rect_geometry_03(doc)
    dom = flat["domain"]
    extra = sorted(set(dom) - {"xmin", "xmax", "ymin", "ymax"})
    if extra:
        _refuse(f"{base}.domain: unsupported keys {extra}; a {kind} rectangle is 2D", f"{base}.domain")
    for axis in "xy":
        if not doc.pm(f"{base}.domain.{axis}min") < doc.pm(f"{base}.domain.{axis}max"):
            _refuse(f"{base}.domain.{axis} extent: expected a positive extent (xmin < xmax, ymin < ymax)",
                    f"{base}.domain.{axis}max")
    mesh = doc.si.get("mesh") or {}
    if "subdivision_count" not in mesh:
        _refuse(f"mesh.subdivision_count: a {kind} rectangle needs [nx, ny]", "mesh.subdivision_count",
                "E-KEY-MISSING")
    extra = sorted(set(doc.data.get("mesh") or {}) - {"subdivision_count", "cell_diagonals"})
    if extra:
        _refuse(f"mesh: a {kind} rectangle takes subdivision_count only, got {extra}", f"mesh.{extra[0]}",
                "E-KEY-UNKNOWN")
    counts = mesh["subdivision_count"]
    if len(counts) != 2 or min(int(c) for c in counts) < 1:
        _refuse("mesh.subdivision_count: expected [nx, ny], each at least 1", "mesh.subdivision_count", "E-DOMAIN")
    if 2 * int(counts[0]) * int(counts[1]) > MAX_TRIANGLES:
        _refuse(f"mesh.subdivision_count: at most {MAX_TRIANGLES} triangles supported", "mesh.subdivision_count",
                "E-DOMAIN")
    return base


def _ply(doc, where, layer):
    """galerkin's ``IsotropicPly`` or ``OrthotropicPly`` of one layer (refused with the ply's own message)."""
    from galerkin.laminated_plate import IsotropicPly, OrthotropicPly
    mname = layer["material"]
    materials = doc.si["materials"]
    if mname not in materials:
        _refuse(f"layer material {mname} is not in materials (a local record)", f"{where}.material",
                "E-MATERIAL-UNKNOWN")
    m = materials[mname]
    mpath = f"materials.{mname}"
    iso = [k for k in ("youngs_modulus", "poisson_ratio") if k in m]
    if "orthotropic" in m:
        if iso:
            _refuse(f"a ply material is isotropic or orthotropic: remove {iso[0]} or orthotropic",
                    f"{mpath}.{iso[0]}")
        o = m["orthotropic"]
        for key in ("youngs_modulus", "poisson_ratio", "shear_modulus"):
            if key not in o:
                _refuse(f"an orthotropic ply needs {key}", f"{mpath}.orthotropic.{key}", "E-KEY-MISSING")
        if isinstance(o["poisson_ratio"], (list, tuple)):
            _refuse("an orthotropic ply takes one poisson_ratio (nu12), not a list; three values are for a 3D solid",
                    f"{mpath}.orthotropic.poisson_ratio", "E-VALUE-FORM")
        for key, n in (("youngs_modulus", 2), ("shear_modulus", 3), ("linear_expansion_coefficient", 2)):
            if key in o and len(o[key]) != n:
                _refuse(f"give {n} values ({'E1, E2' if n == 2 and key == 'youngs_modulus' else ''}"
                        f"{'G12, G13, G23' if n == 3 else ''}{'alpha1, alpha2' if key[0] == 'l' else ''})",
                        f"{mpath}.orthotropic.{key}")
        kw = dict(thickness=float(layer["thickness"]), youngs_modulus=tuple(float(v) for v in o["youngs_modulus"]),
                  poisson_ratio=float(o["poisson_ratio"]), shear_modulus=tuple(float(v) for v in o["shear_modulus"]),
                  rotation=float(layer.get("rotation", 0.0)))
        if "linear_expansion_coefficient" in o:
            kw["linear_expansion_coefficient"] = tuple(float(v) for v in o["linear_expansion_coefficient"])
        make = OrthotropicPly
    else:
        if len(iso) != 2:
            _refuse("a ply material gives youngs_modulus and poisson_ratio (isotropic) or orthotropic",
                    f"{mpath}.youngs_modulus" if "youngs_modulus" not in m else f"{mpath}.poisson_ratio",
                    "E-PROPERTY-MISSING")
        kw = dict(thickness=float(layer["thickness"]), youngs_modulus=float(m["youngs_modulus"]),
                  poisson_ratio=float(m["poisson_ratio"]))
        if "linear_expansion_coefficient" in m:
            kw["linear_expansion_coefficient"] = float(m["linear_expansion_coefficient"])
        make = IsotropicPly
    try:
        return make(**kw)
    except (TypeError, ValueError) as exc:
        _refuse(f"{mpath}: galerkin cannot use this ply: {exc}", mpath, "E-DOMAIN")


def plies(doc):
    name, p, path, kind = _entry(doc)
    return [_ply(doc, where, layer) for where, layer in mechanics_laminate.stack(doc, p, path)]


def _check_expansion(doc, p, stack):
    """Refuse a temperature load on a ply without an expansion coefficient: the engine would take 0 for it."""
    load = next((k for k in ("temperature_change", "temperature_gradient") if p.get(k)), None)
    if load is None:
        return
    for _where, layer in stack:
        mname = layer["material"]
        m, mpath = doc.si["materials"][mname], f"materials.{mname}"
        if "orthotropic" in m:
            m, mpath = m["orthotropic"], f"{mpath}.orthotropic"
        if "linear_expansion_coefficient" not in m:
            _refuse(f"{load} needs the expansion coefficient of every ply, and {mname} gives none (write 0 for a ply that "
                    "does not expand)", f"{mpath}.linear_expansion_coefficient", "E-PROPERTY-MISSING")


def check_study(doc, kind) -> None:
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} supports only {{"type": "single"}}', "study.type")
    check_plots(doc, kind)


def check_plots(doc, kind) -> None:
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")


def check_entry(doc, entry_keys, *plates) -> str:
    """Check the rectangle, section, supports and loads of a plate or shell physics entry and return its type;
    ``entry_keys`` maps each type to the keys it takes and ``plates`` are the types that are plates."""
    doc.sole_physics()
    name, p, path, kind = _entry(doc)
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", path)
    extra = sorted(set(p) - entry_keys[kind])
    if extra:
        _refuse(f"{kind} does not take {extra[0]}", f"{path}.{extra[0]}", "E-KEY-UNKNOWN")
    check_rectangle(doc, kind)
    stack = mechanics_laminate.stack(doc, p, path)
    layered = bool(stack)
    if layered:
        for key in ("thickness", "youngs_modulus", "poisson_ratio"):
            if key in p:
                _refuse(f"a laminate takes its section from layers; remove {key} (or give no layers for an "
                        "isotropic section)", f"{path}.{key}")
        mechanics_laminate.check_materials(doc, stack)
        plies(doc)
        _check_expansion(doc, p, stack)
    else:
        if "layers" in p:
            _refuse("give at least one layer, or no layers for an isotropic section", f"{path}.layers", "E-DOMAIN")
        for key in ("thickness", "youngs_modulus", "poisson_ratio"):
            if key not in p:
                _refuse(f"an isotropic {kind} needs {key} (or give layers)", f"{path}.{key}", "E-KEY-MISSING")
        if not p["thickness"] > 0 or not p["youngs_modulus"] > 0:
            key = "thickness" if not p["thickness"] > 0 else "youngs_modulus"
            _refuse("must be positive", f"{path}.{key}", "E-DOMAIN")
        if doc.si.get("materials"):
            _refuse(f"materials: an isotropic {kind} gives its material on the physics entry; materials hold the "
                    "plies of layers", "materials")
        for key in ("temperature_change", "temperature_gradient"):
            if key in p:
                _refuse(f"a temperature load needs layers (the plies give the expansion coefficients)",
                        f"{path}.{key}")
    if "shear_correction_factor" in p and not p["shear_correction_factor"] > 0:
        _refuse("must be positive", f"{path}.shear_correction_factor", "E-DOMAIN")
    if kind in plates:
        supports = p.get("supports") or {}
        for group, keys in (("supports", supports), ("membrane_supports", p.get("membrane_supports") or {})):
            for side in keys:
                if side not in SIDES:
                    _refuse(f"a rectangle has the sides {list(SIDES)}", f"{path}.{group}.{side}",
                            "E-SELECTION-UNKNOWN")
        if p.get("membrane_supports") and not layered:
            _refuse("membrane supports hold the in-plane displacement of a laminate; an isotropic plate solves no "
                    "in-plane displacement (give layers)", f"{path}.membrane_supports")
        for i, pf in enumerate(p.get("point_forces") or []):
            if len(pf["position"]) != 2:
                _refuse("give the position [x, y] in the plate's plane", f"{path}.point_forces[{i}].position")
    else:
        surface = p["surface"]
        stype = surface["type"]
        if stype == "plane":
            for key, what in (("radius", "radius"), ("closed", "seam to close")):
                if key in surface:
                    _refuse(f"a plane has no {what}", f"{path}.surface.{key}", "E-KEY-UNKNOWN")
        else:
            if "radius" not in surface:
                _refuse(f"a {stype} needs its radius", f"{path}.surface.radius", "E-KEY-MISSING")
            radius = float(surface["radius"])
            if not radius > 0:
                _refuse("must be positive", f"{path}.surface.radius", "E-DOMAIN")
            surface_ranges(doc)
        if layered and "material_axis" not in p:
            _refuse("a laminated shell needs material_axis (the direction the ply rotations are measured from)",
                    f"{path}.material_axis", "E-KEY-MISSING")
        if "material_axis" in p:
            if not layered:
                _refuse("material_axis orients the plies of layers; an isotropic shell takes none",
                        f"{path}.material_axis")
            axis = np.asarray(p["material_axis"], dtype=float)
            if axis.shape != (3,) or not np.linalg.norm(axis) > 0:
                _refuse("give a nonzero direction [x, y, z]", f"{path}.material_axis")
        if "traction" in p and len(p["traction"]) != 3:
            _refuse("give the traction [x, y, z] (Pa per mid-surface area)", f"{path}.traction")
        check_held(doc, p, path, "held")
        for i, pf in enumerate(p.get("point_forces") or []):
            if len(pf["position"]) != 3 or len(pf["force"]) != 3:
                key = "position" if len(pf["position"]) != 3 else "force"
                _refuse("give [x, y, z]", f"{path}.point_forces[{i}].{key}")
    return kind


def validate_shell(doc) -> None:
    if doc.si is None:
        _refuse(f"{PLATE} and {SHELL} read format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics",
                "E-FORMAT")
    check_results(doc, check_entry(doc, ENTRY_KEYS, PLATE))


def check_results(doc, kind) -> None:
    """What the entry's ``failure`` and the document's results ask for."""
    name, p, path, _ = _entry(doc)
    mechanics_laminate.validate(doc, p, path, kind, mechanics_laminate.stack(doc, p, path))
    if doc.si["results"].get("mesh_check"):
        _second_grid(doc)
    check_plots(doc, kind)


def check_held(doc, p, path, key) -> None:
    for side, comps in (p.get(key) or {}).items():
        if side not in SIDES:
            _refuse(f"a rectangle has the sides {list(SIDES)}", f"{path}.{key}.{side}", "E-SELECTION-UNKNOWN")
        other = {"bottom": "top", "top": "bottom"}.get(side)
        if side == "bottom" and other in p[key] and _closed(doc, p) and _values(comps) != _values(p[key][other]):
            _refuse(f"the {p['surface']['type']} closes on itself, so bottom and top are one edge: hold it once, or "
                    "give both the same components and values", f"{path}.{key}.{other}")
        if isinstance(comps, dict):
            if not comps:
                _refuse('name at least one component with its value, such as {"ux": "0.1 mm"}', f"{path}.{key}.{side}")
            continue
        if not comps or ("clamped" in comps and len(comps) > 1) or len(set(comps)) != len(comps):
            _refuse('give ["clamped"] or distinct components of ux, uy, uz, rx, ry, rz', f"{path}.{key}.{side}")
    for end in ("left", "right"):
        for side in ("bottom", "top"):
            one, two = (_values((p.get(key) or {}).get(s, [])) for s in (end, side))
            for c in one:
                if c in two and float(one[c]) != float(two[c]):
                    _refuse(f"{end} and {side} share a corner and give {c} different values there, "
                            f"{float(one[c]):.6g} and {float(two[c]):.6g} (m, rad); give both sides one value, or leave "
                            "the component out of one", f"{path}.{key}.{side if isinstance(p[key][side], dict) else end}.{c}")


# ----------------------------------------------------------------------------- the solves

def surface_ranges(doc):
    """``(u range, v range, closed)`` of a shell document (m), refusing a range beyond its surface or a nearly closed
    seam.

    pi R is not a whole number of picometres, as every length of a rectangle is, so an end within ``SEAM_TOLERANCE``
    or ``SEAM_ROUNDING`` pi R (the larger) of +-pi R is taken as +-pi R: the mesher then joins the two ends
    (``closed``). A gap larger than that and below ``SEAM_GAP`` of the circumference would silently make a slit shell,
    and is refused; ``_check_poles`` refuses a tiny hole at a sphere's pole. With ``"closed": true`` on the surface
    the ends are +-pi R, and ymin and ymax only have to be within ``CLOSED_TOLERANCE`` of them."""
    name, p, path, kind = _entry(doc)
    grid = views.rectangle_mesh(doc, "corners")
    (x0, y0), (x1, y1) = grid.origin, grid.upper
    stype = p["surface"]["type"]
    if stype == "plane":
        return (x0, x1), (y0, y1), False
    where = f"{path}.surface.radius"
    limit = np.pi * float(p["surface"]["radius"])
    tolerance = max(SEAM_TOLERANCE, SEAM_ROUNDING * limit) * (1 + 1e-9)

    def end(value):
        return float(np.copysign(limit, value)) if abs(abs(value) - limit) <= tolerance else value
    if p["surface"].get("closed"):
        for key, value, wanted in (("ymin", y0, -limit), ("ymax", y1, limit)):
            if abs(value - wanted) > CLOSED_TOLERANCE * limit:
                base, number, unit = _seam_text(doc, limit)
                _refuse(f'a closed {stype} runs from -pi R to pi R: with "closed": true write ymin and ymax within '
                        f"{100 * CLOSED_TOLERANCE:g} % of -{number} and {number} {unit}; they are then taken as exact",
                        f"{base}.domain.{key}", "E-DOMAIN")
        y0, y1 = -limit, limit
    y0, y1 = end(y0), end(y1)
    if stype == "cylinder" and (abs(y0) > limit or abs(y1) > limit):
        _refuse(f"the cylinder's arc length v runs from -pi R to pi R ({limit:.6g} m): ymin and ymax must "
                f"lie in it{_full_circumference(doc, limit)}", where, "E-DOMAIN")
    if stype == "sphere":
        if abs(y0) > limit or abs(y1) > limit:
            _refuse(f"the sphere's v (longitude arc) runs from -pi R to pi R ({limit:.6g} m): ymin and ymax must lie in "
                    f"it{_full_circumference(doc, limit)}", where, "E-DOMAIN")
        x0, x1 = (0.0 if abs(x0) <= tolerance else x0), end(x1)
        _check_poles(doc, x0, x1, limit)
    closed = y0 == -limit and y1 == limit
    gap = 2 * limit - (y1 - y0)
    if not closed and gap < SEAM_GAP * 2 * limit:
        base, number, unit = _seam_text(doc, limit)
        _refuse(f"the {stype} is almost closed: ymin and ymax leave a gap of {gap:.3g} m, so its seam would stay open "
                f"and the shell would be solved as a slit one. To join the seam give the surface \"closed\": true, or "
                f"write the full circumference, \"ymin\": -{number}, \"ymax\": {number} (pi R in {unit}, to the "
                f"picometre); for a slit shell leave "
                f"a gap of at least {SEAM_GAP:g} of the circumference ({SEAM_GAP * 2 * limit:.3g} m)",
                f"{base}.domain.ymax", "E-DOMAIN")
    return (x0, x1), (y0, y1), closed


def _check_poles(doc, x0, x1, limit):
    """Refuse a sphere that runs past a pole, or stops just short of it.

    The mesher joins the vertices of a pole only at u = 0 and u = pi R; elsewhere they are a ring around a hole. The
    smaller the hole, the thinner its triangles: below 1e-8 R rounding swamps a static answer, and below about 1e-5 R
    the eigensolver gives up. ``POLE_HOLE`` keeps a hundred times that distance."""
    width = POLE_HOLE * limit / np.pi
    for key, hole in (("xmin", x0), ("xmax", limit - x1)):
        if hole == 0 or hole >= width:
            continue
        base, number, unit = _seam_text(doc, limit)
        told = '"xmin": 0' if key == "xmin" else f'"xmax": {number} (pi R in {unit})'
        if hole < 0:
            _refuse(f"the sphere's u (colatitude arc) runs from 0 to pi R ({limit:.6g} m) and {key} is past its pole; for "
                    f"the whole pole write {told}", f"{base}.domain.{key}", "E-DOMAIN")
        _refuse(f"the sphere stops {hole:.3g} m short of its pole and would keep a hole there, too small to solve "
                f"reliably. For the whole pole write {told}; for a hole on purpose give it a radius of at least "
                f"{POLE_HOLE:g} R ({width:.3g} m)", f"{base}.domain.{key}", "E-DOMAIN")


def _seam_text(doc, limit):
    """The rectangle's path and pi R as a number of its ``length_unit``, rounded to the picometre."""
    from decimal import Decimal, localcontext

    from .geometry_document import pm_per_length_unit
    from .steady_boundary_contract import rect_geometry_03
    base = rect_geometry_03(doc)[0]
    block = doc.data["geometry"]
    for key in base.split(".")[1:]:
        block = block[key]
    symbol, per_unit = pm_per_length_unit(block["length_unit"], f"{base}.length_unit")
    with localcontext(prec=20):
        number = Decimal(round(limit * 1e12)) * per_unit.denominator / per_unit.numerator
    return base, format(number.normalize(), "f"), symbol


def _full_circumference(doc, limit):
    _base, number, unit = _seam_text(doc, limit)
    return ('; for the full circumference give the surface "closed": true, or write '
            f'"ymin": -{number}, "ymax": {number} in {unit}')


def _closed(doc, p):
    """Whether the seam of a cylinder or sphere is joined."""
    return p["surface"]["type"] != "plane" and surface_ranges(doc)[2]


def surface_map(surface):
    """``points (n, 2) -> (n, 3)`` of the parameter rectangle onto a surface (u, v lengths in m)."""
    stype = surface["type"]
    if stype == "plane":
        return lambda q: np.stack([q[:, 0], q[:, 1], np.zeros(len(q))], 1)
    radius = float(surface["radius"])
    if stype == "cylinder":
        return lambda q: np.stack([q[:, 0], radius * np.sin(q[:, 1] / radius), radius * np.cos(q[:, 1] / radius)], 1)
    return lambda q: np.stack([radius * np.sin(q[:, 0] / radius) * np.cos(q[:, 1] / radius),
                               radius * np.sin(q[:, 0] / radius) * np.sin(q[:, 1] / radius),
                               radius * np.cos(q[:, 0] / radius)], 1)


def _second_grid(doc):
    """The ``mechanics_mesh_check.SecondGrid`` of a document that asks for the check, or its refusal."""
    name, p, path, kind = _entry(doc)
    grid = views.rectangle_mesh(doc, "corners")
    around = kind == SHELL and _closed(doc, p)

    def on_vertices(cells):
        forces = p.get("point_forces") or []
        if not forces:
            return True
        x, y = (np.linspace(a, b, n + 1) for a, b, n in zip(grid.origin, grid.upper, cells))
        points = np.stack(np.meshgrid(x, y, indexing="ij"), -1).reshape(-1, 2)
        if kind == SHELL:
            points = surface_map(p["surface"])(points)
        reach = VERTEX_TOLERANCE * float(np.ptp(points, axis=0).max())
        return all(np.linalg.norm(points - [float(v) for v in pf["position"]], axis=1).min() <= reach for pf in forces)
    found = mechanics_mesh_check.second_grid(tuple(int(n) for n in grid.subdivisions), around=around,
                                             on_vertices=on_vertices, triangle_limit=MAX_TRIANGLES)
    if isinstance(found, str):
        _refuse(f"results.mesh_check: there is no second grid: {found}. Change mesh.subdivision_count, or remove "
                "mesh_check", "results.mesh_check", "E-DOMAIN")
    return found


def build_mesh(doc):
    """The plate's ``galerkin.Mesh`` or the shell's ``ShellMesh`` of a validated document."""
    name, p, path, kind = _entry(doc)
    if kind == PLATE:
        if alternating(doc):
            return alternating_rectangle(doc)
        from .mechanics import build_rectangle
        return build_rectangle(doc)
    return shell_mesh(doc)


def alternating(doc) -> bool:
    return (doc.si.get("mesh") or {}).get("cell_diagonals") == "alternating"


def alternating_rectangle(doc):
    """The document's rectangle as a ``galerkin.Mesh`` whose cell diagonals alternate, as a shell's do."""
    from galerkin.mesh import Mesh, parametric_shell_mesh
    grid = views.rectangle_mesh(doc, "corners")
    (x0, y0), (x1, y1) = grid.origin, grid.upper
    nx, ny = grid.subdivisions
    flat = parametric_shell_mesh(surface_map({"type": "plane"}), u_range=(x0, x1), v_range=(y0, y1), nx=nx, ny=ny)
    return Mesh(flat.nodes[:, :2], flat.triangles, {}, flat.boundary_edges)


def shell_mesh(doc):
    """The ``ShellMesh`` of a document with a ``surface``."""
    from galerkin.mesh import parametric_shell_mesh
    name, p, path, kind = _entry(doc)
    u_range, v_range, _closed = surface_ranges(doc)
    nx, ny = (int(n) for n in doc.si["mesh"]["subdivision_count"])
    return parametric_shell_mesh(surface_map(p["surface"]), u_range=u_range, v_range=v_range, nx=nx, ny=ny)


def vertex_at(mesh, position, where):
    """The mesh vertex at ``position`` (m); refused at the document path ``where`` when there is none."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    target = np.asarray([float(v) for v in position])
    distance = np.linalg.norm(nodes - target, axis=1)
    k = int(np.argmin(distance))
    scale = float(np.ptp(nodes, axis=0).max())
    if distance[k] > VERTEX_TOLERANCE * scale:
        _refuse(f"no mesh vertex at {target.tolist()} m (the nearest is {distance[k]:.3g} m away); give the position of "
                "a grid vertex", where)
    return k


def section_inputs(doc) -> dict:
    """The section's keyword arguments of a galerkin plate or shell solver: ``layers``, or E, nu and the thickness."""
    p = _entry(doc)[1]
    layers = plies(doc)
    if layers:
        kw = {"layers": layers}
    else:
        kw = dict(youngs_modulus=float(p["youngs_modulus"]), poisson_ratio=float(p["poisson_ratio"]),
                  thickness=float(p["thickness"]))
    if "shear_correction_factor" in p:
        kw["shear_correction_factor"] = float(p["shear_correction_factor"])
    return kw


def load_inputs(doc, mesh) -> dict:
    """The loads' keyword arguments: pressure, temperatures, point forces at mesh vertices and traction."""
    name, p, path, kind = _entry(doc)
    kw = {key: float(p[key]) for key in ("gauge_pressure", "temperature_change", "temperature_gradient") if key in p}
    forces = {}
    for i, pf in enumerate(p.get("point_forces") or []):
        k = vertex_at(mesh, pf["position"], f"{path}.point_forces[{i}].position")
        if k in forces:
            _refuse("two point forces at one vertex; give their sum", f"{path}.point_forces[{i}].position")
        forces[k] = float(pf["force"]) if kind == PLATE else tuple(float(v) for v in pf["force"])
    if forces:
        kw["force"] = forces
    if "traction" in p:
        kw["traction"] = tuple(float(v) for v in p["traction"])
    return kw


def plate_support_inputs(p) -> dict:
    kw = {"supports": dict(p["supports"])}
    if p.get("membrane_supports"):
        kw["membrane_supports"] = dict(p["membrane_supports"])
    return kw


def held_inputs(holds) -> dict:
    """galerkin's ``held``, and ``prescribed`` where components have values, of a document's ``{side: [components] or
    {component: value}}``."""
    values = {side: {c: float(v) for c, v in comps.items()} for side, comps in holds.items() if isinstance(comps, dict)}
    return {"held": {side: ("clamped" if list(comps) == ["clamped"] else tuple(comps)) for side, comps in holds.items()
                     if not isinstance(comps, dict)}, **({"prescribed": values} if values else {})}


def material_axis(p) -> dict:
    return {"material_axis": tuple(float(v) for v in p["material_axis"])} if "material_axis" in p else {}


def solver_inputs(doc, mesh):
    """``(engine function name, keyword arguments)`` of the galerkin call for a validated document."""
    name, p, path, kind = _entry(doc)
    layered = bool(mechanics_laminate.stack(doc, p, path))
    kw = {**section_inputs(doc), **load_inputs(doc, mesh)}
    if kind == PLATE:
        return ("solve_laminated_plate" if layered else "solve_mindlin_plate"), {**kw, **plate_support_inputs(p)}
    return (("solve_laminated_shell" if layered else "solve_shell"),
            {**kw, **material_axis(p), **held_inputs(p["held"])})


def _engine(function):
    import galerkin.laminated_plate as lp
    import galerkin.mindlin_plate as mp
    import galerkin.shell as sh
    return {"solve_mindlin_plate": mp.solve_mindlin_plate, "solve_laminated_plate": lp.solve_laminated_plate,
            "solve_shell": sh.solve_shell, "solve_laminated_shell": sh.solve_laminated_shell}[function]


def _sides(doc) -> tuple:
    """The rectangle's lengths along x and y, in m."""
    d = doc.si["geometry"]["domain"]
    return float(d["xmax"]) - float(d["xmin"]), float(d["ymax"]) - float(d["ymin"])


def _note_thick(doc, p, path, kw):
    """``W-PLATE-THICK``: plate theory needs a plate that is thin for the length it bends over. That is the length across
    from a held side, the shorter one where sides of both directions are held: a narrow board on its two ends is a beam."""
    thickness = float(kw["thickness"] if "thickness" in kw else sum(ply.thickness for ply in kw["layers"]))
    a, b = _sides(doc)
    spans = [length for length, pair in ((a, ("left", "right")), (b, ("bottom", "top"))) if any(s in p["supports"] for s in pair)]
    if spans and thickness > THICKNESS_LIMIT * min(spans):
        doc.diagnostics.append(Diagnostic(
            "W-PLATE-THICK", f"{path}.thickness" if "thickness" in p else path,
            f"the plate is {thickness:.4g} m thick and only {min(spans):.4g} m long across from a held side: plate theory is for "
            f"plates thinner than about {THICKNESS_LIMIT:g} of that length, so the deflection and the stress can be off by tens "
            "of per cent. Check thickness and geometry.length_unit; a body this thick is a 3D one (mechanics.elasticity3d)"))


def note_thick_shell(doc, p, path, mesh, kw):
    """``W-SHELL-THICK``: the pressure of a shell acts on its middle surface, and the face it is really on is smaller inside and larger
    outside. Inside that makes the displacement too large by the ratio of the areas; outside too small by an amount that depends on the
    shell. The stresses of thin shell theory are too low besides. Nothing is said of a pressure that is small beside the other loads."""
    pressure, surface = float(kw.get("gauge_pressure", 0.0)), p["surface"]
    if surface["type"] == "plane" or pressure == 0.0:
        return
    ratio = float(kw["thickness"] if "thickness" in kw else sum(ply.thickness for ply in kw["layers"])) / float(surface["radius"])
    if ratio <= THICK_SHELL:
        return
    others = _other_loads(mesh, kw)
    if abs(pressure) * float(mechanics_mesh_check.areas(mesh).sum()) < SMALL_PRESSURE * others:
        return
    alone = others == 0.0 and not kw.get("prescribed") and not kw.get("temperature_change") and not kw.get("temperature_gradient")
    sphere, static = surface["type"] == "sphere", doc.data["physics"][path.split(".")[1]]["type"] == SHELL
    outside = pressure > 0.0
    face = (1.0 + math.copysign(0.5, pressure) * ratio) ** (2 if sphere else 1)
    words = (f"the thickness is {ratio:.2g} of the radius, and the pressure acts on the middle surface, not on the "
             f"{'outer' if outside else 'inner'} face, whose area is {face:.3g} times as large: ")
    if static:
        if outside:
            words += f"the displacement can be too small, by up to about {100 * OUTSIDE * ratio:.0f} %"
        elif alone:
            words += f"multiply the displacement by {face:.3g}"
        else:
            words += f"a pressure {face:.3g} times as large gives a better displacement"
        words += (f". The stresses are too low in a thick shell, by up to about {100 * (SPHERE_STRESS if sphere else 1.0) * ratio:.0f} %, "
                  "the unsafe side" + ("" if outside else ", and that does not mend them"))
        body = "mechanics.elasticity3d"
    else:
        words += ("the load factor can be too high, by up to about " if outside else "the load factor can be too low, by up to about ")
        words += f"{100 * abs(face - 1.0):.0f} %" + (", the unsafe side" if outside else "")
        body = "mechanics.buckling3d"
    if ratio > BODY_SHELL:
        words += f". It is too thick for a shell: solve it as a body, with {body}"
    report_late(doc, Diagnostic("W-SHELL-THICK", path, words))


def _other_loads(mesh, kw) -> float:
    """The size (N) of the loads that are no pressure."""
    points = np.asarray(mesh.nodes, dtype=float)
    total = float(np.linalg.norm(kw.get("traction", 0.0))) * float(mechanics_mesh_check.areas(mesh).sum())
    total += sum(float(np.linalg.norm(f)) for f in (kw.get("force") or {}).values())
    for side, density in (kw.get("line_force_density") or {}).items():
        a, b = points[np.asarray(mesh.boundary_edges[side])].transpose(1, 0, 2)
        total += float(np.linalg.norm(b - a, axis=1).sum()) * float(np.linalg.norm(density))
    return total


def _note_point_stress(doc, path, mesh, solved, kw, failure):
    """``W-POINT-STRESS``: the largest stress, or the lowest reserve factor, is at a point force, or is after two halvings of the cells. It
    is P (1 + nu)/(4 pi) ln(1/r) near the force, so that every halving of the cells adds the same to the stress of the faces."""
    forces = kw.get("force") or {}
    if not forces or ("layers" in kw and failure is None):
        return
    triangles = np.asarray(mesh.triangles)
    if failure is not None:
        if not any(v in forces for v in triangles[failure.worst]):
            return
        words = "the lowest reserve factor is at a point force, where the stress has no upper limit: it falls with every finer mesh"
    else:
        thickness, points = float(kw["thickness"]), np.asarray(mesh.nodes, dtype=float)
        stress = mechanics_mesh_check.von_mises(solved, thickness)
        most, found = float(stress.max()), []
        for vertex, force in forces.items():
            around = np.flatnonzero((triangles == vertex).any(axis=1))
            force, along = np.atleast_1d(np.asarray(force, dtype=float)), 0.0
            if len(force) == 3:
                a, b, c = points[triangles[around]].transpose(1, 0, 2)
                normal = np.cross(b - a, c - a).sum(axis=0)
                normal /= np.linalg.norm(normal)
                # along the surface the stress falls as 1/r: ALONG P/(h cell), and more where less of the shell is around the force
                cell = math.sqrt(2.0 * float(mechanics_mesh_check.areas(mesh)[around].mean()))
                along = float(np.linalg.norm(force - (force @ normal) * normal)) / (thickness * cell)
                along *= ALONG * 2.0 * math.pi / _angle_around(points, triangles[around], vertex)
                force = force @ normal
            step = 1.5 * (1.0 + float(kw["poisson_ratio"])) * math.log(2.0) / math.pi * abs(float(np.sum(force))) / thickness**2
            here = float(stress[around].max())
            found.append((here + FINER_STEPS * step + (2**FINER_STEPS - 1) * min(along, here), step, along, here))
        ahead, step, along, here = max(found)
        if max(step, along) == 0.0 or ahead <= most:
            return
        words = ("the largest stress is at a point force" if here >= most else
                 f"the stress at a point force is {here:.3g} Pa here and is the largest on a finer grid") + (
                     ", where it has no upper limit: every halving of the cells about doubles it, because the force pushes along the surface" if along > step else
                     f", where it has no upper limit: every halving of the cells adds about {step:.3g} Pa")
    report_late(doc, Diagnostic("W-POINT-STRESS", f"{path}.point_forces", words + ". The value belongs to the grid and is no strength; "
                                "spread the force over the area that it really acts on, as a body, with mechanics.elasticity3d"))


def _angle_around(points, triangles, vertex) -> float:
    """The sum of the triangles' angles at ``vertex``: 2 pi inside a flat surface, pi on a straight side."""
    others = triangles[triangles != vertex].reshape(-1, 2)
    a, b = points[others[:, 0]] - points[vertex], points[others[:, 1]] - points[vertex]
    return float(np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.einsum("ij,ij->i", a, b)).sum())


def _membrane_stiffness(kw):
    """A (3, 3) N/m, in the order xx, yy, xy, of the section in the solver's arguments."""
    if "layers" in kw:
        from galerkin.laminated_plate import laminate_stiffness
        return laminate_stiffness(kw["layers"]).extensional_stiffness
    nu = kw["poisson_ratio"]
    return kw["youngs_modulus"]*kw["thickness"]/(1 - nu**2)*np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu)/2]])


def _solve(doc):
    """``(mesh, engine result)`` of a document's linear solve."""
    mesh = build_mesh(doc)
    function, kw = solver_inputs(doc, mesh)
    return mesh, _engine(function)(mesh, **kw)


def _on_more_cells(doc, times):
    """``(mesh, engine result, keyword arguments)`` of the document on ``times`` the cells each way; None above ``MOST_FINER``."""
    other = doc.copy()
    counts = [int(k) * int(n) for n, k in zip(doc.si["mesh"]["subdivision_count"], times)]
    if 2 * counts[0] * counts[1] > MOST_FINER:
        return None
    other.si["mesh"]["subdivision_count"] = counts
    mesh, solved = _solve(other)
    return mesh, solved, solver_inputs(other, mesh)[1]


def vertex_displacement(mesh, solved):
    """The displacement at the vertices: (N, 3), or the deflection (N,) of an isotropic plate."""
    n = len(mesh.nodes)
    if not hasattr(solved, "deflection"):
        return np.asarray(solved.displacement)[:n]
    if hasattr(solved, "displacement"):
        return np.column_stack([np.asarray(solved.displacement)[:n], np.asarray(solved.deflection)[:n]])
    return np.asarray(solved.deflection)[:n]


def _mesh_check(doc, mesh, solved, kw):
    """The ``MeshCheck`` a document asks for, with its warning on the document; None otherwise."""
    if not doc.si["results"].get("mesh_check"):
        return None
    name, p, path, kind = _entry(doc)
    section = "shell" if kind == SHELL else "laminated_plate" if "layers" in kw else "isotropic_plate"
    grid = _second_grid(doc)

    def again(other):
        return rectangle_mesh_check._second(_solve, other)[0]
    check = rectangle_mesh_check.or_not_compared(doc, lambda: mechanics_mesh_check.run(
        doc, mesh, solved, kw, grid, solve=again, displacement=vertex_displacement, kind=section, triangle_limit=MAX_TRIANGLES,
        linear_only="failure" in p), "mesh.subdivision_count")
    if isinstance(check, rectangle_mesh_check.NotCompared):
        return check
    if check.large:
        from physmat.units import Diagnostic
        doc.diagnostics.append(Diagnostic(mechanics_mesh_check.CODE, "mesh.subdivision_count", check.statement()))
    return check


def run_shell(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    name, p, path, kind = _entry(doc)
    t0 = time.perf_counter()
    mesh = build_mesh(doc)
    function, kw = solver_inputs(doc, mesh)
    t_mesh = time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solved = _engine(function)(mesh, **kw)
    except ValueError as exc:
        raise DocumentError(f"{path}: the {kind} solve refused the document: {exc}", path=path,
                            code="E-CONTRACT") from exc
    failure = None
    if "failure" in p:
        failure = mechanics_laminate.evaluate(doc, p, path, kind, mesh, _engine(function), solved, kw,
                                              mechanics_laminate.stack(doc, p, path))
    from . import _small_strain
    _small_strain.note(doc, float(np.linalg.norm(np.asarray(solved.rotation), axis=-1).max(initial=0.0)),
                       follow=_small_strain.shell_path(p, plate=kind == PLATE))
    if kind == SHELL:
        if solved.large_deflection_ratio is not None:
            _small_strain.note_ratio(doc, solved.large_deflection_ratio, _small_strain.shell_path(p))
    elif p.get("temperature_change") or p.get("temperature_gradient"):
        thickness = kw["thickness"] if "thickness" in kw else sum(ply.thickness for ply in kw["layers"])
        _small_strain.note_heated_plate(doc, float(np.abs(np.asarray(solved.deflection)).max())/float(thickness))
    else:
        _small_strain.note_plate(doc, mesh, solved, _membrane_stiffness(kw))
    t_solve = time.perf_counter() - t0
    _thermal_buckling_shell.note(doc, mesh, solved, kw, _engine(function), kind == PLATE, lambda times: _on_more_cells(doc, times))
    _layer_shear_check.after_solve(doc, solved, mesh, kw, _engine(function), path)
    if kind == PLATE:
        _note_thick(doc, p, path, kw)
        _plate_mesh_check.after_solve(doc, mesh, solved, kw, lambda other: (*_solve(other), solver_inputs(other, build_mesh(other))[1]),
                                      MAX_TRIANGLES)
    elif p["surface"]["type"] == "plane" and _plate_mesh_check.is_bent(mesh, solved):
        def written_as_plate(other):
            grid, found = _solve(other)
            return _plate_mesh_check.as_plate(grid, found, solver_inputs(other, grid)[1])

        _plate_mesh_check.after_solve(doc, *_plate_mesh_check.as_plate(mesh, solved, kw), written_as_plate, MAX_TRIANGLES,
                                      _plate_mesh_check.MOST_SHELL)
    if kind == SHELL:
        note_thick_shell(doc, p, path, mesh, kw)
    _note_point_stress(doc, path, mesh, solved, kw, failure)
    _edge_stress_check.after_solve(doc, path, mesh, solved, kw, p, failure, kind == SHELL or alternating(doc), kind == SHELL and _closed(doc, p))
    check = _mesh_check(doc, mesh, solved, kw)
    result = ShellRunResult(doc, mesh, solved, function, kw, {"mesh": t_mesh, "solve": t_solve}, failure, check)
    if kind == SHELL and check is None:
        result.mesh_note = _shell_mesh_check.after_solve(doc, mesh, solved, kw, p, _solve, MAX_TRIANGLES)
    if result.imbalance() > FORCE_BALANCE_LIMIT:
        doc.diagnostics.append(Diagnostic(
            "W-FORCE-BALANCE", path, f"the supports' force and the loads differ by {result.imbalance():.3g} of their size, more "
            f"than {FORCE_BALANCE_LIMIT:g}: do not use the forces of this run. A plate or shell that is very thin for its "
            "width can lose this much to round-off"))
    peak = result.peak()
    printed = [doc.summary(), f"{function}: {len(mesh.triangles)} triangles; largest |displacement| {peak:.6g} m; "
               f"strain energy {float(solved.strain_energy):.6g} J"]
    if result.von_mises() is not None:
        printed.append(f"largest von Mises stress on the faces {result.von_mises():.6g} Pa (at the centres of the triangles)")
    if failure is not None:
        printed += failure.lines()
    else:                                               # with failure every warning is printed below
        printed += [f"warning {d.code} at {d.path}: {d.message}" for d in doc.diagnostics if d.code == "W-FORCE-BALANCE"]
    entry = result.mesh_check_entry()
    if entry is not None:
        printed.append("mesh check: " + (entry["statement"] if "statement" in entry else entry["note"]))
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        if failure is not None:                         # the log lists every diagnostic itself
            printed += [f"warning {d.code} at {d.path}: {d.message}" for d in doc.diagnostics if d.severity == "warning"]
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

class ShellRunResult:
    """The result of a ``mechanics.plate2d`` or ``mechanics.shell3d`` run: the mesh (metres), galerkin's result
    (``solved``: ``MindlinPlateResult``, ``LaminatedPlateResult`` or ``ShellResult``), the engine function and its
    keyword arguments, with ``failure`` its ``mechanics_laminate.Failure`` and with ``results.mesh_check`` the
    ``mechanics_mesh_check.MeshCheck``."""

    result_formats, field_layouts, fields = RESULT_FORMATS, FIELD_LAYOUTS, FIELDS

    def __init__(self, doc, mesh, solved, function, inputs, timings, failure=None, mesh_check=None):
        self.doc = doc
        self.mesh = mesh
        self.solved = solved
        self.function = function
        self.inputs = inputs
        self.timings = timings
        self.failure = failure
        self.mesh_check = mesh_check
        #: what ``_shell_mesh_check`` did about a curved shell
        self.mesh_note = None
        self.log = []
        self.physics_type = _entry(doc)[3]
        self.result_format = self.result_formats[self.physics_type]
        self.field_layout = self.field_layouts[self.physics_type]

    def reaction_total(self):
        """The supports' total force (N): a plate's along z, a shell's (3,) with what its edge midpoints take."""
        s = self.solved
        return (np.sum(list(s.support_force.values()), axis=0) if self.physics_type == SHELL
                else np.sum(np.asarray(s.reaction_force), axis=0))

    def force_size(self) -> float:
        """The sum of the sizes (N) of the supports' forces and the loads."""
        s = self.solved
        parts = list(s.support_force.values()) if self.physics_type == SHELL else s.reaction_force
        return float(sum(np.abs(v).sum() for v in parts)) + float(np.abs(np.asarray(s.applied_force)).sum())

    def imbalance(self) -> float:
        """The supports' force plus the loads, over ``force_size`` or, if more, the strain energy over the largest
        displacement: a shell that only expands has no forces but rounding, which is no imbalance. Where loads or moved
        supports do the work, that quotient stays below their force."""
        difference = self.reaction_total() + np.sum(np.asarray(self.solved.applied_force, dtype=float), axis=0)
        moved = max(self.peak(), float(np.abs(getattr(self.solved, "displacement", 0.0)).max()))
        size = max(self.force_size(), abs(float(self.solved.strain_energy)) / moved if moved > 0 else 0.0)
        return float(np.abs(difference).max()) / size if size > 0 else 0.0

    def mesh_check_entry(self) -> dict | None:
        """The summary's ``mesh_check``: the comparison, one note on a curved shell that was not checked, else None."""
        if self.mesh_check is not None:
            return self.mesh_check.summary()
        return self.mesh_note

    def peak(self) -> float:
        s = self.solved
        if self.physics_type == PLATE:
            return float(np.max(np.abs(s.deflection)))
        return float(np.max(np.linalg.norm(s.displacement[:len(self.mesh.nodes)], axis=1)))

    def von_mises(self) -> float | None:
        """The largest von Mises stress (Pa) of an isotropic section, None for a laminate."""
        thickness = self.inputs.get("thickness")
        return None if thickness is None else mechanics_mesh_check.largest_von_mises(self.solved, float(thickness))

    def arrays(self) -> dict:
        s = self.solved
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "edges": np.asarray(s.edges, dtype=np.int64)}
        for key in ("deflection", "rotation", "displacement", "curvature", "strain", "membrane_force_per_width",
                    "moment_per_width", "shear_force_per_width", "transverse_shear_strain"):
            # galerkin's shell strains are per facet frame and are not part of this result layout
            if hasattr(s, key) and not (self.physics_type == SHELL and key in ("curvature", "strain")):
                out[key] = np.asarray(getattr(s, key), dtype=float)
        if hasattr(s, "frame"):
            out["frame_transform"] = np.asarray(s.frame, dtype=float)
        out["applied_force"] = np.asarray(s.applied_force, dtype=float)
        out["reaction_force"] = np.asarray(s.reaction_force, dtype=float)
        if self.failure is not None:
            out.update(self.failure.arrays())
        return out

    def laminate(self):
        """galerkin's ``LaminateStiffness`` of the layers (None for an isotropic section)."""
        if "layers" not in self.inputs:
            return None
        from galerkin.laminated_plate import laminate_stiffness
        kw = {k: self.inputs[k] for k in ("shear_correction_factor",) if k in self.inputs}
        return laminate_stiffness(self.inputs["layers"], **kw)

    def engine(self) -> str:
        return (f"galerkin.{'shell' if self.physics_type == SHELL else self.function.split('solve_')[1]}."
                f"{self.function}")

    def values(self) -> dict:
        """The summary's own values of this kind of run."""
        from .results_common import value_object as vo
        s = self.solved
        return {"strain_energy": vo(float(s.strain_energy), "strain_energy"),
                "maximum_displacement": vo(self.peak(), "maximum_displacement"),
                **({} if self.von_mises() is None else
                   {"maximum_von_mises_stress": vo(self.von_mises(), "maximum_von_mises_stress")}),
                # a component below 1e-9 of the forces' size is round-off
                "reaction_force_total": [float(v) if abs(v) > 1e-9 * self.force_size() else 0.0
                                         for v in np.atleast_1d(self.reaction_total())],
                "rounding_error_estimate": float(s.rounding_error_estimate)}

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        doc = self.doc
        name, p, path, kind = _entry(doc)
        arrays = self.arrays()
        fields = {k: {"quantity": self.fields[k][0], "location": self.fields[k][1], "shape": list(a.shape),
                      "components": self.fields[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        s = self.solved
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": kind,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "engine": self.engine(),
                  "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                           "edges": int(len(s.edges))},
                  "study": dict(doc.si["study"]),
                  **self.values()}
        if self.physics_type == PLATE and alternating(doc):
            result["mesh"]["cell_diagonals"] = "alternating"
        if "surface" in p:
            result["surface"] = dict(p["surface"])
            if kind == SHELL:
                result["supports"] = {
                    side: {"support_force": results_common.tagged_array(s.support_force[side], "support_force"),
                           "support_moment": results_common.tagged_array(s.support_moment[side], "support_moment")}
                    for side in s.support_force}
            if surface_ranges(doc)[2]:
                result["mesh"]["closed"] = True
        stiffness = self.laminate()
        if stiffness is not None:
            result["layers"] = [{"material": layer["material"], "thickness": vo(float(layer["thickness"]), "thickness"),
                                 "rotation": vo(float(layer.get("rotation", 0.0)), "rotation")}
                                for _, layer in mechanics_laminate.stack(doc, p, path)]
            result["laminate"] = {key: [[float(v) for v in row] for row in np.asarray(getattr(stiffness, key))]
                                  for key in ("extensional_stiffness", "coupling_stiffness", "bending_stiffness",
                                              "transverse_shear_stiffness")}
        if self.failure is not None:
            result["failure"] = self.failure.summary(self.mesh)
        entry = self.mesh_check_entry()
        if entry is not None:
            result["mesh_check"] = entry
        results_common.dumps_summary(result)
        return result

    def _array_items(self):
        yield from self.arrays().items()

    def save(self, outdir):
        """``summary.json``, ``fields.npz`` (with ``result_format``, ``field_layout`` and ``metadata_json``),
        ``model.json`` and ``log.txt``, written as ``joule.steady3d`` writes them."""
        from . import results_common
        from .joule3d import _write_npz
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete plate or shell result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                extra = {"result_format": self.result_format, "field_layout": self.field_layout,
                         "metadata_json": results_common.metadata_json(summary)}
                owned.write("fields.npz", lambda f: _write_npz(f, self._array_items(), extra, INFINITE))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def _pressure_words(doc, p, path, kind) -> str:
    """The pressure as written; on a plate also its total, which shows a pressure kept while the size changed."""
    from .thermal import _authored
    words = f"gauge_pressure {_authored(doc, f'{path}.gauge_pressure')}"
    if kind != PLATE:
        return words
    a, b = _sides(doc)
    force = float(p["gauge_pressure"]) * a * b
    return words + f" over {a * b:.6g} m^2 = {force:.4g} N, the weight of {abs(force) / 9.80665:.4g} kg"


def summary_lines(doc) -> list:
    """The lines that say what a document solves, for ``summary_shell`` and the kinds that read the same entry."""
    doc.validate()
    from .thermal import _authored
    name, p, path, kind = _entry(doc)
    stack = mechanics_laminate.stack(doc, p, path)
    section = (f"{len(stack)} ply laminate" + (f" {p['laminate']}" if "laminate" in p else "") if stack else
               f"isotropic, thickness {_authored(doc, f'{path}.thickness')}")
    nx, ny = (int(v) for v in doc.si["mesh"]["subdivision_count"])
    what = "a plate in its rectangle" if kind == PLATE else f"a {p['surface']['type']} shell over its rectangle"
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: {kind}, {what}; {section}; {nx} x {ny} cells ({2 * nx * ny} triangles)"]
    held = p.get("supports") if kind == PLATE else p.get("held")
    free = [side for side in SIDES if side not in held] if kind == PLATE else []
    out.append("  " + ("supports " if kind == PLATE else "held ") + ", ".join(
        f"{side} " + (v if isinstance(v, str) else ", ".join(f"{c} = {_authored(doc, f'{path}.held.{side}.{c}')}" for c in v)
                      if isinstance(v, dict) else "/".join(v)) for side, v in (held or {}).items())
               + (f"; free: {', '.join(free)}" if free else ""))
    if kind == PLATE:
        a, b = _sides(doc)
        out.append(f"  seen from above, left and right are the two sides of {b:.6g} m, bottom and top those of {a:.6g} m")
    loads = [_pressure_words(doc, p, path, kind) if k == "gauge_pressure" else k for k in ("gauge_pressure", "traction", "point_forces", "temperature_change", "temperature_gradient")
             if k in p]
    out.append("  loads " + (", ".join(loads) if loads else "none"))
    if "failure" in p:
        out.append(f"  failure {p['failure']['criterion']}; study {doc.si['study']['type']}")
    return out


def summary_shell(doc) -> str:
    kind = _entry(doc)[3]
    return "\n".join([*summary_lines(doc), f"  result: {RESULT_FORMATS[kind]}; layout: {FIELD_LAYOUTS[kind]}"])


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=59,
    validate=validate_shell, run=run_shell, summary=summary_shell,
    result_types=(ShellRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.plate2d and mechanics.shell3d",
    slots=all_slots(), forms_03=frozenset({"rect"})))
KINDS = (KIND,)
