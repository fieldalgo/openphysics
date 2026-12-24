# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""3D linear static piezoelectricity on a ``3d`` component (format 0.3): the kind ``piezoelectric3d``.

``piezoelectric.static3d`` connects a document to ``galerkin.piezoelectric3d.solve_piezoelectric_3d`` on P1
tetrahedra. The geometry, mesh routes, boundary names, supports ({boundary: "fixed" | "roller"}), traction,
gauge_pressure and body_force_density are those of ``mechanics.elasticity3d`` (its helpers are reused). Each
material gives the full e-form constants in the mesh axes: ``elasticity_tensor`` c^E (36 values, Voigt
xx, yy, zz, yz, xz, xy, row-major, engineering shear), ``piezoelectric_stress_coefficient`` e (18 values) and
``relative_permittivity`` eps^S/eps0 (a number or 9 values). The physics entry gives the electrodes:
``electric_potential`` {boundary: voltage} and ``floating_electrodes`` [boundary, ...] (open circuit: one shared
unknown potential, zero total charge), and optionally ``surface_charge_density`` {boundary: C/m^2} on other
boundaries. Every other outer face is traction free with zero normal D.
"""

from __future__ import annotations

import copy
import time

import numpy as np
from scipy.constants import epsilon_0

from . import mechanics3d as m3, thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TYPE = "piezoelectric.static3d"
KIND_NAME = "piezoelectric3d"
RESULT_FORMAT = "piezoelectric.static3d-result-v1"
FIELD_LAYOUT = "piezoelectric3d-p1-node-tet-regions-v1"
#: element_order 2: node arrays over every ten-node dof, ``tetrahedra`` (T, 10), the stress and the fields the volume mean of each
FIELD_LAYOUT_P2 = "piezoelectric3d-p2-node-tet-regions-v1"
MATERIAL_KEYS = ("elasticity_tensor", "piezoelectric_stress_coefficient", "relative_permittivity")
LOAD_KEYS = ("traction", "gauge_pressure")
_BOUNDARY_KEYS = (("supports", "A support"), ("traction", "A load"), ("gauge_pressure", "Pressure"),
                  ("electric_potential", "An electrode"), ("surface_charge_density", "A surface charge"))
_SIZES = {"elasticity_tensor": (6, 6), "piezoelectric_stress_coefficient": (3, 6)}
_WORDS = {"elasticity_tensor": "elasticity tensor", "piezoelectric_stress_coefficient":
          "piezoelectric stress coefficient", "relative_permittivity": "relative permittivity"}
_T = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"]
_VOIGT = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None),
    "tetrahedron_regions": (None, "tetrahedra", None),
    "displacement": ("displacement", "nodes", ["x", "y", "z"]),
    "electric_potential": ("electric_potential", "nodes", None),
    "stress": ("stress", "tetrahedra", list(_T)),
    "electric_field": ("electric_field", "tetrahedra", ["x", "y", "z"]),
    "electric_flux_density": ("electric_flux_density", "tetrahedra", ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "nodes", ["x", "y", "z"]),
    "prescribed_node_ids": (None, "prescribed_dofs", None),
    "prescribed_components": (None, "prescribed_dofs", None),
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + TYPE + "}"

    def q(key, quantity, forms=("QS", "AV"), **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **extra}

    def obj(key, **extra):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **extra}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    no_heat = f"{TYPE} has no heat"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           obj("supports", required=True),
           {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
           obj("electric_potential", required=True), q("electric_potential.*", "electric_potential"),
           {"pattern": f"{p}.floating_electrodes", "kind": "structural", "forms": ["LIST"], "default": [],
            "default_reason": "structural default: no floating electrode"},
           {"pattern": f"{p}.floating_electrodes[]", "kind": "string"},
           obj("surface_charge_density"), q("surface_charge_density.*", "surface_charge_density"),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS)},
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)"),
           refused("prescribed_displacement", f"{TYPE} takes supports: {{boundary: \"fixed\" | \"roller\"}}"),
           refused("prescribed_electric_potential", f"{TYPE} takes electrodes: electric_potential {{boundary: "
                   "voltage}}"),
           refused("frequency", f"{TYPE} is static; a frequency is not read"),
           refused("mode_count", f"{TYPE} is static; mode_count is not read"),
           refused("gravitational_acceleration", "gravity needs mass_density, which this type does not read; give "
                   "the weight as body_force_density"),
           refused("force", "point loads are not supported; give a traction on a boundary"),
           refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the pressure "
                   "above the surroundings)", "E-ABSOLUTE-AS-LOAD"),
           refused("plane", f"{TYPE} solves the 3d body; plane is a 2D key")]
    out += [refused(key, f"{TYPE} takes it from materials.<m>") for key in MATERIAL_KEYS]
    out += [refused(key, f"{TYPE} reads the full tensors elasticity_tensor, piezoelectric_stress_coefficient "
                         "and relative_permittivity from materials.<m>")
            for key in ("youngs_modulus", "poisson_ratio", "mass_density")]
    out += [refused(key, no_heat) for key in ("stress_free_temperature", "prescribed_temperature", "inward_heat_flux",
                                               "convection", "heat_source_density", "linear_expansion_coefficient")]
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": {TYPE: list(MATERIAL_KEYS)}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one static solve"}]
    return tuple(out)


def _refuse_03(tree):
    """A piezoelectric.static3d document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- materials

def material_tensors(doc, mname):
    """``(c (6, 6) Pa, e (3, 6) C/m^2, relative permittivity (3, 3))`` of material ``mname``, checked at its
    paths: the number of values, symmetry and positive definiteness."""
    spec = doc.si["materials"][mname]
    where = f"materials.{mname}"
    out = []
    for key in MATERIAL_KEYS:
        value = spec[key]
        if key == "relative_permittivity":
            if isinstance(value, list):
                if len(value) != 9:
                    _refuse(f"{where}.{key}: a relative permittivity tensor has 9 values (3 x 3, row-major); found "
                            f"{len(value)}", f"{where}.{key}", "E-VALUE-FORM")
                a = np.array(value, dtype=float).reshape(3, 3)
            else:
                if isinstance(value, complex) or (hasattr(value, "imag") and getattr(value, "imag", 0) != 0):
                    _refuse(f"{where}.{key}: {TYPE} takes a real (lossless) permittivity", f"{where}.{key}",
                            "E-DOMAIN")
                a = float(np.real(value)) * np.eye(3)
        else:
            shape = _SIZES[key]
            if not isinstance(value, list) or len(value) != shape[0] * shape[1]:
                count = len(value) if isinstance(value, list) else 1
                _refuse(f"{where}.{key}: the {_WORDS[key]} has {shape[0] * shape[1]} values ({shape[0]} x "
                        f"{shape[1]}, Voigt, row-major); found {count}", f"{where}.{key}", "E-VALUE-FORM")
            a = np.array(value, dtype=float).reshape(shape)
        if not np.all(np.isfinite(a)):
            _refuse(f"{where}.{key}: every value is finite", f"{where}.{key}", "E-DOMAIN")
        if key != "piezoelectric_stress_coefficient":
            scale = float(np.max(np.abs(a)))
            if not np.all(np.abs(a - a.T) <= 1e-12 * scale):
                _refuse(f"{where}.{key}: the {_WORDS[key]} must be symmetric", f"{where}.{key}", "E-DOMAIN")
            if scale == 0 or np.min(np.linalg.eigvalsh(a)) <= 0:
                _refuse(f"{where}.{key}: the {_WORDS[key]} must be positive definite", f"{where}.{key}", "E-DOMAIN")
        out.append(a)
    return tuple(out)


def _check_materials(doc, plan):
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        for key in MATERIAL_KEYS:
            if key not in materials[mname]:
                _refuse(f"{where}.{key}: {mname} gives no {_WORDS[key]}; {TYPE} needs {key} for every material",
                        f"{where}.{key}", "E-PROPERTY-MISSING")
        material_tensors(doc, mname)


# ----------------------------------------------------------------------------- validation

def validate_piezoelectric3d(doc) -> None:
    if doc.si is None:
        _refuse(f"{TYPE} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {TYPE} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {TYPE} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    _check_materials(doc, plan)
    if not p.get("supports"):
        _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    if not p.get("electric_potential"):
        _refuse(f"{path}.electric_potential: give at least one electrode with a voltage, such as {{\"z0\": "
                "\"0 V\"}} (floating electrodes do not fix the potential)", f"{path}.electric_potential",
                "E-KEY-MISSING")
    for key, need in _BOUNDARY_KEYS:
        for boundary in p.get(key) or {}:
            m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    floating = list(p.get("floating_electrodes") or [])
    for i, boundary in enumerate(floating):
        where = f"{path}.floating_electrodes[{i}]"
        m3._check_name(plan, comp, boundary, where, "An electrode")
        if boundary in (p.get("electric_potential") or {}):
            _refuse(f"{where}: {boundary!r} is also in electric_potential; an electrode either has a voltage or "
                    "floats", where)
        if boundary in floating[:i]:
            _refuse(f"{where}: {boundary!r} is listed twice", where)
    for boundary in p.get("surface_charge_density") or {}:
        if boundary in (p.get("electric_potential") or {}) or boundary in floating:
            where = f"{path}.surface_charge_density.{boundary}"
            _refuse(f"{where}: {boundary!r} is an electrode; an electrode's charge is a result, not a load", where)
    traction = p.get("traction") or {}
    for boundary, vector in traction.items():
        m3._vector3(vector, f"{path}.traction.{boundary}", "traction")
    for boundary in p.get("gauge_pressure") or {}:
        if boundary in traction:
            _refuse(f"{path}.gauge_pressure.{boundary}: {boundary!r} also has a traction; give that boundary one "
                    "entry", f"{path}.gauge_pressure.{boundary}")
    if p.get("body_force_density") is not None:
        m3._vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    named = [k for key in ("supports",) + LOAD_KEYS for k in p.get(key) or {}]
    m3.support_notes(doc, plan, comp, named, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {TYPE} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {TYPE} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- solver inputs

def _spaces(doc, mesh, route, built):
    """``(the QuadraticMesh3D at element_order 2 or None, fixed, {support: pairs}, {support: components})``, after the size and the
    rigid motions are checked."""
    quadratic = m3.quadratic_space(doc, mesh)            # the coupled system is factored
    fixed, supports, axes = m3.support_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    if quadratic is not None:
        fixed, supports, axes = m3.support_inputs(doc, mesh, built, quadratic)
    return quadratic, fixed, supports, axes


def solver_inputs(doc, mesh, built, fixed, axes, quadratic=None):
    """``(keyword arguments of solve_piezoelectric_3d, the mesh its tags are on)``: materials per region,
    supports per node, electrodes as node ids per boundary, traction and surface charge by face tag. With ``quadratic`` the ids are
    those of every ten-node dof of the faces."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    traction, load_mesh = m3._load_inputs(doc, mesh, built, axes)
    traction, charge, load_mesh = _charge_inputs(doc, mesh, built, traction, load_mesh, path)
    table = t3._region_materials(doc, mesh)
    tensors = {r: material_tensors(doc, mat) for r, mat in table.items()}
    held = {}
    for node, c in fixed:
        held.setdefault(int(node), [None, None, None])[c] = 0.0
    electrodes = {}
    for key, value in (p.get("electric_potential") or {}).items():
        electrodes[key] = (_electrode_nodes(doc, mesh, built, key, f"{path}.electric_potential.{key}", quadratic), float(value))
    for i, key in enumerate(p.get("floating_electrodes") or []):
        electrodes[key] = (_electrode_nodes(doc, mesh, built, key, f"{path}.floating_electrodes[{i}]", quadratic), None)
    body = p.get("body_force_density")
    kwargs = {"elasticity_tensor": {r: t[0] for r, t in tensors.items()},
              "piezoelectric_stress_coefficient": {r: t[1] for r, t in tensors.items()},
              "relative_permittivity": {r: t[2] for r, t in tensors.items()},
              "electrodes": electrodes,
              "prescribed_displacement": {n: tuple(v) for n, v in sorted(held.items())},
              "traction": traction or None, "surface_charge_density": charge or None,
              "body_force_density": None if body is None else [float(v) for v in body],
              "element_order": 1 if quadratic is None else 2}
    return kwargs, load_mesh


def _charge_inputs(doc, mesh, built, traction, load_mesh, path):
    """``(traction, charge {tag: C/m^2}, the mesh of both)``: the surface charge added to the tags of ``load_mesh``,
    on which ``traction`` is given. The solver reads one tag per face, so a face with a traction and a charge keeps
    its traction's tag when the charge covers that whole tag, and otherwise moves to a tag of its own that carries
    both. Refused: two charge names sharing a mesh face."""
    _name, p = next(iter(doc.si["physics"].items()))
    extra, charge, owner = {}, {}, {}
    left = {tag: thermal3d_natural.face_keys(load_mesh.tagged_faces[tag]) for tag in traction}
    loaded = {f: tag for tag, faces in left.items() for f in faces}
    traction = dict(traction)
    for key, value in (p.get("surface_charge_density") or {}).items():
        where = f"{path}.surface_charge_density.{key}"
        faces = thermal3d_natural.selection_faces(doc, mesh, built, key)        # on the mesh as made, not as loaded
        if not len(faces):
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        rows = [tuple(f) for f in np.sort(faces, axis=1).tolist()]
        other = next((owner[f] for f in rows if f in owner), None)
        if other is not None:
            _refuse(f"{where}: {key!r} shares mesh faces with {other!r}, which also has a surface charge; give each "
                    "face one charge", where)
        owner.update(dict.fromkeys(rows, key))
        holder = [loaded.get(f) for f in rows]
        for tag in dict.fromkeys(holder):                   # the faces of each traction, and those of none
            part = faces[[h == tag for h in holder]]
            keys = thermal3d_natural.face_keys(part)
            if tag is None:
                same = key in load_mesh.tagged_faces and thermal3d_natural.face_keys(load_mesh.tagged_faces[key]) == keys
                new = key if same else f"selection:{key}"
            elif keys == left[tag]:
                new, same = tag, True
            else:
                new, same = f"{tag}&charge:{key}", False
                left[tag] -= keys
                traction[new] = traction[tag]
            charge[new] = float(value)
            if not same:
                extra[new] = part
    return traction, charge, m3.with_face_tags(load_mesh, extra)


def _electrode_nodes(doc, mesh, built, key, where, quadratic=None):
    faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
    if not len(faces):
        _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
    return np.unique(np.asarray(faces, dtype=np.int64) if quadratic is None else m3.lift_faces(quadratic, faces))


def _electrode_paths(p, name):
    out = {key: f"physics.{name}.electric_potential.{key}" for key in (p.get("electric_potential") or {})}
    out.update({key: f"physics.{name}.floating_electrodes[{i}]" for i, key in enumerate(p.get("floating_electrodes")
                                                                                       or [])})
    return out


# ----------------------------------------------------------------------------- run

def run_piezoelectric3d(doc, verbose=True):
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


def solve_piezoelectric3d(doc, mesh, verbose=True):
    """Solve a ``piezoelectric.static3d`` document on an existing mesh (``build_thermal3d_mesh``'s result for the
    document, or its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_piezoelectric3d", TYPE)
    return _solve(doc, mesh, route, built, 0.0, verbose)


def piezoelectric3d_supports(document, mesh) -> dict:
    """The displacement components each support of a ``piezoelectric.static3d`` document holds on a mesh."""
    doc, mesh, _route, built = m3._accepted(document, mesh, "piezoelectric3d_supports", TYPE)
    _fixed, _by_key, axes = m3.support_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_piezoelectric3d(document, mesh) -> None:
    """Refuse a ``piezoelectric.static3d`` document on a mesh as ``run`` refuses it before the solve. Nothing is
    solved."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_piezoelectric3d", TYPE)
    quadratic, fixed, _by_key, axes = _spaces(doc, mesh, route, built)
    solver_inputs(doc, mesh, built, fixed, axes, quadratic)


def _solve(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.piezoelectric3d import solve_piezoelectric_3d
    name, p = doc.sole_physics()
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    quadratic, fixed, supports, axes = _spaces(doc, mesh, route, built)
    kwargs, load_mesh = solver_inputs(doc, mesh, built, fixed, axes, quadratic)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        solid = solve_piezoelectric_3d(load_mesh, **kwargs)
    except ValueError as exc:
        text = str(exc)
        if "share the node" in text:
            names = [k for k in _electrode_paths(p, name) if f"electrode {k!r}" in text]
            where = _electrode_paths(p, name)[names[0]] if names else f"physics.{name}"
            _refuse(f"{where}: two electrodes share mesh nodes (adjacent boundaries); an electrode is one "
                    "boundary that touches no other electrode", where)
        raise DocumentError(f"physics.{name}: the piezoelectric solve failed: {exc}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc
    arrays = [solid.displacement, solid.electric_potential, solid.stress, solid.electric_flux_density,
              solid.reaction_force]
    if not all(np.all(np.isfinite(np.asarray(a))) for a in arrays):
        _refuse(f"physics.{name}: the piezoelectric solve is not finite; check the material tensors and the loads",
                f"physics.{name}", "E-DOMAIN")
    t_solve = time.perf_counter() - t0
    if quadratic is None:
        _note_stiff_cells(doc, mesh, solid, kwargs["elasticity_tensor"])
    result = Piezoelectric3DRunResult(doc, mesh, solid, route, supports, {"mesh": t_mesh, "solve": t_solve}, built,
                                      axes, quadratic)
    i = result.maximum_displacement_node
    charges = "; ".join(f"{k} {v:.12g} C at {solid.electrode_potential[k]:.12g} V" for k, v in solid.charge.items())
    printed = [doc.summary(), f"maximum_displacement {result.maximum_displacement:.12g} m at node {i}",
               f"electrodes: {charges}"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


#: the estimated part of the true strain energy below which linear tetrahedra are reported: a voltage strains most of a
#: bonded pair of layers evenly, which hides up to four fifths of the error of its bending
LEAST_STRAIN_RATIO = 0.96
#: the same without the even strain of each layer: what it hides is a bending, or the sideways motion of a strip that a mesh cut in one direction adds
LEAST_UNEVEN_RATIO = 0.86
#: the part of the strain energy in the jumps below which that ratio is one of two small numbers and says nothing
LEAST_JUMPS = 5e-4


def _note_stiff_cells(doc, mesh, solid, elasticity_tensor):
    """``W-P1-LOCKING`` when the strain jumps so much between linear tetrahedra that they are too stiff. The stress c^E strain is judged and
    not the stress itself, which a voltage leaves near zero where the material is free to follow it."""
    from galerkin.stress_recovery import linear_cell_stiffness

    from . import _small_strain, _stiff_cells
    tensors = np.stack([np.asarray(elasticity_tensor.get(name, np.eye(6)), dtype=float) for name in mesh.region_names])
    stress = np.einsum("tij,tj->ti", tensors[np.asarray(mesh.regions)], np.asarray(solid.strain, dtype=float))
    bodies = linear_cell_stiffness(mesh, stress=_tensor9(stress).reshape(-1, 3, 3), elasticity_tensor=elasticity_tensor,
                                   displacement=solid.displacement)
    whole = bodies[0].deflection_ratio
    uneven = min((body.uneven_ratio for body in bodies if 1 - body.deflection_ratio > LEAST_JUMPS), default=1.0)
    if whole < LEAST_STRAIN_RATIO or uneven < LEAST_UNEVEN_RATIO:
        hidden = f", and about {100*(1 - uneven):.0f} % without the even strain of each layer" if uneven < LEAST_UNEVEN_RATIO else ""
        _small_strain.add(doc, _stiff_cells.CODE, "mesh.element_size", (
            f"the strain jumps between neighbouring linear tetrahedra are large: they are too stiff. The strain energy is about "
            f"{100*(1 - whole):.0f} % off{hidden}. A bending can come out that much too small or more, and a strip that should only "
            "stretch can turn sideways. Use element_order 2, or a smaller element size, at least 8 elements through a thickness that bends"))


def _tensor9(voigt_stress):
    s = np.asarray(voigt_stress, dtype=float)
    full = np.zeros((len(s), 3, 3))
    for a, (i, j) in enumerate(_VOIGT):
        full[:, i, j] = s[:, a]
        full[:, j, i] = s[:, a]
    return full.reshape(len(s), 9)


class Piezoelectric3DRunResult:
    """The result of a ``piezoelectric.static3d`` run: the mesh (``galerkin.Mesh3D``, metres; without the load
    tags), the solution (``galerkin.piezoelectric3d.Piezoelectric3DResult``) and the route."""

    result_format = RESULT_FORMAT

    def __init__(self, doc, mesh, solid, route, supports, timings, built=None, axes=None, quadratic=None):
        self.doc, self.mesh, self.solid, self.route = doc, mesh, solid, route
        self.supports, self.timings, self.built, self.axes, self.quadratic = supports, timings, built, axes, quadratic
        self.log = []

    @property
    def field_layout(self):
        return FIELD_LAYOUT if self.quadratic is None else FIELD_LAYOUT_P2

    @property
    def node_coordinates(self):
        """m: the vertices, then at element_order 2 the edge midpoints."""
        return self.mesh.nodes if self.quadratic is None else self.quadratic.nodes

    @property
    def displacement(self):
        return self.solid.displacement

    @property
    def electric_potential(self):
        return self.solid.electric_potential

    @property
    def stress(self):
        """Pa, (T, 3, 3)."""
        return _tensor9(self.solid.stress).reshape(-1, 3, 3)

    @property
    def charge(self) -> dict:
        return dict(self.solid.charge)

    @property
    def electrode_potential(self) -> dict:
        return dict(self.solid.electrode_potential)

    @property
    def maximum_displacement_node(self) -> int:
        return int(np.argmax(np.linalg.norm(self.solid.displacement, axis=1)))

    @property
    def maximum_displacement(self) -> float:
        return float(np.linalg.norm(self.solid.displacement, axis=1).max())   # the same |u| that picks the node

    def reaction_force_by_support(self) -> dict:
        axes = self.axes if self.axes is not None else m3.support_inputs(self.doc, self.mesh, self.built)[2]
        faces = {key: thermal3d_natural.selection_faces(self.doc, self.mesh, self.built, key) for key in axes}
        if self.quadratic is not None:
            faces = {key: m3.lift_faces(self.quadratic, value) for key, value in faces.items()}
            return m3.support_forces_p2(self.quadratic.nodes, faces, axes, self.solid.reaction_force)
        return m3.support_forces(self.mesh.nodes, faces, axes, self.solid.reaction_force)

    def arrays(self) -> dict:
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        return {"node_coordinates": np.asarray(self.node_coordinates, dtype=float),
                "tetrahedra": np.asarray((self.mesh if self.quadratic is None else self.quadratic).tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "displacement": np.asarray(self.solid.displacement, dtype=float),
                "electric_potential": np.asarray(self.solid.electric_potential, dtype=float),
                "stress": _tensor9(self.solid.stress),
                "electric_field": np.asarray(self.solid.electric_field, dtype=float),
                "electric_flux_density": np.asarray(self.solid.electric_flux_density, dtype=float),
                "reaction_force": np.asarray(self.solid.reaction_force, dtype=float),
                "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)}

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "components": FIELDS[k][2]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        del maps["field_time_axes"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_echo(doc.si["materials"]),
                  "reaction_sign": m3.REACTION_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        if "element_order" in p:
            result["element_order"] = int(p["element_order"])
        if self.quadratic is not None:
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        result["supports"] = dict(p["supports"])
        result["electric_potential"] = {k: vo(v, "electric_potential")
                                        for k, v in (p.get("electric_potential") or {}).items()}
        result["floating_electrodes"] = list(p.get("floating_electrodes") or [])
        result["electrode_charge"] = {k: vo(v, "charge") for k, v in self.solid.charge.items()}
        result["electrode_potential"] = {k: vo(v, "electric_potential")
                                         for k, v in self.solid.electrode_potential.items()}
        result["traction"] = {t: ta(v, "traction") for t, v in (p.get("traction") or {}).items()}
        result["gauge_pressure"] = {t: vo(v, "gauge_pressure") for t, v in (p.get("gauge_pressure") or {}).items()}
        result["surface_charge_density"] = {t: vo(v, "surface_charge_density")
                                            for t, v in (p.get("surface_charge_density") or {}).items()}
        body = p.get("body_force_density")
        result["body_force_density"] = None if body is None else ta(body, "body_force_density")
        i = self.maximum_displacement_node
        result["maximum_displacement"] = vo(self.maximum_displacement, "maximum_displacement")
        result["maximum_displacement_node"] = i
        result["maximum_displacement_position"] = ta(self.node_coordinates[i], "position")
        result["reaction_force_by_support"] = {key: ta(v, "reaction_force")
                                               for key, v in self.reaction_force_by_support().items()}
        result["reaction_force"] = ta(np.asarray(self.solid.reaction_force).sum(axis=0), "reaction_force")
        results_common.dumps_summary(result)
        return result

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as the 3D mechanics types write them."""
        return m3._SolidResult.save(self, outdir)


def summary_piezoelectric3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    where = f"physics.{name}"
    volts = {t: _authored(doc, f"{where}.electric_potential.{t}") for t in (p.get("electric_potential") or {})}
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: static piezoelectricity (full c^E, e, eps^S) on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}",
           *(["  element_order 2 (ten-node tetrahedra)"] if p.get("element_order") == 2 else []),
           f"  supports {dict(p.get('supports') or {})}",
           f"  electrodes {volts}; floating {list(p.get('floating_electrodes') or [])}; other exterior faces "
           "have zero normal D",
           f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT_P2 if p.get('element_order') == 2 else FIELD_LAYOUT}"]
    return "\n".join(out)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({TYPE}), precedence=46,
    validate=validate_piezoelectric3d, run=run_piezoelectric3d, summary=summary_piezoelectric3d,
    result_types=(Piezoelectric3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for piezoelectric.static3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
