# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Effective properties of a periodic unit cell (format 0.3): the kind ``homogenization``.

============================== ========= ============================================================
type                           component engine call and result
============================== ========= ============================================================
``mechanics.homogenization2d`` ``2d``    ``homogenize_elasticity``: plane stiffness (3, 3)
``thermal.homogenization2d``   ``2d``    ``homogenize_conductivity``: conductivity (2, 2)
``mechanics.homogenization3d`` ``3d``    ``homogenize_elasticity``: stiffness (6, 6); with the materials' thermal
                                         properties also ``homogenize_thermal_expansion`` and
                                         ``homogenize_conductivity``
``thermal.homogenization3d``   ``3d``    ``homogenize_conductivity``: conductivity (3, 3)
============================== ========= ============================================================

The component's domain is the cell (``cell: "whole"``) or its lower-left quarter (``"mirrored_quarter"``, 2d) or
lower octant (``"mirrored_octant"``, 3d), which is reflected about its upper sides
(``galerkin.homogenization.mirror_quarter_cell``, ``mirror_octant_cell``). ``cell`` has no default: which of the two
the drawing shows changes the microstructure. The entry takes no loads or supports: the solver applies the unit
macroscopic strains or temperature gradients itself.

A 2d cell drawn whole whose opposite sides came out with different nodes is meshed again with the sides paired
(``meshine.generate(periodic=...)``); one whose sides match keeps the mesh it always had (``meshed_cell``).

A cell is refused before any solve when it is not filled, when the boundary nodes of opposite sides do not pair up and,
in 3d, when the boundary triangles of opposite faces do not (the engine ties nodes only; triangles that differ would
leave the tied field discontinuous between neighbouring cells). See docs/packages/simcase/homogenization.md.
"""

from __future__ import annotations

import copy
import time

import numpy as np

from physmat.kernels import told_apart

from . import mechanics3d as m3
from . import results_common
from . import thermal3d as t3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

KIND_NAME = "homogenization"
ELASTIC_2D, HEAT_2D = "mechanics.homogenization2d", "thermal.homogenization2d"
ELASTIC_3D, HEAT_3D = "mechanics.homogenization3d", "thermal.homogenization3d"
TYPES = (ELASTIC_2D, HEAT_2D, ELASTIC_3D, HEAT_3D)
ELASTIC_KEYS = ("youngs_modulus", "poisson_ratio")
HEAT_KEYS = ("thermal_conductivity",)
#: read by ELASTIC_3D where every material of the cell gives them, for ``mechanics.thermoelastic3d``
#: (effective_material): the cell's free expansion and its conductivity
THERMAL_KEYS = ("linear_expansion_coefficient", "thermal_conductivity")
PLANES = ("strain", "stress")
CELLS = {2: ("whole", "mirrored_quarter"), 3: ("whole", "mirrored_octant")}
#: solver unknowns of the full cell; the direct factorization's memory and time grow quickly in 3d (107,811 elastic
#: unknowns took about 21 minutes and 6 GB on one thread, docs/packages/galerkin/homogenization.md)
MAXIMUM_UNKNOWNS = {2: 500_000, 3: 110_000}
#: the mesh spans the domain, and fills it, within this fraction (the engine's own coverage tolerance)
CELL_TOLERANCE = 1e-9
#: the opposite sides of a 2d cell
PAIRED_SIDES = (("left", "right"), ("bottom", "top"))
#: the component order of the tensors' rows and columns
ORDER = {ELASTIC_2D: ("xx", "yy", "xy"), ELASTIC_3D: ("xx", "yy", "zz", "yz", "xz", "xy"),
         HEAT_2D: ("x", "y"), HEAT_3D: ("x", "y", "z")}

_LOADS = ("prescribed_displacement", "supports", "traction", "gauge_pressure", "body_force_density", "force",
          "prescribed_temperature", "inward_heat_flux", "convection", "radiation", "heat_source_density",
          "stress_free_temperature")


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


class _Unpaired(DocumentError):
    """The refusal of a cell whose opposite sides hold different nodes."""


def dimension(kind) -> int:
    return 3 if kind.endswith("3d") else 2


def is_elastic(kind) -> bool:
    return kind in (ELASTIC_2D, ELASTIC_3D)


def material_keys(kind) -> tuple:
    return ELASTIC_KEYS if is_elastic(kind) else HEAT_KEYS


# ----------------------------------------------------------------------------- slots

def _slots():
    out = []
    for kind in TYPES:
        p = "physics.*{" + kind + "}"
        dim = dimension(kind)

        def refused(key, message, p=p):
            return {"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}

        other = CELLS[5 - dim][1]
        out += [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
                {"pattern": f"{p}.cell", "kind": "enum", "values": list(CELLS[dim]), "required": True,
                 "refused_values": {other: f"{other} is a {5 - dim}d cell; {kind} takes {' or '.join(CELLS[dim])}"}}]
        if kind == ELASTIC_2D:
            out.append({"pattern": f"{p}.plane", "kind": "enum", "values": list(PLANES), "required": True})
        else:
            out.append(refused("plane", f"{kind} takes no plane (it is a key of {ELASTIC_2D})"))
        out += [refused(key, f"{kind} takes no loads or supports: the solver applies the unit macroscopic "
                        + ("strains" if is_elastic(kind) else "temperature gradients") + " itself") for key in _LOADS]
        out += [refused(key, f"{kind} takes it from materials.<m>") for key in material_keys(kind)]
    results = {"save_fields": True, "plots": False}
    reason = "structural default of homogenization documents"
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {kind: list(material_keys(kind) + (THERMAL_KEYS if kind == ELASTIC_3D else ()))
                       for kind in TYPES}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results, "default_reason": reason},
            {"pattern": "results.save_fields", "kind": "override", "default": True, "default_reason": reason},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": reason + " (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one cell"}]
    return tuple(out)


def _tree_type(tree):
    physics = tree.get("physics") if isinstance(tree, dict) else None
    for entry in physics.values() if isinstance(physics, dict) else ():
        if isinstance(entry, dict) and entry.get("type") in TYPES:
            return entry["type"]
    return None


def _refuse_03(tree):
    """A document of this kind has a version 1 block with one component of the type's dimension."""
    kind = _tree_type(tree) or ELASTIC_2D
    want = f"{dimension(kind)}d"
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of dimension {want}")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != want:
        return (f"geometry.components.{cname}.dimension", f"{kind} takes a {want} component")
    return None


def _reads_3d(tree) -> bool:
    kind = _tree_type(tree)
    return kind is not None and dimension(kind) == 3


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    return name, p, f"physics.{name}", p["type"]


def thermal_keys(doc, used) -> tuple:
    """The ``THERMAL_KEYS`` a 3D stiffness document gives a result of: those every material in ``used`` gives. A key only
    some give is noted at each of these (``I-UNUSED-PROPERTY``)."""
    from physmat.units import Diagnostic
    materials, out = doc.si["materials"], []
    for key in THERMAL_KEYS:
        given = [m for m in used if key in materials[m]]
        missing = [m for m in used if m not in given]
        if given and not missing:
            out.append(key)
            continue
        for m in given:
            path = f"materials.{m}.{key}"
            if not any(d.code == "I-UNUSED-PROPERTY" and d.path == path for d in doc.diagnostics):
                doc.diagnostics.append(Diagnostic(
                    "I-UNUSED-PROPERTY", path, f"the effective {key} of the cell needs that of every material, but "
                    f"{', '.join(missing)} {'gives' if len(missing) == 1 else 'give'} none; it is not computed"))
    return tuple(out)


def validate_homogenization(doc) -> None:
    if doc.si is None:
        _refuse('homogenization reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, _path, kind = _entry(doc)
    keys = material_keys(kind)
    void = "; the cell must be filled (give a void a material of small " + \
           ("youngs_modulus" if is_elastic(kind) else "thermal_conductivity") + ")"
    if dimension(kind) == 2:
        from .thermal_regions import (handoff_03, mesh_controls_03, region_geometry_03, region_materials_table_03,
                                      region_mesh_settings_03)
        region_mesh_settings_03(doc, kind)
        h = handoff_03(doc)
        region_geometry_03(doc, h, "homogenization")
        for r in h.regions():
            if r["material"] is None:
                _refuse(f"region {r['name']!r} is a void{void}", f"geometry.components.{doc.component.name}.features")
        mesh_controls_03(doc, h)
        used = region_materials_table_03(doc, h, keys, kind,
                                         "mechanical properties" if is_elastic(kind) else "thermal properties")
    else:
        mesh = doc.si.get("mesh") or {}
        if "element_size" not in mesh:
            _refuse(f'mesh.element_size: required by {kind} (for example "0.1 mm")', "mesh.element_size",
                    "E-KEY-MISSING")
        for key in ("subdivision_count", "minimum_angle", "grading"):
            if key in (doc.data.get("mesh") or {}):
                _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
        plan = t3._plan(doc, kind)
        for region, mname in plan.regions.items():
            where = f"materials.{mname}"
            if mname is None or mname not in doc.si["materials"]:
                _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                        "E-MATERIAL-UNKNOWN")
            for key in keys:
                if key not in doc.si["materials"][mname]:
                    _refuse(f"{where}.{key}: required by {kind}", f"{where}.{key}", "E-PROPERTY-MISSING")
        used = sorted(set(plan.regions.values()))
    for mname in used:
        for key in keys:
            value = doc.si["materials"][mname][key]
            where = f"materials.{mname}.{key}"
            if isinstance(value, dict):
                _refuse(f"{where}: {kind} takes one constant {key}; a model or table of temperature is not taken",
                        where)
            if key != "poisson_ratio" and not float(value) > 0:
                _refuse(f"{where}: expected a positive value", where, "E-DOMAIN")
            if key == "poisson_ratio" and not -1 < float(value) < 0.5:
                _refuse(f"{where}: must lie in (-1, 0.5)", where, "E-DOMAIN")
    if kind == ELASTIC_3D:
        for key in thermal_keys(doc, used):
            if key == "thermal_conductivity":
                for mname in used:
                    where = f"materials.{mname}.{key}"
                    if not float(doc.si["materials"][mname][key]) > 0:
                        _refuse(f"{where}: expected a positive value", where, "E-DOMAIN")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")


# ----------------------------------------------------------------------------- the cell

def _boundary_triangles(mesh):
    """The exterior faces (F, 3) of a tetrahedral mesh (faces of one tetrahedron)."""
    t = np.asarray(mesh.tets, dtype=np.int64)
    faces = np.sort(np.vstack([t[:, [0, 1, 2]], t[:, [0, 1, 3]], t[:, [0, 2, 3]], t[:, [1, 2, 3]]]), axis=1)
    unique, counts = np.unique(faces, axis=0, return_counts=True)
    return unique[counts == 1]


def unpaired_triangles(mesh) -> list:
    """Per axis, how many boundary triangles on the two cell faces normal to it have no partner on the other, for a
    mesh whose boundary nodes pair up (``periodic_node_map``). Each axis is compared by its own node pairs: the full
    tie also merges edges and corners, which would make different triangles of a coarse cell look alike."""
    from scipy.spatial import cKDTree
    nodes = np.asarray(mesh.nodes, dtype=float)
    faces = _boundary_triangles(mesh)
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    tol = CELL_TOLERANCE * float(np.linalg.norm(hi - lo))
    out = []
    for axis in range(3):
        x, others = nodes[:, axis], [a for a in range(3) if a != axis]
        low, high = np.flatnonzero(np.abs(x - lo[axis]) <= tol), np.flatnonzero(np.abs(x - hi[axis]) <= tol)
        partner = np.arange(len(nodes))
        partner[high] = low[cKDTree(nodes[low][:, others]).query(nodes[high][:, others])[1]]
        sides = [{tuple(f) for f in np.sort(partner[faces[np.isin(faces, side).all(axis=1)]], axis=1).tolist()}
                 for side in (low, high)]
        out.append(len(sides[0] ^ sides[1]))
    return out


def _domain_box(doc):
    from .thermal_regions import component_03
    d = component_03(doc)[2]["domain"]
    axes = "xyz"[:dimension(_entry(doc)[3])]
    return (np.array([float(d[f"{a}min"]) for a in axes]), np.array([float(d[f"{a}max"]) for a in axes]))


def cell_mesh(doc, mesh):
    """The full cell's mesh from the component's mesh, after every check that needs a mesh but no solve."""
    from galerkin.homogenization import mirror_octant_cell, mirror_quarter_cell, periodic_node_map
    _name, p, path, kind = _entry(doc)
    dim = dimension(kind)
    where = f"geometry.components.{doc.component.name}"
    nodes = np.asarray(mesh.nodes, dtype=float)
    lo, hi = _domain_box(doc)
    tol = CELL_TOLERANCE * float(np.linalg.norm(hi - lo))
    measure = float((mesh.areas() if dim == 2 else mesh.volumes()).sum())
    size = float(np.prod(hi - lo))
    if max(np.abs(nodes.min(axis=0) - lo).max(), np.abs(nodes.max(axis=0) - hi).max()) > tol or \
            abs(measure - size) > CELL_TOLERANCE * size:
        unit = "m^2" if dim == 2 else "m^3"
        told = told_apart(measure, size, spec=".9g")
        _refuse(f"{where}: the meshed regions cover {told[0]} {unit} of the {told[1]} {unit} domain; the domain "
                "is the periodic cell and must be filled (give a void a material of small stiffness or conductivity)",
                where, "E-DOMAIN")
    factor = 1 if p["cell"] == "whole" else 2 ** dim
    per_node = dim if is_elastic(kind) else 1
    estimate = factor * len(nodes) * per_node            # an upper bound: mirrored nodes on the mirror sides are merged
    if estimate > MAXIMUM_UNKNOWNS[dim]:
        full = mesh if factor == 1 else (mirror_quarter_cell if dim == 2 else mirror_octant_cell)(mesh)
        count = len(full.nodes) * per_node
        if count > MAXIMUM_UNKNOWNS[dim]:
            _refuse(f"mesh.element_size: the full cell has {count:,} unknowns; the limit is {MAXIMUM_UNKNOWNS[dim]:,}. "
                    "Use a larger mesh.element_size; the direct factorization's memory and time grow quickly with size",
                    "mesh.element_size", "E-MESH-COUNT")
    if factor != 1:
        mesh = mirror_quarter_cell(mesh) if dim == 2 else mirror_octant_cell(mesh)
    try:
        periodic_node_map(mesh)
    except ValueError as exc:
        text = str(exc).split("; mesh both faces alike")[0]
        raise _Unpaired(
            f"{path}.cell: {text}. The mesher does not force opposite sides to match. For a "
            f"microstructure symmetric about the cell's mid {'lines' if dim == 2 else 'planes'} give cell "
            f"\"{CELLS[dim][1]}\" (the reflection always matches), with the lower "
            f"{'quarter' if dim == 2 else 'octant'} or the same whole cell as the domain; otherwise change "
            "mesh.element_size", path=f"{path}.cell", code="E-CONTRACT") from exc
    if dim == 3:
        bad = unpaired_triangles(mesh)
        if any(bad):
            _refuse(f"{path}.cell: the boundary nodes of opposite faces pair up but {sum(bad)} boundary triangles do "
                    f"not ({bad[0]}, {bad[1]}, {bad[2]} normal to x, y, z), so the tied field would not be continuous "
                    "between neighbouring cells; for a microstructure symmetric about the cell's mid planes give cell "
                    "\"mirrored_octant\"", f"{path}.cell")
    return mesh


def _build(doc):
    """``(component mesh, {region: material}, route)`` of a validated document."""
    from .geometry_document import GeometryError
    try:
        if dimension(_entry(doc)[3]) == 2:
            from .thermal_regions import build_region_mesh_03
            mesh, table, _tri = build_region_mesh_03(doc)
            return mesh, table, "meshine", None
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    return mesh, t3._region_materials(doc, mesh), route, built


def meshed_cell(doc):
    """``(full cell's mesh, {region: material}, route, built, paired)`` of a validated document, after the checks of
    ``cell_mesh``. ``paired``: the sides came out different and the cell was meshed again with ``PAIRED_SIDES``;
    the mesher's findings on the drawing are the same for both meshes and are listed once."""
    mesh, region_materials, route, built = _build(doc)
    try:
        return cell_mesh(doc, mesh), region_materials, route, built, False
    except _Unpaired as refusal:
        _name, p, _path, kind = _entry(doc)
        if dimension(kind) == 3 or p["cell"] != "whole":
            raise
        from meshine import MeshingError, MeshInputError

        from .thermal_regions import build_region_mesh_03
        try:
            mesh, region_materials, _tri = build_region_mesh_03(doc, periodic=PAIRED_SIDES)
        except (MeshingError, MeshInputError, DocumentError) as exc:
            # the drawing meshed before, so a DocumentError is the hand-off missing a vertex that pairing moved
            why = "two vertices of opposite sides are a hair apart" if isinstance(exc, DocumentError) else str(exc)
            raise DocumentError(f"{refusal}. A mesh with the sides paired could not be made either: {why}. Draw the two parts "
                                "of what crosses opposite sides at the same place on both, to the last digit",
                                path=refusal.path, code=refusal.code) from exc
    return cell_mesh(doc, mesh), region_materials, route, built, True


def material_joins(mesh, region_materials) -> dict:
    """``{"x": share, "y": share}`` of a 2d cell with paired sides: the share of the length of the sides normal to that
    axis where the two materials that meet when the cell is repeated differ. 0 for a drawing that continues across."""
    nodes, tri = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles)
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    tol = CELL_TOLERANCE * float(np.linalg.norm(hi - lo))
    names = sorted(set(region_materials.values()))
    material = np.array([names.index(region_materials[r]) for r in mesh.region_names])[np.asarray(mesh.regions)]
    out = {}
    for axis, label in enumerate("xy"):
        sides = []
        for bound in (lo, hi):
            on = np.abs(nodes[tri][:, :, axis] - bound[axis]) <= tol
            t = np.flatnonzero(on.sum(axis=1) == 2)             # the triangles with an edge on this side
            ends = np.sort(nodes[tri[t], 1 - axis][on[t]].reshape(-1, 2), axis=1)
            order = np.argsort(ends[:, 0])
            sides.append((ends[order], material[t][order]))
        (ends, low), (_ends, high) = sides
        length = ends[:, 1] - ends[:, 0]
        out[label] = float(length[low != high].sum() / length.sum())
    return out


def solver_arguments(doc, region_materials) -> dict:
    """The keyword arguments of the engine call: SI values by region name (and ``plane`` in 2d elasticity)."""
    _name, p, _path, kind = _entry(doc)
    materials = doc.si["materials"]
    out = {key: {r: float(materials[m][key]) for r, m in region_materials.items()} for key in material_keys(kind)}
    if kind == ELASTIC_2D:
        out["plane"] = p["plane"]
    return out


def thermal_arguments(doc, region_materials) -> dict:
    """{key: {region: SI value}} of the ``THERMAL_KEYS`` the run gives a result of."""
    if _entry(doc)[3] != ELASTIC_3D:
        return {}
    materials = doc.si["materials"]
    return {key: {r: float(materials[m][key]) for r, m in region_materials.items()}
            for key in thermal_keys(doc, sorted(set(region_materials.values())))}


# ----------------------------------------------------------------------------- the run

def run_homogenization(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, region_materials, route, _built, paired = meshed_cell(doc)
    return _solve(doc, mesh, region_materials, route, t0, verbose, paired)


def _accepted(document, mesh, name):
    """``(a validated copy, the mesh, {region: material}, route, built)`` of a 3D document on an existing mesh."""
    from .schema import Document
    doc = document if isinstance(document, Document) else Document.from_dict(copy.deepcopy(document))
    doc.validate()
    kind = doc.sole_physics()[1].get("type")
    if kind not in (ELASTIC_3D, HEAT_3D):
        raise DocumentError(f"{name} takes a {ELASTIC_3D} or {HEAT_3D} document", path="physics", code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    mesh, route, built = t3._accept(doc, mesh)
    return doc, mesh, t3._region_materials(doc, mesh), route, built


def solve_homogenization3d(doc, mesh, verbose=True):
    """Homogenize a 3D cell document on an existing mesh of its component (``build_thermal3d_mesh``'s result for the
    document, or its ``mesh3d_from_arrays`` read-back): ``simcase.run``'s result, bit for bit."""
    doc, mesh, region_materials, route, built = _accepted(doc, mesh, "solve_homogenization3d")
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    return _solve(doc, cell_mesh(doc, mesh), region_materials, route, t0, verbose)


def check_homogenization3d(document, mesh) -> int:
    """Refuse a 3D cell document on a mesh as ``run`` refuses it before the solve: a cell that is not filled, whose
    faces do not match, or that is too large. The solver unknowns of the full cell; nothing is solved."""
    doc, mesh, _region_materials, _route, _built = _accepted(document, mesh, "check_homogenization3d")
    return len(cell_mesh(doc, mesh).nodes) * (3 if is_elastic(_entry(doc)[3]) else 1)


def _solve(doc, mesh, region_materials, route, t0, verbose, paired=False):
    """The result on ``mesh``, the full cell's after the checks of ``cell_mesh``."""
    from galerkin.homogenization import (homogenize_conductivity, homogenize_elasticity,
                                         homogenize_elasticity_and_expansion)
    _name, _p, path, kind = _entry(doc)
    kwargs, thermal = solver_arguments(doc, region_materials), thermal_arguments(doc, region_materials)
    t_mesh = time.perf_counter() - t0
    t0 = time.perf_counter()
    try:
        expansion = conductivity = None
        if "linear_expansion_coefficient" in thermal:
            solution, expansion = homogenize_elasticity_and_expansion(
                mesh, **kwargs, linear_expansion_coefficient=thermal["linear_expansion_coefficient"])
        else:
            solution = (homogenize_elasticity if is_elastic(kind) else homogenize_conductivity)(mesh, **kwargs)
        if "thermal_conductivity" in thermal:
            conductivity = homogenize_conductivity(mesh, thermal_conductivity=thermal["thermal_conductivity"])
    except ValueError as exc:
        raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc
    result = HomogenizationRunResult(doc, mesh, solution, region_materials, route,
                                     {"mesh": t_mesh, "solve": time.perf_counter() - t0}, expansion, conductivity,
                                     paired)
    if not all(np.isfinite(a).all() for a in result.arrays().values()):
        _refuse(f"{path}: the solution is not finite; check the material values", path, "E-DOMAIN")
    from . import _homogenization_error
    _homogenization_error.warn(doc, result, float(doc.si["mesh"]["element_size"]), ORDER[kind], kwargs)
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


class HomogenizationRunResult:
    """The result of a homogenization run: ``mesh`` is the full cell's mesh (metres), ``solution`` galerkin's
    ``ElasticityHomogenizationResult``, ``ElasticityHomogenization3DResult`` or ``ConductivityHomogenizationResult``.
    ``expansion`` (``ThermalExpansionHomogenizationResult``) and ``conductivity`` are the thermal parts of a 3D stiffness
    document whose materials give them, else None. ``paired``: the cell was meshed again with its sides paired."""

    save = m3._SolidResult.save

    def __init__(self, doc, mesh, solution, region_materials, route, timings, expansion=None, conductivity=None,
                 paired=False):
        self.doc, self.mesh, self.solution, self.route = doc, mesh, solution, route
        self.region_materials, self.timings = region_materials, timings
        self.expansion, self.conductivity = expansion, conductivity
        self.paired = paired
        _name, p, _path, self.kind = _entry(doc)
        self.joins = (material_joins(mesh, region_materials)
                      if dimension(self.kind) == 2 and p["cell"] == "whole" else None)
        self.log = []

    @property
    def result_format(self) -> str:
        return f"{self.kind}-result-v1"

    @property
    def field_layout(self) -> str:
        return f"{self.kind.replace('.', '-')}-p1-regions-v1"

    @property
    def elastic(self) -> bool:
        return is_elastic(self.kind)

    @property
    def tensor(self):
        """The effective tensor: stiffness in Pa on Voigt components, or conductivity in W/(m K)."""
        return self.solution.elasticity_tensor if self.elastic else self.solution.thermal_conductivity

    def _cells(self):
        return self.mesh.triangles if dimension(self.kind) == 2 else self.mesh.tets

    def _measures(self):
        return self.mesh.areas() if dimension(self.kind) == 2 else self.mesh.volumes()

    def arrays(self) -> dict:
        s = self.solution
        shape = "triangle" if dimension(self.kind) == 2 else "tetrahedron"
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               ("triangles" if shape == "triangle" else "tetrahedra"): np.asarray(self._cells(), dtype=np.int64),
               f"{shape}_regions": np.asarray(self.mesh.regions, dtype=np.int64)}
        names = ("elasticity_tensor", "displacement", "stress") if self.elastic else \
                ("thermal_conductivity", "temperature", "heat_flux")
        out.update({key: np.asarray(getattr(s, key), dtype=float) for key in names})
        if self.expansion is not None:
            e = self.expansion
            out.update({"linear_expansion_coefficient": np.asarray(e.linear_expansion_coefficient, dtype=float),
                        "free_expansion_displacement": np.asarray(e.displacement, dtype=float),
                        "free_expansion_stress": np.asarray(e.stress, dtype=float)})
        if self.conductivity is not None:
            out["thermal_conductivity"] = np.asarray(self.conductivity.thermal_conductivity, dtype=float)
        return out

    def _fields(self, arrays) -> dict:
        axes = list("xyz"[:dimension(self.kind)])
        order = list(ORDER[self.kind])
        cells = "triangles" if dimension(self.kind) == 2 else "tetrahedra"
        spec = {"node_coordinates": ("node_coordinates", "nodes", axes),
                "triangles": (None, "triangle_connectivity", None), "triangle_regions": (None, "triangles", None),
                "tetrahedra": (None, "tetrahedron_connectivity", None),
                "tetrahedron_regions": (None, "tetrahedra", None),
                "elasticity_tensor": ("elasticity_tensor", "cell", order),
                "displacement": ("displacement", "unit_strains_nodes", axes),
                "stress": ("stress", f"unit_strains_{cells}", order),
                "linear_expansion_coefficient": ("linear_expansion_coefficient", "cell", order),
                "free_expansion_displacement": ("displacement", "nodes", axes),
                "free_expansion_stress": ("stress", cells, order),
                "thermal_conductivity": ("thermal_conductivity", "cell", axes),
                "temperature": ("temperature", "unit_gradients_nodes", None),
                "heat_flux": ("heat_flux", f"unit_gradients_{cells}", axes)}
        return {k: {"quantity": spec[k][0], "location": spec[k][1], "shape": list(a.shape), "components": spec[k][2]}
                for k, a in arrays.items()}

    def asymmetry(self) -> float:
        """max |C - C^T| / max |C|: rounding only."""
        c = np.asarray(self.tensor)
        return float(np.abs(c - c.T).max() / np.abs(c).max())

    def result_lines(self) -> list:
        unit = "Pa" if self.elastic else "W/(m K)"
        rows = ["  " + "  ".join(f"{v: .9e}" for v in row) for row in np.asarray(self.tensor)]
        cells = "triangles" if dimension(self.kind) == 2 else "tetrahedra"
        return [f"mesh of the full cell: {len(self.mesh.nodes)} nodes, {len(self._cells())} {cells}",
                *self._side_lines(),
                f"effective {'stiffness' if self.elastic else 'thermal conductivity'} ({unit}) on "
                f"[{', '.join(ORDER[self.kind])}]" + (" (engineering shear)" if self.elastic else "") + ":", *rows,
                *([] if self.expansion is None else
                  ["effective linear expansion coefficient (1/K), same components:",
                   "  " + "  ".join(f"{v: .9e}" for v in self.expansion.linear_expansion_coefficient)]),
                *([] if self.conductivity is None else
                  ["effective thermal conductivity (W/(m K)) on [x, y, z]:",
                   *("  " + "  ".join(f"{v: .9e}" for v in row) for row in self.conductivity.thermal_conductivity)])]

    def _side_lines(self) -> list:
        """What the log says of a cell meshed with paired sides."""
        if not self.paired:
            return []
        lines = ["the opposite sides came out with different nodes; the cell was meshed again with paired sides"]
        lines += [f"the materials that meet across the sides normal to {axis} differ over {100 * share:.3g} % of their "
                  "length: the repeated cell has a material boundary there. Intended for layers; for an inclusion that "
                  "crosses a side, draw its other part at the opposite side" for axis, share in self.joins.items()
                  if share > 0]
        return lines

    def summary(self) -> dict:
        vo, ta = results_common.value_object, results_common.tagged_array
        doc, dim = self.doc, dimension(self.kind)
        name, p, _path, kind = _entry(doc)
        arrays = self.arrays()
        maps = results_common.field_maps(self._fields(arrays))
        del maps["field_time_axes"]
        measures, size = self._measures(), "area" if dim == 2 else "volume"
        cells = "triangles" if dim == 2 else "tetrahedra"
        regions = np.asarray(self.mesh.regions)
        quantity = "elasticity_tensor" if self.elastic else "thermal_conductivity"
        nodes = arrays["node_coordinates"]
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": kind,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "mesh_route": self.route,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r], cells: int(np.sum(regions == i)),
                               size: vo(float(measures[regions == i].sum()), size),
                               "fraction": float(measures[regions == i].sum() / measures.sum())}
                           for i, r in enumerate(self.mesh.region_names)},
               "materials": results_common.material_summary(doc.si["materials"]),
               "mesh": {"nodes": len(nodes), cells: len(self._cells())},
               "study": {"type": "single"},
               "cell": p["cell"],
               **({} if self.joins is None else {"cell_sides": {
                   "mesh": "paired" if self.paired else "as_meshed", "material_change_share": self.joins}}),
               "cell_size": ta(np.ptp(nodes, axis=0), "length"),
               "component_order": list(ORDER[kind])}
        if kind == ELASTIC_2D:
            out["plane"] = p["plane"]
        if self.elastic:
            out["shear_convention"] = "engineering shear strain (gamma = 2 eps)"
        out[quantity] = [ta(row, quantity) for row in np.asarray(self.tensor)]
        out["relative_asymmetry"] = self.asymmetry()
        if self.expansion is not None:
            out["linear_expansion_coefficient"] = ta(self.expansion.linear_expansion_coefficient,
                                                     "linear_expansion_coefficient")
            out["free_expansion_note"] = "free_expansion_*: the cell heated by 1 K and free, so without mean stress"
        if self.conductivity is not None:
            out["thermal_conductivity"] = [ta(row, "thermal_conductivity")
                                           for row in np.asarray(self.conductivity.thermal_conductivity)]
            out["thermal_conductivity_component_order"] = list(ORDER[HEAT_3D])
        results_common.dumps_summary(out)
        return out


def summary_homogenization(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, _path, kind = _entry(doc)
    what = "stiffness" if is_elastic(kind) else "thermal conductivity"
    plane = f", plane {p['plane']}" if kind == ELASTIC_2D else ""
    keys = material_keys(kind) + (THERMAL_KEYS if kind == ELASTIC_3D else ())
    shown = {m: {k: _authored(doc, f"materials.{m}.{k}") for k in keys if k in spec}
             for m, spec in doc.si["materials"].items()}
    return "\n".join([f'{doc.si["name"]} (openphysics 0.3)',
                      f"  physics {name}: {kind}, effective {what} of a periodic cell{plane}",
                      f"  component {doc.component.name}: cell {p['cell']}; element_size "
                      f"{_authored(doc, 'mesh.element_size')}",
                      *[f"  material {m}: {', '.join(f'{k} {v}' for k, v in values.items())}"
                        for m, values in shown.items()],
                      f"  result: {kind}-result-v1"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=75,
    validate=validate_homogenization, run=run_homogenization, summary=summary_homogenization,
    result_types=(HomogenizationRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for homogenization documents",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=_reads_3d))
