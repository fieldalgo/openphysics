# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``fsi.steady3d``: steady fluid–structure interaction in 3D.

A format 0.3 document with one version 1 component of dimension ``3d`` is meshed on the extrude or the meshloom
route of the 3D heat and flow kinds (``thermal3d.build``). The physics entry names the solid regions
(``solid_regions``); every other material region is fluid. The kind relabels the mesh to the engine's two regions,
``fluid`` and ``solid``, splits each fluid tetrahedron whose four vertices all lie on prescribed-velocity faces or on
the interface, and calls galerkin's ``fsi3d.solve_fsi_steady_3d``: Taylor–Hood Navier–Stokes flow on a moving fluid
mesh coupled with a hyperelastic P2 solid (the ``model`` the document names).

- Materials: one fluid material (``mass_density``, ``dynamic_viscosity``, numbers) and one solid material
  (``youngs_modulus``, ``poisson_ratio``; numbers or a ``physmat:`` thermal and mechanical record).
- ``model`` is required: ``st_venant_kirchhoff``, ``neo_hookean``, ``mooney_rivlin`` or ``ogden``.
- Fluid: ``prescribed_velocity {name: [x, y, z] | {"x": v, ...}}`` (a component object leaves the others free),
  ``traction {name: [x, y, z]}``; every other fluid face is stress free. Solid: ``prescribed_displacement`` in the
  same two forms. ``symmetry [names]`` holds the normal velocity and the normal displacement on axis-aligned planes.
  A name acts on its own side's faces only.
- Outputs: ``displacement_probes`` (points of the solid's reference configuration), ``force_boundaries`` (the
  fluid's force on unions of face tags; ``interface`` is the solid's wetted surface), the interface balance F1–F4,
  the coupling histories, the pre-solve estimates beside the measured cost.
- Size limits (before the solve): "direct" with a memory estimate above 8 GiB, "gmres" above 400,000 flow unknowns,
  the solid above 76,000 unknowns (``E-MESH-COUNT``). The engine's warnings are carried through.

A failed run is refused (``E-DOMAIN`` at the physics entry) and writes no result; ``run(doc, progress=dir)`` writes
the coupling iterations and the converged load steps to ``dir`` while it runs. See docs/packages/simcase/fsi3d.md.
"""

from __future__ import annotations

import json
import os
import shutil
import time
import uuid
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import em_axisymmetric as common
from . import mechanics3d as m3, results_common, thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register
from .schema import Document

STEADY = "fsi.steady3d"
TYPES = (STEADY,)
RESULT_FORMAT = "fsi.steady3d-result-v1"
FIELD_LAYOUT = "fsi3d-taylor-hood-p2p1-p2-v1"
FLUID_KEYS = ("mass_density", "dynamic_viscosity")
SOLID_KEYS = ("youngs_modulus", "poisson_ratio")
COMPONENTS = ("x", "y", "z")
INTERFACE = "interface"
MODEL_TYPES = {"st_venant_kirchhoff": (), "neo_hookean": (), "mooney_rivlin": ("c01_fraction",),
               "ogden": ("terms",)}
OGDEN_TERMS = (1, 6)
MAXIMUM_LOAD_STEPS = 50
#: the limits the document enforces (registration amendment 1, item 2); no document key raises them
DIRECT_MEMORY_LIMIT_GIB = 8.0
GMRES_UNKNOWN_LIMIT = 400_000
SOLID_UNKNOWN_LIMIT = 76_000
#: W-FSI3D-DIRECT-MEMORY above this estimate; I-FSI3D-LONG-RUN above this time estimate
DIRECT_MEMORY_WARNING_GIB = 2.0
LONG_RUN_SECONDS = 1800.0
#: the estimates' constants (registration section 7.1, calibrated on the engine's measured runs)
EXPECTED_EVALUATIONS = 7                       # 6 coupling iterations, the most measured, plus the first evaluation
DIRECT_EVALUATION = (45.0, 30_000, 2.0)        # seconds per coupled evaluation at that many unknowns, exponent
GMRES_EVALUATION = (600.0, 200_000, 1.2)
GMRES_BYTES_PER_UNKNOWN = 19e3
BASE_MEMORY_GIB = 0.5
#: W-FSI3D-BALANCE: two decades above the engine's registered gate bounds
BALANCE_WARNING = {"F1": 1e-10, "F2": 1e-7, "F3": 1e-8, "F4": 1e-6}
MAXIMUM_FIELD_BYTES = 2 * 1024 ** 3
ENGINE_DEFAULTS = {"coupling": "iqn-ils", "relative_tolerance": 1e-8, "iteration_limit": 50,
                   "mesh_stiffness": "volume", "solver": "direct", "schur_complement": None, "load_steps": 1}
STABILITY_TEXT = ("the coupling finds a steady fixed point; whether it is a stable state is not checked (no "
                  "eigenvalue or transient test). A steady state past a flutter or divergence threshold can be "
                  "returned")
_REFUSED_BY_NAME = {
    "body_force_density": f"{STEADY}'s engine takes no body force on the fluid or the solid",
    "gauge_pressure": f"{STEADY} takes a pressure as a fluid traction: -p n written out",
    "supports": f"{STEADY} holds the solid by prescribed_displacement (a clamp is [0, 0, 0] m) and symmetry",
    "initial_velocity": f"{STEADY} starts from rest",
    "initial_displacement": f"{STEADY} starts from rest",
    "fluid_region": f"{STEADY} names the solid regions in solid_regions; every other region is fluid",
    "solid_region": f"{STEADY} names the solid regions in solid_regions",
    "element_order": f"{STEADY} is Taylor–Hood P2–P1 (fluid) and P2 (solid) only",
    "spectral_radius": f"{STEADY} has no time integration",
    "consistent_start": f"{STEADY} has no start",
    "save_every": f"{STEADY} saves one state",
    "solid_traction": f"{STEADY} loads the solid by the fluid only",
    "time": f"{STEADY} is steady; there is no 3D transient coupling",
}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _entry_slots():
    p = "physics.*{" + STEADY + "}"

    def q(key, quantity, forms=("SL", "TA"), **more):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": list(forms), **more}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [STEADY], "required": True},
           {"pattern": f"{p}.solid_regions", "kind": "structural", "forms": ["LIST"], "required": True},
           {"pattern": f"{p}.solid_regions[]", "kind": "string"},
           {"pattern": f"{p}.prescribed_velocity", "kind": "structural", "forms": ["OBJECT"], "required": True},
           q("prescribed_velocity.*", "prescribed_velocity", ("SL", "TA", "CO"), components=list(COMPONENTS)),
           {"pattern": f"{p}.traction", "kind": "structural", "forms": ["OBJECT"]},
           q("traction.*", "traction"),
           {"pattern": f"{p}.prescribed_displacement", "kind": "structural", "forms": ["OBJECT"]},
           q("prescribed_displacement.*", "prescribed_displacement", ("SL", "TA", "CO"), components=list(COMPONENTS)),
           {"pattern": f"{p}.symmetry", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.symmetry[]", "kind": "string"},
           {"pattern": f"{p}.displacement_probes", "kind": "structural", "forms": ["OBJECT"]},
           q("displacement_probes.*", "position"),
           {"pattern": f"{p}.force_boundaries", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.force_boundaries.*", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.force_boundaries.*[]", "kind": "string"},
           {"pattern": f"{p}.model", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.model.type", "kind": "enum", "values": list(MODEL_TYPES), "required": True},
           q("model.c01_fraction", "c01_fraction", ("BD", "AV")),
           {"pattern": f"{p}.model.terms", "kind": "structural", "forms": ["LIST"]},
           {"pattern": f"{p}.model.terms[]", "kind": "structural", "forms": ["OBJECT"]},
           q("model.terms[].weight", "ogden_relative_weight", ("BD", "AV"), required=True),
           q("model.terms[].exponent", "ogden_exponent", ("BD", "AV"), required=True),
           {"pattern": f"{p}.coupling", "kind": "enum", "values": ["iqn-ils", "aitken"]},
           q("relative_tolerance", "relative_tolerance", ("BD", "AV")),
           {"pattern": f"{p}.iteration_limit", "kind": "index"},
           {"pattern": f"{p}.mesh_stiffness", "kind": "enum", "values": ["volume", "uniform"]},
           {"pattern": f"{p}.solver", "kind": "enum", "values": ["direct", "gmres"]},
           {"pattern": f"{p}.schur_complement", "kind": "enum", "values": ["lsc", "pressure_mass"]},
           q("load_steps", "load_step_count", ("BC",)),
           {"pattern": f"{p}.accept", "kind": "accept"}]
    out += [refused(key, message) for key, message in _REFUSED_BY_NAME.items()]
    out += [refused(key, f"{STEADY} takes it from materials.<m>")
            for key in ("mass_density", "dynamic_viscosity", "youngs_modulus", "poisson_ratio")]
    return out


def fsi3d_slots():
    """The physics slots of ``fsi.steady3d`` (``simcase.slots``), data only."""
    out = _entry_slots()
    out += [{"pattern": "materials.*", "kind": "override", "library": "any",
             "library_properties": ["youngs_modulus", "poisson_ratio"],
             "reads": {STEADY: [*FLUID_KEYS, *SOLID_KEYS]}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of fluid–structure documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of fluid–structure documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of fluid–structure documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one steady solve"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{STEADY} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                f"{STEADY} takes a 3d component; 2D fluid–structure documents are fsi.steady2d and fsi.transient2d")
    return None


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    return common.entry(doc)


def vector_of(value):
    """A resolved prescribed value as three components, None for a free one: a list of three, or a component object
    (the components it names)."""
    if isinstance(value, dict):
        return tuple(None if value.get(c) is None else float(value[c]) for c in COMPONENTS)
    return tuple(float(c) for c in value)


def _check_vector(value, at, key):
    if isinstance(value, dict):
        unknown = sorted(set(value) - set(COMPONENTS))
        if unknown or not value:
            _refuse(f"{at}: a component object names one or more of x, y and z", at, "E-VALUE-FORM")
    elif isinstance(value, (int, float, str)) or len(value) != 3:
        _refuse(f"{at}: {key} is [x, y, z] or a component object {{\"x\": ...}} of constants", at, "E-VALUE-FORM")
    out = vector_of(value)
    if not all(np.isfinite(v) for v in out if v is not None):
        _refuse(f"{at}: {key} must be finite", at, "E-DOMAIN")
    return out


def _roles(doc, plan, p, path):
    """``(solid region names, fluid region names, fluid material, solid material)``."""
    by_name = {r: m for r, m in plan.regions.items() if m is not None}
    solids = p.get("solid_regions") or []
    if not solids:
        _refuse(f"{path}.solid_regions: name at least one solid region", f"{path}.solid_regions", "E-KEY-MISSING")
    for k, sname in enumerate(solids):
        if sname not in by_name:
            _refuse(f"{path}.solid_regions[{k}]: {sname!r} is not a material region (the regions are "
                    f"{sorted(by_name)})", f"{path}.solid_regions[{k}]", "E-SELECTION-UNKNOWN")
    if len(set(solids)) != len(solids):
        _refuse(f"{path}.solid_regions: a region is named twice", f"{path}.solid_regions")
    fluids = [n for n in by_name if n not in solids]
    if not fluids:
        _refuse(f"{path}.solid_regions: every material region is solid; a fluid–structure document needs a fluid",
                f"{path}.solid_regions")
    fluid_m, solid_m = {by_name[n] for n in fluids}, {by_name[n] for n in solids}
    if len(fluid_m) > 1 or len(solid_m) > 1:
        _refuse("materials: the fluid regions use " + ", ".join(sorted(fluid_m)) + " and the solid regions "
                + ", ".join(sorted(solid_m)) + "; the engine takes one material per role", "materials")
    return list(solids), fluids, fluid_m.pop(), solid_m.pop()


def _check_materials(doc, fluid_material, solid_material):
    materials = doc.si.get("materials") or {}
    for role, mname, keys in (("fluid", fluid_material, FLUID_KEYS), ("solid", solid_material, SOLID_KEYS)):
        where = f"materials.{mname}"
        if role == "fluid" and mname.startswith("physmat:"):
            _refuse(f"{where}: the fluid is given by numbers; physmat's fluid records are temperature tables and the "
                    "engine takes constants (write mass_density and dynamic_viscosity)", where)
        if mname not in materials:
            _refuse(f"{where}: region material {mname!r} is not in materials", where, "E-MATERIAL-UNKNOWN")
        for key in keys:
            value = materials[mname].get(key)
            if value is None:
                _refuse(f"{where}.{key}: the {role} material {mname} gives no {key}; {STEADY} needs it",
                        f"{where}.{key}", "E-PROPERTY-MISSING")
            v = float(value)
            ok = (-1.0 < v < 0.5) if key == "poisson_ratio" else (np.isfinite(v) and v > 0)
            if not ok:
                _refuse(f"{where}.{key}: {key} must be " + ("in (-1, 0.5)" if key == "poisson_ratio" else
                                                             "a finite number > 0"), f"{where}.{key}", "E-DOMAIN")


def _check_model(doc, p, path, solid_material):
    where = f"{path}.model"
    model = p.get("model")
    if model is None:
        _refuse(f"{where}: name the solid's law, for example {{\"type\": \"st_venant_kirchhoff\"}}; {STEADY} has no "
                "default because its engine (St. Venant–Kirchhoff) and mechanics.hyperelasticity3d (Neo-Hookean) "
                "default to different laws", where, "E-KEY-MISSING")
    kind = model["type"]
    for key in model:
        if key != "type" and key not in MODEL_TYPES[kind]:
            owner = next((t for t, keys in MODEL_TYPES.items() if key in keys), None)
            _refuse(f"{where}.{key}: {key} belongs to the {owner} model; the {kind} model does not take it",
                    f"{where}.{key}")
    for key in MODEL_TYPES[kind]:
        if model.get(key) is None:
            _refuse(f"{where}.{key}: a {kind} model needs {key}", f"{where}.{key}", "E-KEY-MISSING")
    if kind == "mooney_rivlin":
        r = float(model["c01_fraction"])
        if not 0 <= r <= 1:
            _refuse(f"{where}.c01_fraction: must lie in [0, 1]", f"{where}.c01_fraction", "E-DOMAIN")
        m = doc.si["materials"][solid_material]
        nu, e = float(m["poisson_ratio"]), float(m["youngs_modulus"])
        mu, lam = e / (2 * (1 + nu)), e * nu / ((1 + nu) * (1 - 2 * nu))
        if r > 0 and lam - 2 * r * mu < 0:
            _refuse(f"{where}.c01_fraction: a Mooney-Rivlin model with c01_fraction {r:g} needs a Poisson ratio of at "
                    f"least {r / (1 + 2 * r):.6g} (lambda - 4 C01 >= 0); {solid_material} has {nu:g}",
                    f"{where}.c01_fraction", "E-DOMAIN")
    elif kind == "ogden":
        terms = model["terms"]
        if not OGDEN_TERMS[0] <= len(terms) <= OGDEN_TERMS[1]:
            _refuse(f"{where}.terms: an Ogden model takes {OGDEN_TERMS[0]} to {OGDEN_TERMS[1]} terms, not "
                    f"{len(terms)}", f"{where}.terms", "E-DOMAIN")
        for k, term in enumerate(terms):
            m_, a = float(term["weight"]), float(term["exponent"])
            if not (np.isfinite(m_) and np.isfinite(a) and a != 0 and m_ * a > 0):
                _refuse(f"{where}.terms[{k}]: each Ogden term needs a nonzero exponent and weight × exponent > 0 "
                        f"(here {m_:g} and {a:g})", f"{where}.terms[{k}]", "E-DOMAIN")


def engine_model(p):
    """galerkin's model of the entry's ``model``."""
    from galerkin.hyperelasticity3d import MooneyRivlin, NeoHookean, Ogden, StVenantKirchhoff
    model = p["model"]
    kind = model["type"]
    if kind == "st_venant_kirchhoff":
        return StVenantKirchhoff()
    if kind == "neo_hookean":
        return NeoHookean()
    if kind == "mooney_rivlin":
        return MooneyRivlin(c01_fraction=float(model["c01_fraction"]))
    return Ogden(tuple((float(t["weight"]), float(t["exponent"])) for t in model["terms"]))


def model_words(p) -> str:
    model = p["model"]
    kind = model["type"]
    if kind == "mooney_rivlin":
        return f"Mooney-Rivlin (c01_fraction {float(model['c01_fraction']):.12g})"
    if kind == "ogden":
        return "Ogden (" + ", ".join(f"({float(t['weight']):.12g}, {float(t['exponent']):.12g})"
                                     for t in model["terms"]) + ")"
    return {"st_venant_kirchhoff": "St. Venant–Kirchhoff", "neo_hookean": "Neo-Hookean"}[kind]


def _names_of(comp, key):
    value = getattr(comp, key, None)
    return set(value or {})


def validate(doc) -> None:
    if doc.si is None:
        _refuse(f'{STEADY} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    if doc.geometry_model is None or doc.component.dimension != "3d":
        _refuse(f"{STEADY} takes a version 1 geometry block with one 3d component", "geometry")
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {STEADY} (for example "0.05 m")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {STEADY} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    comp = doc.component
    where = f"geometry.components.{comp.name}"
    for key in ("selections", "boundary_tags"):
        if INTERFACE in _names_of(comp, key):
            _refuse(f"{where}.{key}.{INTERFACE}: the name {INTERFACE!r} is reserved for the faces the fluid and the "
                    "solid share; rename it", f"{where}.{key}.{INTERFACE}")
    plan = t3._plan(doc, STEADY)
    if plan.route not in ("extrude", "meshloom"):
        _refuse(f"{where}: {STEADY} takes the extrude and meshloom routes in this release; a component with cylinders "
                "or spheres (the builder route) is not taken yet", where)
    _solids, _fluids, fluid_m, solid_m = _roles(doc, plan, p, path)
    _check_materials(doc, fluid_m, solid_m)
    _check_model(doc, p, path, solid_m)
    owner = {}
    for key, need in (("prescribed_velocity", "A prescribed velocity"), ("traction", "A traction"),
                      ("prescribed_displacement", "A prescribed displacement")):
        for bname, value in (p.get(key) or {}).items():
            at = f"{path}.{key}.{bname}"
            if bname == INTERFACE:
                _refuse(f"{at}: {INTERFACE!r} is the coupled interface; the coupling sets it", at)
            m3._check_name(plan, comp, bname, at, need)
            if key == "traction":
                if isinstance(value, dict):
                    _refuse(f"{at}: a traction is [x, y, z] of constants", at, "E-VALUE-FORM")
            _check_vector(value, at, key)
            fluid_side = key != "prescribed_displacement"
            if fluid_side:
                if bname in owner:
                    _refuse(f"{at}: {bname!r} is also in {owner[bname]}; give each fluid boundary one condition", at)
                owner[bname] = key
    for k, bname in enumerate(p.get("symmetry") or []):
        at = f"{path}.symmetry[{k}]"
        if bname == INTERFACE:
            _refuse(f"{at}: {INTERFACE!r} is the coupled interface; the coupling sets it", at)
        m3._check_name(plan, comp, bname, at, "A symmetry plane")
        for key in ("prescribed_velocity", "traction", "prescribed_displacement"):
            if bname in (p.get(key) or {}):
                _refuse(f"{at}: {bname!r} is also in {key}; give that boundary one entry", at)
    if len(set(p.get("symmetry") or [])) != len(p.get("symmetry") or []):
        _refuse(f"{path}.symmetry: a name is listed twice", f"{path}.symmetry")
    if not p.get("prescribed_displacement") and not p.get("symmetry"):
        _refuse(f"{path}.prescribed_displacement: hold the solid by at least one boundary (a clamp is "
                "[0, 0, 0] m)", f"{path}.prescribed_displacement", "E-KEY-MISSING")
    for pname, point in (p.get("displacement_probes") or {}).items():
        if isinstance(point, dict) or len(point) != 3:
            _refuse(f"{path}.displacement_probes.{pname}: a probe is a point [x, y, z] of the solid's reference "
                    "configuration", f"{path}.displacement_probes.{pname}", "E-VALUE-FORM")
    conditions = (set(p.get("prescribed_velocity") or {}) | set(p.get("traction") or {})
                  | set(p.get("prescribed_displacement") or {}) | set(p.get("symmetry") or []))
    for fname, tags in (p.get("force_boundaries") or {}).items():
        at = f"{path}.force_boundaries.{fname}"
        if not tags:
            _refuse(f"{at}: name at least one boundary (the interface is \"interface\")", at, "E-KEY-MISSING")
        for k, tag in enumerate(tags):
            if tag == INTERFACE or tag in conditions or tag in plan.tags:
                continue
            _refuse(f"{at}[{k}]: {tag!r} is not a face tag of the mesh ({sorted(plan.tags)}), a boundary with a "
                    "condition or \"interface\"", f"{at}[{k}]", "E-SELECTION-UNKNOWN")
    if p.get("relative_tolerance") is not None and not (0 < float(p["relative_tolerance"]) < 1):
        _refuse(f"{path}.relative_tolerance: in (0, 1)", f"{path}.relative_tolerance", "E-DOMAIN")
    if p.get("iteration_limit") is not None and int(p["iteration_limit"]) < 1:
        _refuse(f"{path}.iteration_limit: an integer >= 1", f"{path}.iteration_limit", "E-DOMAIN")
    if p.get("load_steps") is not None and not 1 <= int(p["load_steps"]) <= MAXIMUM_LOAD_STEPS:
        _refuse(f"{path}.load_steps: give 1 to {MAXIMUM_LOAD_STEPS} load steps", f"{path}.load_steps", "E-DOMAIN")
    if p.get("schur_complement") is not None and p.get("solver", "direct") != "gmres":
        _refuse(f"{path}.schur_complement: applies to solver \"gmres\" only", f"{path}.schur_complement")
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {STEADY} is steady; it takes {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {STEADY} is headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- the mesh

@dataclass
class Meshed:
    """The engine's mesh and what the kind learned while building it."""
    mesh: object                         # galerkin Mesh3D with regions "fluid" (0) and "solid" (1)
    route: str
    region_materials: dict
    solid_regions: list
    tag_of: dict                         # {document name: face tag of mesh}
    split: int
    interface_faces: int
    faces_used: dict                     # {key: {name: face count}}
    fluid: object                        # the engine's fluid submesh (region_submesh_3d)
    fluid_map: np.ndarray
    solid: object
    solid_map: np.ndarray
    thin: list = field(default_factory=list)
    seconds: float = 0.0
    edge_ratio: float = 0.0
    thin_ratio: float = 0.0


def _owner_of_faces(mesh):
    """{sorted face key: (tet, region)} of every face of the mesh that belongs to one tetrahedron."""
    from galerkin.mesh3d import OUTWARD_FACES
    tets = np.asarray(mesh.tets, dtype=np.int64)
    faces = np.sort(tets[:, OUTWARD_FACES].reshape(-1, 3), axis=1)
    n = np.int64(mesh.num_nodes)
    keys = (faces[:, 0] * n + faces[:, 1]) * n + faces[:, 2]
    owner = np.repeat(np.arange(len(tets)), 4)
    return keys, owner


def _face_keys(faces, n):
    f = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
    n = np.int64(n)
    return (f[:, 0] * n + f[:, 1]) * n + f[:, 2]


def _tagged(doc, mesh, built):
    """``(mesh, {name: tag})``: each boundary name of the entry as a face tag of ``mesh`` (a name that is not one is
    added as ``selection:<name>``, taken out of the tags it overlaps). One name may carry data of both sides; two
    names may not share a face."""
    import copy
    name, p, path = _entry(doc)
    names = []
    for key in ("prescribed_velocity", "traction", "prescribed_displacement"):
        for bname in p.get(key) or {}:
            names.append((bname, f"{path}.{key}.{bname}"))
    for k, bname in enumerate(p.get("symmetry") or []):
        names.append((bname, f"{path}.symmetry[{k}]"))
    faces_of, tag_of, extra = {}, {}, {}
    for bname, at in names:
        if bname in faces_of:
            continue
        faces = thermal3d_natural.selection_faces(doc, mesh, built, bname)
        if not len(faces):
            _refuse("selects no mesh face", at, "E-SELECTION-UNKNOWN")
        faces_of[bname] = (faces, at)
    seen = {}
    for bname, (faces, at) in faces_of.items():
        for face in thermal3d_natural.face_keys(faces):
            if face in seen and seen[face] != bname:
                _refuse(f"{at}: {bname!r} shares mesh faces with {seen[face]!r}; give each face one name", at)
            seen[face] = bname
    for bname, (faces, _at) in faces_of.items():
        tagged = mesh.tagged_faces.get(bname)
        if tagged is not None and thermal3d_natural.face_keys(tagged) == thermal3d_natural.face_keys(faces):
            tag_of[bname] = bname
        else:
            tag_of[bname] = f"selection:{bname}"
            extra[tag_of[bname]] = faces
    if extra:
        mesh = copy.copy(mesh)
        mesh.tagged_faces = m3._retagged(mesh.tagged_faces, extra)
        mesh.boundary = {tag: np.unique(f) for tag, f in mesh.tagged_faces.items()}
    for bname in (p.get("force_boundaries") or {}).values():
        for tag in bname:
            if tag != INTERFACE and tag not in tag_of:
                tag_of[tag] = tag
    return mesh, tag_of


def relabel(mesh, solid_regions):
    """The mesh with the engine's two regions: "fluid" (0) and "solid" (1)."""
    from galerkin.mesh3d import Mesh3D
    names = list(mesh.region_names)
    ids = [names.index(n) for n in solid_regions]
    regions = np.where(np.isin(np.asarray(mesh.regions), ids), 1, 0)
    return Mesh3D(np.asarray(mesh.nodes, float), np.asarray(mesh.tets, np.int64), regions=regions,
                  region_names=["fluid", "solid"],
                  tagged_faces={k: np.asarray(v).copy() for k, v in mesh.tagged_faces.items()})


def split_fluid_corners(mesh, prescribed_tags):
    """``(mesh, count)``: each fluid tetrahedron whose four vertices all lie on faces of ``prescribed_tags`` or on the
    fluid–solid interface split at its centroid into four (``conjugate_heat3d.split_fluid_corners``)."""
    from . import conjugate_heat3d
    return conjugate_heat3d.split_fluid_corners(mesh, ["fluid"], prescribed_tags)


def _parts(tets, n):
    """Connected parts of ``tets`` joined through shared nodes: a label per tetrahedron."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    rows = np.repeat(tets[:, :1], 3, axis=1).ravel()
    cols = tets[:, 1:].ravel()
    graph = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    _count, labels = connected_components(graph, directed=False)
    return labels[tets[:, 0]]


def _face_normals(nodes, faces):
    p = np.asarray(nodes)[np.asarray(faces)]
    nrm = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    return nrm / np.linalg.norm(nrm, axis=1)[:, None]


def plane_axis(nodes, faces):
    """The axis (0, 1, 2) every face of ``faces`` is normal to, or None."""
    n = np.abs(_face_normals(nodes, faces))
    axis = int(np.argmax(n[0]))
    return axis if bool(np.all(n[:, axis] >= 1 - 1e-9)) else None


def _side_faces(sub, tag):
    return np.asarray(sub.tagged_faces.get(tag, np.zeros((0, 3), dtype=np.int64)), dtype=np.int64).reshape(-1, 3)


def fluid_values(doc, meshed):
    """{tag: (x, y, z) with None free} the fluid takes: prescribed_velocity, then symmetry (the normal 0)."""
    _name, p, _path = _entry(doc)
    out = {meshed.tag_of[b]: vector_of(v) for b, v in (p.get("prescribed_velocity") or {}).items()}
    for b in p.get("symmetry") or []:
        tag = meshed.tag_of[b]
        if len(_side_faces(meshed.fluid, tag)):
            axis = plane_axis(meshed.fluid.nodes, _side_faces(meshed.fluid, tag))
            out[tag] = tuple(0.0 if i == axis else None for i in range(3))
    return out


def solid_values(doc, meshed):
    """{tag: (x, y, z) with None free} the solid takes: prescribed_displacement, then symmetry (the normal 0)."""
    _name, p, _path = _entry(doc)
    out = {meshed.tag_of[b]: vector_of(v) for b, v in (p.get("prescribed_displacement") or {}).items()}
    for b in p.get("symmetry") or []:
        tag = meshed.tag_of[b]
        if len(_side_faces(meshed.solid, tag)):
            axis = plane_axis(meshed.solid.nodes, _side_faces(meshed.solid, tag))
            out[tag] = tuple(0.0 if i == axis else None for i in range(3))
    return out


def build(doc):
    """The engine's mesh for a validated document; refuses what needs the mesh."""
    from galerkin.fsi3d import edge_ratio_3d, region_submesh_3d, thin_cell_ratio_3d
    from .geometry_document import GeometryError
    name, p, path = _entry(doc)
    t0 = time.perf_counter()
    try:
        mesh, route, built = t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    region_materials = t3._region_materials(doc, mesh)
    solids = list(p["solid_regions"])
    for k, sname in enumerate(solids):
        if sname not in list(mesh.region_names):
            _refuse(f"{path}.solid_regions[{k}]: region {sname!r} has no tetrahedra in the mesh",
                    f"{path}.solid_regions[{k}]", "E-SELECTION-UNKNOWN")
    tagged, tag_of = _tagged(doc, mesh, built)
    relabelled = relabel(tagged, solids)
    regions = np.asarray(relabelled.regions)
    if not np.any(regions == 0):
        _refuse(f"{path}.solid_regions: no fluid tetrahedron is left in the mesh", f"{path}.solid_regions")
    keys, owner = _owner_of_faces(relabelled)
    side = regions[owner]
    shared = np.intersect1d(keys[side == 0], keys[side == 1])
    if not len(shared):
        _refuse(f"{path}.solid_regions: the solid regions share no face with the fluid; there is no interface",
                f"{path}.solid_regions")
    fluid_tets = np.asarray(relabelled.tets)[regions == 0]
    parts = np.unique(_parts(fluid_tets, int(relabelled.num_nodes)))
    if len(parts) > 1:
        _refuse(f"{path}.solid_regions: the fluid falls into {len(parts)} separate parts, which the solid regions "
                "separate; the 3D flow solver solves one connected fluid mesh, so each chamber needs a document of its "
                "own (or a fluid path that connects them)", f"{path}.solid_regions")
    velocity_tags = [tag_of[b] for b in p.get("prescribed_velocity") or {}]
    solve_mesh, split = split_fluid_corners(relabelled, velocity_tags)
    fluid, fmap = region_submesh_3d(solve_mesh, "fluid")
    solid, smap = region_submesh_3d(solve_mesh, "solid")
    used = {"prescribed_velocity": {}, "traction": {}, "prescribed_displacement": {}, "symmetry": {}}
    for key, sub, word in (("prescribed_velocity", fluid, "fluid"), ("traction", fluid, "fluid"),
                           ("prescribed_displacement", solid, "solid")):
        for bname in p.get(key) or {}:
            n_faces = len(_side_faces(sub, tag_of[bname]))
            if not n_faces:
                at = f"{path}.{key}.{bname}"
                _refuse(f"{at}: {bname!r} has no face on the {word} side (a {key} acts on the {word} faces of a name "
                        "only)", at, "E-SELECTION-UNKNOWN")
            used[key][bname] = n_faces
    for fname, names in (p.get("force_boundaries") or {}).items():
        for k, bname in enumerate(names):
            if bname != INTERFACE and not len(_side_faces(fluid, tag_of[bname])):
                at = f"{path}.force_boundaries.{fname}[{k}]"
                _refuse(f"{at}: {bname!r} has no face on the fluid side, so the fluid exerts no force there (a force "
                        "acts on the fluid faces of a name only)", at, "E-SELECTION-UNKNOWN")
    for k, bname in enumerate(p.get("symmetry") or []):
        at = f"{path}.symmetry[{k}]"
        tag = tag_of[bname]
        faces = np.asarray(solve_mesh.tagged_faces[tag], dtype=np.int64).reshape(-1, 3)
        if plane_axis(solve_mesh.nodes, faces) is None:
            _refuse(f"{at}: the faces of {bname!r} are not one plane normal to x, y or z; a symmetry plane must be "
                    "axis-aligned (the engine frees components by axis)", at)
        used["symmetry"][bname] = {"fluid": int(len(_side_faces(fluid, tag))), "solid": int(len(_side_faces(solid, tag)))}
    meshed = Meshed(solve_mesh, route, region_materials, solids, tag_of, split, int(len(shared)), used, fluid, fmap,
                    solid, smap)
    _check_slip_planes(doc, meshed)
    _check_solid_values(doc, meshed)
    _check_rigid(doc, meshed)
    _check_open(doc, meshed)
    _check_interface_inflow(doc, meshed)
    _default_notes(doc, meshed)
    meshed.thin = _thin(doc, mesh, solids)
    meshed.thin_ratio = thin_cell_ratio_3d(solid)
    _thin_diagnostics(doc, meshed)
    meshed.edge_ratio = edge_ratio_3d(fluid)
    meshed.seconds = time.perf_counter() - t0
    return meshed


def _check_slip_planes(doc, meshed):
    """A fluid slip plane (a name holding the normal velocity and freeing a tangential one) whose solid faces leave
    the normal displacement free would let the solid leave the plane: refused."""
    _name, p, path = _entry(doc)
    solid = solid_values(doc, meshed)
    for bname, value in (p.get("prescribed_velocity") or {}).items():
        v = vector_of(value)
        if all(c is not None for c in v):
            continue
        tag = meshed.tag_of[bname]
        sfaces = _side_faces(meshed.solid, tag)
        if not len(sfaces):
            continue
        axis = plane_axis(meshed.solid.nodes, sfaces)
        if axis is None or v[axis] is None:
            continue
        held = solid.get(tag)
        if held is None or held[axis] is None:
            at = f"{path}.prescribed_velocity.{bname}"
            _refuse(f"{at}: {bname!r} is a slip plane of the fluid (normal {COMPONENTS[axis]} held, a tangential "
                    f"component free), but its solid faces leave the {COMPONENTS[axis]} displacement free, so the "
                    "solid could leave the plane; hold it there in prescribed_displacement, or name the plane in "
                    "symmetry", at)


def _check_solid_values(doc, meshed):
    """Two displacement names with different values at one (node, component): refused at the later name."""
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    _name, p, path = _entry(doc)
    solid_q = QuadraticMesh3D(meshed.solid)
    held, owner = {}, {}
    order = [(b, f"{path}.prescribed_displacement.{b}") for b in p.get("prescribed_displacement") or {}]
    order += [(b, f"{path}.symmetry[{k}]") for k, b in enumerate(p.get("symmetry") or [])]
    values = solid_values(doc, meshed)
    for bname, at in order:
        tag = meshed.tag_of[bname]
        if tag not in values:
            continue
        for node in np.unique(np.asarray(solid_q.tagged_faces[tag])).tolist():
            for i, v in enumerate(values[tag]):
                if v is None:
                    continue
                if (node, i) in held and held[(node, i)] != v:
                    _refuse(f"{at}: sets the {COMPONENTS[i]} displacement of a node that {owner[(node, i)]!r} holds at "
                            f"{held[(node, i)]:.12g} m to {v:.12g} m; the two names must agree where they meet", at)
                held[(node, i)] = v
                owner[(node, i)] = bname


def _held_solid_vertices(doc, meshed):
    """{(solid vertex, component): m} the solid's names hold, on its linear vertices."""
    values = solid_values(doc, meshed)
    held = {}
    for tag, v in values.items():
        for node in np.unique(_side_faces(meshed.solid, tag)).tolist():
            for i, c in enumerate(v):
                if c is not None:
                    held[(node, i)] = c
    return held


def _check_rigid(doc, meshed):
    """Every connected solid part must have its six rigid motions held (the rank rule of mechanics.elasticity3d)."""
    _name, p, path = _entry(doc)
    solid = meshed.solid
    tets = np.asarray(solid.tets, dtype=np.int64)
    labels = _parts(tets, solid.num_nodes)
    keys = np.array(sorted(_held_solid_vertices(doc, meshed)), dtype=np.int64).reshape(-1, 2)
    node_label = np.full(solid.num_nodes, -1)
    node_label[tets.ravel()] = np.repeat(labels, 4)
    for group in np.unique(labels):
        members = np.unique(tets[labels == group])
        x = np.asarray(solid.nodes)[members]
        centre = x.mean(axis=0)
        scale = max(float(np.ptp(x, axis=0).max()), np.finfo(float).tiny)
        mine = keys[node_label[keys[:, 0]] == group] if len(keys) else keys
        rank = 0
        if len(mine):
            rank = np.linalg.matrix_rank(m3._modes((np.asarray(solid.nodes)[mine[:, 0]] - centre) / scale, mine[:, 1]),
                                         tol=m3.RIGID_RANK_TOLERANCE)
        if rank < 6:
            at = f"{path}.prescribed_displacement"
            _refuse(f"{at}: the solid part near ({centre[0]:.6g}, {centre[1]:.6g}, {centre[2]:.6g}) m is free to move "
                    f"or turn in {6 - rank} independent way(s); hold it by prescribed_displacement or symmetry", at)


def _check_open(doc, meshed):
    """Each connected fluid part must leave a normal velocity free somewhere (a face with no data, a traction or a
    free normal component); an enclosed part has no solution when the interface moves."""
    _name, p, path = _entry(doc)
    fluid = meshed.fluid
    tets = np.asarray(fluid.tets, dtype=np.int64)
    labels = _parts(tets, fluid.num_nodes)
    node_label = np.full(fluid.num_nodes, -1)
    node_label[tets.ravel()] = np.repeat(labels, 4)
    values = fluid_values(doc, meshed)
    traction = {meshed.tag_of[b] for b in p.get("traction") or {}}
    open_parts = set()
    for tag, faces in fluid.tagged_faces.items():
        if tag == INTERFACE:
            continue
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        if tag in traction or tag not in values:
            open_parts.update(node_label[faces[:, 0]].tolist())
            continue
        free = [i for i, c in enumerate(values[tag]) if c is None]
        if free:
            n = np.abs(_face_normals(fluid.nodes, faces))
            loose = np.max(n[:, free], axis=1) > 1e-9
            open_parts.update(node_label[faces[loose, 0]].tolist())
    for group in np.unique(labels):
        if int(group) not in open_parts:
            x = np.asarray(fluid.nodes)[np.unique(tets[labels == group])].mean(axis=0)
            at = f"{path}.prescribed_velocity"
            _refuse(f"{at}: the fluid part near ({x[0]:.6g}, {x[1]:.6g}, {x[2]:.6g}) m is enclosed: every one of its "
                    "boundary faces holds its normal velocity and the deforming solid closes the rest; an "
                    "incompressible fluid there has no solution. Leave one boundary without data (stress free), give "
                    "it a traction, or free its normal component", at)


def _check_interface_inflow(doc, meshed):
    """An interface vertex on a face whose prescribed velocity is nonzero takes the interface's no-slip value only
    where the solid holds it fixed in all three components; elsewhere it would have two velocities: refused."""
    _name, p, path = _entry(doc)
    fluid = meshed.fluid
    iface = set(np.unique(_side_faces(fluid, INTERFACE)).tolist())
    held = _held_solid_vertices(doc, meshed)
    solid_index = {int(v): k for k, v in enumerate(np.asarray(meshed.solid_map).tolist())}
    for bname, value in (p.get("prescribed_velocity") or {}).items():
        v = vector_of(value)
        if all(c is None or c == 0 for c in v):
            continue
        tag = meshed.tag_of[bname]
        for node in sorted(set(np.unique(_side_faces(fluid, tag)).tolist()) & iface):
            s = solid_index[int(meshed.fluid_map[node])]
            if not all(held.get((s, i)) == 0.0 for i in range(3)):
                x = np.asarray(fluid.nodes)[node]
                at = f"{path}.prescribed_velocity.{bname}"
                _refuse(f"{at}: {bname!r} meets the solid at ({x[0]:.6g}, {x[1]:.6g}, {x[2]:.6g}) m, where the solid "
                        "is not held; a nonzero velocity there contradicts the interface's no-slip wall. End the name "
                        "before the solid, or clamp the solid there", at)


def _default_notes(doc, meshed):
    """``I-DEFAULT-BOUNDARY`` for each fluid face tag without a condition: stress free."""
    from physmat.units import Diagnostic
    name, p, _path = _entry(doc)
    values = fluid_values(doc, meshed)
    traction = {meshed.tag_of[b] for b in p.get("traction") or {}}
    shown = {t: b for b, t in meshed.tag_of.items()}
    for tag in sorted(meshed.fluid.tagged_faces):
        if tag == INTERFACE or tag in values or tag in traction:
            continue
        label = shown.get(tag, tag)
        found = Diagnostic("I-DEFAULT-BOUNDARY", f"physics.{name}.traction.{label}",
                           f"boundary {label!r} has no condition on its fluid faces: they are stress-free (traction "
                           "0 Pa), so fluid may cross them; give a wall prescribed_velocity [0, 0, 0] m/s")
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            add_warning(doc, found)


def _thin(doc, mesh, solids):
    """The solid regions with no interior vertex (one tetrahedron across)."""
    from galerkin.mesh3d import OUTWARD_FACES
    out = []
    names = list(mesh.region_names)
    for sname in solids:
        tets = np.asarray(mesh.tets)[np.asarray(mesh.regions) == names.index(sname)]
        faces = np.sort(tets[:, OUTWARD_FACES].reshape(-1, 3), axis=1)
        _u, counts = np.unique(faces, axis=0, return_counts=True)
        boundary = set(_u[counts == 1].ravel().tolist())
        if set(tets.ravel().tolist()) <= boundary:
            out.append(sname)
    return out


def _thin_diagnostics(doc, meshed):
    """W-FSI3D-THIN-SOLID before the solve, by the engine's own measure and threshold (the engine warns on the same
    solid when it runs; carry_warnings maps that warning to this code)."""
    from galerkin.fsi3d import THIN_CELL_RATIO
    from physmat.units import Diagnostic
    _name, _p, path = _entry(doc)
    if meshed.thin_ratio <= THIN_CELL_RATIO:
        return
    found = Diagnostic("W-FSI3D-THIN-SOLID", f"{path}.solid_regions",
                       f"the solid has a tetrahedron {meshed.thin_ratio:.3g} times as long as it is thick (above the "
                       f"engine's {THIN_CELL_RATIO:g}): P2 tetrahedra that flat lock when the solid bends across "
                       "them, so its deflection can be a fraction of the true one (one layer of them in a clamped "
                       "plate reached 0.80 of the plate's deflection at 6.3 and 0.03 at 50); put more cells across "
                       "the thickness or refine the solid along its plane")
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        add_warning(doc, found)


def add_warning(doc, found):
    """Append a diagnostic of the run; the run's warnings are the document's diagnostics, so `--strict` refuses them
    unless physics.<name>.accept names the code with a reason (it is acknowledged then)."""
    from .diagnostics import acknowledge
    name, _p, _path = _entry(doc)
    reason = (((doc.data.get("physics") or {}).get(name) or {}).get("accept") or {}).get(found.code)
    doc.diagnostics.append(found if reason is None or found.severity == "error" else acknowledge(found, reason))


# ----------------------------------------------------------------------------- probes

def locate(nodes, tets, points, tolerance=1e-9):
    """``(tetrahedron, barycentric (P, 4))`` of each point in the linear tetrahedra, -1 where outside."""
    nodes, tets = np.asarray(nodes, float), np.asarray(tets, np.int64)[:, :4]
    p0 = nodes[tets[:, 0]]
    m = np.stack([nodes[tets[:, 1]] - p0, nodes[tets[:, 2]] - p0, nodes[tets[:, 3]] - p0], axis=2)   # (T, 3, 3)
    inv = np.linalg.inv(m)
    found, bary = [], []
    for q in np.asarray(points, float).reshape(-1, 3):
        lam = np.einsum("tij,tj->ti", inv, q[None, :] - p0)
        full = np.column_stack([1 - lam.sum(axis=1), lam])
        inside = np.flatnonzero(np.all(full >= -tolerance, axis=1))
        if not len(inside):
            found.append(-1)
            bary.append(np.full(4, np.nan))
            continue
        k = int(inside[0])
        found.append(k)
        bary.append(full[k])
    return np.asarray(found), np.asarray(bary)


def evaluate_p2(quadratic, values, points):
    """A P2 field (nodes, c) of a ``QuadraticMesh3D`` at reference points (P, 3): the ten shape functions of the
    tetrahedron holding each point (vertices 0–3, then the midpoints of edges 01, 12, 20, 03, 13, 23)."""
    tets = np.asarray(quadratic.tets)
    k, lam = locate(quadratic.nodes, tets, points)
    if np.any(k < 0):
        raise ValueError("a point is outside the mesh")
    from galerkin.quadratic_mesh3d import TET10_EDGES
    shape = np.column_stack([lam * (2 * lam - 1)] + [4 * lam[:, a] * lam[:, b] for a, b in TET10_EDGES])  # (P, 10)
    vals = np.asarray(values, float)[tets[k]]                                                           # (P, 10, c)
    return np.einsum("pn,pnc->pc", shape, vals)


def _probe_points(doc):
    _name, p, _path = _entry(doc)
    probes = p.get("displacement_probes") or {}
    return list(probes), np.array([[float(c) for c in v] for v in probes.values()]).reshape(-1, 3)


def _check_probes(doc, meshed):
    _name, _p, path = _entry(doc)
    names, points = _probe_points(doc)
    if not names:
        return
    k, _lam = locate(meshed.solid.nodes, meshed.solid.tets, points)
    for pname, q, found in zip(names, points, k):
        if found < 0:
            at = f"{path}.displacement_probes.{pname}"
            _refuse(f"{at}: the point ({q[0]:.6g}, {q[1]:.6g}, {q[2]:.6g}) m is not in the solid's reference "
                    "configuration", at, "E-SELECTION-UNKNOWN")


# ----------------------------------------------------------------------------- size and cost

def unknowns(meshed):
    """``(flow, solid)`` unknowns: 3 per fluid P2 node plus 1 per fluid vertex; 3 per solid P2 node."""
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    return (3 * QuadraticMesh3D(meshed.fluid).num_nodes + meshed.fluid.num_nodes,
            3 * QuadraticMesh3D(meshed.solid).num_nodes)


def estimate_memory_gib(flow_unknowns, solver):
    """The memory estimate of section 7.1 (GiB): "direct" the engine's sparse-LU estimate (at least 0.5 GiB),
    "gmres" 0.5 GiB plus 19 kB per flow unknown."""
    if solver == "direct":
        from galerkin.fsi3d import estimated_direct_memory_gib
        return max(BASE_MEMORY_GIB, float(estimated_direct_memory_gib(flow_unknowns)))
    return BASE_MEMORY_GIB + GMRES_BYTES_PER_UNKNOWN * flow_unknowns / 1024 ** 3


def estimate_seconds(flow_unknowns, solver, load_steps):
    """The time estimate of section 7.1 (s): EXPECTED_EVALUATIONS coupled evaluations per load step."""
    seconds, at, exponent = DIRECT_EVALUATION if solver == "direct" else GMRES_EVALUATION
    return EXPECTED_EVALUATIONS * load_steps * seconds * (flow_unknowns / at) ** exponent


def estimates(doc, meshed):
    _name, p, _path = _entry(doc)
    flow, solid = unknowns(meshed)
    solver = p.get("solver", "direct")
    steps = int(p.get("load_steps") or 1)
    return {"flow_unknowns": int(flow), "solid_unknowns": int(solid), "solver": solver, "load_steps": steps,
            "edge_ratio": float(meshed.edge_ratio), "memory_gib": float(estimate_memory_gib(flow, solver)),
            "seconds": float(estimate_seconds(flow, solver, steps))}


def check_size(doc, meshed, est):
    """The limits of section 7.1 (E-MESH-COUNT at mesh.element_size) and the kept-field cap."""
    _name, p, path = _entry(doc)
    words = (f"{est['flow_unknowns']:,} flow unknowns, {est['solid_unknowns']:,} solid unknowns; estimated "
             f"{est['memory_gib']:.3g} GiB and {est['seconds'] / 60:.3g} min with solver \"{est['solver']}\"")
    if est["solver"] == "direct" and est["memory_gib"] > DIRECT_MEMORY_LIMIT_GIB:
        _refuse(f"mesh.element_size: {words}; a \"direct\" flow solve is limited to {DIRECT_MEMORY_LIMIT_GIB:g} GiB "
                "estimated. Use solver \"gmres\" or a larger mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")
    if est["solver"] == "gmres" and est["flow_unknowns"] > GMRES_UNKNOWN_LIMIT:
        _refuse(f"mesh.element_size: {words}; a \"gmres\" flow solve is limited to {GMRES_UNKNOWN_LIMIT:,} flow "
                "unknowns. Use a larger mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")
    if est["solid_unknowns"] > SOLID_UNKNOWN_LIMIT:
        _refuse(f"mesh.element_size: {words}; the solid's factored solve is limited to {SOLID_UNKNOWN_LIMIT:,} "
                "unknowns. Use a larger element size in the solid.", "mesh.element_size", "E-MESH-COUNT")
    size = field_bytes(meshed)
    if size > MAXIMUM_FIELD_BYTES:
        _refuse(f"{path}: the saved fields would take about {size / 1024 ** 3:.3g} GiB; the limit is "
                f"{MAXIMUM_FIELD_BYTES / 1024 ** 3:g} GiB. Take a coarser mesh.", path, "E-DOMAIN")


def field_bytes(meshed):
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    nf2, nf = QuadraticMesh3D(meshed.fluid).num_nodes, meshed.fluid.num_nodes
    ns2 = QuadraticMesh3D(meshed.solid).num_nodes
    tf, ts = len(meshed.fluid.tets), len(meshed.solid.tets)
    return 8 * (3 * nf2 + nf + 3 * nf2 + 3 * nf + 3 * ns2 + 3 * ns2 + 4 * tf + 10 * ts + ts)


def _cost_diagnostics(doc, est):
    from physmat.units import Diagnostic
    name, _p, path = _entry(doc)
    out = []
    if est["solver"] == "direct" and est["memory_gib"] > DIRECT_MEMORY_WARNING_GIB:
        out.append(Diagnostic("W-FSI3D-DIRECT-MEMORY", path,
                              f"the \"direct\" flow solve of {est['flow_unknowns']:,} unknowns is estimated at "
                              f"{est['memory_gib']:.3g} GiB (the engine's sparse-LU estimate, scaled from 9.2 GiB at "
                              "115,700 unknowns); solver \"gmres\" needs far less"))
    if est["seconds"] > LONG_RUN_SECONDS:
        out.append(Diagnostic("I-FSI3D-LONG-RUN", path,
                              f"the run is estimated at {est['seconds'] / 60:.3g} min ({EXPECTED_EVALUATIONS} coupled "
                              f"evaluations per load step; measured: 48.6 min for 200,550 unknowns with \"gmres\", "
                              "4.5 min for 28,549 with \"direct\")"))
    for d in out:
        if not any(x.code == d.code and x.path == d.path for x in doc.diagnostics):
            add_warning(doc, d)


def cost_line(est):
    return (f"unknowns: {est['flow_unknowns']:,} flow (P2 velocity, P1 pressure) and {est['solid_unknowns']:,} solid "
            f"(P2 displacement); solver \"{est['solver']}\", {est['load_steps']} load step(s); fluid edge ratio "
            f"{est['edge_ratio']:.3g}; estimated {est['memory_gib']:.3g} GiB and {est['seconds'] / 60:.3g} min")


# ----------------------------------------------------------------------------- the engine call

def _solver_options(p):
    out = {}
    for key in ("coupling", "relative_tolerance", "iteration_limit", "mesh_stiffness", "solver", "schur_complement",
                "load_steps"):
        if p.get(key) is not None:
            value = p[key]
            if key in ("iteration_limit", "load_steps"):
                value = int(value)
            elif key == "relative_tolerance":
                value = float(value)
            out[key] = value
    return out


def corner_rule(fluid_q, values, name_of=None, path="physics"):
    """``({tag: value or callback}, {tag: {owner: points}})``: at a P2 point that two fully prescribed tags hold, a
    zero value wins over a nonzero one, whichever tag is written first; two different nonzero values there are refused
    (E-CONTRACT at the later tag's name, ``name_of`` maps a tag to it). A fully prescribed nonzero tag takes the
    interface's zero at its interface points. Tags with a free component are handed on as written (the engine merges
    components)."""
    points = np.asarray(fluid_q.nodes, dtype=float)
    name_of = name_of or {}

    def pts(tag):
        return [tuple(x) for x in points[np.unique(np.asarray(fluid_q.tagged_faces[tag]))].tolist()]
    interface = set(pts(INTERFACE))
    full = {tag: value for tag, value in values.items() if not any(c is None for c in value)}
    mine = {tag: pts(tag) for tag in full}
    holders = {}
    for tag in full:
        for pt in mine[tag]:
            holders.setdefault(pt, []).append(tag)
    out, taken = {}, {}
    for tag, value in values.items():
        if tag not in full:
            out[tag] = value
            continue
        override, counts = {}, {}
        nonzero = any(c != 0 for c in value)
        for pt in mine[tag]:
            if nonzero and pt in interface:
                override[pt] = (0.0, 0.0, 0.0)
                counts[INTERFACE] = counts.get(INTERFACE, 0) + 1
                continue
            others = [o for o in holders[pt] if o != tag and tuple(full[o]) != tuple(value)]
            if not others:
                continue
            zeros = sorted(o for o in others if not any(c != 0 for c in full[o]))
            if nonzero and zeros:
                override[pt] = (0.0, 0.0, 0.0)
                counts[zeros[0]] = counts.get(zeros[0], 0) + 1
            elif nonzero:
                pair = [tag, others[0]]
                later = max(pair, key=lambda t: list(values).index(t))
                earlier = pair[0] if later == pair[1] else pair[1]
                at = f"{path}.prescribed_velocity.{name_of.get(later, later)}"
                _refuse(f"{at}: {name_of.get(later, later)!r} and {name_of.get(earlier, earlier)!r} prescribe "
                        f"different nonzero velocities at the P2 points they share, e.g. at {pt}; neither can hold "
                        "there. Give one of them zero there, or separate the faces", at)
        out[tag] = _callback(value, override) if override else value
        if counts:
            taken[tag] = counts
    return out, taken


def _callback(value, override):
    def velocity(points):
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        out = np.empty((len(points), 3))
        out[...] = value
        for i, pt in enumerate(points.tolist()):
            hit = override.get(tuple(pt))
            if hit is not None:
                out[i] = hit
        return out
    return velocity


def solver_arguments(doc, meshed):
    """The keyword arguments of ``solve_fsi_steady_3d`` (``mesh`` excluded) and the shared points taken."""
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    _name, p, _path = _entry(doc)
    materials = doc.si["materials"]
    fmat = meshed.region_materials[next(r for r in meshed.region_materials if r not in meshed.solid_regions)]
    smat = meshed.region_materials[meshed.solid_regions[0]]
    names = {tag: b for b, tag in meshed.tag_of.items()}
    velocity, taken = corner_rule(QuadraticMesh3D(meshed.fluid), fluid_values(doc, meshed), names, _path)
    velocity = dict(sorted(velocity.items()))      # by tag: the order of the names in the document changes no number
    traction = {meshed.tag_of[b]: tuple(float(c) for c in v) for b, v in (p.get("traction") or {}).items()}
    kwargs = {"mass_density": float(materials[fmat]["mass_density"]),
              "dynamic_viscosity": float(materials[fmat]["dynamic_viscosity"]),
              "prescribed_velocity": velocity,
              "youngs_modulus": float(materials[smat]["youngs_modulus"]),
              "poisson_ratio": float(materials[smat]["poisson_ratio"]),
              "prescribed_displacement": solid_values(doc, meshed),
              "model": engine_model(p),
              **_solver_options(p)}
    if traction:
        kwargs["traction"] = traction
    return kwargs, taken


_WARNINGS = (("W-FSI3D-STRETCHED-CELLS", "stretched"), ("W-FSI3D-SQUEEZED-CELLS", "squeezes a tetrahedron"),
             ("W-FSI3D-DIRECT-MEMORY", "sparse LU is estimated"),
             ("W-FSI3D-THIN-SOLID", "times as long as it is thick"))
#: codes the kind raises itself before the solve, at their own path: the engine's warning of the same kind adds none
_RAISED_BEFORE = {"W-FSI3D-THIN-SOLID": ".solid_regions"}


def carry_warnings(doc, caught):
    """The engine's warnings as diagnostics at the physics entry, in the engine's words."""
    from physmat.units import Diagnostic
    _name, _p, path = _entry(doc)
    for w in caught:
        text = str(w.message)
        code = next((c for c, words in _WARNINGS if words in text), "W-FSI3D-ENGINE")
        at = path + _RAISED_BEFORE.get(code, "")
        if code in _RAISED_BEFORE and any(d.code == code and d.path == at for d in doc.diagnostics):
            continue
        found = Diagnostic(code, at, f"galerkin: {text}")
        if not any(d.code == found.code and d.path == found.path and d.message == found.message
                   for d in doc.diagnostics):
            add_warning(doc, found)


class Progress:
    """The progress files of a run (registration section 7.3 and amendment 1, item 4): ``status.json``,
    ``coupling.jsonl`` (one line per coupling iteration, flushed and fsync'ed) and ``load_step_<k>.npz`` after
    each converged load step."""

    def __init__(self, folder, estimate):
        self.folder = Path(folder)
        self.folder.mkdir(parents=True, exist_ok=False)
        self.run_id = uuid.uuid4().hex
        self.started = time.time()
        self.estimate = estimate
        self.lines = 0
        self.status("running")
        self._file = open(self.folder / "coupling.jsonl", "a", encoding="utf-8")

    def status(self, state, **more):
        data = {"state": state, "run_id": self.run_id, "started": self.started, "estimate": self.estimate, **more}
        tmp = self.folder / "status.json.tmp"
        tmp.write_text(json.dumps(data, allow_nan=False, indent=1) + "\n", encoding="utf-8")
        os.replace(tmp, self.folder / "status.json")

    def write(self, record):
        line = {"load_step": int(record["load_step"]), "load_steps": int(record["load_steps"]),
                "iteration": int(record["iteration"]), "change": float(record["change"]),
                "converged": bool(record["converged"]), "elapsed": time.time() - self.started}
        self._file.write(json.dumps(line, allow_nan=False) + "\n")
        self._file.flush()
        os.fsync(self._file.fileno())
        self.lines += 1
        if record["converged"]:
            flow, solid = record["flow"], record["solid"]
            np.savez(self.folder / f"load_step_{int(record['load_step'])}.npz",
                     interface_displacement=np.asarray(record["interface_displacement"], float),
                     velocity=np.asarray(flow.velocity, float), pressure=np.asarray(flow.pressure, float),
                     position=np.asarray(flow.mesh.nodes, float), displacement=np.asarray(solid.displacement, float))

    def history(self, history):
        """The change history of a failed coupling (FsiConvergenceError), when no line was written live."""
        for k, change in enumerate(history):
            self.write({"load_step": 0, "load_steps": 0, "iteration": k, "change": change, "converged": False})

    def close(self):
        if not self._file.closed:
            self._file.close()


def _failure(exc, path, caught=()):
    """``E-DOMAIN`` at the physics entry with the engine's words, and the engine's warnings of the run (a stall of
    "gmres" on stretched cells is warned before the first solve)."""
    notes = "".join(f" [{next((c for c, w in _WARNINGS if w in str(x.message)), 'W-FSI3D-ENGINE')}: {x.message}]"
                    for x in caught)
    raise DocumentError(f"{path}: the fluid–structure solve did not converge: {exc}{notes}", path=path,
                        code="E-DOMAIN") from exc


def run(doc, verbose=True, *, progress=None, on_event=None):
    """Run an ``fsi.steady3d`` document. ``progress``: a folder (it must not exist) for the progress files;
    ``on_event``: a callable given one JSON-data dict per coupling iteration (``simcase.run``'s)."""
    doc.validate()
    doc = doc.copy()
    doc.validate()
    name, p, path = _entry(doc)
    meshed = build(doc)
    _check_probes(doc, meshed)
    est = estimates(doc, meshed)
    check_size(doc, meshed, est)
    _cost_diagnostics(doc, est)
    kwargs, taken = solver_arguments(doc, meshed)
    if verbose:
        print(cost_line(est))
    from galerkin.fsi import FsiConvergenceError
    from galerkin.fsi3d import solve_fsi_steady_3d
    writer = None if progress is None else Progress(progress, est)

    def on_iteration(record):
        if writer is not None:
            writer.write(record)
        if on_event is not None:
            on_event({"event": "coupling_iteration", "load_step": int(record["load_step"]),
                      "load_steps": int(record["load_steps"]), "iteration": int(record["iteration"]),
                      "change": float(record["change"]), "converged": bool(record["converged"])})
    hook = {} if writer is None and on_event is None else {"on_iteration": on_iteration}
    start = time.perf_counter()
    caught = []
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            solved = solve_fsi_steady_3d(meshed.mesh, **kwargs, **hook)
    except FsiConvergenceError as exc:
        if writer is not None:
            if not writer.lines:
                writer.history(getattr(exc, "history", ()) or ())
            writer.status("failed", code="E-DOMAIN", path=path, message=str(exc))
            writer.close()
        _failure(exc, path, caught)
    except ValueError as exc:
        if writer is not None:
            writer.status("failed", code="E-CONTRACT", path=path, message=str(exc))
            writer.close()
        raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc
    seconds = time.perf_counter() - start
    carry_warnings(doc, caught)
    result = Fsi3DRunResult(doc, meshed, kwargs, taken, solved, {"mesh": meshed.seconds, "solve": seconds}, [], est,
                            _peak_rss_gib(), None if writer is None else writer)
    result.check_balance()
    _stability_note(doc)
    if writer is not None:
        writer.status("solved")
        writer.close()
    printed = [doc.summary(), *result.result_lines()]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def _peak_rss_gib():
    try:
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return float(rss) / 1024 ** 2                       # KiB on Linux
    except (ImportError, AttributeError):
        return None


def _stability_note(doc):
    from physmat.units import Diagnostic
    _name, _p, path = _entry(doc)
    found = Diagnostic("I-FSI3D-NO-STABILITY-CHECK", path, STABILITY_TEXT)
    if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
        add_warning(doc, found)


# ----------------------------------------------------------------------------- the balance (F1–F4)

def interface_balance(solved, kwargs, prescribed_tags):
    """The engine study's F1–F4 at the coupled state (registration section 5):

    - F1: the largest component of (sum of the solid's loads − sum of the fluid's interface forces) over the sum of
      the magnitudes of the fluid's nodal interface forces (the scale of F4 too);
    - F2: the largest residual force of the solid at its free nodal components over the norm of its applied load,
      and the norm of (sum of reactions + sum of applied loads) over the sum of the applied loads' magnitudes;
    - F3: the flow's last normalized residual;
    - F4: the norm of (sum of the momentum residual over every prescribed velocity row + the traction load over the
      free rows − int rho (u . grad) u dx) over that scale: the free rows of a
      traction face hold its load, which the residual leaves out; at its held rows the residual holds it already."""
    from galerkin.fsi3d import momentum_residual_3d, traction_load_3d
    fluid_force = np.asarray(solved.fluid_interface_force, float)
    load = np.asarray(solved.interface_force, float)
    total = fluid_force.sum(axis=0)
    # the scales are sums of nodal magnitudes, not the norm of a net force, which is zero where the loads cancel
    scale = max(float(np.linalg.norm(fluid_force, axis=1).sum()), np.finfo(float).tiny)
    f1 = float(np.max(np.abs(load.sum(axis=0) - total)) / scale)
    solid = solved.solid
    applied = np.asarray(solid.applied_force, float)
    reaction = np.asarray(solid.reaction_force, float)
    residual = np.asarray(solid.residual_force, float)
    free = reaction == 0.0
    load_norm = max(float(np.linalg.norm(applied)), np.finfo(float).tiny)
    f2_free = float(np.max(np.abs(residual[free])) / load_norm) if np.any(free) else 0.0
    total_load = max(float(np.linalg.norm(applied, axis=1).sum()), np.finfo(float).tiny)
    f2_reaction = float(np.linalg.norm(reaction.sum(axis=0) + applied.sum(axis=0)) / total_load)
    f3 = float(solved.flow.newton_residuals[-1]) if len(solved.flow.newton_residuals) else 0.0
    flow = solved.flow
    r, convective = momentum_residual_3d(flow, mass_density=kwargs["mass_density"],
                                         dynamic_viscosity=kwargs["dynamic_viscosity"])
    rows = np.zeros(r.shape, dtype=bool)
    for tag, comps in prescribed_tags.items():
        nodes = np.unique(np.asarray(flow.mesh.tagged_faces[tag]))
        for c in comps:
            rows[nodes, c] = True
    s = np.where(rows, r, 0.0).sum(axis=0)
    traction = kwargs.get("traction")
    if traction:                       # a traction face's free rows hold its load: the residual has no traction term;
        load = traction_load_3d(flow, traction)          # at its held rows (shared with a wall) R already holds it
        s = s + np.where(rows, 0.0, load).sum(axis=0)
    f4 = float(np.linalg.norm(s - convective) / scale)
    return {"F1": f1, "F2_free": f2_free, "F2_reaction": f2_reaction, "F3": f3, "F4": f4,
            "convective_integral": [float(c) for c in convective]}


# ----------------------------------------------------------------------------- results

@dataclass
class Fsi3DRunResult:
    """A steady 3D fluid–structure result in SI: ``solved`` is galerkin's ``SteadyFsi3DResult``; ``meshed`` the
    engine's mesh and what the kind learned building it."""
    doc: Document
    meshed: Meshed
    solver_arguments: dict
    corner_points_taken_from: dict
    solved: object
    timings: dict
    log: list
    estimate: dict
    peak_rss_gib: float | None
    progress: object = None

    physics_type = STEADY
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    @property
    def fluid_properties(self):
        kw = self.solver_arguments
        return {"mass_density": kw["mass_density"], "dynamic_viscosity": kw["dynamic_viscosity"]}

    @property
    def probes(self) -> dict:
        """{name: (3,)} m, the displacement at the probe's reference point."""
        names, points = _probe_points(self.doc)
        if not names:
            return {}
        s = self.solved
        values = evaluate_p2(s.solid_mesh, s.solid.displacement, points)
        return {n: values[k] for k, n in enumerate(names)}

    @property
    def forces(self) -> dict:
        """{name: (3,)} N: the fluid's force on the union of face tags, by the engine's definition of its interface
        force: at the nodes the tags share with other faces, those faces' share (a traction's load, the discrete
        traction of a face with a prescribed velocity, the interface's included) is taken out."""
        from galerkin.fsi3d import fluid_boundary_force_3d
        _name, p, _path = _entry(self.doc)
        flow = self.solved.flow
        kw = self.solver_arguments
        velocity = dict(kw["prescribed_velocity"])
        velocity[INTERFACE] = (0.0, 0.0, 0.0)
        out = {}
        for fname, names in (p.get("force_boundaries") or {}).items():
            tags = [INTERFACE if n == INTERFACE else self.meshed.tag_of[n] for n in names]
            present = [t for t in tags if t in flow.mesh.tagged_faces and len(flow.mesh.tagged_faces[t])]
            out[fname] = (np.asarray(fluid_boundary_force_3d(flow, present, **self.fluid_properties,
                                                             prescribed_velocity=velocity,
                                                             traction=kw.get("traction") or {}))
                          if present else None)
        return out

    def prescribed_rows(self):
        """{tag of the flow mesh: held components} of every prescribed velocity, the interface included."""
        out = {INTERFACE: (0, 1, 2)}
        for tag, value in self.solver_arguments["prescribed_velocity"].items():
            out[tag] = (0, 1, 2) if callable(value) else tuple(i for i, c in enumerate(value) if c is not None)
        return out

    @property
    def balance(self) -> dict:
        if not hasattr(self, "_balance"):
            self._balance = interface_balance(self.solved, self.solver_arguments, self.prescribed_rows())
        return self._balance

    def check_balance(self):
        """``W-FSI3D-BALANCE`` when a value of F1–F4 exceeds BALANCE_WARNING."""
        from physmat.units import Diagnostic
        _name, _p, path = _entry(self.doc)
        b = self.balance
        values = {"F1": b["F1"], "F2": max(b["F2_free"], b["F2_reaction"]), "F3": b["F3"], "F4": b["F4"]}
        over = {k: v for k, v in values.items() if v > BALANCE_WARNING[k]}
        if over:
            found = Diagnostic("W-FSI3D-BALANCE", path,
                               "the interface force balance does not close: " + ", ".join(
                                   f"{k} = {v:.3g} (above {BALANCE_WARNING[k]:g})" for k, v in over.items())
                               + "; the coupled state may be inaccurate")
            if not any(d.code == found.code and d.path == found.path for d in self.doc.diagnostics):
                add_warning(self.doc, found)
        return values

    def arrays(self) -> dict:
        s = self.solved
        flow, solid = s.flow, s.solid
        fluid_q = flow.mesh
        return {"fluid_node_coordinates": np.asarray(s.fluid_mesh.nodes, float),
                "fluid_tetrahedra": np.asarray(s.fluid_mesh.tets, np.int64),
                "fluid_edges": np.asarray(fluid_q.edges, np.int64),
                "position": np.asarray(fluid_q.nodes, float),
                "velocity": np.asarray(flow.velocity, float),
                "pressure": np.asarray(flow.pressure, float),
                "solid_node_coordinates": np.asarray(s.solid_mesh.nodes, float),
                "solid_tetrahedra": np.asarray(s.solid_mesh.tets, np.int64),
                "displacement": np.asarray(solid.displacement, float),
                "volume_ratio": np.asarray(solid.jacobian, float),
                "fluid_node_map": np.asarray(s.fluid_node_map, np.int64),
                "solid_node_map": np.asarray(s.solid_node_map, np.int64),
                "interface_nodes": np.asarray(s.interface_nodes, np.int64),
                "interface_force": np.asarray(s.interface_force, float),
                "fluid_interface_nodes": np.asarray(s.fluid_interface_nodes, np.int64),
                "fluid_interface_force": np.asarray(s.fluid_interface_force, float)}

    def field_specs(self) -> dict:
        a = self.arrays()

        def spec(name, quantity, location, components=False):
            out = {"quantity": quantity, "location": location, "shape": list(a[name].shape)}
            if components:
                out["components"] = list(COMPONENTS)
            return out
        return {"fluid_node_coordinates": spec("fluid_node_coordinates", None, "fluid_reference_vertices", True),
                "fluid_tetrahedra": spec("fluid_tetrahedra", None, "fluid_tetrahedron_connectivity"),
                "fluid_edges": spec("fluid_edges", None, "fluid_edge_connectivity"),
                "position": spec("position", "position", "fluid_moved_p2_nodes_vertices_then_edge_midpoints", True),
                "velocity": spec("velocity", "velocity", "fluid_p2_nodes_vertices_then_edge_midpoints", True),
                "pressure": spec("pressure", "pressure", "fluid_vertices"),
                "solid_node_coordinates": spec("solid_node_coordinates", None, "solid_reference_p2_nodes", True),
                "solid_tetrahedra": spec("solid_tetrahedra", None, "solid_ten_node_connectivity"),
                "displacement": spec("displacement", "displacement", "solid_p2_nodes_vertices_then_edge_midpoints",
                                     True),
                "volume_ratio": spec("volume_ratio", "volume_ratio", "solid_tetrahedra"),
                "fluid_node_map": spec("fluid_node_map", None, "fluid_vertices"),
                "solid_node_map": spec("solid_node_map", None, "solid_vertices"),
                "interface_nodes": spec("interface_nodes", None, "solid_interface_p2_nodes"),
                "interface_force": spec("interface_force", None, "solid_interface_p2_nodes", True),
                "fluid_interface_nodes": spec("fluid_interface_nodes", None, "fluid_interface_p2_nodes"),
                "fluid_interface_force": spec("fluid_interface_force", None, "fluid_interface_p2_nodes", True)}

    def engine_options(self) -> dict:
        out = dict(ENGINE_DEFAULTS)
        out.update({k: v for k, v in self.solver_arguments.items() if k in out})
        return out

    def result_lines(self) -> list:
        regions = np.asarray(self.meshed.mesh.regions)
        s = self.solved
        lines = [f"mesh: {int(np.sum(regions == 0))} fluid and {int(np.sum(regions == 1))} solid tetrahedra, "
                 f"{self.meshed.interface_faces} interface faces; {self.meshed.split} fluid corner tetrahedra split",
                 f"coupling: {len(s.load_step_histories)} load step(s), "
                 + ", ".join(str(len(h)) for h in s.load_step_histories) + " iterations, last change "
                 f"{s.coupling_history[-1]:.3g}"]
        for pname, v in self.probes.items():
            lines.append(f"probe {pname}: displacement [{v[0]:.8g}, {v[1]:.8g}, {v[2]:.8g}] m")
        for fname, v in self.forces.items():
            if v is not None:
                lines.append(f"force {fname}: [{v[0]:.8g}, {v[1]:.8g}, {v[2]:.8g}] N")
        b = self.balance
        lines.append(f"interface balance: F1 {b['F1']:.3g}, F2 {max(b['F2_free'], b['F2_reaction']):.3g}, "
                     f"F3 {b['F3']:.3g}, F4 {b['F4']:.3g}")
        lines.append(f"smallest moved fluid volume ratio {float(s.smallest_volume_ratio):.4g}; stability: not checked")
        return lines

    def summary(self) -> dict:
        vo = results_common.value_object
        doc, s = self.doc, self.solved
        name, p, _path = _entry(doc)
        regions = np.asarray(self.meshed.mesh.regions)
        disp = np.asarray(s.solid.displacement, float)
        F = np.asarray(s.solid.deformation_gradient, float)
        green = 0.5 * (np.einsum("tki,tkj->tij", F, F) - np.eye(3))
        b = self.balance
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": STEADY,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian",
               "mesh_route": self.meshed.route,
               "solid_regions": list(self.meshed.solid_regions),
               "region_materials": dict(self.meshed.region_materials),
               "model": model_words(p),
               "mesh": {"fluid_tetrahedra": int(np.sum(regions == 0)), "solid_tetrahedra": int(np.sum(regions == 1)),
                        "interface_faces": int(self.meshed.interface_faces),
                        "split_corner_tetrahedra": int(self.meshed.split),
                        "thin_solid_regions": list(self.meshed.thin),
                        "thin_cell_ratio": float(self.meshed.thin_ratio)},
               "boundary_faces_used": self.meshed.faces_used,
               "corner_points_taken_from": self.corner_points_taken_from,
               "other_fluid_boundaries": "stress free",
               "engine_options": self.engine_options(),
               "displacement_probes": {n: {"unit": "m", "values": [float(c) for c in v]}
                                       for n, v in self.probes.items()},
               "force_boundaries": {n: ({"unit": "N", "values": [float(c) for c in v]} if v is not None else None)
                                    for n, v in self.forces.items()},
               "interface_balance": {"F1": b["F1"], "F2_free": b["F2_free"], "F2_reaction": b["F2_reaction"],
                                     "F3": b["F3"], "F4": b["F4"]},
               "coupling_iterations": [int(len(h)) for h in s.load_step_histories],
               "load_step_histories": [[float(c) for c in h] for h in s.load_step_histories],
               "coupling_last_change": float(s.coupling_history[-1]),
               "viscous_dissipation": vo(float(s.flow.viscous_dissipation), "viscous_dissipation"),
               "pressure_range": {"unit": "Pa", "values": [float(np.min(s.flow.pressure)),
                                                           float(np.max(s.flow.pressure))]},
               "smallest_volume_ratio": float(s.smallest_volume_ratio),
               "largest_displacement": vo(float(np.max(np.linalg.norm(disp, axis=1))), "displacement"),
               "largest_green_lagrange_strain": float(np.max(np.abs(green))),
               "strain_energy": vo(float(s.solid.strain_energy), "strain_energy"),
               "interface_force": {"unit": "N", "values": [float(c) for c in
                                                           np.asarray(s.fluid_interface_force).sum(axis=0)]},
               "stability": "not checked",
               "estimate": {**{k: v for k, v in self.estimate.items()},
                            "measured_seconds": float(self.timings["solve"]),
                            "measured_peak_rss_gib": self.peak_rss_gib}}
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write ``summary.json``, ``model.json``, ``log.txt`` and ``fields.npz``. The folder may hold this run's own
        ``progress/`` folder, which is removed once the result is written."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{STEADY} output already contains result paths: {', '.join(existing)}; "
                                  "choose a fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(RESULT_FORMAT),
                                field_layout=np.array(FIELD_LAYOUT),
                                metadata_json=results_common.metadata_json(summary))
        if self.progress is not None:
            folder = Path(self.progress.folder)
            status = folder / "status.json"
            mine = status.exists() and json.loads(status.read_text(encoding="utf-8")).get("run_id") == \
                self.progress.run_id
            if mine and folder.resolve().parent == outdir.resolve():
                shutil.rmtree(folder)
        return outdir


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = _entry(doc)
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {STEADY}, steady fluid–structure interaction ({model_words(p)} solid; Navier–Stokes "
             "on a moving fluid mesh), 3D",
             f"  solid regions {', '.join(p['solid_regions'])}; every other region is fluid",
             "  prescribed velocity on " + (", ".join(p.get("prescribed_velocity") or {}) or "none")
             + "; traction on " + (", ".join(p.get("traction") or {}) or "none") + "; prescribed displacement "
             "on " + (", ".join(p.get("prescribed_displacement") or {}) or "none") + "; symmetry on "
             + (", ".join(p.get("symmetry") or []) or "none") + "; other fluid boundaries stress free",
             f"  element_size {common.shown(doc, 'mesh.element_size')}"]
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name="fsi3d", types=frozenset(TYPES), precedence=104,
    validate=validate, run=run, summary=summary_text, result_types=(Fsi3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of the fluid–structure kinds; use run(document)", slots=fsi3d_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True, accepts_on_event=True))
