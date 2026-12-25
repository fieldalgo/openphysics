# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Nonlinear 3D solid mechanics on a ``3d`` component (format 0.3): the kind ``mechanics_nonlinear3d``.

``mechanics.plasticity3d`` follows a small-strain J2 (von Mises) elastoplastic body along a path of load factors,
solved by ``galerkin.plasticity3d.solve_j2_plasticity_3d``.

``mechanics.hyperelasticity3d`` solves the static large deformation of a compressible Neo-Hookean body under dead
loads, in load steps, by ``galerkin.hyperelasticity3d.solve_neo_hookean_3d``. Its ``model`` key ({"type":
"neo_hookean" | "mooney_rivlin" | "ogden", ...}) chooses the law instead, solved by ``solve_hyperelastic_3d``.

``mechanics.contact3d`` solves frictionless small-strain contact between the separate bodies of the mesh, or between
a body and a rigid plane or sphere, by ``galerkin.contact3d.solve_frictionless_contact_3d`` (P1). With a
``friction_coefficient`` (on the physics entry, or on a pair) it solves Coulomb frictional contact along
``load_factors`` by ``galerkin.contact3d.solve_frictional_contact_3d``.

Geometry, mesh routes, boundary names, supports and the load rules are those of ``mechanics.elasticity3d``
(``simcase.mechanics3d``), whose helpers this module calls. The types here add ``prescribed_displacement``
({boundary: {"x"?, "y"?, "z"?: length}}), a nonzero displacement of the components it names at every node of the
boundary's faces (every ten-node dof at element_order 2), multiplied by the load factor like every load.
"""

from __future__ import annotations

import copy
import inspect
import time
import warnings
from types import SimpleNamespace

import numpy as np

from physmat.kernels import told_apart

from . import _stiff_cells, mechanics3d as m3, plastic_models, thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

KIND_NAME = "mechanics_nonlinear3d"
PLASTIC = "mechanics.plasticity3d"
RESULT_FORMAT_PLASTIC = "mechanics.plasticity3d-result-v1"
FIELD_LAYOUT_PLASTIC = "plasticity3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_PLASTIC_P2 = "plasticity3d-p2-node-tet-regions-v1"
#: a document with another model than J2, or with load_cases
RESULT_FORMAT_PLASTIC_MODELS = "mechanics.plasticity3d-models-result-v1"
HYPER = "mechanics.hyperelasticity3d"
RESULT_FORMAT_HYPER = "mechanics.hyperelasticity3d-result-v1"
FIELD_LAYOUT_HYPER = "hyperelasticity3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_HYPER_P2 = "hyperelasticity3d-p2-node-tet-regions-v1"
CONTACT = "mechanics.contact3d"
RESULT_FORMAT_CONTACT = "mechanics.contact3d-result-v1"
FIELD_LAYOUT_CONTACT = "contact3d-p1-node-tet-regions-v1"
RESULT_FORMAT_FRICTION = "mechanics.contact3d-friction-result-v1"
FIELD_LAYOUT_FRICTION = "contact3d-friction-p1-node-tet-regions-v1"
RESULT_FORMAT_PATH = "mechanics.contact3d-path-result-v1"
FIELD_LAYOUT_PATH = "contact3d-path-p1-node-tet-regions-v1"
RESULT_FORMAT_PATH_FRICTION = "mechanics.contact3d-path-friction-result-v1"
FIELD_LAYOUT_PATH_FRICTION = "contact3d-path-friction-p1-node-tet-regions-v1"
#: sliding: small (the surfaces paired once, in the reference configuration) or large (paired again in every row)
SLIDINGS = ("small", "large")
#: with large sliding a rigid surface reaches this many element sizes past where the slave can be over the path
RIGID_MARGIN = 2.0
#: a body of a large-sliding run turned beyond the engine's rotation limits
ROTATION_WARNING = "W-CONTACT-ROTATION"
#: a slave node beside its rigid surface, behind the surface's continuation, at some row (after the solve)
EDGE_WARNING = "W-CONTACT-SURFACE-EDGE"
#: the border of a rigid surface's footprint counts as inside within this fraction of its size (barycentric for a cap)
EDGE_TOLERANCE = 1e-9
#: the cost bound of a large-sliding run (amendment 2): rows x (U^1.5 / 1e6 + F / 1e4), U the displacement unknowns,
#: F the rigid facets of every pair, about the seconds of one Newton iteration of every row at one thread (measured:
#: 1.25e-6 U^1.5 s on a plane, 1e-4 s more per cap facet, 3 to 5 iterations a row, friction 1.6 times)
MAXIMUM_PATH_WORK = 250.0
#: and rows x U, the size of a result that keeps every field at every row (166 bytes per unknown and row saved)
MAXIMUM_PATH_SIZE = 2_500_000
#: and the facets of every master on their own (measured up to 37,472; the review of amendment 2)
MAXIMUM_PATH_FACETS = 100_000
#: the body-pair term of the work: the faces of both sides of a body pair / (2 BODY_PAIR_FACES) per row (measured on two
#: blocks of equal meshes 5.9 to 8.4 ms per slave face and Newton iteration beyond the U^1.5 term; a coarse slave on a
#: master four times finer cost 0.74 s against the 2.8 s this term gives)
BODY_PAIR_FACES = 120.0
#: the most contact pairs one document gives
MAXIMUM_CONTACT_PAIRS = 16
#: displacement unknowns of a contact document: the engine factors the free stiffness of every body once and keeps a
#: dense Schur column per active multiplier (about 1.8 GB at 45,000 free unknowns, its page)
MAXIMUM_CONTACT_UNKNOWNS = 50_000
#: the grid spacing of a rigid sphere's cap, as a fraction of mesh.element_size
SPHERE_SPACING = 0.25
#: the cap keeps grid cells within R sin(60 degrees) of the sphere's axis
SPHERE_CAP_SINE = np.sin(np.radians(60.0))
#: an initial penetration larger than this fraction of the slave's extent is refused
PENETRATION_TOLERANCE = 1e-9
#: the engine's default number of equal load steps, taken when a document gives neither key
DEFAULT_LOAD_STEPS = 10
#: the hyperelastic laws of the model key and the keys each takes
MODEL_TYPES = {"neo_hookean": (), "mooney_rivlin": ("c01_fraction",), "ogden": ("terms",)}
#: the fewest and the most terms of an Ogden model (galerkin's Ogden)
OGDEN_TERMS = (1, 6)
ELASTIC_KEYS = ("youngs_modulus", "poisson_ratio")
HARDENING_KEYS = ("isotropic_hardening_modulus", "kinematic_hardening_modulus")
PLASTIC_KEYS = ELASTIC_KEYS + ("yield_stress",)
COMPONENTS = m3.COMPONENTS
#: the most load factors one document asks (the converged path can hold more: halved increments)
MAXIMUM_LOAD_FACTORS = 200
#: the same for another plastic model or load cases: a cycle of ratcheting takes 100 and more
MAXIMUM_MODEL_FACTORS = 2000
#: the floats the per-factor arrays may hold before the solve: K (6 N + T), about 400 MB at 8 bytes each
MAXIMUM_HISTORY_VALUES = 50_000_000
_T = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"]
REACTION_SIGN = ("reaction_force: force a support or a prescribed displacement exerts on the body, positive along "
                 "each axis; a (node, component) that two names hold is split between them by the consistent "
                 "boundary traction")
_HEAT_KEYS = ("stress_free_temperature", "prescribed_temperature", "inward_heat_flux", "convection",
              "heat_source_density", "linear_expansion_coefficient")
PLASTIC_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "load_factor": ("load_factor", "load_steps", None, None),
    # at every converged load factor (the last row is the end of the path)
    "displacement": ("displacement", "load_steps_nodes", "load_factor", ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "load_steps_nodes", "load_factor", ["x", "y", "z"]),
    "equivalent_plastic_strain": ("equivalent_plastic_strain", "load_steps_tetrahedra", "load_factor", None),
    # at the end of the path
    "strain": ("strain", "tetrahedra", None, [f"strain_{c}" for c in _T]),
    "stress": ("stress", "tetrahedra", None, [f"stress_{c}" for c in _T]),
    "plastic_strain": ("plastic_strain", "tetrahedra", None, [f"plastic_strain_{c}" for c in _T]),
    "back_stress": ("back_stress", "tetrahedra", None, [f"back_stress_{c}" for c in _T]),
    "von_mises_stress": ("von_mises_stress", "tetrahedra", None, None),
    "residual_force": ("residual_force", "nodes", None, ["x", "y", "z"]),
    # the load at load factor 1
    "applied_force": ("applied_force", "nodes", None, ["x", "y", "z"]),
    "prescribed_node_ids": (None, "prescribed_dofs", None, None),
    "prescribed_components": (None, "prescribed_dofs", None, None),
}


#: what a ``PlasticModel3DRunResult`` saves: the arrays above, and
PLASTIC_MODEL_FIELDS = {
    **PLASTIC_FIELDS,
    "cohesion": ("cohesion", "tetrahedra", None, None),
    "apex_points": (None, "tetrahedra", None, None),
}
#: the Chaboche model keeps every back stress
BACK_STRESSES = {"back_stress": ("back_stress", "tetrahedra_back_stresses", None, [f"back_stress_{c}" for c in _T])}
#: and, along load cases, on the steps of the path instead of one load factor
PLASTIC_CASE_FIELDS = {
    **{key: (*spec[:2], "load_step" if spec[2] == "load_factor" else spec[2], spec[3])
       for key, spec in PLASTIC_MODEL_FIELDS.items()},
    "load_step": (None, "load_steps", None, None),
    "load_factor": ("load_factor", "load_steps_load_cases", "load_step", None),
    "applied_force": ("applied_force", "load_cases_nodes", None, ["x", "y", "z"]),
}


HYPER_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "load_factor": ("load_factor", "load_steps", None, None),
    # at every converged load factor (the last row is load factor 1)
    "displacement": ("displacement", "load_steps_nodes", "load_factor", ["x", "y", "z"]),
    "strain_energy": ("strain_energy", "load_steps", "load_factor", None),
    # at load factor 1
    "deformation_gradient": ("deformation_gradient", "tetrahedra", None, [f"deformation_gradient_{c}" for c in _T]),
    "volume_ratio": ("volume_ratio", "tetrahedra", None, None),
    "stress": ("stress", "tetrahedra", None, [f"stress_{c}" for c in _T]),
    "first_piola_kirchhoff_stress": ("first_piola_kirchhoff_stress", "tetrahedra", None,
                                     [f"first_piola_kirchhoff_stress_{c}" for c in _T]),
    "second_piola_kirchhoff_stress": ("second_piola_kirchhoff_stress", "tetrahedra", None,
                                      [f"second_piola_kirchhoff_stress_{c}" for c in _T]),
    "von_mises_stress": ("von_mises_stress", "tetrahedra", None, None),
    "strain_energy_density": ("strain_energy_density", "tetrahedra", None, None),
    "applied_force": ("applied_force", "nodes", None, ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "nodes", None, ["x", "y", "z"]),
    "residual_force": ("residual_force", "nodes", None, ["x", "y", "z"]),
    "prescribed_node_ids": (None, "prescribed_dofs", None, None),
    "prescribed_components": (None, "prescribed_dofs", None, None),
}


CONTACT_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "displacement": ("displacement", "nodes", None, ["x", "y", "z"]),
    "strain": ("strain", "tetrahedra", None, [f"strain_{c}" for c in _T]),
    "stress": ("stress", "tetrahedra", None, [f"stress_{c}" for c in _T]),
    "von_mises_stress": ("von_mises_stress", "tetrahedra", None, None),
    "applied_force": ("applied_force", "nodes", None, ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "nodes", None, ["x", "y", "z"]),
    "contact_force": ("contact_force", "nodes", None, ["x", "y", "z"]),
    # at the slave multiplier nodes of every pair, pair after pair
    "contact_node_ids": (None, "contact_nodes", None, None),
    "contact_pair_index": (None, "contact_nodes", None, None),
    "contact_active": (None, "contact_nodes", None, None),
    "contact_pressure": ("contact_pressure", "contact_nodes", None, None),
    "gap": ("gap", "contact_nodes", None, None),
    "prescribed_node_ids": (None, "prescribed_dofs", None, None),
    "prescribed_components": (None, "prescribed_dofs", None, None),
}


FRICTION_FIELDS = {
    **{k: v for k, v in CONTACT_FIELDS.items() if k not in ("displacement", "reaction_force")},
    "load_factor": ("load_factor", "load_steps", None, None),
    # at every load factor (the last row is the end of the path); the other fields at the end of the path
    "displacement": ("displacement", "load_steps_nodes", "load_factor", ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "load_steps_nodes", "load_factor", ["x", "y", "z"]),
    "contact_state": (None, "contact_nodes", None, None),
    "contact_normal": (None, "contact_nodes", None, ["x", "y", "z"]),
    "tangential_traction": ("contact_pressure", "contact_nodes", None, ["x", "y", "z"]),
    "slip": ("gap", "contact_nodes", None, ["x", "y", "z"]),
}


def _path_fields(friction):
    """The fields of a large-sliding path result: every row of the path gives every field (the time axis
    ``load_factor``); the contact fields lie at every slave node of every pair, pair after pair, with
    ``contact_paired`` marking the nodes the row pairs with the master."""
    t = "load_factor"
    spec = {
        "load_factor": ("load_factor", "load_steps", None, None),
        "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
        "tetrahedra": (None, "tetrahedron_connectivity", None, None),
        "tetrahedron_regions": (None, "tetrahedra", None, None),
        "translation": ("translation", "load_steps_contact_pairs", t, ["x", "y", "z"]),
        "displacement": ("displacement", "load_steps_nodes", t, ["x", "y", "z"]),
        "strain": ("strain", "load_steps_tetrahedra", t, [f"strain_{c}" for c in _T]),
        "stress": ("stress", "load_steps_tetrahedra", t, [f"stress_{c}" for c in _T]),
        "von_mises_stress": ("von_mises_stress", "load_steps_tetrahedra", t, None),
        "applied_force": ("applied_force", "load_steps_nodes", t, ["x", "y", "z"]),
        "reaction_force": ("reaction_force", "load_steps_nodes", t, ["x", "y", "z"]),
        "contact_force": ("contact_force", "load_steps_nodes", t, ["x", "y", "z"]),
        "contact_node_ids": (None, "contact_nodes", None, None),
        "contact_pair_index": (None, "contact_nodes", None, None),
        "contact_paired": (None, "contact_nodes", t, None),
        "contact_active": (None, "contact_nodes", t, None),
        "contact_pressure": ("contact_pressure", "contact_nodes", t, None),
        "gap": ("gap", "contact_nodes", t, None),
    }
    if friction:
        spec.update({
            "contact_state": (None, "contact_nodes", t, None),
            "contact_normal": (None, "contact_nodes", t, ["x", "y", "z"]),
            "tangential_traction": ("contact_pressure", "contact_nodes", t, ["x", "y", "z"]),
            "slip_increment": ("gap", "contact_nodes", t, ["x", "y", "z"]),
            "slip": ("gap", "contact_nodes", t, ["x", "y", "z"]),
        })
    spec.update({"prescribed_node_ids": (None, "prescribed_dofs", None, None),
                 "prescribed_components": (None, "prescribed_dofs", None, None)})
    return spec


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _type(doc):
    return next(iter(doc.si["physics"].values())).get("type") if doc.si is not None else None


# ----------------------------------------------------------------------------- slots

def _rows(kind, extra, refused_extra=()):
    """The physics rows of ``kind``: the shared keys, ``extra`` rows (built with the same helpers) and the
    shared refusals plus ``refused_extra`` ({key: message})."""
    p = "physics.*{" + kind + "}"

    def q(key, quantity, forms=("QS", "AV"), slot_kind="quantity", **more):
        return {"pattern": f"{p}.{key}", "kind": slot_kind, "quantity": quantity, "forms": list(forms), **more}

    def obj(key, **more):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"], **more}

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [kind], "required": True},
           obj("supports"), {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
           obj("prescribed_displacement"),
           q("prescribed_displacement.*", "prescribed_displacement", ("CO",), components=list(COMPONENTS)),
           obj("traction"), q("traction.*", "traction", ("SL", "TA")),
           q("body_force_density", "body_force_density", ("SL", "TA"), default=None,
             default_reason="absent: no body force (no value is assumed)")]
    out += extra(p, q, obj, refused)
    shared = {"gravitational_acceleration": "gravity needs mass_density, which this kind does not read; give the "
                                            "weight as body_force_density (such as [\"0 N/m^3\", \"0 N/m^3\", "
                                            "\"-77000 N/m^3\"])",
              "force": "point loads are not supported; give a traction on a boundary",
              "plane": f"{kind} solves the 3d body; plane is a 2D key"}
    out += [refused(key, message) for key, message in {**shared, **dict(refused_extra)}.items()]
    out.append(refused("absolute_pressure", "an absolute pressure is not a load; give the gauge_pressure (the "
                       "pressure above the surroundings)", "E-ABSOLUTE-AS-LOAD"))
    out += [refused(key, f"{kind} has no heat; it is isothermal") for key in _HEAT_KEYS]
    return out


def _slots_plastic():
    def extra(p, q, obj, refused):
        return [obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
                q("load_factors", "load_path_factor", ("SL", "TA")),
                {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS)},
                *plastic_models.slots(p, q, obj)]
    keys = PLASTIC_KEYS + HARDENING_KEYS + ("back_stresses",) + plastic_models.MATERIAL_KEYS
    return _rows(PLASTIC, extra, {key: f"{PLASTIC} takes it from materials.<m>" for key in keys}
                 | {"curved_faces": f"{PLASTIC} solves on the straight-sided mesh; curved faces are not taken"})


def _slots_hyper():
    def extra(p, q, obj, refused):
        return [q("load_steps", "load_step_count", ("BC",), default=None,
                  default_reason=f"absent with no load_factors: {DEFAULT_LOAD_STEPS} equal load steps"),
                q("load_factors", "load_path_factor", ("SL", "TA")),
                {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS)},
                obj("model"),
                {"pattern": f"{p}.model.type", "kind": "enum", "values": list(MODEL_TYPES), "required": True},
                q("model.c01_fraction", "c01_fraction", ("BD", "AV")),
                {"pattern": f"{p}.model.terms", "kind": "structural", "forms": ["LIST"]},
                {"pattern": f"{p}.model.terms[]", "kind": "structural", "forms": ["OBJECT"]},
                q("model.terms[].weight", "ogden_relative_weight", ("BD", "AV"), required=True),
                q("model.terms[].exponent", "ogden_exponent", ("BD", "AV"), required=True)]
    return _rows(HYPER, extra, {key: f"{HYPER} takes it from materials.<m>" for key in ELASTIC_KEYS}
                 | {"gauge_pressure": f"a pressure follows the deforming face, which {HYPER} does not model; give a "
                                      "nominal traction (Pa of reference area)",
                    "yield_stress": f"{HYPER} is elastic; plasticity is mechanics.plasticity3d"})


def _slots_contact():
    def extra(p, q, obj, refused):
        c = "contact.*"
        rigid = []
        for shape, keys in (("rigid_plane", (("point", "position", True), ("normal", "normal_direction", True))),
                            ("rigid_sphere", (("center", "position", True), ("radius", "length", True)))):
            rigid.append(obj(f"{c}.{shape}"))
            for key, quantity, required in keys:
                forms = ("QS", "AV") if key == "radius" else ("SL",)
                rigid.append(q(f"{c}.{shape}.{key}", quantity, forms, **({"required": True} if required else {})))
            rigid.append(q(f"{c}.{shape}.displacement", "displacement", ("SL",), default=None,
                           default_reason="absent: the rigid surface does not move"))
        return [obj("gauge_pressure"), q("gauge_pressure.*", "gauge_pressure"),
                obj("contact", required=True), obj(c),
                {"pattern": f"{p}.{c}.slave", "kind": "string", "required": True},
                {"pattern": f"{p}.{c}.master", "kind": "string"},
                q("friction_coefficient", "friction_coefficient", ("BD", "AV")),
                q(f"{c}.friction_coefficient", "friction_coefficient", ("BD", "AV")),
                # absent is small sliding; no default is recorded, so that a document without the key keeps its
                # summary byte for byte
                {"pattern": f"{p}.sliding", "kind": "enum", "values": list(SLIDINGS)},
                q("load_factors", "load_path_factor", ("SL", "TA")),
                obj("load_path"), q("load_path.load_factor", "load_path_factor", ("SL", "TA")),
                obj("load_path.translation"),
                {"pattern": f"{p}.load_path.translation.*", "kind": "structural", "forms": ["LIST"]},
                q("load_path.translation.*[]", "displacement", ("SL",)),
                obj("load_path.prescribed_displacement"),
                {"pattern": f"{p}.load_path.prescribed_displacement.*", "kind": "structural", "forms": ["LIST"]},
                q("load_path.prescribed_displacement.*[]", "displacement", ("SL",))] + rigid
    return _rows(CONTACT, extra, {key: f"{CONTACT} takes it from materials.<m>" for key in ELASTIC_KEYS}
                 | {"element_order": f"{CONTACT} solves on linear tetrahedra; element_order 2 is not taken",
                    "load_steps": f"{CONTACT} takes no load path as load_steps; with friction, give load_factors",
                    "yield_stress": f"{CONTACT} is linear elastic; plasticity is mechanics.plasticity3d"})


def _overrides(reads):
    results = {"save_fields": True, "plots": False}
    return [{"pattern": "materials.*", "kind": "override", "library": "none", "reads": reads},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of mechanics documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of mechanics documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one load path"}]


def _slots():
    return tuple(_slots_plastic() + _slots_hyper() + _slots_contact() + _slots_finite()
                 + _overrides({PLASTIC: list(PLASTIC_KEYS + HARDENING_KEYS + ("back_stresses",) + plastic_models.MATERIAL_KEYS), HYPER: list(ELASTIC_KEYS),
                               CONTACT: list(ELASTIC_KEYS), FINITE: list(FINITE_KEYS)}))


def _refuse_03(tree):
    """A document of this kind has a version 1 block with one ``3d`` component."""
    physics = tree.get("physics") if isinstance(tree, dict) else None
    entry = next(iter(physics.values()), None) if isinstance(physics, dict) and physics else None
    kind = (entry.get("type") if isinstance(entry, dict) and entry.get("type") in (PLASTIC, HYPER, CONTACT, FINITE)
            else PLASTIC)
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{kind} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{kind} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- validation

def _check_boundaries(p, path, plan, comp, boundary_keys) -> None:
    """The rules of the boundary names and vectors of one entry's supports and loads."""
    for boundary in p.get("prescribed_displacement") or {}:
        where = f"{path}.prescribed_displacement.{boundary}"
        if not p["prescribed_displacement"][boundary]:
            _refuse(f"{where}: give at least one of x, y and z", where, "E-KEY-MISSING")
        if boundary in (p.get("supports") or {}):
            _refuse(f"{where}: {boundary!r} also has a support; give that boundary one entry", where)
    for key, need in boundary_keys:
        for boundary in p.get(key) or {}:
            m3._check_name(plan, comp, boundary, f"{path}.{key}.{boundary}", need)
    traction = p.get("traction") or {}
    for boundary, vector in traction.items():
        m3._vector3(vector, f"{path}.traction.{boundary}", "traction")
    for boundary in p.get("gauge_pressure") or {}:
        if boundary in traction:
            _refuse(f"{path}.gauge_pressure.{boundary}: {boundary!r} also has a traction; give that boundary one "
                    "entry", f"{path}.gauge_pressure.{boundary}")
    if p.get("body_force_density") is not None:
        m3._vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")


def _validate_common(doc, kind, material_keys, boundary_keys, entry=None):
    """The checks every type of this kind makes before meshing; returns ``(name, entry, path, plan, comp)``. ``entry``:
    what to read the boundary names from instead of the document's physics entry."""
    if doc.si is None:
        _refuse(f"{kind} reads format 0.3 documents only (\"openphysics\": \"0.3\")", "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    path = f"physics.{name}"
    p = p if entry is None else entry
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {kind} (for example "0.5 mm")', "mesh.element_size",
                "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc)
    comp = doc.component
    m3.check_materials(doc, plan, tuple(k for k in material_keys if k in m3._PROPERTY_WORDS), kind)
    materials = doc.si["materials"]
    for region, mname in plan.regions.items():
        for key in material_keys:
            if key not in m3._PROPERTY_WORDS and key not in materials[mname]:
                where = f"materials.{mname}.{key}"
                _refuse(f"{where}: {mname} gives no {_WORDS[key]}; {kind} needs {key} for every material", where,
                        "E-PROPERTY-MISSING")
    if not p.get("supports") and not p.get("prescribed_displacement"):
        _refuse(f"{path}.supports: give at least one support or prescribed_displacement, such as "
                "{\"z0\": \"fixed\"}", f"{path}.supports", "E-KEY-MISSING")
    if entry is None:
        _check_boundaries(p, path, plan, comp, boundary_keys)
    named = [k for key, _need in boundary_keys for k in p.get(key) or {}]
    m3.support_notes(doc, plan, comp, named, path)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; plots=true is not supported", "results.plots")
    return name, p, path, plan, comp


#: the words a missing material property of this kind is named by (the others are mechanics3d's)
_WORDS = {"yield_stress": "yield stress", **plastic_models.WORDS}

_PLASTIC_BOUNDARY_KEYS = (("supports", "A support"), ("prescribed_displacement", "A prescribed displacement"),
                          ("traction", "A load"), ("gauge_pressure", "Pressure"))


def hardening_defaults(doc, mesh=None) -> dict:
    """{material: [the hardening moduli it does not give, taken as 0]} over the used materials, in order."""
    materials = doc.si["materials"]
    p = next(iter(doc.si["physics"].values()))
    keys = plastic_models.material_keys(p)[1] if p.get("type") == PLASTIC else HARDENING_KEYS
    used = dict.fromkeys(t3._region_materials(doc, mesh).values()) if mesh is not None else materials
    return {m: [key for key in keys if key not in materials[m]] for m in used
            if any(key not in materials[m] for key in keys)}


def _general_plastic(p) -> bool:
    """Whether the entry asks for more than one J2 path: another ``model``, or ``load_cases``."""
    return plastic_models.model(p) != "j2" or p.get("load_cases") is not None


def validate_plasticity3d(doc) -> None:
    p = next(iter(doc.si["physics"].values())) if doc.si is not None and doc.si.get("physics") else {}
    cases = p.get("load_cases")
    required, _ = plastic_models.material_keys(p)
    if cases is None:
        name, p, path, plan, _comp = _validate_common(doc, PLASTIC, ELASTIC_KEYS + required, _PLASTIC_BOUNDARY_KEYS)
        where = f"{path}.load_factors"
        if p.get("load_factors") is None:
            _refuse(f"{path} needs load_factors", where, "E-KEY-MISSING")
        factors = load_factors(p)
        if not factors:
            _refuse(f"{where}: give at least one load factor", where, "E-DOMAIN")
        most = MAXIMUM_LOAD_FACTORS if plastic_models.model(p) == "j2" else MAXIMUM_MODEL_FACTORS
        if len(factors) > most:
            _refuse(f"{where}: at most {most} load factors", where, "E-DOMAIN")
        if not all(np.isfinite(factors)):
            _refuse(f"{where}: every load factor must be finite", where, "E-DOMAIN")
    else:
        path = f"physics.{next(iter(doc.si['physics']))}"
        plastic_models.check_cases(p, path, MAXIMUM_MODEL_FACTORS)
        *_, plan, _comp = _validate_common(doc, PLASTIC, ELASTIC_KEYS + required, _PLASTIC_BOUNDARY_KEYS,
                                           plastic_models.common_entry(p))
        for case in cases:
            plastic_models.in_case(path, case, lambda: _check_boundaries(
                plastic_models.case_entry(p, case), path, plan, doc.component, _PLASTIC_BOUNDARY_KEYS))
    plastic_models.check_material_keys(doc, plan, p)
    plastic_models.check_model(doc, plan, p, path)
    if plastic_models.model(p) != "j2":
        return
    materials = doc.si["materials"]
    for mname in dict.fromkeys(plan.regions.values()):
        spec = materials[mname]
        if not float(spec["yield_stress"]) > 0:
            _refuse(f"materials.{mname}.yield_stress: must be positive", f"materials.{mname}.yield_stress",
                    "E-DOMAIN")
        for key in HARDENING_KEYS:
            if key in spec and not float(spec[key]) >= 0:
                _refuse(f"materials.{mname}.{key}: must not be negative", f"materials.{mname}.{key}", "E-DOMAIN")


_HYPER_BOUNDARY_KEYS = (("supports", "A support"), ("prescribed_displacement", "A prescribed displacement"),
                        ("traction", "A load"))


def validate_hyperelasticity3d(doc) -> None:
    name, p, path, plan, _comp = _validate_common(doc, HYPER, ELASTIC_KEYS, _HYPER_BOUNDARY_KEYS)
    if p.get("model") is not None:
        _validate_model(doc, plan, path, p["model"])
    if p.get("load_steps") is not None and p.get("load_factors") is not None:
        _refuse(f"{path}.load_factors: give load_steps or load_factors, not both", f"{path}.load_factors")
    if p.get("load_factors") is not None:
        factors = load_factors(p)
        where = f"{path}.load_factors"
        if not factors or len(factors) > MAXIMUM_LOAD_FACTORS:
            _refuse(f"{where}: give 1 to {MAXIMUM_LOAD_FACTORS} load factors", where, "E-DOMAIN")
        if not (all(np.isfinite(factors)) and factors[0] > 0 and all(b > a for a, b in zip(factors, factors[1:]))
                and factors[-1] == 1.0):
            _refuse(f"{where}: the load factors must increase from above 0 and end at 1", where, "E-DOMAIN")
    elif p.get("load_steps") is not None:
        steps = int(p["load_steps"])
        where = f"{path}.load_steps"
        if not 1 <= steps <= MAXIMUM_LOAD_FACTORS:
            _refuse(f"{where}: give 1 to {MAXIMUM_LOAD_FACTORS} load steps", where, "E-DOMAIN")


def _validate_model(doc, plan, path, model):
    """The checks of a ``model`` before meshing: the keys of its type, the Mooney-Rivlin Poisson-ratio bound of every
    material the mesh uses and the Ogden term rules (galerkin's ``MooneyRivlin`` and ``Ogden`` make the same)."""
    where = f"{path}.model"
    kind = model["type"]
    for key in model:
        if key != "type" and key not in MODEL_TYPES[kind]:
            owner = next(t for t, keys in MODEL_TYPES.items() if key in keys)
            _refuse(f"{where}.{key}: {key} belongs to the {owner} model; the {kind} model does not take it",
                    f"{where}.{key}")
    for key in MODEL_TYPES[kind]:
        if model.get(key) is None:
            _refuse(f"{where}.{key}: a {kind} model needs {key}", f"{where}.{key}", "E-KEY-MISSING")
    if kind == "mooney_rivlin":
        r = float(model["c01_fraction"])
        if not 0 <= r <= 1:
            _refuse(f"{where}.c01_fraction: must lie in [0, 1]", f"{where}.c01_fraction", "E-DOMAIN")
        materials = doc.si["materials"]
        for mname in dict.fromkeys(plan.regions.values()):
            nu = float(materials[mname]["poisson_ratio"])
            e = float(materials[mname]["youngs_modulus"])
            mu, lam = e / (2 * (1 + nu)), e * nu / ((1 + nu) * (1 - 2 * nu))
            if r > 0 and lam - 2 * r * mu < 0:
                told = told_apart(nu, r / (1 + 2 * r))
                _refuse(f"{where}.c01_fraction: a Mooney-Rivlin model with c01_fraction {r:g} needs a Poisson ratio of "
                        f"at least {told[1]} (lambda - 4 C01 >= 0); {mname} has {told[0]}",
                        f"{where}.c01_fraction", "E-DOMAIN")
    elif kind == "ogden":
        terms = model["terms"]
        if not OGDEN_TERMS[0] <= len(terms) <= OGDEN_TERMS[1]:
            _refuse(f"{where}.terms: an Ogden model takes {OGDEN_TERMS[0]} to {OGDEN_TERMS[1]} terms, not "
                    f"{len(terms)}", f"{where}.terms", "E-DOMAIN")
        for k, term in enumerate(terms):
            m, a = float(term["weight"]), float(term["exponent"])
            if not (np.isfinite(m) and np.isfinite(a) and a != 0 and m * a > 0):
                _refuse(f"{where}.terms[{k}]: each Ogden term needs a nonzero exponent and weight × exponent > 0 "
                        f"(here {m:g} and {a:g})", f"{where}.terms[{k}]", "E-DOMAIN")


def hyperelastic_model(p):
    """galerkin's model of a ``mechanics.hyperelasticity3d`` physics entry: ``None`` for Neo-Hookean (absent or
    ``neo_hookean``), ``MooneyRivlin`` or ``Ogden`` (terms in document order, as (weight, exponent))."""
    from galerkin.hyperelasticity3d import MooneyRivlin, Ogden
    model = p.get("model")
    kind = None if model is None else model["type"]
    if kind == "mooney_rivlin":
        return MooneyRivlin(c01_fraction=float(model["c01_fraction"]))
    if kind == "ogden":
        return Ogden(tuple((float(t["weight"]), float(t["exponent"])) for t in model["terms"]))
    return None


_MODEL_WORDS = {"neo_hookean": "Neo-Hookean", "mooney_rivlin": "Mooney-Rivlin", "ogden": "Ogden"}


def model_words(p) -> str:
    """The law of a ``mechanics.hyperelasticity3d`` entry in words, for the summary line."""
    model = p.get("model")
    if model is None or model["type"] == "neo_hookean":
        return "Neo-Hookean"
    if model["type"] == "mooney_rivlin":
        return f"Mooney-Rivlin (c01_fraction {float(model['c01_fraction']):.12g})"
    terms = ", ".join(f"({float(t['weight']):.12g}, {float(t['exponent']):.12g})" for t in model["terms"])
    return f"Ogden (weight, exponent: {terms})"


_CONTACT_BOUNDARY_KEYS = _PLASTIC_BOUNDARY_KEYS
_MASTERS = ("master", "rigid_plane", "rigid_sphere")


def validate_contact3d(doc) -> None:
    name, p, path, plan, comp = _validate_common(doc, CONTACT, ELASTIC_KEYS, _CONTACT_BOUNDARY_KEYS)
    pairs = p.get("contact") or {}
    if not pairs:
        _refuse(f"{path}.contact: give at least one contact pair", f"{path}.contact", "E-KEY-MISSING")
    if len(pairs) > MAXIMUM_CONTACT_PAIRS:
        _refuse(f"{path}.contact: at most {MAXIMUM_CONTACT_PAIRS} contact pairs", f"{path}.contact", "E-DOMAIN")
    for pair, entry in pairs.items():
        where = f"{path}.contact.{pair}"
        masters = [k for k in _MASTERS if entry.get(k) is not None]
        if len(masters) != 1:
            _refuse(f"{where}: give exactly one of master (a boundary of another body), rigid_plane and rigid_sphere",
                    where, "E-KEY-MISSING" if not masters else "E-CONTRACT")
        m3._check_name(plan, comp, entry["slave"], f"{where}.slave", "Contact")
        if masters == ["master"]:
            m3._check_name(plan, comp, entry["master"], f"{where}.master", "Contact")
            if entry["master"] == entry["slave"]:
                _refuse(f"{where}.master: the master is the slave; self contact is not supported", f"{where}.master")
        elif masters == ["rigid_plane"]:
            m3._vector3(entry["rigid_plane"]["point"], f"{where}.rigid_plane.point", "point")
            normal = m3._vector3(entry["rigid_plane"]["normal"], f"{where}.rigid_plane.normal", "normal")
            if not np.linalg.norm(normal) > 0:
                _refuse(f"{where}.rigid_plane.normal: the normal must not be zero", f"{where}.rigid_plane.normal",
                        "E-DOMAIN")
        else:
            m3._vector3(entry["rigid_sphere"]["center"], f"{where}.rigid_sphere.center", "center")
            if not float(entry["rigid_sphere"]["radius"]) > 0:
                _refuse(f"{where}.rigid_sphere.radius: the radius must be positive", f"{where}.rigid_sphere.radius",
                        "E-DOMAIN")
        rigid = entry.get(masters[0]) if masters[0] != "master" else None
        if rigid is not None and rigid.get("displacement") is not None:
            m3._vector3(rigid["displacement"], f"{where}.{masters[0]}.displacement", "displacement")
    _validate_contact_path(p, path, pairs)


def _validate_contact_path(p, path, pairs):
    """The checks of ``sliding``, ``load_factors`` and the table ``load_path`` (as the 2D kind's)."""
    large = sliding(p) == "large"
    if p.get("load_path") is not None and p.get("load_factors") is not None:
        _refuse(f"{path}.load_factors: give load_path or load_factors, not both", f"{path}.load_factors")
    for key in ("load_factors", "load_path"):
        if p.get(key) is not None and not (large or frictional(p)):
            _refuse(f"{path}.{key}: a frictionless {CONTACT} with small sliding is one solve at the given loads; it "
                    "takes no load path (give friction_coefficient for a frictional load path, or sliding \"large\")",
                    f"{path}.{key}")
    table = p.get("load_path") or {}
    for key in table:
        if key not in ("load_factor", "translation", "prescribed_displacement"):
            _refuse(f"{path}.load_path.{key}: not a column of the load path; expected load_factor, translation or "
                    "prescribed_displacement",
                    f"{path}.load_path.{key}", "E-KEY-UNKNOWN")
    factors, translation = steps_table(p)
    where = f"{path}.load_path.load_factor" if table.get("load_factor") is not None else f"{path}.load_factors"
    if not 1 <= len(factors) <= MAXIMUM_LOAD_FACTORS:
        _refuse(f"{where}: give 1 to {MAXIMUM_LOAD_FACTORS} rows", where, "E-DOMAIN")
    if not all(np.isfinite(factors)):
        _refuse(f"{where}: every load factor must be finite", where, "E-DOMAIN")
    prescribed = p.get("prescribed_displacement") or {}
    for key, rows in path_columns(p).items():
        at = f"{path}.load_path.prescribed_displacement.{key}"
        if not large:
            _refuse(f"{at}: a per-row prescribed displacement needs sliding \"large\": small sliding pairs the surfaces "
                    "once, in the reference, however far the rows move a body", at)
        if key not in prescribed:
            _refuse(f"{at}: {key!r} is not in prescribed_displacement; name it there with the components it holds "
                    "(their values 0) and give its values per row here", at, "E-SELECTION-UNKNOWN")
        comps = [c for c in COMPONENTS if c in prescribed[key]]
        for c in comps:
            if float(prescribed[key][c]) != 0.0:
                _refuse(f"{path}.prescribed_displacement.{key}.{c}: the column load_path.prescribed_displacement."
                        f"{key} replaces this value: write 0", f"{path}.prescribed_displacement.{key}.{c}")
        if len(rows) != len(factors):
            _refuse(f"{at}: {len(rows)} rows, but the load path has {len(factors)}; every column has one value per "
                    "row", at, "E-DOMAIN")
        for k, row in enumerate(rows):
            if len(row) != len(comps) or not all(np.isfinite(row)):
                _refuse(f"{at}[{k}]: a row gives one finite length per component {key!r} holds ({', '.join(comps)})",
                        f"{at}[{k}]", "E-DOMAIN")
    for pair, rows in translation.items():
        at = f"{path}.load_path.translation.{pair}"
        if pair not in pairs:
            _refuse(f"{at}: no contact pair of that name; expected one of {sorted(pairs)}", at, "E-SELECTION-UNKNOWN")
        entry = pairs[pair]
        shape = next((k for k in ("rigid_plane", "rigid_sphere") if entry.get(k) is not None), None)
        if shape is None:
            _refuse(f"{at}: the master of {pair} is a body; only a rigid surface is translated (move a body by its "
                    "prescribed_displacement)", at)
        if entry[shape].get("displacement") is not None:
            _refuse(f"{at}: {pair} also gives {shape}.displacement; give its motion either as the load path's "
                    "translation or as its displacement, not both", at)
        if len(rows) != len(factors):
            _refuse(f"{at}: {len(rows)} rows, but the load path has {len(factors)}; every column has one value per "
                    "row", at, "E-DOMAIN")
        for k, row in enumerate(rows):
            if len(row) != 3 or not all(np.isfinite(row)):
                _refuse(f"{at}[{k}]: a translation is three finite lengths (x, y, z)", f"{at}[{k}]", "E-DOMAIN")


def sliding(p) -> str:
    """``small`` (the default) or ``large``."""
    return p.get("sliding") or "small"


def steps_table(p) -> tuple:
    """``(load factors, {pair: [(x, y, z) per row]})``: the rows of the load path; one row of factor 1 when the document
    gives none."""
    table = p.get("load_path") or {}
    translation = {pair: [tuple(float(v) for v in row) for row in rows]
                   for pair, rows in (table.get("translation") or {}).items()}
    if table.get("load_factor") is not None:
        return _as_list(table["load_factor"]), translation
    if p.get("load_factors") is not None:
        return load_factors(p), translation
    columns = (table.get("prescribed_displacement") or {})
    count = (len(next(iter(translation.values()))) if translation else
             len(next(iter(columns.values()))) if columns else 1)
    return [1.0] * count, translation


def _as_list(value):
    return [float(v) for v in value] if isinstance(value, list) else [float(value)]


def contact_route(p) -> str:
    """The engine route: ``frictionless``, ``frictional``, ``large`` or ``large_frictional``."""
    large = sliding(p) == "large"
    if frictional(p):
        return "large_frictional" if large else "frictional"
    return "large" if large else "frictionless"


def frictional(p) -> bool:
    """True when a ``mechanics.contact3d`` entry gives a friction coefficient, on itself or on a pair."""
    return p.get("friction_coefficient") is not None or any(
        e.get("friction_coefficient") is not None for e in (p.get("contact") or {}).values())


def friction_coefficients(p) -> list:
    """The coefficient of each pair in document order: the pair's, else the entry's, else 0."""
    default = float(p["friction_coefficient"]) if p.get("friction_coefficient") is not None else 0.0
    return [float(e["friction_coefficient"]) if e.get("friction_coefficient") is not None else default
            for e in p["contact"].values()]


def hyper_steps(p):
    """The engine's ``load_steps``: the given factors, the given count, or ``DEFAULT_LOAD_STEPS``."""
    if p.get("load_factors") is not None:
        return load_factors(p)
    return int(p["load_steps"]) if p.get("load_steps") is not None else DEFAULT_LOAD_STEPS


def load_factors(p) -> list:
    """The physics entry's load factors in document order (one value, a short list or a tagged array)."""
    f = p.get("load_factors")
    if f is None:
        return []
    return [float(v) for v in f] if isinstance(f, list) else [float(f)]


# ----------------------------------------------------------------------------- solver inputs

def _faces_by_key(doc, mesh, built, axes, quadratic=None):
    faces = {key: thermal3d_natural.selection_faces(doc, mesh, built, key) for key in axes}
    if quadratic is not None:
        faces = {key: m3.lift_faces(quadratic, f) for key, f in faces.items()}
    return faces


def material_inputs(doc, mesh, keys, defaults=()):
    """{key: {region: value}} for ``keys``; a key of ``defaults`` a material does not give is 0.0."""
    materials = doc.si["materials"]
    table = t3._region_materials(doc, mesh)
    return {key: {r: float(materials[m][key]) if key in materials[m] else 0.0 for r, m in table.items()}
            for key in tuple(keys) + tuple(defaults)}


def _body_force(p):
    body = p.get("body_force_density")
    return None if body is None else [float(v) for v in body]


def _prepare(doc, mesh, built, route, bound_p1, bound_p2, allow_p2=True):
    """The shared steps before a solve: the size bound, the supports and prescribed displacements (on the linear
    mesh for the rigid-motion rule and the load rules, then on every ten-node dof at element_order 2) and the
    loads. Returns ``(fixed, by_key, axes, traction, load_mesh, quadratic)``."""
    quadratic = None
    if allow_p2 and m3.element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        m3.check_size(mesh, bound_p2, quadratic=quadratic)
    else:
        m3.check_size(mesh, bound_p1)
    fixed, by_key, axes = m3.displacement_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    traction, load_mesh = m3._load_inputs(doc, mesh, built, axes)
    if quadratic is not None:
        fixed, by_key, axes = m3.displacement_inputs(doc, mesh, built, quadratic)
    return fixed, by_key, axes, traction, load_mesh, quadratic


def _prepare_plastic(doc, mesh, built, route):
    """``_prepare`` for ``mechanics.plasticity3d`` and the loads of its cases (None without ``load_cases``; ``fixed`` then
    holds the supports)."""
    bounds = (m3.MAXIMUM_FACTORED_UNKNOWNS, m3.MAXIMUM_FACTORED_UNKNOWNS_P2)
    _name, p = next(iter(doc.si["physics"].items()))
    if p.get("load_cases") is None:
        return (*_prepare(doc, mesh, built, route, *bounds), None)
    quadratic = None
    if m3.element_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        m3.check_size(mesh, bounds[1], quadratic=quadratic)
    else:
        m3.check_size(mesh, bounds[0])
    supports, moved, by_key, axes = plastic_models.displacement_inputs(m3.displacement_inputs, doc, mesh, built)
    held = dict(sorted({**supports, **{pair: 0.0 for case in moved.values() for pair in case}}.items()))
    m3.check_rigid_motions(doc, mesh, held, route)
    tractions, load_mesh = plastic_models.load_inputs(doc, mesh, built, axes)
    if quadratic is not None:
        supports, moved, by_key, axes = plastic_models.displacement_inputs(m3.displacement_inputs, doc, mesh, built,
                                                                           quadratic)
    cases = {}
    for name, case in p["load_cases"].items():
        loads = {"prescribed_displacement": moved[name], "traction": tractions[name], "body_force_density": _body_force(case)}
        cases[name] = {key: load for key, load in loads.items() if load}
    return supports, by_key, axes, None, load_mesh, quadratic, cases


def _solve_mesh(load_mesh, quadratic):
    if quadratic is None:
        return load_mesh
    from galerkin import QuadraticMesh3D
    return QuadraticMesh3D(load_mesh)


def plasticity_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.plasticity3d.solve_j2_plasticity_3d``, or of the solve of the entry's model,
    besides the mesh, the traction and the loads of ``load_cases``."""
    _name, p = next(iter(doc.si["physics"].items()))
    if _general_plastic(p):
        loads = ({"load_factors": plastic_models.case_factors(p)} if p.get("load_cases") is not None else
                 {"load_factors": load_factors(p), "body_force_density": _body_force(p)})
        return {**plastic_models.material_arguments(doc, mesh, p), "prescribed_displacement": fixed, **loads}
    m = material_inputs(doc, mesh, PLASTIC_KEYS, HARDENING_KEYS)
    return {**m, "prescribed_displacement": fixed, "load_factors": load_factors(p),
            "body_force_density": _body_force(p)}


def hyperelasticity_inputs(doc, mesh, fixed):
    """The keyword arguments of ``galerkin.hyperelasticity3d.solve_neo_hookean_3d`` besides the mesh and traction."""
    _name, p = next(iter(doc.si["physics"].items()))
    return {**material_inputs(doc, mesh, ELASTIC_KEYS), "prescribed_displacement": fixed,
            "body_force_density": _body_force(p), "load_steps": hyper_steps(p)}


def _check_history(doc, nodes, tets, per_node, per_tet, extra=0):
    name, p = next(iter(doc.si["physics"].items()))
    cases = p.get("load_cases")
    if cases is not None:
        steps = len(next(iter(plastic_models.case_factors(p).values())))
    elif p.get("load_factors") is not None:
        steps = len(load_factors(p))
    else:
        steps = int(p.get("load_steps") or DEFAULT_LOAD_STEPS)
    count = steps * (per_node * nodes + per_tet * tets + extra)
    if count > MAXIMUM_HISTORY_VALUES:
        key = "load_cases" if cases is not None else "load_factors" if p.get("load_factors") is not None else "load_steps"
        _refuse(f"physics.{name}.{key}: {steps} load factors × the per-step arrays = {count:,} values; the limit is "
                f"{MAXIMUM_HISTORY_VALUES:,}. Use fewer load factors or a larger mesh.element_size.",
                f"physics.{name}.{key}", "E-MESH-COUNT")


#: the backstop after a path solve: the free residual a converged step may keep, as a fraction of the path's force
#: scale (the largest applied load and reaction so far). galerkin accepts a step on its own rules; past a limit load
#: an iterate can grow without bound and pass them (measured: a perfectly plastic bar at 1.2 times its limit load
#: was returned with a free residual of 2.1e3 N and displacements of 6e8 m), so the run refuses it here
PATH_RESIDUAL_TOLERANCE = 1e-6


def _check_path(path, solid, key, what):
    """Refuse a returned path whose step keeps a free residual above ``PATH_RESIDUAL_TOLERANCE`` of the force scale
    reached so far: ``E-DOMAIN`` at ``<path>.<key>``, naming the last load factor that passes."""
    names = getattr(solid, "load_case_names", ())
    load = np.asarray(solid.applied_force, dtype=float)
    applied = float(np.linalg.norm(load))
    reactions = np.asarray(solid.reaction_force_history if hasattr(solid, "reaction_force_history") else
                           [solid.reaction_force] * len(solid.load_factor), dtype=float)
    scale, last = 0.0, _factor_words(np.zeros(len(names)) if names else 0.0, names)
    for k, factor in enumerate(np.asarray(solid.load_factor, dtype=float)):
        size = float(np.linalg.norm(np.tensordot(factor, load, 1))) if names else abs(float(factor)) * applied
        scale = max(scale, size, float(np.linalg.norm(reactions[k])))
        residual = float(solid.residual_history[k][-1])
        if not (residual <= PATH_RESIDUAL_TOLERANCE * scale):
            _refuse(f"{path}.{key}: the {what} solve does not converge past {last} (at "
                    f"{_factor_words(factor, names)} the free residual is {residual:.3g} N, {residual / scale if scale else np.inf:.3g} "
                    "of the forces); a load above the limit load of the body has no equilibrium, so lower the load "
                    "factors, add hardening or refine the path", f"{path}.{key}", "E-DOMAIN")
        last = _factor_words(factor, names)


def _factor_words(factor, names) -> str:
    """One step of a path in words: ``load factor 0.5``, or the factor of every load case."""
    if not names:
        return f"load factor {float(factor):.12g}"
    return "load factors " + ", ".join(f"{name} {float(f):.12g}" for name, f in zip(names, factor))


# ----------------------------------------------------------------------------- running

def _build(doc):
    from .geometry_document import GeometryError
    try:
        return t3.build(doc)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc


def run_plasticity3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve_plastic(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_plasticity3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.plasticity3d`` document on an existing mesh: ``build_thermal3d_mesh``'s result for the
    document, or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s, bit for bit, with
    no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_plasticity3d", PLASTIC)
    return _solve_plastic(doc, mesh, route, built, 0.0, verbose)


def plasticity3d_supports(document, mesh) -> dict:
    """The displacement components each support and each prescribed displacement of a ``mechanics.plasticity3d``
    document holds on a mesh, by name in document order (supports first)."""
    doc, mesh, _route, built = m3._accepted(document, mesh, "plasticity3d_supports", PLASTIC)
    _name, p = next(iter(doc.si["physics"].items()))
    axes = (m3.displacement_inputs(doc, mesh, built) if p.get("load_cases") is None else
            plastic_models.displacement_inputs(m3.displacement_inputs, doc, mesh, built))[-1]
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_plasticity3d(document, mesh) -> None:
    """Refuse a ``mechanics.plasticity3d`` document on a mesh as ``run`` refuses it before the solve. Nothing is
    solved."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_plasticity3d", PLASTIC)
    _prepare_plastic(doc, mesh, built, route)


def _solve_plastic(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.plasticity3d import PlasticityConvergenceError
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    p = next(iter(doc.si["physics"].values()))
    fixed, by_key, axes, traction, load_mesh, quadratic, cases = _prepare_plastic(doc, mesh, built, route)
    nodes = mesh.num_nodes if quadratic is None else quadratic.num_nodes
    _check_history(doc, nodes, mesh.num_tets, 6, 1)
    kwargs = plasticity_inputs(doc, mesh, fixed)
    key = "load_factors"
    if cases is not None:
        kwargs["load_cases"], key = cases, "load_cases"
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = (f"{path}: the plastic solve is not finite; check the material constants, the loads and the "
                 "prescribed displacements")
    try:
        solid = plastic_models.solver(p)(_solve_mesh(load_mesh, quadratic), traction=traction or None, **kwargs)
    except PlasticityConvergenceError as exc:
        reached = _factor_words(exc.load_factor, tuple(cases or ()))
        _refuse(f"{path}.{key}: the plastic solve does not converge past {reached} "
                f"({exc}); a load above the limit load of a perfectly plastic body has no equilibrium, so lower the "
                "load factors, add hardening or refine the path", f"{path}.{key}", "E-DOMAIN")
    except ValueError as exc:
        text = str(exc)
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        raise DocumentError(f"{path}: the plastic solve failed: {text}", path=path, code="E-CONTRACT") from exc
    arrays = (solid.displacement, solid.stress, solid.strain, solid.plastic_strain,
              solid.cohesion if plastic_models.model(p) == "drucker_prager" else solid.back_stress,
              solid.equivalent_plastic_strain, solid.reaction_force, solid.applied_force)
    with np.errstate(over="ignore", invalid="ignore"):
        if not all(np.isfinite(np.asarray(a, dtype=float)).all() for a in arrays):
            _refuse(nonfinite, path, "E-DOMAIN")
    _check_path(path, solid, key, "plastic")
    t_solve = time.perf_counter() - t0
    kind = PlasticModel3DRunResult if _general_plastic(p) else Plasticity3DRunResult
    result = kind(doc, mesh, solid, route, by_key, axes, {"mesh": t_mesh, "solve": t_solve},
                                   built, quadratic)
    given = len(kwargs["load_factors"]) if cases is None else len(next(iter(kwargs["load_factors"].values())))
    if quadratic is None:
        result.locking = note_plastic_locking(doc, mesh, solid, kwargs, path)
    result.step_error = note_load_steps(doc, _solve_mesh(load_mesh, quadratic), solid, kwargs, path, key)
    printed = [doc.summary(),
               f"load factors {len(solid.load_factor)} (given {given}); "
               f"maximum_equivalent_plastic_strain {float(np.max(solid.equivalent_plastic_strain, initial=0.0)):.12g}; "
               f"maximum_displacement {result.maximum_displacement:.12g} m"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def run_hyperelasticity3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve_hyper(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_hyperelasticity3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.hyperelasticity3d`` document on an existing mesh (``build_thermal3d_mesh``'s result or its
    ``mesh3d_from_arrays`` read-back); the result is ``simcase.run``'s, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_hyperelasticity3d", HYPER)
    return _solve_hyper(doc, mesh, route, built, 0.0, verbose)


def hyperelasticity3d_supports(document, mesh) -> dict:
    """The displacement components each support and prescribed displacement of a ``mechanics.hyperelasticity3d``
    document holds on a mesh, by name in document order (supports first)."""
    doc, mesh, _route, built = m3._accepted(document, mesh, "hyperelasticity3d_supports", HYPER)
    _fixed, _by_key, axes = m3.displacement_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_hyperelasticity3d(document, mesh) -> None:
    """Refuse a ``mechanics.hyperelasticity3d`` document on a mesh as ``run`` refuses it before the solve."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_hyperelasticity3d", HYPER)
    _prepare(doc, mesh, built, route, m3.MAXIMUM_FACTORED_UNKNOWNS, m3.MAXIMUM_FACTORED_UNKNOWNS_P2)


def _solve_hyper(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.hyperelasticity3d import HyperelasticConvergenceError, solve_hyperelastic_3d, solve_neo_hookean_3d
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    key = "load_factors" if p.get("load_factors") is not None else "load_steps"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    fixed, by_key, axes, traction, load_mesh, quadratic = _prepare(
        doc, mesh, built, route, m3.MAXIMUM_FACTORED_UNKNOWNS, m3.MAXIMUM_FACTORED_UNKNOWNS_P2)
    nodes = mesh.num_nodes if quadratic is None else quadratic.num_nodes
    _check_history(doc, nodes, mesh.num_tets, 3, 0, extra=1)
    kwargs = hyperelasticity_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = (f"{path}: the large-deformation solve is not finite; check the material constants, the loads and "
                 "the prescribed displacements")
    try:
        if p.get("model") is None:                    # the path of documents without the key, unchanged
            solid = solve_neo_hookean_3d(_solve_mesh(load_mesh, quadratic), traction=traction or None, **kwargs)
        else:
            solid = solve_hyperelastic_3d(_solve_mesh(load_mesh, quadratic), traction=traction or None,
                                          model=hyperelastic_model(next(iter(doc.si["physics"].values()))),
                                          **kwargs)
    except HyperelasticConvergenceError as exc:
        _refuse(f"{path}.{key}: the large-deformation solve does not converge past load factor "
                f"{exc.load_factor:.12g} ({exc}); a load that inverts elements or passes a limit point has no "
                "solution on this path, so lower the load or take more load steps", f"{path}.{key}", "E-DOMAIN")
    except ValueError as exc:
        text = str(exc)
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        if "MooneyRivlin" in text:
            _refuse(f"{path}.model.c01_fraction: {text}", f"{path}.model.c01_fraction", "E-DOMAIN")
        raise DocumentError(f"{path}: the large-deformation solve failed: {text}", path=path,
                            code="E-CONTRACT") from exc
    arrays = (solid.displacement, solid.deformation_gradient, solid.cauchy_stress, solid.first_piola_kirchhoff_stress,
              solid.reaction_force, solid.applied_force, solid.strain_energy_history)
    with np.errstate(over="ignore", invalid="ignore"):
        if not all(np.isfinite(np.asarray(a, dtype=float)).all() for a in arrays):
            _refuse(nonfinite, path, "E-DOMAIN")
    _check_path(path, solid, key, "large-deformation")
    if quadratic is None:                  # the second Piola-Kirchhoff stress on the reference mesh does not turn with the body
        _stiff_cells.note(doc, mesh, SimpleNamespace(stress=solid.second_piola_kirchhoff_stress, displacement=solid.displacement),
                          kwargs, "mesh.element_size", "element_order 2")
    t_solve = time.perf_counter() - t0
    result = Hyperelasticity3DRunResult(doc, mesh, solid, route, by_key, axes, {"mesh": t_mesh, "solve": t_solve},
                                        built, quadratic)
    printed = [doc.summary(),
               f"load factors {len(solid.load_factor)}; strain_energy {float(solid.strain_energy):.12g} J; "
               f"volume ratio {float(np.min(solid.jacobian)):.12g} to {float(np.max(solid.jacobian)):.12g}; "
               f"maximum_displacement {result.maximum_displacement:.12g} m"]
    if solid.unstable_modes is None:
        printed.append(f"stability not checked: {solid.stability_unknown}; nothing says whether the body would stay in this shape")
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def contact_bodies(mesh):
    """The bodies of a mesh: its node-connected parts, as ``[(tetrahedron indices, node indices)]`` ordered by their
    smallest node (both index arrays sorted)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    tets = np.asarray(mesh.tets)
    rows = np.repeat(tets[:, :1], 3, axis=1).ravel()
    graph = coo_matrix((np.ones(len(rows)), (rows, tets[:, 1:].ravel())), shape=(mesh.num_nodes, mesh.num_nodes))
    _, labels = connected_components(graph, directed=False)
    used = np.unique(tets)
    groups = sorted({int(labels[n]) for n in used}, key=lambda g: int(used[labels[used] == g][0]))
    of_tet = labels[tets[:, 0]]
    return [(np.flatnonzero(of_tet == g), used[labels[used] == g]) for g in groups]


def outward_faces(mesh, faces):
    """The triangles ``faces`` wound so that their normal points out of the tetrahedron that owns each."""
    tets = np.asarray(mesh.tets)
    x = np.asarray(mesh.nodes, dtype=float)
    keys = np.sort(tets[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]], axis=2)
    opposite = tets[:, [3, 2, 1, 0]]
    lookup = {tuple(k): int(o) for k, o in zip(keys.reshape(-1, 3).tolist(), opposite.reshape(-1).tolist())}
    out = np.asarray(faces, dtype=int).reshape(-1, 3).copy()
    for i, tri in enumerate(out):
        p = x[tri]
        normal = np.cross(p[1] - p[0], p[2] - p[0])
        if np.dot(normal, x[lookup[tuple(sorted(tri.tolist()))]] - p[0]) > 0:
            out[i] = tri[[0, 2, 1]]
    return out


def _orthonormal(n):
    a = np.zeros(3)
    a[int(np.argmin(np.abs(n)))] = 1.0
    e1 = np.cross(n, a)
    e1 /= np.linalg.norm(e1)
    return e1, np.cross(n, e1)


def rigid_plane(points, entry):
    """``(nodes (4, 3), triangles (2, 3))`` of a rigid plane: a square in the plane centred at the projection of the
    centroid of the slave nodes ``points``, half side twice their largest distance from it, wound along the normal
    (out of the rigid body, toward the slave)."""
    p0 = np.array([float(v) for v in entry["point"]])
    n = np.array([float(v) for v in entry["normal"]])
    n /= np.linalg.norm(n)
    c = points.mean(axis=0)
    c = c - np.dot(c - p0, n) * n
    h = 2.0 * float(np.max(np.linalg.norm(points - points.mean(axis=0), axis=1)))
    e1, e2 = _orthonormal(n)
    nodes = np.array([c - h * e1 - h * e2, c + h * e1 - h * e2, c + h * e1 + h * e2, c - h * e1 + h * e2])
    return nodes, np.array([[0, 1, 2], [0, 2, 3]])


def rigid_sphere(points, axis, sign, entry, spacing):
    """``(nodes, triangles)`` of a rigid sphere's cap facing a slave face normal to ``axis`` (outward along ``sign``):
    a square grid of spacing at most ``spacing`` over the slave's bounding rectangle grown by 4 ``spacing``, cells
    whose four corners lie within R sin(60 degrees) of the centre's axis, two triangles per cell, lifted onto the
    sphere on the slave's side and wound toward the slave."""
    centre = np.array([float(v) for v in entry["center"]])
    radius = float(entry["radius"])
    b, c = [k for k in range(3) if k != axis]
    lo = points[:, [b, c]].min(axis=0) - 4 * spacing
    hi = points[:, [b, c]].max(axis=0) + 4 * spacing
    counts = np.maximum(np.ceil((hi - lo) / spacing).astype(int), 1)
    u = np.linspace(lo[0], hi[0], counts[0] + 1)
    v = np.linspace(lo[1], hi[1], counts[1] + 1)
    U, V = np.meshgrid(u, v, indexing="ij")
    rho2 = (U - centre[b]) ** 2 + (V - centre[c]) ** 2
    inside = rho2 <= (radius * SPHERE_CAP_SINE) ** 2
    nodes = np.zeros((U.size, 3))
    nodes[:, b], nodes[:, c] = U.ravel(), V.ravel()
    nodes[:, axis] = centre[axis] - sign * np.sqrt(np.maximum(radius ** 2 - rho2.ravel(), 0.0))
    index = np.arange(U.size).reshape(U.shape)
    keep = inside[:-1, :-1] & inside[1:, :-1] & inside[1:, 1:] & inside[:-1, 1:]
    i, j = np.nonzero(keep)
    a00, a10, a11, a01 = index[i, j], index[i + 1, j], index[i + 1, j + 1], index[i, j + 1]
    tri = np.concatenate([np.stack([a00, a10, a11], axis=1), np.stack([a00, a11, a01], axis=1)])
    if not len(tri):
        return nodes, tri.reshape(0, 3)
    p = nodes[tri]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    flip = normal[:, axis] * (-sign) < 0
    tri[flip] = tri[flip][:, [0, 2, 1]]
    used, local = np.unique(tri, return_inverse=True)
    return nodes[used], local.reshape(-1, 3)


def _body_of(bodies, nodes):
    owner = {}
    for k, (_tets, body_nodes) in enumerate(bodies):
        for n in body_nodes.tolist():
            owner[n] = k
    return {owner[int(n)] for n in np.unique(nodes)}


def _reach(slave_nodes, shifts, margin):
    """Where the slave's nodes can be relative to a rigid surface over a large-sliding path: the nodes, and the nodes
    moved by each of ``shifts`` (per row, each extreme of the slave body's held displacements at that row less the
    surface's motion at that row), every point grown by ``margin`` along each axis."""
    cloud = [slave_nodes] + [slave_nodes + np.asarray(d, float) for d in shifts]
    cloud = np.concatenate(cloud)
    grown = [cloud + sign * margin * np.eye(3)[k] for k in range(3) for sign in (-1.0, 1.0)]
    return np.concatenate([cloud] + grown)


def _check_path_cost(path, unknowns, facets, rows, body_slaves=0):
    """Refuse a large-sliding run over the bounds of amendment 2, before the solve: the facets of every master, the
    result's size, then the work. Within MAXIMUM_LOAD_FACTORS rows the size is crossed only where the work is too
    (U R > 2.5e6 needs a work of at least 2.5 sqrt(U) > 250); it is checked first so that its words name what is too
    large. Each refusal names its limit and the rows that would pass."""
    if facets > MAXIMUM_PATH_FACETS:
        _refuse(f"{path}: the masters have {facets:,} facets; the facet limit of a large-sliding path is "
                f"{MAXIMUM_PATH_FACETS:,} (no row passes). Use a larger mesh.element_size or a smaller rigid sphere",
                path, "E-MESH-COUNT")
    if rows * unknowns > MAXIMUM_PATH_SIZE:
        _refuse(f"{path}: {rows} row(s) x {unknowns:,} displacement unknowns = {rows * unknowns:,}; the size limit of a "
                f"large-sliding path is {MAXIMUM_PATH_SIZE:,} (every field is kept at every row: about 166 bytes per "
                f"unknown and row saved, as much again in memory), so at most {MAXIMUM_PATH_SIZE // unknowns} row(s) "
                "pass. Use fewer rows or a larger mesh.element_size", path, "E-MESH-COUNT")
    per_row = unknowns ** 1.5 / 1e6 + facets / 1e4 + body_slaves / BODY_PAIR_FACES
    if rows * per_row > MAXIMUM_PATH_WORK:
        pair_term = (f" + {2 * body_slaves:,.0f} faces of body pairs / {2 * BODY_PAIR_FACES:g}" if body_slaves else "")
        _refuse(f"{path}: {rows} row(s) x ({unknowns:,} displacement unknowns^1.5 / 1e6 + {facets:,} master facets / 1e4"
                f"{pair_term}) = {rows * per_row:.4g}; the work limit of a large-sliding path is {MAXIMUM_PATH_WORK:g} (about the "
                "seconds of one Newton iteration of every row at one thread; a row takes 3 to 5), so at most "
                f"{int(MAXIMUM_PATH_WORK // per_row)} row(s) pass. Use fewer rows, a larger mesh.element_size or a "
                "smaller rigid sphere", path, "E-MESH-COUNT")


def path_columns(p) -> dict:
    """``{key: [(values of its held components) per row]}``: the table's ``prescribed_displacement`` columns."""
    table = (p.get("load_path") or {}).get("prescribed_displacement") or {}
    return {key: [tuple(float(v) for v in row) for row in rows] for key, rows in table.items()}


def _column_values(doc, mesh, built, p, path, axes, rows):
    """``{(node, component): [m per row]}`` of the nodes the columns hold; a node one component of which a column
    holds and another name (or a support) holds too is refused where their values differ at a row."""
    columns = path_columns(p)
    if not columns:
        return {}
    prescribed = p.get("prescribed_displacement") or {}
    holders = {}
    for key, comps in axes.items():
        nodes = np.unique(thermal3d_natural.selection_faces(doc, mesh, built, key)).tolist()
        for i, c in enumerate(comps):
            if key in columns:
                values = [float(row[i]) for row in columns[key]]
            elif key in prescribed:
                values = [float(s_) * float(prescribed[key][COMPONENTS[c]]) for s_, _t in rows]
            else:
                values = [0.0] * len(rows)                    # a support
            for node in nodes:
                holders.setdefault((node, c), []).append((key, values))
    out = {}
    for pair, held in holders.items():
        mine = [(key, v) for key, v in held if key in columns]
        if not mine:
            continue
        first_key, first = mine[0]
        for key, values in held:
            for k, (a, b) in enumerate(zip(first, values)):
                if a != b:
                    where = f"{path}.load_path.prescribed_displacement.{first_key}"
                    _refuse(f"{where}: at row {k} it sets the {COMPONENTS[pair[1]]} displacement of a node that "
                            f"{key!r} also holds, to {a:.12g} m against {b:.12g} m; names that meet must agree in "
                            "every row", where)
        out[pair] = first
    return out


def contact_rows(p):
    """``(factors, rows)`` of a document: rows (``path_rows``) for large sliding or a translation table, else None."""
    factors, translation = steps_table(p)
    return factors, (path_rows(factors, translation) if (translation or sliding(p) == "large") else None)


def contact_inputs(doc, mesh, built, route, factors=None, rows=None):
    """Everything a ``mechanics.contact3d`` run passes to the engine, built after the checks before the solve:
    ``(bodies [(tets, nodes)], galerkin ElasticBody3D list, ContactPair3D list, fixed, by_key, axes, rigid
    {pair: (nodes, triangles)}, the global load mesh)``. With ``factors`` (a frictional run) the second item is the
    list of ``ContactLoadStep3D``, one per factor s, in which every traction, body force, prescribed displacement and
    rigid-surface displacement is s times the document's, and the third item is the pairs of the first step. With
    ``rows`` (a large-sliding or translated path: [(s, {pair: translation})]) each step takes its row's factor and
    translations, and a rigid surface of a large-sliding run (``rows`` given and sliding "large") covers where the
    slave can be relative to it over the whole path."""
    from galerkin import Mesh3D
    from galerkin.contact3d import ContactLoadStep3D, ContactPair3D, ElasticBody3D, RigidSurface3D
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    m3.check_size(mesh, MAXIMUM_CONTACT_UNKNOWNS)
    fixed, by_key, axes = m3.displacement_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    traction, load_mesh = m3._load_inputs(doc, mesh, built, axes)
    loaded = set()
    for tag in traction:
        loaded |= thermal3d_natural.face_keys(load_mesh.tagged_faces[tag])
    bodies = contact_bodies(mesh)
    body_nodes = [set(nodes_k.tolist()) for _t, nodes_k in bodies]
    large = rows is not None and sliding(p) == "large"
    column_values = _column_values(doc, mesh, built, p, path, axes, rows) if large else {}
    extent = max(float(np.ptp(np.asarray(mesh.nodes), axis=0).max()), np.finfo(float).tiny)
    surfaces, rigid, pairs = {}, {}, []
    spacing = SPHERE_SPACING * float(doc.si["mesh"]["element_size"])
    for pair, entry in p["contact"].items():
        where = f"{path}.contact.{pair}"
        sides = [("slave", entry["slave"])] + ([("master", entry["master"])] if entry.get("master") else [])
        owners = {}
        for role, key in sides:
            faces = thermal3d_natural.selection_faces(doc, mesh, built, key)
            if not len(faces):
                _refuse("selects no mesh face", f"{where}.{role}", "E-SELECTION-UNKNOWN")
            if thermal3d_natural.face_keys(faces) & loaded:
                _refuse(f"{where}.{role}: {key!r} shares faces with a traction or gauge pressure; a contact surface "
                        "carries no other load", f"{where}.{role}")
            owner = _body_of(bodies, faces)
            if len(owner) != 1:
                _refuse(f"{where}.{role}: {key!r} lies on {len(owner)} separate bodies; a contact surface lies on one "
                        "body", f"{where}.{role}")
            owners[role] = owner.pop()
            surfaces[(pair, role)] = outward_faces(mesh, faces)
        if "master" in owners and owners["master"] == owners["slave"]:
            _refuse(f"{where}.master: {entry['master']!r} and {entry['slave']!r} are on one body; self contact is not "
                    "supported", f"{where}.master")
        slave_nodes = np.asarray(mesh.nodes, dtype=float)[np.unique(surfaces[(pair, "slave")])]
        reach = slave_nodes
        if large and (entry.get("rigid_plane") is not None or entry.get("rigid_sphere") is not None):
            k_slave = _body_of(bodies, surfaces[(pair, "slave")]).pop()
            mine = [key for key in fixed if key[0] in body_nodes[k_slave]]
            held_nodes = sorted({n_ for n_, _c in mine})
            index_ = {n_: i for i, n_ in enumerate(held_nodes)}
            # the surface's motion in a row: the table's translation, else its own displacement times the row's
            # factor (as at() moves it)
            shape_ = "rigid_plane" if entry.get("rigid_plane") is not None else "rigid_sphere"
            own = entry[shape_].get("displacement")
            own = np.zeros(3) if own is None else np.array([float(v) for v in own])
            shifts = []
            for k_row, (r_s, r_t) in enumerate(rows):
                # the slave body's held displacements at this row: the factor times the document's, the column's as
                # they are (as at() holds them)
                vectors = np.zeros((len(held_nodes), 3))
                for key in mine:
                    value = column_values[key][k_row] if key in column_values else r_s * fixed[key]
                    vectors[index_[key[0]], key[1]] = value
                motion = np.asarray(r_t[pair], dtype=float) if pair in r_t else r_s * own
                for d_ in ((vectors.min(axis=0), vectors.max(axis=0)) if len(vectors) else (np.zeros(3),)):
                    shifts.append(d_ - motion)
            reach = _reach(slave_nodes, shifts, RIGID_MARGIN * float(doc.si["mesh"]["element_size"]))
        if entry.get("rigid_plane") is not None:
            nodes, tri = rigid_plane(reach, entry["rigid_plane"])
            if large:
                normal = np.array([float(v) for v in entry["rigid_plane"]["normal"]])
                outward = surfaces[(pair, "slave")]
                q = np.asarray(mesh.nodes, dtype=float)[outward]
                face_n = np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])
                if not np.any(face_n @ normal < 0):
                    _refuse(f"{where}.rigid_plane.normal: the plane's normal points away from the slave "
                            f"{entry['slave']!r}, so no part of it faces the slave and the pair carries nothing; the "
                            "normal points out of the rigid body, toward the slave", f"{where}.rigid_plane.normal")
            n = np.array([float(v) for v in entry["rigid_plane"]["normal"]])
            n /= np.linalg.norm(n)
            depth = -float(np.min((slave_nodes - np.array([float(v) for v in entry["rigid_plane"]["point"]])) @ n))
            shape = "rigid_plane"
        elif entry.get("rigid_sphere") is not None:
            shape = "rigid_sphere"
            faces = surfaces[(pair, "slave")]
            axis = m3.plane_axis(mesh, faces)
            signs = m3._outward_signs(mesh, faces, axis) if axis is not None else np.zeros(0)
            if axis is None or not np.all(signs == signs[0]):
                _refuse(f"{where}.slave: a rigid sphere needs a slave that is one plane face normal to x, y or z; "
                        f"{entry['slave']} is not one", f"{where}.slave")
            sign = float(signs[0])
            centre = np.array([float(v) for v in entry["rigid_sphere"]["center"]])
            radius = float(entry["rigid_sphere"]["radius"])
            level = float(slave_nodes[0, axis])
            if sign * (centre[axis] - level) <= 0:
                _refuse(f"{where}.rigid_sphere.center: the centre lies behind the slave face; it must be on the side "
                        "the face looks to", f"{where}.rigid_sphere.center", "E-DOMAIN")
            b, c = [k for k in range(3) if k != axis]
            rho2 = (slave_nodes[:, b] - centre[b]) ** 2 + (slave_nodes[:, c] - centre[c]) ** 2
            under = rho2 < radius ** 2
            surface = centre[axis] - sign * np.sqrt(np.maximum(radius ** 2 - rho2, 0.0))
            depth = float(np.max(np.where(under, sign * (slave_nodes[:, axis] - surface), -np.inf), initial=-np.inf))
            nodes, tri = rigid_sphere(reach, axis, sign, entry["rigid_sphere"], spacing)
            if not len(tri):
                _refuse(f"{where}.rigid_sphere: no cell of the cap's grid lies within the sphere's 60 degree cap over "
                        "the slave; make the sphere larger or mesh.element_size smaller", f"{where}.rigid_sphere")
        else:
            shape, depth = None, -np.inf
        if shape is not None:
            if depth > PENETRATION_TOLERANCE * extent:
                _refuse(f"{where}.{shape}: the rigid surface starts {depth:.6g} m inside the slave; place it on or "
                        "outside the slave's surface and move it by its displacement", f"{where}.{shape}", "E-DOMAIN")
            rigid[pair] = (nodes, tri, shape)
    sub_meshes, node_maps = [], []
    extra = {f"contact:{pair}:{role}": faces for (pair, role), faces in surfaces.items()}
    tagged = m3._retagged(load_mesh.tagged_faces, extra)
    for tets_k, nodes_k in bodies:
        local = -np.ones(mesh.num_nodes, dtype=int)
        local[nodes_k] = np.arange(len(nodes_k))
        tags = {}
        for tag, faces in tagged.items():
            faces = np.asarray(faces, dtype=int).reshape(-1, 3)
            mine = faces[np.all(local[faces] >= 0, axis=1)]
            if len(mine):
                tags[tag] = local[mine]
        inner = {tag: local[faces[np.all(local[faces] >= 0, axis=1)]] for tag, faces in load_mesh.interior_faces.items()}
        sub_meshes.append(Mesh3D(np.asarray(mesh.nodes)[nodes_k], local[np.asarray(mesh.tets)[tets_k]],
                                 regions=np.asarray(mesh.regions)[tets_k], region_names=list(mesh.region_names),
                                 tagged_faces=tags, interior_faces={tag: faces for tag, faces in inner.items() if len(faces)}))
        node_maps.append(local)
    m = material_inputs(doc, mesh, ELASTIC_KEYS)
    body_of_node = {}
    for k, (_t, nodes_k) in enumerate(bodies):
        for n_ in nodes_k.tolist():
            body_of_node[n_] = k
    held = [{} for _ in bodies]
    for (node, comp), value in fixed.items():
        k = body_of_node[node]
        held[k][(int(node_maps[k][node]), comp)] = value
    column_local = [{} for _ in bodies]                          # the columns' values per row, in each body's numbers
    for (node, comp), values in column_values.items():
        k = body_of_node[node]
        column_local[k][(int(node_maps[k][node]), comp)] = values
    body = _body_force(p)

    def at(s, shift=None, row=None):
        """The bodies and pairs at load factor s; None is the document's loads as written (the frictionless run).
        ``shift`` {pair: translation} is the rigid surfaces' absolute translation of a row of the load path."""
        scale = (lambda v: v) if s is None else (lambda v: s * v)
        elastic = []
        for k, sub in enumerate(sub_meshes):
            mine = {tag: t if s is None else [s * v for v in t] for tag, t in traction.items()
                    if tag in sub.tagged_faces}
            elastic.append(ElasticBody3D(sub, youngs_modulus=m["youngs_modulus"], poisson_ratio=m["poisson_ratio"],
                                         prescribed_displacement={key: (column_local[k][key][row] if row is not None
                                                                        and key in column_local[k] else scale(v))
                                                                  for key, v in sorted(held[k].items())},
                                         body_force_density=None if body is None else [scale(v) for v in body],
                                         traction=mine or None))
        contact_pairs = []
        for pair, entry in p["contact"].items():
            slave_body = body_of_node[int(surfaces[(pair, "slave")][0, 0])]
            if pair in rigid:
                nodes, tri, shape = rigid[pair]
                move = entry[shape].get("displacement")
                if shift is not None and pair in shift:
                    moved = [float(v) for v in shift[pair]]
                else:
                    moved = None if move is None else [scale(float(v)) for v in move]
                contact_pairs.append(ContactPair3D((slave_body, f"contact:{pair}:slave"), RigidSurface3D(
                    nodes, tri, prescribed_displacement=moved)))
            else:
                master_body = body_of_node[int(surfaces[(pair, "master")][0, 0])]
                contact_pairs.append(ContactPair3D((slave_body, f"contact:{pair}:slave"),
                                                   (master_body, f"contact:{pair}:master")))
        return elastic, contact_pairs

    if factors is None:
        elastic, contact_pairs = at(None)
        return bodies, elastic, contact_pairs, fixed, by_key, axes, rigid, load_mesh
    if large:
        facets = sum(len(tri) for _n, tri, _s in rigid.values()) + sum(
            len(faces) for (_pair, role), faces in surfaces.items() if role == "master")
        # the faces of both sides of every body pair: the search grows with the master's faces too (a coarse slave
        # on a fine master costs more than its slave faces alone say)
        body_slaves = sum(len(surfaces[(q_, "slave")]) + len(surfaces[(q_, "master")]) for q_ in p["contact"]
                          if (q_, "master") in surfaces) / 2
        _check_path_cost(path, 3 * mesh.num_nodes, facets, len(rows), body_slaves)
    if rows is not None:
        steps = [ContactLoadStep3D(*at(float(s_), shift, k_)) for k_, (s_, shift) in enumerate(rows)]
    else:
        steps = [ContactLoadStep3D(*at(float(s_))) for s_ in factors]
    return bodies, steps, list(steps[0].contact_pairs), fixed, by_key, axes, rigid, load_mesh


def run_contact3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve_contact(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_contact3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.contact3d`` document on an existing mesh (``build_thermal3d_mesh``'s result or its
    ``mesh3d_from_arrays`` read-back); the result is ``simcase.run``'s, bit for bit, with no mesh time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_contact3d", CONTACT)
    return _solve_contact(doc, mesh, route, built, 0.0, verbose)


def contact3d_supports(document, mesh) -> dict:
    """The displacement components each support and prescribed displacement of a ``mechanics.contact3d`` document
    holds on a mesh, by name in document order (supports first)."""
    doc, mesh, _route, built = m3._accepted(document, mesh, "contact3d_supports", CONTACT)
    _fixed, _by_key, axes = m3.displacement_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_contact3d(document, mesh) -> None:
    """Refuse a ``mechanics.contact3d`` document on a mesh as ``run`` refuses it before the solve."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_contact3d", CONTACT)
    p = next(iter(doc.si["physics"].values()))
    factors, rows = contact_rows(p)
    contact_inputs(doc, mesh, built, route, factors if (rows is not None or frictional(p)) else None, rows)


def _contact_solve(doc, path, solve):
    """``solve()``, with what galerkin says about the contact patches in the document's diagnostics."""
    from ._contact_checks import CODES, solve_contact
    from .diagnostics import acknowledge, forget
    from physmat.units import Diagnostic
    from galerkin.contact3d import ContactConvergenceError
    forget(doc, *CODES, ROTATION_WARNING, EDGE_WARNING)   # of an earlier run
    accepted = (doc.data["physics"][path.split(".", 1)[1]].get("accept")) or {}

    def note_all(notes):
        for note in notes:
            found = Diagnostic(*note)
            doc.diagnostics.append(found if accepted.get(found.code) is None else
                                   acknowledge(found, accepted[found.code]))
    try:
        solved, notes = solve_contact(solve, path, list(next(iter(doc.si["physics"].values()))["contact"]))
    except ContactConvergenceError as exc:
        note_all(getattr(exc, "notes", ()))                # the warnings of a converged part
        raise
    note_all(notes)
    return solved


def _beside(points, nodes, tri, shape, entry, motion, extent, active):
    """Mask of ``points`` (current slave positions) beside a rigid surface moved by ``motion`` and on or behind its
    continuation (see EDGE_WARNING): outside the footprint of its facets grown by EDGE_TOLERANCE, and at a signed
    distance to the whole plane or sphere of at most EDGE_TOLERANCE of the component's extent, or ``active`` (a node
    the row has in contact sits on the continuation within the solve's tolerance, not within EDGE_TOLERANCE)."""
    q = np.asarray(points, dtype=float) - np.asarray(motion, dtype=float)
    out = np.zeros(len(q), dtype=bool)
    if shape == "rigid_plane":
        p0 = np.array([float(v) for v in entry["point"]])
        n = np.array([float(v) for v in entry["normal"]])
        n /= np.linalg.norm(n)
        behind = ((q - p0) @ n <= EDGE_TOLERANCE * extent) | active
        e1, e2 = _orthonormal(n)
        a, b = nodes @ e1, nodes @ e2
        grow = EDGE_TOLERANCE * max(float(np.ptp(a)), float(np.ptp(b)))
        qa, qb = q @ e1, q @ e2
        inside = (qa >= a.min() - grow) & (qa <= a.max() + grow) & (qb >= b.min() - grow) & (qb <= b.max() + grow)
        return behind & ~inside
    centre = np.array([float(v) for v in entry["center"]])
    radius = float(entry["radius"])
    behind = (np.linalg.norm(q - centre, axis=1) <= radius + EDGE_TOLERANCE * extent) | active
    if not behind.any():
        return out
    axis = int(np.argmax(np.abs(centre - nodes.mean(axis=0))))
    b, c = [k for k in range(3) if k != axis]
    t2 = nodes[np.asarray(tri, dtype=int)][:, :, [b, c]]                 # (F, 3, 2)
    v0, v1, v2 = t2[:, 0], t2[:, 1], t2[:, 2]
    det = (v1[:, 0] - v0[:, 0]) * (v2[:, 1] - v0[:, 1]) - (v2[:, 0] - v0[:, 0]) * (v1[:, 1] - v0[:, 1])
    for j in np.flatnonzero(behind):
        p = q[j, [b, c]]
        l1 = ((p[0] - v0[:, 0]) * (v2[:, 1] - v0[:, 1]) - (v2[:, 0] - v0[:, 0]) * (p[1] - v0[:, 1])) / det
        l2 = ((v1[:, 0] - v0[:, 0]) * (p[1] - v0[:, 1]) - (p[0] - v0[:, 0]) * (v1[:, 1] - v0[:, 1])) / det
        in_any = (l1 >= -EDGE_TOLERANCE) & (l2 >= -EDGE_TOLERANCE) & (1.0 - l1 - l2 >= -EDGE_TOLERANCE)
        out[j] = not in_any.any()
    return out


def _edge_notes(doc, path, mesh, rigid, rows, slave_nodes, large):
    """W-CONTACT-SURFACE-EDGE per pair: rows = [(displacement (N, 3), {pair: the rigid surface's motion},
    {pair: global ids of the row's active slave nodes})]."""
    from .diagnostics import acknowledge
    from physmat.units import Diagnostic
    p = next(iter(doc.si["physics"].values()))
    extent = max(float(np.ptp(np.asarray(mesh.nodes), axis=0).max()), np.finfo(float).tiny)
    x = np.asarray(mesh.nodes, dtype=float)
    accepted = (doc.data["physics"][path.split(".", 1)[1]].get("accept")) or {}
    for pair, (nodes, tri, shape) in rigid.items():
        ids = np.asarray(slave_nodes[pair], dtype=int)
        found = []
        for k, (u, motion, active) in enumerate(rows):
            mask = _beside(x[ids] + np.asarray(u, dtype=float)[ids], np.asarray(nodes, dtype=float), tri, shape,
                           p["contact"][pair][shape], motion.get(pair, np.zeros(3)), extent,
                           np.isin(ids, active.get(pair, ())))
            if mask.any():
                found.append((k, int(mask.sum())))
        if not found:
            continue
        where = f"{path}.contact.{pair}"
        if len(rows) == 1:                          # one solve, no load path: no rows to name
            n = found[0][1]
            listed = f"{n} of {len(ids)} nodes ({100 * n / len(ids):.0f} %)"
            at = ":"
        else:
            listed = ", ".join(f"{k} ({n} of {len(ids)} nodes, {100 * n / len(ids):.0f} %)" for k, n in found)
            at = " at rows"
        if large:
            text = (f"{where}: the slave goes beside the {shape.replace('_', ' ')}{at} {listed}: behind "
                    "where the surface would go on, outside its facets; the force there is missing (the surface's "
                    "edge is not a real edge), and the force of the whole pair is not reliable in these rows")
        else:
            text = (f"{where}: the slave is beside the {shape.replace('_', ' ')}{at} {listed}: behind "
                    "where the surface would go on, outside its facets; small sliding pairs the surfaces in the "
                    "reference, so the result is that of a surface without an edge")
        note = Diagnostic(EDGE_WARNING, where, text)
        doc.diagnostics.append(note if accepted.get(EDGE_WARNING) is None else acknowledge(note, accepted[EDGE_WARNING]))


def _slave_ids(bodies, engine_bodies, pairs):
    """{pair index: global slave node ids} of the engine's pairs."""
    out = []
    for pr in pairs:
        k = int(pr.slave[0])
        local = np.unique(np.asarray(engine_bodies[k].mesh.tagged_faces[pr.slave[1]], dtype=int))
        out.append(bodies[k][1][local])
    return out


def _active(bodies, pairs, contact, names):
    """{pair: global ids of the active slave nodes} of one row's engine contact results."""
    out = {}
    for q, pr, c in zip(names, pairs, contact):
        local = np.asarray(c.nodes, dtype=int)
        on = (np.asarray(c.state) > 0) if hasattr(c, "state") else np.isin(local, np.asarray(c.active, dtype=int))
        out[q] = bodies[int(pr.slave[0])][1][local[on]]
    return out


def _motion(pair_obj):
    m = pair_obj.master
    return np.zeros(3) if getattr(m, "prescribed_displacement", None) is None else np.asarray(
        m.prescribed_displacement, dtype=float)


def _solve_contact(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.contact3d import ContactConvergenceError, solve_frictionless_contact_3d
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    if sliding(p) == "large":
        return _solve_large(doc, mesh, route, built, t_mesh, verbose)
    if frictional(next(iter(doc.si["physics"].values()))):
        return _solve_friction(doc, mesh, route, built, t_mesh, verbose)
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    bodies, elastic, pairs, fixed, by_key, axes, rigid, _load_mesh = contact_inputs(doc, mesh, built, route)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = f"{path}: the contact solve is not finite; check youngs_modulus, the loads and the displacements"
    try:
        solved = _contact_solve(doc, path, lambda: solve_frictionless_contact_3d(elastic, pairs))
    except DocumentError:
        raise
    except ContactConvergenceError as exc:
        _refuse(f"{path}.contact: the active set of the contact solve does not settle ({exc}); a body that slides "
                "far or a surface much coarser than the other causes this: refine the mesh or move less",
                f"{path}.contact", "E-DOMAIN")
    except ValueError as exc:
        text = str(exc)
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        raise DocumentError(f"{path}.contact: the contact solve failed: {text}", path=f"{path}.contact",
                            code="E-CONTRACT") from exc
    t_solve = time.perf_counter() - t0
    result = Contact3DRunResult(doc, mesh, solved, bodies, pairs, rigid, route, by_key, axes,
                                {"mesh": t_mesh, "solve": t_solve}, built, elastic)
    if rigid:
        names = list(p["contact"])
        ids = dict(zip(names, _slave_ids(bodies, elastic, pairs)))
        _edge_notes(doc, path, mesh, rigid, [(result.solid.displacement, {q: _motion(pr) for q, pr in zip(names, pairs)},
                                              _active(bodies, pairs, solved.contact, names))], ids, False)
    with np.errstate(over="ignore", invalid="ignore"):
        if not all(np.isfinite(np.asarray(a, dtype=float)).all() for a in result.arrays().values()):
            _refuse(nonfinite, path, "E-DOMAIN")
    forces = ", ".join(f"{pair} {np.linalg.norm(c.contact_force):.12g} N"
                       for pair, c in zip(p["contact"], solved.contact))
    printed = [doc.summary(), f"active-set iterations {solved.iterations}; contact force {forces}; "
                              f"maximum_displacement {result.maximum_displacement:.12g} m",
               *m3.rounding_lines(m3.rounding_summary([]))]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def _solve_friction(doc, mesh, route, built, t_mesh, verbose):
    import re
    from galerkin.contact3d import ContactConvergenceError, solve_frictional_contact_3d
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    factors, rows = contact_rows(p)
    bodies, steps, pairs, fixed, by_key, axes, rigid, _load_mesh = contact_inputs(doc, mesh, built, route, factors,
                                                                                  rows)
    mu = friction_coefficients(p)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = f"{path}: the contact solve is not finite; check youngs_modulus, the loads and the displacements"
    try:
        solved = _contact_solve(doc, path, lambda: solve_frictional_contact_3d(steps, friction_coefficient=mu))
    except DocumentError:
        raise
    except ContactConvergenceError as exc:
        found = re.match(r"step (\d+)", str(exc))
        at = f" at load factor {factors[int(found.group(1))]:.12g}" if found else ""
        _refuse(f"{path}.contact: the frictional contact solve does not settle{at} ({exc}); a body that slides far, "
                "a surface much coarser than the other or a large step of the load path causes this: refine the mesh "
                "or add load factors", f"{path}.contact", "E-DOMAIN")
    except ValueError as exc:
        text = str(exc)
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        raise DocumentError(f"{path}.contact: the contact solve failed: {text}", path=f"{path}.contact",
                            code="E-CONTRACT") from exc
    t_solve = time.perf_counter() - t0
    result = FrictionalContact3DRunResult(doc, mesh, solved, bodies, pairs, rigid, route, by_key, axes,
                                          {"mesh": t_mesh, "solve": t_solve}, built, factors, steps[-1].bodies)
    if rigid:
        names = list(p["contact"])
        ids = dict(zip(names, _slave_ids(bodies, steps[0].bodies, pairs)))
        _edge_notes(doc, path, mesh, rigid, [(h.displacement, {q: _motion(pr) for q, pr in zip(names, st.contact_pairs)},
                                              _active(bodies, pairs, e.contact, names))
                                             for h, st, e in zip(result.history, steps, solved.steps)], ids, False)
    with np.errstate(over="ignore", invalid="ignore"):
        if not all(np.isfinite(np.asarray(a, dtype=float)).all() for a in result.arrays().values()):
            _refuse(nonfinite, path, "E-DOMAIN")
    last = solved.steps[-1]
    forces = ", ".join(f"{pair} {np.linalg.norm(c.contact_force):.12g} N" for pair, c in zip(p["contact"], last.contact))
    printed = [doc.summary(), f"load factors {len(factors)}; Newton iterations "
                              f"{[int(s.iterations) for s in solved.steps]}; contact force at the end {forces}; "
                              f"maximum_displacement {result.maximum_displacement:.12g} m",
               *m3.rounding_lines(m3.rounding_summary([]))]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


def _path_result(doc, mesh, solved, bodies, pairs, rigid, route, by_key, axes, timings, built, factors, rows, steps):
    """The result of a large-sliding path, or of its converged rows (``solved`` then has fewer steps), with the
    surface-edge check of those rows."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    n = len(solved.steps)
    moved = {pair: np.array([rows[k][1].get(pair, np.zeros(3)) for k in range(n)], dtype=float)
             for pair in p["contact"]}
    slave_nodes = {}
    for pair, pr in zip(p["contact"], pairs):
        k = int(pr.slave[0])
        local = np.unique(np.asarray(steps[0].bodies[k].mesh.tagged_faces[pr.slave[1]], dtype=int))
        slave_nodes[pair] = bodies[k][1][local]
    result = ContactPath3DRunResult(doc, mesh, solved, bodies, pairs, rigid, route, by_key, axes, timings, built,
                                    factors[:n], moved, slave_nodes)
    if rigid:
        names = list(p["contact"])
        _edge_notes(doc, path, mesh, rigid, [(h.displacement, {q: _motion(pr) for q, pr in zip(names, st.contact_pairs)},
                                              _active(bodies, pairs, e.contact, names))
                                             for h, st, e in zip(result.history, steps, solved.steps)], slave_nodes, True)
    return result


def path_rows(factors, translation) -> list:
    """[(load factor, {pair: absolute rigid translation})] per row of the path."""
    return [(float(f), {pair: np.asarray(rows[k], dtype=float) for pair, rows in translation.items()})
            for k, f in enumerate(factors)]


def _solve_large(doc, mesh, route, built, t_mesh, verbose):
    import re
    from galerkin.contact3d import (ContactConvergenceError, solve_large_sliding_contact_3d,
                                    solve_large_sliding_frictional_contact_3d)
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    t0 = time.perf_counter()
    factors, rows = contact_rows(p)
    bodies, steps, pairs, fixed, by_key, axes, rigid, _load_mesh = contact_inputs(doc, mesh, built, route, factors,
                                                                                  rows)
    friction = frictional(p)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = f"{path}: the contact solve is not finite; check youngs_modulus, the loads and the displacements"
    if friction:
        mu = friction_coefficients(p)
        solve = (lambda: solve_large_sliding_frictional_contact_3d(steps, friction_coefficient=mu))
    else:
        solve = (lambda: solve_large_sliding_contact_3d(steps))
    try:
        solved = _contact_solve(doc, path, solve)
    except DocumentError:
        raise
    except ContactConvergenceError as exc:
        found = re.match(r"step (\d+)", str(exc))
        row = int(found.group(1)) if found else None
        at = f" at row {row} (load factor {factors[row]:.12g})" if found else ""
        if getattr(exc, "result", None) is None:
            _refuse(f"{path}.contact: the large-sliding contact solve does not settle{at} ({exc}); no row settled, so "
                    "the run gives no result; a long row of the path, a surface much coarser than the other, a "
                    "contact that jumps across a facet or two bodies of very different stiffness (a ratio above about "
                    "1e3) causes this: add rows (press in several), refine the mesh, or bring the stiffnesses closer",
                    f"{path}.contact", "E-DOMAIN")
        partial = _path_result(doc, mesh, exc.result, bodies, pairs, rigid, route, by_key, axes,
                               {"mesh": t_mesh, "solve": time.perf_counter() - t0}, built, factors, rows, steps)
        stop = PathStoppedError(
            f"{path}.contact: the path stopped{at} ({exc}); the converged rows 0 to {row - 1} are kept with this error "
            "(error.partial; simcase run saves them); a long row of the path, a surface much coarser than the other, "
            "a contact that jumps across a facet or two bodies of very different stiffness (a ratio above about 1e3) "
            "causes this: add rows (a shorter step per row), refine the mesh, or bring the stiffnesses closer",
            path=f"{path}.contact", code="E-PATH-STOPPED")
        from .thermal import log_lines_03
        printed = [doc.summary(), f"rows {row} of {len(factors)} converged; stopped{at}: {exc}"]
        partial.log = log_lines_03(doc, printed)
        if verbose:
            print("\n".join(printed))
        partial.stopped = (row, len(factors))                 # the row that did not settle, of how many
        partial.summary()
        stop.partial = partial
        raise stop from exc
    except ValueError as exc:
        text = str(exc)
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        raise DocumentError(f"{path}.contact: the contact solve failed: {text}", path=f"{path}.contact",
                            code="E-CONTRACT") from exc
    t_solve = time.perf_counter() - t0
    result = _path_result(doc, mesh, solved, bodies, pairs, rigid, route, by_key, axes,
                          {"mesh": t_mesh, "solve": t_solve}, built, factors, rows, steps)
    with np.errstate(over="ignore", invalid="ignore"):
        if not all(np.isfinite(np.asarray(a, dtype=float)).all() for a in result.arrays().values()):
            _refuse(nonfinite, path, "E-DOMAIN")
    last = solved.steps[-1]
    forces = ", ".join(f"{pair} {np.linalg.norm(c.contact_force):.12g} N" for pair, c in zip(p["contact"], last.contact))
    printed = [doc.summary(), f"rows {len(factors)}; Newton iterations {[int(s.iterations) for s in solved.steps]}; "
                              f"contact force at the end {forces}; maximum_displacement "
                              f"{result.maximum_displacement:.12g} m"]
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- results

class _NonlinearResult:
    """What the result types of this kind share: the mesh arrays, the reactions by name, the saved files."""

    save = m3._SolidResult.save

    def _base(self, doc, mesh, solid, route, by_key, axes, timings, built, quadratic):
        self.doc = doc
        self.mesh = mesh
        self.solid = solid
        self.route = route
        self.supports = by_key
        self.axes = axes
        self.timings = timings
        self.built = built
        self.quadratic = quadratic
        self.log = []
        self._forces = None

    @property
    def node_coordinates(self):
        return np.asarray(self.mesh.nodes if self.quadratic is None else self.quadratic.nodes, dtype=float)

    @property
    def tetrahedra(self):
        return np.asarray(self.mesh.tets if self.quadratic is None else self.quadratic.tets)

    @property
    def displacement(self):
        return self.solid.displacement

    @property
    def stress(self):
        return self.solid.stress

    @property
    def reaction_force(self):
        return self.solid.reaction_force

    @property
    def von_mises_stress(self):
        return m3.von_mises(self.solid.stress)

    @property
    def maximum_displacement_node(self) -> int:
        return int(np.argmax(np.linalg.norm(np.asarray(self.solid.displacement), axis=1)))

    @property
    def maximum_displacement(self) -> float:
        return float(np.linalg.norm(np.asarray(self.solid.displacement), axis=1).max())   # the same |u| that picks the node

    def _by_name(self, reaction):
        faces = _faces_by_key(self.doc, self.mesh, self.built, self.axes, self.quadratic)
        if self.quadratic is None:
            return m3.support_forces(self.mesh.nodes, faces, self.axes, reaction)
        return m3.support_forces_p2(self.quadratic.nodes, faces, self.axes, reaction)

    def reaction_force_by_support(self) -> dict:
        """N: the reaction of each support and prescribed displacement at the last load factor, by name."""
        if self._forces is None:
            self._forces = self._by_name(self.solid.reaction_force)
        return {key: f.copy() for key, f in self._forces.items()}

    def _dofs(self):
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        return (np.array([n for n, _ in dofs], dtype=np.int64), np.array([c for _, c in dofs], dtype=np.int64))

    def _mesh_arrays(self):
        ids, comps = self._dofs()
        return {"node_coordinates": self.node_coordinates, "tetrahedra": np.asarray(self.tetrahedra, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64)}, ids, comps

    def _envelope(self, physics_type, fields_spec, arrays):
        from . import results_common
        vo = results_common.value_object
        fields = {k: {"quantity": fields_spec[k][0], "location": fields_spec[k][1], "time_axis": fields_spec[k][2],
                      "shape": list(a.shape), "components": fields_spec[k][3]} for k, a in arrays.items()}
        maps = results_common.field_maps(fields)
        doc = self.doc
        name, _p = next(iter(doc.si["physics"].items()))
        materials = doc.si["materials"]
        table = t3._region_materials(doc, self.mesh)
        vol = self.mesh.volumes()
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": physics_type,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"],
                                                                          self.timings["solve"])),
                  **maps,
                  "mesh_route": self.route,
                  "region_names": list(self.mesh.region_names),
                  "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(self.mesh.regions == i)),
                                  "volume": vo(float(vol[self.mesh.regions == i].sum()), "volume")}
                              for i, r in enumerate(self.mesh.region_names)},
                  "materials": results_common.material_summary(materials),
                  "reaction_sign": REACTION_SIGN,
                  "mesh": {"nodes": int(self.mesh.num_nodes), "tetrahedra": int(self.mesh.num_tets),
                           "boundary_tags": sorted(self.mesh.tagged_faces)},
                  "study": {"type": "single"}}
        if self.quadratic is not None:
            result["element_order"] = 2
            result["mesh"]["quadratic_nodes"] = int(self.quadratic.num_nodes)
        elif "element_order" in _p:
            result["element_order"] = int(_p["element_order"])
        return result

    def _loads_summary(self, result):
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        _name, p = next(iter(self.doc.si["physics"].items()))
        result["supports"] = dict(p.get("supports") or {})
        result["prescribed_displacement"] = {k: {c: vo(float(v), "prescribed_displacement") for c, v in comps.items()}
                                             for k, comps in (p.get("prescribed_displacement") or {}).items()}
        result["traction"] = {t: ta(v, "traction") for t, v in (p.get("traction") or {}).items()}
        if self.result_format == RESULT_FORMAT_PLASTIC:
            result["gauge_pressure"] = {t: vo(v, "gauge_pressure") for t, v in (p.get("gauge_pressure") or {}).items()}
        body = p.get("body_force_density")
        result["body_force_density"] = None if body is None else ta(body, "body_force_density")

    def _solid_summary(self, result, arrays):
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        i = self.maximum_displacement_node
        result["maximum_displacement"] = vo(self.maximum_displacement, "maximum_displacement")
        result["maximum_displacement_node"] = i
        result["maximum_displacement_position"] = ta(self.node_coordinates[i], "position")
        vm = self.von_mises_stress
        result["maximum_von_mises_stress_by_region"] = {
            r: vo(float(vm[self.mesh.regions == j].max(initial=0.0)), "maximum_von_mises_stress")
            for j, r in enumerate(self.mesh.region_names)}
        result["reaction_force_by_support"] = {key: ta(v, "reaction_force")
                                               for key, v in self.reaction_force_by_support().items()}
        reaction = np.asarray(self.solid.reaction_force)
        free = np.ones(np.asarray(self.solid.residual_force).shape, dtype=bool)
        free[arrays["prescribed_node_ids"], arrays["prescribed_components"]] = False
        residual = np.asarray(self.solid.residual_force)
        result["reaction_force"] = ta(reaction.sum(axis=0), "reaction_force")
        result["maximum_residual_force"] = vo(float(np.abs(residual[free]).max(initial=0.0)), "maximum_residual_force")


class Plasticity3DRunResult(_NonlinearResult):
    """The result of a ``mechanics.plasticity3d`` run: the mesh, galerkin's ``J2Plasticity3DResult`` and the
    route. Per-tetrahedron values are galerkin's (means of the four points on ten-node tetrahedra)."""

    result_format = RESULT_FORMAT_PLASTIC

    def __init__(self, doc, mesh, solid, route, by_key, axes, timings, built=None, quadratic=None):
        self._base(doc, mesh, solid, route, by_key, axes, timings, built, quadratic)
        self.locking = self.step_error = None

    @property
    def field_layout(self):
        return FIELD_LAYOUT_PLASTIC if self.quadratic is None else FIELD_LAYOUT_PLASTIC_P2

    @property
    def plastic_strain(self):
        return self.solid.plastic_strain

    @property
    def equivalent_plastic_strain(self):
        return self.solid.equivalent_plastic_strain

    @property
    def load_factor(self):
        return self.solid.load_factor

    def _model_arrays(self) -> dict:
        return {"back_stress": np.asarray(self.solid.back_stress, dtype=float)}

    def arrays(self) -> dict:
        out, ids, comps = self._mesh_arrays()
        s = self.solid
        out.update({"load_factor": np.asarray(s.load_factor, dtype=float),
                    "displacement": np.asarray(s.displacement_history, dtype=float),
                    "reaction_force": np.asarray(s.reaction_force_history, dtype=float),
                    "equivalent_plastic_strain": np.asarray(s.equivalent_plastic_strain_history, dtype=float),
                    "strain": np.asarray(s.strain, dtype=float),
                    "stress": np.asarray(s.stress, dtype=float),
                    "plastic_strain": np.asarray(s.plastic_strain, dtype=float),
                    **self._model_arrays(),
                    "von_mises_stress": np.asarray(self.von_mises_stress, dtype=float),
                    "residual_force": np.asarray(s.residual_force, dtype=float),
                    "applied_force": np.asarray(s.applied_force, dtype=float),
                    "prescribed_node_ids": ids, "prescribed_components": comps})
        return out

    def summary(self) -> dict:
        return self._summary(PLASTIC_FIELDS)

    def _summary(self, fields) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        arrays = self.arrays()
        result = self._envelope(PLASTIC, fields, arrays)
        self._loads_summary(result)
        s = self.solid
        _name, p = next(iter(self.doc.si["physics"].items()))
        names = tuple(s.load_case_names)
        result["load_factors"] = plastic_models.case_factors(p) if names else load_factors(p)
        result["hardening_taken_as_zero"] = hardening_defaults(self.doc, self.mesh)
        self._solid_summary(result, arrays)
        ep = np.asarray(s.equivalent_plastic_strain, dtype=float)
        result["maximum_equivalent_plastic_strain"] = vo(float(ep.max(initial=0.0)), "maximum_equivalent_plastic_strain")
        result["yielded_tetrahedra"] = int(np.count_nonzero(ep > 0))
        if self.locking is not None:
            result["p1_locking"] = dict(self.locking)
        if self.step_error is not None:
            result["load_step_error"] = dict(self.step_error)
        steps = []
        for k, factor in enumerate(np.asarray(s.load_factor, dtype=float)):
            forces = self._by_name(np.asarray(s.reaction_force_history)[k])
            steps.append({"load_factor": ({name: vo(float(f), "load_factor") for name, f in zip(names, factor)} if names
                                          else vo(float(factor), "load_factor")),
                          "newton_updates": max(len(s.residual_history[k]) - 1, 0),
                          "maximum_equivalent_plastic_strain": vo(float(np.max(
                              np.asarray(s.equivalent_plastic_strain_history)[k], initial=0.0)),
                              "maximum_equivalent_plastic_strain"),
                          "reaction_force_by_support": {key: ta(v, "reaction_force") for key, v in forces.items()}})
        result["steps"] = steps
        results_common.dumps_summary(result)
        return result


class PlasticModel3DRunResult(Plasticity3DRunResult):
    """The result of a ``mechanics.plasticity3d`` run with the Chaboche or Drucker-Prager model, or along
    ``load_cases``: ``solid`` is the result of galerkin's solve of the model."""

    result_format = RESULT_FORMAT_PLASTIC_MODELS

    @property
    def _entry(self):
        return next(iter(self.doc.si["physics"].values()))

    @property
    def model(self) -> str:
        return plastic_models.model(self._entry)

    @property
    def load_case_names(self) -> tuple:
        return tuple(self.solid.load_case_names)

    @property
    def field_layout(self):
        return _model_layout(self._entry, 1 if self.quadratic is None else 2)

    def _model_arrays(self) -> dict:
        s = self.solid
        if self.model == "drucker_prager":
            return {"cohesion": np.asarray(s.cohesion, dtype=float), "apex_points": np.asarray(s.apex_points, dtype=np.int64)}
        return super()._model_arrays()

    def arrays(self) -> dict:
        out = super().arrays()
        if self.load_case_names:
            out["load_step"] = np.arange(1, len(self.solid.load_factor) + 1, dtype=np.int64)
        return out

    def summary(self) -> dict:
        fields = PLASTIC_CASE_FIELDS if self.load_case_names else PLASTIC_MODEL_FIELDS
        return self._summary({**fields, **(BACK_STRESSES if self.model == "chaboche" else {})})

    def _loads_summary(self, result):
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        p = self._entry
        result["model"] = {"type": self.model, **({"cone": plastic_models.cone(p)} if self.model == "drucker_prager" else {})}

        def loads(entry):
            body = entry.get("body_force_density")
            return {"prescribed_displacement": {k: {c: vo(float(v), "prescribed_displacement") for c, v in comps.items()}
                                                for k, comps in (entry.get("prescribed_displacement") or {}).items()},
                    "traction": {t: ta(v, "traction") for t, v in (entry.get("traction") or {}).items()},
                    "gauge_pressure": {t: vo(v, "gauge_pressure") for t, v in (entry.get("gauge_pressure") or {}).items()},
                    "body_force_density": None if body is None else ta(body, "body_force_density")}
        result["supports"] = dict(p.get("supports") or {})
        if self.load_case_names:
            result["load_case_names"] = list(self.load_case_names)
            result["load_cases"] = {name: loads(case) for name, case in p["load_cases"].items()}
        else:
            result.update(loads(p))


def _model_layout(p, order) -> str:
    return (f"plasticity3d-{plastic_models.model(p).replace('_', '-')}{'-load-cases' if p.get('load_cases') is not None else ''}"
            f"-p{order}-node-tet-regions-v1")


class Hyperelasticity3DRunResult(_NonlinearResult):
    """The result of a ``mechanics.hyperelasticity3d`` run: the mesh, galerkin's ``NeoHookean3DResult`` and the
    route. ``stress`` is the Cauchy stress (galerkin's ``cauchy_stress``)."""

    result_format = RESULT_FORMAT_HYPER

    def __init__(self, doc, mesh, solid, route, by_key, axes, timings, built=None, quadratic=None):
        self._base(doc, mesh, solid, route, by_key, axes, timings, built, quadratic)

    @property
    def field_layout(self):
        return FIELD_LAYOUT_HYPER if self.quadratic is None else FIELD_LAYOUT_HYPER_P2

    @property
    def stress(self):
        return self.solid.cauchy_stress

    @property
    def von_mises_stress(self):
        return m3.von_mises(self.solid.cauchy_stress)

    @property
    def volume_ratio(self):
        return self.solid.jacobian

    @property
    def strain_energy(self) -> float:
        return float(self.solid.strain_energy)

    @property
    def equilibrium_stability(self) -> str:
        """Whether the body would stay in the state at load factor 1: "stable", "unstable" or "not checked"."""
        return {None: "not checked", 0: "stable"}.get(self.solid.unstable_modes, "unstable")

    @property
    def load_factor(self):
        return self.solid.load_factor

    def arrays(self) -> dict:
        out, ids, comps = self._mesh_arrays()
        s = self.solid
        out.update({"load_factor": np.asarray(s.load_factor, dtype=float),
                    "displacement": np.asarray(s.displacement_history, dtype=float),
                    "strain_energy": np.asarray(s.strain_energy_history, dtype=float),
                    "deformation_gradient": np.asarray(s.deformation_gradient, dtype=float),
                    "volume_ratio": np.asarray(s.jacobian, dtype=float),
                    "stress": np.asarray(s.cauchy_stress, dtype=float),
                    "first_piola_kirchhoff_stress": np.asarray(s.first_piola_kirchhoff_stress, dtype=float),
                    "second_piola_kirchhoff_stress": np.asarray(s.second_piola_kirchhoff_stress, dtype=float),
                    "von_mises_stress": np.asarray(self.von_mises_stress, dtype=float),
                    "strain_energy_density": np.asarray(s.strain_energy_density, dtype=float),
                    "applied_force": np.asarray(s.applied_force, dtype=float),
                    "reaction_force": np.asarray(s.reaction_force, dtype=float),
                    "residual_force": np.asarray(s.residual_force, dtype=float),
                    "prescribed_node_ids": ids, "prescribed_components": comps})
        return out

    def summary(self) -> dict:
        from . import results_common
        vo = results_common.value_object
        arrays = self.arrays()
        result = self._envelope(HYPER, HYPER_FIELDS, arrays)
        self._loads_summary(result)
        s = self.solid
        _name, p = next(iter(self.doc.si["physics"].items()))
        steps = hyper_steps(p)
        result["load_steps"] = steps if isinstance(steps, int) else len(steps)
        result["load_factors"] = [float(f) for f in (np.arange(1, steps + 1) / steps if isinstance(steps, int)
                                                     else steps)]
        if p.get("model") is not None:
            result["model"] = copy.deepcopy(p["model"])
        self._solid_summary(result, arrays)
        result["strain_energy"] = vo(float(s.strain_energy), "strain_energy")
        result["minimum_volume_ratio"] = vo(float(np.min(s.jacobian)), "minimum_volume_ratio")
        result["maximum_volume_ratio"] = vo(float(np.max(s.jacobian)), "maximum_volume_ratio")
        result["equilibrium_stability"] = self.equilibrium_stability
        if s.unstable_modes is None:
            result["equilibrium_stability_unknown"] = s.stability_unknown
        result["steps"] = [{"load_factor": vo(float(f), "load_factor"),
                            "newton_updates": max(len(s.residual_history[k]) - 1, 0),
                            "strain_energy": vo(float(s.strain_energy_history[k]), "strain_energy")}
                           for k, f in enumerate(np.asarray(s.load_factor, dtype=float))]
        results_common.dumps_summary(result)
        return result


class _Mapped:
    """The engine's per-body arrays on the document mesh's node and tetrahedron order."""

    def __init__(self, mesh, solved, bodies):
        n, t = mesh.num_nodes, mesh.num_tets
        self.displacement = np.zeros((n, 3))
        self.applied_force = np.zeros((n, 3))
        self.reaction_force = np.zeros((n, 3))
        self.contact_force = np.zeros((n, 3))
        self.residual_force = np.zeros((n, 3))
        self.strain = np.zeros((t, 3, 3))
        self.stress = np.zeros((t, 3, 3))
        for k, (tets_k, nodes_k) in enumerate(bodies):
            self.displacement[nodes_k] = solved.displacement[k]
            self.applied_force[nodes_k] = solved.applied_force[k]
            self.reaction_force[nodes_k] = solved.reaction_force[k]
            self.contact_force[nodes_k] = solved.contact_force[k]
            self.strain[tets_k] = solved.strain[k]
            self.stress[tets_k] = solved.stress[k]


class Contact3DRunResult(_NonlinearResult):
    """The result of a ``mechanics.contact3d`` run: the mesh, galerkin's ``FrictionlessContact3DResult`` (per body,
    as ``engine``) mapped back to the mesh's nodes and tetrahedra, and the contact pairs."""

    result_format = RESULT_FORMAT_CONTACT
    field_layout = FIELD_LAYOUT_CONTACT

    def __init__(self, doc, mesh, solved, bodies, pairs, rigid, route, by_key, axes, timings, built=None, elastic=None):
        self._base(doc, mesh, _Mapped(mesh, solved, bodies), route, by_key, axes, timings, built, None)
        self.engine = solved
        self.bodies = bodies
        self.elastic = elastic                      # galerkin's bodies of the last step
        self.pairs = pairs
        self.rigid = rigid

    @property
    def contact(self):
        """galerkin's ``ContactSurface3DResult`` of each pair, in document order (slave-body node numbers)."""
        return self.engine.contact

    def contact_arrays(self):
        ids, pair_index, active, pressure, gap = [], [], [], [], []
        for k, (c, pr) in enumerate(zip(self.engine.contact, self.pairs)):
            nodes = self.bodies[pr.slave[0]][1]
            ids.append(nodes[np.asarray(c.nodes, dtype=int)])
            pair_index.append(np.full(len(c.nodes), k))
            active.append(np.isin(np.asarray(c.nodes), np.asarray(c.active)))
            pressure.append(np.asarray(c.contact_pressure, dtype=float))
            gap.append(np.asarray(c.gap, dtype=float))
        cat = (lambda parts, dtype: np.concatenate(parts).astype(dtype) if parts else np.zeros(0, dtype))
        return {"contact_node_ids": cat(ids, np.int64), "contact_pair_index": cat(pair_index, np.int64),
                "contact_active": cat(active, np.int8), "contact_pressure": cat(pressure, float),
                "gap": cat(gap, float)}

    def arrays(self) -> dict:
        out, ids, comps = self._mesh_arrays()
        s = self.solid
        out.update({"displacement": s.displacement, "strain": s.strain, "stress": s.stress,
                    "von_mises_stress": np.asarray(self.von_mises_stress, dtype=float),
                    "applied_force": s.applied_force, "reaction_force": s.reaction_force,
                    "contact_force": s.contact_force, **self.contact_arrays(),
                    "prescribed_node_ids": ids, "prescribed_components": comps})
        return out

    def summary(self) -> dict:
        from ._contact_checks import elements_to_edge
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        arrays = self.arrays()
        result = self._envelope(CONTACT, CONTACT_FIELDS, arrays)
        self._loads_summary(result)
        _name, p = next(iter(self.doc.si["physics"].items()))
        result["gauge_pressure"] = {t: vo(v, "gauge_pressure") for t, v in (p.get("gauge_pressure") or {}).items()}
        result["bodies"] = [sorted({self.mesh.region_names[r] for r in np.asarray(self.mesh.regions)[tets].tolist()})
                            for tets, _nodes in self.bodies]
        self._solid_summary(result, arrays)
        del result["maximum_residual_force"]          # the engine balances each body exactly; its imbalance instead
        s = self.solid
        result["force_imbalance"] = ta((s.applied_force + s.reaction_force + s.contact_force).sum(axis=0),
                                       "force_imbalance")
        result["rounding"] = m3.rounding_summary([])            # the contact solves make no estimate
        pairs = {}
        for (pair, entry), c, pr in zip(p["contact"].items(), self.engine.contact, self.pairs):
            pressure = np.asarray(c.contact_pressure, dtype=float)
            item = {"slave": entry["slave"], "slave_body": int(pr.slave[0])}
            if pair in self.rigid:
                nodes, tri, shape = self.rigid[pair]
                item["master"] = shape
                item["rigid_triangles"] = int(len(tri))
            else:
                item["master"] = entry["master"]
                item["master_body"] = int(pr.master[0])
            item.update({"contact_force": ta(np.asarray(c.contact_force, dtype=float), "contact_force"),
                         "contact_area": vo(float(c.contact_area), "contact_area"),
                         "maximum_contact_pressure": vo(float(pressure.max(initial=0.0)), "maximum_contact_pressure"),
                         "multiplier_nodes": int(len(c.nodes)), "active_nodes": int(len(c.active)),
                         "elements_to_edge": None if self.elastic is None else elements_to_edge(
                             self.elastic, pr, c, self.engine.displacement)})
            pairs[pair] = item
        result["contact"] = pairs
        result["active_set_iterations"] = int(self.engine.iterations)
        result["complementarity_residual"] = float(self.engine.complementarity_residual)   # N m
        results_common.dumps_summary(result)
        return result


class FrictionalContact3DRunResult(Contact3DRunResult):
    """The result of a frictional ``mechanics.contact3d`` run: galerkin's ``FrictionalContact3DResult`` (as
    ``engine``), its last step mapped back to the mesh (``solid``), every step mapped (``history``) and the load
    factors."""

    result_format = RESULT_FORMAT_FRICTION
    field_layout = FIELD_LAYOUT_FRICTION

    def __init__(self, doc, mesh, solved, bodies, pairs, rigid, route, by_key, axes, timings, built, factors,
                 elastic=None):
        self.history = [_Mapped(mesh, step, bodies) for step in solved.steps]
        self._base(doc, mesh, self.history[-1], route, by_key, axes, timings, built, None)
        self.engine = solved
        self.bodies = bodies
        self.elastic = elastic                      # galerkin's bodies of the last step
        self.pairs = pairs
        self.rigid = rigid
        self.factors = [float(f) for f in factors]

    @property
    def contact(self):
        """galerkin's ``FrictionalContactSurface3DResult`` of each pair at the last load factor, in document order."""
        return self.engine.steps[-1].contact

    @property
    def load_factor(self):
        return np.asarray(self.factors, dtype=float)

    def contact_arrays(self):
        parts = {k: [] for k in ("ids", "pair", "state", "pressure", "gap", "normal", "traction", "slip")}
        for k, (c, pr) in enumerate(zip(self.contact, self.pairs)):
            nodes = self.bodies[pr.slave[0]][1]
            parts["ids"].append(nodes[np.asarray(c.nodes, dtype=int)])
            parts["pair"].append(np.full(len(c.nodes), k))
            parts["state"].append(np.asarray(c.state))
            parts["pressure"].append(np.asarray(c.contact_pressure, dtype=float))
            parts["gap"].append(np.asarray(c.gap, dtype=float))
            parts["normal"].append(np.asarray(c.normal, dtype=float).reshape(-1, 3))
            parts["traction"].append(np.asarray(c.tangential_traction, dtype=float).reshape(-1, 3))
            parts["slip"].append(np.asarray(c.slip, dtype=float).reshape(-1, 3))

        def cat(key, dtype, shape=(0,)):
            return np.concatenate(parts[key]).astype(dtype) if parts[key] else np.zeros(shape, dtype)
        state = cat("state", np.int8)
        return {"contact_node_ids": cat("ids", np.int64), "contact_pair_index": cat("pair", np.int64),
                "contact_active": (state > 0).astype(np.int8), "contact_state": state,
                "contact_pressure": cat("pressure", float), "gap": cat("gap", float),
                "contact_normal": cat("normal", float, (0, 3)), "tangential_traction": cat("traction", float, (0, 3)),
                "slip": cat("slip", float, (0, 3))}

    def arrays(self) -> dict:
        out, ids, comps = self._mesh_arrays()
        s = self.solid
        out.update({"load_factor": self.load_factor,
                    "displacement": np.array([h.displacement for h in self.history]),
                    "reaction_force": np.array([h.reaction_force for h in self.history]),
                    "strain": s.strain, "stress": s.stress,
                    "von_mises_stress": np.asarray(self.von_mises_stress, dtype=float),
                    "applied_force": s.applied_force, "contact_force": s.contact_force, **self.contact_arrays(),
                    "prescribed_node_ids": ids, "prescribed_components": comps})
        return out

    def summary(self) -> dict:
        from ._contact_checks import elements_to_edge
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        arrays = self.arrays()
        result = self._envelope(CONTACT, FRICTION_FIELDS, arrays)
        self._loads_summary(result)
        _name, p = next(iter(self.doc.si["physics"].items()))
        result["gauge_pressure"] = {t: vo(v, "gauge_pressure") for t, v in (p.get("gauge_pressure") or {}).items()}
        result["bodies"] = [sorted({self.mesh.region_names[r] for r in np.asarray(self.mesh.regions)[tets].tolist()})
                            for tets, _nodes in self.bodies]
        result["load_factors"] = list(self.factors)
        self._solid_summary(result, arrays)
        del result["maximum_residual_force"]
        s = self.solid
        result["force_imbalance"] = ta((s.applied_force + s.reaction_force + s.contact_force).sum(axis=0),
                                       "force_imbalance")
        result["rounding"] = m3.rounding_summary([])            # the contact solves make no estimate
        mu = friction_coefficients(p)
        pairs = {}
        for (pair, entry), c, pr, coefficient in zip(p["contact"].items(), self.contact, self.pairs, mu):
            pressure = np.asarray(c.contact_pressure, dtype=float)
            state = np.asarray(c.state)
            item = {"slave": entry["slave"], "slave_body": int(pr.slave[0]),
                    "friction_coefficient": vo(coefficient, "friction_coefficient")}
            if pair in self.rigid:
                nodes, tri, shape = self.rigid[pair]
                item["master"] = shape
                item["rigid_triangles"] = int(len(tri))
            else:
                item["master"] = entry["master"]
                item["master_body"] = int(pr.master[0])
            traction = np.linalg.norm(np.asarray(c.tangential_traction, dtype=float).reshape(-1, 3), axis=1)
            item.update({"contact_force": ta(np.asarray(c.contact_force, dtype=float), "contact_force"),
                         "contact_area": vo(float(c.contact_area), "contact_area"),
                         "stick_area": vo(float(c.stick_area), "contact_area"),
                         "maximum_contact_pressure": vo(float(pressure.max(initial=0.0)), "maximum_contact_pressure"),
                         "maximum_tangential_traction": vo(float(traction.max(initial=0.0)),
                                                           "maximum_contact_pressure"),
                         "multiplier_nodes": int(len(c.nodes)), "active_nodes": int(np.count_nonzero(state > 0)),
                         "elements_to_edge": None if self.elastic is None else elements_to_edge(
                             self.elastic, pr, c, self.engine.steps[-1].displacement),
                         "stick_nodes": int(np.count_nonzero(state == 1)),
                         "slip_nodes": int(np.count_nonzero(state == 2))})
            pairs[pair] = item
        result["contact"] = pairs
        result["steps"] = [{"load_factor": vo(f, "load_factor"), "newton_iterations": int(step.iterations),
                            "complementarity_residual": float(step.complementarity_residual),
                            "contact": {pair: {"contact_force": ta(np.asarray(c.contact_force, dtype=float),
                                                                   "contact_force"),
                                               "stick_nodes": int(np.count_nonzero(np.asarray(c.state) == 1)),
                                               "slip_nodes": int(np.count_nonzero(np.asarray(c.state) == 2))}
                                        for pair, c in zip(p["contact"], step.contact)}}
                           for f, step in zip(self.factors, self.engine.steps)]
        results_common.dumps_summary(result)
        return result


class ContactPath3DRunResult(Contact3DRunResult):
    """The result of a large-sliding ``mechanics.contact3d`` run: galerkin's ``LargeSlidingContact3DResult`` or
    ``LargeSlidingFrictionalContact3DResult`` (as ``engine``), every row of the path mapped back to the mesh
    (``history``; ``solid`` is the last row), the rows' load factors and each pair's rigid translation per row."""

    #: (row, rows) of a path that stopped at that row: the result is then of the rows before it
    stopped = None

    def __init__(self, doc, mesh, solved, bodies, pairs, rigid, route, by_key, axes, timings, built, factors,
                 translations, slave_nodes):
        self.history = [_Mapped(mesh, step, bodies) for step in solved.steps]
        self._base(doc, mesh, self.history[-1], route, by_key, axes, timings, built, None)
        self.engine = solved
        self.bodies = bodies
        self.pairs = pairs
        self.rigid = rigid
        self.factors = [float(f) for f in factors]
        self.translations = translations            # {pair: (rows, 3)}, zeros for a pair the table does not move
        self.slave_nodes = slave_nodes              # {pair: global slave node ids}
        self.friction = hasattr(solved, "friction_coefficient")
        self.result_format = RESULT_FORMAT_PATH_FRICTION if self.friction else RESULT_FORMAT_PATH
        self.field_layout = FIELD_LAYOUT_PATH_FRICTION if self.friction else FIELD_LAYOUT_PATH

    @property
    def contact(self):
        """galerkin's contact surface results of each pair at the last row, in document order."""
        return self.engine.steps[-1].contact

    @property
    def load_factor(self):
        return np.asarray(self.factors, dtype=float)

    def _row_contact(self, step):
        """The contact fields of one row at every slave node of every pair (zero where the row pairs none)."""
        keys = ["paired", "active", "pressure", "gap"] + (["state", "normal", "traction", "increment", "slip"]
                                                          if self.friction else [])
        parts = {k: [] for k in keys}
        for (pair, nodes), c, pr in zip(self.slave_nodes.items(), step.contact, self.pairs):
            n = len(nodes)
            index = {int(v): i for i, v in enumerate(nodes)}
            where = np.array([index[int(v)] for v in self.bodies[pr.slave[0]][1][np.asarray(c.nodes, dtype=int)]],
                             dtype=int)
            row = {"paired": np.zeros(n, np.int8), "active": np.zeros(n, np.int8), "pressure": np.zeros(n),
                   "gap": np.zeros(n)}
            row["paired"][where] = 1
            row["pressure"][where] = np.asarray(c.contact_pressure, dtype=float)
            row["gap"][where] = np.asarray(c.gap, dtype=float)
            if self.friction:
                state = np.asarray(c.state)
                row["active"][where] = state > 0
                row["state"] = np.zeros(n, np.int8)
                row["state"][where] = state
                for key, name in (("normal", "normal"), ("traction", "tangential_traction"),
                                  ("increment", "slip_increment"), ("slip", "slip")):
                    row[key] = np.zeros((n, 3))
                    row[key][where] = np.asarray(getattr(c, name), dtype=float).reshape(-1, 3)
            else:
                row["active"][where] = np.isin(np.asarray(c.nodes), np.asarray(c.active))
            for k in keys:
                parts[k].append(row[k])
        return {k: np.concatenate(v) for k, v in parts.items()}

    def arrays(self) -> dict:
        out, ids, comps = self._mesh_arrays()
        rows = [self._row_contact(step) for step in self.engine.steps]
        stack = (lambda key, dtype: np.array([r[key] for r in rows]).astype(dtype))
        names = list(self.slave_nodes)
        out = {"load_factor": self.load_factor, **out,
               "translation": np.stack([self.translations[q] for q in names], axis=1),
               "displacement": np.array([h.displacement for h in self.history]),
               "strain": np.array([h.strain for h in self.history]),
               "stress": np.array([h.stress for h in self.history]),
               "von_mises_stress": np.array([np.asarray(m3.von_mises(h.stress), dtype=float) for h in self.history]),
               "applied_force": np.array([h.applied_force for h in self.history]),
               "reaction_force": np.array([h.reaction_force for h in self.history]),
               "contact_force": np.array([h.contact_force for h in self.history]),
               "contact_node_ids": np.concatenate([self.slave_nodes[q] for q in names]).astype(np.int64),
               "contact_pair_index": np.concatenate([np.full(len(self.slave_nodes[q]), i)
                                                     for i, q in enumerate(names)]).astype(np.int64),
               "contact_paired": stack("paired", np.int8), "contact_active": stack("active", np.int8),
               "contact_pressure": stack("pressure", float), "gap": stack("gap", float)}
        if self.friction:
            out.update({"contact_state": stack("state", np.int8), "contact_normal": stack("normal", float),
                        "tangential_traction": stack("traction", float), "slip_increment": stack("increment", float),
                        "slip": stack("slip", float)})
        out.update({"prescribed_node_ids": ids, "prescribed_components": comps})
        return out

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        arrays = self.arrays()
        result = self._envelope(CONTACT, _path_fields(self.friction), arrays)
        self._loads_summary(result)
        _name, p = next(iter(self.doc.si["physics"].items()))
        result["gauge_pressure"] = {t: vo(v, "gauge_pressure") for t, v in (p.get("gauge_pressure") or {}).items()}
        result["bodies"] = [sorted({self.mesh.region_names[r] for r in np.asarray(self.mesh.regions)[tets].tolist()})
                            for tets, _nodes in self.bodies]
        result["sliding"] = "large"
        result["load_factors"] = list(self.factors)
        if self.stopped is not None:                       # only a stopped path says so; a complete one is unchanged
            result["complete"] = False
            result["stopped"] = {"row": int(self.stopped[0]), "rows": int(self.stopped[1])}
        self._solid_summary(result, arrays)
        del result["maximum_residual_force"]
        s = self.solid
        result["force_imbalance"] = ta((s.applied_force + s.reaction_force + s.contact_force).sum(axis=0),
                                       "force_imbalance")
        mu = friction_coefficients(p) if self.friction else [None] * len(p["contact"])
        pairs = {}
        for (pair, entry), c, pr, coefficient in zip(p["contact"].items(), self.contact, self.pairs, mu):
            item = {"slave": entry["slave"], "slave_body": int(pr.slave[0])}
            if coefficient is not None:
                item["friction_coefficient"] = vo(coefficient, "friction_coefficient")
            if pair in self.rigid:
                _nodes, tri, shape = self.rigid[pair]
                item["master"] = shape
                item["rigid_triangles"] = int(len(tri))
            else:
                item["master"] = entry["master"]
                item["master_body"] = int(pr.master[0])
            pressure = np.asarray(c.contact_pressure, dtype=float)
            item.update({"contact_force": ta(np.asarray(c.contact_force, dtype=float), "contact_force"),
                         "contact_area": vo(float(c.contact_area), "contact_area"),
                         "maximum_contact_pressure": vo(float(pressure.max(initial=0.0)), "maximum_contact_pressure"),
                         "slave_nodes": int(len(self.slave_nodes[pair])), "multiplier_nodes": int(len(c.nodes))})
            if self.friction:
                state = np.asarray(c.state)
                traction = np.linalg.norm(np.asarray(c.tangential_traction, dtype=float).reshape(-1, 3), axis=1)
                item.update({"active_nodes": int(np.count_nonzero(state > 0)),
                             "stick_nodes": int(np.count_nonzero(state == 1)),
                             "slip_nodes": int(np.count_nonzero(state == 2)),
                             "stick_area": vo(float(c.stick_area), "contact_area"),
                             "maximum_tangential_traction": vo(float(traction.max(initial=0.0)),
                                                               "maximum_contact_pressure")})
            else:
                item["active_nodes"] = int(len(c.active))
            pairs[pair] = item
        result["contact"] = pairs

        def row_pair(pair, c, k):
            item = {"translation": ta(self.translations[pair][k], "translation"),
                    "contact_force": ta(np.asarray(c.contact_force, dtype=float), "contact_force"),
                    "contact_area": vo(float(c.contact_area), "contact_area"), "multiplier_nodes": int(len(c.nodes))}
            if self.friction:
                state = np.asarray(c.state)
                item.update({"stick_nodes": int(np.count_nonzero(state == 1)),
                             "slip_nodes": int(np.count_nonzero(state == 2))})
            else:
                item["active_nodes"] = int(len(c.active))
            return item
        result["steps"] = [{"load_factor": vo(f, "load_factor"), "newton_iterations": int(step.iterations),
                            "complementarity_residual": float(step.complementarity_residual),
                            "stopped_at_floor": bool(step.stopped_at_floor),
                            "fixed_topology": bool(step.fixed_topology),
                            "contact": {pair: row_pair(pair, c, k) for pair, c in zip(p["contact"], step.contact)}}
                           for k, (f, step) in enumerate(zip(self.factors, self.engine.steps))]
        results_common.dumps_summary(result)
        return result


def summary_contact3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    pairs = "; ".join(f"{pair}: {e['slave']} against " + (e["master"] if e.get("master") else
                                                           "rigid plane" if e.get("rigid_plane") else "rigid sphere")
                      for pair, e in p["contact"].items())
    if sliding(p) == "large":
        factors, translation = steps_table(p)
        friction = frictional(p)
        mu = (", ".join(f"{pair} {v:.12g}" for pair, v in zip(p["contact"], friction_coefficients(p)))
              if friction else None)
        moved = "; ".join(f"{pair} from {list(rows[0])} m to {list(rows[-1])} m" for pair, rows in translation.items())
        return "\n".join([
            f'{doc.si["name"]} (openphysics 0.3)',
            f"  physics {name}: {'Coulomb frictional' if friction else 'frictionless'} small-strain contact with large "
            f"sliding along {len(factors)} row(s), on a 3d component",
            f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_authored(doc, 'mesh.element_size')}",
            f"  supports {dict(p.get('supports') or {})}; prescribed_displacement "
            f"{ {k: dict(v) for k, v in (p.get('prescribed_displacement') or {}).items()} }",
            f"  contact {pairs}" + (f"; friction_coefficient {mu}" if mu else ""),
            f"  load factors {factors}" + (f"; rigid translation {moved}" if moved else ""),
            f"  result: {RESULT_FORMAT_PATH_FRICTION if friction else RESULT_FORMAT_PATH}; layout: "
            f"{FIELD_LAYOUT_PATH_FRICTION if friction else FIELD_LAYOUT_PATH}"])
    if frictional(p):
        mu = ", ".join(f"{pair} {v:.12g}" for pair, v in zip(p["contact"], friction_coefficients(p)))
        factors, translation = steps_table(p)
        return "\n".join([
            f'{doc.si["name"]} (openphysics 0.3)',
            f"  physics {name}: Coulomb frictional small-strain contact along {len(factors)} load factor(s), on a 3d "
            "component",
            f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
            f"{_authored(doc, 'mesh.element_size')}",
            f"  supports {dict(p.get('supports') or {})}; prescribed_displacement "
            f"{ {k: dict(v) for k, v in (p.get('prescribed_displacement') or {}).items()} }",
            f"  contact {pairs}; friction_coefficient {mu}",
            f"  load factors {factors}" + (f"; rigid translation of {sorted(translation)} per row" if translation
                                           else ""),
            f"  result: {RESULT_FORMAT_FRICTION}; layout: {FIELD_LAYOUT_FRICTION}"])
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: frictionless small-strain contact, on a 3d component",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}",
        f"  supports {dict(p.get('supports') or {})}; prescribed_displacement "
        f"{ {k: dict(v) for k, v in (p.get('prescribed_displacement') or {}).items()} }",
        f"  contact {pairs}",
        f"  result: {RESULT_FORMAT_CONTACT}; layout: {FIELD_LAYOUT_CONTACT}"])


def summary_hyperelasticity3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    steps = hyper_steps(p)
    return "\n".join([
        f'{doc.si["name"]} (openphysics 0.3)',
        f"  physics {name}: static large deformation of a compressible {model_words(p)} body under dead loads, in "
        f"{steps if isinstance(steps, int) else len(steps)} load step(s), on a 3d component",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}; element_order {m3.element_order(doc)}",
        f"  supports {dict(p.get('supports') or {})}; prescribed_displacement "
        f"{ {k: dict(v) for k, v in (p.get('prescribed_displacement') or {}).items()} }",
        f"  loads: {', '.join(k for k in ('traction', 'body_force_density') if p.get(k)) or 'none'} (nominal, dead); "
        "other exterior faces traction free",
        f"  result: {RESULT_FORMAT_HYPER}; layout: "
        f"{FIELD_LAYOUT_HYPER if m3.element_order(doc) == 1 else FIELD_LAYOUT_HYPER_P2}"])


def summary_plasticity3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    if _general_plastic(p):
        return _summary_plastic_model(doc, name, p, comp, route)
    factors = load_factors(p)
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: small-strain J2 plasticity along {len(factors)} load factor(s), on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}; element_order {m3.element_order(doc)}",
           f"  supports {dict(p.get('supports') or {})}; prescribed_displacement "
           f"{ {k: dict(v) for k, v in (p.get('prescribed_displacement') or {}).items()} }",
           f"  loads: {', '.join(k for k in ('traction', 'gauge_pressure', 'body_force_density') if p.get(k)) or 'none'}"
           "; other exterior faces traction free",
           f"  load factors {factors}",
           f"  result: {RESULT_FORMAT_PLASTIC}; layout: "
           f"{FIELD_LAYOUT_PLASTIC if m3.element_order(doc) == 1 else FIELD_LAYOUT_PLASTIC_P2}"]
    return "\n".join(out)


def _summary_plastic_model(doc, name, p, comp, route) -> str:
    from .thermal import _authored
    cases = p.get("load_cases")
    factors = {None: load_factors(p)} if cases is None else plastic_models.case_factors(p)
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: small-strain {plastic_models.words(p)} along {len(next(iter(factors.values())))} load factor(s)"
           f"{'' if cases is None else f' of {len(cases)} load case(s)'}, on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}; element_order {m3.element_order(doc)}",
           f"  supports {dict(p.get('supports') or {})}"]
    for case, values in factors.items():
        entry = p if case is None else cases[case]
        loads = ", ".join(key for key in plastic_models.CASE_LOADS if entry.get(key)) or "none"
        out.append(f"  {'loads' if case is None else f'load case {case}'}: {loads}; load factors {values}")
    out.append(f"  result: {RESULT_FORMAT_PLASTIC_MODELS}; layout: {_model_layout(p, m3.element_order(doc))}")
    return "\n".join(out)


# ============================================================================= finite-strain plasticity

FINITE = "mechanics.finite_strain_plasticity3d"
RESULT_FORMAT_FINITE = "mechanics.finite_strain_plasticity3d-result-v1"
FIELD_LAYOUT_FINITE = "finite-strain-plasticity3d-p1-node-tet-regions-v1"
FIELD_LAYOUT_FINITE_P2 = "finite-strain-plasticity3d-p2-node-tet-regions-v1"
#: the element order of a finite-strain document that gives none: linear tetrahedra lock under isochoric plastic flow
#: (the engine measured 20 % to 232 % pressure error on a thick sphere), so the default is ten-node tetrahedra
FINITE_DEFAULT_ORDER = 2
#: W-P1-LOCKING is raised at element_order 1 when a tetrahedron's equivalent plastic strain exceeds this many yield
#: strains (sigma_y / E of its material): plastic flow, which is isochoric, then dominates the elastic volume change
LOCKING_YIELD_STRAINS = 10.0
#: the table save() writes beside summary.json
FORCE_DISPLACEMENT_FILE = "force_displacement.csv"
FINITE_KEYS = PLASTIC_KEYS + ("isotropic_hardening_modulus",)
#: a void face lies on a cavity sphere when its vertices are within this fraction of the radius (the engine's rule)
CAVITY_TOLERANCE = 1e-8
FINITE_FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", None, ["x", "y", "z"]),
    "tetrahedra": (None, "tetrahedron_connectivity", None, None),
    "tetrahedron_regions": (None, "tetrahedra", None, None),
    "load_factor": ("load_factor", "load_steps", None, None),
    # at every converged load factor (the last row is the last converged factor)
    "displacement": ("displacement", "load_steps_nodes", "load_factor", ["x", "y", "z"]),
    "reaction_force": ("reaction_force", "load_steps_nodes", "load_factor", ["x", "y", "z"]),
    "equivalent_plastic_strain": ("equivalent_plastic_strain", "load_steps_tetrahedra", "load_factor", None),
    # at the last converged factor
    "deformation_gradient": ("deformation_gradient", "tetrahedra", None, [f"deformation_gradient_{c}" for c in _T]),
    "volume_ratio": ("volume_ratio", "tetrahedra", None, None),
    "stress": ("stress", "tetrahedra", None, [f"stress_{c}" for c in _T]),
    "first_piola_kirchhoff_stress": ("first_piola_kirchhoff_stress", "tetrahedra", None,
                                     [f"first_piola_kirchhoff_stress_{c}" for c in _T]),
    "von_mises_stress": ("von_mises_stress", "tetrahedra", None, None),
    "inverse_plastic_right_cauchy_green": ("inverse_plastic_right_cauchy_green", "tetrahedra", None,
                                           [f"inverse_plastic_right_cauchy_green_{c}" for c in _T]),
    "residual_force": ("residual_force", "nodes", None, ["x", "y", "z"]),
    "applied_force": ("applied_force", "nodes", None, ["x", "y", "z"]),
    "prescribed_node_ids": (None, "prescribed_dofs", None, None),
    "prescribed_components": (None, "prescribed_dofs", None, None),
}
_FINITE_BOUNDARY_KEYS = (("supports", "A support"), ("prescribed_displacement", "A prescribed displacement"),
                         ("traction", "A load"))


def _slots_finite():
    def extra(p, q, obj, refused):
        return [q("load_factors", "load_path_factor", ("SL", "TA"), required=True),
                {"pattern": f"{p}.element_order", "kind": "enum", "values": list(m3.ELEMENT_ORDERS),
                 "default": FINITE_DEFAULT_ORDER,
                 "default_reason": "absent: ten-node tetrahedra (linear tetrahedra lock under isochoric plastic flow)"},
                {"pattern": f"{p}.mean_dilatation", "kind": "bool", "default": True,
                 "default_reason": "absent: the mean-dilatation element on ten-node tetrahedra"},
                {"pattern": f"{p}.load_step_check", "kind": "bool", "default": False,
                 "default_reason": "absent: the path is not solved again with every load step halved"},
                {"pattern": f"{p}.curved_faces", "kind": "bool", "default": None,
                 "default_reason": "absent: curved at element_order 2 when the component has spherical cavities"}]
    keys = FINITE_KEYS + ("kinematic_hardening_modulus",)
    return _rows(FINITE, extra, {key: f"{FINITE} takes it from materials.<m>" for key in keys}
                 | {"gauge_pressure": f"a pressure follows the deforming face, which {FINITE} does not model; give a "
                                      "nominal traction (Pa of reference area)"})


def finite_order(doc) -> int:
    """``physics.<name>.element_order`` of a finite-strain document. The default (``FINITE_DEFAULT_ORDER``) lives in
    the slot table (``_slots_finite``), which fills ``doc.si`` before any kind code reads it."""
    _name, p = next(iter(doc.si["physics"].items()))
    return int(p["element_order"])


def cavities(doc) -> list:
    """``[(feature name, centre (3,) m, radius m)]``: the spheres of the component with material null, in order."""
    out = []
    for f in doc.component.features:
        if f.type == "sphere" and f.material is None:
            centre = np.array([f.data["cx"], f.data["cy"], f.data["cz"]], dtype=float) * 1e-12
            out.append((f.name, centre, float(f.data["r"]) * 1e-12))
    return out


def curved(doc) -> bool:
    """Whether the run curves the spherical cavities: the key, or absent, element_order 2 with a cavity."""
    _name, p = next(iter(doc.si["physics"].items()))
    if p.get("curved_faces") is not None:          # the slot table fills None when absent: "decide here"
        return bool(p["curved_faces"])
    return finite_order(doc) == 2 and bool(cavities(doc))


def validate_finite_plasticity3d(doc) -> None:
    from ._csv_names import check
    for entry_name, entry in ((doc.si or {}).get("physics") or {}).items():
        for key in ("supports", "prescribed_displacement"):     # force_displacement.csv: "<name>.mean_node_..."
            for boundary in (entry.get(key) or {}) if isinstance(entry, dict) else ():
                check(boundary, f"physics.{entry_name}.{key}.{boundary}")
    name, p, path, plan, _comp = _validate_common(doc, FINITE, PLASTIC_KEYS, _FINITE_BOUNDARY_KEYS)
    factors = load_factors(p)
    where = f"{path}.load_factors"
    if not factors:
        _refuse(f"{where}: give at least one load factor", where, "E-DOMAIN")
    if len(factors) > MAXIMUM_LOAD_FACTORS:
        _refuse(f"{where}: at most {MAXIMUM_LOAD_FACTORS} load factors", where, "E-DOMAIN")
    if not all(np.isfinite(factors)):
        _refuse(f"{where}: every load factor must be finite", where, "E-DOMAIN")
    materials = doc.si["materials"]
    for mname in dict.fromkeys(plan.regions.values()):
        spec = materials[mname]
        if "kinematic_hardening_modulus" in spec:
            where = f"materials.{mname}.kinematic_hardening_modulus"
            _refuse(f"{where}: {FINITE} has no kinematic hardening (its finite-strain form is not unique); remove it, "
                    f"or use {PLASTIC}", where)
        if not float(spec["yield_stress"]) > 0:
            _refuse(f"materials.{mname}.yield_stress: must be positive", f"materials.{mname}.yield_stress",
                    "E-DOMAIN")
        key = "isotropic_hardening_modulus"
        if key in spec and not float(spec[key]) >= 0:
            _refuse(f"materials.{mname}.{key}: must not be negative", f"materials.{mname}.{key}", "E-DOMAIN")
    if p.get("load_step_check") and 2*len(factors) > MAXIMUM_LOAD_FACTORS:
        where = f"{path}.load_step_check"
        _refuse(f"{where}: it solves twice as many load factors, at most {MAXIMUM_LOAD_FACTORS}; give at most "
                f"{MAXIMUM_LOAD_FACTORS//2} here", where, "E-DOMAIN")
    if p.get("curved_faces"):
        where = f"{path}.curved_faces"
        if finite_order(doc) != 2:
            _refuse(f"{where}: curved faces need element_order 2 (ten-node tetrahedra)", where)
        if not cavities(doc):
            _refuse(f"{where}: {FINITE} curves only spherical cavities (a sphere with material null); this component "
                    "has none", where)


def _cavity_mesh(doc, mesh, load_mesh):
    """``(load mesh with one face tag per cavity, curved_faces {tag: (centre, radius)})``: the void faces split by
    the sphere their vertices lie on."""
    from galerkin import Mesh3D
    from .geometry_engine3d import VOID_TAG
    name, _p = next(iter(doc.si["physics"].items()))
    faces = np.asarray(load_mesh.tagged_faces.get(VOID_TAG, np.zeros((0, 3), dtype=int)))
    x = np.asarray(load_mesh.nodes, dtype=float)
    tags, spheres, taken = dict(load_mesh.tagged_faces), {}, np.zeros(len(faces), dtype=bool)
    for fname, centre, radius in cavities(doc):
        dev = np.abs(np.linalg.norm(x[faces] - centre, axis=2) - radius).max(axis=1) if len(faces) else np.zeros(0)
        on = dev <= CAVITY_TOLERANCE * radius
        if not on.any():
            continue
        tag = f"cavity.{fname}"
        tags[tag], spheres[tag] = faces[on], (tuple(centre), radius)
        taken |= on
    if len(faces) and not taken.all():
        _refuse(f"physics.{name}.curved_faces: {int((~taken).sum())} void face(s) lie on no cavity sphere; curving "
                "them is not defined (give curved_faces false)", f"physics.{name}.curved_faces")
    if spheres:
        tags.pop(VOID_TAG, None)
    meshed = Mesh3D(load_mesh.nodes, load_mesh.tets, regions=load_mesh.regions,
                    region_names=list(load_mesh.region_names), tagged_faces=tags, interior_faces=load_mesh.interior_faces)
    return meshed, spheres


def finite_plasticity_inputs(doc, mesh, fixed):
    """The keyword arguments of ``solve_finite_strain_j2_plasticity_3d`` besides the mesh, traction and curves."""
    _name, p = next(iter(doc.si["physics"].items()))
    m = material_inputs(doc, mesh, PLASTIC_KEYS, ("isotropic_hardening_modulus",))
    return {**m, "prescribed_displacement": fixed, "load_factors": load_factors(p),
            "body_force_density": _body_force(p), "mean_dilatation": bool(p["mean_dilatation"])}   # default: slot table


def _prepare_finite(doc, mesh, built, route):
    """``_prepare`` at the finite-strain element order (default 2)."""
    quadratic = None
    if finite_order(doc) == 2:
        from galerkin import QuadraticMesh3D
        quadratic = QuadraticMesh3D(mesh)
        m3.check_size(mesh, m3.MAXIMUM_FACTORED_UNKNOWNS_P2, quadratic=quadratic)
    else:
        m3.check_size(mesh, m3.MAXIMUM_FACTORED_UNKNOWNS)
    fixed, by_key, axes = m3.displacement_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    traction, load_mesh = m3._load_inputs(doc, mesh, built, axes)
    if quadratic is not None:
        fixed, by_key, axes = m3.displacement_inputs(doc, mesh, built, quadratic)
    return fixed, by_key, axes, traction, load_mesh, quadratic


def run_finite_plasticity3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    mesh, route, built = _build(doc)
    return _solve_finite(doc, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_finite_strain_plasticity3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.finite_strain_plasticity3d`` document on an existing mesh (``build_thermal3d_mesh``'s
    result or its ``mesh3d_from_arrays`` read-back); the result is ``simcase.run``'s, bit for bit, with no mesh
    time."""
    doc, mesh, route, built = m3._accepted(doc, mesh, "solve_finite_strain_plasticity3d", FINITE)
    return _solve_finite(doc, mesh, route, built, 0.0, verbose)


def finite_strain_plasticity3d_supports(document, mesh) -> dict:
    """The displacement components each support and prescribed displacement of a finite-strain plasticity document
    holds on a mesh, by name in document order (supports first)."""
    doc, mesh, _route, built = m3._accepted(document, mesh, "finite_strain_plasticity3d_supports", FINITE)
    _fixed, _by_key, axes = m3.displacement_inputs(doc, mesh, built)
    return {key: tuple("xyz"[c] for c in comps) for key, comps in axes.items()}


def check_finite_strain_plasticity3d(document, mesh) -> None:
    """Refuse a finite-strain plasticity document on a mesh as ``run`` refuses it before the solve."""
    doc, mesh, route, built = m3._accepted(document, mesh, "check_finite_strain_plasticity3d", FINITE)
    _prepare_finite(doc, mesh, built, route)


class PathStoppedError(DocumentError):
    """``E-PATH-STOPPED``: a load path that stopped, with the converged part as ``partial``. Pickled (as across a
    process boundary) it keeps its message, code, path and diagnostics; ``partial`` is dropped there (None)."""

    partial = None

    def __reduce__(self):
        state = {key: value for key, value in self.__dict__.items() if key != "partial"}
        return (_path_stopped, (self.message, self.path), state)


def _path_stopped(message, path):
    return PathStoppedError(message, path=path, code="E-PATH-STOPPED")


def _stop(doc, result, path, reached, target, reason):
    """Raise ``E-PATH-STOPPED`` carrying the converged part as ``partial``."""
    exc = PathStoppedError(f"{path}.load_factors: the path stopped at load factor {reached:.12g} on its way to "
                        f"{target:.12g} ({reason}); the converged part is kept with this error (error.partial; "
                        "simcase run saves it)", path=f"{path}.load_factors", code="E-PATH-STOPPED")
    exc.partial = result
    raise exc


def _solve_finite(doc, mesh, route, built, t_mesh, verbose):
    from galerkin.finite_strain_plasticity3d import FiniteStrainPlasticityConvergenceError
    name, p = doc.sole_physics()
    path = f"physics.{name}"
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built, curved_holes=curved(doc)))
    t0 = time.perf_counter()
    fixed, by_key, axes, traction, load_mesh, quadratic = _prepare_finite(doc, mesh, built, route)
    nodes = mesh.num_nodes if quadratic is None else quadratic.num_nodes
    _check_history(doc, nodes, mesh.num_tets, 6, 2)   # per factor: u and the reactions (N x 3), ep and det F (T)
    kwargs = finite_plasticity_inputs(doc, mesh, fixed)
    spheres = None
    if curved(doc):
        load_mesh, spheres = _cavity_mesh(doc, mesh, load_mesh)
    t_mesh += time.perf_counter() - t0
    t0 = time.perf_counter()
    nonfinite = (f"{path}: the finite-strain plastic solve is not finite; check the material constants, the loads and "
                 "the prescribed displacements")
    stopped = None
    try:
        solid = _quiet_finite(_solve_mesh(load_mesh, quadratic), traction=traction or None, curved_faces=spheres or None, **kwargs)
    except FiniteStrainPlasticityConvergenceError as exc:
        solid = exc.result
        stopped = (float(exc.load_factor), _target(kwargs["load_factors"], solid), str(exc))
    except ValueError as exc:
        text = str(exc)
        if "nonfinite" in text or "floating-point range" in text or "not finite" in text:
            _refuse(nonfinite, path, "E-DOMAIN")
        raise DocumentError(f"{path}: the finite-strain plastic solve failed: {text}", path=path,
                            code="E-CONTRACT") from exc
    if solid is not None:
        arrays = (solid.displacement, solid.cauchy_stress, solid.deformation_gradient,
                  solid.equivalent_plastic_strain, solid.reaction_force, solid.applied_force)
        with np.errstate(over="ignore", invalid="ignore"):
            if not all(np.isfinite(np.asarray(a, dtype=float)).all() for a in arrays):
                _refuse(nonfinite, path, "E-DOMAIN")
        if stopped is None:
            solid, stopped = _backstop(doc, path, solid, load_mesh, quadratic, traction, spheres, kwargs,
                                       _quiet_finite)
    finer = None
    if solid is not None and stopped is None and p.get("load_step_check") and np.any(solid.equivalent_plastic_strain_history > 0):
        try:
            finer = _quiet_finite(_solve_mesh(load_mesh, quadratic), traction=traction or None, curved_faces=spheres or None,
                                  **{**kwargs, "load_factors": halved_steps(solid.load_factor)})
        except (FiniteStrainPlasticityConvergenceError, ValueError):
            finer = False
    t_solve = time.perf_counter() - t0
    if solid is None:
        _refuse(f"{path}.load_factors: the path stopped before its first load factor ({stopped[2]}); nothing "
                "converged, so nothing is kept", f"{path}.load_factors", "E-PATH-STOPPED")
    result = FinitePlasticity3DRunResult(doc, mesh, solid, route, by_key, axes, {"mesh": t_mesh, "solve": t_solve},
                                         built, quadratic, stopped)
    if quadratic is None:
        result.locking = note_plastic_locking(doc, mesh, solid, kwargs, path, finite_strain=True) or _plastic_strain_rule(
            doc, result, path)
    elif kwargs["mean_dilatation"]:
        result.softness = _note_soft_cells(doc, solid, quadratic, path)
    result.step_error = _note_finite_steps(doc, solid, finer, path, kwargs["load_factors"], asked=bool(p.get("load_step_check")))
    _note_bifurcation(doc, solid, path)
    ep = np.asarray(solid.equivalent_plastic_strain, dtype=float)
    printed = [doc.summary(),
               f"load factors {len(solid.load_factor)} (given {len(kwargs['load_factors'])}); "
               f"maximum_equivalent_plastic_strain {float(ep.max(initial=0.0)):.12g}; "
               f"volume ratio {float(np.min(solid.jacobian)):.12g} to {float(np.max(solid.jacobian)):.12g}; "
               f"maximum_displacement {result.maximum_displacement:.12g} m"]
    if stopped is not None:
        printed.append(f"stopped at load factor {stopped[0]:.12g} (target {stopped[1]:.12g}): {stopped[2]}")
    if solid.bifurcation_modes is None:
        printed.append(f"plastic bifurcation not checked: {solid.bifurcation_unknown}")
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    if stopped is not None:
        _stop(doc, result, path, stopped[0], stopped[1], stopped[2])
    return result


def _target(factors, solid):
    """The load factor the path was going to when it stopped: the first document factor after the converged ones."""
    done = list(np.asarray(solid.load_factor, dtype=float)) if solid is not None else []
    k = 0
    for value in done:
        if k < len(factors) and value == factors[k]:
            k += 1
    return float(factors[min(k, len(factors) - 1)])


def _quiet_finite(mesh, **options):
    """``solve_finite_strain_j2_plasticity_3d`` without its warnings: ``_note_soft_cells``, ``_note_finite_steps`` and
    ``_note_bifurcation`` say them of the path that is kept."""
    from galerkin.finite_strain_plasticity3d import (LoadStepWarning, PlasticBifurcationWarning, SoftMeanDilatationWarning,
                                                     solve_finite_strain_j2_plasticity_3d)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", SoftMeanDilatationWarning)
        warnings.simplefilter("ignore", LoadStepWarning)
        warnings.simplefilter("ignore", PlasticBifurcationWarning)
        return solve_finite_strain_j2_plasticity_3d(mesh, **options)


def _backstop(doc, path, solid, load_mesh, quadratic, traction, spheres, kwargs, solve):
    """The path backstop of this kind: a converged step whose free residual exceeds ``PATH_RESIDUAL_TOLERANCE`` of the
    force scale stops the path there; the converged part is solved again along its factors (the engine's stopped
    result equals such a solve bit for bit)."""
    applied = float(np.linalg.norm(np.asarray(solid.applied_force, dtype=float)))
    reactions = np.asarray(solid.reaction_force_history, dtype=float)
    scale = 0.0
    for k, factor in enumerate(np.asarray(solid.load_factor, dtype=float)):
        scale = max(scale, abs(float(factor)) * applied, float(np.linalg.norm(reactions[k])))
        residual = float(solid.residual_history[k][-1])
        if not residual <= PATH_RESIDUAL_TOLERANCE * scale:
            reason = (f"the path backstop: at load factor {float(factor):.12g} the free residual is {residual:.3g} N, "
                      f"{residual / scale if scale else np.inf:.3g} of the forces")
            if k == 0:
                return None, (0.0, float(factor), reason)
            done = [float(v) for v in solid.load_factor[:k]]
            again = solve(_solve_mesh(load_mesh, quadratic), traction=traction or None, curved_faces=spheres or None,
                          **{**kwargs, "load_factors": done})
            return again, (done[-1], float(factor), reason)
    return solid, None


#: the estimated true over computed force below which a plastic path on linear tetrahedra is reported
LOCKING_RATIO = 0.9
#: with this part of the volume in plastic tetrahedra without a free node, the estimate is far too mild and its limit stricter
BOUND_VOLUME, BOUND_RATIO = 0.25, 0.97
#: a state is uniform, and does not lock, when the pressure of no cell above LOCKING_YIELD_STRAINS differs from its node averages
#: by more than this part of the yield stress
UNIFORM_PRESSURE = 0.05


def _report_locking(doc, path, message, **figures) -> dict:
    """Append ``W-P1-LOCKING`` at ``path``.element_order, acknowledged when the physics entry accepts it; the summary's
    ``p1_locking``."""
    return _report_cells(doc, path, "W-P1-LOCKING", "element_order", message, **figures)


def _report_cells(doc, path, code, key, message, **figures) -> dict:
    """Append ``code`` at ``path``.``key``, acknowledged when the physics entry accepts it; ``figures`` with the reason."""
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    reason = ((doc.data.get("physics") or {}).get(path.split(".", 1)[1], {}).get("accept") or {}).get(code)
    found = Diagnostic(code, f"{path}.{key}", message)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))
    return {**figures, "acknowledged": reason}


#: W-LOAD-STEPS is raised when more load factors would change the displacements or the reactions at the end by more than this
LOAD_STEP_ERROR = 0.05
#: J2 plasticity under loads that only grow goes without the second solve from this many plastic steps on
UNCHECKED_STEPS = 4


def _only_grows(load_factor) -> bool:
    """Whether the load factors, (K,) or one column for each load case, go one way from zero without turning."""
    factors = np.asarray(load_factor, dtype=float).reshape(len(load_factor), -1)
    steps = np.diff(np.vstack([np.zeros(factors.shape[1]), factors]), axis=0)
    along = steps @ factors[-1]
    size = np.linalg.norm(factors[-1])
    return bool(np.all(along >= (1 - 1e-12)*size*np.linalg.norm(steps, axis=1)) and size > 0)


def _plastic_steps(equivalent_plastic_strain) -> int:
    """In how many steps of its history (K, T) the equivalent plastic strain grows somewhere."""
    history = np.asarray(equivalent_plastic_strain, dtype=float)
    return int(np.sum(np.any(np.diff(history, axis=0, prepend=0.0) > 0, axis=1)))


def note_load_steps(doc, mesh, solid, inputs, path, key):
    """``W-LOAD-STEPS`` when the plastic path has too few load factors (``galerkin.plastic_steps``). Returns the summary's
    ``load_step_error``, None without a warning.

    The check takes about half as long as the solve. J2 plasticity whose loads only grow, all in one proportion, goes without it
    when the plastic strain grows in ``UNCHECKED_STEPS`` steps or more, and the summary says so: 14 of 1,241 such random paths were more
    than 5 % off, and the second solve would have told 3 of them."""
    from galerkin.plastic_steps import estimate_load_step_error
    if not np.any(np.asarray(solid.equivalent_plastic_strain) > 0):
        return None
    if ({"back_stress_modulus", "cohesion"}.isdisjoint(inputs) and _only_grows(solid.load_factor)
            and _plastic_steps(solid.equivalent_plastic_strain_history) >= UNCHECKED_STEPS):
        return {"checked": False, "skipped": "J2 plasticity under loads that only grow in one proportion, plastic in four steps or more"}
    keys = inputs.keys() & set(inspect.signature(estimate_load_step_error).parameters) - {"load_factors"}
    found = estimate_load_step_error(mesh, displacement=solid.displacement_history, load_factors=solid.load_factor,
                                     applied_force=solid.applied_force, **{name: inputs[name] for name in keys})
    figures = {"checked": found.largest is not None, "displacement": found.displacement, "reaction": found.reaction}
    if found.largest is None:
        message = ("whether the path has enough load factors could not be checked: it could not be solved again with other steps, as "
                   "beside a limit load. Double them and compare")
    elif found.largest <= LOAD_STEP_ERROR:
        return None
    else:
        message = (f"the path has too few load factors: with more of them the displacements at its end would change by about "
                   f"{100*found.displacement:.2g} % and the reactions by about {100*found.reaction:.2g} %, because plastic flow turns or "
                   f"hardens within a step. The error falls about in proportion to the step: give at "
                   f"least {int(np.ceil(found.largest/LOAD_STEP_ERROR))} times as many, or accept it")
    return _report_cells(doc, path, "W-LOAD-STEPS", key, message, **figures)


#: load_step_check: a rotation that falls by less than this factor when every step is halved lies in one step still, whose size
#: the halving did not test (a load under which most of the yielding comes at once)
UNTESTED_ROTATION = 0.75


def halved_steps(load_factor) -> list:
    """The converged load factors with the middle of every step between them, from 0."""
    ends = np.r_[0.0, np.asarray(load_factor, dtype=float)]
    return np.column_stack([(ends[:-1] + ends[1:])/2, ends[1:]]).ravel().tolist()


def _note_finite_steps(doc, solid, finer, path, given, asked=False):
    """``W-LOAD-STEPS`` of a finite-strain path: from the largest rotation of a yielding point within a step (given: the load
    factors asked for, which tell whether increments were halved) or, with finer, the same path with every step halved, from the
    change of the displacements and the reactions at its end. finer is None without ``load_step_check``, or when it
    was asked for (asked) and the path stopped, and False when it could not be solved. Returns the summary's ``load_step_error``, None when there is nothing to say."""
    from galerkin.finite_strain_plasticity3d import STEP_ROTATION, rotation_limit
    turns = np.asarray(solid.step_rotation_history, dtype=float)
    k = int(np.argmax(turns))
    limit = rotation_limit(solid.load_factor, given)
    turned = bool(turns[k] > limit)
    figures = {"checked": bool(finer), "displacement": None, "reaction": None, "largest_step_rotation": float(turns[k]),
               "limit": limit, "load_factor": float(solid.load_factor[k])}
    step = (f"in the step to load factor {figures['load_factor']:.6g} points that yield turn by {np.degrees(turns[k]):.2g} degrees")
    halved = "on a path whose increments were halved " if limit < STEP_ROTATION else ""
    often = (f"above {np.degrees(limit):.0f} degrees {halved}displacements and forces are often several per cent off, at times far more")
    if finer is None:
        if not turned:
            return None
        advice = ("load_step_check does not judge a path that stopped; give twice as many up to there and compare" if asked else
                  "Set load_step_check: true, which solves again with every step halved, or give twice as many and compare")
        message = f"the path may have too few load factors: {step}, and {often}. {advice}"
    elif finer is False:
        message = ("whether the path has enough load factors could not be checked: it could not be solved again with every step halved, "
                   "as beside a limit load. Double them and compare")
    else:
        size = float(np.abs(finer.displacement_history).max())
        force = max(float(np.linalg.norm(r)) for r in finer.reaction_force_history)
        # a first-order error halves with the step, so it is twice the change
        figures["displacement"] = 2*float(np.abs(solid.displacement - finer.displacement).max())/size if size else 0.0
        figures["reaction"] = 2*float(np.linalg.norm(solid.reaction_force - finer.reaction_force))/force if force else 0.0
        largest = max(figures["displacement"], figures["reaction"])
        if largest > LOAD_STEP_ERROR:
            message = (f"the path has too few load factors: with more of them the displacements at its end would change by about "
                       f"{100*figures['displacement']:.2g} % and the reactions by about {100*figures['reaction']:.2g} %. The error falls about "
                       f"in proportion to the step: give at least {int(np.ceil(largest/LOAD_STEP_ERROR))} times as many, or accept it")
        elif turned and max(finer.step_rotation_history) > UNTESTED_ROTATION*turns[k]:
            message = (f"load_step_check could not judge the path: {step}, and nearly as much when every step is halved, as when most of the "
                       f"yielding comes at one load; {often}. Give many more load factors close to {figures['load_factor']:.6g} and compare")
        else:
            return figures
    return _report_cells(doc, path, "W-LOAD-STEPS", "load_factors", message, **figures)


def _note_bifurcation(doc, solid, path):
    """``W-PLASTIC-BIFURCATION`` when the path has passed a load at which the body can take another shape."""
    from galerkin.finite_strain_plasticity3d import bifurcation_text

    from . import _small_strain
    if solid.bifurcation_modes:
        _small_strain.add(doc, "W-PLASTIC-BIFURCATION", path, bifurcation_text(solid.bifurcation_modes))


def _note_soft_cells(doc, solid, quadratic, path):
    """``W-MEAN-DILATATION-SOFT`` when the volume change varies so much within the elements that the mean-dilatation element, which
    does not resist that part, is too soft (``galerkin.finite_strain_plasticity3d.discarded_volume_change``). Returns the summary's
    ``mean_dilatation_softness``, None without a warning."""
    from galerkin.finite_strain_plasticity3d import SOFT_VOLUME_CHANGE, discarded_volume_change
    part = discarded_volume_change(quadratic, displacement=solid.displacement_history, nodes=solid.geometry_nodes)
    k = int(np.argmax(part))
    if not part[k] > SOFT_VOLUME_CHANGE:
        return None
    return _report_cells(doc, path, "W-MEAN-DILATATION-SOFT", "mean_dilatation", (
        f"the mean-dilatation element is too soft on this mesh: {100*part[k]:.0f} % of the strain (its square, at load factor "
        f"{float(solid.load_factor[k]):.6g}) is a volume change within elements, which it does not resist. With one element through a "
        "bending thickness deflections come out 1.2 to 2.7 times too large, and forces as much too small. Use at least 3 elements "
        "through the thickness"),
        discarded_volume_change=float(part[k]), limit=SOFT_VOLUME_CHANGE, load_factor=float(solid.load_factor[k]))


def note_plastic_locking(doc, mesh, solid, inputs, path, *, finite_strain=False):
    """``W-P1-LOCKING`` when linear tetrahedra were too stiff along the path of a plastic solve (``galerkin.plastic_locking``),
    or when that could not be judged. Returns the summary's ``p1_locking``, None without a warning."""
    from galerkin.plastic_locking import UNKNOWNS, estimate_plastic_locking
    keys = inputs.keys() & set(inspect.signature(estimate_plastic_locking).parameters) - {"load_factors"}
    found = estimate_plastic_locking(mesh, displacement=solid.displacement_history, load_factors=solid.load_factor, applied_force=solid.applied_force,
                                     finite_strain=finite_strain, **{key: inputs[key] for key in keys})
    if found.ratio is None:
        if not np.any(np.asarray(solid.equivalent_plastic_strain) > 0):
            return None
        return _report_locking(doc, path, (
            f"linear tetrahedra can lock in plastic flow, and with more than {UNKNOWNS:,} unknowns this was not checked: "
            "forces can be far too large. Use element_order 2, or compare a coarser mesh at both orders"),
            checked=False, unknowns=3*int(mesh.num_nodes), largest_checked=UNKNOWNS)
    figures = {"checked": True, "estimated_ratio": found.ratio, "mildest_ratio": found.mildest, "bound_volume": found.bound_volume}
    if found.bound_volume >= BOUND_VOLUME and found.ratio < BOUND_RATIO:
        return _report_locking(doc, path, (
            f"{100*found.bound_volume:.0f} % of the volume flows plastically in linear tetrahedra whose four nodes are all prescribed, "
            "as with one cell between two rough platens: they cannot give way sideways, and the force can be far too large. Use "
            "element_order 2, and at least 2 cells between the platens"), **figures)
    if found.ratio >= LOCKING_RATIO:
        # On the other models and with load cases the estimate missed locked blocks and pads between the two ratios (the page's table).
        mild = found.ratio < BOUND_RATIO and ("load_cases" in inputs or not {"back_stress_modulus", "cohesion"}.isdisjoint(inputs))
        if found.bound_volume < BOUND_VOLUME and not (mild and np.any(np.asarray(solid.equivalent_plastic_strain) > 0)):
            return None
        return _report_locking(doc, path, (
            "linear tetrahedra can lock in plastic flow, and whether they did here could not be told: the estimate, "
            + (f"{100*(1 - found.ratio):.0f} % too stiff, is often far too mild for this model or these load cases"
               if found.bound_volume < BOUND_VOLUME else
               f"does not see tetrahedra whose four nodes are all prescribed ({100*found.bound_volume:.0f} % of the volume)")
            + ". Use element_order 2, or compare a coarser mesh at both orders"), **{**figures, "checked": False})
    low, high = 100*(1 - found.mildest), 100*(1 - found.ratio)
    about = f"{high:.0f} % or more" if round(low) == round(high) else f"{low:.0f} to {high:.0f} % or more"
    what = (f"true reaction to prescribed displacements is about {about} below the one computed, or, under loads, the deflection computed "
            "is that much below the true one") if "load_cases" not in inputs else (
        f"true work of prescribed displacements over the whole path is about {about} below the one computed, or, under loads, the work "
        "computed is that much below the true one; the force of one case, or at the end, can be right or further off")
    return _report_locking(doc, path, (
        "linear tetrahedra were too stiff along this load path, in bending or because plastic flow keeps the volume: the "
        f"{what}. Use element_order 2"), **figures)


def _pressure_jump(mesh, stress, scale):
    """Each cell's mean stress minus its average at the cell's nodes, without sign, over ``scale`` (T,)."""
    tets, volume = np.asarray(mesh.tets), np.asarray(mesh.volumes())
    pressure = np.trace(np.asarray(stress, dtype=float), axis1=1, axis2=2)/3/scale
    weight = np.bincount(tets.ravel(), np.repeat(volume, 4), mesh.num_nodes)
    average = np.bincount(tets.ravel(), np.repeat(volume*pressure, 4), mesh.num_nodes)/np.where(weight > 0, weight, 1.0)
    return np.abs(average[tets].mean(axis=1) - pressure)


def _plastic_strain_rule(doc, result, path):
    """``W-P1-LOCKING`` when a tetrahedron's equivalent plastic strain exceeds ``LOCKING_YIELD_STRAINS`` yield strains of its
    material in a state that is not uniform: the force can be right there and the local pressure wrong. Returns the summary's
    ``p1_locking``, None without a warning."""
    ep = np.asarray(result.solid.equivalent_plastic_strain, dtype=float)
    materials = doc.si["materials"]
    table = t3._region_materials(doc, result.mesh)
    names, regions = list(result.mesh.region_names), np.asarray(result.mesh.regions)
    strength = np.array([float(materials[table[names[r]]]["yield_stress"]) for r in regions])
    over = ep > LOCKING_YIELD_STRAINS*strength/np.array([float(materials[table[names[r]]]["youngs_modulus"]) for r in regions])
    count, total = int(np.count_nonzero(over)), len(ep)
    if not count or _pressure_jump(result.mesh, result.solid.cauchy_stress, strength)[over].max() < UNIFORM_PRESSURE:
        return None
    k = int(np.argmax(ep))
    return _report_locking(doc, path, (
        f"{count} of {total} tetrahedra ({100.0 * count / total:.0f} %) exceed {LOCKING_YIELD_STRAINS:g} yield strains "
        f"of equivalent plastic strain (largest {float(ep[k]):.4g}, tetrahedron {k}, material {table[names[int(regions[k])]]}); linear "
        "tetrahedra lock under isochoric plastic flow (the engine measured 20 % to 232 % pressure error on a thick "
        "sphere): the force looks right here, but local pressures and plastic strains can be far off; use element_order 2"),
        tetrahedra=count, of=total, largest=float(ep[k]), tetrahedron=k)


class FinitePlasticity3DRunResult(_NonlinearResult):
    """The result of a ``mechanics.finite_strain_plasticity3d`` run: the mesh, galerkin's
    ``FiniteStrainJ2Plasticity3DResult`` (of the converged part when the path stopped) and the route. With the mean
    dilatation the Cauchy stress is tau(F_bar)/J_bar and the deformation gradient is F (the engine's table)."""

    result_format = RESULT_FORMAT_FINITE
    #: written next to the common files (the CLI lists them)
    extra_files = (FORCE_DISPLACEMENT_FILE,)

    def __init__(self, doc, mesh, solid, route, by_key, axes, timings, built=None, quadratic=None, stopped=None):
        self._base(doc, mesh, solid, route, by_key, axes, timings, built, quadratic)
        self.stopped = stopped
        self.locking = self.softness = self.step_error = None

    @property
    def complete(self) -> bool:
        return self.stopped is None

    @property
    def field_layout(self):
        return FIELD_LAYOUT_FINITE if self.quadratic is None else FIELD_LAYOUT_FINITE_P2

    @property
    def node_coordinates(self):
        return np.asarray(self.solid.geometry_nodes, dtype=float)

    @property
    def stress(self):
        return self.solid.cauchy_stress

    @property
    def von_mises_stress(self):
        return np.asarray(self.solid.von_mises_stress, dtype=float)

    @property
    def equivalent_plastic_strain(self):
        return self.solid.equivalent_plastic_strain

    @property
    def volume_ratio(self):
        return self.solid.jacobian

    @property
    def load_factor(self):
        return self.solid.load_factor

    def arrays(self) -> dict:
        out, ids, comps = self._mesh_arrays()
        s = self.solid
        out.update({"load_factor": np.asarray(s.load_factor, dtype=float),
                    "displacement": np.asarray(s.displacement_history, dtype=float),
                    "reaction_force": np.asarray(s.reaction_force_history, dtype=float),
                    "equivalent_plastic_strain": np.asarray(s.equivalent_plastic_strain_history, dtype=float),
                    "deformation_gradient": np.asarray(s.deformation_gradient, dtype=float),
                    "volume_ratio": np.asarray(s.jacobian, dtype=float),
                    "stress": np.asarray(s.cauchy_stress, dtype=float),
                    "first_piola_kirchhoff_stress": np.asarray(s.first_piola_kirchhoff_stress, dtype=float),
                    "von_mises_stress": np.asarray(s.von_mises_stress, dtype=float),
                    "inverse_plastic_right_cauchy_green": np.asarray(s.inverse_plastic_right_cauchy_green,
                                                                     dtype=float),
                    "residual_force": np.asarray(s.residual_force, dtype=float),
                    "applied_force": np.asarray(s.applied_force, dtype=float),
                    "prescribed_node_ids": ids, "prescribed_components": comps})
        return out

    def _name_nodes(self):
        faces = _faces_by_key(self.doc, self.mesh, self.built, self.axes, self.quadratic)
        return {key: np.unique(np.asarray(f)) for key, f in faces.items()}

    def table(self) -> list:
        """The rows of ``force_displacement.csv``: the header, then per converged factor the factor and, per support and
        prescribed name, the arithmetic mean displacement over the name's nodes (m) and its reaction (N)."""
        s = self.solid
        nodes = self._name_nodes()
        header = ["load_factor"]
        for key in self.axes:
            header += [f"{key}.mean_node_displacement_{c} (m)" for c in COMPONENTS]
            header += [f"{key}.reaction_force_{c} (N)" for c in COMPONENTS]
        rows = [header]
        displacement = np.asarray(s.displacement_history, dtype=float)
        reaction = np.asarray(s.reaction_force_history, dtype=float)
        for k, factor in enumerate(np.asarray(s.load_factor, dtype=float)):
            forces = self._by_name(reaction[k])
            row = [float(factor)]
            for key in self.axes:
                row += [float(v) for v in displacement[k][nodes[key]].mean(axis=0)]
                row += [float(v) for v in forces[key]]
            rows.append(row)
        return rows

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        arrays = self.arrays()
        result = self._envelope(FINITE, FINITE_FIELDS, arrays)
        result["element_order"] = 1 if self.quadratic is None else 2
        self._loads_summary(result)
        s = self.solid
        _name, p = next(iter(self.doc.si["physics"].items()))
        result["complete"] = self.complete
        if not self.complete:
            reached, target, reason = self.stopped
            result["stopped"] = {"at_load_factor": vo(reached, "load_factor"), "target": vo(target, "load_factor"),
                                 "reason": reason}
        result["load_factors"] = load_factors(p)
        result["mean_dilatation"] = bool(p["mean_dilatation"])        # filled by the slot table
        result["curved_cavities"] = ([name for name, _c, _r in cavities(self.doc)] if curved(self.doc) else [])
        result["hardening_taken_as_zero"] = {m: [k for k in keys if k != "kinematic_hardening_modulus"]
                                             for m, keys in hardening_defaults(self.doc, self.mesh).items()
                                             if [k for k in keys if k != "kinematic_hardening_modulus"]}
        self._solid_summary(result, arrays)
        ep = np.asarray(s.equivalent_plastic_strain, dtype=float)
        jac = np.asarray(s.jacobian, dtype=float)
        k = int(np.argmax(ep)) if len(ep) else 0
        names = list(self.mesh.region_names)
        result["maximum_equivalent_plastic_strain"] = vo(float(ep.max(initial=0.0)), "maximum_equivalent_plastic_strain")
        result["maximum_equivalent_plastic_strain_tetrahedron"] = k
        result["maximum_equivalent_plastic_strain_region"] = names[int(np.asarray(self.mesh.regions)[k])]
        result["minimum_volume_ratio"] = vo(float(jac.min()), "volume_ratio")
        result["minimum_volume_ratio_tetrahedron"] = int(np.argmin(jac))
        result["maximum_volume_ratio"] = vo(float(jac.max()), "volume_ratio")
        result["yielded_tetrahedra"] = int(np.count_nonzero(ep > 0))
        result["plastic_bifurcation"] = {None: "not checked", 0: "not found"}.get(s.bifurcation_modes, "possible")
        if s.bifurcation_modes is None:
            result["plastic_bifurcation_unknown"] = s.bifurcation_unknown
        if self.locking is not None:
            result["p1_locking"] = dict(self.locking)
        if self.softness is not None:
            result["mean_dilatation_softness"] = dict(self.softness)
        if self.step_error is not None:
            result["load_step_error"] = dict(self.step_error)
        steps = []
        history = np.asarray(s.equivalent_plastic_strain_history)
        jacobians = np.asarray(s.jacobian_history, dtype=float)
        for i, factor in enumerate(np.asarray(s.load_factor, dtype=float)):
            forces = self._by_name(np.asarray(s.reaction_force_history)[i])
            steps.append({"load_factor": vo(float(factor), "load_factor"),
                          "newton_updates": max(len(s.residual_history[i]) - 1, 0),
                          "maximum_equivalent_plastic_strain": vo(float(np.max(history[i], initial=0.0)),
                                                                  "maximum_equivalent_plastic_strain"),
                          "minimum_volume_ratio": vo(float(jacobians[i].min()), "volume_ratio"),
                          "reaction_force_by_support": {key: ta(v, "reaction_force") for key, v in forces.items()}})
        result["steps"] = steps
        results_common.dumps_summary(result)
        return result

    def force_displacement_csv(self) -> bytes:
        """The bytes of ``force_displacement.csv`` (``table()``, floats as ``repr``), as ``save()`` writes them."""
        return force_displacement_csv(self)

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json``, ``log.txt`` (as every mechanics result) and
        ``force_displacement.csv`` (``force_displacement_csv``). A stopped path's partial result is saved the same
        way."""
        from . import results_common
        from .thermal import _OwnedOutput, model_bytes_03
        owned = _OwnedOutput(outdir)
        try:
            owned.write(".incomplete", lambda f: f.write(b"incomplete mechanics result\n"))
            summary = self.summary()
            encoded = results_common.dumps_summary(summary).encode("utf-8")
            model = model_bytes_03(self.doc)
            owned.write("model.json", lambda f: f.write(model))
            owned.write("log.txt", lambda f: f.write(("\n".join(self.log) + "\n").encode("utf-8")))
            if self.doc.si["results"]["save_fields"]:
                arrays = dict(self.arrays(), result_format=self.result_format, field_layout=self.field_layout,
                              metadata_json=results_common.metadata_json(summary))
                for key, value in arrays.items():
                    a = np.asarray(value)
                    if a.dtype.kind in "iuf" and not np.isfinite(a).all():
                        raise ValueError(f"mechanics raw array {key} must be finite")
                owned.write("fields.npz", lambda f: np.savez_compressed(f, **arrays))
            table = force_displacement_csv(self)
            owned.write(FORCE_DISPLACEMENT_FILE, lambda f: f.write(table))
            owned.write("summary.json", lambda f: f.write(encoded))
            owned.finish()
        except Exception:
            owned.cleanup()
            raise
        finally:
            owned.close()
        return owned.path


def force_displacement_csv(result) -> bytes:
    """``force_displacement.csv`` of a finite-strain plasticity result (``result.table()``, floats as ``repr``): the
    bytes ``save()`` writes and Studio's export of the run gives."""
    import csv
    import io
    text = io.StringIO()
    writer = csv.writer(text, lineterminator="\n")
    for row in result.table():
        writer.writerow([repr(v) if isinstance(v, float) else v for v in row])
    return text.getvalue().encode("utf-8")


def summary_finite_plasticity3d(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p = next(iter(doc.si["physics"].items()))
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom (experimental)"
    factors = load_factors(p)
    order = finite_order(doc)
    out = [f'{doc.si["name"]} (openphysics 0.3)',
           f"  physics {name}: finite-strain J2 plasticity (F = Fe Fp, logarithmic elastic strain) along "
           f"{len(factors)} load factor(s), on a 3d component",
           f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
           f"{_authored(doc, 'mesh.element_size')}; element_order {order}"
           + (f"; mean dilatation {'on' if p.get('mean_dilatation', True) else 'off'}" if order == 2 else ""),
           f"  supports {dict(p.get('supports') or {})}; prescribed_displacement "
           f"{ {k: dict(v) for k, v in (p.get('prescribed_displacement') or {}).items()} }",
           f"  loads: {', '.join(k for k in ('traction', 'body_force_density') if p.get(k)) or 'none'} (nominal, dead); "
           "other exterior faces traction free",
           f"  load factors {factors}"]
    if curved(doc):
        out.append(f"  curved cavities: {', '.join(n for n, _c, _r in cavities(doc))}")
    out.append(f"  result: {RESULT_FORMAT_FINITE}; layout: "
               f"{FIELD_LAYOUT_FINITE if order == 1 else FIELD_LAYOUT_FINITE_P2}")
    return "\n".join(out)


# ============================================================================= the kind

def _by_type(plastic, hyper, contact, finite):
    def pick(doc, *args, **kwargs):
        return {PLASTIC: plastic, HYPER: hyper, CONTACT: contact, FINITE: finite}.get(_type(doc), plastic)(
            doc, *args, **kwargs)
    return pick


KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset({PLASTIC, HYPER, CONTACT, FINITE}), precedence=53,
    validate=_by_type(validate_plasticity3d, validate_hyperelasticity3d, validate_contact3d,
                      validate_finite_plasticity3d),
    run=_by_type(run_plasticity3d, run_hyperelasticity3d, run_contact3d, run_finite_plasticity3d),
    summary=_by_type(summary_plasticity3d, summary_hyperelasticity3d, summary_contact3d,
                     summary_finite_plasticity3d),
    result_types=(Plasticity3DRunResult, PlasticModel3DRunResult, Hyperelasticity3DRunResult, Contact3DRunResult,
                  FrictionalContact3DRunResult, FinitePlasticity3DRunResult), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for 3D mechanics",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
KINDS = (KIND,)
