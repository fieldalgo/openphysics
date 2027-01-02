# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``flow.stokes3d`` and ``flow.navier_stokes3d``: steady flow of an incompressible viscous fluid in a ``3d``
component, creeping (Stokes) or with inertia (Navier–Stokes).

A format 0.3 document with one version 1 component of dimension ``3d``, meshed by ``mesh.element_size`` on the
route of ``thermal.steady3d`` (``thermal3d.build``: meshine.extrude for a lone slab ``layers`` feature, meshloom
otherwise), is solved with ``galerkin.stokes3d.solve_stokes_3d`` or ``galerkin.navier_stokes3d.solve_navier_stokes_3d``
on Taylor–Hood tetrahedra (P2 velocity, P1 pressure), by sparse LU (galerkin's ``solver="direct"``).
``flow.navier_stokes3d`` also reads ``mass_density`` (kg/m^3, > 0) and starts its Picard/Newton iteration from the
Stokes flow; a non-converging iteration is refused, ``E-DOMAIN`` at the physics entry, with galerkin's steps.

The fluid fills every meshed region. Materials give ``dynamic_viscosity`` (Pa s), per region. The physics entry gives
``prescribed_velocity`` (at least one boundary; a constant [x, y, z] vector), ``traction`` (sigma n with n outward,
a constant vector; a pressure outlet is -p n written out) and ``body_force_density`` (a constant vector). An exterior
face named by neither is stress-free (traction 0), reported as ``I-DEFAULT-BOUNDARY``. A boundary name is what the
3D mechanics types take: an extrude side (left, right, bottom, top, z0, z1), a tag, a selection or a builder part.

Shared points: a P2 point that two ``prescribed_velocity`` names both hold (an edge where an inlet meets a wall) takes
the value of the name written first in the document. The later name is handed to galerkin as a callback that returns
the earlier value at those points; the summary counts the points each name took from another
(``corner_points_taken_from``). An inlet written after its walls still carries the prescribed flow: the velocity normal
to it is raised by one factor at its own points (``boundary_values``). The summary gives the prescribed and the solved
flow rate (``prescribed_flow``), and a difference above ``flow2d.FLOW_RATE_LIMIT`` adds ``W-PRESCRIBED-FLOW``.

Corner tetrahedra: Taylor–Hood loses its inf-sup stability on a tetrahedron whose four vertices all carry a prescribed
velocity, and galerkin refuses it; the mesher makes one where prescribed boundaries meet. Each is split at its
centroid into four (conforming: no face is split, the new node is interior) for this kind's solve only.

Not exposed: galerkin's iterative solvers, ``initial_velocity``, a free (``None``) component and P1–P1; the keys
``element_order``, ``solver``, ``schur_complement`` and ``initial_velocity`` are refused by name. See
docs/packages/simcase/flow3d.md.
"""

from __future__ import annotations

import copy
import functools
import time
import warnings
from collections import Counter
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import mechanics3d as m3, results_common, thermal3d as t3, thermal3d_natural
from .diagnostics import DocumentError
from . import creeping_inertia, flow2d, straight_duct3d
from .flow2d import (FLOW_RATE_LIMIT, MIDPOINT_CHANGE_LIMIT, engine_words, leak_text, pressure_uncertain, print_run,
                     solve_noting_pressure, velocity_jump_note, wall_leaks)
from .registry import PhysicsKind, register
from .schema import Document

STOKES = "flow.stokes3d"
NAVIER_STOKES = "flow.navier_stokes3d"
TYPES = (STOKES, NAVIER_STOKES)
KIND_NAME = "flow3d"
RESULT_FORMATS = {STOKES: "flow.stokes3d-result-v1", NAVIER_STOKES: "flow.navier_stokes3d-result-v1"}
FIELD_LAYOUT = "flow3d-taylor-hood-p2p1-v1"
#: the boundary data of a flow entry, in the order they are read
BOUNDARY_KEYS = ("prescribed_velocity", "traction")
#: the material properties each type reads
MATERIAL_KEYS = {STOKES: ("dynamic_viscosity",), NAVIER_STOKES: ("dynamic_viscosity", "mass_density")}
_WORDS = {"dynamic_viscosity": "dynamic viscosity", "mass_density": "mass density"}
#: galerkin's direct-solve limit (velocity and pressure unknowns), checked before the solve
MAXIMUM_UNKNOWNS = 300_000

# ----------------------------------------------------------------------------- the solver choice (registration
# "iterative solvers for the 3D flow documents", revised after its review)

TRANSIENT3D = "flow.transient_navier_stokes3d"
#: the iterative solver each type offers (galerkin's own names); "direct" is every type's default
ITERATIVE = {STOKES: "minres-amg", NAVIER_STOKES: "gmres", TRANSIENT3D: "gmres"}
#: the iterative size bounds (unknowns): the engines' limits, or 11 GiB at the measured rate (registration section 5, R6)
ITERATIVE_UNKNOWNS = {STOKES: 1_071_949, NAVIER_STOKES: 580_000, TRANSIENT3D: 470_799}
#: the measured peak memory per unknown of each iterative path (KiB), on the machine of the registration's probes
ITERATIVE_KIB_PER_UNKNOWN = {STOKES: 4.9, NAVIER_STOKES: 19.6, TRANSIENT3D: 22.3}
#: the machine those bounds assume, named in every refusal
ASSUMED_MACHINE = "a 15 GiB, 4-vCPU Xeon at 2.1 GHz, one BLAS thread"
#: an iterative run whose estimate exceeds this share of the machine's memory is refused (R5)
MEMORY_SHARE = 0.75
#: R1: from this many unknowns a direct solve gets W-DIRECT-SOLVE-COST
DIRECT_COST_UNKNOWNS = 60_000
#: R1: the direct solve's cost laws, fitted to the compact cube of the registration's table (the worse shape):
#: (seconds, GiB, memory exponent) at DIRECT_COST_REFERENCE unknowns, time exponent DIRECT_TIME_EXPONENT
DIRECT_COST_REFERENCE = 73_834
DIRECT_TIME_EXPONENT = 2.45
DIRECT_COST = {STOKES: (193.0, 4.28, 1.55), NAVIER_STOKES: (988.0, 4.70, 1.57), TRANSIENT3D: (988.0, 4.70, 1.57)}
#: how fast (seconds, memory) those laws fall with ``compactness``, from ten shapes (docs, "Warnings")
DIRECT_COST_SHAPE = {STOKES: (1.5, 0.7), NAVIER_STOKES: (1.0, 0.25), TRANSIENT3D: (1.0, 0.25)}
#: the cross-section of a cube's mesh (``compactness``) over the square of the cube root of its nodes: 0.97 to 1.39 on seven meshes
SECTION_OF_CUBE = 1.25
#: R2: the largest MINRES relative_tolerance a document may set (the engine accepts all of (0, 1))
MAXIMUM_RELATIVE_TOLERANCE = 1e-6
#: R7 V1: with viscosity ratio r a document may set relative_tolerance at most max(TOLERANCE_FLOOR, 1e-6 / r)
TOLERANCE_FLOOR = 1e-10
#: R7 V2: from this viscosity ratio an iterative solve gets W-ITERATIVE-VISCOSITY-CONTRAST. Post hoc (2026-12-23): 1e6,
#: not the registered 1e7, because V1a measured MINRES 2.1e-4 off the direct solve at r = 1e6 (bound 1e-4). MINRES is right there since
#: 2027-01-02; the threshold stays, because many separate regions can still stop it at its iteration limit
VISCOSITY_CONTRAST_WARNING = 1e6
SCHUR_COMPLEMENTS = ("lsc", "pressure_mass")
#: a name through which less than this share of the largest flow rate passes has no pressure loss of its own (a wall that leaks a little)
CROSSING_SHARE = 1e-3
#: from this share of the flow through a name in the other direction, the run says so
RETURN_SHARE = 0.01


def face_mean(nodes, faces, values) -> float:
    """The mean over their area of a field that is linear on each of the triangles ``faces`` (F, 3)."""
    faces, values = np.asarray(faces, dtype=int), np.asarray(values, dtype=float)
    a, b, c = (np.asarray(nodes, dtype=float)[faces[:, k]] for k in range(3))
    area = np.linalg.norm(np.cross(b - a, c - a), axis=1)
    return float(area @ values[faces].mean(axis=1) / area.sum())


def solver_of(p) -> str:
    return p.get("solver") or "direct"


def solver_slots(p, type_name, refused):
    """The slots of the solver keys of one type (``p`` the slot prefix)."""
    out = [{"pattern": f"{p}.solver", "kind": "string"}]
    if type_name == STOKES:
        out += [{"pattern": f"{p}.relative_tolerance", "kind": "quantity", "quantity": "relative_tolerance",
                 "forms": ["BD", "AV"]},
                refused("schur_complement", f"{type_name}'s minres-amg takes no Schur-complement choice")]
    else:
        out += [{"pattern": f"{p}.schur_complement", "kind": "enum", "values": list(SCHUR_COMPLEMENTS)},
                refused("relative_tolerance", f"{type_name}'s gmres stops each linear solve at a residual tied to the "
                        "nonlinear one; relative_tolerance is not read")]
    return out


def check_solver_keys(doc, p, path, kind):
    """Refuse a solver key that does not apply, or an iterative solver without PyAMG (before meshing)."""
    solver = solver_of(p)
    allowed = ("direct", ITERATIVE[kind])
    if solver == "minres" and kind == STOKES:
        _refuse(f'{path}.solver: plain "minres" (no AMG) is not offered by {kind}; use "minres-amg" (or "direct")',
                f"{path}.solver")
    if solver not in allowed:
        _refuse(f"{path}.solver: {kind} takes {' or '.join(repr(a) for a in allowed)}, not {solver!r}",
                f"{path}.solver", "E-DOMAIN")
    if p.get("relative_tolerance") is not None:
        if solver != "minres-amg":
            _refuse(f'{path}.relative_tolerance: applies to solver "minres-amg" only', f"{path}.relative_tolerance")
        tol = float(p["relative_tolerance"])
        if not 0 < tol <= MAXIMUM_RELATIVE_TOLERANCE:
            _refuse(f"{path}.relative_tolerance: in (0, {MAXIMUM_RELATIVE_TOLERANCE:g}]; a looser MINRES tolerance can "
                    "report a wrong flow as solved", f"{path}.relative_tolerance", "E-DOMAIN")
    if p.get("schur_complement") is not None and solver != "gmres":
        _refuse(f'{path}.schur_complement: applies to solver "gmres" only', f"{path}.schur_complement")
    if solver != "direct":
        import importlib.util
        if importlib.util.find_spec("pyamg") is None:
            _refuse(f'{path}.solver: solver "{solver}" needs PyAMG, an optional package that is not installed: '
                    'pip install "galerkin[amg]"', f"{path}.solver", "E-DEPENDENCY-MISSING")


def machine_memory():
    """The machine's physical memory in bytes, or None where it cannot be read (standard library only)."""
    from .available_memory import physical_bytes
    return physical_bytes()


def compactness(mesh) -> float:
    """1 for a cube, less for a thin, elongated or folded body: the cross-section of its mesh over that of a cube of as many
    nodes. The largest cross-sections set the cost of the factors, so each layer of nodes, counted along the edges of the mesh from
    one end of the body to the other, weighs by its size: a long thin tube on a room adds layers and no cost."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import shortest_path
    tets, n = np.asarray(mesh.tets, dtype=int), len(mesh.nodes)
    ends = np.concatenate([tets[:, pair] for pair in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))])
    graph = coo_matrix((np.ones(len(ends)), (ends[:, 0], ends[:, 1])), shape=(n, n)).tocsr()
    far = 0
    for _sweep in range(3):                                           # from the node farthest from the last one
        steps = shortest_path(graph, directed=False, unweighted=True, indices=far)
        steps[~np.isfinite(steps)] = 0                                # another body
        far = int(np.argmax(steps))
    layers = np.bincount(steps.astype(int)).astype(float)
    return min(1.0, float(layers @ layers) / n / (SECTION_OF_CUBE * n ** (2.0 / 3.0)))


def direct_cost(kind, unknowns, steps=1, shape=1.0):
    """``(seconds, GiB)`` the registration's laws estimate for the direct solve (steps solves when transient) of a body of
    ``compactness`` ``shape``."""
    seconds, gib, memory_exponent = DIRECT_COST[kind]
    ratio = unknowns / DIRECT_COST_REFERENCE
    faster, smaller = DIRECT_COST_SHAPE[kind]
    return (seconds * ratio ** DIRECT_TIME_EXPONENT * steps * shape ** faster,
            gib * ratio ** memory_exponent * shape ** smaller)


def check_solver_size(doc, kind, unknowns, counted, steps=1, stretch=None, shape=1.0):
    """The size checks of the chosen solver (``counted`` the text of the count); returns the memory record kept in an
    iterative run's summary, or None for direct. A direct run from DIRECT_COST_UNKNOWNS gets W-DIRECT-SOLVE-COST; on
    a mesh stretched beyond galerkin's limit (``stretch``) it gives no iterative advice (R7 10.2)."""
    from physmat.units import Diagnostic
    name, p, path = _entry(doc) if kind != TRANSIENT3D else (None, *_sole(doc))
    solver = solver_of(p)
    if solver == "direct":
        if unknowns > MAXIMUM_UNKNOWNS:
            _refuse(f"mesh.element_size: {counted} = {unknowns:,} unknowns; the direct solve's limit is "
                    f"{MAXIMUM_UNKNOWNS:,}. Use a larger mesh.element_size, or the line "
                    f'"solver": "{ITERATIVE[kind]}".', "mesh.element_size", "E-MESH-COUNT")
        if unknowns >= DIRECT_COST_UNKNOWNS:
            from galerkin.navier_stokes3d import STRETCH_LIMIT
            seconds, gib = direct_cost(kind, unknowns, steps, shape)
            if stretch is not None and stretch > STRETCH_LIMIT:
                advice = (f"the mesh has cells stretched {stretch:.3g}:1 (above {STRETCH_LIMIT:g}), on which the "
                          "iterative solvers are not validated, so keep the direct solve")
            else:
                advice = (f'add the line "solver": "{ITERATIVE[kind]}" to the physics entry for the iterative solve, '
                          "which does not change this warning's meaning for the result")
            found = Diagnostic("W-DIRECT-SOLVE-COST", path,
                               f"{unknowns:,} unknowns: the direct solve is estimated at about {seconds:,.0f} s and "
                               f"{gib:.1f} GiB, an estimate from the cross-section of this body on one machine "
                               f"({ASSUMED_MACHINE}); it was 0.5 to 6 times the time measured on other shapes. {advice}")
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)
        return None
    estimate = unknowns * ITERATIVE_KIB_PER_UNKNOWN[kind] * 1024
    memory = machine_memory()
    if unknowns > ITERATIVE_UNKNOWNS[kind]:
        _refuse(f"mesh.element_size: {counted} = {unknowns:,} unknowns; the {solver} bound is "
                f"{ITERATIVE_UNKNOWNS[kind]:,} (about {estimate / 1024 ** 3:.1f} GiB at the measured rate, on "
                f"{ASSUMED_MACHINE}; the bound scales with the machine's memory). Use a larger mesh.element_size.",
                "mesh.element_size", "E-MESH-COUNT")
    if memory is not None and estimate > MEMORY_SHARE * memory:
        _refuse(f"mesh.element_size: {unknowns:,} unknowns need about {estimate / 1024 ** 3:.1f} GiB with {solver}, "
                f"more than {MEMORY_SHARE:.0%} of this machine's {memory / 1024 ** 3:.1f} GiB. Use a larger "
                "mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")
    return memory_record(kind, solver, unknowns)


def check_stretch(doc, kind, mesh):
    """With an iterative solver, ``W-ITERATIVE-STRETCHED-CELLS`` when a tetrahedron of the solve mesh is stretched
    beyond the engine's limit (the engine's own measure and words); returns the stretch, or None for direct."""
    from physmat.units import Diagnostic
    from galerkin.navier_stokes3d import STRETCH_LIMIT, cell_stretch
    name, p, path = _entry(doc) if kind != TRANSIENT3D else (None, *_sole(doc))
    solver = solver_of(p)
    if solver == "direct":
        return None
    stretch = cell_stretch(mesh)
    if stretch > STRETCH_LIMIT:
        found = Diagnostic("W-ITERATIVE-STRETCHED-CELLS", path,
                           f"the mesh has a tetrahedron whose longest edge is {stretch:.3g} times its shortest (above "
                           f"{STRETCH_LIMIT:g}); the {solver} solver is not validated on stretched cells and may stop "
                           'without converging. Use "solver": "direct", or a mesh without stretched cells')
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    return stretch


def check_viscosity_contrast(doc, kind, viscosity):
    """R7: the viscosity ratio r of the fluid regions (``viscosity``: {region: Pa s}) bounds the MINRES tolerance a
    document may set (V1, E-DOMAIN), and from VISCOSITY_CONTRAST_WARNING an iterative solve is warned (V2)."""
    from physmat.units import Diagnostic
    name, p, path = _entry(doc) if kind != TRANSIENT3D else (None, *_sole(doc))
    solver = solver_of(p)
    values = [float(v) for v in viscosity.values()]
    ratio = max(values) / min(values) if values else 1.0
    if solver == "direct":
        return ratio
    if p.get("relative_tolerance") is not None:
        limit = max(TOLERANCE_FLOOR, MAXIMUM_RELATIVE_TOLERANCE / ratio)
        if float(p["relative_tolerance"]) > limit:
            _refuse(f"{path}.relative_tolerance: the regions' viscosities differ by a factor {ratio:.3g}, so MINRES may "
                    f"set at most {limit:.3g} (1e-6 over the ratio, and never above the default 1e-10 from a ratio of "
                    "1e4); a looser tolerance returns a wrong flow as solved. Leave relative_tolerance out, or use "
                    '"solver": "direct"', f"{path}.relative_tolerance", "E-DOMAIN")
    if ratio >= VISCOSITY_CONTRAST_WARNING:
        found = Diagnostic("W-ITERATIVE-VISCOSITY-CONTRAST", f"{path}.solver",
                           f"the regions' viscosities differ by a factor {ratio:.3g}. From {VISCOSITY_CONTRAST_WARNING:g} on "
                           + ("many separate regions can stop the minres-amg solver at its iteration limit (it then refuses); "
                              'use "solver": "direct" there' if solver == "minres-amg" else
                              f'the {solver} solver stops without converging, as measured on two layers; use "solver": "direct"'))
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)
    return ratio


def memory_record(kind, solver, unknowns):
    """What an iterative run prints and keeps: the memory estimate and what it was compared with (R5)."""
    estimate = unknowns * ITERATIVE_KIB_PER_UNKNOWN[kind] * 1024
    memory = machine_memory()
    return {"solver": solver, "unknowns": int(unknowns), "memory_estimate_gib": round(estimate / 1024 ** 3, 3),
            "machine_memory_gib": None if memory is None else round(memory / 1024 ** 3, 3),
            "compared_with": (f"{MEMORY_SHARE:.0%} of the machine's memory" if memory is not None else
                              f"the fixed bound for {ASSUMED_MACHINE}")}


def memory_line(memory):
    machine = ("" if memory["machine_memory_gib"] is None else
               f" against this machine's {memory['machine_memory_gib']:.1f} GiB")
    return (f"{memory['solver']}: {memory['unknowns']:,} unknowns, about {memory['memory_estimate_gib']:.2f} GiB "
            f"estimated{machine} (compared with {memory['compared_with']})")


def solver_lines(p, solved, memory):
    """The log lines of a document that names its solver (none otherwise: a document without one prints as before)."""
    if p.get("solver") is None:
        return []
    lines = [f"solver: {solver_of(p)}"]
    count = getattr(solved, "linear_iterations", None)
    if count is not None:
        total = count if isinstance(count, int) else sum(count)
        lines.append(f"linear iterations: {total}" + ("" if isinstance(count, int) else f" over {len(count)} solves"))
    if memory is not None:
        lines.append(memory_line(memory))
    return lines


def solver_summary(p, solved, memory):
    """The summary keys of a document that names its solver (none otherwise, so the summary's bytes do not change)."""
    if p.get("solver") is None:
        return {}
    out = {"solver": solver_of(p)}
    count = getattr(solved, "linear_iterations", None)
    if count is not None:
        out["linear_iterations"] = int(count) if isinstance(count, int) else [int(k) for k in count]
    residual = getattr(solved, "linear_relative_residual", None)
    if residual is not None:
        out["linear_relative_residual"] = float(residual)
    if memory is not None:
        out["memory"] = dict(memory)
    return out


def _sole(doc):
    name, p = next(iter(doc.si["physics"].items()))
    return p, f"physics.{name}"


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _entry_slots(type_name):
    p = "physics.*{" + type_name + "}"

    def refused(key, message):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}

    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
           {"pattern": f"{p}.prescribed_velocity", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.prescribed_velocity.*", "kind": "quantity", "quantity": "velocity",
            "forms": ["SL", "TA"]},
           {"pattern": f"{p}.traction", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.traction.*", "kind": "quantity", "quantity": "traction", "forms": ["SL", "TA"]},
           {"pattern": f"{p}.body_force_density", "kind": "quantity", "quantity": "body_force_density",
            "forms": ["SL", "TA"], "default": None,
            "default_reason": "absent: no body force (no value is assumed)"},
           refused("element_order", f"{type_name} is Taylor–Hood (P2 velocity, P1 pressure) only; element_order is "
                   "not read"),
           *solver_slots(p, type_name, refused),
           refused("initial_velocity", f"{type_name} starts from the Stokes flow; initial_velocity is not read"),
           refused("supports", f"{type_name} holds the fluid by prescribed_velocity (a wall is [0, 0, 0] m/s)"),
           refused("gauge_pressure", f"{type_name} takes a pressure as a traction: -p n written out")]
    out += [refused(key, f"{type_name} takes it from materials.<m>") for key in MATERIAL_KEYS[NAVIER_STOKES]]
    return out


def flow3d_slots():
    """The physics slots of the 3D flow types (``simcase.slots``), data only."""
    out = []
    for type_name in TYPES:
        out += _entry_slots(type_name)
    results = {"save_fields": True, "plots": False}
    out += [{"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {t: list(MATERIAL_KEYS[t]) for t in TYPES}},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": results,
             "default_reason": "structural default of flow documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of flow documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of flow documents (headless)"},
            {"pattern": "study", "kind": "override", "default": {"type": "single"},
             "default_reason": "structural default: one steady solve"}]
    return tuple(out)


def _refuse_03(tree):
    """A 3D flow document has a version 1 block with one ``3d`` component."""
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", "3D flow takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension",
                "3D flow takes a 3d component; 2d and axisymmetric regions take flow.stokes2d or flow.navier_stokes2d")
    return None


# ----------------------------------------------------------------------------- validation

def _entry(doc):
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    if not isinstance(name, str) or not name.isidentifier():
        _refuse("physics: name must be an identifier", f"physics.{name}")
    return name, p, f"physics.{name}"


def _check_materials(doc, plan, kind):
    materials = doc.si.get("materials") or {}
    for region, mname in plan.regions.items():
        where = f"materials.{mname}"
        if mname is None or mname not in materials:
            _refuse(f"{where}: region {region!r} names material {mname!r}, which materials does not give", where,
                    "E-MATERIAL-UNKNOWN")
        for key in MATERIAL_KEYS[kind]:
            if key not in materials[mname]:
                _refuse(f"{where}.{key}: {mname} gives no {_WORDS[key]}; {kind} needs {key} for every material",
                        f"{where}.{key}", "E-PROPERTY-MISSING")
            value = materials[mname][key]
            if isinstance(value, complex) or not np.isfinite(float(value)) or float(value) <= 0:
                _refuse(f"{where}.{key}: the {_WORDS[key]} must be a finite real number > 0", f"{where}.{key}",
                        "E-DOMAIN")


def validate(doc) -> None:
    from physmat.units import Diagnostic
    if doc.si is None:
        _refuse('3D flow reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = _entry(doc)
    kind = p["type"]
    mesh = doc.si.get("mesh") or {}
    if "element_size" not in mesh:
        _refuse(f'mesh.element_size: required by {kind} (for example "0.5 mm")', "mesh.element_size", "E-KEY-MISSING")
    for key in ("subdivision_count", "minimum_angle", "grading"):
        if key in (doc.data.get("mesh") or {}):
            _refuse(f"mesh.{key}: {kind} does not take {key}", f"mesh.{key}", "E-KEY-UNKNOWN")
    plan = t3._plan(doc, kind)
    comp = doc.component
    _check_materials(doc, plan, kind)
    if not p.get("prescribed_velocity"):
        _refuse(f"{path}.prescribed_velocity: name at least one boundary with a prescribed velocity (a wall is "
                "[0, 0, 0] m/s); without one the flow's rigid motion is not fixed", f"{path}.prescribed_velocity",
                "E-KEY-MISSING")
    owner = {}
    for key in BOUNDARY_KEYS:
        for boundary, value in (p.get(key) or {}).items():
            at = f"{path}.{key}.{boundary}"
            m3._check_name(plan, comp, boundary, at, "A prescribed velocity" if key == "prescribed_velocity"
                           else "A traction")
            if boundary in owner:
                _refuse(f"{at}: {boundary!r} is also in {owner[boundary]}; give each boundary one condition", at)
            owner[boundary] = key
            _vector3(value, at, key)
    if p.get("body_force_density") is not None:
        _vector3(p["body_force_density"], f"{path}.body_force_density", "body_force_density")
    for tag, (free, total) in sorted(t3.default_boundaries(plan, comp, list(owner), path).items()):
        if free:
            where = f"{path}.traction.{tag}"
            text = (f"boundary {tag!r} has no condition: it is stress-free (traction 0 Pa), so fluid may cross it; "
                    "give a wall prescribed_velocity [0, 0, 0] m/s") if free == total else (
                    f"boundary {tag!r} is partly stress-free: {free} of {total} faces have no condition")
            found = Diagnostic("I-DEFAULT-BOUNDARY", where, text)
            if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
                doc.diagnostics.append(found)
    if doc.si["study"] != {"type": "single"}:
        _refuse(f'study: {kind} supports only {{"type": "single"}}', "study.type")
    if doc.si["results"].get("plots"):
        _refuse(f"results.plots: {kind} is headless; set results.plots to false", "results.plots")
    check_solver_keys(doc, p, path, kind)
    duct = straight_duct3d.expected(doc, {b: np.array(v, dtype=float) for b, v in p["prescribed_velocity"].items()})
    flow2d._flag_laminar_limit(doc, duct and duct[0])


def _vector3(value, at, key):
    if isinstance(value, (int, float)) or len(value) != 3:
        _refuse(f"{at}: {key} is a global [x, y, z] vector of three entries", at, "E-VALUE-FORM")
    out = tuple(float(v) for v in value)
    if not all(np.isfinite(out)):
        _refuse(f"{at}: {key} must be finite", at, "E-DOMAIN")
    return out


# ----------------------------------------------------------------------------- mesh and solver inputs

def tagged_mesh(doc, mesh, built):
    """``(mesh, {key: tag})``: ``mesh`` with each boundary name of the entry as a face tag (a name that is not a face
    tag of the mesh is added as ``selection:<name>``, taken out of the tags it overlaps, so every exterior face keeps
    exactly one tag). Refused: a name that selects no mesh face, two names that share a mesh triangle."""
    name, p, path = _entry(doc)
    faces_of, tag_of, extra = {}, {}, {}
    for key in BOUNDARY_KEYS:
        for boundary in p.get(key) or {}:
            faces = thermal3d_natural.selection_faces(doc, mesh, built, boundary)
            if not len(faces):
                _refuse("selects no mesh face", f"{path}.{key}.{boundary}", "E-SELECTION-UNKNOWN")
            faces_of[(key, boundary)] = faces
    seen = {}
    for (key, boundary), faces in faces_of.items():
        for face in thermal3d_natural.face_keys(faces):
            if face in seen:
                other = seen[face]
                at = f"{path}.{key}.{boundary}"
                _refuse(f"{at}: {boundary!r} shares mesh faces with {other!r}; give each face one condition", at)
            seen[face] = boundary
    for (key, boundary), faces in faces_of.items():
        tagged = mesh.tagged_faces.get(boundary)
        if tagged is not None and thermal3d_natural.face_keys(tagged) == thermal3d_natural.face_keys(faces):
            tag_of[boundary] = boundary
        else:
            tag_of[boundary] = f"selection:{boundary}"
            extra[tag_of[boundary]] = faces
    if extra:
        mesh = copy.copy(mesh)
        mesh.tagged_faces = m3._retagged(mesh.tagged_faces, extra)
        mesh.boundary = {tag: np.unique(f) for tag, f in mesh.tagged_faces.items()}
    return mesh, tag_of


def split_corner_tetrahedra(mesh, tags):
    """``(mesh, count)``: a copy of ``mesh`` in which each tetrahedron whose four vertices all lie on faces of ``tags``
    (the prescribed-velocity tags) is split at its centroid into four, or ``mesh`` itself and 0.

    Conforming: the four new tetrahedra keep the old faces, the new node is interior (no tag holds it), the region is
    kept and the face tags are unchanged. Deterministic: tetrahedra in index order, each new node appended after the
    mesh's nodes, the four new tetrahedra (the old one with vertex k replaced by the centroid, k = 0..3) appended in
    that order. Only this kind's solve uses the split mesh."""
    from galerkin.mesh3d import Mesh3D
    held = set()
    for tag in tags:
        held.update(np.asarray(mesh.tagged_faces[tag], dtype=int).ravel().tolist())
    tets = np.asarray(mesh.tets, dtype=int)
    if not held:
        return mesh, 0
    mask = np.zeros(len(mesh.nodes), dtype=bool)
    mask[sorted(held)] = True
    corner = np.flatnonzero(mask[tets].all(axis=1))
    if not len(corner):
        return mesh, 0
    nodes = np.asarray(mesh.nodes, dtype=float)
    regions = np.asarray(mesh.regions)
    keep = np.ones(len(tets), dtype=bool)
    keep[corner] = False
    added_nodes, added_tets, added_regions = [], [], []
    for k, i in enumerate(corner.tolist()):
        t = tets[i]
        centre = len(nodes) + k
        added_nodes.append(nodes[t].sum(axis=0) / 4.0)
        for j in range(4):
            new = t.copy()
            new[j] = centre
            added_tets.append(new)
        added_regions += [regions[i]] * 4
    split = Mesh3D(np.concatenate([nodes, np.array(added_nodes)]),
                   np.concatenate([tets[keep], np.array(added_tets, dtype=int)]),
                   regions=np.concatenate([regions[keep], np.array(added_regions, dtype=regions.dtype)]),
                   region_names=list(mesh.region_names),
                   tagged_faces={k: np.array(v, copy=True) for k, v in mesh.tagged_faces.items()},
                   interior_faces={k: np.array(v, copy=True) for k, v in mesh.interior_faces.items()})
    return split, int(len(corner))


def boundary_values(quadratic, prescribed):
    """``(velocities, taken, corrected)``: the boundary velocities the solve is given, from ``{tag: (u, v, w)}`` in the
    document's order. ``quadratic`` is the ``galerkin.QuadraticMesh3D`` the solve runs on.

    ``velocities`` is ``{tag: velocity or callback}`` and ``taken`` ``{tag: {earlier tag: points}}``: a P2 point two tags
    hold keeps the value of the tag written first. A tag sharing no point is handed on as its constant.

    An inlet whose rim an earlier wall holds at rest would carry less than its prescribed flow: the P2 integral over a
    face weighs its three edge midpoints alike and one on the wall counts as zero. The velocity normal to the inlet is
    therefore multiplied, at all of the inlet's own points, by the one factor that makes its flow the prescribed one.
    Nothing changes where no flow is missing (an inlet written before the walls, a boundary moving along itself), nor
    where the factor would differ from 1 by more than ``flow2d.MIDPOINT_CHANGE_LIMIT``. ``corrected`` is
    ``{tag: (factor, points)}`` of the tags that were changed."""
    points_of = np.asarray(quadratic.nodes, dtype=float)
    outward = {tuple(sorted(f)): f for f in quadratic.linear_mesh.outward_boundary_faces().tolist()}
    held = np.full((len(points_of), 3), np.nan)                          # the velocity a point has been given
    owner = {}                                                           # point -> the first tag holding it
    out, taken, corrected = {}, {}, {}
    for tag, value in prescribed.items():
        value = np.asarray(value, dtype=float)
        lifted = np.asarray(quadratic.tagged_faces[tag])                 # six-node faces: vertices, then midpoints
        dofs = np.unique(lifted)
        shared = np.array([d in owner for d in dofs.tolist()])
        if shared.any():
            taken[tag] = dict(Counter(owner[d] for d in dofs[shared].tolist()))
        own = dofs[~shared]
        held[own] = value
        factor = _flow_factor(points_of, lifted, outward, value, held, own) if shared.any() else None
        if factor is not None:
            normal = _point_normals(points_of, lifted, outward)[own]
            held[own] = value + (factor - 1.0) * (normal @ value)[:, None] * normal
            corrected[tag] = (factor, int(len(own)))
        for d in own.tolist():
            owner[d] = tag
        changed = dofs[np.any(held[dofs] != value, axis=1)]
        out[tag] = (_callback(tuple(value.tolist()), {tuple(points_of[d].tolist()): held[d] for d in changed.tolist()})
                    if shared.any() else tuple(value.tolist()))
    return out, taken, corrected


def _face_vectors(points, lifted, outward) -> np.ndarray:
    """(F, 3) area vectors of six-node faces, out of the fluid."""
    a, b, c = points[np.array([outward[tuple(sorted(f))] for f in lifted[:, :3].tolist()])].transpose(1, 0, 2)
    return 0.5 * np.cross(b - a, c - a)


def _point_normals(points, lifted, outward) -> np.ndarray:
    """(P, 3) unit normals at the points of ``lifted``, the area-weighted mean over the faces that meet there."""
    total = np.zeros((len(points), 3))
    np.add.at(total, lifted, _face_vectors(points, lifted, outward)[:, None, :])
    length = np.linalg.norm(total, axis=1)
    return np.divide(total, length[:, None], out=total, where=length[:, None] > 0)


def _flow_factor(points, lifted, outward, value, held, own):
    """The factor on the normal velocity at the points ``own`` that restores the flow of ``value`` through the faces
    ``lifted``; None when no flow is missing, there is no net flow, or the change is over the limit."""
    weight = np.zeros((len(points), 3))                                  # flow = sum of velocity . weight, midpoints only
    np.add.at(weight, lifted[:, 3:], _face_vectors(points, lifted, outward)[:, None, :] / 3.0)
    middles = np.unique(lifted[:, 3:])
    weight = weight[middles]
    short = value - held[middles]
    size = np.linalg.norm(weight, axis=1)
    part = np.einsum("ij,ij->i", short, weight)
    missing = float(np.sum(np.where(np.abs(part) <= 1e-12 * np.linalg.norm(short, axis=1) * size, 0.0, part)))
    speed = float(np.linalg.norm(value))
    scale = speed * float(size.sum())
    if abs(missing) <= 1e-13 * scale or abs(float(np.sum(weight @ value))) <= 1e-12 * scale:
        return None
    carried = float(np.sum(weight[np.isin(middles, own)] @ value))
    # a coarse pipe needs exactly 1.5: the margin keeps round-off from deciding it
    if abs(missing) > (1.0 + 1e-9) * MIDPOINT_CHANGE_LIMIT * abs(carried):
        return None
    return 1.0 + missing / carried


def _callback(value, override):
    """The velocity ``value``, or ``override[point]`` at the points that have one. ``reads``: what it returns depends on."""
    def velocity(points):
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        out = np.empty((len(points), 3))
        out[...] = value
        for i, pt in enumerate(points.tolist()):
            hit = override.get(tuple(pt))
            if hit is not None:
                out[i] = hit
        return out
    velocity.reads = (value, override)
    return velocity


def dry_inlets(quadratic, authored, prescribed, tag_of):
    """The boundary names whose authored velocity (``{name: vector}``) passes their faces but whose every node
    ``corner_rule`` gave to an earlier name, so that the values solved with (``prescribed``, by tag) pass none of them."""
    out = []
    for boundary, vector in authored.items():
        value = prescribed[tag_of[boundary]]
        if not callable(value):
            continue
        faces = np.asarray(quadratic.tagged_faces[tag_of[boundary]])
        corner, middle = quadratic.nodes[faces[:, :3]], quadratic.nodes[faces[:, 3:]]
        normal = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        least = 1e-9 * np.linalg.norm(vector)
        kept = value(middle.reshape(-1, 3)).reshape(middle.shape)       # a P2 flux is the sum over the edge midpoints
        if np.any(np.abs(normal @ np.asarray(vector, dtype=float)) > least) and not np.any(
                np.abs(np.einsum("fmi,fi->fm", kept, normal)) > least):
            out.append(boundary)
    return out


def document_velocities(doc, tag_of) -> dict:
    """``{tag: (u, v, w)}`` in m/s of the document's ``prescribed_velocity``, in its order."""
    return {tag_of[b]: tuple(float(c) for c in v) for b, v in _entry(doc)[1]["prescribed_velocity"].items()}


def solver_arguments(doc, quadratic, region_materials, tag_of):
    """``(keyword arguments of the galerkin solve, corner points taken)`` of a validated document on the
    ``galerkin.QuadraticMesh3D`` the solve runs on."""
    _name, p, _path = _entry(doc)
    materials = doc.si.get("materials") or {}
    prescribed, taken, _corrected = boundary_values(quadratic, document_velocities(doc, tag_of))
    traction = {tag_of[b]: tuple(float(c) for c in v) for b, v in (p.get("traction") or {}).items()}
    body = p.get("body_force_density")
    kwargs = {"dynamic_viscosity": {r: float(materials[m]["dynamic_viscosity"]) for r, m in region_materials.items()},
              **({"mass_density": {r: float(materials[m]["mass_density"]) for r, m in region_materials.items()}}
                 if p["type"] == NAVIER_STOKES else {}),
              "prescribed_velocity": prescribed, "traction": traction or None,
              "body_force_density": None if body is None else tuple(float(c) for c in body)}
    if p.get("solver") is not None:
        kwargs["solver"] = p["solver"]
    if p.get("relative_tolerance") is not None:
        kwargs["relative_tolerance"] = float(p["relative_tolerance"])
    if p.get("schur_complement") is not None:
        kwargs["schur_complement"] = p["schur_complement"]
    return kwargs, taken


def requested_flow(mesh, prescribed) -> dict:
    """``{tag: outward m^3/s}`` of the document's constant velocities ``{tag: (u, v, w)}`` over the faces of each tag,
    a face two tags hold with the velocity of the tag written first. A tag without a net flow is left out."""
    outward = {tuple(sorted(f)): f for f in np.asarray(mesh.outward_boundary_faces(), dtype=int).tolist()}
    nodes = np.asarray(mesh.nodes, dtype=float)
    first, faces_of = {}, {}
    for tag, value in prescribed.items():
        faces_of[tag] = [tuple(sorted(f)) for f in np.asarray(mesh.tagged_faces[tag], dtype=int).tolist()]
        for face in faces_of[tag]:
            first.setdefault(face, value)
    out = {}
    for tag, faces in faces_of.items():
        a, b, c = nodes[np.array([outward[f] for f in faces])].transpose(1, 0, 2)
        area = 0.5 * np.cross(b - a, c - a)
        velocity = np.array([first[f] for f in faces], dtype=float)
        parts = np.einsum("ij,ij->i", velocity, area)
        scale = float(np.sum(np.linalg.norm(velocity, axis=1) * np.linalg.norm(area, axis=1)))
        if abs(parts.sum()) > 1e-12 * scale:                            # not the round-off of a motion along the faces
            out[tag] = float(parts.sum())
    return out


@contextmanager
def cells_across_noted(doc, dry=()):
    """Around a 3D flow solve: galerkin's ``CellsAcrossWarning`` becomes ``W-CELLS-ACROSS`` at ``mesh.element_size`` in
    ``doc``'s diagnostics, in place of one an earlier solve of the same document left; any other warning goes on as it
    was. ``dry`` names the boundaries of ``dry_inlets``, reported under the same code instead of the engine's text."""
    from galerkin.stokes3d import CellsAcrossWarning
    from physmat.units import Diagnostic
    from .diagnostics import DiagnosticList
    doc.diagnostics = DiagnosticList(d for d in doc.diagnostics if d.code != "W-CELLS-ACROSS")
    caught = []
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", CellsAcrossWarning)
            yield
    finally:
        for w in caught:
            if issubclass(w.category, CellsAcrossWarning):
                if not dry:
                    doc.diagnostics.append(Diagnostic("W-CELLS-ACROSS", "mesh.element_size",
                                                      f"{w.message} (a smaller mesh.element_size)"))
            else:
                warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
        if dry:
            doc.diagnostics.append(Diagnostic("W-CELLS-ACROSS", "mesh.element_size", (
                f"no fluid enters or leaves through {', '.join(map(repr, dry))}: every velocity node there also lies on a "
                "boundary named earlier in prescribed_velocity and keeps that one's value; use a smaller "
                "mesh.element_size, at least 3 cells across")))


def fluid_of(doc, region_materials):
    """``(density, viscosity)`` of the one fluid of a run, or None for two fluids or without a density (``straight_duct3d``)."""
    materials = doc.si.get("materials") or {}
    return straight_duct3d.one_fluid(set((region_materials or {}).values()), {m: v.get("mass_density") for m, v in materials.items()},
                                     {m: v.get("dynamic_viscosity") for m, v in materials.items()})


def solved_duct_flow(fluid, mesh, velocities, edges, velocity):
    """``straight_duct3d.flow_values`` of a solved flow (``edges``, P2 ``velocity``) of ``fluid`` (``fluid_of``, or None) in a
    straight duct of ``mesh`` with the prescribed ``velocities`` ``{tag: (3,)}``, at its mean speed; else None."""
    duct = fluid and straight_duct3d.find(mesh, velocities)
    return duct and straight_duct3d.flow_values(duct, duct.mean_speed(len(mesh.nodes), edges, velocity), *fluid)


def creeping_check(entry, region_materials, materials, mesh, velocities, solved):
    """``creeping_inertia.judge`` of a solved creeping flow on ``mesh`` (face tags the keys of ``velocities``, ``{tag: (3,)}``);
    ``entry`` gives the body force and ``materials`` the density. ``NotJudged`` says why not."""
    density = creeping_inertia.conditions(entry, set(region_materials.values()), materials)
    faces, opposite = creeping_inertia.outer_faces(mesh.tets)
    still, given = np.zeros(len(faces), dtype=bool), np.zeros(len(faces), dtype=bool)
    keys = straight_duct3d._rows(faces, len(mesh.nodes))
    order = np.argsort(keys)
    for tag, value in velocities.items():
        rows = straight_duct3d._rows(mesh.tagged_faces[tag], len(mesh.nodes))
        at = order[np.minimum(np.searchsorted(keys[order], rows), len(keys) - 1)]
        if np.any(keys[at] != rows):
            raise creeping_inertia.NotJudged("a velocity is prescribed inside the fluid")
        given[at], still[at] = True, not any(value)
    return creeping_inertia.judge(np.asarray(mesh.nodes, dtype=float), mesh.tets, np.asarray(solved.edges),
                                  np.asarray(solved.velocity), faces, opposite, still, given, density,
                                  float(solved.viscous_dissipation), solved.mesh)


def prescribed_duct_flow(mesh, velocities, fluid):
    """``straight_duct3d.flow_values`` of the prescribed velocities ``{tag: (3,)}`` on a fluid's mesh, or None."""
    duct = fluid and straight_duct3d.find(mesh, velocities)
    speed = duct and straight_duct3d.prescribed_speed(mesh, duct, velocities)
    return None if speed is None else straight_duct3d.flow_values(duct, speed, *fluid)


def solve(doc, quadratic, kwargs):
    """galerkin's solve of the document's type with ``kwargs`` (``solver_arguments``)."""
    if _entry(doc)[1]["type"] == NAVIER_STOKES:
        from galerkin.navier_stokes3d import solve_navier_stokes_3d
        return solve_navier_stokes_3d(quadratic, **kwargs)
    from galerkin.stokes3d import solve_stokes_3d
    return solve_stokes_3d(quadratic, **kwargs)


def solve_reported(doc, quadratic, kwargs, tag_of, region_materials=None):
    """``solve``, with galerkin's refusals as ``DocumentError`` at the physics entry and a passage of too few cells
    in the diagnostics of ``doc`` (``cells_across_noted``). With ``region_materials`` a flow that does not converge in a straight
    duct above ``flow2d.LAMINAR_LIMIT`` also says its Reynolds number."""
    from galerkin.navier_stokes import NavierStokesConvergenceError
    _name, p, path = _entry(doc)
    authored = {b: tuple(float(c) for c in v) for b, v in p["prescribed_velocity"].items()}
    try:
        with cells_across_noted(doc, dry_inlets(quadratic, authored, kwargs["prescribed_velocity"], tag_of)):
            return solve_noting_pressure(doc, path, solve, doc, quadratic, kwargs)
    except NavierStokesConvergenceError as exc:
        history = getattr(exc, "history", ())
        if "iterative linear solve did not converge" in str(exc):
            raise DocumentError(f"{path}.solver: {exc}", path=f"{path}.solver", code="E-DOMAIN") from exc
        last = f"; last normalized residual {history[-1]:.3g}" if history else ""
        raise DocumentError(f"{path}: the Navier–Stokes iteration does not converge ({engine_words(exc)}; "
                            f"{len(history)} steps"
                            f"{last}); the Reynolds number may be too high for a start from the Stokes flow: lower the "
                            "velocity or the density, or raise the viscosity" + flow2d.added_words(lambda: prescribed_duct_flow(
                                quadratic.linear_mesh, document_velocities(doc, tag_of), fluid_of(doc, region_materials))),
                            path=path, code="E-DOMAIN") from exc
    except ImportError as exc:                       # galerkin's AMGUnavailableError: PyAMG went missing
        raise DocumentError(f"{path}.solver: {exc}", path=f"{path}.solver", code="E-DEPENDENCY-MISSING") from exc
    except ValueError as exc:
        if str(exc).startswith("MINRES stopped"):
            mixed = len({float(v) for v in kwargs["dynamic_viscosity"].values()}) > 1
            hint = ("; many separate regions of another viscosity need many iterations" if mixed else
                    ", or a mesh without stretched cells")
            raise DocumentError(f'{path}.solver: {exc}. Use "solver": "direct"{hint}',
                                path=f"{path}.solver", code="E-DOMAIN") from exc
        raise DocumentError(f"{path}: {exc}", path=path, code="E-CONTRACT") from exc


def check_size(mesh, quadratic, doc=None):
    """The size checks of the document's solver; returns the iterative memory record (None for direct)."""
    unknowns = 3 * int(quadratic.num_nodes) + int(mesh.num_nodes)
    counted = f"{int(quadratic.num_nodes):,} P2 velocity nodes × 3 + {int(mesh.num_nodes):,} pressure nodes"
    if doc is None:
        if unknowns > MAXIMUM_UNKNOWNS:
            _refuse(f"mesh.element_size: {counted} = {unknowns:,} unknowns; the direct solve's limit is "
                    f"{MAXIMUM_UNKNOWNS:,}. Use a larger mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")
        return None
    from galerkin.navier_stokes3d import cell_stretch
    record = check_solver_size(doc, _entry(doc)[1]["type"], unknowns, counted, stretch=cell_stretch(mesh),
                               shape=compactness(mesh))
    check_stretch(doc, _entry(doc)[1]["type"], mesh)
    return record


def prepare(doc, mesh, route, built):
    """``(solve mesh (Mesh3D), its QuadraticMesh3D, region materials, kwargs, corner points taken, split count)``
    of a validated document on its built mesh: everything ``run`` hands to galerkin."""
    from galerkin import QuadraticMesh3D
    name, p, _path = _entry(doc)
    tagged, tag_of = tagged_mesh(doc, mesh, built)
    solve_mesh, split = split_corner_tetrahedra(tagged, [tag_of[b] for b in p["prescribed_velocity"]])
    quadratic = QuadraticMesh3D(solve_mesh)
    check_size(solve_mesh, quadratic, doc)
    region_materials = t3._region_materials(doc, mesh)
    kwargs, taken = solver_arguments(doc, quadratic, region_materials, tag_of)
    check_viscosity_contrast(doc, p["type"], kwargs["dynamic_viscosity"])
    return solve_mesh, quadratic, region_materials, kwargs, taken, split, tag_of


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
    doc.diagnostics.extend(t3.mesh_diagnostics(doc, mesh, route, built))
    return _finish(doc, mesh, route, built, t0, verbose)


def solve_flow3d(doc, mesh, verbose=True):
    """Solve a ``flow.stokes3d`` or ``flow.navier_stokes3d`` document on an existing mesh: ``build_thermal3d_mesh``'s
    result for the document (the route the kind meshes on), or its ``mesh3d_from_arrays`` read-back. The boundary
    names are tagged, the corner tetrahedra split and the size bound checked as ``run`` does; the result is
    ``simcase.run``'s, bit for bit, with no mesh time. A mesh of another route, and
    one of another body than the component's, is refused (``thermal3d._accept``)."""
    document, mesh, route, built = _accepted(doc, mesh, "solve_flow3d")
    document.diagnostics.extend(t3.mesh_diagnostics(document, mesh, route, built))
    return _finish(document, mesh, route, built, None, verbose)


def check_flow3d(doc, mesh) -> dict:
    """A ``flow.stokes3d`` or ``flow.navier_stokes3d`` document on a kept mesh as ``solve_flow3d`` takes it, without
    solving: the boundary names tagged, the corner tetrahedra split and galerkin's size bound checked (refused as
    ``run`` refuses them). Returns ``{"tetrahedra", "split_corner_tetrahedra", "velocity_nodes", "pressure_nodes",
    "unknowns"}`` of the mesh the solve would run on."""
    document, mesh, route, built = _accepted(doc, mesh, "check_flow3d")
    solve_mesh, quadratic, _materials, _kwargs, _taken, split, _tags = prepare(document, mesh, route, built)
    nv, n2 = int(solve_mesh.num_nodes), int(quadratic.num_nodes)
    return {"tetrahedra": int(len(solve_mesh.tets)), "split_corner_tetrahedra": int(split), "velocity_nodes": n2,
            "pressure_nodes": nv, "unknowns": 3 * n2 + nv}


def _accepted(doc, mesh, name):
    from .schema import Document as _Document
    document = doc if isinstance(doc, _Document) else _Document.from_dict(copy.deepcopy(doc))
    document.validate()
    if document.sole_physics()[1].get("type") not in TYPES:
        raise DocumentError(f"{name} takes a {STOKES} or {NAVIER_STOKES} document", path="physics",
                            code="E-CONTRACT")
    document = document.copy()
    document.validate()
    mesh, route, built = t3._accept(document, mesh)
    return document, mesh, route, built


def _finish(doc, mesh, route, built, t0, verbose):
    """Tag, split, bound, solve and the result, on a built mesh (``t0`` the mesh's start time, None for none)."""
    name, p, path = _entry(doc)
    solve_mesh, quadratic, region_materials, kwargs, taken, split, tag_of = prepare(doc, mesh, route, built)
    t_mesh = 0.0 if t0 is None else time.perf_counter() - t0
    solver = solver_of(p)
    memory = None if solver == "direct" else memory_record(
        p["type"], solver, 3 * int(quadratic.num_nodes) + int(solve_mesh.num_nodes))
    if memory is not None and verbose:
        print(memory_line(memory))
    start = time.perf_counter()
    solved = solve_reported(doc, quadratic, kwargs, tag_of, region_materials)
    result = Flow3DRunResult(doc, solve_mesh, route, region_materials, kwargs, taken, solved,
                             {"mesh": t_mesh, "solve": time.perf_counter() - start}, [], split, tag_of, memory,
                             boundary_values(quadratic, document_velocities(doc, tag_of))[2])
    result.flag_prescribed_flow()
    flow2d._flag_laminar_limit(doc, result.duct_flow)
    if result.inertia_check is not None:
        creeping_inertia.flag(doc, result.inertia_check, NAVIER_STOKES)
    named = {tag: name for name, tag in tag_of.items()}
    note = velocity_jump_note({named[t]: {named[u]: n for u, n in others.items()} for t, others in taken.items()},
                              _entry(doc)[1]["prescribed_velocity"], f"{_entry(doc)[2]}.prescribed_velocity")
    if note is not None and note not in list(doc.diagnostics):
        doc.diagnostics.append(note)
    from .thermal import log_lines_03
    printed = [doc.summary(), *result.result_lines()]
    result.log = log_lines_03(doc, printed)
    if verbose:
        print_run(doc, printed)
    result.summary()
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class Flow3DRunResult:
    """A 3D flow result in SI: ``solved`` is galerkin's Stokes3DResult (or NavierStokes3DResult); ``mesh`` is the
    ``galerkin.Mesh3D`` it was solved on (after ``split_corner_tetrahedra``, with the boundary names as face tags)."""
    doc: Document
    mesh: object
    route: str
    region_materials: dict
    solver_arguments: dict
    corner_points_taken_from: dict
    solved: object
    timings: dict
    log: list
    #: tetrahedra split at their centroid before the solve (``split_corner_tetrahedra``)
    split_corner_tetrahedra: int = 0
    #: boundary name -> the face tag galerkin was given
    tag_of: dict = None
    #: an iterative run's memory estimate and what it was compared with (None for direct)
    memory: dict = None
    #: face tag -> (factor on the normal velocity, points) where the flow was restored (``boundary_values``)
    corrected: dict = None

    @property
    def physics_type(self) -> str:
        return _entry(self.doc)[1]["type"]

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.physics_type]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUT

    @property
    def velocity(self) -> np.ndarray:
        """(N + E, 3) m/s at the P2 nodes: the vertices, then the midpoints of ``edges``."""
        return np.asarray(self.solved.velocity)

    @property
    def edges(self) -> np.ndarray:
        return np.asarray(self.solved.edges)

    @property
    def pressure(self) -> np.ndarray:
        """(N,) Pa at the vertices."""
        return np.asarray(self.solved.pressure)

    @property
    def node_coordinates(self) -> np.ndarray:
        return np.asarray(self.mesh.nodes, dtype=float)

    def _by_name(self, values) -> dict:
        return {b: values[t] for b, t in self.tag_of.items() if t in values}

    @property
    def volumetric_flow_rate(self) -> dict:
        """{boundary name: outward m^3/s} for every name of the entry."""
        return {b: float(v) for b, v in self._by_name(self.solved.volumetric_flow_rate).items()}

    @property
    def prescribed_flow(self) -> dict:
        """``{boundary name: {"requested", "actual", "velocity_factor", "corrected_points"}}`` of each name whose
        prescribed velocity has a net flow (``requested_flow``): outward m^3/s, and what ``boundary_values`` changed."""
        actual = self.volumetric_flow_rate
        out = {}
        for b, v in self._by_name(requested_flow(self.mesh, document_velocities(self.doc, self.tag_of))).items():
            factor, points = (self.corrected or {}).get(self.tag_of[b], (1.0, 0))
            out[b] = {"requested": v, "actual": actual[b], "velocity_factor": factor, "corrected_points": points}
        return out

    @property
    def mean_pressure(self) -> dict:
        """{boundary name: Pa}: the mean of the pressure over the area of each name of the entry that fluid crosses."""
        flow, walls = self.volumetric_flow_rate, set(_entry(self.doc)[1]["prescribed_velocity"]) - set(self.prescribed_flow)
        floor = CROSSING_SHARE * max((abs(v) for v in flow.values()), default=0.0)
        return {b: face_mean(self.mesh.nodes, self.mesh.tagged_faces[t], self.pressure) for b, t in self.tag_of.items()
                if b in flow and b not in walls and abs(flow[b]) > floor}

    @functools.cached_property
    @flow2d.duct_kept
    def duct_flow(self):
        """``{"shape", "hydraulic_diameter", "mean_speed", "reynolds_number"}`` in SI of one fluid with a density in one straight
        round or rectangular duct (``straight_duct3d.find``), at the solved mean speed; else None."""
        return solved_duct_flow(fluid_of(self.doc, self.region_materials), self.mesh,
                                document_velocities(self.doc, self.tag_of), self.edges, self.velocity)

    @functools.cached_property
    def inertia_check(self):
        """``creeping_inertia.judge`` of a creeping flow, or ``{"reason": ...}``; None with inertia."""
        return None if self.physics_type != STOKES else self._left_out()

    @creeping_inertia.kept
    def _left_out(self):
        return creeping_check(_entry(self.doc)[1], self.region_materials, self.doc.si.get("materials") or {}, self.mesh,
                              document_velocities(self.doc, self.tag_of), self.solved)

    def _body_potential(self, a, b) -> float:
        """Pa: what the body force alone, at rest, makes the pressure at the centre of ``b`` higher than at that of ``a``."""
        force = self.solver_arguments.get("body_force_density")
        if force is None:
            return 0.0
        centre = [np.array([face_mean(self.mesh.nodes, self.mesh.tagged_faces[self.tag_of[n]], np.asarray(self.mesh.nodes)[:, k])
                            for k in range(3)]) for n in (a, b)]
        return float(np.asarray(force) @ (centre[1] - centre[0]))

    @property
    def pressure_loss(self) -> dict:
        """{name where fluid enters: {name where it leaves: Pa}}: the difference of the two ``mean_pressure``, without the part that the
        body force makes at rest (the weight of the fluid between the two faces)."""
        flow, mean = self.volumetric_flow_rate, self.mean_pressure
        out = [b for b in mean if flow[b] > 0]
        return {a: {b: mean[a] - mean[b] + self._body_potential(a, b) for b in out} for a in mean if flow[a] < 0} if out else {}

    def _crossings(self) -> dict:
        """{name, or None for the faces without one: (m^3/s inward, m^3/s outward, area inward, area)}, face by face; exact for the
        quadratic velocity."""
        faces = np.asarray(self.mesh.outward_boundary_faces(), dtype=int)
        nodes, count = self.node_coordinates, len(self.mesh.nodes)
        a, b, c = (nodes[faces[:, k]] for k in range(3))
        normal = 0.5 * np.cross(b - a, c - a)                                     # its length is the area
        keys = np.sort(self.edges, axis=1) @ [count, 1]
        order = np.argsort(keys)
        middle = [order[np.searchsorted(keys[order], np.sort(faces[:, pair], axis=1) @ [count, 1])] for pair in ([0, 1], [1, 2], [2, 0])]
        flux = np.einsum("fd,fd->f", normal, sum(self.velocity[count + m] for m in middle) / 3)
        area, row = np.linalg.norm(normal, axis=1), {tuple(f): i for i, f in enumerate(np.sort(faces, axis=1).tolist())}
        held, out = np.zeros(len(faces), dtype=bool), {}

        def part(ids):
            inward = ids[flux[ids] < 0]
            return -float(flux[inward].sum()), float(flux[ids].sum() - flux[inward].sum()), float(area[inward].sum()), float(area[ids].sum())
        for name, tag in self.tag_of.items():
            ids = np.array([row[tuple(sorted(f))] for f in np.asarray(self.mesh.tagged_faces[tag]).tolist()], dtype=int)
            held[ids] = True
            out[name] = part(ids)
        out[None] = part(np.flatnonzero(~held))
        return out

    def pressure_lines(self) -> list:
        """The pressure losses in words; why there is none; and the openings through which fluid passes both ways."""
        lines, loss = [], self.pressure_loss
        for a, to in loss.items():
            for b, value in to.items():
                weight = self._body_potential(a, b)
                words = "mean static pressures of the two faces" if not weight else (
                    f"the mean static pressures of the two faces differ by {value - weight:.6g} Pa, of which the body force makes {-weight:.6g} Pa")
                lines.append(f"pressure loss from {a!r} to {b!r}: {value:.6g} Pa ({words})")
        crossed = self._crossings()
        most = max((max(v[:2]) for v in crossed.values()), default=0.0)
        both = [(n, v) for n, v in crossed.items() if n is not None and min(v[:2]) > RETURN_SHARE * max(v[:2]) and max(v[:2]) > CROSSING_SHARE * most]
        if not loss and most > 0:
            mixed = [repr(n) for n, v in both if abs(v[0] - v[1]) <= RETURN_SHARE * max(v[:2])]
            if mixed:
                lines.append(f"no pressure loss: as much fluid enters as leaves through {', '.join(mixed)}; give each opening its own name")
            elif max(crossed[None][:2]) > CROSSING_SHARE * most:
                way = "enters" if crossed[None][0] > crossed[None][1] else "leaves"
                lines.append(f"no pressure loss: fluid {way} through a boundary without a name; name it in traction, with ['0 Pa', '0 Pa', "
                             "'0 Pa'] to keep it stress-free")
        for name, (inward, outward, area_in, area) in both:
            if abs(inward - outward) > RETURN_SHARE * max(inward, outward):
                back, share = ("enters", area_in / area) if outward > inward else ("leaves", 1 - area_in / area)
                lines.append(f"fluid also {back} through {100 * share:.2g} % of the area of {name!r}, {100 * min(inward, outward) / max(inward, outward):.2g} % "
                             "of its flow rate: the pressure loss is that of a flow that has not settled there. Move the boundary farther from what turns the flow")
        return lines

    def section_mean_pressure(self, point, normal) -> float:
        """Pa: the mean of the pressure over the area where the plane through ``point`` (m) across ``normal`` cuts the body."""
        from .derived import DerivedError, SavedResult, _cut_pieces, _signed
        tets = np.asarray(self.mesh.tets, dtype=int)
        body = SavedResult(None, {}, {}, None, self.node_coordinates, tets, 3, 1, False, None)
        pieces = _cut_pieces(body, np.arange(len(tets)), _signed(body, point, normal)[1])
        if not pieces:
            raise DerivedError("the plane does not cut the body")
        corners = np.array([corner @ self.node_coordinates[tets[e]] for e, corner in pieces])
        values = np.array([corner @ self.pressure[tets[e]] for e, corner in pieces])
        return face_mean(corners.reshape(-1, 3), np.arange(3 * len(pieces)).reshape(-1, 3), values.ravel())

    def flag_prescribed_flow(self):
        """``W-PRESCRIBED-FLOW`` at a name whose solved flow rate is off the prescribed one by more than
        ``FLOW_RATE_LIMIT``, and at a name without a prescribed flow that leaks (``flow2d.wall_leaks``); nothing is
        refused."""
        from physmat.units import Diagnostic
        path = _entry(self.doc)[2]
        flows = self.prescribed_flow

        def warn(name, text):
            self.doc.diagnostics.append(Diagnostic("W-PRESCRIBED-FLOW", f"{path}.prescribed_velocity.{name}", text))

        for name, flow in flows.items():
            off = flow["actual"] / flow["requested"] - 1.0
            if abs(off) > FLOW_RATE_LIMIT:
                told = told_apart(flow['actual'], flow['requested'])
                warn(name, f"the solved flow rate through {name!r} is {told[0]} m^3/s, {100 * abs(off):.3g} % "
                           f"{'below' if off < 0 else 'above'} the {told[1]} m^3/s of its prescribed "
                           "velocity: the points it shares with a boundary written before it keep that boundary's "
                           "velocity, and it has too few elements to make up for it. Use a finer mesh near the walls, "
                           f"or, only if the walls are parallel to its velocity, write {name!r} before them in "
                           "prescribed_velocity")
        prescribed = {b: self.volumetric_flow_rate[b] for b in _entry(self.doc)[1]["prescribed_velocity"]}
        for name, rate, share in wall_leaks(prescribed, flows):
            warn(name, leak_text(name, f"{rate:.6g} m^3/s", share))

    @property
    def pressure_gauge(self) -> str:
        """"zero mean" when every exterior face carries a prescribed velocity (galerkin then fixes the mean pressure),
        else "set by the traction boundaries" (a stress-free face is one)."""
        held = set()
        for tag in self.solver_arguments["prescribed_velocity"]:
            held |= thermal3d_natural.face_keys(np.asarray(self.mesh.tagged_faces[tag]))
        exterior = thermal3d_natural.face_keys(np.asarray(self.mesh.boundary_faces()))
        return "zero mean" if exterior <= held else "set by the traction boundaries"

    def result_lines(self) -> list:
        speed = np.linalg.norm(self.velocity, axis=1)
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.tets)} tetrahedra, {len(self.edges)} edges "
                 f"(P2 velocity, P1 pressure); {self.split_corner_tetrahedra} corner tetrahedra split",
                 f"velocity magnitude up to {float(speed.max()):.8g} m/s; pressure {float(self.pressure.min()):.8g} "
                 f"to {float(self.pressure.max()):.8g} Pa ({self.pressure_gauge})",
                 "outward volumetric flow rate: " + ", ".join(f"{b} {v:.8g} m^3/s"
                                                              for b, v in self.volumetric_flow_rate.items())]
        for b, flow in self.prescribed_flow.items():
            if flow["corrected_points"]:
                lines.append(f"prescribed flow rate: {b} {flow['requested']:.8g} m^3/s, solved {flow['actual']:.8g}; the "
                             f"velocity normal to it is {flow['velocity_factor']:.6g} times the prescribed one, because "
                             "its edge keeps another boundary's velocity")
        lines += flow2d.duct_line(self.duct_flow, self) + self.pressure_lines()
        if self.inertia_check is not None:
            lines.append(creeping_inertia.line(self.inertia_check))
        if self.physics_type == NAVIER_STOKES:
            history = self.solved.newton_residuals
            lines.append(f"nonlinear steps: {int(self.solved.iteration_count)}" + (
                f"; last normalized residual {float(history[-1]):.3g}" if history else
                " (the Stokes start already meets the tolerance)"))
        lines += solver_lines(_entry(self.doc)[1], self.solved, self.memory)
        return lines

    def arrays(self) -> dict:
        return {"node_coordinates": self.node_coordinates,
                "tetrahedra": np.asarray(self.mesh.tets, dtype=np.int64),
                "tetrahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64),
                "edges": np.asarray(self.edges, dtype=np.int64),
                "velocity": self.velocity, "pressure": self.pressure,
                **({"pressure_error_estimate": np.asarray(self.solved.pressure_error_estimate)}
                   if pressure_uncertain(self.doc) else {})}

    def field_specs(self) -> dict:
        comps = ["x", "y", "z"]
        n, m, e = len(self.mesh.nodes), len(self.mesh.tets), len(self.edges)
        return {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 3],
                                     "components": comps},
                "tetrahedra": {"quantity": None, "location": "tetrahedron_connectivity", "shape": [m, 4]},
                "tetrahedron_regions": {"quantity": None, "location": "tetrahedra", "shape": [m]},
                "edges": {"quantity": None, "location": "edge_connectivity", "shape": [e, 2]},
                "velocity": {"quantity": "velocity", "location": "p2_nodes_then_edge_midpoints", "shape": [n + e, 3],
                             "components": comps},
                "pressure": {"quantity": "pressure", "location": "nodes", "shape": [n]},
                **({"pressure_error_estimate": {"quantity": "pressure_error_estimate", "location": "nodes", "shape": [n]}}
                   if pressure_uncertain(self.doc) else {})}

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = _entry(doc)
        s = self.solved
        maps = results_common.field_maps(self.field_specs())
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": self.physics_type,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **maps,
               "mesh_route": self.route,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r],
                               "tetrahedra": int(np.sum(np.asarray(self.mesh.regions) == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "tetrahedra": int(len(self.mesh.tets)),
                        "edges": int(len(self.edges)), "boundary_tags": sorted(self.mesh.tagged_faces)},
               "pressure_gauge": self.pressure_gauge,
               "corner_points_taken_from": self.corner_points_taken_from,
               "prescribed_flow": {
                   b: {"requested": vo(f["requested"], "volumetric_flow_rate"),
                       "actual": vo(f["actual"], "volumetric_flow_rate"),
                       "velocity_factor": float(f["velocity_factor"]), "corrected_points": f["corrected_points"]}
                   for b, f in self.prescribed_flow.items()},
               "split_corner_tetrahedra": self.split_corner_tetrahedra,
               "other_boundaries": "stress-free (traction 0)",
               "minimum_pressure": vo(float(self.pressure.min()), "pressure"),
               "maximum_pressure": vo(float(self.pressure.max()), "pressure"),
               **({} if s.pressure_error_estimate is None else {                 # None: an iterative solve has none
                   "maximum_pressure_error_estimate": vo(float(np.max(np.abs(s.pressure_error_estimate))),
                                                         "pressure_error_estimate")}),
               "mean_pressure": {b: vo(v, "pressure") for b, v in self.mean_pressure.items()},
               "pressure_loss": {a: {b: vo(v, "pressure") for b, v in to.items()} for a, to in self.pressure_loss.items()},
               "volumetric_flow_rate": {b: vo(v, "volumetric_flow_rate")
                                        for b, v in self.volumetric_flow_rate.items()},
               "viscous_dissipation": vo(float(s.viscous_dissipation), "viscous_dissipation")}
        shear = self._by_name(s.wall_shear_stress)
        out["wall_shear_stress_range"] = {
            b: {"minimum": vo(float(np.min(np.linalg.norm(v, axis=1))), "wall_shear_stress"),
                "maximum": vo(float(np.max(np.linalg.norm(v, axis=1))), "wall_shear_stress")}
            for b, v in shear.items() if b in p["prescribed_velocity"] and len(v)}
        if self.physics_type == NAVIER_STOKES:
            out["newton_residuals"] = [float(r) for r in s.newton_residuals]
            out["iteration_count"] = int(s.iteration_count)
        out.update(solver_summary(p, s, self.memory))
        out.update(flow2d.duct_summary(self.duct_flow))
        if self.inertia_check is not None:
            out["inertia_check"] = creeping_inertia.summary_entry(self.inertia_check)
        out["save_fields"] = doc.si["results"]["save_fields"]
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"{self.physics_type} output already contains result paths: {', '.join(existing)}; "
                                  "choose a fresh output directory")
        outdir.mkdir(parents=True, exist_ok=True)
        summary = self.summary()
        (outdir / "summary.json").write_text(results_common.dumps_summary(summary), encoding="utf-8")
        (outdir / "log.txt").write_text("\n".join(self.log) + "\n", encoding="utf-8")
        results_common.write_model_json(self.doc, outdir / "model.json")
        if self.doc.si["results"]["save_fields"]:
            np.savez_compressed(outdir / "fields.npz", **self.arrays(), result_format=np.array(self.result_format),
                                field_layout=np.array(self.field_layout),
                                metadata_json=results_common.metadata_json(summary))
        return outdir


def summary_text(doc) -> str:
    doc.validate()
    from .thermal import _authored
    name, p, path = _entry(doc)
    kind = p["type"]
    comp = doc.component
    route = "meshine.extrude" if t3.is_extrude_route(comp) else "meshloom"
    loads = ["prescribed velocity " + ", ".join(f"{t} {_authored(doc, f'{path}.prescribed_velocity.{t}')}"
                                                for t in p["prescribed_velocity"])]
    if p.get("traction"):
        loads.append("traction " + ", ".join(f"{t} {_authored(doc, f'{path}.traction.{t}')}" for t in p["traction"]))
    if p.get("body_force_density") is not None:
        loads.append(f"body_force_density {_authored(doc, f'{path}.body_force_density')}")
    return "\n".join([
        f"{doc.si['name']} (openphysics 0.3)",
        f"  physics {name}: {kind}, steady {'Navier–Stokes' if kind == NAVIER_STOKES else 'creeping'} flow in a 3d "
        "component, Taylor–Hood P2–P1 tetrahedra, direct solve",
        f"  component {comp.name}: {len(comp.features)} feature(s), mesh route {route}; element_size "
        f"{_authored(doc, 'mesh.element_size')}",
        f"  {'; '.join(loads)}; other exterior faces stress-free; a point two prescribed_velocity names hold takes the "
        "first name's value",
        *([] if kind == NAVIER_STOKES else [
            "  creeping flow leaves out inertia: right for slow or very viscous flow, a Reynolds number below about 1; for water or "
            "air in a pipe take flow.navier_stokes3d with a mass_density"]),
        "  output: velocity (m/s, P2), pressure (Pa, P1), flow rate per boundary, wall shear, dissipation"])


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=51,
    validate=validate, run=run, summary=summary_text, result_types=(Flow3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a flow stage; use run(document) for 3D flow", slots=flow3d_slots(),
    forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
