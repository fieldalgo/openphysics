# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``mechanics.transient_thermoelastic3d``: transient heat, then quasi-static thermal stress at every study time.

The geometry, mesh routes, heat keys and study times are those of ``thermal.transient3d``; the material constants
(``youngs_modulus``, ``poisson_ratio``, ``linear_expansion_coefficient``), ``stress_free_temperature`` and
``supports`` those of ``mechanics.thermoelastic3d``. The run meshes once, checks the supports by the static kind's
rules, solves the heat exactly as ``thermal.transient3d`` does (the same inputs, so the same temperatures to the
bit), then builds one ``galerkin.thermoelasticity3d.ThermoelasticOperator3D`` and solves it at the temperature of
every study time, the first included. One-way: no thermoelastic heat and no mechanical feedback. Linear
tetrahedra only (the 3D transient heat is P1).
"""

from __future__ import annotations

import contextlib
import copy
import time

import numpy as np

from . import _thermal_buckling, mesh3d_locking, fatigue_life, fatigue_time_error, mechanics3d as m3, stress_maxima, thermal3d as t3, thermal_transient3d as tt3
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

PHYSICS = "mechanics.transient_thermoelastic3d"
RESULT_FORMAT = "mechanics.transient_thermoelastic3d-result-v1"
FIELD_LAYOUT = "transient-thermoelastic3d-p1-node-tet-regions-v1"
SOLID_MATERIAL_KEYS = ("youngs_modulus", "poisson_ratio", "linear_expansion_coefficient")
HEAT_MATERIAL_KEYS = ("thermal_conductivity", "volumetric_heat_capacity")
MECHANICAL_KEYS = ("stress_free_temperature", "supports")
#: the most float64 values the stored solid history may hold: times x (displacement 3N + reaction 3N + strain 9T
#: + stress 9T + von Mises T), set at registration (400 MB)
MAXIMUM_SOLID_VALUES = 50_000_000
_T = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"]
#: array name -> (registry quantity or None, location, time axis or None, components)
FIELDS = {**{k: v for k, v in tt3.FIELDS.items() if k not in ("prescribed_node_ids", "prescribed_temperature")},
          "thermal_prescribed_node_ids": (None, "thermal_prescribed_nodes", None, None),
          "prescribed_temperature": ("prescribed_temperature", "thermal_prescribed_nodes", None, None),
          "displacement": ("displacement", "nodes", "time", ["x", "y", "z"]),
          "strain": ("strain", "tetrahedra", "time", [f"strain_{c}" for c in _T]),
          "stress": ("stress", "tetrahedra", "time", [f"stress_{c}" for c in _T]),
          "von_mises_stress": ("von_mises_stress", "tetrahedra", "time", None),
          "reaction_force": ("reaction_force", "nodes", "time", ["x", "y", "z"]),
          "prescribed_node_ids": (None, "prescribed_dofs", None, None),
          "prescribed_components": (None, "prescribed_dofs", None, None),
          **{k: (quantity, location, None, None) for k, (quantity, location) in fatigue_life.FIELDS.items()}}


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + PHYSICS + "}"
    out = []
    for e in tt3._slots():
        e = copy.deepcopy(e)
        if e["pattern"] == "materials.*" or e["pattern"].endswith(".check_resolution"):
            continue                                       # the last-step mesh check is thermal.transient3d's alone
        e["pattern"] = e["pattern"].replace("{" + tt3.PHYSICS + "}", "{" + PHYSICS + "}")
        if e["pattern"] == f"{p}.type":
            e["values"] = [PHYSICS]
        out.append(e)

    def refused(key, message, code="E-CONTRACT"):
        return {"pattern": f"{p}.{key}", "kind": "refused", "code": code, "message": message}

    not_yet = f"{PHYSICS} does not take loads yet; the supports and the thermal strain are its only data"
    out += [{"pattern": f"{p}.stress_free_temperature", "kind": "quantity", "quantity": "stress_free_temperature",
             "forms": ["QS", "AV"], "required": True},
            {"pattern": f"{p}.supports", "kind": "structural", "forms": ["OBJECT"], "required": True},
            {"pattern": f"{p}.supports.*", "kind": "enum", "values": list(m3.SUPPORT_KINDS)},
            refused("element_order", f"{PHYSICS} solves on linear tetrahedra (the 3D transient heat is P1); "
                                     "element_order is not taken"),
            refused("prescribed_displacement", m3.component_support_refusal(PHYSICS)),
            refused("traction", not_yet), refused("gauge_pressure", not_yet), refused("body_force_density", not_yet),
            refused("gravitational_acceleration", not_yet), refused("force", not_yet)]
    out += [refused(key, f"{PHYSICS} takes it from materials.<m>") for key in SOLID_MATERIAL_KEYS]
    out.append({"pattern": "materials.*", "kind": "override", "library": "none",
                "reads": {PHYSICS: list(HEAT_MATERIAL_KEYS + SOLID_MATERIAL_KEYS + fatigue_life.MATERIAL_KEYS)}})
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{PHYSICS} takes a version 1 geometry block with exactly one component, of dimension 3d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "3d":
        return (f"geometry.components.{cname}.dimension", f"{PHYSICS} takes a 3d component")
    return None


# ----------------------------------------------------------------------------- the heat view

def heat_document(doc):
    """The ``thermal.transient3d`` document of ``doc``'s heat stage: its physics entry without the mechanical keys
    and of type ``thermal.transient3d``, and its materials with their heat constants only. Paths are unchanged."""
    from .schema import Document
    data = copy.deepcopy(doc.data)
    (name, entry), = data["physics"].items()
    entry = {k: v for k, v in entry.items() if k not in MECHANICAL_KEYS and k != "accept"}
    entry["type"] = tt3.PHYSICS
    data["physics"] = {name: entry}
    if isinstance(data.get("results"), dict):
        data["results"] = {k: v for k, v in data["results"].items() if k != "fatigue"}
    data["materials"] = {m: {k: v for k, v in spec.items() if k in HEAT_MATERIAL_KEYS} if isinstance(spec, dict)
                         else spec for m, spec in (data.get("materials") or {}).items()}
    return Document.from_dict(data)


def _renamed(exc):
    """A heat-stage refusal in this kind's name."""
    return DocumentError(str(exc).replace(tt3.PHYSICS, PHYSICS), path=exc.path, code=exc.code,
                         diagnostics=[type(d)(d.code, d.path, d.message.replace(tt3.PHYSICS, PHYSICS))
                                      for d in getattr(exc, "diagnostics", None) or []] or None)


# ----------------------------------------------------------------------------- validation

def validate_transient_thermoelastic3d(doc) -> None:
    if doc.si is None:
        _refuse(f'{PHYSICS} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    doc.sole_physics()
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    heat = heat_document(doc)
    try:
        tt3.validate_transient3d(heat)
    except DocumentError as exc:
        raise _renamed(exc) from None
    for d in heat.diagnostics:
        if not any(e.code == d.code and e.path == d.path for e in doc.diagnostics):
            doc.diagnostics.append(d)
    plan = t3._plan(doc)
    comp = doc.component
    m3.check_materials(doc, plan, SOLID_MATERIAL_KEYS, PHYSICS)
    if not p.get("supports"):
        _refuse(f"{path}.supports: give at least one support, such as {{\"z0\": \"fixed\"}}", f"{path}.supports",
                "E-KEY-MISSING")
    for boundary in p["supports"]:
        m3._check_name(plan, comp, boundary, f"{path}.supports.{boundary}", "A support")
    m3.support_notes(doc, plan, comp, list(p["supports"]), path)
    fatigue_life.validate(doc, plan)


# ----------------------------------------------------------------------------- running

def check_output_size(doc, mesh, bound=None, count=None):
    """Refuse, before any solve, a run whose stored solid history exceeds ``MAXIMUM_SOLID_VALUES``. ``count``: how many times
    are stored, when not every study time is."""
    bound = MAXIMUM_SOLID_VALUES if bound is None else bound
    s, n, t = len(doc.si["study"]["time"]) if count is None else count, int(mesh.num_nodes), int(mesh.num_tets)
    values = s * (6 * n + 19 * t)
    if values > bound:
        _refuse(f"mesh.element_size: {s} times × ({n:,} nodes × 6 + {t:,} tetrahedra × 19) = {values:,} stored "
                f"displacement, reaction, strain and stress values; the limit is {bound:,}. Use fewer study times or "
                "a larger mesh.element_size.", "mesh.element_size", "E-MESH-COUNT")


def run_transient_thermoelastic3d(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    t0 = time.perf_counter()
    from .geometry_document import GeometryError
    heat = heat_document(doc)
    try:
        mesh, route, built = t3.build(heat)
    except GeometryError as exc:
        raise DocumentError(str(exc), path=exc.path, code=exc.code) from exc
    return _solve(doc, heat, mesh, route, built, time.perf_counter() - t0, verbose)


def solve_transient_thermoelastic3d(doc, mesh, verbose=True):
    """Solve a ``mechanics.transient_thermoelastic3d`` document on an existing mesh: ``build_thermal3d_mesh``'s
    result for the document, or that mesh read back by ``mesh3d_from_arrays``. The result is ``simcase.run``'s,
    bit for bit, with no mesh time."""
    doc.validate()
    if doc.sole_physics()[1].get("type") != PHYSICS:
        raise DocumentError(f"solve_transient_thermoelastic3d takes a {PHYSICS} document", path="physics",
                            code="E-CONTRACT")
    doc = doc.copy()
    doc.validate()
    heat = heat_document(doc)
    mesh, route, built = t3._accept(heat, mesh, builder="build_thermal3d_mesh")
    return _solve(doc, heat, mesh, route, built, 0.0, verbose)


def quasi_static(name, mesh, mech, fixed, **how):
    """``(operator, solve)``: one ``ThermoelasticOperator3D`` of the entry ``name`` and ``solve(temperature)``, its checked solve at a
    node temperature (K). ``mech``: ``mechanics3d.mechanics_inputs``; ``how``: the operator's further keywords."""
    from galerkin.thermoelasticity3d import ThermoelasticOperator3D
    nonfinite = (f"physics.{name}: the thermal strain or the elastic solve is not finite; check "
                 "linear_expansion_coefficient, youngs_modulus and the temperatures")

    @contextlib.contextmanager
    def refusing():
        try:
            yield
        except ValueError as exc:
            if "direct_fallback is off" in str(exc):
                m3._refuse_unsolved(mesh, exc)
            if "nonfinite" in str(exc) or "floating-point range" in str(exc):
                _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
            raise DocumentError(f"physics.{name}: the elastic solve failed: {exc}", path=f"physics.{name}",
                                code="E-CONTRACT") from exc

    with refusing():
        operator = ThermoelasticOperator3D(mesh, prescribed_displacement=fixed, direct_fallback=m3.direct_fallback(mesh), **{
            key: mech[key] for key in ("youngs_modulus", "poisson_ratio", "elasticity_tensor") if key in mech}, **how)

    def solve(temperature):
        with refusing():
            with np.errstate(over="ignore", invalid="ignore"):
                scale = m3.load_scale(mesh, temperature, mech)
            if not np.isfinite(scale):
                _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
            solid = operator.solve(temperature=temperature, stress_free_temperature=mech["stress_free_temperature"],
                                   linear_expansion_coefficient=mech["linear_expansion_coefficient"])
            with np.errstate(over="ignore", invalid="ignore"):
                finite = all(np.isfinite(np.asarray(a)).all() for a in
                             (solid.displacement, solid.stress, solid.strain, solid.reaction_force))
            if not finite:
                _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
            m3._check_solved(name, solid, fixed, scale)
        return solid
    return operator, solve


@mesh3d_locking.reported
def _solve(doc, heat_doc, mesh, route, built, t_mesh, verbose):
    name, _p = doc.sole_physics()
    t0 = time.perf_counter()
    t3.add_mesh_warnings(doc, mesh, route, built)
    m3.check_size(mesh)
    check_output_size(doc, mesh)
    fatigue_life.check_size(doc, mesh, len(doc.si["study"]["time"]))
    fixed, supports, axes = m3.support_inputs(doc, mesh, built)
    m3.check_rigid_motions(doc, mesh, fixed, route)
    mesh3d_locking.warn(doc, mesh, fixed)
    mech = m3.mechanics_inputs(doc, mesh, fixed)
    t_mesh += time.perf_counter() - t0
    try:
        heat = tt3._solve(heat_doc, mesh, route, built, t_mesh, False, mesh_check=False)   # not judged with it yet
    except DocumentError as exc:
        raise _renamed(exc) from None
    for d in heat_doc.diagnostics:
        if not any(e.code == d.code and e.path == d.path for e in doc.diagnostics):
            doc.diagnostics.append(d)
    temperatures = np.asarray(heat.temperature)
    coldest = float(temperatures.min())
    if coldest < 0:
        _refuse(f"physics.{name}: the temperature falls to {coldest:.6g} K, below 0 K; check the heat flux, "
                "sources and convection", f"physics.{name}", "E-DOMAIN")
    t0 = time.perf_counter()
    operator, solve = quasi_static(name, mesh, mech, fixed)
    solids = [solve(temperature) for temperature in temperatures]
    t_solid = time.perf_counter() - t0
    _thermal_buckling.note_history(doc, mesh, f"physics.{name}", heat.time, temperatures, {k: s.stress for k, s in enumerate(solids)}, mech)
    result = TransientThermoelastic3DRunResult(doc, heat, solids, supports, axes, t_solid)
    result.fatigue = fatigue_life.fatigue_life(doc, mesh, t3._region_materials(doc, mesh), result.stress)
    if result.fatigue is not None:
        t0 = time.perf_counter()
        fatigue_time_error.add_note(
            doc, mesh, t3._region_materials(doc, mesh), heat, result.stress, lambda temperature: np.asarray(operator.solve(
                temperature=temperature, stress_free_temperature=mech["stress_free_temperature"],
                linear_expansion_coefficient=mech["linear_expansion_coefficient"]).stress), result.fatigue, mech["stress_free_temperature"])
        result.timings["solve"] += time.perf_counter() - t0
    vm = result.von_mises_stress
    k, t = np.unravel_index(int(np.argmax(vm)), vm.shape)
    stress_maxima.note(doc, mesh, mech, vm[k])
    printed = [doc.summary(),
               f"transient heat: {len(heat.time)} times, {mesh.num_nodes} nodes; temperature "
               f"{temperatures.min():.6g} K to {temperatures.max():.6g} K",
               f"largest von Mises stress {float(vm[k, t]):.6g} Pa at t = {float(heat.time[k]):.6g} s, "
               f"tetrahedron {int(t)}"]
    if result.fatigue is not None:
        printed.append(result.fatigue.line())
    printed += m3.rounding_lines(m3.rounding_summary(result.solids))
    from .thermal import log_lines_03
    result.log = log_lines_03(doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()
    return result


# ----------------------------------------------------------------------------- the result

class TransientThermoelastic3DRunResult:
    """The result of a ``mechanics.transient_thermoelastic3d`` run: ``heat`` (the ``thermal.transient3d`` result of
    the heat stage) and ``solids`` (one galerkin ``Elasticity3DResult`` per study time). The node and tetrahedron
    arrays carry the time first: ``displacement`` (S, N, 3), ``stress`` and ``strain`` (S, T, 3, 3),
    ``von_mises_stress`` (S, T), ``reaction_force`` (S, N, 3). ``fatigue`` is the ``fatigue_life.FatigueLife`` a
    document with ``results.fatigue`` asks for, else None."""

    unbounded_arrays = tuple(fatigue_life.FIELDS)
    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    def __init__(self, doc, heat, solids, supports, axes, t_solid):
        self.doc = doc
        self.heat = heat
        self.solids = solids
        self.supports = supports
        self.axes = axes
        self.mesh = heat.mesh
        self.route = heat.route
        self.built = heat.built
        self.timings = {"mesh": heat.timings["mesh"], "solve": heat.timings["solve"] + t_solid}
        self.displacement = np.stack([np.asarray(s.displacement, dtype=float) for s in solids])
        self.strain = np.stack([np.asarray(s.strain, dtype=float) for s in solids])
        self.stress = np.stack([np.asarray(s.stress, dtype=float) for s in solids])
        self.reaction_force = np.stack([np.asarray(s.reaction_force, dtype=float) for s in solids])
        self.von_mises_stress = np.stack([m3.von_mises(s) for s in self.stress])
        self.fatigue = None
        self.log = []

    @property
    def time(self):
        return self.heat.time

    @property
    def temperature(self):
        return self.heat.temperature

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def reaction_force_by_support(self) -> dict:
        """N per support and time, (S, 3) each, in document order: the static kind's rule (``support_forces``) at
        every time."""
        if getattr(self, "_support_forces", None) is None:
            from . import thermal3d_natural
            faces = {key: thermal3d_natural.selection_faces(self.doc, self.mesh, self.built, key) for key in self.axes}
            per_time = [m3.support_forces(self.mesh.nodes, faces, self.axes, r) for r in self.reaction_force]
            self._support_forces = {key: np.stack([f[key] for f in per_time]) for key in self.axes}
        return {key: force.copy() for key, force in self._support_forces.items()}

    def arrays(self) -> dict:
        out = self.heat.arrays()
        out["thermal_prescribed_node_ids"] = out.pop("prescribed_node_ids")
        out["prescribed_temperature"] = out.pop("prescribed_temperature")
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        out.update({"displacement": self.displacement, "strain": self.strain, "stress": self.stress,
                    "von_mises_stress": self.von_mises_stress, "reaction_force": self.reaction_force,
                    "prescribed_node_ids": np.array([n for n, _ in dofs], dtype=np.int64),
                    "prescribed_components": np.array([c for _, c in dofs], dtype=np.int64)})
        if self.fatigue is not None:
            out.update(self.fatigue.arrays())
        return out

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array

        def rows(values, quantity):
            """A tagged array of one vector per time: {"unit": ..., "values": [[...], ...]}."""
            return {"unit": ta([0.0], quantity)["unit"], "values": [ta(v, quantity)["values"] for v in values]}
        doc = self.doc
        name, p = next(iter(doc.si["physics"].items()))
        result = tt3.Transient3DRunResult.summary(self.heat)
        arrays = self.arrays()
        fields = {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape),
                      "time_axis": FIELDS[k][2], "components": FIELDS[k][3]} for k, a in arrays.items()}
        result.update({"name": doc.si["name"], "physics_type": PHYSICS,
                       **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                                 timing_=results_common.timing(self.timings["mesh"],
                                                                               self.timings["solve"])),
                       **results_common.field_maps(fields)})
        materials = doc.si["materials"]
        result["materials"] = results_common.material_summary(materials)
        result["prescribed_nodes"] = len(arrays["thermal_prescribed_node_ids"])
        result["stress_free_temperature"] = vo(p["stress_free_temperature"], "stress_free_temperature")
        result["supports"] = dict(p["supports"])
        result["prescribed_dofs"] = len(arrays["prescribed_components"])
        magnitude = np.linalg.norm(self.displacement, axis=2)
        result["maximum_displacement"] = ta(magnitude.max(axis=1).tolist(), "maximum_displacement")
        vm = self.von_mises_stress
        result["maximum_von_mises_stress"] = ta(vm.max(axis=1).tolist(), "maximum_von_mises_stress")
        regions = np.asarray(self.mesh.regions)
        result["maximum_von_mises_stress_by_region"] = {
            r: ta(vm[:, regions == j].max(axis=1, initial=0.0).tolist(), "maximum_von_mises_stress")
            for j, r in enumerate(self.mesh.region_names)}
        k, t = np.unravel_index(int(np.argmax(vm)), vm.shape)
        centroid = self.mesh.nodes[self.mesh.tets[t]].mean(axis=0)
        result["peak_von_mises_stress"] = {"value": vo(float(vm[k, t]), "maximum_von_mises_stress"),
                                           "time": vo(float(self.time[k]), "time"), "tetrahedron": int(t),
                                           "region": self.mesh.region_names[int(regions[t])],
                                           "centroid": ta(centroid.tolist(), "position")}
        result["reaction_force_by_support"] = {key: rows(v.tolist(), "reaction_force")
                                               for key, v in self.reaction_force_by_support().items()}
        result["reaction_force"] = rows(self.reaction_force.sum(axis=1).tolist(), "reaction_force")
        free = np.ones(self.reaction_force.shape[1:], dtype=bool)
        free[arrays["prescribed_node_ids"], arrays["prescribed_components"]] = False
        residual = np.stack([np.abs(np.asarray(s.residual_force))[free].max(initial=0.0) for s in self.solids])
        result["maximum_residual_force"] = ta(residual.tolist(), "maximum_residual_force")
        result["rounding"] = m3.rounding_summary(self.solids)
        result["mechanical_reaction_sign"] = m3.REACTION_SIGN
        if self.fatigue is not None:
            result["fatigue"] = self.fatigue.summary(doc, self.mesh, np.asarray(self.time))
        results_common.dumps_summary(result)
        return result

    def save(self, outdir):
        """``summary.json``, ``fields.npz``, ``model.json`` and ``log.txt``, as ``thermal.transient3d`` writes them."""
        return tt3.Transient3DRunResult.save(self, outdir)


def summary_transient_thermoelastic3d(doc) -> str:
    doc.validate()
    heat = heat_document(doc)
    text = tt3.summary_transient3d(heat).replace("transient heat on a 3d component",
                                                 "transient heat, then thermal stress at every study time, on a 3d "
                                                 "component")
    name, p = next(iter(doc.si["physics"].items()))
    lines = text.split("\n")
    lines[-1] = f"  supports {t3.plain(f'{k} {v}' for k, v in p['supports'].items())}"
    lines += fatigue_life.summary_lines(doc)
    lines.append(f"  result: {RESULT_FORMAT}; layout: {FIELD_LAYOUT}")
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=PHYSICS, types=frozenset({PHYSICS}), precedence=45,
    validate=validate_transient_thermoelastic3d, run=run_transient_thermoelastic3d,
    summary=summary_transient_thermoelastic3d, result_types=(TransientThermoelastic3DRunResult,), fresh_output=True,
    stage_refusal="{stage} is an EM 2D stage; use run(document) for mechanics.transient_thermoelastic3d",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03, geometry_3d=True))
