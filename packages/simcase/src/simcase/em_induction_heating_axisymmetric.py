# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.induction_heating_axisymmetric``: steady induction heating of a body of revolution, one way (headless).

One way: the eddy-current loss heats the body, and the temperature does not change the conductivity or any other
property. A temperature table or model of a property is refused.

A format 0.3 document with one version 1 ``axisymmetric`` component, meshed by ``mesh.element_size`` on the region route
of ``thermal.steady2d``, is solved in two steps on one mesh:

1. ``galerkin.eddy_current_axisymmetric.solve_axisymmetric_eddy_current`` at ``frequency`` with stranded ``coils:
   {name: {"region": r, "turn_count": N, "current": I}}`` and, or instead, a uniform axial
   ``applied_magnetic_flux_density: {"z": B}`` carried by the ``prescribed_magnetic_vector_potential`` walls;
2. ``galerkin.induction_heating.solve_steady_induction_heat`` with the induced loss per triangle as the heat source, the
   ``thermal_conductivity`` of every material, and ``prescribed_temperature``, ``inward_heat_flux`` and ``convection``
   as in ``thermal.steady2d``.

Currents and fields are peak phasors (``simcase.em_harmonic``); heat rates are over the full revolution.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np

from . import em_axisymmetric as common
from . import em_harmonic as harmonic
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "em.induction_heating_axisymmetric"
RESULT_FORMAT = "em.induction_heating_axisymmetric-result-v1"
FIELD_LAYOUT = "em-induction-axisymmetric-p1-v1"
KEY = "prescribed_magnetic_vector_potential"
APPLIED = "applied_magnetic_flux_density"
_ONE_WAY = f"{TYPE} is one way at constant properties"
_REFUSED = {
    "heat_source_density": f"{TYPE} is heated by its induced loss only; an additional heat source is not taken",
    "radiation": f"{TYPE} takes prescribed_temperature, inward_heat_flux and convection; radiation is not taken",
    "natural_convection": f"{TYPE} takes prescribed_temperature, inward_heat_flux and convection; natural_convection is "
                          "not taken",
    "enclosure_radiation": f"{TYPE} takes prescribed_temperature, inward_heat_flux and convection; enclosure_radiation "
                           "is not taken",
    "initial_temperature": f"{_ONE_WAY}; it takes no initial_temperature",
    "iteration": f"{_ONE_WAY}; it takes no iteration",
    "conductors": f"{TYPE} takes coils; a conducting region carries induced currents without being named",
    "element_order": f"{TYPE} solves on linear (P1) triangles only",
    "magnetic_material": "nonlinear B-H materials are not taken (the engine is linear)",
}


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + TYPE + "}"
    k = f"{p}.coils.*"

    def obj(key):
        return {"pattern": f"{p}.{key}", "kind": "structural", "forms": ["OBJECT"]}

    def q(key, quantity, **extra):
        return {"pattern": f"{p}.{key}", "kind": "quantity", "quantity": quantity, "forms": ["QS", "AV"], **extra}
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           q("frequency", "frequency", required=True),
           obj("coils"), obj("coils.*"),
           {"pattern": f"{k}.region", "kind": "string", "required": True},
           {"pattern": f"{k}.turn_count", "kind": "quantity", "quantity": "turn_count", "forms": ["BC"],
            "required": True},
           *harmonic.phasor_slots(f"{k}.current", "current", required=True),
           obj(KEY), q(f"{KEY}.*", KEY),
           obj(APPLIED), *harmonic.phasor_slots(f"{p}.{APPLIED}.z", APPLIED, required=True),
           obj("prescribed_temperature"), q("prescribed_temperature.*", "prescribed_temperature"),
           obj("inward_heat_flux"), q("inward_heat_flux.*", "inward_heat_flux"),
           obj("convection"), obj("convection.*"),
           q("convection.*.heat_transfer_coefficient", "heat_transfer_coefficient", required=True),
           q("convection.*.ambient_temperature", "ambient_temperature", required=True)]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": f"{p}.outward_heat_flux", "kind": "refused", "code": "E-KEY-UNKNOWN",
             "message": "inputs are inward_: write inward_heat_flux (positive into the body)"},
            {"pattern": "materials.*", "kind": "override", "library": "none",
             "reads": {TYPE: ["electrical_conductivity", "relative_permeability", "thermal_conductivity"]}},
            {"pattern": "materials.*.electrical_conductivity", "kind": "override", "default": "0 S/m",
             "default_reason": "a nonconducting material (electrical_conductivity 0 S/m)"},
            {"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: a nonmagnetic material (relative_permeability 1)"}]
    return tuple(out + common.common_slots(TYPE, True))


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension "
                            "axisymmetric")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "axisymmetric":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes an axisymmetric component; a 3d one is "
                                                          "em.induction_heating3d")
    return None


# ----------------------------------------------------------------------------- validation

def validate(doc) -> None:
    from .thermal_regions import (boundary_names, default_boundaries_03, exterior_sides, region_materials_table_03,
                                  sides_03)
    refuse = common.refuse
    h, _names = common.validate_component(doc, TYPE, void_background=False)
    name, p, path = common.entry(doc)
    region_materials_table_03(doc, h, ("thermal_conductivity",), TYPE)
    harmonic.check_field_materials(doc, h, TYPE)
    materials = doc.si["materials"]
    regions = harmonic.region_materials(h)
    for mname in dict.fromkeys(regions.values()):
        if isinstance(materials[mname]["thermal_conductivity"], dict):
            refuse(f"materials.{mname}.thermal_conductivity: {_ONE_WAY}; a temperature table or model is not taken",
                   f"materials.{mname}.thermal_conductivity")
    conducting = [r for r, m in regions.items() if common.material_value(doc, m, "electrical_conductivity", 0.0) > 0]
    if not conducting:
        refuse(f"materials: {TYPE} heats a conductor; no material of a region has an electrical_conductivity above 0",
               "materials")
    if not float(p["frequency"]) > 0:
        refuse(f"{path}.frequency: must be > 0 Hz (a constant field induces no loss)", f"{path}.frequency", "E-DOMAIN")
    _check_coils(doc, regions, p, path)
    harmonic.check_walls(p, KEY, path, h)
    if p.get(APPLIED) is not None:
        harmonic.check_phasor(p[APPLIED]["z"], f"{path}.{APPLIED}.z")
        if not p.get(KEY):
            refuse(f"{path}.{KEY}: an applied field needs at least one flux wall (0 Wb/m) that carries it",
                   f"{path}.{KEY}", "E-KEY-MISSING")
    sides = exterior_sides(h)[1]
    sides_03(p, name, sides, boundary_names(h))
    default_boundaries_03(doc, name, p, sides)


def _check_coils(doc, regions, p, path):
    coils = p.get("coils") or {}
    if not coils and p.get(APPLIED) is None:
        common.refuse(f"{path}.coils: give at least one coil, an {APPLIED}, or both", f"{path}.coils", "E-KEY-MISSING")
    owner = {}
    for name, spec in coils.items():
        at, region = f"{path}.coils.{name}", spec["region"]
        if region not in regions:
            common.refuse(f"{at}.region: {region!r} is not a material region of the component, or later features "
                          f"cover it (its regions: {sorted(regions)})", f"{at}.region", "E-SELECTION-UNKNOWN")
        if region in owner:
            common.refuse(f"{at}.region: region {region!r} is also coil {owner[region]!r}; two coils do not share a region",
                          f"{at}.region")
        owner[region] = name
        if not spec["turn_count"] >= 1:
            common.refuse(f"{at}.turn_count: a coil has at least one turn", f"{at}.turn_count", "E-DOMAIN")
        harmonic.check_phasor(spec["current"], f"{at}.current")
        material = regions[region]
        if common.material_value(doc, material, "electrical_conductivity", 0.0) != 0:
            common.refuse(f"materials.{material}.electrical_conductivity: material {material!r} is the winding of coil "
                          f"{name!r}; a stranded coil carries no eddy currents, so its material has electrical_conductivity "
                          "0 (give the winding its own material)", f"materials.{material}.electrical_conductivity")


# ----------------------------------------------------------------------------- solving

def solver_arguments(doc, mesh, region_materials):
    """``(eddy, heat)``: the keyword arguments of the two galerkin calls (without the eddy-current result)."""
    from .thermal_regions import NAMES_03, region_inputs
    from .views import region_heat_03
    _name, p, _path = common.entry(doc)
    coils, applied = p.get("coils") or {}, p.get(APPLIED)
    eddy = {"frequency": float(p["frequency"]), **harmonic.field_tables(doc, region_materials),
            "coils": {c: (s["region"], float(s["turn_count"])) for c, s in coils.items()},
            "current": {c: harmonic.phasor(s["current"]) for c, s in coils.items()},
            "prescribed_magnetic_vector_potential": {t: float(v) for t, v in (p.get(KEY) or {}).items()} or None,
            APPLIED: None if applied is None else (0.0, harmonic.phasor(applied["z"]))}
    inputs = region_inputs(doc, mesh, region_materials, region_heat_03(doc), NAMES_03)
    heat = {"thermal_conductivity": inputs["conductivity"], "prescribed_temperature": inputs["dirichlet"],
            "inward_heat_flux": {t: float(v) for t, v in (p.get("inward_heat_flux") or {}).items()} or None,
            "convection": inputs["convection"] or None}
    return eddy, heat


def induction_heating_axisymmetric_mesh(doc):
    """``(mesh, {region: material})`` of an ``em.induction_heating_axisymmetric`` document: the region mesh ``run``
    solves on."""
    doc = harmonic.document(doc, TYPE, "induction_heating_axisymmetric_mesh")
    return common.mesh(doc)[:2]


def solve_induction_heating_axisymmetric(doc, meshed, verbose=False):
    """Solve an ``em.induction_heating_axisymmetric`` document on ``meshed`` =
    ``induction_heating_axisymmetric_mesh(doc)``; the arrays equal ``run``'s on the same mesh."""
    return _finish(harmonic.document(doc, TYPE, "solve_induction_heating_axisymmetric"), *meshed, 0.0, verbose)


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    return _finish(doc, *common.mesh(doc), verbose)


def _finish(doc, mesh, region_materials, mesh_seconds, verbose):
    from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
    from galerkin.induction_heating import solve_steady_induction_heat
    from .saturation import report_planar
    _name, p, path = common.entry(doc)
    harmonic.check_walls_meshed(p, KEY, path, mesh)
    for name, spec in (p.get("coils") or {}).items():
        if spec["region"] not in mesh.region_names:
            at = f"{path}.coils.{name}.region"
            common.refuse(f"{at}: region {spec['region']!r} has no triangle in the mesh (covered by later features)", at,
                          "E-SELECTION-UNKNOWN")
    eddy_arguments, heat_arguments = solver_arguments(doc, mesh, region_materials)
    start = time.perf_counter()
    try:
        eddy = solve_axisymmetric_eddy_current(mesh, **eddy_arguments)
        solved = solve_steady_induction_heat(mesh, eddy_current_result=eddy, **heat_arguments)
    except ValueError as exc:
        common.solver_refusal(exc, path)
    seconds = time.perf_counter() - start
    driven = [*eddy_arguments["current"].values(), *(eddy_arguments[APPLIED] or ())]
    if any(driven) and not eddy.joule_power > 0:
        common.refuse(f"{path}: no field reaches a conducting region, so nothing is heated. A void border, like every side "
                      "that is not a wall, has zero tangential H and keeps the field in: join the source and the body by a "
                      "material, such as air", path)
    skin = harmonic.skin_depth_table(mesh, eddy_arguments, eddy_arguments["frequency"])
    harmonic.warn_skin_depth(doc, skin, eddy_arguments["frequency"])
    report_planar(doc, eddy.magnetic_flux_density, eddy_arguments["relative_permeability"], mesh.nodes, mesh.triangles, mesh.regions,
                  mesh.region_names, region_materials, axisymmetric=True)
    result = InductionHeatingAxisymmetricRunResult(doc, mesh, region_materials, eddy_arguments, heat_arguments, solved,
                                                   skin, {"mesh": mesh_seconds, "solve": seconds})
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

#: array name -> (registry quantity or None, location, components)
FIELDS = {
    "node_coordinates": ("node_coordinates", "nodes", ["r", "z"]),
    "triangles": (None, "triangle_connectivity", None),
    "triangle_regions": (None, "triangles", None),
    "magnetic_vector_potential": ("magnetic_vector_potential", "nodes", None),
    "magnetic_flux_density": ("magnetic_flux_density", "triangles", ["r", "z"]),
    "current_density": ("current_density", "triangles", None),
    "joule_power_density": ("joule_power_density", "triangles", None),
    "temperature": ("temperature", "nodes", None),
    "heat_flux": ("heat_flux", "triangles", ["r", "z"]),
    "generated_heat_rate": ("generated_heat_rate", "nodes", None),
    "reaction_heat_rate": ("reaction_heat_rate", "nodes", None),
    "outward_prescribed_heat_rate": ("outward_prescribed_heat_rate", "nodes", None),
    "outward_convective_heat_rate": ("outward_convective_heat_rate", "nodes", None),
}


@dataclass
class InductionHeatingAxisymmetricRunResult:
    """An em.induction_heating_axisymmetric result in SI: ``solved`` is galerkin's ``SteadyInductionHeatResult``
    (``eddy_current`` and ``thermal``). Complex values are peak phasors under exp(-i omega t); powers and heat rates are
    over the full revolution."""
    doc: Document
    mesh: object
    region_materials: dict
    eddy_arguments: dict
    heat_arguments: dict
    solved: object
    skin: dict
    timings: dict
    log: list = field(default_factory=list)

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    @property
    def eddy_current(self):
        return self.solved.eddy_current

    @property
    def thermal(self):
        return self.solved.thermal

    @property
    def temperature(self) -> np.ndarray:
        """(N,) K."""
        return np.asarray(self.thermal.temperature)

    @property
    def joule_power(self) -> float:
        """W, the induced loss averaged over a period."""
        return float(self.eddy_current.joule_power)

    @property
    def region_power(self) -> dict:
        """W per region: the volume integral of ``joule_power_density``."""
        nodes, triangles = np.asarray(self.mesh.nodes), np.asarray(self.mesh.triangles)
        a, b, c = (nodes[triangles[:, i]] for i in range(3))
        area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
        rate = np.asarray(self.eddy_current.joule_power_density) * area * 2 * np.pi * nodes[triangles, 0].mean(axis=1)
        regions = np.asarray(self.mesh.regions)
        return {r: float(rate[regions == i].sum()) for i, r in enumerate(self.mesh.region_names)}

    def arrays(self) -> dict:
        e, t = self.eddy_current, self.thermal
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64)}
        for name in ("magnetic_vector_potential", "magnetic_flux_density", "current_density", "joule_power_density"):
            out[name] = np.asarray(getattr(e, name))
        for name in ("temperature", "heat_flux", "generated_heat_rate", "reaction_heat_rate",
                     "outward_prescribed_heat_rate", "outward_convective_heat_rate"):
            value = getattr(t, name)
            out[name] = np.zeros(len(self.mesh.nodes)) if value is None else np.asarray(value)
        return out

    def field_specs(self) -> dict:
        return {k: {"quantity": FIELDS[k][0], "location": FIELDS[k][1], "shape": list(a.shape), "components": FIELDS[k][2]}
                for k, a in self.arrays().items()}

    def result_lines(self) -> list:
        t = self.temperature
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles (P1); peak phasors, "
                 "not rms, exp(-i omega t)",
                 f"Joule loss {self.joule_power:.8g} W (" + ", ".join(
                     f"{r} {v:.6g} W" for r, v in self.region_power.items() if v) + ")",
                 f"heat out {float(self.solved.outward_heat_rate):.8g} W; temperature {t.min():.8g} K to {t.max():.8g} K "
                 "(constant properties, nothing melts)"]
        for name, (depth, _size, ratio) in self.skin.items():
            lines.append(f"{name}: skin depth {depth:.6g} m, {ratio:.3g} elements per skin depth at the surface")
        return lines

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        e, power = self.eddy_current, self.region_power
        regions = np.asarray(self.mesh.regions)
        applied = p.get(APPLIED)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "axisymmetric", "coupling": harmonic.COUPLING, "phase_convention": harmonic.PHASE,
               "time_convention": results_common.TIME_CONVENTION,
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r], "triangles": int(np.sum(regions == i)),
                               "joule_power": vo(power[r], "joule_power")}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "frequency": vo(self.eddy_arguments["frequency"], "frequency"),
               "coils": {c: {"region": s["region"], "turn_count": int(s["turn_count"]),
                             "current": results_common.complex_value(e.current[c], "current")}
                         for c, s in (p.get("coils") or {}).items()},
               "winding_loss": "not modelled: the coils are stranded and carry no loss",
               "flux_walls": list(p.get(KEY) or {}),
               APPLIED: None if applied is None else {
                   "z": results_common.complex_value(self.eddy_arguments[APPLIED][1], APPLIED)},
               "prescribed_temperature": {t: vo(v, "prescribed_temperature")
                                          for t, v in (p.get("prescribed_temperature") or {}).items()},
               "inward_heat_flux": {t: vo(v, "inward_heat_flux") for t, v in (p.get("inward_heat_flux") or {}).items()},
               "convection": {t: {k: vo(c[k], k) for k in ("heat_transfer_coefficient", "ambient_temperature")}
                              for t, c in (p.get("convection") or {}).items()},
               "joule_power": vo(self.joule_power, "joule_power"),
               "magnetic_energy": vo(float(e.magnetic_energy), "magnetic_energy"),
               "averages": "joule_power and magnetic_energy are time averages over a period of peak phasors",
               "generated_heat_rate": vo(float(self.solved.generated_heat_rate), "generated_heat_rate"),
               "outward_heat_rate": vo(float(self.solved.outward_heat_rate), "outward_heat_rate"),
               "minimum_temperature": vo(float(self.temperature.min()), "minimum_temperature"),
               "maximum_temperature": vo(float(self.temperature.max()), "maximum_temperature"),
               "skin_depth": {"frequency": vo(self.eddy_arguments["frequency"], "frequency"),
                              "regions": harmonic.skin_summary(self.skin)},
               "save_fields": doc.si["results"]["save_fields"]}
        results_common.dumps_summary(out)
        return out

    def save(self, outdir):
        """Write a result without overwriting or mixing earlier result files."""
        return harmonic.save(self, TYPE, outdir)


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    sources = [f"coil {c} (region {s['region']}, {int(s['turn_count'])} turns, "
               f"{harmonic.shown_phasor(doc, s['current'], f'{path}.coils.{c}.current')})"
               for c, s in (p.get("coils") or {}).items()]
    if p.get(APPLIED) is not None:
        sources.append(f"applied field Bz {harmonic.shown_phasor(doc, p[APPLIED]['z'], f'{path}.{APPLIED}.z')}")
    thermal = [f"{t} at {shown(doc, f'{path}.prescribed_temperature.{t}')}" for t in p.get("prescribed_temperature") or {}]
    thermal += [f"{t} inward flux {shown(doc, f'{path}.inward_heat_flux.{t}')}" for t in p.get("inward_heat_flux") or {}]
    thermal += [f"{t} convection" for t in p.get("convection") or {}]
    walls = ", ".join(p.get(KEY) or {}) or "none"
    return (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {TYPE}, eddy-current loss -> steady heat, one way (constant properties), full revolution, P1\n"
            f"  {'; '.join(sources)}; flux walls {walls}; frequency {shown(doc, f'{path}.frequency')}\n"
            f"  {'; '.join(thermal)}; element_size {shown(doc, 'mesh.element_size')}\n"
            "  output: A, B, J as peak phasors (exp(-i omega t)); mean loss density; temperature, heat flux, heat rates (W)")


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=83,
    validate=validate, run=run, summary=summary_text, result_types=(InductionHeatingAxisymmetricRunResult,),
    fresh_output=True, stage_refusal="{stage} is not a stage of em.induction_heating_axisymmetric; use run(document)",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
