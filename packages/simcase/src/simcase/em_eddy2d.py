# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.eddy_current2d``: time-harmonic eddy currents in long conductors, per metre of depth (headless).

A format 0.3 document with one version 1 component of dimension ``2d``, meshed by ``mesh.element_size`` on the region
route of ``thermal.steady2d``, is solved at each ``frequency`` with ``galerkin.eddy_current``:

- ``conductors: {name: {"region": r, "current": I}}``, solid conductors with a given net current (absent: 0 A);
- the return path, one of ``prescribed_magnetic_vector_potential: {boundary: "0 Wb/m"}`` (flux walls) and
  ``return_conductor: name`` (the conductor that carries minus the sum of the others);
- ``applied_magnetic_flux_density: {"x": B, "y": B}``, a uniform field from outside, which the flux walls carry.

Currents and fields are peak phasors (``simcase.em_harmonic``). Every run gives the fields for the document's currents
and field (``solve_eddy_current``) and the series impedance matrix of the conductors (``impedance_matrix``).
An optional ``core_loss`` block adds the core loss of named regions (``simcase.em_core_loss``).
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np

from . import em_axisymmetric as common
from . import em_core_loss as core
from . import em_harmonic as harmonic
from . import results_common
from .registry import PhysicsKind, register
from .schema import Document

TYPE = "em.eddy_current2d"
RESULT_FORMAT = "em.eddy_current2d-result-v1"
FIELD_LAYOUT = "em-eddy2d-frequency-v1"
KEY = "prescribed_magnetic_vector_potential"
APPLIED = "applied_magnetic_flux_density"
#: what the engine's loss and energy at 0 Hz are
ZERO_HERTZ = ("0 Hz is the limit of a slow sine of that amplitude: a constant current of the same value has twice the loss "
              "and energy")
#: the most frequencies a document asks
MAXIMUM_FREQUENCIES = 200
_REFUSED = {
    "coils": f"{TYPE} drives solid conductors; stranded coils are em.eddy_current_axisymmetric's and "
             "em.transient_eddy2d's",
    "electric_field": f"{TYPE} drives conductors by their current",
    "magnetic_material": "nonlinear B-H materials are not taken (the engine is linear)",
    "time_integration": f"{TYPE} is time-harmonic; a run in time is em.transient_eddy2d",
}


# ----------------------------------------------------------------------------- slots

def _slots():
    p = "physics.*{" + TYPE + "}"
    c = f"{p}.conductors.*"
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [TYPE], "required": True},
           {"pattern": f"{p}.frequency", "kind": "quantity", "quantity": "frequency", "forms": ["QS", "AV", "TA"],
            "required": True},
           {"pattern": f"{p}.conductors", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": c, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{c}.region", "kind": "string", "required": True},
           *harmonic.phasor_slots(f"{c}.current", "current"),
           {"pattern": f"{p}.return_conductor", "kind": "string"},
           {"pattern": f"{p}.{KEY}", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.{KEY}.*", "kind": "quantity", "quantity": KEY, "forms": ["QS", "AV"]},
           {"pattern": f"{p}.{APPLIED}", "kind": "structural", "forms": ["OBJECT"]},
           *harmonic.phasor_slots(f"{p}.{APPLIED}.x", APPLIED),
           *harmonic.phasor_slots(f"{p}.{APPLIED}.y", APPLIED),
           {"pattern": f"{p}.element_order", "kind": "enum", "values": [1, 2], "default": 1,
            "default_reason": "linear (P1) triangles"},
           *core.slots(p, period=False)]
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {TYPE: ["electrical_conductivity", "relative_permeability"]}},
            {"pattern": "materials.*.electrical_conductivity", "kind": "override", "default": "0 S/m",
             "default_reason": "a nonconducting material (electrical_conductivity 0 S/m)"},
            {"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: a nonmagnetic material (relative_permeability 1)"}]
    return tuple(out + common.common_slots(TYPE, True))


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    comps = g.get("components") if isinstance(g, dict) else None
    if not isinstance(comps, dict) or len(comps) != 1:
        return ("geometry", f"{TYPE} takes a version 1 geometry block with exactly one component, of dimension 2d")
    (cname, comp), = comps.items()
    if not isinstance(comp, dict) or comp.get("dimension") != "2d":
        return (f"geometry.components.{cname}.dimension", f"{TYPE} takes a 2d component; the impedance of coils over a body "
                "of revolution is em.eddy_current_axisymmetric and its heating em.induction_heating_axisymmetric")
    return None


# ----------------------------------------------------------------------------- validation

def validate(doc) -> None:
    from .geometry import dropped_features
    from .thermal_regions import handoff_03, mesh_controls_03, region_mesh_settings_03
    refuse = common.refuse
    if doc.si is None:
        refuse(f'{TYPE} reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    _name, p, path = common.entry(doc)
    if not doc.is_version_1:
        refuse(f"{TYPE} takes a version 1 geometry block with one 2d component", "geometry")
    where = f"geometry.components.{doc.component.name}"
    region_mesh_settings_03(doc, f"a {TYPE} document")
    h = handoff_03(doc)
    if h.background.get("material") is None:
        refuse(f"{where}.background.material: {TYPE} needs a background material (the medium around the conductors; air "
               "is \"physmat:vacuum\")", f"{where}.background.material", "E-KEY-MISSING")
    dropped = dropped_features(h)
    if dropped:
        refuse(" ".join(dropped) + f" A {TYPE} document refuses a feature that contributes nothing.", f"{where}.features")
    mesh_controls_03(doc, h)
    common._check_materials(doc, h, where)
    harmonic.check_field_materials(doc, h, TYPE)
    frequencies = common.frequencies(p)
    if not frequencies or any(f < 0 for f in frequencies):
        refuse(f"{path}.frequency: at least one frequency, each >= 0 Hz", f"{path}.frequency", "E-DOMAIN")
    if len(frequencies) > MAXIMUM_FREQUENCIES:
        refuse(f"{path}.frequency: {len(frequencies)} frequencies; {TYPE} takes at most {MAXIMUM_FREQUENCIES}",
               f"{path}.frequency", "E-DOMAIN")
    core.refuse_conducting(doc, h, p, path)
    _check_conductors(doc, h, p, path)
    harmonic.check_walls(p, KEY, path, h)
    _check_return_path(p, path)
    core.validate(doc, h, p, path)
    core.check_sheets(doc, h, p, path, frequencies)
    if doc.si["study"] != {"type": "single"}:
        refuse(f"study: {TYPE} supports only {{\"type\": \"single\"}}; give several frequencies as a tagged array in the "
               "physics entry", "study.type")
    if doc.si["results"].get("plots"):
        refuse(f"results.plots: {TYPE} is headless; set results.plots to false", "results.plots")


def _check_conductors(doc, h, p, path):
    regions = harmonic.region_materials(h)
    conductors = p["conductors"]
    if not conductors:
        common.refuse(f"{path}.conductors: name at least one conductor ({{\"<name>\": {{\"region\": .., \"current\": ..}}}})",
                      f"{path}.conductors", "E-KEY-MISSING")
    owner = {}
    for name, spec in conductors.items():
        at, region = f"{path}.conductors.{name}", spec["region"]
        if region not in regions:
            common.refuse(f"{at}.region: {region!r} is not a material region of the component, or later features "
                          f"cover it (its regions: {sorted(regions)})", f"{at}.region", "E-SELECTION-UNKNOWN")
        if region in owner:
            common.refuse(f"{at}.region: region {region!r} is also {owner[region]!r}; two conductors do not share a region",
                          f"{at}.region")
        owner[region] = name
        if common.material_value(doc, regions[region], "electrical_conductivity", 0.0) <= 0:
            common.refuse(f"{at}.region: region {region!r} does not conduct (material {regions[region]!r} has "
                          "electrical_conductivity 0)", f"{at}.region")
        if "current" in spec:
            harmonic.check_phasor(spec["current"], f"{at}.current")
    for region, material in regions.items():
        if region not in owner and common.material_value(doc, material, "electrical_conductivity", 0.0) > 0:
            common.refuse(f"{path}.conductors: region {region!r} conducts (material {material!r}) and is not a conductor; "
                          "name it, without a current for an isolated one", f"{path}.conductors")


def _check_return_path(p, path):
    walls, back, applied = p.get(KEY) or {}, p.get("return_conductor"), p.get(APPLIED)
    if applied is not None:
        if not applied:
            common.refuse(f"{path}.{APPLIED}: give x, y or both", f"{path}.{APPLIED}", "E-KEY-MISSING")
        for axis, spec in applied.items():
            harmonic.check_phasor(spec, f"{path}.{APPLIED}.{axis}")
        if back is not None:
            common.refuse(f"{path}.return_conductor: an applied field needs flux walls that carry it, not a return "
                          "conductor", f"{path}.return_conductor")
    if back is not None:
        if walls:
            common.refuse(f"{path}.return_conductor: give the return path once, as flux walls ({KEY}) or as a return "
                          "conductor", f"{path}.return_conductor")
        if back not in p["conductors"]:
            common.refuse(f"{path}.return_conductor: {back!r} is not one of the conductors {sorted(p['conductors'])}",
                          f"{path}.return_conductor", "E-SELECTION-UNKNOWN")
        if len(p["conductors"]) < 2:
            common.refuse(f"{path}.return_conductor: a return conductor needs another conductor",
                          f"{path}.return_conductor")
        if "current" in p["conductors"][back]:
            common.refuse(f"{path}.conductors.{back}.current: the return conductor carries minus the sum of the other "
                          "currents; leave its current out", f"{path}.conductors.{back}.current")
    elif not walls:
        common.refuse(f"{path}.{KEY}: name at least one flux wall (0 Wb/m), or a return_conductor: the return path of the "
                      "currents", f"{path}.{KEY}", "E-KEY-MISSING")


# ----------------------------------------------------------------------------- solving

def solver_arguments(doc, region_materials) -> dict:
    """The keyword arguments both engine calls take, and ``current`` and the applied field of the field solve."""
    _name, p, _path = common.entry(doc)
    shared = {**harmonic.field_tables(doc, region_materials),
              "conductors": {c: s["region"] for c, s in p["conductors"].items()},
              "prescribed_magnetic_vector_potential": {t: float(v) for t, v in (p.get(KEY) or {}).items()} or None,
              "ground": p.get("return_conductor"), "element_order": int(p.get("element_order", 1))}
    applied = p.get(APPLIED)
    return {"shared": shared,
            "current": {c: harmonic.phasor(s["current"]) for c, s in p["conductors"].items() if "current" in s},
            APPLIED: None if applied is None else tuple(
                harmonic.phasor(applied[a]) if a in applied else 0j for a in ("x", "y"))}


def eddy_current2d_mesh(doc):
    """``(mesh, {region: material})`` of an ``em.eddy_current2d`` document: the region mesh ``run`` solves on."""
    doc = harmonic.document(doc, TYPE, "eddy_current2d_mesh")
    return common.mesh(doc)[:2]


def solve_eddy_current2d(doc, meshed, verbose=False):
    """Solve an ``em.eddy_current2d`` document on ``meshed`` = ``eddy_current2d_mesh(doc)``; the arrays equal ``run``'s
    on the same mesh."""
    return _finish(harmonic.document(doc, TYPE, "solve_eddy_current2d"), *meshed, 0.0, verbose)


def run(doc, verbose=True):
    doc.validate()
    doc = doc.copy()
    doc.validate()
    return _finish(doc, *common.mesh(doc), verbose)


def _finish(doc, mesh, region_materials, mesh_seconds, verbose):
    from galerkin.eddy_current import impedance_matrix, solve_eddy_current
    from .saturation import report_planar
    from .thermal_regions import depth_03
    _name, p, path = common.entry(doc)
    harmonic.check_walls_meshed(p, KEY, path, mesh)
    if core.KEY in p:
        core.check_width(doc, p, path, mesh)
    for name, spec in p["conductors"].items():
        if spec["region"] not in mesh.region_names:
            at = f"{path}.conductors.{name}.region"
            common.refuse(f"{at}: region {spec['region']!r} has no triangle in the mesh (covered by later features)", at,
                          "E-SELECTION-UNKNOWN")
    arguments = solver_arguments(doc, region_materials)
    frequencies = common.frequencies(p)
    start = time.perf_counter()
    try:
        solved = [solve_eddy_current(mesh, frequency=f, current=arguments["current"],
                                     applied_magnetic_flux_density=arguments[APPLIED], **arguments["shared"])
                  for f in frequencies]
        impedance = impedance_matrix(mesh, frequency=np.array(frequencies), **arguments["shared"])
        core_loss = core.time_harmonic(doc, p, path, mesh, solved, depth_03(doc)) if core.KEY in p else None
    except ValueError as exc:
        common.solver_refusal(exc, path)
    seconds = time.perf_counter() - start
    skin = harmonic.skin_depth_table(mesh, arguments["shared"], max(frequencies))
    harmonic.warn_skin_depth(doc, skin, max(frequencies))
    report_planar(doc, np.stack([s.magnetic_flux_density for s in solved]), arguments["shared"]["relative_permeability"], mesh.nodes,
                  mesh.triangles, mesh.regions, mesh.region_names, region_materials, axisymmetric=False,
                  moments=[f"{f:.6g} Hz" for f in frequencies])
    result = EddyCurrent2DRunResult(doc, mesh, region_materials, arguments, solved, impedance, skin,
                                    {"mesh": mesh_seconds, "solve": seconds}, core_loss)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


# ----------------------------------------------------------------------------- results

@dataclass
class EddyCurrent2DRunResult:
    """An em.eddy_current2d result in SI, per metre of depth. ``solved`` holds galerkin's ``EddyCurrentResult`` at each
    frequency, ``impedance`` its ``ImpedanceMatrix`` and ``core_loss`` the ``CoreLoss`` of a document that asks for it;
    complex values are peak phasors under exp(-i omega t). The first axis of every array but the mesh is the frequency."""
    doc: Document
    mesh: object
    region_materials: dict
    solver_arguments: dict
    solved: list
    impedance: object
    skin: dict
    timings: dict
    core_loss: object = None
    log: list = field(default_factory=list)

    result_format = RESULT_FORMAT
    field_layout = FIELD_LAYOUT

    @property
    def conductors(self) -> list:
        """The conductor names, in document order."""
        return list(self.solver_arguments["shared"]["conductors"])

    @property
    def frequency(self) -> np.ndarray:
        return np.array([s.frequency for s in self.solved], dtype=float)

    def _fields(self, name) -> np.ndarray:
        return np.stack([np.asarray(getattr(s, name)) for s in self.solved])

    def _conductor(self, name) -> np.ndarray:
        return np.array([[getattr(s, name)[c] for c in self.conductors] for s in self.solved], dtype=complex)

    @property
    def magnetic_vector_potential(self) -> np.ndarray:
        """(F, N) Wb/m, complex."""
        return self._fields("magnetic_vector_potential")

    @property
    def magnetic_flux_density(self) -> np.ndarray:
        """(F, M, 2) T, complex."""
        return self._fields("magnetic_flux_density")

    @property
    def current_density(self) -> np.ndarray:
        """(F, M) A/m^2, complex."""
        return self._fields("current_density")

    @property
    def current(self) -> np.ndarray:
        """(F, K) A, complex, in ``conductors`` order."""
        return self._conductor("current")

    @property
    def electric_field(self) -> np.ndarray:
        """(F, K) V/m, complex: the conductors' uniform longitudinal field."""
        return self._conductor("electric_field")

    @property
    def joule_power_per_depth(self) -> np.ndarray:
        """(F,) W/m, the time average."""
        return np.array([s.joule_power_per_depth for s in self.solved], dtype=float)

    @property
    def magnetic_energy_per_depth(self) -> np.ndarray:
        """(F,) J/m, the time average."""
        return np.array([s.magnetic_energy_per_depth for s in self.solved], dtype=float)

    def arrays(self) -> dict:
        z = self.impedance
        out = {"node_coordinates": np.asarray(self.mesh.nodes, dtype=float),
               "triangles": np.asarray(self.mesh.triangles, dtype=np.int64),
               "triangle_regions": np.asarray(self.mesh.regions, dtype=np.int64),
               "frequency": self.frequency,
               "magnetic_vector_potential": self.magnetic_vector_potential,
               "magnetic_flux_density": self.magnetic_flux_density,
               "current_density": self.current_density,
               "electric_field": self.electric_field, "current": self.current,
               "joule_power_per_depth": self.joule_power_per_depth,
               "magnetic_energy_per_depth": self.magnetic_energy_per_depth,
               "impedance_per_length": np.asarray(z.impedance_per_length),
               "resistance_per_length": np.asarray(z.resistance_per_length),
               "inductance_per_length": np.asarray(z.inductance_per_length)}
        return out if self.core_loss is None else {**out, **self.core_loss.arrays()}

    def field_specs(self) -> dict:
        a = self.arrays()
        places = {"node_coordinates": "nodes", "triangles": "triangle_connectivity", "triangle_regions": "triangles",
                  "frequency": "frequencies", "magnetic_vector_potential": "frequencies_nodes",
                  "magnetic_flux_density": "frequencies_triangles", "current_density": "frequencies_triangles",
                  "electric_field": "frequencies_conductors", "current": "frequencies_conductors",
                  "joule_power_per_depth": "frequencies", "magnetic_energy_per_depth": "frequencies",
                  "impedance_per_length": "frequencies_signals_signals",
                  "resistance_per_length": "frequencies_signals_signals",
                  "inductance_per_length": "frequencies_signals_signals"}
        vectors = ("node_coordinates", "magnetic_flux_density")
        out = {k: {"quantity": None if k in ("triangles", "triangle_regions") else k, "location": where,
                   "shape": list(a[k].shape), "components": ["x", "y"] if k in vectors else None}
               for k, where in places.items()}
        return out if self.core_loss is None else {**out, **self.core_loss.field_specs()}

    def result_lines(self) -> list:
        lines = [f"mesh: {len(self.mesh.nodes)} nodes, {len(self.mesh.triangles)} triangles "
                 f"(P{self.solver_arguments['shared']['element_order']}); {len(self.solved)} frequency value(s); "
                 "peak phasors, not rms, exp(-i omega t)"]
        names = self.impedance.conductors
        for k, f in enumerate(self.frequency):
            lines.append(f"{f:.8g} Hz: Joule loss {self.joule_power_per_depth[k]:.8g} W/m, magnetic energy "
                         f"{self.magnetic_energy_per_depth[k]:.8g} J/m")
            if f == 0:
                lines.append(f"  {ZERO_HERTZ}")
            for i, name in enumerate(names):
                lines.append(f"  {name}: R {self.impedance.resistance_per_length[k, i, i]:.8g} Ohm/m, "
                             f"L {self.impedance.inductance_per_length[k, i, i]:.8g} H/m")
        for name, (depth, _size, ratio) in self.skin.items():
            if np.isfinite(depth):
                lines.append(f"{name}: skin depth {depth:.6g} m at {max(self.frequency):.8g} Hz, {ratio:.3g} elements per "
                             "skin depth at the surface")
        if self.core_loss is not None:
            lines += self.core_loss.result_lines()
        return lines

    def summary(self) -> dict:
        from .thermal_regions import depth_03
        doc = self.doc
        name, p, _path = common.entry(doc)
        z = self.impedance
        unit = results_common._unit

        def matrices(values, quantity):
            return {"unit": unit(quantity), "values": np.asarray(values).tolist()}
        regions = np.asarray(self.mesh.regions)
        applied = self.solver_arguments[APPLIED]
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": TYPE,
               **results_common.envelope(doc, result_format=RESULT_FORMAT, field_layout=FIELD_LAYOUT,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian", "phase_convention": harmonic.PHASE,
               "time_convention": results_common.TIME_CONVENTION,
               "element_order": self.solver_arguments["shared"]["element_order"],
               "region_names": list(self.mesh.region_names),
               "regions": {r: {"material": self.region_materials[r], "triangles": int(np.sum(regions == i))}
                           for i, r in enumerate(self.mesh.region_names)},
               "mesh": {"nodes": int(len(self.mesh.nodes)), "triangles": int(len(self.mesh.triangles)),
                        "boundary_tags": sorted(self.mesh.boundary_edges)},
               "frequency": results_common.tagged_array(self.frequency, "frequency"),
               "conductors": {c: {"region": p["conductors"][c]["region"],
                                  "current": results_common.complex_array(self.current[:, j], "current"),
                                  "electric_field": results_common.complex_array(self.electric_field[:, j],
                                                                                 "electric_field")}
                              for j, c in enumerate(self.conductors)},
               "return_conductor": p.get("return_conductor"), "flux_walls": list(p.get(KEY) or {}),
               APPLIED: None if applied is None else results_common.complex_array(applied, APPLIED),
               "other_boundaries": "natural (zero tangential H)",
               "joule_power_per_depth": results_common.tagged_array(self.joule_power_per_depth, "joule_power_per_depth"),
               "magnetic_energy_per_depth": results_common.tagged_array(self.magnetic_energy_per_depth,
                                                                        "magnetic_energy_per_depth"),
               "averages": "joule_power and magnetic_energy are time averages over a period of peak phasors"
                           + (f"; {ZERO_HERTZ}" if 0 in self.frequency else ""),
               "impedance_matrix": {"conductors": list(z.conductors),
                                    "layout": "[frequency][i][j]: the voltage per metre of conductor i for 1 A in j",
                                    "impedance_per_length": {"unit": unit("impedance_per_length"),
                                                             "time_convention": results_common.TIME_CONVENTION,
                                                             "re": z.impedance_per_length.real.tolist(),
                                                             "im": z.impedance_per_length.imag.tolist()},
                                    "resistance_per_length": matrices(z.resistance_per_length, "resistance_per_length"),
                                    "inductance_per_length": matrices(z.inductance_per_length, "inductance_per_length")},
               "skin_depth": {"frequency": results_common.value_object(max(self.frequency), "frequency"),
                              "regions": harmonic.skin_summary(self.skin)},
               "save_fields": doc.si["results"]["save_fields"]}
        results_common.add_depth_totals(out, depth_03(doc))
        if self.core_loss is not None:
            out["core_loss"] = self.core_loss.summary()
        results_common.dumps_summary(out)
        return out

    def save(self, outdir):
        """Write a result without overwriting or mixing earlier result files."""
        return harmonic.save(self, TYPE, outdir)


def summary_text(doc) -> str:
    shown = common.shown
    doc.validate()
    name, p, path = common.entry(doc)
    parts = []
    for c, s in p["conductors"].items():
        what = (harmonic.shown_phasor(doc, s["current"], f"{path}.conductors.{c}.current") if "current" in s
                else "return" if c == p.get("return_conductor") else "no net current")
        parts.append(f"{c} (region {s['region']}, {what})")
    back = (f"return conductor {p['return_conductor']}" if p.get("return_conductor")
            else "flux walls " + ", ".join(p[KEY]))
    lines = [f"{doc.si['name']} (openphysics 0.3)",
             f"  physics {name}: {TYPE}, time-harmonic eddy currents (planar A_z, per depth), P{p.get('element_order', 1)}",
             f"  conductors {', '.join(parts)}; {back}; other boundaries natural"]
    if p.get(APPLIED):
        lines.append("  applied field " + ", ".join(
            f"B{a} {harmonic.shown_phasor(doc, s, f'{path}.{APPLIED}.{a}')}" for a, s in p[APPLIED].items()))
    if core.KEY in p:
        lines.append("  core loss of " + ", ".join(f"{r} ({s['law']})" for r, s in p[core.KEY]["regions"].items()))
    lines += [f"  frequency {shown(doc, f'{path}.frequency')}; element_size {shown(doc, 'mesh.element_size')}",
              "  output: A, B, J as peak phasors (exp(-i omega t)); mean loss and energy; Z = R - i omega L (Ohm/m)"]
    return "\n".join(lines)


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=TYPE, types=frozenset({TYPE}), precedence=82,
    validate=validate, run=run, summary=summary_text, result_types=(EddyCurrent2DRunResult,), fresh_output=True,
    stage_refusal="{stage} is not a stage of em.eddy_current2d; use run(document)",
    slots=_slots(), forms_03=frozenset({"v1"}), refuse_03=_refuse_03))
