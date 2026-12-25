# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``em.rotating_machine2d`` and ``em.rotating_machine_static2d``: a 2D machine with a turning rotor (headless).

A format 0.3 document whose geometry is a ``machine`` block (``geometry.machine``) describes a rotor disk and a
stator annulus of concentric layers, each layer optionally split by angle into named sectors (slots, coil sides,
magnet poles). The rotor's last outer radius is the sliding circle and equals the stator's ``inner_radius``; both
sides have ``angular_divisions`` N nodes on it. The meshes are galerkin's ``disk_mesh`` (rotor) and
``layered_annulus_mesh`` (stator) with the same N, regions renamed per element by the angle of its centroid.
``cell_diagonals`` says how their quadrilaterals are cut: ``"alternating"`` (the default, an even N) or
``"one_direction"``, whose torque carries an offset (docs/packages/simcase/em_rotating_machine2d.md); the
solve is ``galerkin.rotating_machine.solve_rotating_machine`` (transient) or ``solve_rotating_machine_static``
(a magnetostatic sweep over rotor angles), on P1 triangles over the axial length ``axial_length``.

- Materials give a real ``relative_permeability`` (default 1) and ``electrical_conductivity`` (default 0): a
  conducting region is a solid conductor, with ``conductors: {region: {"electric_field": E}}`` its longitudinal
  field (default 0: shorted ends).
- ``permanent_magnets: {region: {"remanent_flux_density", "pattern", "sign", "direction", "pole_pairs"}}``:
  linear magnets, B = mu0 mu_rec H + B_r with mu_rec the region's ``relative_permeability``; ``pattern`` is
  ``radial`` (B_r along r), ``parallel`` (along ``direction``) or ``radial_sinusoid`` (B_r cos(p theta) along r),
  in the frame of the side holding the region. A key names a region or a repeated sector's base name; copies of a
  sector with ``repeat.alternate`` alternate their sign.
- ``windings: {name: {"sides": {region: {"turn_count": N, "direction": "+z" | "-z"}}, "current" |
  "electric_potential", "resistance"}}``: stranded windings on one side each, driven by a current or by a terminal
  voltage through their resistance (required then); a drive is a constant or a waveform as in
  ``em.transient_eddy2d``.
- With a ``circuit`` (``simcase.em_circuit``, transient only) every winding has ``nodes: [positive, negative]`` in place
  of a drive and a resistance, a conducting region joins it by ``conductors: {region: {"nodes": [...]}}``, every
  other one is shorted, and ``galerkin.circuit_rotating_machine`` solves the field and the circuit together.
- Transient: ``rotor_speed`` and ``initial_rotor_angle`` give the rotor angle ``initial + omega (t - t0)`` at each
  study time, each a whole pitch 2 pi / N (to 1e-8 pitch); ``study: {"type": "transient", "time": ...}``. Static:
  ``rotor_angles`` (each a whole pitch), constant ``current`` per winding, ``study: {"type": "single"}``.
- ``torque_band: [r_in, r_out]`` (two node rings of the gap, the Arkkio band), ``prescribed_magnetic_vector_potential:
  {"outer": Wb/m}`` (the stator's outside, required).

The torque is Arkkio's band formula as the engine computes it. On meshes cut in one direction it carries the
engine's mesh-orientation offset (docs/packages/galerkin/rotating_machine.md); flux linkages, voltages and fields
carry no such offset.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import em_circuit
from . import em_transient_eddy2d as te
from . import results_common, torque_resolution
from .diagnostics import DocumentError
from .registry import PhysicsKind, register

TYPE = "em.rotating_machine2d"
STATIC_TYPE = "em.rotating_machine_static2d"
TYPES = (TYPE, STATIC_TYPE)
KIND_NAME = "rotating_machine2d"
RESULT_FORMATS = {TYPE: "em.rotating_machine2d-result-v1", STATIC_TYPE: "em.rotating_machine_static2d-result-v1"}
FIELD_LAYOUTS = {TYPE: "em-rotating-machine2d-p1-rotor-stator-v1",
                 STATIC_TYPE: "em-rotating-machine-static2d-p1-rotor-stator-v1"}
#: the layout of a transient run with a circuit: no induced_voltage (it is the winding's voltage), the circuit's arrays
CIRCUIT_LAYOUT = "em-rotating-machine2d-circuit-p1-rotor-stator-v1"
KEY = "prescribed_magnetic_vector_potential"
PATTERNS = ("radial", "parallel", "radial_sinusoid")
DIRECTIONS = ("+z", "-z")
STARTS = ("rest", "magnetostatic")
MINIMUM_DIVISIONS = 12
MAXIMUM_TIMES = 20001
MAXIMUM_ANGLES = 2001
ON_PITCH = 1e-8
SLIDING = 1e-12
#: ``geometry.machine.cell_diagonals`` -> galerkin's ``diagonals``; the first is the default
CELL_DIAGONALS = {"alternating": "alternating", "one_direction": "uniform"}
TORQUE_NOTES = {
    "alternating": "Arkkio band torque as galerkin.rotating_machine computes it, on alternating cell diagonals; its "
                   "peak still changes with refinement, so repeat it with twice the angular and twice the radial "
                   "divisions; the static sweep's co-energy difference is a second route to it "
                   "(docs/packages/simcase/em_rotating_machine2d.md)",
    "odd": "Arkkio band torque as galerkin.rotating_machine computes it; a sector or gap spans an odd number of cells "
           "(W-SECTOR-ODD-CELLS), so it carries a false torque even on a symmetric machine; double angular_divisions, or "
           "take the difference of the static sweep's co-energy, which is almost free of it "
           "(docs/packages/simcase/em_rotating_machine2d.md)",
    "one_direction": "Arkkio band torque as galerkin.rotating_machine computes it; with cell_diagonals one_direction it "
                     "carries a mesh-orientation offset that falls with refinement "
                     "(docs/packages/galerkin/rotating_machine.md); the static sweep's co-energy has none"}
_REFUSED = {
    "frequency": "a machine run takes the study's times (transient) or rotor_angles (static)",
    "magnetic_material": "nonlinear B-H materials are not taken (the engine is linear)",
    "element_order": "the machine solves on linear (P1) triangles only",
    "coils": "a machine has windings (windings: {name: {sides: ...}}), not coils",
}
_TRANSIENT_ONLY = ("rotor_speed", "initial_rotor_angle", "conductors", "initial_state", "time_integration")


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


# ----------------------------------------------------------------------------- slots

def _type_slots(type_name):
    p = "physics.*{" + type_name + "}"
    w, m = f"{p}.windings.*", f"{p}.permanent_magnets.*"
    transient = type_name == TYPE
    out = [{"pattern": f"{p}.type", "kind": "enum", "values": [type_name], "required": True},
           {"pattern": f"{p}.windings", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": w, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{w}.sides", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{w}.sides.*", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{w}.sides.*.turn_count", "kind": "quantity", "quantity": "turn_count", "forms": ["BC"],
            "required": True},
           {"pattern": f"{w}.sides.*.direction", "kind": "enum", "values": list(DIRECTIONS), "required": True},
           {"pattern": f"{w}.resistance", "kind": "quantity", "quantity": "resistance", "forms": ["QS", "AV"]},
           {"pattern": f"{p}.permanent_magnets", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": m, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{m}.remanent_flux_density", "kind": "quantity", "quantity": "remanent_flux_density",
            "forms": ["QS", "AV"], "required": True},
           {"pattern": f"{m}.pattern", "kind": "enum", "values": list(PATTERNS), "required": True},
           {"pattern": f"{m}.sign", "kind": "enum", "values": [1, -1], "default": 1,
            "default_reason": "the remanence points along the pattern's own direction"},
           {"pattern": f"{m}.direction", "kind": "quantity", "quantity": "arc_angle", "forms": ["QS", "AV"]},
           {"pattern": f"{m}.pole_pairs", "kind": "quantity", "quantity": "subdivision_count", "forms": ["BC"]},
           {"pattern": f"{p}.torque_band", "kind": "quantity", "quantity": "radius", "forms": ["SL"],
            "required": True},
           {"pattern": f"{p}.{KEY}", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{p}.{KEY}.*", "kind": "quantity", "quantity": "prescribed_magnetic_vector_potential",
            "forms": ["QS", "AV"]}]
    if transient:
        out += te._drive_slots(w, "current", "current") + te._drive_slots(w, "electric_potential",
                                                                           "electric_potential")
        out += [{"pattern": f"{p}.conductors", "kind": "structural", "forms": ["OBJECT"]},
                {"pattern": f"{p}.conductors.*", "kind": "structural", "forms": ["OBJECT"]},
                *te._drive_slots(f"{p}.conductors.*", "electric_field", "electric_field"),
                *em_circuit.nodes_slots(w), *em_circuit.nodes_slots(f"{p}.conductors.*"),
                *em_circuit.circuit_slots(p, te._drive_slots),
                {"pattern": f"{p}.rotor_speed", "kind": "quantity", "quantity": "angular_velocity",
                 "forms": ["QS", "AV"], "required": True},
                {"pattern": f"{p}.initial_rotor_angle", "kind": "quantity", "quantity": "rotor_angle",
                 "forms": ["QS", "AV"], "default": "0 deg", "default_reason": "the rotor starts at its reference"},
                {"pattern": f"{p}.initial_state", "kind": "enum", "values": list(STARTS), "default": "rest",
                 "default_reason": "the run starts from rest (A = 0 at the first time)"},
                {"pattern": f"{p}.time_integration", "kind": "enum", "values": list(te.SCHEMES), "default": "bdf2",
                 "default_reason": "second-order backward differences (one backward Euler step first)"}]
    else:
        out += [{"pattern": f"{w}.current", "kind": "quantity", "quantity": "current", "forms": ["QS", "AV"]},
                {"pattern": f"{p}.rotor_angles", "kind": "quantity", "quantity": "rotor_angle", "forms": ["TA"],
                 "required": True}]
        out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT",
                 "message": f"{key} is a key of {TYPE}; {STATIC_TYPE} sweeps rotor_angles with constant currents"}
                for key in _TRANSIENT_ONLY + ("electric_potential",)]
        out.append({"pattern": f"{p}.{em_circuit.BLOCK}", "kind": "refused", "code": "E-CONTRACT",
                    "message": f"a circuit is a key of {TYPE}; {STATIC_TYPE} sweeps rotor_angles with constant "
                               "currents"})
        out.append({"pattern": f"{w}.electric_potential", "kind": "refused", "code": "E-CONTRACT",
                    "message": f"{STATIC_TYPE} drives windings with a constant current; a voltage drive is a key "
                               f"of {TYPE}"})
    out += [{"pattern": f"{p}.{key}", "kind": "refused", "code": "E-CONTRACT", "message": message}
            for key, message in _REFUSED.items()]
    return out


def machine_slots():
    """The physics slots of both machine types (``simcase.slots``), data only."""
    out = _type_slots(TYPE) + _type_slots(STATIC_TYPE)
    out += [{"pattern": "materials.*", "kind": "override", "library": "vacuum",
             "reads": {t: ["electrical_conductivity", "relative_permeability"] for t in TYPES}},
            {"pattern": "materials.*.electrical_conductivity", "kind": "override", "default": "0 S/m",
             "default_reason": "a nonconducting material (electrical_conductivity 0 S/m)"},
            {"pattern": "materials.*.relative_permeability", "kind": "override", "default": 1,
             "default_reason": "dimensionless default: a nonmagnetic material (relative_permeability 1)"},
            {"pattern": "name", "kind": "override", "default": "untitled",
             "default_reason": "structural default: the document has no name"},
            {"pattern": "results", "kind": "override", "default": {"save_fields": True, "plots": False},
             "default_reason": "structural default of machine documents"},
            {"pattern": "results.save_fields", "kind": "override", "default": True,
             "default_reason": "structural default of machine documents"},
            {"pattern": "results.plots", "kind": "override", "default": False,
             "default_reason": "structural default of machine documents (headless)"}]
    return tuple(out)


def _refuse_03(tree):
    g = tree.get("geometry") if isinstance(tree, dict) else None
    if not isinstance(g, dict) or "machine" not in g:
        return ("geometry", "a machine type takes a machine geometry block (geometry.machine: a rotor disk and a "
                            "stator annulus of layers meeting on a sliding circle), not geometry.components")
    extra = sorted(set(g) - {"machine"})
    if extra:
        return (f"geometry.{extra[0]}", f"a machine geometry block holds machine only, not {extra[0]}")
    return None


# ----------------------------------------------------------------------------- geometry

@dataclass(frozen=True)
class Sector:
    name: str            # the region name of this copy
    base: str            # the sector's name as written (a repeat's copies share it)
    centre: float        # rad
    width: float         # rad
    material: str
    sign: int            # +1, or the alternating sign of a repeat's copy


def _sectors(layer) -> list:
    out = []
    for s in layer.get("sectors") or []:
        rep = s.get("repeat")
        if rep is None:
            out.append(Sector(s["name"], s["name"], float(s["centre"]), float(s["width"]), s["material"], 1))
            continue
        for i in range(int(rep["count"])):
            sign = (-1) ** i if rep.get("alternate") else 1
            out.append(Sector(f"{s['name']}{i}", s["name"], float(s["centre"]) + i * float(rep["step"]),
                              float(s["width"]), s["material"], sign))
    return out


def in_sector(theta, centre, width):
    """Whether angles theta (rad) lie within centre +- width/2 (strictly), on the circle."""
    return np.abs(np.angle(np.exp(1j * (np.asarray(theta) - centre)))) < width / 2


def _machine(doc):
    return doc.si["geometry"]["machine"]


def cell_diagonals(doc) -> str:
    """How the machine's quadrilaterals are cut: ``"alternating"`` (default) or ``"one_direction"``."""
    return _machine(doc).get("cell_diagonals", "alternating")


def odd_runs(doc) -> list:
    """``[(side, layer index, [text])]``: the layers in which a sector, or a gap between two, spans an odd number of
    cells. Alternating diagonals mirror the mesh about node lines only; the middle of such a sector is no node line, so a
    machine symmetric about it is not solved on a symmetric mesh. Empty with one-direction diagonals."""
    if cell_diagonals(doc) != "alternating":
        return []
    n = int(_machine(doc)["angular_divisions"])
    pitch = 2 * math.pi / n
    middle = (np.arange(n) + 0.5) * pitch
    out = []
    for side, i, layer, sectors in layer_table(doc):
        label = np.full(n, -1)
        for k, s in enumerate(sectors):
            label[in_sector(middle, s.centre, s.width - 2 * ON_PITCH * pitch)] = k
        starts = np.flatnonzero(label != np.roll(label, 1))
        if not len(starts):
            continue
        found = {}
        for a, count in zip(starts, np.diff(np.append(starts, starts[0] + n))):
            if count % 2:
                name = sectors[label[a]].base if label[a] >= 0 else layer.get("remainder", layer["name"])
                found.setdefault((name, int(count)), 0)
                found[name, int(count)] += 1
        if found:
            out.append((side, i, [f"{name!r} {count} cells" + (f" ({times} times)" if times > 1 else "")
                                  for (name, count), times in found.items()]))
    return out


def _note_odd_runs(doc):
    from physmat.units import Diagnostic
    n = int(_machine(doc)["angular_divisions"])
    for side, i, texts in odd_runs(doc):
        found = Diagnostic("W-SECTOR-ODD-CELLS", f"geometry.machine.{side}.layers[{i}].sectors", (
            f"an odd number of cells: {', '.join(texts)}. The mesh is symmetric about node lines only, and the middle of "
            "an odd sector is not one, so even a symmetric machine gets a false torque. Double "
            f"geometry.machine.angular_divisions (to {2 * n}), and the radial_divisions with it for accuracy; the static "
            "sweep's co-energy difference has no false mean torque"))
        if not any(d.code == found.code and d.path == found.path for d in doc.diagnostics):
            doc.diagnostics.append(found)


def layer_table(doc):
    """``[(side, layer index, layer, [Sector])]`` of both sides, rotor first, in document order."""
    m = _machine(doc)
    return [(side, i, layer, _sectors(layer)) for side in ("rotor", "stator")
            for i, layer in enumerate(m[side]["layers"])]


def region_materials(doc) -> dict:
    """``{region: material}`` of every region the document names (layers, sectors, remainders), rotor first."""
    out = {}
    for _side, _i, layer, sectors in layer_table(doc):
        out.setdefault(layer.get("remainder", layer["name"]), layer["material"])
        for s in sectors:
            out.setdefault(s.name, s.material)
    return out


def region_sides(doc) -> dict:
    out = {}
    for side, _i, layer, sectors in layer_table(doc):
        out.setdefault(layer.get("remainder", layer["name"]), side)
        for s in sectors:
            out.setdefault(s.name, side)
    return out


def _renamed(mesh, side_layers):
    """The mesh with its layer regions split by sector (element centroid angle), named as the document names
    them."""
    from galerkin.mesh import Mesh
    c = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)].mean(axis=1)
    theta = np.mod(np.arctan2(c[:, 1], c[:, 0]), 2 * np.pi)
    labels = np.empty(len(c), dtype=object)
    regions = np.asarray(mesh.regions)
    for k, (layer, sectors) in enumerate(side_layers):
        here = regions == k
        labels[here] = layer.get("remainder", layer["name"])
        for s in sectors:
            labels[here & in_sector(theta, s.centre, s.width)] = s.name
    names = list(dict.fromkeys(labels.tolist()))
    index = {n: i for i, n in enumerate(names)}
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
                np.array([index[x] for x in labels], dtype=np.int64), names)


def machine_meshes(doc):
    """``(rotor mesh, stator mesh)`` of a machine document (metres): galerkin's disk_mesh and
    layered_annulus_mesh with the document's divisions and cell diagonals, regions renamed per element by sector."""
    from galerkin.mesh import disk_mesh, layered_annulus_mesh
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    m = _machine(doc)
    n = int(m["angular_divisions"])
    diagonals = CELL_DIAGONALS[cell_diagonals(doc)]
    table = layer_table(doc)
    rl = [(layer, s) for side, _i, layer, s in table if side == "rotor"]
    sl = [(layer, s) for side, _i, layer, s in table if side == "stator"]
    # The layers stay numbered here: two may share a name that a remainder replaces, and the mesh would make them one region.
    rotor = disk_mesh([float(layer["outer_radius"]) for layer, _ in rl],
                      [int(layer["radial_divisions"]) for layer, _ in rl], n,
                      diagonals=diagonals)
    stator = layered_annulus_mesh(float(m["stator"]["inner_radius"]), [float(layer["outer_radius"]) for layer, _ in sl],
                                  [int(layer["radial_divisions"]) for layer, _ in sl], n, diagonals=diagonals)
    return _renamed(rotor, rl), _renamed(stator, sl)


# ----------------------------------------------------------------------------- validation

def _check_geometry(doc):
    m = _machine(doc)
    g = "geometry.machine"
    n = int(m["angular_divisions"])
    if n < MINIMUM_DIVISIONS:
        _refuse(f"{g}.angular_divisions: at least {MINIMUM_DIVISIONS} divisions around the circle, got {n}",
                f"{g}.angular_divisions", "E-DOMAIN")
    if n % 2 and cell_diagonals(doc) == "alternating":
        _refuse(f"{g}.angular_divisions: {n} is odd; alternating cell diagonals close around the circle only with an "
                f"even number of divisions. Use {n - 1} or {n + 1} (the rotor angles are then whole pitches of the new "
                f"number), or {g}.cell_diagonals \"one_direction\", whose torque carries a mesh-orientation offset",
                f"{g}.angular_divisions", "E-DOMAIN")
    if not float(m["axial_length"]) > 0:
        _refuse(f"{g}.axial_length: the machine's axial length is above 0", f"{g}.axial_length", "E-DOMAIN")
    previous = 0.0
    for i, layer in enumerate(m["rotor"]["layers"]):
        r = float(layer["outer_radius"])
        if not r > previous:
            _refuse(f"{g}.rotor.layers[{i}].outer_radius: the rotor's outer radii increase strictly from 0",
                    f"{g}.rotor.layers[{i}].outer_radius", "E-DOMAIN")
        previous = r
    sliding = previous
    inner = float(m["stator"]["inner_radius"])
    if abs(inner - sliding) > SLIDING * sliding:
        _refuse(f"{g}.stator.inner_radius: the stator's inner radius is the sliding circle and equals the rotor's "
                f"last outer radius ({sliding:.9g} m), got {inner:.9g} m", f"{g}.stator.inner_radius", "E-DOMAIN")
    previous = inner
    for i, layer in enumerate(m["stator"]["layers"]):
        r = float(layer["outer_radius"])
        if not r > previous:
            _refuse(f"{g}.stator.layers[{i}].outer_radius: the stator's outer radii increase strictly from its inner "
                    "radius", f"{g}.stator.layers[{i}].outer_radius", "E-DOMAIN")
        previous = r
    seen = {}
    for side, i, layer, sectors in layer_table(doc):
        at = f"{g}.{side}.layers[{i}]"
        names = [layer.get("remainder", layer["name"])] + [s.name for s in sectors]
        for name in names:
            if name in seen and seen[name] != (side, i):
                _refuse(f"{at}: region name {name!r} is also used at {seen[name][0]} layer {seen[name][1]}; region "
                        "names are unique across rotor and stator", at)
            seen[name] = (side, i)
        if len(set(names)) != len(names):
            _refuse(f"{at}: the layer names a region twice ({sorted(names)})", at)
        for a in range(len(sectors)):
            for b in range(a + 1, len(sectors)):
                sa, sb = sectors[a], sectors[b]
                gap = abs(math.remainder(sa.centre - sb.centre, 2 * math.pi))
                if gap < (sa.width + sb.width) / 2 - 1e-9:             # rad: sectors that touch may round either way
                    _refuse(f"{at}.sectors: sectors {sa.name!r} and {sb.name!r} overlap (centres {math.degrees(gap):.6g}"
                            f" deg apart, half-widths {math.degrees(sa.width / 2):.6g} and "
                            f"{math.degrees(sb.width / 2):.6g} deg)", f"{at}.sectors", "E-DOMAIN")
    for side, index in (("rotor", -1), ("stator", 0)):
        layers = m[side]["layers"]
        layer = layers[index]
        i = len(layers) - 1 if index < 0 else 0
        at = f"{g}.{side}.layers[{i}]"
        if layer.get("sectors"):
            _refuse(f"{at}: the layer at the sliding circle is air in one piece (no sectors)", f"{at}.sectors")
        mname = layer["material"]
        if (common.material_value(doc, mname, "relative_permeability", 1.0) != 1
                or common.material_value(doc, mname, "electrical_conductivity", 0.0) != 0):
            _refuse(f"{at}.material: the layer at the sliding circle is air (relative_permeability 1, "
                    f"electrical_conductivity 0); material {mname!r} is not", f"{at}.material")


def _magnet_entries(doc, p, path):
    """``{region: (spec, sign)}`` of the magnets, a repeated sector's base name expanded to its copies."""
    by_base = {}
    for _side, _i, _layer, sectors in layer_table(doc):
        for s in sectors:
            by_base.setdefault(s.base, []).append(s)
    regions = region_materials(doc)
    out = {}
    for key, spec in (p.get("permanent_magnets") or {}).items():
        at = f"{path}.permanent_magnets.{key}"
        if key in regions and key not in by_base:
            targets = [(key, 1)]
        elif key in by_base:
            targets = [(s.name, s.sign) for s in by_base[key]]
        else:
            _refuse(f"{at}: {key!r} is not a region or a sector of the machine (its regions: {sorted(regions)})", at,
                    "E-SELECTION-UNKNOWN")
        if spec["pattern"] == "parallel" and "direction" not in spec:
            _refuse(f"{at}.direction: a parallel magnet gives its direction (an angle)", f"{at}.direction",
                    "E-KEY-MISSING")
        if spec["pattern"] == "radial_sinusoid" and "pole_pairs" not in spec:
            _refuse(f"{at}.pole_pairs: a radial_sinusoid magnet gives its pole pairs", f"{at}.pole_pairs",
                    "E-KEY-MISSING")
        mname = regions[targets[0][0]]
        authored = ((doc.data.get("materials") or {}).get(mname) or {})
        if "relative_permeability" not in authored:
            _refuse(f"materials.{mname}.relative_permeability: material {mname!r} holds magnet {key!r}; give its "
                    "recoil permeability as relative_permeability", f"materials.{mname}.relative_permeability",
                    "E-PROPERTY-MISSING")
        for region, sign in targets:
            if region in out:
                _refuse(f"{at}: region {region!r} is already a magnet", at)
            out[region] = (spec, sign)
    return out


def _windings(doc, p, path, transient):
    sides = region_sides(doc)
    regions = region_materials(doc)
    for name, spec in (p.get("windings") or {}).items():
        at = f"{path}.windings.{name}"
        if not spec["sides"]:
            _refuse(f"{at}.sides: a winding names at least one side region", f"{at}.sides", "E-KEY-MISSING")
        where = set()
        for region in spec["sides"]:
            if region not in regions:
                _refuse(f"{at}.sides.{region}: {region!r} is not a region of the machine (its regions: "
                        f"{sorted(regions)})", f"{at}.sides.{region}", "E-SELECTION-UNKNOWN")
            where.add(sides[region])
            mname = regions[region]
            if common.material_value(doc, mname, "electrical_conductivity", 0.0) != 0:
                _refuse(f"materials.{mname}.electrical_conductivity: region {region!r} is a side of winding "
                        f"{name!r}; a stranded winding's material has electrical_conductivity 0",
                        f"materials.{mname}.electrical_conductivity")
        if len(where) > 1:
            _refuse(f"{at}.sides: a winding lies on one side (rotor or stator), not both", f"{at}.sides")
        if em_circuit.BLOCK in p:
            for key in ("current", "electric_potential", "resistance"):
                if key in spec:
                    _refuse(f"{at}.{key}: with a circuit the winding is driven through its nodes; put a source or a "
                            "resistor in the circuit", f"{at}.{key}")
        elif "nodes" in spec:
            _refuse(f"{at}.nodes: nodes belong to a circuit; this document has none", f"{at}.nodes")
        if transient:
            given = [d for d in ("current", "electric_potential") if d in spec]
            if len(given) > 1:
                _refuse(f"{at}: give current or electric_potential, not both", f"{at}.electric_potential")
            for d in given:
                te._check_drive(spec[d], f"{at}.{d}")
            if "electric_potential" in spec and "resistance" not in spec:
                _refuse(f"{at}.resistance: a voltage-driven winding needs its resistance (> 0 Ohm)",
                        f"{at}.resistance", "E-KEY-MISSING")
        if "resistance" in spec and not float(spec["resistance"]) > 0:
            _refuse(f"{at}.resistance: a winding resistance is above 0 Ohm", f"{at}.resistance", "E-DOMAIN")


def _branches(p, path) -> dict:
    """``{name: document path}`` of the windings and the conducting regions a circuit joins, in document order."""
    return {**{w: f"{path}.windings.{w}" for w in p.get("windings") or {}},
            **{r: f"{path}.conductors.{r}" for r, spec in (p.get("conductors") or {}).items() if "nodes" in spec}}


def rotor_angles(doc):
    """The rotor angles the engine receives (rad): a whole number of pitches each, refused otherwise."""
    name, p, path = common.entry(doc)
    n = int(_machine(doc)["angular_divisions"])
    pitch = 2 * math.pi / n
    if p["type"] == STATIC_TYPE:
        values = np.asarray(p["rotor_angles"], dtype=float)
        steps = values / pitch
        k = np.rint(steps)
        bad = np.flatnonzero(np.abs(steps - k) > ON_PITCH)
        if bad.size:
            j = int(bad[0])
            told = told_apart(math.degrees(values[j]), math.degrees(k[j] * pitch), spec=".9g")
            _refuse(f"{path}.rotor_angles: angle {j + 1} ({told[0]} deg) is not a whole pitch "
                    f"(360/{n} = {360 / n:.9g} deg); the nearest is {told[1]} deg",
                    f"{path}.rotor_angles", "E-DOMAIN")
        return k * pitch
    t = np.asarray(doc.si["study"]["time"], dtype=float)
    omega = float(p["rotor_speed"])
    start = float(p.get("initial_rotor_angle", 0.0))
    raw = start + omega * (t - t[0])
    steps = raw / pitch
    k = np.rint(steps)
    if np.any(np.abs(steps - k) > ON_PITCH):
        dt = float(t[1] - t[0])
        per_step = omega * dt / pitch
        nearest = round(per_step) * pitch / dt
        if abs(start / pitch - round(start / pitch)) > ON_PITCH:
            _refuse(f"{path}.initial_rotor_angle: {math.degrees(start):.9g} deg is not a whole pitch "
                    f"(360/{n} = {360 / n:.9g} deg)", f"{path}.initial_rotor_angle", "E-DOMAIN")
        told = told_apart(omega, nearest, spec=".9g")
        _refuse(f"{path}.rotor_speed: {told[0]} rad/s turns the rotor {per_step:.9g} pitches per time step "
                f"({dt:.9g} s); the angle must be a whole pitch (360/{n} deg) at every time. The nearest speed that "
                f"is: {told[1]} rad/s ({round(per_step)} pitches per step)", f"{path}.rotor_speed", "E-DOMAIN")
    return k * pitch


def validate(doc) -> None:
    from .transient_thermal_contract import study_times_03
    if doc.si is None:
        _refuse('a machine type reads format 0.3 documents only ("openphysics": "0.3")', "openphysics", "E-FORMAT")
    name, p, path = common.entry(doc)
    transient = p["type"] == TYPE
    for key in doc.data.get("mesh") or {}:
        _refuse(f"mesh.{key}: {p['type']} does not take {key}; angular_divisions and the radial_divisions of the layers in "
                "geometry.machine set the mesh", f"mesh.{key}", "E-KEY-UNKNOWN")
    _check_geometry(doc)
    regions = region_materials(doc)
    materials = doc.si.get("materials") or {}
    for mname in dict.fromkeys(regions.values()):
        if mname == common.VACUUM:
            continue
        if mname not in materials:
            _refuse(f"geometry.machine: material {mname!r} is not \"{common.VACUUM}\" or a name of materials",
                    "materials", "E-MATERIAL-UNKNOWN")
        at = f"materials.{mname}"
        if common.authored_is_complex(doc, mname, "relative_permeability"):
            _refuse(f"{at}.relative_permeability: the machine takes a real relative_permeability; write one number",
                    f"{at}.relative_permeability", "E-VALUE-FORM")
        if not float(np.real(materials[mname].get("relative_permeability", 1))) > 0:
            _refuse(f"{at}.relative_permeability: must be > 0", f"{at}.relative_permeability", "E-DOMAIN")
        if not float(materials[mname].get("electrical_conductivity", 0.0)) >= 0:
            _refuse(f"{at}.electrical_conductivity: must not be negative", f"{at}.electrical_conductivity",
                    "E-DOMAIN")
    magnets = _magnet_entries(doc, p, path)
    _windings(doc, p, path, transient)
    winding_regions = {r for w in (p.get("windings") or {}).values() for r in w["sides"]}
    both = sorted(set(magnets) & winding_regions)
    if both:
        _refuse(f"{path}.permanent_magnets: region {both[0]!r} is also a winding side", f"{path}.permanent_magnets")
    for region in (p.get("conductors") or {}):
        at = f"{path}.conductors.{region}"
        if region not in regions:
            _refuse(f"{at}: {region!r} is not a region of the machine", at, "E-SELECTION-UNKNOWN")
        if common.material_value(doc, regions[region], "electrical_conductivity", 0.0) <= 0:
            _refuse(f"{at}: region {region!r} does not conduct (its material's electrical_conductivity is 0); a "
                    "conductor's electric_field needs a conducting region", at)
        spec = p["conductors"][region]
        if em_circuit.BLOCK not in p and "nodes" in spec:
            _refuse(f"{at}.nodes: nodes belong to a circuit; this document has none", f"{at}.nodes")
        if em_circuit.BLOCK in p and "electric_field" in spec:
            _refuse(f"{at}.electric_field: with a circuit a conducting region has nodes, or is shorted",
                    f"{at}.electric_field")
        if em_circuit.BLOCK in p and region in (p.get("windings") or {}):
            _refuse(f"{at}: {region!r} is also a winding; every name of a circuit is used once", at)
        if "electric_field" in p["conductors"][region]:
            te._check_drive(p["conductors"][region]["electric_field"], f"{at}.electric_field")
    for tag in p.get(KEY) or {}:
        if tag != "outer":
            _refuse(f"{path}.{KEY}.{tag}: a machine's flux wall is the stator's outside, \"outer\"",
                    f"{path}.{KEY}.{tag}", "E-SELECTION-UNKNOWN")
    band = [float(v) for v in p["torque_band"]]
    if len(band) != 2 or not 0 < band[0] < band[1]:
        _refuse(f"{path}.torque_band: two radii r_in < r_out in the air gap", f"{path}.torque_band", "E-DOMAIN")
    if transient:
        if doc.si["study"].get("type") != "transient":
            _refuse(f'study: {TYPE} takes {{"type": "transient", "time": ...}} with uniformly spaced times',
                    "study.type")
        times = study_times_03(doc)
        if len(times) > MAXIMUM_TIMES:
            _refuse(f"study.time: {len(times)} times; {TYPE} takes at most {MAXIMUM_TIMES}", "study.time",
                    "E-DOMAIN")
        if len(times) < 2:
            _refuse(f"study.time: {TYPE} takes at least two times", "study.time", "E-DOMAIN")
        if em_circuit.BLOCK in p:
            branches = _branches(p, path)
            if not branches:
                _refuse(f"{path}.windings: a circuit needs a winding, or a conducting region with nodes, to join",
                        f"{path}.windings", "E-KEY-MISSING")
            em_circuit.check(p, path, branches, te._check_drive, [float(t) for t in times])
    else:
        if doc.si["study"].get("type") not in (None, "single"):
            _refuse(f'study: {STATIC_TYPE} takes {{"type": "single"}} and sweeps rotor_angles', "study.type")
        if len(p["rotor_angles"]) > MAXIMUM_ANGLES:
            _refuse(f"{path}.rotor_angles: at most {MAXIMUM_ANGLES} angles", f"{path}.rotor_angles", "E-DOMAIN")
    rotor_angles(doc)
    _note_odd_runs(doc)
    if doc.si["results"].get("plots"):
        _refuse("results.plots: the machine types are headless; set results.plots to false", "results.plots")


# ----------------------------------------------------------------------------- solving

def remanence(spec, sign):
    """The engine's remanence of one magnet region: a callback (x, y) -> (M, 2) in T (in the side's frame)."""
    b = float(spec["remanent_flux_density"]) * float(spec.get("sign", 1)) * sign
    pattern = spec["pattern"]
    if pattern == "parallel":
        d = float(spec["direction"])
        direction = np.array([math.cos(d), math.sin(d)])

        def parallel(x, y):
            return np.tile(b * direction, (len(np.atleast_1d(x)), 1))
        return parallel
    p = int(spec.get("pole_pairs", 0))

    def radial(x, y):
        th = np.arctan2(y, x)
        amp = b * np.cos(p * th) if pattern == "radial_sinusoid" else b * np.ones_like(th)
        return np.stack([amp * np.cos(th), amp * np.sin(th)], axis=1)
    return radial


def solver_arguments(doc) -> dict:
    """The keyword arguments of the engine's transient or static machine solve."""
    _name, p, path = common.entry(doc)
    transient = p["type"] == TYPE
    regions = region_materials(doc)
    magnets = _magnet_entries(doc, p, path)
    mu = {r: float(np.real(common.material_value(doc, m, "relative_permeability", 1.0)))
          for r, m in regions.items() if r not in magnets}
    windings = {w: {region: float(s["turn_count"]) * (1.0 if s["direction"] == "+z" else -1.0)
                    for region, s in spec["sides"].items()} for w, spec in (p.get("windings") or {}).items()}
    kwargs = {"rotor_angle": rotor_angles(doc), "relative_permeability": mu,
              "length": float(_machine(doc)["axial_length"]),
              "integration_annulus_radii": tuple(float(v) for v in p["torque_band"]),
              "permanent_magnet": {r: (remanence(spec, sign),
                                       float(np.real(common.material_value(doc, regions[r], "relative_permeability",
                                                                           1.0))))
                                   for r, (spec, sign) in magnets.items()} or None,
              "windings": windings or None,
              "prescribed_magnetic_vector_potential": {t: float(v) for t, v in (p.get(KEY) or {}).items()} or None}
    specs = p.get("windings") or {}
    if transient:
        sigma = {r: float(common.material_value(doc, m, "electrical_conductivity", 0.0)) for r, m in regions.items()}
        sigma = {r: v for r, v in sigma.items() if v > 0}
        kwargs.update(time=np.asarray(doc.si["study"]["time"], dtype=float),
                      current={w: te.waveform(s["current"]) for w, s in specs.items() if "current" in s} or None,
                      electric_potential={w: te.waveform(s["electric_potential"]) for w, s in specs.items()
                                          if "electric_potential" in s} or None,
                      resistance={w: float(s["resistance"]) for w, s in specs.items() if "resistance" in s} or None,
                      electrical_conductivity=sigma or None,
                      electric_field={r: te.waveform(c["electric_field"]) for r, c in (p.get("conductors") or {}).items()
                                      if "electric_field" in c} or None,
                      initial_state=p.get("initial_state", "rest"),
                      time_integration=p.get("time_integration", "bdf2"))
        if em_circuit.BLOCK in p:
            for key in ("current", "electric_potential", "resistance", "electric_field"):
                del kwargs[key]
            kwargs["circuit"] = em_circuit.build(p, _branches(p, path), path, te.waveform)
    else:
        kwargs["current"] = {w: float(s["current"]) for w, s in specs.items() if "current" in s} or None
    return kwargs


def solve(doc, meshes):
    """The engine's result for a validated machine document on its (rotor, stator) meshes."""
    from galerkin.rotating_machine import solve_rotating_machine, solve_rotating_machine_static
    _name, p, path = common.entry(doc)
    rotor, stator = meshes
    kwargs = solver_arguments(doc)
    engine = solve_rotating_machine if p["type"] == TYPE else solve_rotating_machine_static
    try:
        if "circuit" in kwargs:
            from galerkin.circuit_rotating_machine import solve_circuit_rotating_machine
            return em_circuit.solve(lambda: solve_circuit_rotating_machine(rotor, stator, **kwargs), doc, p, path,
                                    _branches(p, path)), kwargs
        return engine(rotor, stator, **kwargs), kwargs
    except DocumentError:
        raise
    except ValueError as exc:
        common.solver_refusal(exc, path)


def run(doc, verbose=True):
    doc.validate()
    start = time.perf_counter()
    meshes = machine_meshes(doc)
    return _result(doc, meshes, time.perf_counter() - start, verbose)


def _result(doc, meshes, mesh_seconds, verbose):
    start = time.perf_counter()
    if em_circuit.BLOCK in common.entry(doc)[1]:
        doc = doc.copy()                             # a warning of this run belongs to its result only
    solved, kwargs = solve(doc, meshes)
    kind = CircuitRotatingMachine2DRunResult if "circuit" in kwargs else RotatingMachine2DRunResult
    solve_seconds = time.perf_counter() - start
    torque_resolution.flag(doc, meshes, kwargs, solved)
    result = kind(doc, meshes[0], meshes[1], kwargs, solved,
                  {"mesh": mesh_seconds, "solve": solve_seconds}, [])
    _flag_saturation(result)
    result.log = [results_common.log_header(doc).rstrip("\n"), *result.result_lines()]
    if verbose:
        print("\n".join(result.log))
    return result


def _flag_saturation(result):
    """``W-SATURATION`` (``saturation``), each region at its worst time or rotor angle; magnets are left out."""
    from .saturation import report_planar
    moments = ([f"t = {t:.6g} s" for t in result.time] if result.transient else
               [f"rotor angle {math.degrees(a):.6g} deg" for a in result.rotor_angle])
    report_planar(result.doc, result.magnetic_flux_density, result.solver_arguments["relative_permeability"], result.node_coordinates,
                  result.triangles, result.triangle_regions, result.region_names, region_materials(result.doc), axisymmetric=False,
                  moments=moments)


def solve_rotating_machine2d(doc, meshes, verbose=False):
    """Solve a machine document on existing ``(rotor, stator)`` meshes (those ``machine_meshes`` builds)."""
    from .schema import Document
    if not isinstance(doc, Document):
        doc = Document.from_dict(doc)
    doc.validate()
    _name, p, path = common.entry(doc)
    if p["type"] not in TYPES:
        _refuse(f"solve_rotating_machine2d solves {TYPE} and {STATIC_TYPE} documents, not {p['type']}",
                f"{path}.type")
    return _result(doc, tuple(meshes), 0.0, verbose)


# ----------------------------------------------------------------------------- results

@dataclass
class RotatingMachine2DRunResult:
    """A machine result in SI over the axial length: one node and triangle set, rotor first (in its own frame),
    then stator; ``summary()['mesh']`` gives the split. ``solved`` is galerkin's result."""
    doc: object
    rotor: object
    stator: object
    solver_arguments: dict
    solved: object
    timings: dict
    log: list
    #: the per-winding series of a transient run beside flux_linkage
    winding_series = ("current", "electric_potential", "induced_voltage")

    @property
    def transient(self) -> bool:
        return common.entry(self.doc)[1]["type"] == TYPE

    @property
    def physics_type(self) -> str:
        return TYPE if self.transient else STATIC_TYPE

    @property
    def result_format(self) -> str:
        return RESULT_FORMATS[self.physics_type]

    @property
    def field_layout(self) -> str:
        return FIELD_LAYOUTS[self.physics_type]

    @property
    def windings(self) -> list:
        return list(self.solver_arguments.get("windings") or {})

    @property
    def region_names(self) -> list:
        return list(self.rotor.region_names) + list(self.stator.region_names)

    @property
    def node_coordinates(self) -> np.ndarray:
        return np.vstack([np.asarray(self.rotor.nodes, dtype=float), np.asarray(self.stator.nodes, dtype=float)])

    @property
    def triangles(self) -> np.ndarray:
        return np.vstack([np.asarray(self.rotor.triangles, dtype=np.int64),
                          np.asarray(self.stator.triangles, dtype=np.int64) + len(self.rotor.nodes)])

    @property
    def triangle_regions(self) -> np.ndarray:
        return np.concatenate([np.asarray(self.rotor.regions, dtype=np.int64),
                               np.asarray(self.stator.regions, dtype=np.int64) + len(self.rotor.region_names)])

    @property
    def rotor_angle(self) -> np.ndarray:
        return np.asarray(self.solved.rotor_angle, dtype=float)

    @property
    def time(self):
        return np.asarray(self.solved.time, dtype=float) if self.transient else None

    @property
    def magnetic_vector_potential(self) -> np.ndarray:
        s = self.solved
        return np.hstack([np.asarray(s.rotor_magnetic_vector_potential, dtype=float),
                          np.asarray(s.stator_magnetic_vector_potential, dtype=float)])

    @property
    def magnetic_flux_density(self) -> np.ndarray:
        s = self.solved
        return np.concatenate([np.asarray(s.rotor_magnetic_flux_density, dtype=float),
                               np.asarray(s.stator_magnetic_flux_density, dtype=float)], axis=1)

    @property
    def torque(self) -> np.ndarray:
        return np.asarray(self.solved.torque, dtype=float)

    def _series(self, name) -> np.ndarray:
        values = getattr(self.solved, name, None) or {}
        count = len(self.rotor_angle)
        return te._stack(values, self.windings, count)

    def arrays(self) -> dict:
        out = {"node_coordinates": self.node_coordinates, "triangles": self.triangles,
               "triangle_regions": self.triangle_regions, "rotor_angle": self.rotor_angle,
               "magnetic_vector_potential": self.magnetic_vector_potential,
               "magnetic_flux_density": self.magnetic_flux_density, "torque": self.torque,
               "flux_linkage": self._series("flux_linkage"),
               "magnetic_energy": np.asarray(self.solved.magnetic_energy, dtype=float)}
        if self.transient:
            out = {"time": self.time, **out, **{name: self._series(name) for name in self.winding_series},
                   "joule_power": np.asarray(self.solved.joule_power, dtype=float)}
        else:
            out["magnetic_coenergy"] = np.asarray(self.solved.magnetic_coenergy, dtype=float)
        return out

    def field_specs(self) -> dict:
        n, m, s, w = len(self.node_coordinates), len(self.triangles), len(self.rotor_angle), len(self.windings)
        axis = "times" if self.transient else "angles"
        specs = {"node_coordinates": {"quantity": "node_coordinates", "location": "nodes", "shape": [n, 2],
                                      "components": ["x", "y"]},
                 "triangles": {"quantity": None, "location": "triangle_connectivity", "shape": [m, 3]},
                 "triangle_regions": {"quantity": None, "location": "triangles", "shape": [m]},
                 "rotor_angle": {"quantity": "rotor_angle", "location": axis, "shape": [s]},
                 "magnetic_vector_potential": {"quantity": "magnetic_vector_potential", "location": f"{axis}_nodes",
                                               "shape": [s, n]},
                 "magnetic_flux_density": {"quantity": "magnetic_flux_density", "location": f"{axis}_triangles",
                                           "shape": [s, m, 2], "components": ["x", "y"]},
                 "torque": {"quantity": "torque", "location": axis, "shape": [s]},
                 "flux_linkage": {"quantity": "flux_linkage", "location": f"{axis}_windings", "shape": [s, w]},
                 "magnetic_energy": {"quantity": "magnetic_energy", "location": axis, "shape": [s]}}
        if self.transient:
            specs["time"] = {"quantity": "time", "location": "times", "shape": [s]}
            for name in self.winding_series:
                specs[name] = {"quantity": name, "location": "times_windings", "shape": [s, w]}
            specs["joule_power"] = {"quantity": "joule_power", "location": "times", "shape": [s]}
        else:
            specs["magnetic_coenergy"] = {"quantity": "magnetic_coenergy", "location": "angles", "shape": [s]}
        return specs

    def _not_compared(self) -> str:
        """What is said of a mesh too large for ``W-TORQUE-MESH``."""
        if not torque_resolution.too_large((self.rotor, self.stator)):
            return ""
        return f" Not compared with quadratic elements: the mesh has more than {torque_resolution.MOST_NODES:,} nodes."

    def result_lines(self) -> list:
        steps = (f"{len(self.rotor_angle) - 1} steps of {float(self.time[1] - self.time[0]):.8g} s "
                 f"({self.solver_arguments['time_integration']})" if self.transient
                 else f"{len(self.rotor_angle)} rotor angles")
        lines = [f"mesh: rotor {len(self.rotor.nodes)} nodes, {len(self.rotor.triangles)} triangles; stator "
                 f"{len(self.stator.nodes)} nodes, {len(self.stator.triangles)} triangles (P1); {steps}",
                 f"torque {float(self.torque[-1]):.8g} N m at the end, largest |T| "
                 f"{float(np.abs(self.torque).max()):.8g} N m (Arkkio; see the summary's torque note){self._not_compared()}"]
        lam = self._series("flux_linkage")
        for j, name in enumerate(self.windings):
            lines.append(f"{name}: flux linkage {float(lam[-1, j]):.8g} Wb at the end, largest "
                         f"{float(np.abs(lam[:, j]).max()):.8g} Wb")
        return lines

    def summary(self) -> dict:
        vo = results_common.value_object
        doc = self.doc
        name, p, _path = common.entry(doc)
        lam = self._series("flux_linkage")
        windings = {}
        for j, w in enumerate(self.windings):
            row = {"sides": sorted((p.get("windings") or {})[w]["sides"]),
                   "flux_linkage_at_end": vo(float(lam[-1, j]), "flux_linkage"),
                   "largest_flux_linkage": vo(float(np.abs(lam[:, j]).max()), "flux_linkage")}
            if self.transient:
                for key in self.winding_series:
                    series = self._series(key)[:, j]
                    row[f"{key}_at_end"] = vo(float(series[-1]), key)
                    row[f"largest_{key}"] = vo(float(np.abs(series).max()), key)
            windings[w] = row
        torque = self.torque
        odd = odd_runs(doc)
        out = {"name": doc.si["name"], "physics_name": name, "physics_type": self.physics_type,
               **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                         timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
               **results_common.field_maps(self.field_specs()),
               "coordinate_system": "cartesian", "frames": "rotor nodes and fields in the rotor's own frame",
               "angular_divisions": int(_machine(doc)["angular_divisions"]),
               "axial_length": vo(float(_machine(doc)["axial_length"]), "length"),
               "region_names": self.region_names,
               "regions": {r: {"material": m, "side": region_sides(doc)[r]} for r, m in region_materials(doc).items()},
               "mesh": {"rotor_nodes": int(len(self.rotor.nodes)), "rotor_triangles": int(len(self.rotor.triangles)),
                        "nodes": int(len(self.node_coordinates)), "triangles": int(len(self.triangles)),
                        "cell_diagonals": cell_diagonals(doc),
                        **({"odd_sector_layers": [f"{side}.layers[{i}]" for side, i, _ in odd]} if odd else {})},
               "windings": windings,
               "torque_at_end": vo(float(torque[-1]), "torque"),
               "largest_torque": vo(float(np.abs(torque).max()), "torque"),
               "torque_note": TORQUE_NOTES["odd" if odd else cell_diagonals(doc)] + self._not_compared(),
               "magnetic_energy_at_end": vo(float(np.asarray(self.solved.magnetic_energy)[-1]), "magnetic_energy"),
               "save_fields": doc.si["results"]["save_fields"]}
        if self.transient:
            out["time_integration"] = self.solver_arguments["time_integration"]
            out["steps"] = len(self.rotor_angle) - 1
            loss = np.asarray(self.solved.joule_power, dtype=float)
            out["joule_power_at_end"] = vo(float(loss[-1]), "joule_power")
            out["largest_joule_power"] = vo(float(loss.max()), "joule_power")
        else:
            out["angles"] = len(self.rotor_angle)
        if em_circuit.BLOCK in p:
            out["circuit"] = em_circuit.summary(self.solved, self.solver_arguments["circuit"].ground, vo)
        results_common.dumps_summary(out)
        return out

    def save(self, outdir) -> Path:
        """Write a result without overwriting or mixing earlier result files."""
        outdir = Path(outdir)
        reserved = ("summary.json", "model.json", "log.txt", "fields.npz")
        existing = [n for n in reserved if (outdir / n).exists() or (outdir / n).is_symlink()]
        if existing:
            raise FileExistsError(f"the machine output already contains result paths: {', '.join(existing)}; choose "
                                  "a fresh output directory")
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


class CircuitRotatingMachine2DRunResult(RotatingMachine2DRunResult):
    """An em.rotating_machine2d result with a circuit: ``solved`` is galerkin's ``CircuitRotatingMachineResult``;
    ``circuit_columns`` names the columns of the circuit's arrays. A winding has no resistance of its own, so its
    ``electric_potential`` is its induced voltage."""
    winding_series = ("current", "electric_potential")

    @property
    def field_layout(self) -> str:
        return CIRCUIT_LAYOUT

    @property
    def circuit_columns(self) -> dict:
        return em_circuit.columns(self.solved)

    def arrays(self) -> dict:
        return {**super().arrays(), **em_circuit.arrays(self.solved, te._stack)}

    def field_specs(self) -> dict:
        return {**super().field_specs(), **em_circuit.field_specs(self.solved)}


def summary_text(doc) -> str:
    doc.validate()
    name, p, path = common.entry(doc)
    m = _machine(doc)
    regions = region_materials(doc)
    head = (f"{doc.si['name']} (openphysics 0.3)\n"
            f"  physics {name}: {p['type']}, a 2D machine with a turning rotor (planar A_z over "
            f"{float(m['axial_length']):g} m), P1\n"
            f"  {int(m['angular_divisions'])} divisions around the sliding circle, "
            f"{cell_diagonals(doc).replace('_', ' ')} cell diagonals; {len(regions)} regions; "
            f"windings {', '.join(p.get('windings') or {}) or 'none'}; magnets "
            f"{', '.join(p.get('permanent_magnets') or {}) or 'none'}\n")
    if p["type"] == TYPE:
        t = doc.si["study"]["time"]
        head += (f"  {len(t) - 1} steps from {t[0]:g} s to {t[-1]:g} s at {float(p['rotor_speed']):g} rad/s "
                 f"({p.get('time_integration', 'bdf2')})\n")
        if em_circuit.BLOCK in p:
            elements = p[em_circuit.BLOCK]["elements"].items()
            head += "  circuit " + ", ".join(f"{n} ({e['element']})" for n, e in elements) + "\n"
    else:
        head += f"  {len(p['rotor_angles'])} rotor angles\n"
    return head + "  output: A (Wb/m), B (T) per instant or angle; torque, flux linkages, voltages, loss, energy"


#: the kind this module registers; the built-in provider openphysics-fem reads it here
KIND = register(PhysicsKind(
    name=KIND_NAME, types=frozenset(TYPES), precedence=60,
    validate=validate, run=run, summary=summary_text, fresh_output=True,
    result_types=(RotatingMachine2DRunResult, CircuitRotatingMachine2DRunResult),
    stage_refusal="{stage} is not a stage of the machine types; use run(document)",
    slots=machine_slots(), forms_03=frozenset({"machine"}), refuse_03=_refuse_03))
