# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD stage 7d corpus (cad_transfer_cases.json): each case, one ``test_case[<ID>]``, run
through Studio's study runs as contract version 15 states (docs/packages/simcase/cad_document_v15.md), and
judged against the corpus's closed forms and independent references only: P1 evaluation by scikit-fem, exact
tetrahedron intersections by scipy, the section 9.4 limit computed here from the two meshes' PLCs.

These tests are written before the implementation and fail until it exists; none is skipped or marked as an
expected failure. scikit-fem and scipy are imported only inside the functions that use them.

A case's document is a version 15 part document. The record is read where contract version 15 section 10
puts each value. ``Record`` is the one place that reads it, and the reads section 10 does not settle yet are
its methods ``mesh`` and ``transferred`` (questions G1 and G2 to the contract's authors); they fail with that
question until it is answered.
"""
import base64
import copy
import json
import math
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_transfer_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
PHYSICS = json.loads((HERE / "cad_physics_cases.json").read_text(encoding="utf-8"))
STUDY = "study999"
VERSION = 15
PLATE = "body3/extrude2/sketch1"
SHELL = "body3/revolve2/sketch1"
PARTS = ("electric", "heat", "structure")


class Jobs:
    """The run's job slots; ``claims`` lists every owner."""

    def __init__(self):
        self.claims = []

    def claim_slot(self, owner):
        self.claims.append(owner)
        return True

    def release_slot(self, owner):
        pass


# ---- geometry ----------------------------------------------------------------------------------------------

def _rectangle(x0, y0, width, height):
    """A sketch of a width x height rectangle with its corner a at (x0, y0), its lines bottom, outer, top and
    inner (the quarter_tube fixture's sketch of the structure corpus, at other sizes)."""
    return {"op": "sketch", "id": "sketch1", "plane": "XY",
            "points": [{"id": "a", "xy": [x0 + 0.3, y0 - 0.2]}, {"id": "b", "xy": [x0 + width + 0.4, y0 + 0.3]},
                       {"id": "c", "xy": [x0 + width - 0.2, y0 + height + 0.4]},
                       {"id": "d", "xy": [x0 - 0.3, y0 + height - 0.3]}],
            "lines": [{"id": "bottom", "start": "a", "end": "b"}, {"id": "outer", "start": "b", "end": "c"},
                      {"id": "top", "start": "c", "end": "d"}, {"id": "inner", "start": "d", "end": "a"}],
            "arcs": [], "circles": [],
            "constraints": [{"id": "x0", "kind": "coordinate", "point": "a", "axis": "x", "value": x0},
                            {"id": "y0", "kind": "coordinate", "point": "a", "axis": "y", "value": y0},
                            {"id": "align-bottom", "kind": "horizontal", "line": "bottom"},
                            {"id": "align-outer", "kind": "vertical", "line": "outer"},
                            {"id": "align-top", "kind": "horizontal", "line": "top"},
                            {"id": "align-inner", "kind": "vertical", "line": "inner"},
                            {"id": "thickness", "kind": "length", "line": "bottom", "value": width},
                            {"id": "height", "kind": "length", "line": "outer", "value": height}]}


def _part(commands):
    return {"format": "openphysics-cad", "version": 5, "name": "Acceptance part", "unit": "mm", "next_id": 4,
            "workplanes": [], "commands": commands, "conditions": []}


FIXTURES = {
    # the 20 x 10 x 5 mm plate of EJ1, CJ1 and EL1: x in [0, 20], y in [0, 10], z in [0, 5] mm
    "plate": PHYSICS["fixtures"]["plate"],
    # TR6: a solid cylinder of radius 10 mm along z, z in [0, 20] mm; faces side/rim, start, end
    "cylinder": _part([
        {"op": "sketch", "id": "sketch1", "plane": "XY", "points": [{"id": "centre", "xy": [0.3, -0.2]}],
         "lines": [], "arcs": [], "circles": [{"id": "rim", "center": "centre", "r": 9.5}],
         "constraints": [{"id": "origin", "kind": "origin", "point": "centre"},
                         {"id": "dia", "kind": "diameter", "curve": "rim", "value": 20}]},
        {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new", "depth": 20,
         "flip": False}]),
    # TR3b: the coaxial shell, radii 5 and 10 mm about y, y in [0, 10] mm; faces side/inner (r = 5),
    # side/outer (r = 10), side/bottom (y = 0), side/top (y = 10)
    "shell": _part([_rectangle(5, 0, 5, 10),
                    {"op": "revolve", "id": "revolve2", "sketch": "sketch1", "body": "body3", "operation": "new",
                     "axis": "y", "angle": 360, "flip": False}]),
}


def part_geometry(fixture):
    """A fixture (a version 5 part document) as current geometry: the reader's own upgrade."""
    from simcase.studio import cad_heat
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(FIXTURES[fixture]))
    assert refusal is None, refusal
    return {k: doc[k] for k in ("name", "unit", "next_id", "workplanes", "commands")}


# ---- the document ------------------------------------------------------------------------------------------

def study(sid, kind, *, mesh=None, electric_mesh=None, coupling=None, **keys):
    """A study in the key order of contract version 15 section 5: its own keys, then ``mesh``, ``electric_mesh``,
    then ``coupling``; an empty or absent mesh is not written."""
    out = {"id": sid, "name": sid, "kind": kind, **keys}
    if mesh:
        out["mesh"] = dict(mesh)
    if electric_mesh:
        out["electric_mesh"] = dict(electric_mesh)
    if coupling:
        out["coupling"] = dict(coupling)
    return out


def document(fixture, material, conditions, studies, heat_source_density=None, version=VERSION):
    """A version 15 part document: one body (body3) of one material, the conditions given as
    (kind, faces, values), the studies given (the last is the run's)."""
    g = part_geometry(fixture)
    body = {"body": "body3", "material": "mat91"}
    if heat_source_density is not None:
        body["heat_source_density"] = heat_source_density
    return {"format": "openphysics-cad", "version": version, "name": g["name"], "unit": g["unit"],
            "next_id": g["next_id"], "files": [], "workplanes": g["workplanes"], "commands": g["commands"],
            "materials": [dict(id="mat91", name="Material mat91", **copy.deepcopy(material))],
            "bodies": [body], "interfaces": [],
            "conditions": [dict(id=f"bc9{i + 1}", kind=kind, **values, faces=list(faces), unresolved=[])
                           for i, (kind, faces, values) in enumerate(conditions)],
            "studies": copy.deepcopy(studies)}


def steady_heat_part(sid, mesh, faces_held):
    """The steady heat study a ``thermo_structural`` study's ``heat`` names (TR1, TR2, TR6).

    Contract version 15 section 5 gives the heat part of a ``thermo_structural`` study the mesh of the study its
    ``heat`` names, and ``heat`` names only a ``transient_heat`` or ``joule`` study (version 11 section 5). Until
    the contract says how a steady heat part takes its own mesh (question G6), it is a ``joule`` study whose
    potential conditions hold every terminal face at 0 V, so that the Joule heat is identically 0 and the heat
    solve is the steady one; ``faces_held`` are those faces."""
    return study(sid, "joule", mesh=mesh), [("potential", faces_held, {"volts": 0.0})]


def run(doc, h_mm, curve_tolerance_mm=None):
    """Studio's study run of the document's last study."""
    from simcase.studio import cad_study
    return cad_study.run(doc, doc["studies"][-1]["id"], h_mm, curve_tolerance_mm, jobs=Jobs())


def accepted(doc, h_mm, curve_tolerance_mm=None):
    reply = run(doc, h_mm, curve_tolerance_mm)
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    return Record(reply["record"], doc)


# ---- the record --------------------------------------------------------------------------------------------

def arr(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


class Mesh:
    """One mesh of a record: nodes (mm), tetrahedra, their region (body) index and the region names."""

    def __init__(self, nodes_mm, tets, regions, names, key):
        self.nodes, self.tets, self.regions, self.names, self.key = nodes_mm, tets, regions, names, key

    def volumes(self):
        p = self.nodes[self.tets]
        return np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0],
                                np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6.0


class Record:
    """A version 15 record and the document it was run from, read as contract version 15 section 10 places
    each value."""

    def __init__(self, record, doc):
        self.record, self.doc = record, doc
        self.kind = doc["studies"][-1]["kind"]
        v = record["values"]
        self.heat = v.get("heat") if self.kind in ("joule", "thermo_structural") else v
        self.electric = v.get("electric") if self.kind in ("joule", "thermo_structural") else None
        self.structure = v.get("structure") if self.kind == "thermo_structural" else None
        self.coupling = v.get("coupling")
        self.meshes = record.get("meshes")
        self.transfers = record.get("transfers")

    def transfer(self, field):
        """The one ``transfers`` entry of ``field``."""
        (entry,) = [t for t in self.transfers if t["field"] == field]
        return entry

    def mesh_key(self, part):
        """The mesh key of the mesh that holds ``part`` (section 10: ``meshes[*].parts``)."""
        (key,) = [m["mesh_key"] for m in self.meshes if part in m["parts"]]
        return key

    def mesh(self, part):
        """The nodes, tetrahedra and regions of the mesh that holds ``part``."""
        raise AssertionError("G1: contract version 15 section 10 does not yet say where a record keeps the "
                             f"nodes and tetrahedra of each mesh (asked for the {part} mesh)")

    def transferred(self, field):
        """The transferred map on the target mesh: nodal for ``temperature``, per target tetrahedron (raw,
        before the rescale) for a density."""
        raise AssertionError("G2: contract version 15 section 10 does not yet say where a record keeps the "
                             f"transferred {field} on the target mesh")

    def nodal(self, part, key):
        """A nodal map (``temperature_k``, ``potential_v``, ``displacement_m``) of ``part`` on its own mesh, at
        the last time."""
        raise AssertionError("G1: contract version 15 section 10 does not yet say where a record keeps each "
                             f"mesh's maps (asked for {key} of the {part} mesh)")


# ---- section 10 and section 9.4 ----------------------------------------------------------------------------

INTERPOLATION_KEYS = {"from", "to", "field", "method", "source_mesh_key", "target_mesh_key", "nodes_outside",
                      "max_outside_mm"}
# section 9.1: the fields that move, in the order of its table (and of section 10's transfers)
TRANSFER_ORDER = [("heat", "structure", "temperature"), ("structure", "heat", "thermoelastic_w_m3"),
                  ("electric", "heat", "joule_w_m3"), ("heat", "electric", "temperature")]
CONSERVATIVE_KEYS = INTERPOLATION_KEYS | {"total_source", "total_raw", "total_target", "relative_error_raw",
                                          "relative_error", "bodies"}


def check_shape(rec, repeated=False):
    """Section 10 on any record with several meshes: ``meshes`` in the order of the parts, the top-level mesh
    key that of the study's own part, and each ``transfers`` entry's keys, mesh keys and totals consistent."""
    meshes = rec.meshes
    assert meshes and len(meshes) >= 2, meshes
    order = [min(PARTS.index(p) for p in m["parts"]) for m in meshes]
    assert order == sorted(order), [m["parts"] for m in meshes]
    for m in meshes:
        assert set(m) == {"parts", "mesh_key", "settings", "nodes", "tetrahedra"}, sorted(m)
    own = "structure" if rec.kind == "thermo_structural" else "heat"
    assert rec.record["mesh_key"] == rec.mesh_key(own), (rec.record["mesh_key"], own)
    assert rec.transfers, "a run with several meshes writes transfers"
    rank = [TRANSFER_ORDER.index((t["from"], t["to"], t["field"])) for t in rec.transfers]
    assert rank == sorted(set(rank)), [(t["from"], t["to"], t["field"]) for t in rec.transfers]
    for t in rec.transfers:
        keys = CONSERVATIVE_KEYS if t["method"] == "conservative" else INTERPOLATION_KEYS
        keys = keys | ({"transfers_made"} if repeated else set())
        assert set(t) == keys, (t["field"], sorted(set(t) ^ keys))
        assert t["method"] == ("interpolation" if t["field"] == "temperature" else "conservative"), t
        assert t["source_mesh_key"] == rec.mesh_key(t["from"]) and t["target_mesh_key"] == rec.mesh_key(t["to"])
        assert t["source_mesh_key"] != t["target_mesh_key"], t
        assert t["nodes_outside"] >= 0 and t["max_outside_mm"] >= 0
        assert (t["nodes_outside"] == 0) == (t["max_outside_mm"] == 0), t
        if t["method"] == "conservative":
            s, raw, tgt = t["total_source"], t["total_raw"], t["total_target"]
            assert abs(t["relative_error_raw"] - (raw - s) / s) <= 1e-12 * max(1.0, abs(t["relative_error_raw"]))
            assert abs(t["relative_error"] - (tgt - s) / s) <= 1e-15 + 1e-12 * abs(t["relative_error"])
            for key in ("total_source", "total_raw", "total_target"):
                parts = sum(b[key] for b in t["bodies"].values())
                assert abs(parts - t[key]) <= 1e-12 * abs(t[key]), (key, parts, t[key])
            for b in t["bodies"].values():
                assert abs(b["total_target"] - b["total_source"]) <= 1e-12 * abs(b["total_source"]), b


def plc_deviation_mm(doc, h_mm, curve_tolerance_mm, body):
    """The largest ``deviation_mm`` of ``body``'s curved faces in the PLC of a mesh with these settings (version
    9 section 7), 0 without curved faces: the worker's --plc replay, as the mesh route makes it."""
    from simcase.studio import cad_mesh
    settings, refusal = cad_mesh.run_settings(h_mm, curve_tolerance_mm)
    assert refusal is None, refusal
    solid = cad_mesh._replay_plc(doc, settings)
    assert solid["ok"], solid
    devs = [float(c["deviation_mm"]) for c in solid["plc"].get("curved", [])
            if body in cad_mesh.tag_bodies(c["tag"])]
    return max(devs, default=0.0)


def outside_limit_mm(dev_source_mm, dev_target_mm, diagonal_mm):
    """Section 9.4: dev_source + dev_target + max(1e-6 d, 1e-6 mm)."""
    return dev_source_mm + dev_target_mm + max(1e-6 * diagonal_mm, 1e-6)


def order(errors, sizes):
    """The observed order of the finest pair: log(e1 / e2) / log(h1 / h2)."""
    return math.log(errors[-2] / errors[-1]) / math.log(sizes[-2] / sizes[-1])


def decreasing(values):
    return all(a > b for a, b in pairwise(values))


# ---- cases -------------------------------------------------------------------------------------------------

RUNNERS = {}


def case(cid):
    def register(f):
        RUNNERS[cid] = f
        return f
    return register


# The plate's material (TR1, TR2): conductivity, the elastic constants of EL1, and an electrical conductivity
# only because the steady heat part is a joule study at 0 V (steady_heat_part, question G6).
PLATE_MATERIAL = {"thermal_conductivity": 10.0, "electrical_conductivity": 1e5, "young_modulus": 2e11,
                  "poisson_ratio": 0.3, "thermal_expansion": 1.2e-5}
LEFT, RIGHT = f"{PLATE}/side/left", f"{PLATE}/side/right"
EL1_SUPPORTS = [("symmetry", [f"{PLATE}/side/left"], {}), ("symmetry", [f"{PLATE}/side/bottom"], {}),
                ("symmetry", [f"{PLATE}/start"], {})]


def plate_thermo_structural(heat_h_mm, structure_h_mm, held, heat_source_density=None):
    """TR1 and TR2: the plate, the faces of ``held`` ({face: kelvin}) held, the others insulated; a
    thermo_structural study (reference 300 K, EL1's symmetry planes) over a steady heat part on its own mesh."""
    heat, potential = steady_heat_part("heat1", {"h_mm": heat_h_mm}, [LEFT, RIGHT])
    conditions = [("fixed_temperature", [f], {"kelvin": k}) for f, k in held.items()] + EL1_SUPPORTS + potential
    thermo = study(STUDY, "thermo_structural", reference_kelvin=300.0, heat="heat1",
                   mesh={"h_mm": structure_h_mm})
    return document("plate", PLATE_MATERIAL, conditions, [heat, thermo], heat_source_density)


def tr1_document():
    s = CASES["TR1"]["setup"]
    return plate_thermo_structural(s["heat"]["mesh"]["h_mm"], s["structure"]["mesh"]["h_mm"],
                                   {LEFT: 400.0, RIGHT: 300.0})


@case("TR1")
def tr1():
    """A linear temperature T = 400 - 5 x/mm K moves from the heat mesh (h 2) to the structural mesh (h 1.3):
    P1 reproduces it, so every transferred nodal value equals it to 1e-12 of 400 K (section 9.2)."""
    expect = CASES["TR1"]["expect"]
    rec = accepted(tr1_document(), 2)
    check_shape(rec)
    want = expect["transfers"]
    got = [{k: t[k] for k in want[0]} for t in rec.transfers]
    print(f"TR1 transfers: {got}")
    assert got == want, got
    nodes = rec.mesh("structure").nodes
    err = float(np.max(np.abs(rec.transferred("temperature") - (400.0 - 5.0 * nodes[:, 0]))))
    bound = expect["transferred_vs_closed_form"]["max"] * 400.0
    print(f"TR1: {len(nodes)} structural nodes, largest error {err:.3e} K (bound {bound:.1e} K)")
    assert err <= bound, (err, bound)


tr1.documents = lambda: [tr1_document()]


def p1_at(nodes_mm, tets, values, points_mm):
    """scikit-fem's P1 evaluation of a nodal field of a tetrahedral mesh at points (the independent reference
    of TR2; scikit-fem 12.0.2, BSD-3-Clause)."""
    import skfem
    mesh = skfem.MeshTet(np.ascontiguousarray(nodes_mm.T), np.ascontiguousarray(tets.T))
    basis = skfem.Basis(mesh, skfem.ElementTetP1())
    return basis.probes(np.ascontiguousarray(points_mm.T)) @ values


def tr2_document(level):
    s = CASES["TR2"]["setup"]
    return plate_thermo_structural(level["heat_h_mm"], level["structure_h_mm"], {LEFT: 300.0, RIGHT: 300.0},
                                   s["heat_source_density_w_m3"])


@case("TR2")
def tr2():
    """A quadratic temperature (a uniform source q between two faces held at 300 K) moves to a finer mesh: the
    nodal maximum error against T = 300 + q x (L - x) / (2 k) decreasing, of order at least 1.5 between the two
    finest levels (section 9.2); at each level the transferred values equal scikit-fem's P1 evaluation of the
    source field at the target nodes to 1e-12 of the source field's largest absolute value."""
    c = CASES["TR2"]
    q, k, L = c["setup"]["heat_source_density_w_m3"], c["setup"]["material"]["thermal_conductivity"], 0.02
    expect, errors, sizes = c["expect"], [], []
    for level in c["setup"]["levels"]:
        rec = accepted(tr2_document(level), level["heat_h_mm"])
        check_shape(rec)
        source, target = rec.mesh("heat"), rec.mesh("structure")
        t_source = rec.nodal("heat", "temperature_k")
        got = rec.transferred("temperature")
        x = target.nodes[:, 0] * 1e-3
        errors.append(float(np.max(np.abs(got - (300.0 + q * x * (L - x) / (2.0 * k))))))
        sizes.append(level["heat_h_mm"])
        ref = p1_at(source.nodes, source.tets, t_source, target.nodes)
        diff = float(np.max(np.abs(got - ref)))
        bound = expect["transferred_vs_scikit_fem"]["max"] * float(np.max(np.abs(t_source)))
        print(f"TR2 heat h {level['heat_h_mm']} structure h {level['structure_h_mm']}: error {errors[-1]:.4e} K, "
              f"against scikit-fem {diff:.3e} K (bound {bound:.1e} K)")
        assert diff <= bound, (diff, bound)
    o = order(errors, sizes)
    e = expect["nodal_max_error_vs_closed_form"]
    print(f"TR2 errors {errors}, order of the finest pair {o:.3f} (at least {e['order_finest_pair_min']})")
    assert decreasing(errors), errors
    assert o >= e["order_finest_pair_min"], o


tr2.documents = lambda: [tr2_document(lv) for lv in CASES["TR2"]["setup"]["levels"]]


def joule_density_per_tet(mesh, potential_v, sigma):
    """sigma |grad phi|^2 on each tetrahedron of a P1 potential (W/m^3, the mesh in mm)."""
    p = mesh.nodes[mesh.tets] * 1e-3
    edges = p[:, 1:] - p[:, :1]
    dphi = potential_v[mesh.tets[:, 1:]] - potential_v[mesh.tets[:, :1]]
    grad = np.linalg.solve(edges, dphi[..., None])[..., 0]
    return sigma * np.einsum("ij,ij->i", grad, grad)


def tr3a_document():
    s = CASES["TR3a"]["setup"]
    conditions = [("potential", [LEFT], {"volts": 0.1}), ("potential", [RIGHT], {"volts": 0.0}),
                  ("fixed_temperature", [LEFT, RIGHT], {"kelvin": 300.0})]
    joule = study(STUDY, "joule", mesh=s["mesh"], electric_mesh=s["electric_mesh"])
    return document("plate", s["material"], conditions, [joule])


@case("TR3a")
def tr3a():
    """EJ1's bar: the Joule density is uniform, so the projection is exact before the rescale (J = 0, section
    9.3): |relative_error_raw| at most 1e-12, every target tetrahedron's raw density within 1e-12 of
    sigma (V / L)^2, the rescaled total equal to the source total to 1e-12 and to I^2 R to 1e-9."""
    expect = CASES["TR3a"]["expect"]
    rec = accepted(tr3a_document(), CASES["TR3a"]["setup"]["mesh"]["h_mm"])
    check_shape(rec)
    want = expect["transfers"]
    assert [{k: t[k] for k in want[0]} for t in rec.transfers] == want, rec.transfers
    t = rec.transfer("joule_w_m3")
    raw = expect["raw_density"]
    density = rec.transferred("joule_w_m3")
    dens_err = float(np.max(np.abs(density / raw["sigma_V_over_L_squared_w_m3"] - 1.0)))
    total_err = abs(t["total_target"] / t["total_source"] - 1.0)
    p_err = abs(t["total_target"] / expect["closed_form"]["P_w"] - 1.0)
    print(f"TR3a: relative_error_raw {t['relative_error_raw']:.3e}, densities within {dens_err:.3e}, rescaled "
          f"total against the source {total_err:.3e} and against I^2 R {p_err:.3e}")
    assert abs(t["relative_error_raw"]) <= raw["abs_relative_error_raw_max"], t
    assert dens_err <= raw["each_target_tetrahedron_vs_sigma_V_over_L_squared_rel"], dens_err
    assert total_err <= expect["rescaled_total_vs_source_total_rel"], total_err
    assert p_err <= expect["rescaled_total_vs_I2R_rel"], p_err


tr3a.documents = lambda: [tr3a_document()]


@pytest.mark.parametrize("cid", sorted(CASES))
def test_case(cid):
    RUNNERS[cid]()
