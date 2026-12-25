# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The runner of the CAD stage 7d corpus (cad_transfer_cases.json): each case, one ``test_case[<ID>]``, run
through Studio's study runs as contract version 15 states (docs/packages/simcase/cad_document_v15.md), and
judged against the corpus's closed forms and independent references only: P1 evaluation by scikit-fem, exact
tetrahedron intersections by scipy, the section 9.4 limit computed here from the two meshes' PLCs.

These cases were registered before the implementation and failed until it existed, with no skip and no expected
failure. The implementation has landed, so ``test_case`` now uses the guard of the other CAD runners: without
the CAD worker and the compiled mesher (the ``native`` fixture) it is skipped,
and a skip is not a pass. The expectations are unchanged, and the tests that need no implementation
(test_runners_cover_the_corpus, test_independent_integrations, test_sphere_depth_bound) still run without them.
scikit-fem and scipy are imported only inside the functions that use them.

A case's document is a version 15 part document. The record is read where contract version 15 section 10
puts each value (as amended at 5321b767d). ``Record`` is the one place that reads it, through
its methods: the study's own mesh in the top-level ``field``, every other mesh in its ``meshes`` entry, the
transferred maps on the target mesh.
"""
import base64
import contextlib
import copy
import json
import math
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest
import cad_worker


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

def study(sid, kind, *, mesh=None, electric_mesh=None, heat_mesh=None, coupling=None, **keys):
    """A study in the key order of contract version 15 section 5: its own keys, then ``mesh``, then
    ``electric_mesh`` or ``heat_mesh``, then ``coupling``; an empty or absent mesh is not written."""
    out = {"id": sid, "name": sid, "kind": kind, **keys}
    if mesh:
        out["mesh"] = dict(mesh)
    if electric_mesh:
        out["electric_mesh"] = dict(electric_mesh)
    if heat_mesh:
        out["heat_mesh"] = dict(heat_mesh)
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


def steady_heat_part(heat_mesh):
    """The keys that give a ``thermo_structural`` study's own steady heat its own mesh (TR1, TR2, TR6): such a
    study has no ``heat`` and takes ``heat_mesh`` (contract version 15 section 5)."""
    return {"heat_mesh": dict(heat_mesh)}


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

    def _field(self, part):
        """The ``field`` block of ``part``'s mesh: the top-level one for the study's own mesh, else the one its
        ``meshes`` entry adds (section 10, where each mesh lives)."""
        key = self.mesh_key(part)
        if key == self.record["mesh_key"]:
            return self.record["field"]
        (entry,) = [m for m in self.meshes if m["mesh_key"] == key]
        return entry["field"]

    def mesh(self, part):
        """The nodes (mm), tetrahedra and regions of the mesh that holds ``part``."""
        f = self._field(part)
        return Mesh(arr(f["nodes_m"], "<f8", 3) * 1e3, arr(f["tetrahedra"], "<u4", 4).astype(np.int64),
                    arr(f["regions"], "<u4").astype(np.int64), f["region_names"], self.mesh_key(part))

    def map(self, part, key, width=None):
        """A map of ``part``'s mesh at the last time kept (a list holds one per saved time)."""
        raw = self._field(part)[key]
        return arr(raw[-1] if isinstance(raw, list) else raw, "<f8", width)

    def nodal(self, part, key):
        """A nodal map (``temperature_k``, ``potential_v``, ``displacement_m``) of ``part`` on its own mesh, at
        the last time."""
        return self.map(part, key, 3 if key == "displacement_m" else None)

    def faces(self, part, face):
        """The boundary triangles of a face on ``part``'s mesh."""
        return arr(self._field(part)["boundary_faces"][face], "<u4", 3).astype(np.int64)

    def transferred(self, field):
        """The transferred map on the target mesh (section 10, the transferred values), of the last transfer:
        for ``temperature`` the nodal ``temperature_k`` of the target mesh; for a density the raw density per
        target tetrahedron, the kept rescaled one times total_raw / total_source of its body."""
        t = self.transfer(field)
        if field == "temperature":
            return self.nodal(t["to"], "temperature_k")
        mesh, rescaled = self.mesh(t["to"]), self.map(t["to"], field)
        assert len(rescaled) == len(mesh.tets), (len(rescaled), len(mesh.tets))
        factor = np.array([t["bodies"][b]["total_raw"] / t["bodies"][b]["total_source"] for b in mesh.names])
        return rescaled * factor[mesh.regions]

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
    own = "structure" if rec.kind == "thermo_structural" else "heat"
    assert rec.record["mesh_key"] == rec.mesh_key(own), (rec.record["mesh_key"], own)
    for m in meshes:
        extra = [] if m["mesh_key"] == rec.record["mesh_key"] else ["field", "surface"]
        assert list(m) == ["parts", "mesh_key", "settings", "nodes", "tetrahedra", *extra], list(m)
        mesh = rec.mesh(m["parts"][0])
        assert (len(mesh.nodes), len(mesh.tets)) == (m["nodes"], m["tetrahedra"]), m["mesh_key"]
    assert rec.transfers, "a run with several meshes writes transfers"
    rank = [TRANSFER_ORDER.index((t["from"], t["to"], t["field"])) for t in rec.transfers]
    assert rank == sorted(set(rank)), [(t["from"], t["to"], t["field"]) for t in rec.transfers]
    for t in rec.transfers:
        keys = CONSERVATIVE_KEYS if t["method"] == "conservative" else INTERPOLATION_KEYS
        if repeated:
            keys = keys | {"transfers_made", "largest_outside_mm"}
            if t["method"] == "conservative":
                keys = keys | {"largest_relative_error_raw", "largest_relative_error"}
                assert t["largest_relative_error_raw"] >= abs(t["relative_error_raw"]), t
                assert t["largest_relative_error"] >= abs(t["relative_error"]), t
            assert t["transfers_made"] >= 1 and t["largest_outside_mm"] >= t["max_outside_mm"], t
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


def plc_of(doc, h_mm, curve_tolerance_mm):
    """The PLC of a mesh with these settings (version 9 section 7): the worker's --plc replay, as the mesh route
    makes it."""
    from simcase.studio import cad_mesh
    settings, refusal = cad_mesh.run_settings(h_mm, curve_tolerance_mm)
    assert refusal is None, refusal
    solid = cad_mesh._replay_plc(doc, settings)
    assert solid["ok"], solid
    return solid["plc"]


# section 9.4: the margin on deviation_mm for a torus or a free-form face, and the sphere fit's threshold (mm)
DEPTH_MARGIN = 1.10
SPHERE_FIT_MM = 1e-6


def depth_bounds(plc, body):
    """Section 9.4's bound on how far each of ``body``'s curved faces lies from its faceted boundary in this PLC,
    by the face's surface: ``deviation_mm`` for a plane, cylinder or cone; for a sphere, exact from a least
    squares fit of its PLC vertices, the largest over its triangles of R - dist(c, T) plus the fit's residual
    (when the fit fails, the torus rule); ``deviation_mm`` times 1.10 for a torus or a free-form face. Returns
    {tag: {"surface", "deviation_mm", "bound_mm"}}."""
    from simcase.studio import cad_mesh
    out = {}
    for c in plc.get("curved", []):
        if body not in cad_mesh.tag_bodies(c["tag"]):
            continue
        dev, surface = float(c["deviation_mm"]), c["surface"]
        if surface in ("plane", "cylinder", "cone"):
            bound = dev
        elif surface == "sphere":
            bound = sphere_depth_mm(plc, c["tag"])
            bound = DEPTH_MARGIN * dev if bound is None else bound
        else:
            bound = DEPTH_MARGIN * dev
        out[c["tag"]] = {"surface": surface, "deviation_mm": dev, "bound_mm": bound}
    return out


def sphere_depth_mm(plc, tag):
    """Section 9.4's exact depth of a sphere face's triangles, or None when the fit fails (fewer than four
    vertices off one plane, or a residual above 1e-6 mm)."""
    verts = np.asarray(plc["vertices_mm"], float)
    tris = []
    for facet, t in zip(plc["facets"], plc["tags"]):
        if t == tag:
            for poly in facet:
                tris += [(poly[0], poly[i], poly[i + 1]) for i in range(1, len(poly) - 1)]
    tris = np.asarray(tris, np.int64)
    v = verts[np.unique(tris)]
    a = np.hstack([2.0 * v, np.ones((len(v), 1))])
    if len(v) < 4 or np.linalg.matrix_rank(a) < 4:
        return None
    sol = np.linalg.lstsq(a, np.einsum("ij,ij->i", v, v), rcond=None)[0]
    centre = sol[:3]
    radius = math.sqrt(sol[3] + centre @ centre)
    residual = float(np.max(np.abs(np.linalg.norm(v - centre, axis=1) - radius)))
    if residual > SPHERE_FIT_MM:
        return None
    nearest = min(_point_triangle_distance(centre, verts[t]) for t in tris)
    return radius - nearest + residual


def _point_triangle_distance(p, tri):
    """The distance from p to the nearest point of the triangle: p's foot on its plane when inside, else the
    nearest point of its nearest edge."""
    a, b, c = tri
    n = np.cross(b - a, c - a)
    foot = p - np.dot(p - a, n) / np.dot(n, n) * n
    inside = all(np.dot(np.cross(q - o, foot - o), n) >= 0 for o, q in ((a, b), (b, c), (c, a)))
    if inside:
        return float(np.linalg.norm(p - foot))

    def segment(o, q):
        t = np.clip(np.dot(p - o, q - o) / np.dot(q - o, q - o), 0.0, 1.0)
        return float(np.linalg.norm(p - (o + t * (q - o))))

    return min(segment(a, b), segment(b, c), segment(c, a))


def test_sphere_depth_bound():
    """Without any implementation: section 9.4's sphere bound on an octahedron inscribed in a sphere of radius 5
    centred off the origin is exactly R - R / sqrt(3) (each face's foot is its centroid), at least the depth
    found by sampling the faces densely; a flat face set fails the fit."""
    centre, radius = np.array([1.0, -2.0, 3.0]), 5.0
    unit = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
    faces = [(0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4), (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5)]
    plc = {"vertices_mm": (centre + radius * unit).tolist(), "facets": [[list(f)] for f in faces],
           "tags": ["s"] * len(faces)}
    got = sphere_depth_mm(plc, "s")
    assert abs(got - radius * (1 - 1 / math.sqrt(3))) <= 1e-12, got
    pts = (centre + radius * unit)[np.array(faces)]
    g = np.linspace(0, 1, 41)
    lam = np.array([(x, y, 1 - x - y) for x in g for y in g if x + y <= 1 + 1e-12])
    sampled = float(np.max(radius - np.linalg.norm(np.einsum("qk,tkx->tqx", lam, pts) - centre, axis=2)))
    assert sampled <= got + 1e-12, (sampled, got)
    flat = {"vertices_mm": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], "facets": [[[0, 1, 2]], [[1, 3, 2]]],
            "tags": ["s", "s"]}
    assert sphere_depth_mm(flat, "s") is None


def plc_depth_mm(doc, h_mm, curve_tolerance_mm, body):
    """Section 9.4's depth of ``body`` in the mesh with these settings: the largest bound over its curved faces,
    0 without curved faces."""
    bounds = depth_bounds(plc_of(doc, h_mm, curve_tolerance_mm), body)
    return max((b["bound_mm"] for b in bounds.values()), default=0.0)


def outside_limit_mm(depth_source_mm, depth_target_mm, diagonal_mm):
    """Section 9.4: depth_source + depth_target + max(1e-6 d, 1e-6 mm)."""
    return depth_source_mm + depth_target_mm + max(1e-6 * diagonal_mm, 1e-6)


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


# The plate's material (TR1, TR2): its conductivity and the elastic constants of EL1.
PLATE_MATERIAL = {"thermal_conductivity": 10.0, "young_modulus": 2e11, "poisson_ratio": 0.3,
                  "thermal_expansion": 1.2e-5}
LEFT, RIGHT = f"{PLATE}/side/left", f"{PLATE}/side/right"
EL1_SUPPORTS = [("symmetry", [f"{PLATE}/side/left"], {}), ("symmetry", [f"{PLATE}/side/bottom"], {}),
                ("symmetry", [f"{PLATE}/start"], {})]


def plate_thermo_structural(heat_h_mm, structure_h_mm, held, heat_source_density=None):
    """TR1 and TR2: the plate, the faces of ``held`` ({face: kelvin}) held, the others insulated; a
    thermo_structural study (reference 300 K, EL1's symmetry planes) over a steady heat part on its own mesh."""
    conditions = [("fixed_temperature", [f], {"kelvin": k}) for f, k in held.items()] + EL1_SUPPORTS
    thermo = study(STUDY, "thermo_structural", reference_kelvin=300.0, mesh={"h_mm": structure_h_mm},
                   **steady_heat_part({"h_mm": heat_h_mm}))
    return document("plate", PLATE_MATERIAL, conditions, [thermo], heat_source_density)


def tr1_document():
    s = CASES["TR1"]["setup"]
    return plate_thermo_structural(s["heat"]["heat_mesh"]["h_mm"], s["structure"]["mesh"]["h_mm"],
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
    # in chunks: probes locates each point against every tetrahedron at once (points x tetrahedra x 3 floats)
    chunk = max(1, int(2e7 // max(len(tets), 1)))

    def probe(points):
        try:
            return basis.probes(np.ascontiguousarray(points.T)) @ values
        except ValueError:
            # scikit-fem's batch location refused a chunk whose every point it locates on its own (TR2's finest
            # level, a node on faces shared by several tetrahedra); evaluate that chunk point by point
            return np.array([basis.probes(np.ascontiguousarray(p[:, None])) @ values for p in points]).ravel()

    return np.concatenate([probe(points_mm[a:a + chunk]) for a in range(0, len(points_mm), chunk)])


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
        mesh_independent(c, source, target, got, t_source)
    o = order(errors, sizes)
    e = expect["nodal_max_error_vs_closed_form"]
    print(f"TR2 errors {errors}, order of the finest pair {o:.3f} (at least {e['order_finest_pair_min']})")
    assert decreasing(errors), errors
    assert o >= e["order_finest_pair_min"], o


def locate(source, points_mm):
    """Section 9.2's location of each point in the source mesh: among the tetrahedra whose barycentric
    coordinates of it are all at least -1e-12, the one whose smallest coordinate is largest, then the lowest
    index. Returns the tetrahedron and the barycentric coordinates of each point."""
    from scipy.spatial import cKDTree
    p = source.nodes[source.tets]
    centre = p.mean(axis=1)
    radius = float(np.max(np.linalg.norm(p - centre[:, None], axis=2)))
    tree = cKDTree(centre)
    tets, lams = np.empty(len(points_mm), np.int64), np.empty((len(points_mm), 4))
    for j, x in enumerate(points_mm):
        cand = np.array(sorted(tree.query_ball_point(x, radius * (1 + 1e-9))), np.int64)
        lam = _barycentric(p[cand], np.broadcast_to(x, (len(cand), 1, 3)).copy())[:, 0]
        low = lam.min(axis=1)
        ok = np.flatnonzero(low >= -1e-12)
        assert len(ok), f"target node {j} at {x} mm lies in no source tetrahedron"
        best = ok[np.argmax(low[ok])]          # argmax keeps the first, the lowest index, on ties
        tets[j], lams[j] = cand[best], lam[best]
    return tets, lams


def mesh_independent(c, source, target, got, t_source):
    """TR2's two checks that do not depend on the mesh sequence (contract 0b7adac67), with the source's nodal
    values set to the closed form: by linearity that value is the transferred one minus the P1 combination of
    the source solve's own nodal error, sum lambda_i (T_h - T)(x_i), on the tetrahedron section 9.2 locates the
    node in. (i) Its error equals -(q / 2k) sum lambda_i (x_i - x)^2 to 1e-12 of max |T|; (ii) its largest
    absolute value is at most max over the source tetrahedra of (q / 2k) w^2 / 4, w the extent in x."""
    q, k, L = c["setup"]["heat_source_density_w_m3"], c["setup"]["material"]["thermal_conductivity"], 0.02

    def closed(x_m):
        return 300.0 + q * x_m * (L - x_m) / (2.0 * k)

    tets, lam = locate(source, target.nodes)
    xs = source.nodes[source.tets[tets], 0] * 1e-3            # the located tetrahedra's vertices' x (m)
    x = target.nodes[:, 0] * 1e-3
    solve_error = np.einsum("ni,ni->n", lam, t_source[source.tets[tets]] - closed(xs))
    err = (got - solve_error) - closed(x)
    want = -(q / (2.0 * k)) * np.einsum("ni,ni->n", lam, (xs - x[:, None]) ** 2)
    exact = float(np.max(np.abs(err - want)))
    bound = c["expect"]["mesh_independent"]["per_node_exactness"]["max"] * float(np.max(np.abs(closed(x))))
    w = np.ptp(source.nodes[source.tets, 0], axis=1) * 1e-3
    ceiling = float(np.max(q / (2.0 * k) * w ** 2 / 4.0))
    print(f"TR2 mesh-independent: per-node exactness {exact:.3e} K (bound {bound:.1e} K), largest error "
          f"{float(np.max(np.abs(err))):.4e} K against the P1 ceiling {ceiling:.4e} K")
    assert exact <= bound, (exact, bound)
    assert float(np.max(np.abs(err))) <= ceiling, (float(np.max(np.abs(err))), ceiling)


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


def grundmann_moeller(s):
    """The Grundmann-Moeller rule of degree 2 s + 1 on the unit tetrahedron, as barycentric points and weights
    summing to 1 (exact for polynomials of that degree; independent of the transfer's degree 2 rule)."""
    from itertools import product
    n, d = 3, 2 * s + 1
    points, weights = [], []
    for i in range(s + 1):
        w = (-1) ** i * 2.0 ** (-2 * s) * (d + n - 2 * i) ** d / (math.factorial(i) * math.factorial(d + n - i))
        for beta in product(range(s - i + 1), repeat=n + 1):
            if sum(beta) == s - i:
                points.append([(2 * b + 1) / (d + n - 2 * i) for b in beta])
                weights.append(w)
    weights = np.array(weights)
    return np.array(points), weights / weights.sum()


def l1_to_function(mesh, density, q, s=2):
    """The integral over the mesh of |density - q(x)| (density per tetrahedron, q of points in mm), by the
    Grundmann-Moeller rule of degree 2 s + 1 on each tetrahedron; in W when the density is in W/m^3."""
    bary, w = grundmann_moeller(s)
    p = mesh.nodes[mesh.tets]
    vol = mesh.volumes() * 1e-9
    total = 0.0
    for a in range(0, len(p), 20000):
        pts = np.einsum("qk,tkx->tqx", bary, p[a:a + 20000])
        total += float(np.sum(vol[a:a + 20000] * (np.abs(density[a:a + 20000, None] - q(pts)) @ w)))
    return total


def l1_exact(target, target_density, source, source_density, check_every=101):
    """The integral over the target mesh of |target density - source density|, exactly over the intersections
    of target and source tetrahedra, the source density counted as 0 where a target tetrahedron sticks out of
    the source mesh; in W (densities in W/m^3, meshes in mm).

    Each intersection is the convex polytope whose vertices are the vertices of either tetrahedron inside the
    other and the crossings of either's edges with the other's faces; scipy's ConvexHull (BSD-3-Clause) gives
    its volume. Every ``check_every``-th cut pair is computed again by scipy's HalfspaceIntersection of the
    eight halfspaces, and the two volumes must agree to 1e-9 of the target tetrahedron's volume."""
    from scipy.spatial import ConvexHull, QhullError, cKDTree

    sp, tp = source.nodes[source.tets], target.nodes[target.tets]
    s_centre, t_centre = sp.mean(axis=1), tp.mean(axis=1)
    s_radius = np.max(np.linalg.norm(sp - s_centre[:, None], axis=2), axis=1)
    t_radius = np.max(np.linalg.norm(tp - t_centre[:, None], axis=2), axis=1)
    t_vol = target.volumes()
    near = cKDTree(s_centre).query_ball_point(t_centre, t_radius + s_radius.max())
    pairs = np.array([(t, s) for t, ss in enumerate(near) for s in ss], dtype=np.int64).reshape(-1, 2)
    keep = (np.linalg.norm(s_centre[pairs[:, 1]] - t_centre[pairs[:, 0]], axis=1)
            <= t_radius[pairs[:, 0]] + s_radius[pairs[:, 1]])
    pairs = pairs[keep]
    keep = np.all((sp.min(axis=1)[pairs[:, 1]] < tp.max(axis=1)[pairs[:, 0]])          # boxes that share no volume
                  & (tp.min(axis=1)[pairs[:, 0]] < sp.max(axis=1)[pairs[:, 1]]), axis=1)
    pairs = pairs[keep]
    covered = np.zeros(len(tp))
    total, checked = 0.0, 0
    for a in range(0, len(pairs), 50000):
        t, s = pairs[a:a + 50000, 0], pairs[a:a + 50000, 1]
        points, valid, contained = _intersection_vertices(tp[t], sp[s])
        vol = np.where(contained, t_vol[t], 0.0)
        cut = np.flatnonzero(~contained & (valid.sum(axis=1) >= 4))
        for n, i in enumerate(cut):
            try:
                vol[i] = ConvexHull(points[i][valid[i]]).volume
            except QhullError:                  # flat: no volume
                continue
            if (checked + n) % check_every == 0 and vol[i] > 0:
                other = _halfspace_volume(tp[t[i]], sp[s[i]], points[i][valid[i]].mean(axis=0))
                assert abs(other - vol[i]) <= 1e-9 * t_vol[t[i]], (other, vol[i])
        checked += len(cut)
        np.add.at(covered, t, vol)
        total += float(np.sum(np.abs(target_density[t] - source_density[s]) * vol))
    total += float(np.sum(np.abs(target_density) * np.maximum(t_vol - covered, 0.0)))
    return total * 1e-9


def _barycentric(tets, points):
    """The barycentric coordinates (..., 4) of points (P, K, 3) in tetrahedra (P, 4, 3)."""
    m = np.transpose(tets[:, 1:] - tets[:, :1], (0, 2, 1))
    lam = np.swapaxes(np.linalg.solve(m, np.swapaxes(points - tets[:, :1], 1, 2)), 1, 2)
    return np.concatenate([1.0 - lam.sum(axis=-1, keepdims=True), lam], axis=-1)


EDGES = np.array([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
FACES = np.array([(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)])


def _crossings(a, b):
    """The points where the edges of tetrahedra a (P, 4, 3) cross the planes of the faces of b, (P, 24, 3), and
    whether each lies on its edge."""
    p, q = a[:, EDGES[:, 0]], a[:, EDGES[:, 1]]
    f = b[:, FACES]
    nrm = np.cross(f[:, :, 1] - f[:, :, 0], f[:, :, 2] - f[:, :, 0])
    dp = np.einsum("pfx,pex->pef", nrm, p) - np.einsum("pfx,pfx->pf", nrm, f[:, :, 0])[:, None]
    dq = np.einsum("pfx,pex->pef", nrm, q) - np.einsum("pfx,pfx->pf", nrm, f[:, :, 0])[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        u = dp / (dp - dq)
    ok = np.isfinite(u) & (u >= 0.0) & (u <= 1.0)
    pts = p[:, :, None] + np.where(ok, u, 0.0)[..., None] * (q - p)[:, :, None]
    return pts.reshape(len(a), 24, 3), ok.reshape(len(a), 24)


def _intersection_vertices(t, s, tol=1e-12):
    """The candidate vertices (P, 56, 3) of the intersections of tetrahedra t and s, which of them lie in both,
    and whether t lies wholly in s."""
    in_s = _barycentric(s, t).min(axis=-1) >= -tol
    in_t = _barycentric(t, s).min(axis=-1) >= -tol
    ct, okt = _crossings(t, s)
    cs, oks = _crossings(s, t)
    okt &= _barycentric(s, ct).min(axis=-1) >= -tol
    oks &= _barycentric(t, cs).min(axis=-1) >= -tol
    points = np.concatenate([t, s, ct, cs], axis=1)
    valid = np.concatenate([in_s, in_t, okt, oks], axis=1)
    return points, valid, in_s.all(axis=1)


def _halfspace_volume(t, s, guess):
    """The volume of the intersection of two tetrahedra by scipy's HalfspaceIntersection of their eight
    halfspaces, from the point ``guess`` where that lies inside them all, else from one found by scipy's linprog
    (the Chebyshev centre)."""
    from scipy.optimize import linprog
    from scipy.spatial import ConvexHull, HalfspaceIntersection

    def halfspaces(tet):
        out = []
        for i in range(4):
            a, b, c = np.delete(tet, i, axis=0)
            nrm = np.cross(b - a, c - a)
            if np.dot(nrm, tet[i] - a) > 0:
                nrm = -nrm
            out.append([*nrm, -np.dot(nrm, a)])
        return np.array(out)

    hs = np.vstack([halfspaces(t), halfspaces(s)])
    norm = np.linalg.norm(hs[:, :3], axis=1)
    if np.max((hs[:, :3] @ guess + hs[:, 3]) / norm) < -1e-6 * np.ptp(t, axis=0).max():
        return ConvexHull(HalfspaceIntersection(hs, guess).intersections).volume
    res = linprog([0, 0, 0, -1], A_ub=np.hstack([hs[:, :3], norm[:, None]]), b_ub=-hs[:, 3],
                  bounds=[(None, None)] * 3 + [(0, None)])
    if not res.success or res.x[3] <= 0:
        return 0.0
    return ConvexHull(HalfspaceIntersection(hs, res.x[:3]).intersections).volume


# The coaxial shell's bounding box is 20 x 10 x 20 mm, so its diagonal is 30 mm (section 9.4's d).
SHELL_DIAGONAL_MM = 30.0


def tr3b_document(level):
    s = CASES["TR3b"]["setup"]
    conditions = [("potential", [f"{SHELL}/side/inner"], {"volts": 0.01}),
                  ("potential", [f"{SHELL}/side/outer"], {"volts": 0.0}),
                  # a joule study needs a thermal condition; with sigma constant it does not change the density
                  ("fixed_temperature", [f"{SHELL}/side/outer"], {"kelvin": 300.0})]
    joule = study(STUDY, "joule", mesh={"h_mm": level["heat_h_mm"]},
                  electric_mesh={"h_mm": level["electric_h_mm"]})
    return document("shell", s["material"], conditions, [joule])


def tr3b_level(level):
    """One level: the run, its section 10 checks, the rescaled total, and any node or quadrature point outside
    within the limit (whether there are any is judged by the case, at scheme S's finest level)."""
    expect = CASES["TR3b"]["expect"]
    doc = tr3b_document(level)
    rec = accepted(doc, level["heat_h_mm"])
    check_shape(rec)
    t = rec.transfer("joule_w_m3")
    limit = outside_limit_mm(plc_depth_mm(doc, level["electric_h_mm"], None, "body3"),
                             plc_depth_mm(doc, level["heat_h_mm"], None, "body3"), SHELL_DIAGONAL_MM)
    total_err = abs(t["total_target"] / t["total_source"] - 1.0)
    print(f"TR3b electric h {level['electric_h_mm']} heat h {level['heat_h_mm']}: totals {t['total_source']:.9f} "
          f"/ raw {t['total_raw']:.9f} / {t['total_target']:.9f} W, nodes outside {t['nodes_outside']}, "
          f"max_outside_mm {t['max_outside_mm']:.3e} (limit {limit:.3e})")
    assert total_err <= expect["rescaled_total_vs_source_total_rel"], total_err
    assert t["max_outside_mm"] <= limit, (t["max_outside_mm"], limit)
    return rec, t


def geometry_term(rec, level, source_density):
    """Section 9.3's geometry term of scheme S's raw-total bound (contract 27ecea897): G = sum over the body's
    curved faces f of q_f A_f (d_f,s + d_f,t) / S, q_f the largest source density among the source tetrahedra
    with a vertex on f (read from the record), A_f the face table's area_mm2, d_f the section 9.4 depth bound
    of f in each mesh; S the source total."""
    from simcase.studio import cad_replay
    doc, t = rec.doc, rec.transfer("joule_w_m3")
    source = rec.mesh("electric")
    depth_s = depth_bounds(plc_of(doc, level["electric_h_mm"], None), "body3")
    depth_t = depth_bounds(plc_of(doc, level["heat_h_mm"], None), "body3")
    solid = cad_replay.replay(doc)
    assert solid["ok"], solid
    area = {f["reference"]: f["area_mm2"] for b in solid["bodies"] for f in b["face_table"]}
    g = 0.0
    for tag in depth_s:
        on_face = np.isin(source.tets, np.unique(rec.faces("electric", tag))).any(axis=1)
        q_f = float(source_density[on_face].max())
        g += q_f * area[tag] * 1e-6 * (depth_s[tag]["bound_mm"] + depth_t[tag]["bound_mm"]) * 1e-3
    return g / t["total_source"]


@case("TR3b")
def tr3b():
    """The coaxial shell's Joule density q = sigma (V / ln(b/a))^2 / r^2 in two schemes (section 9.3). Scheme S,
    the electric mesh fixed: the L1 distance between the raw target density and the source density, exactly
    over the intersections, of order at least 0.75 in h_t, and the raw total's error at most L1/S + G. Scheme B, both
    refined: the source total against P of order at least 1.5, and the L1 distance between the raw target
    density and the closed form of order at least 0.75."""
    c = CASES["TR3b"]
    setup, expect = c["setup"], c["expect"]
    sigma, v, a, b = setup["material"]["electrical_conductivity"], 0.01, 5e-3, 10e-3
    p_closed = expect["closed_form"]["P_w"]
    assert abs(2 * math.pi * sigma * 0.01 * v * v / math.log(b / a) / p_closed - 1.0) <= 1e-14

    l1s, raws, bounds, sizes = [], [], [], []
    for level in setup["scheme_S"]:
        rec, t = tr3b_level(level)
        source = rec.mesh("electric")
        src = joule_density_per_tet(source, rec.nodal("electric", "potential_v"), sigma)
        l1s.append(l1_exact(rec.mesh("heat"), rec.transferred("joule_w_m3"), source, src))
        raws.append(abs(t["relative_error_raw"]))
        sizes.append(level["heat_h_mm"])
        g = geometry_term(rec, level, src)
        bounds.append(l1s[-1] / t["total_source"] + g)
        print(f"TR3b S heat h {level['heat_h_mm']}: L1 against the source {l1s[-1]:.6e} W, |relative_error_raw| "
              f"{raws[-1]:.3e} against L1/S + G = {l1s[-1] / t['total_source']:.4e} + {g:.4e}")
    e = expect["scheme_S"]["l1_raw_vs_source"]
    o = order(l1s, sizes)
    print(f"TR3b S: L1 {l1s}, order {o:.3f} (at least {e['order_finest_pair_min']}); raw errors {raws}, "
          f"bounds {bounds}")
    assert decreasing(l1s), l1s
    assert o >= e["order_finest_pair_min"], o
    assert all(r <= bd for r, bd in zip(raws, bounds)), (raws, bounds)
    print(f"TR3b S finest level: nodes outside {t['nodes_outside']}")
    assert t["nodes_outside"] >= expect["outside"]["nodes_outside_min"], t

    def q(points_mm):
        r2 = (points_mm[..., 0] ** 2 + points_mm[..., 2] ** 2) * 1e-6
        return sigma * (v / math.log(b / a)) ** 2 / r2

    p_errs, l1q, sizes = [], [], []
    for level in setup["scheme_B"]:
        rec, t = tr3b_level(level)
        p_errs.append(abs(t["total_source"] - p_closed))
        l1q.append(l1_to_function(rec.mesh("heat"), rec.transferred("joule_w_m3"), q))
        sizes.append(level["electric_h_mm"])
        print(f"TR3b B electric h {level['electric_h_mm']}: |source total - P| {p_errs[-1]:.4e} W, L1 against q "
              f"{l1q[-1]:.6e} W")
    e1, e2 = expect["scheme_B"]["source_total_vs_P"], expect["scheme_B"]["l1_raw_vs_closed_form"]
    o1, o2 = order(p_errs, sizes), order(l1q, sizes)
    print(f"TR3b B: |source total - P| {p_errs}, order {o1:.3f} (at least {e1['order_finest_pair_min']}); L1 "
          f"against q {l1q}, order {o2:.3f} (at least {e2['order_finest_pair_min']})")
    assert decreasing(p_errs) and o1 >= e1["order_finest_pair_min"], (p_errs, o1)
    assert decreasing(l1q) and o2 >= e2["order_finest_pair_min"], (l1q, o2)


tr3b.documents = lambda: [tr3b_document(lv) for k in ("scheme_S", "scheme_B") for lv in CASES["TR3b"]["setup"][k]]


def test_independent_integrations():
    """Without any implementation: the Grundmann-Moeller rule integrates a degree 5 polynomial exactly, and the
    exact intersection integral of two meshes of one tetrahedron with densities 2 and 3 is 1 times its volume."""
    bary, w = grundmann_moeller(2)
    tet = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    pts = bary @ tet
    got = float(w @ (pts[:, 0] ** 2 * pts[:, 1] ** 2 * pts[:, 2])) / 6.0
    assert abs(got - 2 * 2 * 1 / math.factorial(8)) <= 1e-15, got
    split = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.5, 0, 0]])
    target = Mesh(split, np.array([[0, 4, 2, 3], [4, 1, 2, 3]]), np.zeros(2, int), ["b"], "t")
    source = Mesh(tet, np.array([[0, 1, 2, 3]]), np.zeros(1, int), ["b"], "s")
    got = l1_exact(target, np.array([2.0, 2.0]), source, np.array([3.0]), check_every=1) * 1e9
    assert abs(got - 1.0 / 6.0) <= 1e-12, got
    # two unrelated meshes of the unit cube: every cut pair's volume also by HalfspaceIntersection, and the
    # intersections of each target tetrahedron covering it
    from scipy.spatial import Delaunay
    rng = np.random.default_rng(7)
    corners = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)
    meshes = []
    for n in (20, 60):
        p = np.vstack([corners, rng.random((n, 3))])
        m = Mesh(p, Delaunay(p).simplices, None, ["b"], "k")
        meshes.append(Mesh(p, m.tets[m.volumes() > 1e-12], None, ["b"], "k"))
    source, target = meshes
    got = l1_exact(target, np.ones(len(target.tets)), source, np.zeros(len(source.tets)), check_every=1) * 1e9
    assert abs(got - 1.0) <= 1e-12, got


def tr4_document(level):
    """Contract version 15 section 13 (4114061df): the 20 x 10 x 5 mm steel plate at 293.15 K, its top face
    (z = 5 mm, the extrusion's end) held at 393.15 K and the others insulated, 10 steps to 2 s; the structure
    held (fixed) on its x = 0 face, reference 293.15 K, coupled thermo-elastically to that heat study."""
    setup = CASES["TR4"]["setup"]
    conditions = [("fixed_temperature", [f"{PLATE}/end"], {"kelvin": 393.15}), ("fixed", [LEFT], {})]
    heat = study("heat1", "transient_heat", initial_kelvin=setup["heat"]["initial_kelvin"],
                 time=dict(setup["heat"]["time"]), mesh={"h_mm": level["heat_h_mm"]})
    thermo = study(STUDY, "thermo_structural", reference_kelvin=setup["structure"]["reference_kelvin"],
                   heat="heat1", mesh={"h_mm": level["structure_h_mm"]}, coupling={"thermoelastic": True})
    return document("plate", setup["material"], conditions, [heat, thermo])


@case("TR4")
def tr4():
    """The coupled thermo-elastic plate on two meshes refined together (scheme B), judged on stored_j (user
    decision of 2026-12-15, contract be93f481a): its successive differences decreasing and log(D_2 / D_3) / log(r)
    at least 0.75, r the levels' ratio (expected at least 1, section 9.3). The tip displacement x_k (the
    area-weighted mean z displacement of the x = 20 mm face) is recorded at every level, not judged."""
    c = CASES["TR4"]
    assert c["setup"]["levels"][0]["structure_h_mm"] <= 2.5, "precondition: two elements through the 5 mm plate"
    tips, stored = [], []
    for level in c["setup"]["levels"]:
        rec = accepted(tr4_document(level), level["heat_h_mm"])
        check_shape(rec, repeated=True)
        u = rec.nodal("structure", "displacement_m")
        tips.append(face_mean(rec, "structure", RIGHT, u)[2] * 1e3)
        stored.append(sum(np.atleast_1d(b["stored_j"])[-1] for b in rec.heat["bodies"].values()))
        print(f"TR4 heat h {level['heat_h_mm']} structure h {level['structure_h_mm']}: tip {tips[-1]:.9e} mm, "
              f"stored {stored[-1]:.9e} J, transfers {[(t['field'], t['transfers_made']) for t in rec.transfers]}")
    hs = [lv["heat_h_mm"] for lv in c["setup"]["levels"]]
    tip_d = [abs(a - b) for a, b in pairwise(tips)]
    print(f"TR4 tip displacement (recorded, not judged): {tips} mm, differences {tip_d}")
    d = [abs(a - b) for a, b in pairwise(stored)]
    o = math.log(d[1] / d[2]) / math.log(hs[1] / hs[2])     # log(D_2 / D_3) / log(r), r the levels' ratio
    print(f"TR4 stored_j: differences {d}, order {o:.3f} (at least {c['expect']['order_min']})")
    assert decreasing(d), ("stored_j", d)
    assert o >= c["expect"]["order_min"], ("stored_j", o)


def face_mean(rec, part, face, values):
    """The area-weighted mean of a nodal map over a face of ``part``'s mesh."""
    tris = rec.faces(part, face)
    p = rec.mesh(part).nodes[tris]
    a = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    return (values[tris].mean(axis=1) * a[:, None]).sum(axis=0) / a.sum()


tr4.documents = lambda: [tr4_document(lv) for lv in CASES["TR4"]["setup"]["levels"]]


def coupling_runner():
    """The stage 7b runner, whose corpus holds CJ1 and CE7 (cad_coupling_cases.json)."""
    import test_cad_coupling_runner
    return test_cad_coupling_runner


def tr5_run():
    """CJ1's document, its first time level (50 steps to 1000 s), with the electric part at h 0.5 mm and the heat
    part at h 0.7 mm; the 7b runner's model and record, and this runner's record."""
    C = coupling_runner()
    setup = CASES["TR5"]["setup"]
    cj1 = C.CASES["CJ1"]
    model = C.Model(cj1)
    for step in cj1["steps"]:
        if step["op"] in C.EDITS:
            getattr(model, step["op"])(step)
    (step,) = [s for s in cj1["steps"] if s["op"] == "converge_time"]
    n, level = next(C.level_studies(step["study"]))
    keys = {k: v for k, v in level.items() if k != "coupling"}
    two = study(C.STUDY, keys.pop("kind"), mesh=setup["mesh"], electric_mesh=setup["electric_mesh"],
                coupling=level.get("coupling"), **keys)
    two.pop("id"), two.pop("name")
    reply, doc = model.reply(two, step["h_mm"], version=VERSION)
    assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
    return C, model, step, n, C.Record(reply["record"], doc), Record(reply["record"], doc)


@case("TR5")
def tr5():
    """CJ1's coupled Joule bar on two meshes: no CAD_COUPLING; the iterations per interval recorded; the
    rescaled Joule total of every iterate equal to the source total to 1e-12 (the entry's largest_relative_error
    over all transfers, section 10); and CJ1's own per-level checks,
    the temperature within 1e-6 K of backward Euler's recursion included (both transfers exact, J = 0)."""
    C, model, step, n, rec7b, rec = tr5_run()
    check_shape(rec, repeated=True)
    print(f"TR5: {n} steps, iterations per interval {rec.coupling['iterations']}, transfers "
          f"{[(t['field'], t['transfers_made']) for t in rec.transfers]}")
    pinned = CASES["TR5"]["expect"]["iterations_per_interval_pinned"]
    assert rec.coupling["iterations"] == [pinned] * n, (rec.coupling["iterations"], pinned)
    t = rec.transfer("joule_w_m3")
    bound = CASES["TR5"]["expect"]["rescaled_total_vs_source_total_rel_each_iterate"]
    print(f"TR5: rescaled error of the last transfer {t['relative_error']:.3e}, largest over all "
          f"{t['largest_relative_error']:.3e} (bound {bound:.0e})")
    assert abs(t["relative_error"]) <= bound, t
    assert t["largest_relative_error"] <= bound, t
    for it in step["each_level"]:
        if it["quantity"] == "temperature_k_in_body":
            got, want = rec7b.temperature(step["time_s"]), it["values"][0]
            err = float(np.max(np.abs(got - want)))
            print(f"TR5: temperature within {err:.3e} K of backward Euler's {want} K (bound {it['tol']['abs']})")
            assert err <= it["tol"]["abs"], err
            continue
        if it["quantity"] == "current_a":
            it = dict(it, value=C.O.uniform_joule_current(dict(step["against_closed_form"]["params"],
                                                                T=float(np.mean(rec7b.temperature(None))))))
        if it["quantity"] == "balance_w":
            it = dict(it, tol={"abs": it["tol"]["rel_of_power"] * abs(rec7b.electric["power_w"])})
        C.check_item(model, rec7b, it, {})


# TR6: the cylinder's bounding box is 20 x 20 x 20 mm, so d = 20 sqrt(3) mm (section 9.4).
CYLINDER_DIAGONAL_MM = 20.0 * math.sqrt(3.0)
CYLINDER = "body3/extrude2/sketch1"
CYLINDER_MATERIAL = PLATE_MATERIAL


def tr6_document():
    """The cylinder, its start face held at 400 K and its end face at 300 K, fixed at its start face (E's choice;
    the registration leaves them open); its steady heat on heat_mesh at h 2 mm with curve tolerance 0.1 mm, its
    structure on mesh at h 0.5 mm with 0.01 mm."""
    s = CASES["TR6"]["setup"]
    start, end = f"{CYLINDER}/start", f"{CYLINDER}/end"
    conditions = [("fixed_temperature", [start], {"kelvin": 400.0}), ("fixed_temperature", [end], {"kelvin": 300.0}),
                  ("fixed", [start], {})]
    thermo = study(STUDY, "thermo_structural", reference_kelvin=300.0, mesh=s["mesh"],
                   **steady_heat_part(s["heat_mesh"]))
    return document("cylinder", CYLINDER_MATERIAL, conditions, [thermo])


def tr6_limit_mm(doc, heat_deviation_mm=None):
    s = CASES["TR6"]["setup"]
    dev_heat = plc_depth_mm(doc, s["heat_mesh"]["h_mm"], s["heat_mesh"]["curve_tolerance_mm"], "body3") \
        if heat_deviation_mm is None else heat_deviation_mm
    dev_structure = plc_depth_mm(doc, s["mesh"]["h_mm"], s["mesh"]["curve_tolerance_mm"], "body3")
    return outside_limit_mm(dev_heat, dev_structure, CYLINDER_DIAGONAL_MM), dev_heat, dev_structure


@case("TR6")
def tr6():
    """Nodes of the fine structural mesh outside the coarse heat mesh's cylinder: accepted, nodes_outside above
    0, max_outside_mm at most section 9.4's limit from the two PLCs' deviation_mm."""
    expect = CASES["TR6"]["expect"]
    assert abs(max(1e-6 * CYLINDER_DIAGONAL_MM, 1e-6) - expect["contact_term_mm"]) <= 1e-18
    doc = tr6_document()
    heat_mesh = CASES["TR6"]["setup"]["heat_mesh"]
    rec = accepted(doc, heat_mesh["h_mm"], heat_mesh["curve_tolerance_mm"])
    check_shape(rec)
    t = rec.transfer("temperature")
    limit, dev_heat, dev_structure = tr6_limit_mm(doc)
    print(f"TR6: deviations {dev_heat:.6e} (heat) and {dev_structure:.6e} mm (structure), limit {limit:.6e} mm; "
          f"nodes outside {t['nodes_outside']}, max_outside_mm {t['max_outside_mm']:.6e}")
    assert (t["from"], t["to"], t["method"]) == ("heat", "structure", "interpolation"), t
    assert t["nodes_outside"] >= expect["nodes_outside_min"], t
    assert t["max_outside_mm"] <= limit, (t["max_outside_mm"], limit)


tr6.documents = lambda: [tr6_document()]


HEMISPHERE = "body3/revolve2/sketch1"
# TR6b: the hemisphere of radius 5 mm spans 10 x 5 x 10 mm, so d = 15 mm (section 9.4)
HEMISPHERE_DIAGONAL_MM = 15.0
FIXTURES["hemisphere"] = _part([
    {"op": "sketch", "id": "sketch1", "plane": "XY",
     "points": [{"id": "o", "xy": [0.2, -0.1]}, {"id": "a", "xy": [5.3, 0.2]}, {"id": "b", "xy": [-0.2, 4.7]}],
     "lines": [{"id": "base", "start": "o", "end": "a"}, {"id": "axis", "start": "b", "end": "o"}],
     "arcs": [{"id": "dome", "center": "o", "start": "a", "end": "b"}], "circles": [],
     "constraints": [{"id": "origin", "kind": "origin", "point": "o"},
                     {"id": "r", "kind": "radius", "curve": "dome", "value": 5},
                     {"id": "flat", "kind": "horizontal", "line": "base"},
                     {"id": "up", "kind": "vertical", "line": "axis"}]},
    {"op": "revolve", "id": "revolve2", "sketch": "sketch1", "body": "body3", "operation": "new", "axis": "y",
     "angle": 360, "flip": False}])


def tr6b_document():
    """The hemisphere, its base held at 300 K under a uniform source of 1e6 W/m^3 and fixed there (E's choice;
    the registration leaves the conditions open); its steady heat on heat_mesh at h 2 mm, its structure on
    mesh at h 0.2 mm, neither with a curve tolerance."""
    s = CASES["TR6b"]["setup"]
    base = f"{HEMISPHERE}/side/base"
    conditions = [("fixed_temperature", [base], {"kelvin": 300.0}), ("fixed", [base], {})]
    thermo = study(STUDY, "thermo_structural", reference_kelvin=300.0, mesh=s["mesh"],
                   **steady_heat_part(s["heat_mesh"]))
    return document("hemisphere", PLATE_MATERIAL, conditions, [thermo], heat_source_density=1e6)


@case("TR6b")
def tr6b():
    """Nodes of the fine structural mesh outside the coarse heat mesh's sphere, plain and with the structure
    mesh's sphere bound read as 0: both accepted, nodes_outside above 0, max_outside_mm at most section 9.4's
    limit from the runner's own depth bounds, and above the heat mesh's deviation_mm plus the contact term."""
    expect, setup = CASES["TR6b"]["expect"], CASES["TR6b"]["setup"]
    contact = max(1e-6 * HEMISPHERE_DIAGONAL_MM, 1e-6)
    assert abs(contact - expect["contact_term_mm"]) <= 1e-18
    doc = tr6b_document()
    heat = depth_bounds(plc_of(doc, setup["heat_mesh"]["h_mm"], None), "body3")
    structure = depth_bounds(plc_of(doc, setup["mesh"]["h_mm"], None), "body3")
    (dome,) = [t for t, b in heat.items() if b["surface"] == "sphere"]
    depth_heat = max(b["bound_mm"] for b in heat.values())
    depth_structure = max(b["bound_mm"] for b in structure.values())
    for name, depth_s in (("plain", depth_structure), ("structure bound 0", 0.0)):
        if name == "plain":
            reply = run(doc, setup["mesh"]["h_mm"])
        else:
            with zero_transfer_depth("structure") as changed:
                reply = run(doc, setup["mesh"]["h_mm"])
            assert changed, "the hook changed no value of the structure mesh"
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "path", "params", "refused")}
        rec = Record(reply["record"], doc)
        check_shape(rec)
        t = rec.transfer("temperature")
        limit = outside_limit_mm(depth_heat, depth_s, HEMISPHERE_DIAGONAL_MM)
        floor = heat[dome]["deviation_mm"] + contact
        print(f"TR6b {name}: depth bounds {depth_heat:.6e} (heat, deviation {heat[dome]['deviation_mm']:.6e}) and "
              f"{depth_s:.6e} mm (structure), limit {limit:.6e}; nodes outside {t['nodes_outside']}, "
              f"max_outside_mm {t['max_outside_mm']:.6e} (deviation plus contact term {floor:.6e})")
        assert (t["from"], t["to"]) == ("heat", "structure"), t
        assert t["nodes_outside"] >= expect["nodes_outside_min"], t
        assert t["max_outside_mm"] <= limit, (t["max_outside_mm"], limit)
        assert t["max_outside_mm"] > floor, (t["max_outside_mm"], floor)


tr6b.documents = lambda: [tr6b_document()]


@contextlib.contextmanager
def zero_transfer_depth(role):
    """A context in which section 9.4's limit reads a depth bound of 0 for body3's curved faces on the mesh whose
    first part is ``role``, through the server's test hook (contract version 15 section 13, TR7 and TR6b):
    ``cad_mesh.TRANSFER_DEPTH_HOOK``, None by default and used by no route, a callable
    ``hook(mesh_role, {tag: bound_mm}) -> {tag: bound_mm}`` called once per mesh where the limit's per-face depth
    bounds are computed, in the parent process. mesh_role is the mesh's first part (electric, heat,
    structure). Meshing, the mesh key and every check keep the PLC's own reply."""
    from simcase.studio import cad_mesh
    changed = []

    def hook(mesh_role, bounds):
        if mesh_role != role:
            return bounds
        out = dict(bounds)
        for tag in bounds:
            if "body3" in cad_mesh.tag_bodies(tag):
                out[tag] = 0.0
                changed.append(tag)
        return out

    assert getattr(cad_mesh, "TRANSFER_DEPTH_HOOK", "absent") is None, "the server's hook is absent or already set"
    cad_mesh.TRANSFER_DEPTH_HOOK = hook
    try:
        yield changed
    finally:
        cad_mesh.TRANSFER_DEPTH_HOOK = None


def zero_heat_deviation():
    """TR7's injection: the heat mesh's depth bound for the cylinder's face, as the limit reads it, replaced by 0
    (for a cylinder the bound is its deviation_mm, section 9.4)."""
    return zero_transfer_depth("heat")


@case("TR7")
def tr7():
    """Fault injection: TR6's run with the heat mesh's deviation_mm of the cylinder's face reported as 0. Refused
    with CAD_TRANSFER outside, its params the seven keys of section 9.4, distance_mm above limit_mm, and
    limit_mm the limit from the injected 0; the same run without the injection is TR6 (accepted)."""
    expect = CASES["TR7"]["expect"]
    doc = tr6_document()
    heat_mesh = CASES["TR6"]["setup"]["heat_mesh"]
    limit = tr6_limit_mm(doc, heat_deviation_mm=0.0)[0]
    with zero_heat_deviation() as changed:
        reply = run(doc, heat_mesh["h_mm"], heat_mesh["curve_tolerance_mm"])
    assert changed, "the hook changed no deviation_mm of the heat mesh"
    got = reply.get("params") or {}
    print(f"TR7: {reply.get('code')} {json.dumps(got)}; limit from the injected 0: {limit:.6e} mm")
    assert reply.get("ok") is False and reply.get("code") == expect["refused"]["code"], reply
    assert "record" not in reply
    assert sorted(got) == sorted(expect["refused"]["params"]["keys"]), sorted(got)
    assert got["reason"] == expect["refused"]["params"]["reason"], got
    assert (got["from"], got["to"], got["body"]) == ("heat", "structure", "body3"), got
    assert len(got["node_mm"]) == 3
    assert got["distance_mm"] > got["limit_mm"], got
    assert abs(got["limit_mm"] - limit) <= 1e-12 * limit, (got["limit_mm"], limit)


tr7.documents = lambda: [tr6_document()]


def structure_runner():
    import test_cad_structure_runner
    return test_cad_structure_runner


def tr8_identity(runner, cid):
    """One case's runs, each at versions 14 and 15 (the document otherwise unchanged): the records equal to the
    bit apart from the listed keys and document.version, mesh_key included, and neither with meshes or
    transfers. Every cad_study.run and cad_heat.run the case's own runner makes is taken twice."""
    from simcase.studio import cad_heat, cad_study
    from simcase.studio.cad_export import js_json
    expect = CASES["TR8"]["expect"]
    skip = {k for k in expect["records_equal_apart_from"] if "." not in k}
    inside, compared = [], []

    def twice(call):
        def at_both(doc, *args, **kwargs):
            if inside:
                return call(doc, *args, **kwargs)
            inside.append(True)
            try:
                old, new = (call(dict(copy.deepcopy(doc), version=v), *args, **kwargs) for v in (14, VERSION))
            finally:
                inside.pop()
            a, b = old.get("record"), new.get("record")
            assert (a is None) == (b is None), (old.get("code"), new.get("code"))
            if a is not None:
                assert (a["document"]["version"], b["document"]["version"]) == (14, VERSION)
                for key in expect["no_keys"]:
                    assert key not in a and key not in b, key
                assert a["mesh_key"] == b["mesh_key"], (a["mesh_key"], b["mesh_key"])
                differ = [k for k in sorted(set(a) | set(b)) if k not in skip and k != "document"
                          and js_json(a.get(k)) != js_json(b.get(k))]
                da, db = ({k: v for k, v in r["document"].items() if k != "version"} for r in (a, b))
                assert set(a) == set(b) and not differ and js_json(da) == js_json(db), differ
                compared.append(b["result"])
            return new
        return at_both

    saved = [(m, name, getattr(m, name)) for m, name in ((cad_study, "run"), (cad_heat, "run"))]
    try:
        for m, name, call in saved:
            setattr(m, name, twice(call))
        runner.run_case(cid)
    finally:
        for m, name, call in saved:
            setattr(m, name, call)
    print(f"TR8 {cid}: {len(compared)} records equal at versions 14 and 15: {sorted(set(compared))}")
    assert compared, cid


@case("TR8")
def tr8():
    """CJ1 and CE7 (stage 7b) and TE1 (stage 6b) as version 15 documents without mesh: the records of version 14
    to the bit, apart from run, measured and document.version."""
    coupling, structure = coupling_runner(), structure_runner()
    for runner, cid in ((coupling, "CJ1"), (coupling, "CE7"), (structure, "TE1")):
        tr8_identity(runner, cid)


def tr9_document(relaxation):
    s = CASES["TR9"]["setup"]
    material = {"thermal_conductivity": 10.0, "electrical_conductivity": s["electrical_conductivity"]}
    conditions = [("potential", [LEFT], {"volts": 0.1}), ("potential", [RIGHT], {"volts": 0.0}),
                  ("fixed_temperature", [LEFT, RIGHT], {"kelvin": 300.0})]
    joule = study(STUDY, "joule", mesh=s["mesh"], electric_mesh=s["electric_mesh"],
                  coupling={"relaxation": relaxation})
    return document("plate", material, conditions, [joule])


# contract version 14 section 5: the default coupling tolerance_k
DEFAULT_TOLERANCE_K = 1e-6


@case("TR9")
def tr9():
    """EJ2's bar on two meshes with a conductivity falling steeply with temperature (negative feedback): at
    relaxation 1 refused with CAD_COUPLING iterations, the temperature change above the tolerance and the words
    suggesting a lower relaxation; at 0.5 converged, its iteration count recorded as measured."""
    s, expect = CASES["TR9"]["setup"], CASES["TR9"]["expect"]
    (r1, r05) = (r["relaxation"] for r in s["runs"])
    h = s["mesh"]["h_mm"]
    reply = run(tr9_document(r1), h)
    got = reply.get("params") or {}
    print(f"TR9 relaxation {r1}: {reply.get('code')} {json.dumps(got)}; words: {reply.get('refused')}")
    assert reply.get("ok") is False and reply.get("code") == expect["relaxation_1"]["refused"], reply
    assert got.get("reason") == expect["relaxation_1"]["reason"], got
    assert got["temperature_change_k"] > DEFAULT_TOLERANCE_K, got
    assert "relaxation" in reply.get("refused", ""), reply.get("refused")
    rec = accepted(tr9_document(r05), h)
    check_shape(rec, repeated=True)
    c = rec.coupling
    print(f"TR9 relaxation {r05}: converged in {c['iterations']} iterations, last changes "
          f"{c['temperature_change_k'][-1]:.3e} K and {c['conductivity_change_rel'][-1]:.3e}; transfers "
          f"{[(t['field'], t['transfers_made']) for t in rec.transfers]}")
    assert c["temperature_change_k"][-1] <= DEFAULT_TOLERANCE_K, c
    assert c["iterations"] == expect["relaxation_0_5"]["iterations_pinned"], c["iterations"]


tr9.documents = lambda: [tr9_document(r["relaxation"]) for r in CASES["TR9"]["setup"]["runs"]]


def test_runners_cover_the_corpus():
    """Without any implementation: every case of the corpus has its runner here, and every document the
    runners build is a version 15 document whose studies keep section 5's key order (mesh, electric_mesh or
    heat_mesh, coupling, last), give electric_mesh only to a joule study and heat_mesh only to a
    thermo_structural study without heat."""
    assert sorted(RUNNERS) == sorted(CASES), (sorted(RUNNERS), sorted(CASES))
    tail = ("mesh", "electric_mesh", "heat_mesh", "coupling")
    for cid, f in RUNNERS.items():
        for doc in getattr(f, "documents", list)():
            assert doc["version"] == VERSION, cid
            for s in doc["studies"]:
                keys = [k for k in s if k in tail]
                assert list(s)[len(s) - len(keys):] == keys == sorted(keys, key=tail.index), (cid, list(s))
                assert "electric_mesh" not in s or s["kind"] == "joule", (cid, s["kind"])
                assert "heat_mesh" not in s or (s["kind"] == "thermo_structural" and "heat" not in s), (cid, s)
                assert not ("electric_mesh" in s and "heat_mesh" in s), (cid, list(s))


@pytest.fixture
def native():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


@pytest.mark.parametrize("cid", sorted(CASES))
def test_case(native, cid):
    RUNNERS[cid]()
