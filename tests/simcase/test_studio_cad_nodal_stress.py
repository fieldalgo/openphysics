# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stress of a second-order record read at the nodes (cad_document_v16.md section 15.5): averaged there over the elements of
one body, in the values, the field, the surface and the exports.

Cases NS1 to NS7, whose bounds were fixed before the first run. NS1: a clamped strip in bending, one thickness from its root,
against a reference converged in two dimensions. NS2: two bonded tubes under inner pressure, each side of the joint against
its own closed form. NS3: a plate with a hole in tension, against a converged reference (scikit-fem, curved 27-node
hexahedra; Heywood's formula gives 303.2 MPa). NS4: a displacement of degree 2, whose stress is exact at every node. NS5:
the surface holds the field's rows to the bit. NS6: a first-order record has none of it. NS7: an older second-order record,
without it, still opens in Studio's reader. The runs need the CAD worker and the compiled mesher.
"""
import copy
import json
import math
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import export
from simcase.studio import cad_structure, cad_structure_p2, cad_study
from test_studio_cad_bonded_stress import Jobs, document, face, lame_pair, native, pairs, surface_of, unpack  # noqa: F401

VALUES = ["max_von_mises_nodal_pa", "max_von_mises_nodal_at_mm", "min_principal_nodal_pa", "max_principal_nodal_pa"]
BOX = lambda x, y0, y1, z: (dict(a=(0, y0), b=(x, y0), c=(x, y1), d=(0, y1)), ("ab", "bc", "cd", "da"), (), (), z)


def solve(doc, h, tolerance=None):
    reply = cad_study.run(doc, "study99", h, tolerance, jobs=Jobs())
    assert reply["ok"], reply
    return reply["record"]


def two_bars(order, h=2.0):
    """Two bonded bars of different steel stretched together, Poisson's ratio 0.3: not a uniform stress."""
    left, right = ([face(i, e) for i in (0, 1)] for e in ("da", "bc"))
    return solve(document([BOX(10, 0, 2, 3.0), BOX(10, 2, 5, 3.0)], (200e9, 70e9), 0.3, [
        dict(kind="fixed", faces=left), dict(kind="displacement", dx=0.01, faces=right)], order), h)


@pytest.mark.parametrize("h, bound", [(10.0, 0.03), (5.0, 0.02)])
def test_ns1_a_strip_in_bending_reads_its_stress_one_thickness_from_the_root(native, h, bound):
    """60 x 10 x 10 mm, held at x = 0, free to slide along its sides, a force across its end: the bending stress at the root is
    1 MPa on the top face, and von Mises 10 mm from it 0.7404 MPa. One element through the thickness, then two."""
    from scipy.interpolate import LinearNDInterpolator
    record = solve(document([BOX(60, 0, 10, 10.0)], (2e11,), 0.3, [
        dict(kind="fixed", faces=[face(0, "da")]), dict(kind="symmetry", faces=[face(0, "ab"), face(0, "cd")]),
        dict(kind="force", fx=0, fy=0, fz=-1000 / 360, faces=[face(0, "bc")])], 2), h)
    s = record["surface"]
    x = (unpack(s["positions"], "<f4", 3).astype(float) + np.asarray(s["origin_m"])) * 1e3
    top = np.abs(x[:, 2] - 10) < 1e-4
    along = np.c_[np.full(20, 10.0001), np.arange(0.25, 10, 0.5)]
    shown = LinearNDInterpolator(x[top][:, :2], unpack(s["von_mises"], "<f4")[top].astype(float))(along)
    assert shown.mean() == pytest.approx(0.7404e6, rel=bound)


def test_ns2_each_side_of_a_bonded_joint_reads_its_own_stress(native):
    young, a, c, b = (200e9, 70e9), 10.0, 12.5, 15.0
    ring = lambda r0, r1: (dict(o=(0, 0), a=(r0, 0), b=(0, r0), c=(r1, 0), d=(0, r1)), ("ac", "bd"), ("ab", "cd"), ("by", "dy"), 4.0)
    both = lambda e: [face(0, e), face(1, e)]
    doc = document([ring(a, c), ring(c, b)], young, 0.3, [
        dict(kind="symmetry", faces=both("ac") + both("bd") + both("start") + both("end")),
        dict(kind="pressure", pa=100e6, faces=[face(0, "ab")])], 2)
    _, positions, body, s = surface_of(cad_study.run(doc, "study99", 1.0, None, jobs=Jobs()))
    joint = pairs(positions, body)
    assert len(joint) >= 40
    vm = unpack(s["von_mises"], "<f4").astype(float)[joint]
    exact = np.array(lame_pair(100e6, a, c, b, young, 0.3))
    assert np.abs(vm.mean(axis=0) / exact - 1).max() < 0.05, vm.mean(axis=0) / exact


def test_ns3_the_largest_stress_at_a_hole(native):
    """Half the length and thickness of a 40 x 20 x 2 mm plate with a hole of radius 1, 16 pieces a circle, straight edges."""
    points = dict(o=(0, 0), t=(0, 1), b=(0, -1), p=(0, -10), q=(20, -10), r=(20, 10), s=(0, 10))
    doc = document([(points, ("bp", "pq", "qr", "rs", "st"), ("bt",), ("ty",), 1.0)], (200e9,), 0.3, [
        dict(kind="symmetry", faces=[face(0, "bp"), face(0, "st"), face(0, "start")]),
        dict(kind="displacement", dx=0.01, dy=0, faces=[face(0, "qr")])], 2)
    record = solve(doc, math.sqrt(801) / 20, 1 - math.cos(math.pi / 16))
    pulled = max(abs(v[0]) for v in record["values"]["reactions_n"].values()) / 20e-6            # Pa over the end's 20 mm2
    body, = record["values"]["bodies"].values()
    assert body["max_von_mises_nodal_pa"] / pulled == pytest.approx(3.05694, rel=0.10)
    assert body["max_von_mises_nodal_pa"] > body["max_von_mises_pa"]
    assert math.hypot(*body["max_von_mises_nodal_at_mm"][:2]) == pytest.approx(1, abs=0.03)       # on the hole


def grid(n):
    """A unit cube of 6 n^3 tetrahedra, its upper half another body, with the edge nodes in the middle of the edges."""
    p = np.stack(np.meshgrid(*[np.arange(n + 1)] * 3, indexing="ij"), axis=-1).reshape(-1, 3)
    at = lambda c: c @ np.array([(n + 1) ** 2, n + 1, 1])
    low = p[(p < n).all(axis=1)]
    cells = np.concatenate([np.stack([at(low), at(low + np.eye(3, dtype=int)[i]), at(low + np.eye(3, dtype=int)[[i, j]].sum(axis=0)),
                                      at(low + 1)], axis=1) for i, j in ((0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1))])
    nodes = p / n
    flip = np.linalg.det(nodes[cells[:, 1:]] - nodes[cells[:, :1]]) < 0
    cells[flip] = cells[flip][:, [0, 2, 1, 3]]
    pairs_ = np.sort(cells[:, cad_structure_p2._EDGES], axis=2)
    edges, local = np.unique(pairs_.reshape(-1, 2), axis=0, return_inverse=True)
    regions = (nodes[cells].mean(axis=1)[:, 2] > 0.5).astype(int)
    mesh = SimpleNamespace(nodes=nodes, cells=cells, regions=regions, bodies=["body3", "body6"])
    return SimpleNamespace(mesh=mesh, tets=np.hstack([cells, len(nodes) + local.reshape(-1, 6)]),
                           nodes=np.vstack([nodes, nodes[edges].mean(axis=1)]))


def test_ns4_the_stress_of_a_quadratic_displacement_is_exact_at_every_node():
    lifted = grid(2)
    x, q = lifted.nodes, np.random.default_rng(3).normal(size=(3, 3, 3))
    q = q + q.swapaxes(1, 2)
    slope = np.random.default_rng(4).normal(size=(3, 3))
    u = x @ slope.T + np.einsum("ijk,nj,nk->ni", q, x, x) / 2
    gradient = slope + np.einsum("ijk,nk->nij", q, x)
    strain = (gradient + gradient.swapaxes(1, 2)) / 2
    moduli = ((3.0, 2.0), (1.0, 5.0))                                                     # shear and Lame's first, by body
    shear, lame = np.array(moduli)[lifted.mesh.regions].T
    exact = [2 * m * strain + l * np.trace(strain, axis1=1, axis2=2)[:, None, None] * np.eye(3) for m, l in moduli]
    shared = np.intersect1d(*[lifted.tets[lifted.mesh.regions == i] for i in (0, 1)])
    assert len(shared) == 25                                                             # both bodies' joint, edge nodes too
    for (nodes, vm, principal), tensor in zip(cad_structure_p2.nodal_stress(lifted, u, shear, lame), exact):
        size = np.abs(tensor).max()
        assert np.isin(shared, nodes).all()
        assert np.abs(vm - cad_structure._von_mises(tensor[nodes])).max() < 1e-9 * size
        assert np.abs(principal - np.linalg.eigvalsh(tensor[nodes])[:, ::-1]).max() < 1e-9 * size


def test_ns5_the_surface_holds_the_fields_rows_to_the_bit(native):
    record = two_bars(2)
    f, s = record["field"], record["surface"]
    stress, tets, regions = f["nodal_stress"], unpack(f["tetrahedra"], "<u4", 4), unpack(f["regions"], "<u4")
    assert list(stress) == ["nodes", "bodies", "von_mises_pa", "principal_pa"] and s["stress_reading"] == "nodal_average"
    nodes, bodies, vm = unpack(stress["nodes"], "<u4"), unpack(stress["bodies"], "<u4"), unpack(stress["von_mises_pa"], "<f8")
    principal = unpack(stress["principal_pa"], "<f8", 3)
    # one row for each vertex of each body, inner ones too, by body and then by vertex
    count = len(unpack(f["nodes_m"], "<f8", 3))
    assert np.array_equal(bodies.astype(np.int64) * count + nodes, np.unique(regions[:, None].astype(np.int64) * count + tets))
    assert len(nodes) > count and (np.diff(principal, axis=1) <= 0).all()
    _, positions, body, _ = surface_of(dict(ok=True, record=record))
    where = {(b, *np.round(x, 4)): i for i, (b, x) in enumerate(zip(bodies, unpack(f["nodes_m"], "<f8", 3)[nodes] * 1e3))}
    rows = np.array([where[(b, *np.round(x, 4))] for b, x in zip(body, positions)])
    for key, values in (("von_mises", vm), ("principal_max", principal[:, 0]), ("principal_min", principal[:, 2])):
        assert np.array_equal(unpack(s[key], "<f4"), values[rows].astype("<f4")), key
    ranges = [vm[rows].min(), vm[rows].max(), principal[rows, 2].min(), principal[rows, 0].max()]
    assert [s[k]["value"] for k in ("von_mises_min", "von_mises_max", "principal_min_min", "principal_max_max")] == ranges
    # the values are over the edge nodes too, so at least the vertices'; the elements' means keep their keys and meaning
    means = unpack(f["von_mises_pa"], "<f8")
    for i, entry in enumerate(record["values"]["bodies"].values()):
        assert list(entry)[2:8] == ["max_von_mises_pa", *VALUES[:2], "min_principal_pa", "max_principal_pa", VALUES[2]]
        assert entry["max_von_mises_nodal_pa"] >= vm[bodies == i].max() and entry["max_von_mises_pa"] == means[regions == i].max()
        assert entry["max_principal_nodal_pa"] >= principal[bodies == i, 0].max()
        assert entry["min_principal_nodal_pa"] <= principal[bodies == i, 2].min()


def test_ns6_a_first_order_record_has_none_of_it(native):
    record = two_bars(1)
    assert "nodal_stress" not in record["field"] and "stress_reading" not in record["surface"]
    assert not any(k in entry for entry in record["values"]["bodies"].values() for k in VALUES)


def older(record):
    """The record as it was written before the stress was read at the nodes (its surface held means of the elements' means)."""
    record = copy.deepcopy(record)
    del record["field"]["nodal_stress"], record["surface"]["stress_reading"]
    for entry in record["values"]["bodies"].values():
        for key in VALUES:
            del entry[key]
    return record


def test_ns7_studio_opens_a_record_with_it_and_an_older_one_and_refuses_a_broken_one(native, tmp_path):
    record = two_bars(2)
    cases = dict(new=record, older=older(record))
    for name, change in {
            "no reading": lambda r: r["surface"].pop("stress_reading"),
            "another reading": lambda r: r["surface"].update(stress_reading="element_mean"),
            "no field": lambda r: r["field"].pop("nodal_stress"),
            "no values": lambda r: [e.pop("min_principal_nodal_pa") for e in r["values"]["bodies"].values()],
            "a row of the other body": lambda r: r["field"]["nodal_stress"].update(
                bodies=r["field"]["nodal_stress"]["nodes"]),
            "an older one that says how it reads": lambda r: (r.update(older(r)), r["surface"].update(stress_reading="nodal_average")),
    }.items():
        change(cases.setdefault(name, copy.deepcopy(record)))
    (tmp_path / "cases.json").write_text(json.dumps(cases))
    reader = Path(cad_study.__file__).parent / "static" / "workspace-cad-heat-record.mjs"
    script = ("import fs from 'node:fs';const [r,m]=process.argv.slice(-2);const {isCadStructuralRecord:f}=await import(m);"
              "console.log(JSON.stringify(Object.fromEntries(Object.entries(JSON.parse(fs.readFileSync(r))).map(([k,x])=>[k,f(x)]))));")
    try:
        out = subprocess.run(["node", "--input-type=module", "-e", script, str(tmp_path / "cases.json"), reader.as_uri()],
                             capture_output=True, text=True, timeout=60)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert json.loads(out.stdout) == {k: k in ("new", "older") for k in cases}, out.stderr


def test_an_export_gives_each_bonded_body_its_own_points(native, tmp_path):
    """The first body keeps the places of the nodes both share; the second's copies follow all nodes."""
    meshio = pytest.importorskip("meshio")
    record = two_bars(2)
    f = record["field"]
    stress, count = f["nodal_stress"], record["mesh"]["nodes"] + record["mesh"]["quadratic_nodes"]
    out = meshio.read(export.export_cad_record(record, tmp_path / "fields.vtu"))
    cells, regions = out.cells[0].data, out.cell_data["regions"][0]
    vertices = unpack(f["nodes_m"], "<f8", 3)
    ends = unpack(f["quadratic_edges"], "<u4", 2).astype(int)
    nodes = np.vstack([vertices, vertices[ends].mean(axis=1)])
    assert np.array_equal(out.points[:count], nodes) and len(out.points) > count
    assert not np.intersect1d(cells[regions == 0], cells[regions == 1]).size
    tets = unpack(f["tetrahedra"], "<u4", 4)
    assert np.array_equal(out.points[cells[:, :4]], nodes[tets]) and np.array_equal(cells[regions == 0][:, :4], tets[regions == 0])
    row = {k: v for k, v in zip(zip(unpack(stress["bodies"], "<u4"), unpack(stress["nodes"], "<u4")), unpack(stress["von_mises_pa"], "<f8"))}
    own = np.array([[row[r, v] for v in tet] for r, tet in zip(regions, tets)])
    shown = out.point_data["von_mises_stress_nodal"][cells]
    assert np.array_equal(shown[:, :4], own)
    for k, (a, b) in enumerate(cad_structure_p2._EDGES):
        assert np.array_equal(shown[:, 4 + k], (own[:, a] + own[:, b]) / 2)
    u = unpack(f["displacement_m"], "<f8", 3)
    assert np.array_equal(out.point_data["displacement"][:count], u)
    assert np.array_equal(out.point_data["displacement"][cells[:, :4]], u[tets])
    with meshio.xdmf.TimeSeriesReader(export.export_cad_xdmf(record, tmp_path / "fields.xdmf")) as reader:
        points, blocks = reader.read_points_cells()
        _, point_data, _ = reader.read_data(0)
    assert np.array_equal(points, out.points) and np.array_equal(blocks[0].data, cells)
    assert np.array_equal(point_data["von_mises_stress_nodal"], out.point_data["von_mises_stress_nodal"])
    # an older record is exported as before: a node is one point
    old = meshio.read(export.export_cad_record(older(record), tmp_path / "older.vtu"))
    assert len(old.points) == count and "von_mises_stress_nodal" not in old.point_data
