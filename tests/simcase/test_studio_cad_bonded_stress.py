# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The surface stress of a structural record at a bonded contact (cad_document_v11.md section 10, Fields).

The stress jumps where two materials meet, so a vertex on the rim of a bonded contact belongs to one body and its
stress is the mean over that body's tetrahedra. Two models have a closed form: two bonded bars stretched together
with Poisson's ratio 0 (each at its own E times the strain, exact on any mesh) and two bonded tubes under inner
pressure in plane strain (Lame with continuous radial stress and displacement). The runs need the CAD worker and
the compiled mesher and are skipped without them; the averaging itself is also tested on a mesh written by hand.
"""
import base64
import json
import math
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import cad_worker

from simcase.studio import cad_structure, cad_study

SOLID = dict(density=1000.0, specific_heat=1000.0, thermal_conductivity=1.0, thermal_expansion=0.0)


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def unpack(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def document(shapes, young, poisson, conditions, order):
    """Bodies extruded from ``shapes`` ``[(points {name: xy}, lines, arcs, free coordinates, depth)]``, the
    default (bonded) contact between them; a line or arc ``ab`` of body i gives the face ``face(i, "ab")``."""
    commands = []
    for i, (points, lines, arcs, free, depth) in enumerate(shapes):
        s = f"sketch{3 * i + 1}"
        n = lambda k, s=s: f"{s}-{k}"
        commands.append(dict(
            op="sketch", id=s, plane="XY", points=[dict(id=n(p), xy=list(xy)) for p, xy in points.items()], circles=[],
            lines=[dict(id=n(e), start=n(e[0]), end=n(e[1])) for e in lines],
            arcs=[dict(id=n(e), center=n("o"), start=n(e[0]), end=n(e[1])) for e in arcs],
            constraints=[dict(id=n(p + axis), kind="coordinate", point=n(p), axis=axis, value=value)
                         for p, xy in points.items() for axis, value in zip("xy", xy) if p + axis not in free]))
        commands.append(dict(op="extrude", id=f"extrude{3 * i + 2}", sketch=s, body=f"body{3 * i + 3}", operation="new",
                             depth=depth, flip=False))
    count = len(shapes)
    return dict(format="openphysics-cad", version=16, name="Bonded", unit="mm", next_id=100, files=[], workplanes=[],
                commands=commands, materials=[dict(id=f"mat{60 + i}", name=f"Material {i}", **SOLID, young_modulus=young[i],
                                                   poisson_ratio=poisson) for i in range(count)],
                bodies=[dict(body=f"body{3 * i + 3}", material=f"mat{60 + i}") for i in range(count)], interfaces=[],
                conditions=[dict(c, id=f"bc{70 + k}", unresolved=[]) for k, c in enumerate(conditions)],
                studies=[dict(id="study99", name="Study", kind="structural", **({"element_order": 2} if order == 2 else {}))])


def face(i, name):
    end = name if name in ("start", "end") else f"side/sketch{3 * i + 1}-{name}"
    return f"body{3 * i + 3}/extrude{3 * i + 2}/sketch{3 * i + 1}/{end}"


def surface_of(reply):
    """Positions (mm, from the model's corner), body per vertex, and the record's surface."""
    assert reply["ok"], reply
    record = reply["record"]
    s = record["surface"]
    positions = unpack(s["positions"], "<f4", 3).astype(float) + np.asarray(s["origin_m"])
    names = [r["name"] for r in s["regions"]]
    indices, faces = unpack(s["indices"], "<u4", 3), unpack(s["triangle_faces"], "<u4")
    body = np.full(len(positions), -1)
    for triangle, f in zip(indices, faces):
        mine = names.index(s["faces"][f]["minus"][0])
        assert np.all((body[triangle] == -1) | (body[triangle] == mine)), "a vertex is shared by two bodies"
        body[triangle] = mine
    assert (body >= 0).all()
    return record, positions * 1e3, body, s


def pairs(positions, body):
    """Vertex pairs (first body, second body) at one place."""
    places = {tuple(p): i for i, p in enumerate(np.round(positions[body == 0], 4))}
    first, second = np.flatnonzero(body == 0), np.flatnonzero(body == 1)
    return np.array([(first[places[tuple(p)]], j) for j, p in zip(second, np.round(positions[second], 4))
                     if tuple(p) in places]).reshape(-1, 2)


BAR = 10.0


@pytest.mark.parametrize("order", [1, 2])
def test_two_bonded_bars_stretched_together_keep_their_own_stress(native, order):
    young, strain = (200e9, 70e9), 1e-3
    box = lambda y0, y1: (dict(a=(0, y0), b=(BAR, y0), c=(BAR, y1), d=(0, y1)), ("ab", "bc", "cd", "da"), (), (), 3.0)
    left, right = ([face(i, e) for i in (0, 1)] for e in ("da", "bc"))
    doc = document([box(0, 2), box(2, 5)], young, 0.0, [
        dict(kind="displacement", dx=0, faces=left), dict(kind="displacement", dx=strain * BAR, faces=right),
        dict(kind="displacement", dy=0, faces=[face(0, "ab")]),
        dict(kind="displacement", dz=0, faces=[face(0, "start"), face(1, "start")])], order)
    record, positions, body, s = surface_of(cad_study.run(doc, "study99", 2.0, None, jobs=Jobs()))
    assert record["versions"]["analysis_adapter"] == 3 and "split" not in s
    exact = np.array(young) * strain
    vm = unpack(s["von_mises"], "<f4").astype(float)
    assert vm == pytest.approx(exact[body], rel=1e-6)
    assert unpack(s["principal_max"], "<f4").astype(float) == pytest.approx(exact[body], rel=1e-6)
    assert np.abs(unpack(s["principal_min"], "<f4")).max() <= 1e-6 * exact.max()
    assert s["von_mises_min"]["value"] == pytest.approx(exact.min(), rel=1e-6)
    assert s["von_mises_max"]["value"] == pytest.approx(exact.max(), rel=1e-6)
    joint = pairs(positions, body)
    assert len(joint) >= 8 and np.abs(positions[joint, 1] - 2.0).max() < 1e-4
    u = unpack(s["displacement"], "<f4", 3)
    assert np.array_equal(u[joint[:, 0]], u[joint[:, 1]])
    assert [record["values"]["bodies"][b]["max_von_mises_pa"] for b in ("body3", "body6")] == pytest.approx(exact, rel=1e-9)


def test_a_coupled_thermoelastic_run_splits_every_saved_time(native):
    """Clamped along x with Poisson's ratio 0 and heated uniformly at 1 K/s: each bar has its own E alpha dT at
    every saved time. The bars widen freely, which cools them by 2 E alpha^2 T / (rho c) of the heating: 1.2e-6 here."""
    young, alpha = (2e9, 0.7e9), 1e-6
    box = lambda y0, y1: (dict(a=(0, y0), b=(BAR, y0), c=(BAR, y1), d=(0, y1)), ("ab", "bc", "cd", "da"), (), (), 3.0)
    ends = [face(i, e) for i in (0, 1) for e in ("da", "bc")]
    doc = document([box(0, 2), box(2, 5)], young, 0.0, [
        dict(kind="displacement", dx=0, faces=ends), dict(kind="displacement", dy=0, faces=[face(0, "ab")]),
        dict(kind="displacement", dz=0, faces=[face(0, "start"), face(1, "start")])], 1)
    for m in doc["materials"]:
        m["thermal_expansion"] = alpha
    for b in doc["bodies"]:
        b["heat_source_density"] = SOLID["density"] * SOLID["specific_heat"]
    doc["studies"] = [dict(id="study98", name="Heat", kind="transient_heat",
                           initial_kelvin=300.0, time=dict(end_s=4.0, steps=4, save_every=2)),
                      dict(id="study99", name="Study", kind="thermo_structural", reference_kelvin=300.0, heat="study98",
                           coupling=dict(thermoelastic=True))]
    record, _, body, s = surface_of(cad_study.run(doc, "study99", 2.0, None, jobs=Jobs()))
    assert record["result"] == "cad-structural-v3" and record["versions"]["analysis_adapter"] == 3
    times = record["field"]["saved_s"]
    assert times == [0.0, 2.0, 4.0] and len(s["von_mises"]) == len(s["displacement"]) == len(s["temperature"]) == 3
    for t, vm, low, kelvin in zip(times, s["von_mises"], s["principal_min"], s["temperature"]):
        exact = np.array(young)[body] * alpha * t
        assert unpack(vm, "<f4").astype(float) == pytest.approx(exact, rel=1e-5, abs=1e-3)
        assert unpack(low, "<f4").astype(float) == pytest.approx(-exact, rel=1e-5, abs=1e-3)
        assert unpack(kelvin, "<f4") == pytest.approx(np.full(len(body), 300.0 + t), rel=1e-6)
    assert s["von_mises_max"]["value"] == pytest.approx(young[0] * alpha * 4.0, rel=1e-5)


def test_studio_reads_a_record_whose_surface_has_more_vertices_than_the_mesh_has_nodes(native, tmp_path):
    node = shutil.which("node")
    if not node:
        pytest.skip("Node.js required")
    thin = lambda y0, y1: (dict(a=(0, y0), b=(BAR, y0), c=(BAR, y1), d=(0, y1)), ("ab", "bc", "cd", "da"), (), (), 1.0)
    doc = document([thin(0, 1), thin(1, 2)], (200e9, 70e9), 0.0, [
        dict(kind="fixed", faces=[face(0, "da"), face(1, "da")]),
        dict(kind="force", fx=10, fy=0, fz=0, faces=[face(0, "bc")])], 1)
    record = cad_study.run(doc, "study99", 5.0, None, jobs=Jobs())["record"]
    assert record["surface"]["counts"]["vertices"] > record["mesh"]["nodes"]
    (tmp_path / "record.json").write_text(json.dumps(record))
    reader = Path(cad_study.__file__).parent / "static" / "workspace-cad-heat-record.mjs"
    script = ("import fs from 'node:fs';const [r,m]=process.argv.slice(-2);"
              "const {isCadStructuralRecord:f}=await import(m);const d=JSON.parse(fs.readFileSync(r));const good=f(d);"
              "d.versions.analysis_adapter=2;const old=f(d);d.versions.analysis_adapter=3;"
              "d.surface.counts.vertices+=1;console.log(good,old,f(d));")
    out = subprocess.run([node, "--input-type=module", "-e", script, str(tmp_path / "record.json"), reader.as_uri()],
                         capture_output=True, text=True, timeout=60)
    assert out.stdout.split() == ["true", "false", "false"], out.stderr


def lame_pair(pressure, a, c, b, young, nu):
    """Von Mises stress at radius c on each side of two bonded tubes a-c and c-b, plane strain."""
    lame = [(E * nu / (1 + nu) / (1 - 2 * nu), E / 2 / (1 + nu)) for E in young]
    radial = lambda k, r: (2 * (lame[k][0] + lame[k][1]), -2 * lame[k][1] / r ** 2)     # of A r + B / r
    system = [[*radial(0, a), 0, 0], [*radial(0, c), *(-v for v in radial(1, c))], [c, 1 / c, -c, -1 / c], [0, 0, *radial(1, b)]]
    x = np.linalg.solve(np.array(system), [-pressure, 0, 0, 0])
    out = []
    for k in (0, 1):
        (l, m), A, B = lame[k], *x[2 * k:2 * k + 2]
        s = 2 * (l + m) * A - 2 * m * B / c ** 2, 2 * (l + m) * A + 2 * m * B / c ** 2, 2 * l * A
        out.append(math.sqrt(((s[0] - s[1]) ** 2 + (s[1] - s[2]) ** 2 + (s[2] - s[0]) ** 2) / 2))
    return out


@pytest.mark.parametrize("order", [1, 2])
def test_two_bonded_tubes_show_each_sides_stress_at_the_joint(native, order):
    """261.6 MPa inside the joint and 96.3 outside; a mean over both sides gives about 171 at this size. The value
    is an element mean, so the inner side, where the stress falls by 142 MPa over 2.5 mm, reads high by up to the
    fall over half an element: 15 %. Outside it falls by 28 MPa: 10 %."""
    young, a, c, b = (200e9, 70e9), 10.0, 12.5, 15.0
    ring = lambda r0, r1: (dict(o=(0, 0), a=(r0, 0), b=(0, r0), c=(r1, 0), d=(0, r1)), ("ac", "bd"), ("ab", "cd"),
                           ("by", "dy"), 4.0)
    both = lambda e: [face(0, e), face(1, e)]
    doc = document([ring(a, c), ring(c, b)], young, 0.3, [
        dict(kind="symmetry", faces=both("ac") + both("bd") + both("start") + both("end")),
        dict(kind="pressure", pa=100e6, faces=[face(0, "ab")])], order)
    _, positions, body, s = surface_of(cad_study.run(doc, "study99", 1.0, None, jobs=Jobs()))
    exact = lame_pair(100e6, a, c, b, young, 0.3)
    assert exact == pytest.approx([261.6e6, 96.3e6], rel=1e-3)
    joint = pairs(positions, body)
    assert len(joint) >= 40 and np.abs(np.hypot(*positions[joint[:, 0], :2].T) - c).max() < 1e-3
    vm = unpack(s["von_mises"], "<f4").astype(float)[joint].mean(axis=0)
    assert vm[0] == pytest.approx(exact[0], rel=0.15) and vm[1] == pytest.approx(exact[1], rel=0.10), vm / exact


def hand_mesh(regions, bodies, exposed):
    """Two tetrahedra on the common triangle 1 2 3."""
    nodes = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]])
    cells = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
    p = nodes[cells]
    return SimpleNamespace(nodes=nodes, cells=cells, vol=np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6,
                           regions=np.array(regions), bodies=bodies, exposed=exposed)


OUTSIDE = {0: np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2]]), 1: np.array([[1, 2, 4], [2, 3, 4], [1, 4, 3]])}


def test_a_shared_vertex_is_one_vertex_of_each_body_and_takes_its_own_side():
    mesh = hand_mesh([0, 1], ["body3", "body6"], {"body3/f": OUTSIDE[0], "body6/f": OUTSIDE[1]})
    nodes, bodies, local = cad_study.surface_vertices(mesh, True)
    assert nodes.tolist() == [0, 1, 1, 2, 2, 3, 3, 4] and bodies.tolist() == [0, 0, 1, 0, 1, 0, 1, 1]
    assert np.array_equal(nodes[local], np.concatenate(list(OUTSIDE.values())).ravel())
    assert bodies[local].tolist() == [0] * 9 + [1] * 9
    assert cad_structure._vertex_means(mesh, np.array([5.0, 7.0]), nodes, bodies) == pytest.approx([5, 5, 7, 5, 7, 5, 7, 7], rel=1e-12)
    tensor = np.array([[1.0, 2, 3], [4, 5, 6]])
    assert cad_structure._vertex_means(mesh, tensor, nodes, bodies) == pytest.approx(tensor[bodies], rel=1e-12)


def test_one_body_keeps_its_vertices_and_its_mean():
    mesh = hand_mesh([0, 0], ["body3"], {"body3/f": OUTSIDE[0], "body3/g": OUTSIDE[1]})
    plain, split = cad_study.surface_vertices(mesh, False), cad_study.surface_vertices(mesh, True)
    assert np.array_equal(plain[0], split[0]) and np.array_equal(plain[2], split[2])
    w = mesh.vol
    shared = (5 * w[0] + 7 * w[1]) / w.sum()
    assert cad_structure._vertex_means(mesh, np.array([5.0, 7.0]), split[0], split[1]) == pytest.approx([5, shared, shared, shared, 7])


def test_every_saved_time_splits_the_same_way():
    """A coupled thermo-elastic record keeps one map per saved time (cad_document_v14.md section 10)."""
    mesh = hand_mesh([0, 1], ["body3", "body6"], {"body3/f": OUTSIDE[0], "body6/f": OUTSIDE[1]})
    out = dict(field=dict(saved_s=[0.0, 1.0]), surface={})
    u = np.arange(15.0).reshape(5, 3)
    states = [(k * u, np.array([5.0, 7.0]) * k, np.array([[3.0, 2, 1], [6, 5, 4]]) * k) for k in (1, 2)]
    cad_structure._maps(mesh, None, out, states)
    s = out["surface"]
    assert [unpack(v, "<f4").tolist() for v in s["von_mises"]] == [[5 * k, 5 * k, 7 * k, 5 * k, 7 * k, 5 * k, 7 * k, 7 * k]
                                                                   for k in (1, 2)]
    assert np.array_equal(unpack(s["displacement"][1], "<f4", 3), 2 * u[[0, 1, 1, 2, 2, 3, 3, 4]])
    assert s["stress_ranges"] == pytest.approx(dict(von_mises_min=5.0, von_mises_max=14.0, principal_min_min=1.0,
                                                    principal_max_max=12.0), rel=1e-12)
