# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.driven3d``: perfect conductors inside the guide (``"material": null``), graded to their sharp edges.

The reference values of the one-sided iris and the step come from mode matching with 160 modes (no finite elements;
80 modes give the same to 5e-5): S11 and S21 at the obstacle's faces, exp(-i omega t). The cases, the size at an edge
(1/8 of the element size) and the bound on the scattering matrix, 0.015, were registered before the cases were solved.
The lists of sharp edges are written by hand.
"""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, DocumentError, conductor_edges, em_driven3d, examples, geometry_engine3d, thermal3d  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402

A, B, C0 = 20, 10, 299792458.0
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def box(name, x, y, z, material=None):
    return {"name": name, "type": "box", "xmin": x[0], "xmax": x[1], "ymin": y[0], "ymax": y[1], "zmin": z[0],
            "zmax": z[1], "material": material}


def guide(features, length, ratio=1.5, order=2, size="4 mm", ports=("z0", "z1"), **mesh):
    """A 20 x 10 mm guide at ``ratio`` times the cutoff of TE10, lengths in mm."""
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": "physmat:vacuum"},
                 "domain": {"xmin": 0, "xmax": A, "ymin": 0, "ymax": B, "zmin": 0, "zmax": length},
                 "features": copy.deepcopy(features)}
    return {"openphysics": "0.3", "name": "guide", "geometry": {"version": 1, "components": {"g": component}},
            "physics": {"em1": {"type": "em.driven3d", "frequency": f"{ratio * C0 / 0.04!r} Hz", "ports": list(ports),
                                "element_order": order}},
            "results": {"save_fields": False}, "mesh": {"element_size": size, **mesh}}


def run(data):
    return simcase.run(Document.from_dict(copy.deepcopy(data)), verbose=False)


IRIS = [box("iris", (12, 20), (0, 10), (20, 21))]                       # opening 0 to 12 mm in x
STEP = [box("step", (0, 20), (0, 4), (20, 25))]                         # opening 4 to 10 mm in y
WINDOW = [box("left_iris", (0, 5), (0, 10), (20, 22)), box("right_iris", (15, 20), (0, 10), (20, 22))]


def edges(data):
    """The sharp edges as ((x, y, z), (x, y, z)) in mm."""
    doc = Document.from_dict(data)
    doc.validate()
    comp, cx = doc.component, thermal3d._plan(doc, em_driven3d.TYPE).complex
    opts = geometry_engine3d._mesh_options(doc.data, comp)
    found = conductor_edges.sharp_edges(cx, geometry_engine3d.region_sizes(cx, comp, opts)[0],
                                        conductor_edges.open_faces(cx, comp, opts["conductor_edges"]["open"]))
    assert em_driven3d.conductors(doc, cx)["sharp_edges"] == len(found)
    return {tuple(tuple(v / 1e9 for v in p) for p in (e.start, e.end)) for e in found}


def along_y(*places, y=(0, 10)):
    return {((x, y[0], z), (x, y[1], z)) for x, z in places}


def along_x(*places, x=(0, 20)):
    return {((x[0], y, z), (x[1], y, z)) for y, z in places}


def along_z(*places, z):
    return {((x, y, z[0]), (x, y, z[1])) for x, y in places}


POST = along_x((6, 20), (6, 23), x=(8, 12)) | along_y((8, 20), (8, 23), (12, 20), (12, 23), y=(0, 6)) \
    | along_z((8, 6), (12, 6), z=(20, 23))
SHARP = {
    "window": (WINDOW, 42, along_y((5, 20), (5, 22), (15, 20), (15, 22))),
    "one-sided iris": (IRIS, 41, along_y((12, 20), (12, 21))),
    "centred post": ([box("post", (8, 12), (0, 10), (20, 23))], 43, along_y((8, 20), (8, 23), (12, 20), (12, 23))),
    "step": (STEP, 45, along_x((4, 20), (4, 25))),
    "thin window": ([box("low", (0, 20), (0, 2), (20, 20.5)), box("high", (0, 20), (6, 10), (20, 20.5))], 40.5,
                    along_x((2, 20), (2, 20.5), (6, 20), (6, 20.5))),
    "post on the floor": ([box("post", (8, 12), (0, 6), (20, 23))], 43, POST),
    # one post made of two bodies: the seam between them is no edge
    "stacked post": ([box("a", (8, 12), (0, 2), (20, 23)), box("b", (8, 12), (2, 6), (20, 23))], 43, POST),
    # where two bodies touch along an edge, each side of it is a right angle of field: a regular one
    "touching along an edge": ([box("a", (0, 10), (0, 10), (20, 22)), box("b", (10, 20), (0, 10), (22, 24))], 44,
                               along_y((10, 20), (10, 24))),
    # a ridge from the port on: its end is sharp, and its rim on the port is not
    "from the port": ([box("a", (0, 5), (0, 10), (0, 3))], 23, along_y((5, 3))),
    "on a side wall": ([box("a", (0, 5), (2, 6), (20, 23))], 43,
                       along_x((2, 20), (2, 23), (6, 20), (6, 23), x=(0, 5)) | along_z((5, 2), (5, 6), z=(20, 23))
                       | along_y((5, 20), (5, 23), y=(2, 6))),
    # a body cut open by a later vacuum box
    "cut open": ([box("wall", (0, 20), (0, 10), (20, 22)), box("hole", (5, 15), (0, 10), (20, 22), "physmat:vacuum")], 42,
                 along_y((5, 20), (5, 22), (15, 20), (15, 22))),
    "no conductor": ([], 40, set()),
}


@pytest.mark.parametrize("name", [n for n in SHARP if n != "no conductor"])
def test_the_sharp_edges_are_those_written_by_hand(name):
    features, length, expected = SHARP[name]
    assert edges(guide(features, length)) == expected


def test_a_port_in_a_part_of_a_flat_wall_has_a_sharp_rim():
    """Behind the port the guide goes on, so its rim is an edge of the wall beside it."""
    data = guide([box("block", (10, 20), (0, 10), (0, 5))], 25, ports=("mouth", "z1"))
    data["geometry"]["components"]["g"]["selections"] = {"mouth": {"boundary": "block.z1"}}
    assert edges(guide([box("block", (10, 20), (0, 10), (0, 5))], 25)) == along_y((10, 5))
    data["geometry"]["components"]["g"]["features"].append(box("lid", (0, 10), (0, 10), (0, 5)))
    assert edges(data) == along_y((10, 5))              # a flat wall at z = 5, the port over a half of it


def test_the_size_at_an_edge_and_the_key():
    def graded(**mesh):
        doc = Document.from_dict(guide(IRIS, 41, **mesh))
        doc.validate()
        return em_driven3d.conductors(doc, thermal3d._plan(doc, em_driven3d.TYPE).complex)["edge_size"]
    assert graded() == 0.0005 and graded(size="2 mm") == 0.00025
    assert graded(conductor_edge_size="1 mm") == 0.001
    assert graded(conductor_edge_size="4 mm") is None and graded(conductor_edge_size="9 mm") is None
    fine = guide(IRIS, 41, controls=[{"select": "background", "element_size": "2 mm"}])
    doc = Document.from_dict(fine)
    doc.validate()
    assert em_driven3d.conductors(doc, thermal3d._plan(doc, em_driven3d.TYPE).complex)["edge_size"] == 0.00025


def test_the_mesh_is_small_at_the_edges_and_coarse_elsewhere():
    built = simcase.build_mesh3d(guide(IRIS, 41))
    assert [d.code for d in built.diagnostics].count("I-MESH-CONDUCTOR-EDGES") == 1
    nodes, tets = built.mesh.nodes, built.mesh.tets[:, :4]
    centre = nodes[tets].mean(axis=1)
    size = np.mean([np.linalg.norm(nodes[tets[:, i]] - nodes[tets[:, j]], axis=1) for i in range(4) for j in range(i)], axis=0)
    away = np.minimum(*(np.hypot(centre[:, 0] - 0.012, centre[:, 2] - z) for z in (0.020, 0.021)))
    assert 2.5 * size[away < 0.0004].mean() < size[away > 0.012].mean()
    plain = simcase.build_mesh3d(guide(IRIS, 41, conductor_edge_size="4 mm"))
    assert len(plain.mesh.tets) < len(tets) and plain.handoff.h_field is None


def refusal(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data).validate()
    return err.value.code, err.value.path, str(err.value)


def test_refusals_before_meshing():
    code, path, words = refusal(guide([], 40, conductor_edge_size="1 mm"))
    assert (code, path) == ("E-CONTRACT", "mesh.conductor_edge_size") and "no perfect conductor" in words
    code, path, _ = refusal(guide(IRIS, 41, conductor_edge_size="0 mm"))
    assert (code, path) == ("E-DOMAIN", "mesh.conductor_edge_size")
    ramp = {"name": "ramp", "type": "extrude", "zmin": 20, "zmax": 22, "material": None,
            "profile": {"type": "trapezoid", "cx": 10, "y": 0, "w": 8, "h": 4, "w_top": 4}}
    code, path, words = refusal(guide([ramp], 42))
    assert (code, path) == ("E-CONTRACT", "geometry.components.g") and "'ramp' has a sloped side" in words
    data = guide(IRIS, 41)
    data["geometry"]["components"]["g"]["background"] = {"material": None}
    assert refusal(data)[0] == "E-KEY-MISSING"
    heat = {"openphysics": "0.3", "name": "heat", "geometry": guide(IRIS, 41)["geometry"],
            "materials": {"physmat": {"thermal_conductivity": "1 W/(m K)"}},
            "physics": {"t": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}},
            "mesh": {"element_size": "4 mm", "conductor_edge_size": "1 mm"}}
    with pytest.raises(DocumentError) as err:
        Document.from_dict(heat).validate()
    assert any((d.code, d.path) == ("E-KEY-UNKNOWN", "mesh.conductor_edge_size") for d in err.value.diagnostics)


def test_a_refused_mesh_names_the_size_at_the_edges_and_true_counts(monkeypatch):
    graded, plain = guide(WINDOW, 42), guide(WINDOW, 42, conductor_edge_size="4 mm")
    counts = [simcase.estimate_mesh3d(d).tetrahedra for d in (graded, plain)]
    graded["mesh"]["element_count_limit"] = counts[0] - 1
    with pytest.raises(GeometryError) as err:
        simcase.build_mesh3d(graded)
    words = str(err.value)
    assert err.value.code == "E-MESH-ESTIMATE" and f"about {counts[1]} tetrahedra" in words
    assert "graded to 0.5 mm at the sharp conductor edges" in words and "a larger mesh.conductor_edge_size" in words
    del graded["mesh"]["element_count_limit"]
    unknowns = []
    for data in (graded, plain):
        doc = Document.from_dict(data)
        doc.validate()
        mesh, _route, built = thermal3d.build(doc)
        mesh, kwargs, _tags = em_driven3d.solver_call(doc, mesh, built)
        unknowns.append(em_driven3d.free_unknowns(mesh, kwargs["port_faces"], 2))
    assert unknowns[1] < unknowns[0]
    for limit, advice in ((unknowns[1], "Use a larger mesh.conductor_edge_size or a larger mesh.element_size."),
                          (unknowns[1] - 1, "Use a larger mesh.element_size.")):
        monkeypatch.setattr(em_driven3d, "MAXIMUM_UNKNOWNS", {1: 1, 2: limit})
        with pytest.raises(DocumentError) as err:
            run(graded)
        words = str(err.value)
        assert err.value.code == "E-MESH-COUNT" and words.endswith(advice)
        assert f"{unknowns[0]:,} free unknowns" in words and f"without that it has {unknowns[1]:,}" in words
        assert "graded to 0.0005 m" in words


def off(result, ratio, s11, s21):
    """The largest difference to the reference, moved to ports 20 mm from the obstacle."""
    beta = np.sqrt(ratio ** 2 - 1.0) * np.pi / 0.02
    turn = np.exp(2j * beta * 0.020)
    s = result.scattering_parameter
    assert abs(s[0, 1] - s[1, 0]) <= 1e-9
    return np.max(np.abs(s - turn * np.array([[s11, s21], [s21, s11]])))


def test_an_iris_is_right_by_default_and_not_without_the_grading():
    ref = 1.3, -0.71553 - 0.49112j, 0.28114 - 0.40961j
    result = run(guide(IRIS, 41, 1.3))
    default, plain = off(result, *ref), off(run(guide(IRIS, 41, 1.3, conductor_edge_size="4 mm")), *ref)
    assert default <= 0.015 and plain >= 1.5 * default, (default, plain)
    assert result.summary()["mesh"]["conductor_edges"] == {"sharp_edges": 2, "edge_size": {"value": 0.0005, "unit": "m"}}
    assert "sharp conductor edges: 2; the mesh is graded to 0.0005 m there" in result.log
    assert [d.code for d in result.doc.diagnostics] == ["I-MESH-CONDUCTOR-EDGES"]


def test_a_step_is_right_by_default_and_order_1_warns():
    ref = 1.4, -0.40843 + 0.25539j, 0.46461 + 0.74303j
    assert off(run(guide(STEP, 45, 1.4)), *ref) <= 0.015
    first = run(guide(STEP, 45, 1.4, order=1))
    assert "W-EDGE-ORDER" in [d.code for d in first.doc.diagnostics]
    assert 0.015 < off(first, *ref) <= em_driven3d.ORDER_1_EDGE_ERROR


def test_a_body_on_a_port_plane_keeps_reciprocity_and_power():
    """The body makes the second port 14 mm wide; mode matching with ports 20 mm from the step, unit incident power."""
    data = guide([{"name": "body", "type": "box", "xmin": 14, "xmax": 20, "ymin": 0, "ymax": 10, "zmin": 20, "zmax": 40, "material": None}],
                 40, 13e9 * 2 * 0.02 / 299792458.0)
    s = run(data).scattering_parameter
    reference = np.array([[0.07118 + 0.14787j, 0.42246 + 0.8914j], [0.42246 + 0.8914j, -0.06939 - 0.14872j]])
    assert np.max(np.abs(s - reference)) <= 0.015 and abs(s[0, 1] - s[1, 0]) <= 1e-10
    assert np.max(np.abs(1.0 - np.sum(np.abs(s) ** 2, axis=0))) <= 2e-3             # decaying modes of the step at the ports


def test_the_example():
    """Mode matching at 11.25 GHz: moved to the ports, S11 and S21 as below."""
    data = json.loads((EXAMPLES / "em_driven3d_inductive_window.json").read_text(encoding="utf-8"))
    assert examples.EXAMPLES["em_driven3d_inductive_window"] == data
    data["results"] = {"save_fields": False}
    s = run(data).scattering_parameter
    s11, s21 = -0.007477 - 0.841759j, 0.539781 - 0.004795j
    ref = np.array([[s11, s21], [s21, s11]])
    assert np.max(np.abs(s - ref)) <= 0.015


def test_a_document_without_a_conductor_is_meshed_as_before():
    """No size function reaches the mesher, and the key of a kept mesh is of the geometry and mesh blocks alone."""
    slab = json.loads((EXAMPLES / "em_driven3d_dielectric_slab.json").read_text(encoding="utf-8"))
    _cx, _comp, handoff, _info = geometry_engine3d._prepare(slab)
    assert handoff.h_field is None and handoff.notes == () and handoff.conductor_edges is None
    assert conductor_edges.digest_part(slab) is None
    other = copy.deepcopy(guide(IRIS, 41))
    del other["physics"]                                # the same geometry for another use: not graded
    assert geometry_engine3d._prepare(other)[2].h_field is None and conductor_edges.digest_part(other) is None


def test_a_kept_mesh_is_not_reused_for_other_open_faces():
    from simcase.mesh3d_arrays import mesh3d_from_arrays, mesh3d_to_arrays, mesh_digest
    data, other = guide(IRIS, 41), guide(IRIS, 41, ports=("z0",))
    assert conductor_edges.digest_part(data) == ["z0", "z1"] and mesh_digest(data) != mesh_digest(other)
    renamed = guide(IRIS, 41, ratio=1.7, order=1)
    assert mesh_digest(renamed) == mesh_digest(data)    # the frequency and the order take no part
    built = simcase.build_mesh3d(data)
    arrays = mesh3d_to_arrays(built, data)
    with pytest.raises(ValueError):
        mesh3d_from_arrays(arrays, other)
    again = mesh3d_from_arrays(arrays, renamed)
    assert simcase.check_em_driven3d(renamed, again) is None
